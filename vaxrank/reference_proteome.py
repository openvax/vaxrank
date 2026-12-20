# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""
Reference proteome indexing for checking if peptides exist in the reference.

Uses a set-based index for O(1) membership testing of peptide kmers.
"""

import gzip
import hashlib
import json
import logging
import os
import pickle
import tempfile
import threading
from collections.abc import Set as AbstractSet
from functools import lru_cache
from typing import Any, Iterable, Optional, cast

from pyensembl import Genome
from .compact_kmer_index import COMPACT_INDEX_MAGIC, CompactKmerIndex
from .progress import progress

from .config.defaults import DEFAULT_MAX_KMER_LENGTH, DEFAULT_MIN_KMER_LENGTH
from .file_digest import file_sha256
from .identifiers import normalize_ensembl_gene_id
from .vaccine_antigen import (
    SelfReferenceMatch,
    SelfReferenceSource,
    VaccineAntigen,
)

logger = logging.getLogger(__name__)

# Membership in annotated translations, not evidence of expression. Changing
# the selection policy must invalidate older, protein_coding-only disk indexes.
REFERENCE_TRANSLATION_POLICY = "annotated-protein-sequences-v2"


@lru_cache(maxsize=1)
def oncoref_cta_source_gene_ids() -> frozenset[str]:
    """Current OncoRef CTA selection direct-target gene IDs (no Unsafe blanket).

    Replaces the historical unfiltered nomination universe (which exempted
    over 1,700 current Unsafe genes from self screening) with OncoRef's
    versioned current CTA selection (``category == 'CTA'`` and
    ``shared_sequence == 'allow'``).
    """
    from .cta_targeting import load_cta_selection

    return frozenset(
        normalize_ensembl_gene_id(gene_id)
        for gene_id in load_cta_selection()["direct_cta_gene_ids"]
    )


def _cta_selection_cache_token(selection_policy: str) -> tuple[str, str, str]:
    if selection_policy == "legacy":
        from oncoref import __version__ as oncoref_version
        return ("legacy", oncoref_version, "")
    from .cta_targeting import load_selection_index
    selection = load_selection_index(selection_policy)
    return (
        selection_policy,
        selection.get("policy_id", ""),
        selection.get("source_snapshot_id", ""),
    )


_cta_gene_ids_cache: dict[tuple, frozenset[str]] = {}
_cta_gene_ids_cache_lock = threading.Lock()


def cta_source_gene_ids_for_genome(genome, *, selection_policy: str = "cta_selection") -> frozenset[str]:
    """Human annotation-bound CTA exclusions scoped to current OncoRef selection.

    Other hosts need mapped species-specific host-reference evidence. Legacy
    blanket exclusions are opt-in via ``selection_policy='legacy'``.
    """
    from .input_scope import InputScope, resolve_host_scope
    if resolve_host_scope(InputScope(), genome).host_taxon_id != 9606:
        raise ValueError('Human CTA source exclusions require a human reference; '
                         'use mapped species-specific host-reference evidence')
    import oncoref
    from .cta_targeting import load_cta_selection, load_selection_index
    unpatched_oncoref = (
        oncoref.cta_annotation_gene_ids is oncoref.gene_identity.cta_annotation_gene_ids
        and oncoref.cta_annotation_gene_identities is oncoref.gene_identity.cta_annotation_gene_identities
    )
    dataset_identity = ensembl_dataset_cache_identity(genome) if unpatched_oncoref else None
    cache_key = None
    if dataset_identity is not None:
        cache_key = (
            dataset_identity,
            selection_policy,
            _cta_selection_cache_token(selection_policy),
        )
        with _cta_gene_ids_cache_lock:
            cached = _cta_gene_ids_cache.get(cache_key)
        if cached is not None:
            return cached
    if selection_policy == "legacy":
        allowed = load_cta_selection()["published_nomination_gene_ids"]
    else:
        allowed = load_selection_index(selection_policy)["direct_cta_gene_ids"]
    if oncoref.cta_annotation_gene_ids is not oncoref.gene_identity.cta_annotation_gene_ids:
        return frozenset(
            normalize_ensembl_gene_id(g)
            for g in oncoref.cta_annotation_gene_ids(genome, unfiltered=(selection_policy == "legacy"))
            if normalize_ensembl_gene_id(g) in allowed
        )
    identities = oncoref.cta_annotation_gene_identities(genome, candidates=allowed)
    result = frozenset(
        record.source_gene_id
        for record in identities
        if record.verified and record.canonical_gene_id in allowed
    )
    if cache_key is not None:
        with _cta_gene_ids_cache_lock:
            _cta_gene_ids_cache[cache_key] = result
    return result

# In-memory cache for loaded kmer indexes to avoid repeated disk reads
# Key: (content identity, min_len, max_len) -> AbstractSet[str]
_kmer_set_cache: dict[tuple, AbstractSet[str]] = {}
_kmer_set_cache_lock = threading.Lock()

# Filtered indexes are shared within a run. Their keys describe the retained
# protein content and filtering policy, so equivalent inputs can share work
# while distinct genome objects or releases cannot contaminate one another.
_filtered_kmer_set_cache: dict[tuple, AbstractSet[str]] = {}
_filtered_kmer_set_cache_lock = threading.Lock()

# Protein/source snapshots avoid reconstructing every pyensembl Transcript for
# each antigen. Only concrete pyensembl genomes are cached, using their public
# serialized definition and resolved local source-file identities.
_annotated_protein_records_cache: dict[str, tuple] = {}
_annotated_protein_records_cache_lock = threading.Lock()
_protein_source_snapshot_cache: dict[str, tuple] = {}
_protein_source_snapshot_cache_lock = threading.Lock()
_protein_source_index_cache: dict[str, CompactKmerIndex] = {}
_protein_source_index_cache_lock = threading.Lock()

# Source-file digests make dataset identities independent of installation
# paths. File metadata avoids re-reading multi-gigabyte Ensembl inputs when
# they have not changed.
_ensembl_source_digest_cache: dict[tuple, str] = {}
_ensembl_source_digest_cache_lock = threading.Lock()


def _protein_content_digest(proteins: dict[str, str]) -> str:
    """Return a deterministic digest of transcript IDs and protein sequences."""
    digest = hashlib.sha256()
    for transcript_id, sequence in sorted(proteins.items()):
        for value in (transcript_id, sequence):
            encoded = value.encode("utf-8")
            digest.update(len(encoded).to_bytes(8, "big"))
            digest.update(encoded)
    return digest.hexdigest()


def ensembl_dataset_cache_identity(genome) -> Optional[str]:
    """Return a content-based identity for an installed Ensembl dataset.

    The identity combines the non-location parts of the public pyensembl
    genome definition with SHA-256 digests of every resolved annotation,
    transcript, and protein source file. Equivalent datasets installed at
    different paths therefore share an identity, while a changed source file
    invalidates cached protein provenance.

    ``None`` means the object is not a concrete pyensembl ``Genome`` or its
    required local files cannot be resolved.
    """
    from varcode.genome import Genome as VarcodeGenome
    if isinstance(genome, VarcodeGenome):
        genome = genome._ensembl
    if not isinstance(genome, Genome):
        return None
    files = []
    try:
        # EnsemblRelease.to_dict() is a compact constructor definition without
        # source paths. Read the base Genome definition for both concrete types.
        definition = Genome.to_dict(genome)
        dna_source = definition.get("genome_fasta_path_or_url")
        # Current PyEnsembl puts optional reference DNA before annotation files.
        source_paths = [dna_source, definition.get("gtf_path_or_url")]
        source_paths.extend(
            definition.get("transcript_fasta_paths_or_urls") or []
        )
        source_paths.extend(
            definition.get("protein_fasta_paths_or_urls") or []
        )
        source_paths = [path for path in source_paths if path]
        cached_paths = genome.required_local_files()
        if len(source_paths) != len(cached_paths):
            return None
        for source_path, cached_path in zip(source_paths, cached_paths):
            use_source_directly = (
                source_path != dna_source
                and "://" not in source_path
                and not definition.get("copy_local_files_to_cache")
                and not definition.get("decompress_on_download")
            )
            path = source_path if use_source_directly else cached_path
            resolved_path = os.path.realpath(path)
            stat = os.stat(resolved_path)
            digest_key = (
                resolved_path,
                stat.st_dev,
                stat.st_ino,
                stat.st_size,
                stat.st_mtime_ns,
            )
            with _ensembl_source_digest_cache_lock:
                source_digest = _ensembl_source_digest_cache.get(digest_key)
            if source_digest is None:
                source_digest = file_sha256(resolved_path)
                with _ensembl_source_digest_cache_lock:
                    _ensembl_source_digest_cache[digest_key] = source_digest
            files.append((stat.st_size, source_digest))
    except OSError:
        return None
    location_keys = {
        "cache_directory_path",
        "copy_local_files_to_cache",
        "decompress_on_download",
        "gtf_path_or_url",
        "genome_fasta_path_or_url",
        "protein_fasta_paths_or_urls",
        "transcript_fasta_paths_or_urls",
    }
    content_definition = {
        key: value for key, value in definition.items()
        if key not in location_keys
    }
    content_definition["species"] = str(
        getattr(getattr(genome, "species", None), "latin_name", "") or "")
    payload = json.dumps(
        {
            "genome": content_definition,
            "files": files,
        },
        sort_keys=True,
        separators=(",", ":"),
        default=str,
    ).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def clear_reference_proteome_caches() -> None:
    """Clear every in-memory reference-proteome and source-data cache."""
    for lock, cache in (
        (_kmer_set_cache_lock, _kmer_set_cache),
        (_filtered_kmer_set_cache_lock, _filtered_kmer_set_cache),
        (_annotated_protein_records_cache_lock, _annotated_protein_records_cache),
        (_protein_source_snapshot_cache_lock, _protein_source_snapshot_cache),
        (_protein_source_index_cache_lock, _protein_source_index_cache),
        (_ensembl_source_digest_cache_lock, _ensembl_source_digest_cache),
        (_cta_gene_ids_cache_lock, _cta_gene_ids_cache),
    ):
        with lock:
            cache.clear()
    oncoref_cta_source_gene_ids.cache_clear()
    from .cta_targeting import clear_cta_selection_caches
    clear_cta_selection_caches()


def _unwrap_unmodified_pyensembl_genome(genome) -> Optional[Genome]:
    """Return the concrete pyensembl ``Genome`` only if ``transcripts()`` is unpatched."""
    if "transcripts" in getattr(genome, "__dict__", {}):
        return None
    from varcode.genome import Genome as VarcodeGenome

    raw = genome._ensembl if isinstance(genome, VarcodeGenome) else genome
    if "transcripts" in getattr(raw, "__dict__", {}):
        return None
    if not isinstance(raw, Genome):
        return None
    if type(raw).transcripts is not Genome.transcripts:
        return None
    return raw


def read_annotated_protein_records(genome) -> tuple[tuple[str, str, str, str, str, str], ...]:
    """Return ``(transcript_id, gene_id, protein_id, gene_name, biotype, protein_sequence)`` records.

    For concrete unmodified :class:`pyensembl.Genome` instances, reads the SQLite
    annotation tables in bulk and joins against ``protein_sequences`` in memory,
    avoiding hundreds of thousands of per-transcript ORM queries while preserving
    exact translation provenance. Falls back to iterating ``genome.transcripts()``
    for mock or customized genomes.
    """
    cache_key = (
        ensembl_dataset_cache_identity(genome)
        if "transcripts" not in getattr(genome, "__dict__", {})
        else None
    )
    if cache_key is not None:
        with _annotated_protein_records_cache_lock:
            cached = _annotated_protein_records_cache.get(cache_key)
        if cached is not None:
            return cached

    raw = _unwrap_unmodified_pyensembl_genome(genome)
    records: list[tuple[str, str, str, str, str, str]] = []
    used_fast_path = False
    if raw is not None:
        db = getattr(raw, "db", None)
        pseqs = getattr(raw, "protein_sequences", None)
        if (
            db is not None
            and pseqs is not None
            and db.column_exists("transcript", "transcript_id")
            and db.column_exists("transcript", "gene_id")
        ):
            used_fast_path = True
            if db.column_exists("CDS", "protein_id"):
                conn = db.connection
                has_gene_name = db.column_exists("gene", "gene_name")
                gene_names = (
                    dict(conn.execute('SELECT gene_id, gene_name FROM "gene"').fetchall())
                    if has_gene_name
                    else {}
                )
                has_biotype = db.column_exists("transcript", "transcript_biotype")
                tx_sql = (
                    'SELECT transcript_id, gene_id, transcript_biotype FROM "transcript"'
                    if has_biotype
                    else 'SELECT transcript_id, gene_id, "" FROM "transcript"'
                )
                tx_rows = conn.execute(tx_sql).fetchall()
                has_pver = db.column_exists("CDS", "protein_version")
                cds_sql = (
                    'SELECT DISTINCT transcript_id, protein_id, protein_version FROM "CDS" '
                    "WHERE protein_id IS NOT NULL AND protein_id != ''"
                    if has_pver
                    else 'SELECT DISTINCT transcript_id, protein_id, NULL FROM "CDS" '
                    "WHERE protein_id IS NOT NULL AND protein_id != ''"
                )
                cds_map: dict[str, tuple[str, Optional[int]]] = {}
                for tid, pid, pver in conn.execute(cds_sql).fetchall():
                    if tid not in cds_map:
                        cds_map[tid] = (str(pid), int(pver) if pver else None)
                fasta_dict = getattr(pseqs, "fasta_dictionary", None)
                stripped_index = getattr(pseqs, "_stripped_index", None) or {}
                use_dict = isinstance(fasta_dict, dict)
                if not use_dict:
                    from pyensembl.transcript import lookup_sequence_with_version_fallback
                for tid, gid, biotype in tx_rows:
                    cds = cds_map.get(tid)
                    if cds is None:
                        continue
                    pid, pver = cds
                    if use_dict:
                        seq = fasta_dict.get(f"{pid}.{pver}") if pver is not None else None
                        if seq is None:
                            seq = fasta_dict.get(pid)
                        if seq is None and pid.startswith("ENS") and "." in pid:
                            seq = fasta_dict.get(pid.split(".", 1)[0])
                        if seq is None and stripped_index:
                            versioned = stripped_index.get(pid)
                            if versioned is not None:
                                seq = fasta_dict.get(versioned)
                    else:
                        seq = lookup_sequence_with_version_fallback(pseqs, pid, version=pver)
                    if not seq:
                        continue
                    records.append((
                        str(tid or ""),
                        str(gid or ""),
                        pid,
                        str(gene_names.get(gid) or ""),
                        str(biotype or ""),
                        seq,
                    ))

    if not used_fast_path:
        for transcript in progress(
            genome.transcripts(), "Reading annotated proteins", "transcripts", leave=False
        ):
            seq = transcript.protein_sequence
            if not seq:
                continue
            records.append((
                str(getattr(transcript, "transcript_id", "") or ""),
                str(getattr(transcript, "gene_id", "") or ""),
                str(getattr(transcript, "protein_id", "") or ""),
                str(getattr(transcript, "gene_name", "") or ""),
                str(getattr(transcript, "biotype", "") or ""),
                seq,
            ))

    result = tuple(records)
    if cache_key is not None:
        with _annotated_protein_records_cache_lock:
            _annotated_protein_records_cache[cache_key] = result
    return result


class SnapshotKmerIndex(AbstractSet):
    """Read-only k-mer set view sharing one proteome ``CompactKmerIndex`` across policies.

    Avoids building separate 4-mer inverted indexes for full vs. CTA-excluded
    proteomes or distinct ``(min_len, max_len)`` bounds while preserving exact
    membership semantics.
    """

    __slots__ = ("_snapshot", "_source_index", "min_len", "max_len", "_exclude_gene_ids")

    def __init__(
        self,
        snapshot: tuple,
        source_index: CompactKmerIndex,
        min_len: int,
        max_len: int,
        exclude_gene_ids: frozenset[str] = frozenset(),
    ):
        self._snapshot = snapshot
        self._source_index = source_index
        self.min_len = int(min_len)
        self.max_len = int(max_len)
        self._exclude_gene_ids = frozenset(exclude_gene_ids)

    def __contains__(self, item: object) -> bool:
        if not isinstance(item, str):
            return False
        plen = len(item)
        if plen < self.min_len or plen > self.max_len or plen == 0 or "\x00" in item:
            return False
        indices = self._source_index.matching_entry_indices(item)
        if not indices:
            return False
        if not self._exclude_gene_ids:
            return True
        snapshot = self._snapshot
        excluded = self._exclude_gene_ids
        for idx in indices:
            for source in snapshot[idx][1]:
                if source.gene_id not in excluded:
                    return True
        return False

    def __iter__(self):
        seen: set[str] = set()
        effective_min = max(1, self.min_len)
        excluded = self._exclude_gene_ids
        for sequence, sources in self._snapshot:
            if excluded and not any(s.gene_id not in excluded for s in sources):
                continue
            seq_len = len(sequence)
            for k in range(effective_min, min(self.max_len, seq_len) + 1):
                for j in range(seq_len - k + 1):
                    kmer = sequence[j : j + k]
                    if kmer not in seen:
                        seen.add(kmer)
                        yield kmer

    def __len__(self) -> int:
        return sum(1 for _ in self)


def _protein_source_snapshot(genome):
    """Return every annotated protein sequence and its source biotypes.

    NMD/NSD, IG/TR and LoF labels do not erase an available reference sequence.
    Membership here establishes neither expression nor antigen presentation.
    """
    cache_key = ensembl_dataset_cache_identity(genome)
    if cache_key is not None:
        with _protein_source_snapshot_cache_lock:
            cached = _protein_source_snapshot_cache.get(cache_key)
        if cached is not None:
            return cached

    species = str(
        getattr(getattr(genome, "species", None), "latin_name", "") or ""
    )
    sources_by_sequence: dict[str, set[SelfReferenceSource]] = {}
    for transcript_id, raw_gene_id, protein_id, gene_name, biotype, sequence in (
        read_annotated_protein_records(genome)
    ):
        gene_id = normalize_ensembl_gene_id(raw_gene_id)
        if not gene_id:
            raise ValueError(
                "Annotated protein self-reference transcript is missing a gene ID"
            )
        source = SelfReferenceSource(
            gene_id=gene_id,
            transcript_id=transcript_id,
            protein_id=protein_id,
            gene_name=gene_name,
            species=species,
            transcript_biotype=biotype,
        )
        sources_by_sequence.setdefault(sequence, set()).add(source)

    snapshot = tuple(
        (
            sequence,
            tuple(sorted(
                sources,
                key=lambda source: (
                    source.gene_id,
                    source.transcript_id,
                    source.protein_id,
                    source.gene_name,
                    source.species,
                    source.transcript_biotype,
                ),
            )),
        )
        for sequence, sources in sorted(sources_by_sequence.items())
    )
    if cache_key is not None:
        with _protein_source_snapshot_cache_lock:
            _protein_source_snapshot_cache[cache_key] = snapshot
    return snapshot


def _protein_source_index(genome, snapshot) -> CompactKmerIndex:
    """Return a CompactKmerIndex aligned 1-to-1 with ``snapshot`` entries."""
    cache_key = ensembl_dataset_cache_identity(genome)
    if cache_key is not None:
        with _protein_source_index_cache_lock:
            cached = _protein_source_index_cache.get(cache_key)
        if cached is not None:
            return cached
    for sequence, _ in snapshot:
        if "\x00" in sequence:
            raise ValueError("Protein sequence contains NUL byte")
    haystack = b"\x00".join(sequence.encode("utf-8") for sequence, _ in snapshot)
    index = CompactKmerIndex(haystack, min_len=1, max_len=1 << 30)
    if cache_key is not None:
        with _protein_source_index_cache_lock:
            _protein_source_index_cache[cache_key] = index
    return index


def resolve_cache_location():
    """Resolve Vaxrank's cache directory and why it was chosen, without creating it.

    Precedence: ``VAXRANK_REF_PEPTIDES_DIR`` -> ``OPENVAX_DATA_CACHE/vaxrank``
    -> populated shared platform cache -> populated legacy platform cache
    (``~/Library/Caches/vaxrank`` / ``~/.cache/vaxrank``) -> default shared
    platform cache.
    """
    import datacache
    import datacache.common as datacache_common

    platform_cache_dir = getattr(
        datacache_common,
        "platform_cache_dir",
        getattr(datacache_common, "_platform_cache_dir", None),
    )
    if platform_cache_dir is None:
        raise ImportError(
            "datacache.common exposes neither platform_cache_dir nor _platform_cache_dir"
        )

    return datacache.resolve_cache_dir(
        "vaxrank",
        "VAXRANK_REF_PEPTIDES_DIR",
        legacy=(platform_cache_dir("vaxrank"),),
    )


def get_cache_dir(*, create: bool = False) -> str:
    """Get the cache directory for reference peptide indices.

    By default nothing is created on disk; pass ``create=True`` when preparing
    to write a new index file.
    """
    cache_dir = resolve_cache_location().path
    if create:
        os.makedirs(cache_dir, exist_ok=True)
    return cache_dir


def kmer_set_index_path(genome, min_len: int, max_len: int) -> str:
    """Content-keyed path; subsets must never reuse a full-reference index."""
    identity = _kmer_dataset_identity(genome)
    return os.path.join(
        get_cache_dir(),
        "content_%s_kmer_set_%d_%d.pkl.gz" % (identity, min_len, max_len),
    )


def _kmer_dataset_identity(genome):
    """Identify both reference content and translation-selection policy."""
    content_identity = (ensembl_dataset_cache_identity(genome)
                        or _protein_content_digest(genome_protein_dict(genome)))
    from oncoref.gene_identity import GENE_IDENTITY_CONTRACT_VERSION
    return "%s_identity-%s_%s" % (
        REFERENCE_TRANSLATION_POLICY, GENE_IDENTITY_CONTRACT_VERSION, content_identity)


def _write_kmer_index_atomic(path: str, kmers: AbstractSet[str]) -> None:
    """Publish a k-mer index file atomically so concurrent readers never see partial writes."""
    if isinstance(kmers, CompactKmerIndex):
        kmers.save_atomic(path)
        return
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    tmp_path = None
    try:
        with tempfile.NamedTemporaryFile(
            dir=parent,
            prefix=".tmp-kmer-",
            suffix=".part",
            delete=False,
        ) as tmp_file:
            tmp_path = tmp_file.name
            with gzip.GzipFile(fileobj=tmp_file, mode="wb", compresslevel=1) as gz:
                pickle.dump(kmers, gz, protocol=pickle.HIGHEST_PROTOCOL)
            tmp_file.flush()
            os.fsync(tmp_file.fileno())
        os.replace(tmp_path, path)
        tmp_path = None
    finally:
        if tmp_path is not None:
            try:
                os.unlink(tmp_path)
            except OSError:
                pass


def _read_kmer_index_file(
    path: str,
    *,
    min_len: int,
    max_len: int,
    compressed: bool = True,
) -> AbstractSet[str]:
    """Load and validate a cached k-mer index (compact ``VXKMER01`` or legacy pickle)."""
    file_size = os.path.getsize(path)
    with progress(
        None, "Loading reference proteome", "B", total=file_size, unit_scale=True
    ) as pbar:
        with open(path, "rb") as raw_f:
            class ProgressReader:
                def __init__(self, f, bar):
                    self._f = f
                    self._pbar = bar

                def read(self, n=-1):
                    data = self._f.read(n)
                    self._pbar.update(len(data))
                    return data

            reader = ProgressReader(raw_f, pbar)
            if compressed:
                with gzip.GzipFile(fileobj=cast(Any, reader)) as gz:
                    payload = gz.read()
            else:
                chunks = []
                while chunk := reader.read(1024 * 1024):
                    chunks.append(chunk)
                payload = b"".join(chunks)

    if payload.startswith(COMPACT_INDEX_MAGIC):
        return CompactKmerIndex.from_bytes_payload(
            payload,
            expected_min_len=min_len,
            expected_max_len=max_len,
        )
    loaded = pickle.loads(payload)
    if not isinstance(loaded, AbstractSet):
        raise ValueError(
            f"Unexpected cached k-mer index object type: {type(loaded).__name__}"
        )
    return loaded


def build_kmer_set_index(
    genome,
    min_len: int = DEFAULT_MIN_KMER_LENGTH,
    max_len: int = DEFAULT_MAX_KMER_LENGTH,
) -> AbstractSet[str]:
    """
    Build a compact exact k-mer membership index from protein sequences in the genome.

    Parameters
    ----------
    genome : pyensembl.EnsemblRelease
        Input genome to load for reference peptides

    min_len : int
        Minimum kmer length to index

    max_len : int
        Maximum kmer length to index

    Returns
    -------
    CompactKmerIndex
        Read-only ``collections.abc.Set`` of all kmers found in the reference proteome
    """
    logger.info(
        "Building kmer index for reference content %s (lengths %d-%d)",
        _kmer_dataset_identity(genome),
        min_len,
        max_len,
    )

    # First, collect unique proteins - many transcripts share the same protein
    records = read_annotated_protein_records(genome)
    unique_proteins = {record[5] for record in records if record[5]}

    logger.info(
        "Found %d unique proteins from %d coding transcripts",
        len(unique_proteins),
        len(records),
    )

    kmers = CompactKmerIndex.from_proteins(unique_proteins, min_len, max_len)
    logger.info(
        "Done building compact kmer index from %d unique proteins (%.1f MB protein buffer)",
        len(unique_proteins),
        kmers.haystack_bytes / 1e6,
    )
    return kmers


def load_kmer_set_index(
    genome,
    min_len: int = DEFAULT_MIN_KMER_LENGTH,
    max_len: int = DEFAULT_MAX_KMER_LENGTH,
    force_reload: bool = False,
) -> AbstractSet[str]:
    """
    Load or build the kmer index for the given genome.

    Parameters
    ----------
    genome : pyensembl.EnsemblRelease
        Input genome to load for reference peptides

    min_len : int
        Minimum kmer length to index

    max_len : int
        Maximum kmer length to index

    force_reload : bool
        If true, rebuild index even if cached version exists

    Returns
    -------
    AbstractSet[str]
        Exact membership set of all kmers found in the reference proteome
    """
    cache_key = (_kmer_dataset_identity(genome), min_len, max_len)

    with _kmer_set_cache_lock:
        # Check in-memory cache first to avoid repeated disk reads
        if not force_reload and cache_key in _kmer_set_cache:
            logger.debug("Using in-memory cached kmer set for %s", cache_key)
            return _kmer_set_cache[cache_key]

        path = kmer_set_index_path(genome, min_len, max_len)
        # Also check for legacy uncompressed path
        legacy_path = path.replace(".pkl.gz", ".pkl")

        if not force_reload and os.path.exists(path):
            try:
                kmers = _read_kmer_index_file(
                    path, min_len=min_len, max_len=max_len, compressed=True
                )
            except (EOFError, OSError, ValueError, pickle.UnpicklingError) as error:
                logger.warning(
                    "Rejecting incomplete or corrupt kmer cache %s (%s); rebuilding.",
                    path,
                    error,
                )
            else:
                _kmer_set_cache[cache_key] = kmers
                return kmers

        # Check for legacy uncompressed file
        if not force_reload and os.path.exists(legacy_path):
            try:
                kmers = _read_kmer_index_file(
                    legacy_path, min_len=min_len, max_len=max_len, compressed=False
                )
            except (EOFError, OSError, ValueError, pickle.UnpicklingError) as error:
                logger.warning(
                    "Rejecting incomplete or corrupt legacy kmer cache %s (%s); rebuilding.",
                    legacy_path,
                    error,
                )
            else:
                _kmer_set_cache[cache_key] = kmers
                # Save as compressed for next time
                logger.info("Converting to compressed format: %s", path)
                _write_kmer_index_atomic(path, kmers)
                return kmers

        kmers = build_kmer_set_index(genome, min_len, max_len)

        logger.info("Saving kmer index to %s", path)
        _write_kmer_index_atomic(path, kmers)

        _kmer_set_cache[cache_key] = kmers
        return kmers


def extract_kmers(sequences, min_len, max_len):
    """Build a compact exact k-mer membership index from an iterable of protein sequences."""
    return CompactKmerIndex.from_proteins(sequences, min_len, max_len)


def resolve_reference_kmer_lengths(
    min_kmer_length, max_kmer_length, epitope_lengths
):
    """Resolve an index range from explicit bounds, epitope lengths, or defaults."""
    if epitope_lengths and (min_kmer_length is None or max_kmer_length is None):
        lengths = sorted(epitope_lengths)
        if min_kmer_length is None:
            min_kmer_length = lengths[0]
        if max_kmer_length is None:
            max_kmer_length = lengths[-1]
    if min_kmer_length is None:
        min_kmer_length = DEFAULT_MIN_KMER_LENGTH
    if max_kmer_length is None:
        max_kmer_length = DEFAULT_MAX_KMER_LENGTH
    return min_kmer_length, max_kmer_length


def genome_protein_dict(genome, exclude_gene_ids=None):
    """
    Build a dict of transcript_id -> protein_sequence from a pyensembl genome,
    optionally excluding proteins from specific genes. Retain every available
    annotated protein sequence, including noncanonical transcript biotypes;
    this is sequence membership, not an expression assessment.

    Parameters
    ----------
    genome : pyensembl.EnsemblRelease
    exclude_gene_ids : set of str, optional
        Ensembl gene IDs whose proteins should be excluded.

    Returns
    -------
    dict[str, str]
    """
    excluded_gene_ids = {
        normalize_ensembl_gene_id(gene_id)
        for gene_id in (exclude_gene_ids or [])
    }

    proteins = {}
    num_excluded_transcripts = 0
    for transcript_id, raw_gene_id, _pid, _gname, _biotype, sequence in (
        read_annotated_protein_records(genome)
    ):
        gene_id = normalize_ensembl_gene_id(raw_gene_id)
        if gene_id in excluded_gene_ids:
            num_excluded_transcripts += 1
        elif sequence:
            proteins[transcript_id] = sequence
    if excluded_gene_ids:
        logger.info(
            "Excluded %d transcripts from %d source genes",
            num_excluded_transcripts,
            len(excluded_gene_ids),
        )
    return proteins


def _germline_altered_window(effect, ref_protein, mut_protein, max_kmer_length):
    """Return the local germline-altered sequence slice covering all novel k-mers."""
    if max_kmer_length is None or not ref_protein:
        return mut_protein
    from .mutant_protein_fragment import find_mutation_region

    is_frameshift = "frameshift" in type(effect).__name__.lower()
    start, end = find_mutation_region(
        ref_protein, mut_protein, align_right=not is_frameshift
    )
    flank = max(0, max_kmer_length - 1)
    win_start = max(0, start - flank)
    win_end = min(len(mut_protein), end + flank)
    return mut_protein[win_start:win_end]


class GermlineProteomeOverlay:
    """Lightweight per-run exact k-mer and provenance overlay from patient germline variants.

    Never mutates shared Ensembl reference proteome caches. Indexes only local
    protein windows altered by coding germline variants (unmodified reference
    k-mers are already covered by ``ReferenceProteome``).
    """

    DEFAULT_MAX_KMER_LENGTH = 32

    def __init__(self, variants=(), *, max_kmer_length: int = DEFAULT_MAX_KMER_LENGTH):
        self._variants = tuple(variants)
        self.max_kmer_length = max(1, int(max_kmer_length))
        self._entries = self._build_entries(self._variants, self.max_kmer_length)
        self._kmer_cache: dict[tuple[int, int, frozenset[str]], frozenset[str]] = {}
        self._entry_index: Optional[CompactKmerIndex] = None

    @classmethod
    def from_variants(cls, germline_variants, *, max_kmer_length: int = DEFAULT_MAX_KMER_LENGTH):
        """Normalize None, GermlineProteomeOverlay, GermlineContext, or variants."""
        if germline_variants is None:
            return None
        if isinstance(germline_variants, cls):
            if max_kmer_length > germline_variants.max_kmer_length:
                return cls(germline_variants._variants, max_kmer_length=max_kmer_length)
            return germline_variants
        from varcode import GermlineContext

        if isinstance(germline_variants, GermlineContext):
            variants = tuple(germline_variants.variants)
        else:
            variants = tuple(germline_variants)
        if not variants:
            return None
        return cls(variants, max_kmer_length=max_kmer_length)

    @staticmethod
    def _build_entries(variants, max_kmer_length: int):
        sources_by_sequence: dict[str, set[SelfReferenceSource]] = {}
        for variant in variants:
            transcripts = getattr(variant, "transcripts", None) or ()
            if not any(getattr(t, "protein_sequence", None) for t in transcripts):
                continue
            effects = variant.effects(raise_on_error=False)
            variant_label = getattr(variant, "short_description", str(variant))
            for effect in effects:
                if getattr(effect, "modifies_protein_sequence", False) is not True:
                    continue
                transcript = getattr(effect, "transcript", None)
                mut_protein = getattr(effect, "mutant_protein_sequence", None)
                if transcript is None or not mut_protein:
                    continue
                ref_protein = (
                    getattr(effect, "original_protein_sequence", None)
                    or getattr(transcript, "protein_sequence", None)
                )
                if ref_protein == mut_protein:
                    continue
                window = _germline_altered_window(
                    effect, ref_protein, mut_protein, max_kmer_length
                )
                if not window:
                    continue
                genome = getattr(transcript, "genome", None) or getattr(variant, "genome", None)
                species = str(getattr(getattr(genome, "species", None), "latin_name", "") or "")
                source = SelfReferenceSource(
                    gene_id=transcript.gene_id,
                    transcript_id=str(
                        getattr(transcript, "id", "")
                        or getattr(transcript, "transcript_id", "")
                        or ""
                    ),
                    protein_id=str(getattr(transcript, "protein_id", "") or ""),
                    gene_name=str(getattr(transcript, "gene_name", "") or ""),
                    species=species,
                    transcript_biotype=str(getattr(transcript, "biotype", "") or ""),
                    reference_entry=f"germline:{variant_label}",
                )
                sources_by_sequence.setdefault(window, set()).add(source)
        return tuple(
            (
                sequence,
                tuple(sorted(
                    sources,
                    key=lambda source: (
                        source.gene_id,
                        source.transcript_id,
                        source.protein_id,
                        source.gene_name,
                        source.species,
                        source.transcript_biotype,
                        source.reference_entry,
                    ),
                )),
            )
            for sequence, sources in sorted(sources_by_sequence.items())
        )

    def kmers(
        self,
        min_len: int,
        max_len: int,
        exclude_gene_ids: frozenset[str] = frozenset(),
    ) -> frozenset[str]:
        if max_len > self.max_kmer_length:
            return GermlineProteomeOverlay(
                self._variants, max_kmer_length=max_len
            ).kmers(min_len, max_len, exclude_gene_ids)
        key = (min_len, max_len, exclude_gene_ids)
        cached = self._kmer_cache.get(key)
        if cached is not None:
            return cached
        extracted: set[str] = set()
        for sequence, sources in self._entries:
            if exclude_gene_ids and not any(
                s.gene_id not in exclude_gene_ids for s in sources
            ):
                continue
            seq_len = len(sequence)
            for k in range(min_len, min(max_len, seq_len) + 1):
                for i in range(seq_len - k + 1):
                    extracted.add(sequence[i : i + k])
        result = frozenset(extracted)
        self._kmer_cache[key] = result
        return result

    def _get_entry_index(self) -> Optional[CompactKmerIndex]:
        if not self._entries:
            return None
        if self._entry_index is None:
            for sequence, _ in self._entries:
                if "\x00" in sequence:
                    raise ValueError("Germline protein sequence contains NUL byte")
            haystack = b"\x00".join(sequence.encode("utf-8") for sequence, _ in self._entries)
            self._entry_index = CompactKmerIndex(haystack, min_len=1, max_len=1 << 30)
        return self._entry_index

    def matching_sources(
        self,
        peptides: Iterable[str],
        exclude_gene_ids: frozenset[str] = frozenset(),
    ) -> dict[str, set[SelfReferenceSource]]:
        unique_peptides = tuple(dict.fromkeys(peptides))
        if not unique_peptides:
            return {}
        max_len = max(len(p) for p in unique_peptides)
        if max_len > self.max_kmer_length:
            return GermlineProteomeOverlay(
                self._variants, max_kmer_length=max_len
            ).matching_sources(unique_peptides, exclude_gene_ids)
        entry_index = self._get_entry_index()
        if entry_index is None:
            return {}
        matches: dict[str, set[SelfReferenceSource]] = {}
        entries = self._entries
        for peptide in unique_peptides:
            if not peptide:
                continue
            entry_indices = entry_index.matching_entry_indices(peptide)
            if not entry_indices:
                continue
            for idx in entry_indices:
                sources = entries[idx][1]
                if exclude_gene_ids:
                    retained = tuple(s for s in sources if s.gene_id not in exclude_gene_ids)
                    if retained:
                        matches.setdefault(peptide, set()).update(retained)
                else:
                    matches.setdefault(peptide, set()).update(sources)
        return matches


def self_reference_matches(
        peptides: Iterable[str],
        antigen: VaccineAntigen,
        genome=None, *, host_reference=None, germline_variants=None) -> dict[str, SelfReferenceMatch]:
    """Find every retained Ensembl (and optional patient germline) source of each exact peptide.

    The genome is traversed once for the batch. Source-gene exclusions come
    exclusively from ``antigen.self_reference_excluded_gene_ids``; excluding a
    CTA source therefore cannot erase a match encoded by a retained non-CTA
    gene. With no genome, results remain explicitly provenance-incomplete.
    """
    if host_reference is not None:
        from .host_reference import HostReference
        from .input_scope import InputScope
        reference = HostReference.load(host_reference)
        reference.validate(InputScope(), genome=genome)
        return reference.matches(peptides, antigen)
    unique_peptides = tuple(dict.fromkeys(peptides))
    if not unique_peptides:
        return {}
    genome_release = str(getattr(genome, "release", "") or "")
    if genome is None:
        return {
            peptide: antigen.self_reference_match(
                peptide, False, genome_release=genome_release)
            for peptide in unique_peptides
        }

    excluded_gene_ids = frozenset(antigen.self_reference_excluded_gene_ids)
    sources_by_peptide: dict[str, set[SelfReferenceSource]] = {
        peptide: set() for peptide in unique_peptides
    }
    snapshot = _protein_source_snapshot(genome)
    if snapshot:
        source_index = _protein_source_index(genome, snapshot)
        for peptide in unique_peptides:
            if not peptide:
                continue
            entry_indices = source_index.matching_entry_indices(peptide)
            if not entry_indices:
                continue
            target_sources = sources_by_peptide[peptide]
            for entry_idx in entry_indices:
                sequence_sources = snapshot[entry_idx][1]
                if excluded_gene_ids:
                    for source in sequence_sources:
                        if source.gene_id not in excluded_gene_ids:
                            target_sources.add(source)
                else:
                    target_sources.update(sequence_sources)

    germline_overlay = GermlineProteomeOverlay.from_variants(
        germline_variants,
        max_kmer_length=max(len(p) for p in unique_peptides),
    )
    if germline_overlay is not None:
        for peptide, germ_sources in germline_overlay.matching_sources(
            unique_peptides, excluded_gene_ids
        ).items():
            sources_by_peptide[peptide].update(germ_sources)

    result = {}
    for peptide, sources in sources_by_peptide.items():
        ordered_sources = tuple(sorted(
            sources,
            key=lambda source: (
                source.gene_id,
                source.transcript_id,
                source.protein_id,
                source.gene_name,
                source.species,
                source.transcript_biotype,
                source.reference_entry,
            ),
        ))
        result[peptide] = SelfReferenceMatch(
            peptide=peptide,
            occurs=bool(ordered_sources),
            antigen_kind=antigen.kind,
            excluded_gene_ids=antigen.self_reference_excluded_gene_ids,
            sources=ordered_sources,
            source_provenance_complete=True,
            genome_release=genome_release,
        )
    return result


class ReferenceProteome:
    """
    Index for checking if peptide sequences exist in a reference proteome.

    Uses a set-based index for O(1) membership testing.
    """

    def __init__(
        self,
        genome,
        min_kmer_length: int = DEFAULT_MIN_KMER_LENGTH,
        max_kmer_length: int = DEFAULT_MAX_KMER_LENGTH,
        germline_variants=None,
    ):
        """
        Backwards-compatible constructor: load from a pyensembl genome.

        Parameters
        ----------
        genome : pyensembl.EnsemblRelease or None
            Input genome for reference peptides. If None, contains() always
            returns False.

        min_kmer_length : int
            Minimum peptide length to index

        max_kmer_length : int
            Maximum peptide length to index

        germline_variants : GermlineProteomeOverlay, GermlineContext, or iterable of Variant, optional
            Patient germline variants whose coding translations are overlaid
            into exact self-proteome membership without mutating shared caches.
        """
        self.genome = genome
        self.min_kmer_length = min_kmer_length
        self.max_kmer_length = max_kmer_length
        self.excluded_gene_ids = frozenset()

        if genome is not None:
            if (
                load_kmer_set_index is _DEFAULT_LOAD_KMER_SET_INDEX
                and ensembl_dataset_cache_identity(genome) is not None
            ):
                snapshot = _protein_source_snapshot(genome)
                source_index = _protein_source_index(genome, snapshot)
                self._kmer_set = SnapshotKmerIndex(
                    snapshot, source_index, min_kmer_length, max_kmer_length
                )
            else:
                self._kmer_set = load_kmer_set_index(
                    genome, min_kmer_length, max_kmer_length
                )
        else:
            self._kmer_set = set()
        overlay = GermlineProteomeOverlay.from_variants(
            germline_variants, max_kmer_length=max_kmer_length
        )
        self._germline_kmer_set = (
            overlay.kmers(min_kmer_length, max_kmer_length)
            if overlay is not None
            else frozenset()
        )

    @classmethod
    def from_sequences(cls, proteins, min_kmer_length=None, max_kmer_length=None,
                       epitope_lengths=None):
        """
        Build a ReferenceProteome from a dict of protein sequences.

        Parameters
        ----------
        proteins : dict[str, str]
            Mapping of protein name/ID to amino acid sequence.

        min_kmer_length : int, optional
            Minimum kmer length. If None, derived from epitope_lengths.

        max_kmer_length : int, optional
            Maximum kmer length. If None, derived from epitope_lengths.

        epitope_lengths : collection of int, optional
            CandidateEpitope lengths being predicted. Used to derive kmer range
            when min/max not explicitly set.
        """
        min_kmer_length, max_kmer_length = resolve_reference_kmer_lengths(
            min_kmer_length, max_kmer_length, epitope_lengths)

        unique_seqs = set(proteins.values())
        logger.info(
            "Building compact kmer index from %d proteins (%d unique), lengths %d-%d",
            len(proteins), len(unique_seqs), min_kmer_length, max_kmer_length)
        kmer_set = extract_kmers(
            unique_seqs, min_kmer_length, max_kmer_length)
        logger.info(
            "Built compact kmer index (%.1f MB protein buffer)",
            kmer_set.haystack_bytes / 1e6)

        obj = cls.__new__(cls)
        obj.genome = None
        obj.min_kmer_length = min_kmer_length
        obj.max_kmer_length = max_kmer_length
        obj._kmer_set = kmer_set
        obj._germline_kmer_set = frozenset()
        obj.excluded_gene_ids = frozenset()
        return obj

    @classmethod
    def from_genome(cls, genome, exclude_gene_ids=None,
                    exclude_cta_genes=False, exclude_fasta=None,
                    epitope_lengths=None,
                    min_kmer_length=None, max_kmer_length=None,
                    germline_variants=None,
                    cta_selection_policy="cta_selection"):
        """
        Build a ReferenceProteome from a pyensembl genome with optional
        exclusions.

        Parameters
        ----------
        genome : pyensembl.EnsemblRelease
        exclude_gene_ids : set of str, optional
            Ensembl gene IDs to exclude.
        exclude_cta_genes : bool
            If True, exclude cancer-testis antigen (CTA) genes selected by
            ``cta_selection_policy`` (defaults to current OncoRef CTA selection;
            never exempts current Unsafe genes).
        exclude_fasta : str or Path, optional
            Path to a FASTA file whose sequences should be excluded.
        epitope_lengths : collection of int, optional
            Used to derive kmer range.
        min_kmer_length : int, optional
        max_kmer_length : int, optional
        germline_variants : GermlineProteomeOverlay, GermlineContext, or iterable of Variant, optional
            Patient germline variants whose non-excluded coding translations are
            overlaid into exact self-proteome membership.
        cta_selection_policy : str
            OncoRef CTA selection policy used when ``exclude_cta_genes=True``
            (default ``'cta_selection'``).
        """
        min_kmer_length, max_kmer_length = resolve_reference_kmer_lengths(
            min_kmer_length, max_kmer_length, epitope_lengths)

        if genome is None:
            return cls(
                None,
                min_kmer_length=min_kmer_length,
                max_kmer_length=max_kmer_length,
                germline_variants=germline_variants,
            )

        all_exclude_ids = {
            normalize_ensembl_gene_id(gene_id)
            for gene_id in (exclude_gene_ids or [])
        }

        cta_policy_token = None
        if exclude_cta_genes:
            cta_policy_token = _cta_selection_cache_token(cta_selection_policy)
            cta_gene_ids = cta_source_gene_ids_for_genome(
                genome, selection_policy=cta_selection_policy
            )
            all_exclude_ids.update(cta_gene_ids)

        # With no exclusions this is exactly the ordinary reference proteome;
        # reuse its disk/in-memory cache rather than rebuilding from transcripts.
        if exclude_cta_genes and not all_exclude_ids and not exclude_fasta:
            return cls(
                genome,
                min_kmer_length=min_kmer_length,
                max_kmer_length=max_kmer_length,
                germline_variants=germline_variants,
            )

        frozen_exclude_ids = frozenset(all_exclude_ids)
        identity_cache_key = None
        cache_key = None
        kmer_set = None

        if not exclude_fasta:
            from oncoref.gene_identity import GENE_IDENTITY_CONTRACT_VERSION
            genome_identity = ensembl_dataset_cache_identity(genome)
            if genome_identity is not None:
                identity_cache_key = (
                    GENE_IDENTITY_CONTRACT_VERSION,
                    "genome_identity",
                    genome_identity,
                    cta_policy_token,
                    frozen_exclude_ids,
                    min_kmer_length,
                    max_kmer_length,
                )
                with _filtered_kmer_set_cache_lock:
                    kmer_set = _filtered_kmer_set_cache.get(identity_cache_key)
                if kmer_set is None and extract_kmers is _DEFAULT_EXTRACT_KMERS:
                    if exclude_cta_genes:
                        logger.info(
                            "Excluding %d oncoref CTA source gene IDs (policy=%s)",
                            len(cta_gene_ids),
                            cta_selection_policy,
                        )
                    snapshot = _protein_source_snapshot(genome)
                    source_index = _protein_source_index(genome, snapshot)
                    kmer_set = SnapshotKmerIndex(
                        snapshot,
                        source_index,
                        min_kmer_length,
                        max_kmer_length,
                        frozen_exclude_ids,
                    )

        if kmer_set is None:
            if exclude_cta_genes:
                logger.info(
                    "Excluding %d oncoref CTA source gene IDs (policy=%s)",
                    len(cta_gene_ids),
                    cta_selection_policy,
                )
            proteins = genome_protein_dict(
                genome, exclude_gene_ids=all_exclude_ids)
            if not exclude_fasta:
                from oncoref.gene_identity import GENE_IDENTITY_CONTRACT_VERSION
                cache_key = (
                    GENE_IDENTITY_CONTRACT_VERSION,
                    _protein_content_digest(proteins),
                    cta_policy_token,
                    frozen_exclude_ids,
                    min_kmer_length,
                    max_kmer_length,
                )
                with _filtered_kmer_set_cache_lock:
                    kmer_set = _filtered_kmer_set_cache.get(cache_key)

        if kmer_set is None:
            if exclude_fasta:
                exclude_seqs = set(_read_fasta(exclude_fasta).values())
                before = len(proteins)
                proteins = {
                    tid: seq for tid, seq in proteins.items()
                    if seq not in exclude_seqs
                }
                logger.info(
                    "Excluded %d proteins matching FASTA %s",
                    before - len(proteins), exclude_fasta)

            kmer_set = extract_kmers(
                set(proteins.values()), min_kmer_length, max_kmer_length)

        if not exclude_fasta:
            with _filtered_kmer_set_cache_lock:
                if identity_cache_key is not None:
                    _filtered_kmer_set_cache[identity_cache_key] = kmer_set
                if cache_key is not None:
                    _filtered_kmer_set_cache[cache_key] = kmer_set

        obj = cls.__new__(cls)
        obj.genome = genome
        obj.min_kmer_length = min_kmer_length
        obj.max_kmer_length = max_kmer_length
        obj._kmer_set = kmer_set
        overlay = GermlineProteomeOverlay.from_variants(
            germline_variants, max_kmer_length=max_kmer_length
        )
        obj._germline_kmer_set = (
            overlay.kmers(min_kmer_length, max_kmer_length, frozen_exclude_ids)
            if overlay is not None
            else frozenset()
        )
        obj.excluded_gene_ids = frozen_exclude_ids
        return obj

    def contains(self, peptide: str) -> bool:
        """
        Check if a peptide sequence exists in the reference proteome (or
        overlaid patient germline proteome).

        Parameters
        ----------
        peptide : str
            Peptide sequence to check

        Returns
        -------
        bool
            True if the peptide exists in the reference or patient germline proteome
        """
        return peptide in self._kmer_set or peptide in self._germline_kmer_set


def _read_fasta(path):
    """Stream FASTA records, retaining first-token IDs with last duplicate winning."""
    records = {}
    header = None
    chunks = []
    with open(path, "r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line[0] == ";":
                continue
            if line[0] == ">":
                if header is not None:
                    records[header.split()[0]] = "".join(chunks)
                header = line[1:]
                chunks = []
            elif header is not None:
                chunks.append(line)
    if header is not None:
        records[header.split()[0]] = "".join(chunks)
    return records


_DEFAULT_LOAD_KMER_SET_INDEX = load_kmer_set_index
_DEFAULT_EXTRACT_KMERS = extract_kmers
