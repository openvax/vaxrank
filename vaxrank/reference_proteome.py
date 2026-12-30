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

import bisect
import gzip
import hashlib
import importlib.metadata
import json
import logging
import mmap
import os
from pathlib import Path
import pickle
import shutil
import sys
import tempfile
import threading
import time
import weakref
from collections import OrderedDict
from collections.abc import Sequence, Set as AbstractSet
from functools import lru_cache
from typing import Any, Iterable, Optional, TypeVar, cast

import msgspec
import numpy as np
from pyensembl import Genome, normalize_ensembl_id
from pyensembl.transcript import format_versioned_id
from .compact_kmer_index import (
    COMPACT_INDEX_MAGIC,
    MMAP_INDEX_FORMAT,
    CompactKmerIndex,
    _fsync_file,
    _open_readonly_mmap,
)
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
SOURCE_PROTEOME_MMAP_FORMAT = "vaxrank.source_proteome_mmap.v1"
CTA_GENE_IDS_CACHE_FORMAT = "vaxrank.cta_gene_ids.v1"
SOURCE_FILE_DIGESTS_FILENAME = "source_file_digests_v1.json"
_RACILY_CLEAN_MTIME_WINDOW_NS = 2_000_000_000
_ONCOREF_ENV_KEYS = (
    "ONCOREF_DATA_DIR",
    "ONCOREF_CACHE_DIR",
    "ONCOREF_TARGET_SELECTION_PATH",
    "ONCOREF_ANTIGENS_PATH",
)


def _oncoref_env_fingerprint() -> str:
    payload = {key: os.environ.get(key, "") for key in _ONCOREF_ENV_KEYS}
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()[:16]


def _oncoref_cta_functions_unpatched() -> bool:
    mod = sys.modules.get("oncoref")
    if mod is None:
        return True
    gene_identity = getattr(mod, "gene_identity", None)
    if gene_identity is None:
        return False
    fn_ids = getattr(mod, "cta_annotation_gene_ids", None)
    fn_ident = getattr(mod, "cta_annotation_gene_identities", None)
    return (
        fn_ids is getattr(gene_identity, "cta_annotation_gene_ids", None)
        and fn_ident is getattr(gene_identity, "cta_annotation_gene_identities", None)
        and getattr(fn_ids, "__module__", "") == "oncoref.gene_identity"
        and getattr(fn_ident, "__module__", "") == "oncoref.gene_identity"
    )


def _installed_oncoref_version() -> Optional[str]:
    mod = sys.modules.get("oncoref")
    if mod is not None:
        ver = getattr(mod, "__version__", None)
        if ver:
            return str(ver)
    try:
        return importlib.metadata.version("oncoref")
    except importlib.metadata.PackageNotFoundError:
        return None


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
_cta_gene_ids_meta_cache: dict[tuple[str, str], tuple[tuple[str, str, str], int]] = {}
_cta_gene_ids_cache_lock = threading.Lock()


def _cta_gene_ids_disk_cache_path(
    dataset_identity: str,
    oncoref_version: str,
    selection_policy: str,
    env_fingerprint: str,
) -> Path:
    safe_ver = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in oncoref_version)
    safe_pol = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in selection_policy)
    filename = f"cta_genes_v1_{safe_pol}_{safe_ver}_{env_fingerprint}_{dataset_identity}.json"
    return Path(get_cache_dir()) / filename


def _read_cta_gene_ids_disk_cache(
    path: Path,
    *,
    dataset_identity: str,
    oncoref_version: str,
    selection_policy: str,
    env_fingerprint: str,
) -> Optional[tuple[frozenset[str], tuple[str, str, str], int]]:
    if not path.is_file():
        return None
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    if (
        not isinstance(payload, dict)
        or payload.get("format") != CTA_GENE_IDS_CACHE_FORMAT
        or payload.get("dataset_identity") != dataset_identity
        or payload.get("oncoref_version") != oncoref_version
        or payload.get("selection_policy") != selection_policy
        or payload.get("env_fingerprint") != env_fingerprint
    ):
        return None
    raw_ids = payload.get("gene_ids")
    raw_token = payload.get("policy_token")
    contract_ver = payload.get("gene_identity_contract_version")
    if (
        not isinstance(raw_ids, list)
        or not all(isinstance(g, str) for g in raw_ids)
        or not isinstance(raw_token, list)
        or len(raw_token) != 3
        or not all(isinstance(t, str) for t in raw_token)
        or not isinstance(contract_ver, int)
    ):
        return None
    return (
        frozenset(raw_ids),
        (raw_token[0], raw_token[1], raw_token[2]),
        contract_ver,
    )


def _write_json_atomic(path: Path, payload: dict[str, Any], *, prefix: str) -> None:
    parent = path.parent
    tmp_path: Optional[str] = None
    try:
        parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(
            dir=str(parent),
            prefix=prefix,
            suffix=".part",
            delete=False,
        ) as handle:
            tmp_path = handle.name
            handle.write(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8"))
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp_path, path)
        tmp_path = None
    except OSError as error:
        logger.debug("Skipping disk cache write to %s: %s", path, error)
    finally:
        if tmp_path is not None:
            try:
                os.unlink(tmp_path)
            except OSError:
                pass


def cta_source_gene_ids_for_genome(
    genome,
    *,
    selection_policy: str = "cta_selection",
    force_reload: bool = False,
) -> frozenset[str]:
    """Human annotation-bound CTA exclusions scoped to current OncoRef selection.

    Other hosts need mapped species-specific host-reference evidence. Legacy
    blanket exclusions are opt-in via ``selection_policy='legacy'``.
    """
    from .input_scope import InputScope, resolve_host_scope
    if resolve_host_scope(InputScope(), genome).host_taxon_id != 9606:
        raise ValueError('Human CTA source exclusions require a human reference; '
                         'use mapped species-specific host-reference evidence')

    unmodified_genome = _unwrap_unmodified_pyensembl_genome(genome) is not None
    unpatched_oncoref = _oncoref_cta_functions_unpatched()
    dataset_identity = (
        ensembl_dataset_cache_identity(genome)
        if unpatched_oncoref and unmodified_genome
        else None
    )
    oncoref_ver = _installed_oncoref_version() if dataset_identity is not None else None
    env_fp = _oncoref_env_fingerprint() if dataset_identity is not None else ""
    fast_key = (
        (dataset_identity, selection_policy, oncoref_ver, env_fp)
        if dataset_identity is not None and oncoref_ver is not None
        else None
    )

    if (
        dataset_identity is not None
        and oncoref_ver is not None
        and fast_key is not None
        and not force_reload
    ):
        with _cta_gene_ids_cache_lock:
            cached = _cta_gene_ids_cache.get(fast_key)
        if cached is not None:
            return cached
        disk_path = _cta_gene_ids_disk_cache_path(
            dataset_identity, oncoref_ver, selection_policy, env_fp
        )
        disk_hit = _read_cta_gene_ids_disk_cache(
            disk_path,
            dataset_identity=dataset_identity,
            oncoref_version=oncoref_ver,
            selection_policy=selection_policy,
            env_fingerprint=env_fp,
        )
        if disk_hit is not None:
            gene_ids, policy_token, contract_ver = disk_hit
            with _cta_gene_ids_cache_lock:
                _cta_gene_ids_cache[fast_key] = gene_ids
                _cta_gene_ids_meta_cache[(dataset_identity, selection_policy)] = (
                    policy_token,
                    contract_ver,
                )
            return gene_ids

    import oncoref
    from oncoref.gene_identity import GENE_IDENTITY_CONTRACT_VERSION
    from .cta_targeting import load_cta_selection, load_selection_index

    unpatched_oncoref = _oncoref_cta_functions_unpatched()
    if not unpatched_oncoref:
        dataset_identity = None
        fast_key = None

    policy_token = None
    if dataset_identity is not None:
        policy_token = _cta_selection_cache_token(selection_policy)
        token_key = (dataset_identity, selection_policy, policy_token)
        if not force_reload:
            with _cta_gene_ids_cache_lock:
                cached = _cta_gene_ids_cache.get(token_key)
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
    if dataset_identity is not None and policy_token is not None:
        token_key = (dataset_identity, selection_policy, policy_token)
        with _cta_gene_ids_cache_lock:
            _cta_gene_ids_cache[token_key] = result
            if fast_key is not None:
                _cta_gene_ids_cache[fast_key] = result
            _cta_gene_ids_meta_cache[(dataset_identity, selection_policy)] = (
                policy_token,
                int(GENE_IDENTITY_CONTRACT_VERSION),
            )
        if oncoref_ver is not None:
            disk_path = _cta_gene_ids_disk_cache_path(
                dataset_identity, oncoref_ver, selection_policy, env_fp
            )
            _write_json_atomic(
                disk_path,
                {
                    "format": CTA_GENE_IDS_CACHE_FORMAT,
                    "dataset_identity": dataset_identity,
                    "oncoref_version": oncoref_ver,
                    "selection_policy": selection_policy,
                    "env_fingerprint": env_fp,
                    "policy_token": list(policy_token),
                    "gene_identity_contract_version": int(GENE_IDENTITY_CONTRACT_VERSION),
                    "gene_ids": sorted(result),
                },
                prefix=".tmp-cta-genes-",
            )
    return result

_CacheKey = TypeVar("_CacheKey")
_CacheValue = TypeVar("_CacheValue")


class BoundedCache(OrderedDict[_CacheKey, _CacheValue]):
    """LRU dict with a fixed maximum entry count to bound in-memory proteome caches.

    Callers hold the cache's ``threading.Lock`` around lookups and updates.
    """

    def __init__(self, maxsize: int) -> None:
        if maxsize < 1:
            raise ValueError("maxsize must be >= 1")
        super().__init__()
        self.maxsize = maxsize

    def get(self, key: Any, default: Any = None) -> Any:
        if key in self:
            typed_key = cast(_CacheKey, key)
            self.move_to_end(typed_key)
            return super().__getitem__(typed_key)
        return default

    def __getitem__(self, key: _CacheKey) -> _CacheValue:
        value = super().__getitem__(key)
        self.move_to_end(key)
        return value

    def __setitem__(self, key: _CacheKey, value: _CacheValue) -> None:
        super().__setitem__(key, value)
        self.move_to_end(key)
        while len(self) > self.maxsize:
            self.popitem(last=False)


# In-memory cache for loaded kmer indexes to avoid repeated disk reads.
# Bounded so switching across multiple Ensembl releases does not accumulate
# every genome's proteome index in RAM simultaneously.
# Key: (content identity, min_len, max_len) -> AbstractSet[str]
_kmer_set_cache: BoundedCache[tuple, AbstractSet[str]] = BoundedCache(maxsize=2)
_kmer_set_cache_lock = threading.Lock()

# Filtered indexes are shared within a run. Their keys describe the retained
# protein content and filtering policy, so equivalent inputs can share work
# while distinct genome objects or releases cannot contaminate one another.
_filtered_kmer_set_cache: BoundedCache[tuple, AbstractSet[str]] = BoundedCache(maxsize=3)
_filtered_kmer_set_cache_lock = threading.Lock()

# Protein/source snapshots avoid reconstructing every pyensembl Transcript for
# each antigen. Only concrete pyensembl genomes are cached, using their public
# serialized definition and resolved local source-file identities.
_annotated_protein_records_cache: BoundedCache[str, tuple] = BoundedCache(maxsize=2)
_annotated_protein_records_cache_lock = threading.Lock()
_protein_source_snapshot_cache: BoundedCache[str, Any] = BoundedCache(maxsize=2)
_protein_source_snapshot_cache_lock = threading.Lock()
_protein_source_index_cache: BoundedCache[str, CompactKmerIndex] = BoundedCache(maxsize=2)
_protein_source_index_cache_lock = threading.Lock()
# Per-instance isolation for standard pyensembl Genomes whose ``transcripts``
# attribute has been monkeypatched on a single instance (never shared with
# unmodified genomes or persisted to disk).
_custom_protein_source_snapshot_cache: weakref.WeakKeyDictionary[Any, tuple[str, Any, Any]] = (
    weakref.WeakKeyDictionary()
)
_custom_protein_source_index_cache: weakref.WeakKeyDictionary[Any, tuple[str, int, CompactKmerIndex]] = (
    weakref.WeakKeyDictionary()
)
_custom_filtered_kmer_set_cache: weakref.WeakKeyDictionary[Any, dict[tuple, AbstractSet[str]]] = (
    weakref.WeakKeyDictionary()
)

# Source-file digests make dataset identities independent of installation
# paths. File metadata avoids re-reading multi-gigabyte Ensembl inputs when
# they have not changed.
_ensembl_source_digest_cache: dict[tuple, str] = {}
_ensembl_source_digest_cache_lock = threading.Lock()
_disk_source_digest_loaded_path: Optional[str] = None
_disk_source_digests: dict[str, str] = {}
_disk_source_digests_lock = threading.Lock()


def _source_digest_entry_key(resolved_path: str, stat: os.stat_result) -> str:
    return f"{resolved_path}|{stat.st_dev}|{stat.st_ino}|{stat.st_size}|{stat.st_mtime_ns}"


def _read_disk_source_digests_file(digest_path: str) -> dict[str, str]:
    if not os.path.isfile(digest_path):
        return {}
    try:
        raw = json.loads(Path(digest_path).read_text(encoding="utf-8"))
        if isinstance(raw, dict) and isinstance(raw.get("digests"), dict):
            return {
                str(k): str(v)
                for k, v in raw["digests"].items()
                if isinstance(k, str) and isinstance(v, str)
            }
    except (OSError, json.JSONDecodeError):
        return {}
    return {}


def _load_disk_source_digests(cache_dir: str) -> dict[str, str]:
    global _disk_source_digest_loaded_path, _disk_source_digests
    digest_path = os.path.join(cache_dir, SOURCE_FILE_DIGESTS_FILENAME)
    with _disk_source_digests_lock:
        if _disk_source_digest_loaded_path == digest_path:
            return _disk_source_digests
        loaded = _read_disk_source_digests_file(digest_path)
        _disk_source_digest_loaded_path = digest_path
        _disk_source_digests = loaded
        return loaded


def _persist_disk_source_digests(cache_dir: str, new_entries: dict[str, str], *, create_dir: bool = False) -> None:
    global _disk_source_digest_loaded_path, _disk_source_digests
    if not new_entries:
        return
    if not create_dir and not os.path.isdir(cache_dir):
        return
    digest_path = Path(cache_dir) / SOURCE_FILE_DIGESTS_FILENAME
    digest_path_str = str(digest_path)
    with _disk_source_digests_lock:
        existing = (
            _disk_source_digests
            if _disk_source_digest_loaded_path == digest_path_str
            else _read_disk_source_digests_file(digest_path_str)
        )
        merged = dict(existing)
        merged.update(new_entries)
        _disk_source_digests = merged
        _disk_source_digest_loaded_path = digest_path_str
    _write_json_atomic(
        digest_path,
        {"format": "vaxrank.source_file_digests.v1", "digests": merged},
        prefix=".tmp-file-digests-",
    )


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
    cache_dir = get_cache_dir()
    disk_digests = _load_disk_source_digests(cache_dir) if os.path.isdir(cache_dir) else {}
    now_ns = time.time_ns()
    newly_computed_disk_digests: dict[str, str] = {}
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
                is_racily_clean = (now_ns - stat.st_mtime_ns) >= _RACILY_CLEAN_MTIME_WINDOW_NS
                disk_key = _source_digest_entry_key(resolved_path, stat)
                if is_racily_clean:
                    source_digest = disk_digests.get(disk_key)
                if source_digest is None:
                    source_digest = file_sha256(resolved_path)
                    if is_racily_clean:
                        newly_computed_disk_digests[disk_key] = source_digest
                with _ensembl_source_digest_cache_lock:
                    _ensembl_source_digest_cache[digest_key] = source_digest
            files.append((stat.st_size, source_digest))
    except OSError:
        return None
    if newly_computed_disk_digests:
        _persist_disk_source_digests(cache_dir, newly_computed_disk_digests, create_dir=False)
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
    global _disk_source_digest_loaded_path, _disk_source_digests
    for lock, cache in (
        (_kmer_set_cache_lock, _kmer_set_cache),
        (_filtered_kmer_set_cache_lock, _filtered_kmer_set_cache),
        (_filtered_kmer_set_cache_lock, _custom_filtered_kmer_set_cache),
        (_annotated_protein_records_cache_lock, _annotated_protein_records_cache),
        (_protein_source_snapshot_cache_lock, _protein_source_snapshot_cache),
        (_protein_source_snapshot_cache_lock, _custom_protein_source_snapshot_cache),
        (_protein_source_index_cache_lock, _protein_source_index_cache),
        (_protein_source_index_cache_lock, _custom_protein_source_index_cache),
        (_ensembl_source_digest_cache_lock, _ensembl_source_digest_cache),
        (_cta_gene_ids_cache_lock, _cta_gene_ids_cache),
        (_cta_gene_ids_cache_lock, _cta_gene_ids_meta_cache),
    ):
        with lock:
            cache.clear()
    with _disk_source_digests_lock:
        _disk_source_digest_loaded_path = None
        _disk_source_digests = {}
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


def unmodified_genome_cache_identity(genome) -> Optional[str]:
    """Return a shared cache identity only for concrete unmodified pyensembl genomes.

    Custom ``Genome`` subclasses that override ``transcripts()`` and instances
    with a monkeypatched ``transcripts`` attribute return ``None`` so they can
    neither read nor poison global in-memory or on-disk proteome caches.
    """
    if _unwrap_unmodified_pyensembl_genome(genome) is None:
        return None
    return ensembl_dataset_cache_identity(genome)


def _instance_patched_transcripts_override(genome) -> Optional[tuple[bool, Any]]:
    """Detect a standard pyensembl Genome with only an instance-level ``transcripts`` patch."""
    from varcode.genome import Genome as VarcodeGenome

    raw = genome._ensembl if isinstance(genome, VarcodeGenome) else genome
    if not isinstance(raw, Genome) or type(raw).transcripts is not Genome.transcripts:
        return None
    outer_dict = getattr(genome, "__dict__", {})
    raw_dict = getattr(raw, "__dict__", {})
    if "transcripts" in outer_dict:
        return True, outer_dict["transcripts"]
    if "transcripts" in raw_dict:
        return True, raw_dict["transcripts"]
    return None


def read_annotated_protein_records(genome) -> tuple[tuple[str, str, str, str, str, str], ...]:
    """Return ``(transcript_id, gene_id, protein_id, gene_name, biotype, protein_sequence)`` records.

    For concrete unmodified :class:`pyensembl.Genome` instances, reads the SQLite
    annotation tables in bulk and joins against ``protein_sequences`` in memory,
    avoiding hundreds of thousands of per-transcript ORM queries while preserving
    exact translation provenance. Falls back to iterating ``genome.transcripts()``
    for mock or customized genomes.
    """
    cache_key = unmodified_genome_cache_identity(genome)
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
                        seq = (
                            fasta_dict.get(format_versioned_id(pid, pver))
                            if pver is not None
                            else None
                        )
                        if seq is None:
                            seq = fasta_dict.get(pid)
                        if seq is None and pid.startswith("ENS") and "." in pid:
                            normalized_pid = normalize_ensembl_id(pid, preserve_par_y=True)
                            if normalized_pid != pid:
                                seq = fasta_dict.get(normalized_pid)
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


class DiskProteinSourceSnapshot(Sequence):
    """Mmap-backed lazy sequence of ``(protein_sequence, tuple[SelfReferenceSource, ...])``.

    Avoids materializing ~112,000 ``SelfReferenceSource`` objects or decoding
    unused protein strings on startup; entries are materialized on demand only
    when matched by :attr:`source_index`.
    """

    __slots__ = (
        "source_index",
        "_sources_buf",
        "_source_offsets",
        "_decoded_sources",
        "_n_entries",
    )

    def __init__(
        self,
        source_index: CompactKmerIndex,
        sources_buf: bytes | mmap.mmap,
        source_offsets: np.ndarray,
    ):
        self.source_index = source_index
        self._sources_buf = sources_buf
        self._source_offsets = source_offsets
        self._decoded_sources: dict[int, tuple[SelfReferenceSource, ...]] = {}
        self._n_entries = max(0, int(len(source_offsets)) - 1)

    def __len__(self) -> int:
        return self._n_entries

    def __bool__(self) -> bool:
        return self._n_entries > 0

    def sources_at(self, entry_idx: int) -> tuple[SelfReferenceSource, ...]:
        """Return ``SelfReferenceSource`` records for 0-based ``entry_idx``."""
        if entry_idx < 0:
            entry_idx += self._n_entries
        if entry_idx < 0 or entry_idx >= self._n_entries:
            raise IndexError(entry_idx)
        cached = self._decoded_sources.get(entry_idx)
        if cached is not None:
            return cached
        lo = int(self._source_offsets[entry_idx])
        hi = int(self._source_offsets[entry_idx + 1])
        rows = msgspec.json.decode(self._sources_buf[lo:hi])
        decoded = tuple(
            SelfReferenceSource(
                gene_id=row[0],
                transcript_id=row[1],
                protein_id=row[2],
                gene_name=row[3],
                species=row[4],
                transcript_biotype=row[5],
                reference_entry=row[6],
            )
            for row in rows
        )
        self._decoded_sources[entry_idx] = decoded
        return decoded

    def __getitem__(self, idx):
        if isinstance(idx, slice):
            return tuple(self[i] for i in range(*idx.indices(self._n_entries)))
        if idx < 0:
            idx += self._n_entries
        if idx < 0 or idx >= self._n_entries:
            raise IndexError(idx)
        return (self.source_index.entry_sequence(idx), self.sources_at(idx))

    def __iter__(self):
        for i in range(self._n_entries):
            yield (self.source_index.entry_sequence(i), self.sources_at(i))


def source_proteome_cache_dir(genome) -> Optional[Path]:
    """Return the disk cache directory for a concrete unmodified genome's mmap source proteome."""
    identity = unmodified_genome_cache_identity(genome)
    if identity is None:
        return None
    return Path(get_cache_dir()) / f"source_proteome_v1_{REFERENCE_TRANSLATION_POLICY}_{identity}"


def save_source_proteome_cache(
    directory: str | os.PathLike[str],
    snapshot: Sequence,
    source_index: CompactKmerIndex,
    *,
    dataset_identity: str,
    force: bool = False,
) -> Path:
    """Persist ``snapshot`` and its paired ``source_index`` atomically for mmap loads."""
    target = Path(directory)
    parent = target.parent
    parent.mkdir(parents=True, exist_ok=True)
    if target.exists() and not force:
        try:
            load_source_proteome_cache(target, expected_identity=dataset_identity)
            return target
        except (OSError, ValueError):
            pass

    tmp_dir = Path(tempfile.mkdtemp(prefix=".tmp-source-proteome-", dir=str(parent)))
    try:
        source_index.save_mmap_dir(tmp_dir / "index", force=True)

        sources_path = tmp_dir / "sources.bin"
        n_entries = len(snapshot)
        offsets = np.empty(n_entries + 1, dtype=np.uint64)
        offsets[0] = 0
        digest = hashlib.sha256()
        cursor = 0
        with open(sources_path, "wb") as handle:
            for i in range(n_entries):
                sources = (
                    snapshot.sources_at(i)
                    if isinstance(snapshot, DiskProteinSourceSnapshot)
                    else snapshot[i][1]
                )
                encoded = msgspec.json.encode([
                    [
                        s.gene_id,
                        s.transcript_id,
                        s.protein_id,
                        s.gene_name,
                        s.species,
                        s.transcript_biotype,
                        s.reference_entry,
                    ]
                    for s in sources
                ])
                handle.write(encoded)
                digest.update(encoded)
                cursor += len(encoded)
                offsets[i + 1] = cursor
            handle.flush()
            os.fsync(handle.fileno())

        offsets_path = tmp_dir / "source_offsets.npy"
        np.save(offsets_path, offsets, allow_pickle=False)
        _fsync_file(offsets_path)

        manifest = {
            "format": SOURCE_PROTEOME_MMAP_FORMAT,
            "policy": REFERENCE_TRANSLATION_POLICY,
            "dataset_identity": dataset_identity,
            "n_entries": n_entries,
            "sources_file_bytes": cursor,
            "sources_sha256": digest.hexdigest(),
            "source_offsets_file_bytes": offsets_path.stat().st_size,
        }
        manifest_path = tmp_dir / "snapshot_manifest.json"
        with open(manifest_path, "wb") as handle:
            handle.write(json.dumps(manifest, sort_keys=True, indent=2).encode("utf-8"))
            handle.flush()
            os.fsync(handle.fileno())

        if target.exists():
            if not force:
                try:
                    load_source_proteome_cache(target, expected_identity=dataset_identity)
                    shutil.rmtree(tmp_dir, ignore_errors=True)
                    return target
                except (OSError, ValueError):
                    pass
            backup = Path(tempfile.mkdtemp(prefix=".old-source-proteome-", dir=str(parent)))
            backup.rmdir()
            try:
                os.rename(target, backup)
                os.rename(tmp_dir, target)
            except OSError:
                if not target.exists() and backup.exists():
                    try:
                        os.rename(backup, target)
                    except OSError:
                        pass
                raise
            else:
                shutil.rmtree(backup, ignore_errors=True)
        else:
            try:
                os.rename(tmp_dir, target)
            except OSError:
                if target.exists():
                    load_source_proteome_cache(target, expected_identity=dataset_identity)
                    shutil.rmtree(tmp_dir, ignore_errors=True)
                    return target
                raise
        return target
    except BaseException:
        shutil.rmtree(tmp_dir, ignore_errors=True)
        raise


def load_source_proteome_cache(
    directory: str | os.PathLike[str],
    *,
    expected_identity: Optional[str] = None,
    verify_checksum: bool = False,
) -> DiskProteinSourceSnapshot:
    """Open a persisted mmap source-proteome directory in milliseconds."""
    root = Path(directory)
    manifest_path = root / "snapshot_manifest.json"
    if not manifest_path.is_file():
        raise ValueError(f"Missing source-proteome manifest: {manifest_path}")
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise ValueError(f"Corrupt source-proteome manifest {manifest_path}: {error}") from error
    if (
        not isinstance(manifest, dict)
        or manifest.get("format") != SOURCE_PROTEOME_MMAP_FORMAT
        or manifest.get("policy") != REFERENCE_TRANSLATION_POLICY
    ):
        raise ValueError(f"Incompatible source-proteome cache format in {manifest_path}")
    if expected_identity is not None and manifest.get("dataset_identity") != expected_identity:
        raise ValueError(
            f"Source-proteome cache identity mismatch in {manifest_path}: "
            f"expected {expected_identity}, got {manifest.get('dataset_identity')}"
        )

    n_entries = int(manifest["n_entries"])
    expected_sources_bytes = int(manifest["sources_file_bytes"])
    sources_path = root / "sources.bin"
    if not sources_path.is_file() or sources_path.stat().st_size != expected_sources_bytes:
        raise ValueError(f"Truncated or missing source metadata file: {sources_path}")
    if verify_checksum:
        if file_sha256(str(sources_path)) != manifest.get("sources_sha256"):
            raise ValueError(f"Corrupt source metadata SHA-256 mismatch: {sources_path}")

    offsets_path = root / "source_offsets.npy"
    if not offsets_path.is_file() or offsets_path.stat().st_size != int(
        manifest["source_offsets_file_bytes"]
    ):
        raise ValueError(f"Truncated or missing source offsets array: {offsets_path}")
    source_offsets = np.load(offsets_path, mmap_mode="r", allow_pickle=False)
    if source_offsets.ndim != 1 or len(source_offsets) != n_entries + 1:
        raise ValueError(f"Corrupt source_offsets shape in {offsets_path}")
    if int(source_offsets[0]) != 0 or int(source_offsets[-1]) != expected_sources_bytes:
        raise ValueError(f"Inconsistent source_offsets bounds in {offsets_path}")

    source_index = CompactKmerIndex.load_mmap_dir(
        root / "index",
        expected_min_len=1,
        expected_max_len=1 << 30,
        verify_checksum=verify_checksum,
    )
    if source_index.num_entries() != n_entries:
        raise ValueError(
            f"Source-proteome entry count mismatch in {root}: "
            f"index has {source_index.num_entries()}, manifest has {n_entries}"
        )
    sources_buf = _open_readonly_mmap(sources_path)
    return DiskProteinSourceSnapshot(source_index, sources_buf, source_offsets)


class SnapshotKmerIndex(AbstractSet):
    """Read-only k-mer set view sharing one proteome ``CompactKmerIndex`` across policies.

    Avoids building separate 4-mer inverted indexes for full vs. CTA-excluded
    proteomes or distinct ``(min_len, max_len)`` bounds while preserving exact
    membership semantics.
    """

    __slots__ = ("_snapshot", "_source_index", "min_len", "max_len", "_exclude_gene_ids")

    def __init__(
        self,
        snapshot: Sequence,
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

    def __bool__(self) -> bool:
        """Fast truthiness check without materializing all k-mers via ``__len__``."""
        if not self._snapshot or self.min_len > self.max_len or self.max_len <= 0:
            return False
        effective_min = max(1, self.min_len)
        starts = self._source_index._ensure_entry_starts()
        n_entries = len(starts)
        if n_entries == 0:
            return False
        total_len = self._source_index.haystack_bytes
        excluded = self._exclude_gene_ids
        snapshot = self._snapshot
        use_fast_sources = isinstance(snapshot, DiskProteinSourceSnapshot)
        for idx in range(n_entries):
            start = int(starts[idx])
            end = int(starts[idx + 1]) - 1 if idx + 1 < n_entries else total_len
            if end - start < effective_min:
                continue
            if not excluded:
                return True
            sources = snapshot.sources_at(idx) if use_fast_sources else snapshot[idx][1]
            if any(s.gene_id not in excluded for s in sources):
                return True
        return False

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
        use_fast_sources = isinstance(snapshot, DiskProteinSourceSnapshot)
        for idx in indices:
            sources = snapshot.sources_at(idx) if use_fast_sources else snapshot[idx][1]
            for source in sources:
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


def _build_in_memory_protein_source_snapshot(genome) -> tuple:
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
                ),
            )),
        )
        for sequence, sources in sorted(sources_by_sequence.items())
    )


def _protein_source_snapshot(genome, *, force_rebuild: bool = False):
    """Return every annotated protein sequence and its source biotypes.

    NMD/NSD, IG/TR and LoF labels do not erase an available reference sequence.
    Membership here establishes neither expression nor antigen presentation.
    For concrete unmodified pyensembl genomes, reads/persists an mmap disk cache
    under ``VAXRANK_REF_PEPTIDES_DIR`` so subsequent processes start in milliseconds.
    """
    shared_key = unmodified_genome_cache_identity(genome)
    if shared_key is not None:
        if not force_rebuild:
            with _protein_source_snapshot_cache_lock:
                cached = _protein_source_snapshot_cache.get(shared_key)
            if cached is not None:
                return cached

            disk_dir = Path(get_cache_dir()) / f"source_proteome_v1_{REFERENCE_TRANSLATION_POLICY}_{shared_key}"
            if disk_dir.is_dir():
                try:
                    disk_snapshot = load_source_proteome_cache(
                        disk_dir, expected_identity=shared_key
                    )
                except (OSError, ValueError) as error:
                    logger.warning(
                        "Rejecting incomplete or corrupt source-proteome cache %s (%s); rebuilding.",
                        disk_dir,
                        error,
                    )
                else:
                    with _protein_source_snapshot_cache_lock:
                        _protein_source_snapshot_cache[shared_key] = disk_snapshot
                    with _protein_source_index_cache_lock:
                        _protein_source_index_cache[shared_key] = disk_snapshot.source_index
                    return disk_snapshot

        snapshot: Any = _build_in_memory_protein_source_snapshot(genome)
        for sequence, _ in snapshot:
            if "\x00" in sequence:
                raise ValueError("Protein sequence contains NUL byte")
        haystack = b"\x00".join(sequence.encode("utf-8") for sequence, _ in snapshot)
        index = CompactKmerIndex(haystack, min_len=1, max_len=1 << 30)
        disk_dir = Path(get_cache_dir()) / f"source_proteome_v1_{REFERENCE_TRANSLATION_POLICY}_{shared_key}"
        try:
            save_source_proteome_cache(
                disk_dir,
                snapshot,
                index,
                dataset_identity=shared_key,
                force=force_rebuild,
            )
            disk_snapshot = load_source_proteome_cache(
                disk_dir, expected_identity=shared_key
            )
            snapshot = disk_snapshot
            index = disk_snapshot.source_index
            # Now that the cache dir exists, persist source-file digests so cold
            # restarts don't re-hash multi-GB Ensembl inputs either.
            _cache_genome_source_digests(genome)
        except (OSError, ValueError) as error:
            logger.debug(
                "Could not persist mmap source-proteome cache to %s (%s); continuing in memory.",
                disk_dir,
                error,
            )
        with _protein_source_snapshot_cache_lock:
            _protein_source_snapshot_cache[shared_key] = snapshot
        with _protein_source_index_cache_lock:
            _protein_source_index_cache[shared_key] = index
        return snapshot

    patched_info = _instance_patched_transcripts_override(genome)
    custom_key = ensembl_dataset_cache_identity(genome) if patched_info is not None else None
    if custom_key is not None and patched_info is not None:
        _, instance_fn = patched_info
        if not force_rebuild:
            with _protein_source_snapshot_cache_lock:
                entry = _custom_protein_source_snapshot_cache.get(genome)
            if entry is not None and entry[0] == custom_key and entry[1] is instance_fn:
                return entry[2]
        snapshot = _build_in_memory_protein_source_snapshot(genome)
        try:
            with _protein_source_snapshot_cache_lock:
                _custom_protein_source_snapshot_cache[genome] = (
                    custom_key,
                    instance_fn,
                    snapshot,
                )
        except TypeError:
            pass
        return snapshot

    return _build_in_memory_protein_source_snapshot(genome)


def _cache_genome_source_digests(genome) -> None:
    """Persist racily-clean SHA-256 digests of ``genome`` source files if cached in memory."""
    cache_dir = get_cache_dir()
    if not os.path.isdir(cache_dir):
        return
    now_ns = time.time_ns()
    entries: dict[str, str] = {}
    with _ensembl_source_digest_cache_lock:
        for (resolved_path, st_dev, st_ino, st_size, st_mtime_ns), digest in _ensembl_source_digest_cache.items():
            if (now_ns - st_mtime_ns) >= _RACILY_CLEAN_MTIME_WINDOW_NS:
                entries[f"{resolved_path}|{st_dev}|{st_ino}|{st_size}|{st_mtime_ns}"] = digest
    if entries:
        _persist_disk_source_digests(cache_dir, entries, create_dir=False)


def _protein_source_index(genome, snapshot) -> CompactKmerIndex:
    """Return a CompactKmerIndex aligned 1-to-1 with ``snapshot`` entries."""
    if isinstance(snapshot, DiskProteinSourceSnapshot):
        return snapshot.source_index
    shared_key = unmodified_genome_cache_identity(genome)
    if shared_key is not None:
        with _protein_source_index_cache_lock:
            cached = _protein_source_index_cache.get(shared_key)
        if cached is not None:
            return cached
    patched_info = None if shared_key is not None else _instance_patched_transcripts_override(genome)
    custom_key = ensembl_dataset_cache_identity(genome) if patched_info is not None else None
    if custom_key is not None:
        with _protein_source_index_cache_lock:
            entry = _custom_protein_source_index_cache.get(genome)
        if entry is not None and entry[0] == custom_key and entry[1] == id(snapshot):
            return entry[2]
    for sequence, _ in snapshot:
        if "\x00" in sequence:
            raise ValueError("Protein sequence contains NUL byte")
    haystack = b"\x00".join(sequence.encode("utf-8") for sequence, _ in snapshot)
    index = CompactKmerIndex(haystack, min_len=1, max_len=1 << 30)
    if shared_key is not None:
        with _protein_source_index_cache_lock:
            _protein_source_index_cache[shared_key] = index
    elif custom_key is not None:
        try:
            with _protein_source_index_cache_lock:
                _custom_protein_source_index_cache[genome] = (custom_key, id(snapshot), index)
        except TypeError:
            pass
    return index


def _proteome_cache_total_bytes(
    source_dir: Path,
    cta_cache_path: Optional[str],
) -> int:
    total_bytes = 0
    for dirpath, _dirnames, filenames in os.walk(source_dir, followlinks=False):
        for name in filenames:
            try:
                total_bytes += os.lstat(os.path.join(dirpath, name)).st_size
            except OSError:
                pass
    if cta_cache_path and os.path.isfile(cta_cache_path):
        try:
            total_bytes += os.lstat(cta_cache_path).st_size
        except OSError:
            pass
    return total_bytes


def reference_proteome_cache_fingerprint(
    genomes: Iterable[Any],
    *,
    include_cta: bool = True,
    cta_selection_policy: str = "cta_selection",
) -> dict[str, Any]:
    """Compute a format- and data-input-based cache key fingerprint for installed genomes.

    Unlike source-file hashes, this fingerprint changes only when an on-disk
    index format/policy constant, platform byte order, Ensembl dataset content
    identity, or OncoRef CTA selection input changes.

    Parameters
    ----------
    genomes : iterable of pyensembl.Genome
        Concrete unmodified local pyensembl genomes whose cached reference
        proteomes will be stored together.
    include_cta : bool
        If True, include OncoRef CTA selection inputs whenever any supplied
        genome is human (taxon 9606).
    cta_selection_policy : str
        OncoRef CTA selection policy name (default ``'cta_selection'``).

    Returns
    -------
    dict[str, Any]
        Dictionary containing ``digest`` (64-hex SHA-256), ``short_digest``
        (24-hex prefix), and canonical ``payload``.
    """
    from .input_scope import InputScope, resolve_host_scope

    genome_entries: list[dict[str, Any]] = []
    has_human_cta = False
    for genome in genomes:
        raw = _unwrap_unmodified_pyensembl_genome(genome)
        identity = unmodified_genome_cache_identity(genome)
        if raw is None or identity is None:
            raise ValueError(
                "reference_proteome_cache_fingerprint requires concrete unmodified local "
                "pyensembl Genome instances with installed annotation and protein FASTA files."
            )
        species = str(getattr(getattr(raw, "species", None), "latin_name", "") or "")
        release = getattr(raw, "release", None)
        reference_name = str(getattr(raw, "reference_name", "") or "")
        genome_entries.append({
            "species": species,
            "release": release,
            "reference_name": reference_name,
            "dataset_identity": identity,
        })
        if include_cta and resolve_host_scope(InputScope(), raw).host_taxon_id == 9606:
            has_human_cta = True

    if not genome_entries:
        raise ValueError("reference_proteome_cache_fingerprint requires at least one genome.")

    genome_entries.sort(
        key=lambda item: (
            str(item["species"]),
            str(item["release"]),
            str(item["dataset_identity"]),
        )
    )

    payload: dict[str, Any] = {
        "byteorder": sys.byteorder,
        "reference_translation_policy": REFERENCE_TRANSLATION_POLICY,
        "source_proteome_mmap_format": SOURCE_PROTEOME_MMAP_FORMAT,
        "mmap_index_format": MMAP_INDEX_FORMAT,
        "compact_index_magic": COMPACT_INDEX_MAGIC.decode("ascii"),
        "genomes": genome_entries,
    }
    if has_human_cta:
        from oncoref import data_bundle as oncoref_data_bundle
        from oncoref.gene_identity import GENE_IDENTITY_CONTRACT_VERSION

        payload.update({
            "cta_gene_ids_cache_format": CTA_GENE_IDS_CACHE_FORMAT,
            "cta_selection_policy": cta_selection_policy,
            "cta_policy_token": list(_cta_selection_cache_token(cta_selection_policy)),
            "gene_identity_contract_version": int(GENE_IDENTITY_CONTRACT_VERSION),
            "oncoref_version": _installed_oncoref_version(),
            "oncoref_data_version": getattr(oncoref_data_bundle, "DATA_VERSION", None),
            "oncoref_source_matrix_version": getattr(
                oncoref_data_bundle, "SOURCE_MATRIX_VERSION", None
            ),
            "oncoref_env_fingerprint": _oncoref_env_fingerprint(),
        })

    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    digest = hashlib.sha256(canonical).hexdigest()
    return {
        "digest": digest,
        "short_digest": digest[:24],
        "payload": payload,
    }


def verify_reference_proteome_cache(
    genome,
    *,
    include_cta: bool = True,
    cta_selection_policy: str = "cta_selection",
    verify_checksum: bool = True,
) -> dict[str, Any]:
    """Verify an on-disk mmap reference-proteome cache without modifying disk.

    Validates the manifest format, translation-selection policy, Ensembl
    dataset content identity, mmap array shapes/bounds, optional SHA-256
    checksums, and (for human genomes when ``include_cta=True``) the OncoRef
    CTA exclusion cache format, policy token, and contract version.

    Parameters
    ----------
    genome : pyensembl.Genome
        Concrete unmodified local pyensembl genome.
    include_cta : bool
        If True and ``genome`` is human (taxon 9606), also verify the disk CTA
        exclusion gene-ID cache.
    cta_selection_policy : str
        OncoRef CTA selection policy name (default ``'cta_selection'``).
    verify_checksum : bool
        If True (default), verify SHA-256 digests of ``sources.bin`` and
        ``haystack.bin``.

    Returns
    -------
    dict[str, Any]
        Structured verification summary.
    """
    t0 = time.perf_counter()
    identity = unmodified_genome_cache_identity(genome)
    if identity is None:
        raise ValueError(
            "verify_reference_proteome_cache requires a concrete unmodified local pyensembl Genome "
            "with installed annotation and protein FASTA files."
        )
    source_dir = source_proteome_cache_dir(genome)
    if source_dir is None or not source_dir.is_dir():
        raise ValueError(f"Missing source-proteome cache directory: {source_dir}")

    snapshot = load_source_proteome_cache(
        source_dir,
        expected_identity=identity,
        verify_checksum=verify_checksum,
    )
    n_entries = len(snapshot)
    haystack_bytes = snapshot.source_index.haystack_bytes

    cta_cache_path: Optional[str] = None
    cta_gene_count: Optional[int] = None
    if include_cta:
        from .input_scope import InputScope, resolve_host_scope

        if resolve_host_scope(InputScope(), genome).host_taxon_id == 9606:
            from oncoref.gene_identity import GENE_IDENTITY_CONTRACT_VERSION

            oncoref_ver = _installed_oncoref_version()
            if oncoref_ver is None:
                raise ValueError("Cannot verify CTA cache: oncoref version is unavailable")
            env_fp = _oncoref_env_fingerprint()
            candidate_path = _cta_gene_ids_disk_cache_path(
                identity,
                oncoref_ver,
                cta_selection_policy,
                env_fp,
            )
            disk_hit = _read_cta_gene_ids_disk_cache(
                candidate_path,
                dataset_identity=identity,
                oncoref_version=oncoref_ver,
                selection_policy=cta_selection_policy,
                env_fingerprint=env_fp,
            )
            if disk_hit is None:
                raise ValueError(
                    f"Missing or invalid CTA gene-ID cache for {identity}: {candidate_path}"
                )
            gene_ids, cached_token, cached_contract = disk_hit
            expected_token = _cta_selection_cache_token(cta_selection_policy)
            expected_contract = int(GENE_IDENTITY_CONTRACT_VERSION)
            if cached_token != expected_token:
                raise ValueError(
                    f"CTA cache policy token mismatch in {candidate_path}: "
                    f"expected {expected_token!r}, got {cached_token!r}"
                )
            if cached_contract != expected_contract:
                raise ValueError(
                    f"CTA cache contract version mismatch in {candidate_path}: "
                    f"expected {expected_contract}, got {cached_contract}"
                )
            cta_cache_path = str(candidate_path)
            cta_gene_count = len(gene_ids)

    total_bytes = _proteome_cache_total_bytes(source_dir, cta_cache_path)
    return {
        "cache_dir": get_cache_dir(),
        "dataset_identity": identity,
        "source_proteome_dir": str(source_dir),
        "cta_cache_path": cta_cache_path,
        "cta_gene_count": cta_gene_count,
        "n_entries": n_entries,
        "haystack_bytes": haystack_bytes,
        "total_bytes": total_bytes,
        "checksum_verified": verify_checksum,
        "elapsed_seconds": round(time.perf_counter() - t0, 4),
    }


def prune_unreferenced_proteome_caches(
    keep_directories: Iterable[str | os.PathLike[str]],
    keep_cta_paths: Iterable[str | os.PathLike[str]] = (),
    *,
    cache_dir: Optional[str | os.PathLike[str]] = None,
) -> list[str]:
    """Remove stale Vaxrank proteome/CTA/k-mer cache entries outside the kept set.

    Preserves ``source_file_digests_v1.json`` and any unrelated non-proteome
    entries inside ``cache_dir``.

    Parameters
    ----------
    keep_directories : iterable of path-like
        Active ``source_proteome_v1_*`` directories to retain.
    keep_cta_paths : iterable of path-like, optional
        Active ``cta_genes_v1_*.json`` files to retain.
    cache_dir : path-like, optional
        Cache directory to prune (defaults to :func:`get_cache_dir`).

    Returns
    -------
    list[str]
        Sorted paths removed from ``cache_dir``.
    """
    root = Path(cache_dir) if cache_dir is not None else Path(get_cache_dir())
    if not root.is_dir():
        return []
    keep_dirs = {os.path.realpath(os.fspath(p)) for p in keep_directories if p}
    keep_files = {os.path.realpath(os.fspath(p)) for p in keep_cta_paths if p}
    removed: list[str] = []
    for entry in sorted(os.scandir(root), key=lambda item: item.name):
        resolved = os.path.realpath(entry.path)
        if entry.is_dir(follow_symlinks=False):
            if (
                entry.name.startswith(("source_proteome_v1_", ".tmp-", ".old-"))
                and resolved not in keep_dirs
            ):
                shutil.rmtree(entry.path)
                removed.append(entry.path)
            continue
        if not entry.is_file(follow_symlinks=False):
            continue
        if entry.name == SOURCE_FILE_DIGESTS_FILENAME:
            continue
        is_managed_file = (
            (entry.name.startswith("cta_genes_v1_") and entry.name.endswith(".json"))
            or entry.name.endswith((".pkl.gz", ".pkl", ".part"))
        )
        if is_managed_file and resolved not in keep_files:
            os.unlink(entry.path)
            removed.append(entry.path)
    return sorted(removed)


def prebake_reference_proteome(
    genome,
    *,
    include_cta: bool = True,
    cta_selection_policy: str = "cta_selection",
    force: bool = False,
    verify_checksum: bool = False,
) -> dict[str, Any]:
    """Pre-build and persist the mmap source proteome and CTA cache to disk.

    Intended for container image builds (``prebake.sh``), CI cache preparation,
    and ``vaxrank data prebake`` so fresh worker processes open the reference
    proteome via zero-copy mmap in milliseconds instead of rebuilding the 4-mer
    index in RAM.

    Parameters
    ----------
    genome : pyensembl.Genome
        Concrete unmodified local pyensembl genome.
    include_cta : bool
        If True, also pre-build/verify the human OncoRef CTA exclusion cache.
    cta_selection_policy : str
        OncoRef CTA selection policy name (default ``'cta_selection'``).
    force : bool
        If True, rebuild cached mmap index and CTA metadata even if already
        present and valid.
    verify_checksum : bool
        If True, verify SHA-256 checksums of cached ``sources.bin`` and
        ``haystack.bin`` before reusing them (and after rebuilding).

    Returns
    -------
    dict[str, Any]
        Summary of cache location, sizes, entry counts, rebuild flags, and
        elapsed time.
    """
    t0 = time.perf_counter()
    identity = unmodified_genome_cache_identity(genome)
    if identity is None:
        raise ValueError(
            "prebake_reference_proteome requires a concrete unmodified local pyensembl Genome "
            "with installed annotation and protein FASTA files."
        )

    if not force:
        try:
            verified = verify_reference_proteome_cache(
                genome,
                include_cta=include_cta,
                cta_selection_policy=cta_selection_policy,
                verify_checksum=verify_checksum,
            )
        except (OSError, ValueError):
            verified = None
        if verified is not None:
            _cache_genome_source_digests(genome)
            verified["rebuilt"] = False
            verified["source_rebuilt"] = False
            verified["cta_rebuilt"] = False
            verified["elapsed_seconds"] = round(time.perf_counter() - t0, 4)
            return verified

    source_valid = False
    if not force:
        try:
            verify_reference_proteome_cache(
                genome,
                include_cta=False,
                verify_checksum=verify_checksum,
            )
            source_valid = True
        except (OSError, ValueError):
            source_valid = False

    source_rebuilt = not source_valid
    if source_rebuilt:
        snapshot = _protein_source_snapshot(genome, force_rebuild=True)
        source_index = _protein_source_index(genome, snapshot)
        source_dir = source_proteome_cache_dir(genome)
        assert source_dir is not None
        if not source_dir.is_dir():
            save_source_proteome_cache(
                source_dir,
                snapshot,
                source_index,
                dataset_identity=identity,
                force=True,
            )
        n_entries = len(snapshot)
        haystack_bytes = source_index.haystack_bytes
    else:
        source_dir = source_proteome_cache_dir(genome)
        assert source_dir is not None
        loaded = load_source_proteome_cache(
            source_dir,
            expected_identity=identity,
            verify_checksum=False,
        )
        n_entries = len(loaded)
        haystack_bytes = loaded.source_index.haystack_bytes
    _cache_genome_source_digests(genome)

    cta_cache_path: Optional[str] = None
    cta_gene_count: Optional[int] = None
    cta_rebuilt = False
    if include_cta:
        from .input_scope import InputScope, resolve_host_scope

        if resolve_host_scope(InputScope(), genome).host_taxon_id == 9606:
            cta_valid = False
            if not force:
                try:
                    cta_verified = verify_reference_proteome_cache(
                        genome,
                        include_cta=True,
                        cta_selection_policy=cta_selection_policy,
                        verify_checksum=False,
                    )
                    cta_cache_path = cta_verified["cta_cache_path"]
                    cta_gene_count = cta_verified["cta_gene_count"]
                    cta_valid = True
                except (OSError, ValueError):
                    cta_valid = False
            if not cta_valid:
                cta_rebuilt = True
                cta_ids = cta_source_gene_ids_for_genome(
                    genome,
                    selection_policy=cta_selection_policy,
                    force_reload=True,
                )
                cta_gene_count = len(cta_ids)
                oncoref_ver = _installed_oncoref_version()
                if oncoref_ver is not None:
                    candidate_path = _cta_gene_ids_disk_cache_path(
                        identity,
                        oncoref_ver,
                        cta_selection_policy,
                        _oncoref_env_fingerprint(),
                    )
                    if candidate_path.is_file():
                        cta_cache_path = str(candidate_path)

    if verify_checksum:
        verified_after = verify_reference_proteome_cache(
            genome,
            include_cta=include_cta,
            cta_selection_policy=cta_selection_policy,
            verify_checksum=True,
        )
        cta_cache_path = verified_after["cta_cache_path"]
        cta_gene_count = verified_after["cta_gene_count"]
        n_entries = verified_after["n_entries"]
        haystack_bytes = verified_after["haystack_bytes"]

    total_bytes = _proteome_cache_total_bytes(source_dir, cta_cache_path)

    return {
        "cache_dir": get_cache_dir(),
        "dataset_identity": identity,
        "source_proteome_dir": str(source_dir),
        "cta_cache_path": cta_cache_path,
        "cta_gene_count": cta_gene_count,
        "n_entries": n_entries,
        "haystack_bytes": haystack_bytes,
        "total_bytes": total_bytes,
        "rebuilt": source_rebuilt or cta_rebuilt,
        "source_rebuilt": source_rebuilt,
        "cta_rebuilt": cta_rebuilt,
        "checksum_verified": verify_checksum,
        "elapsed_seconds": round(time.perf_counter() - t0, 4),
    }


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
    content_identity = (
        unmodified_genome_cache_identity(genome)
        or _protein_content_digest(genome_protein_dict(genome))
    )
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


_GERMLINE_EXON_MARGIN_BP = 20
_GENOME_EXON_INTERVALS_LOCK = threading.Lock()
_GENOME_EXON_INTERVALS_CACHE: weakref.WeakKeyDictionary[
    Any, tuple[frozenset[str], dict[str, tuple[tuple[int, ...], tuple[int, ...]]]]
] = weakref.WeakKeyDictionary()


def _exon_intervals_for_contigs(
    genome,
    contigs: Iterable[str],
    *,
    margin: int = _GERMLINE_EXON_MARGIN_BP,
) -> Optional[tuple[frozenset[str], dict[str, tuple[tuple[int, ...], tuple[int, ...]]]]]:
    """Return merged ``[exon_start - margin, exon_end + margin]`` intervals per contig.

    Uses PyEnsembl's covering index ``(seqname, start, end)`` on the ``exon``
    table so deep-intronic and intergenic germline variants skip per-variant
    SQLite lookups and Varcode annotation without dropping splice-site variants
    (Varcode's intronic splice margin is 7 bp; default margin is 20 bp).
    """
    db = getattr(genome, "db", None)
    con = getattr(db, "connection", None)
    if con is None:
        return None
    requested = {str(c) for c in contigs if c is not None}
    with _GENOME_EXON_INTERVALS_LOCK:
        cached = _GENOME_EXON_INTERVALS_CACHE.get(genome)
        if cached is None:
            try:
                known_seqnames = frozenset(
                    str(row[0])
                    for row in con.execute("SELECT DISTINCT seqname FROM exon").fetchall()
                )
            except Exception:
                return None
            contig_map: dict[str, tuple[tuple[int, ...], tuple[int, ...]]] = {}
            try:
                _GENOME_EXON_INTERVALS_CACHE[genome] = (known_seqnames, contig_map)
            except TypeError:
                # Non-weakrefable custom genome object; skip caching.
                pass
        else:
            known_seqnames, contig_map = cached
        missing = sorted(c for c in requested if c in known_seqnames and c not in contig_map)
        if missing:
            placeholders = ",".join("?" * len(missing))
            try:
                rows = con.execute(
                    f"SELECT seqname, start, end FROM exon "
                    f"WHERE seqname IN ({placeholders}) ORDER BY seqname, start",
                    missing,
                ).fetchall()
            except Exception:
                return None
            cur_contig: Optional[str] = None
            cur_start = 0
            cur_end = -1
            cur_starts: list[int] = []
            cur_ends: list[int] = []
            for seqname, s, e in rows:
                seqname_str = str(seqname)
                s_adj = int(s) - margin
                e_adj = int(e) + margin
                if seqname_str != cur_contig:
                    if cur_contig is not None:
                        cur_starts.append(cur_start)
                        cur_ends.append(cur_end)
                        contig_map[cur_contig] = (tuple(cur_starts), tuple(cur_ends))
                    cur_contig = seqname_str
                    cur_start = s_adj
                    cur_end = e_adj
                    cur_starts = []
                    cur_ends = []
                elif s_adj <= cur_end + 1:
                    if e_adj > cur_end:
                        cur_end = e_adj
                else:
                    cur_starts.append(cur_start)
                    cur_ends.append(cur_end)
                    cur_start = s_adj
                    cur_end = e_adj
            if cur_contig is not None:
                cur_starts.append(cur_start)
                cur_ends.append(cur_end)
                contig_map[cur_contig] = (tuple(cur_starts), tuple(cur_ends))
            for contig in missing:
                contig_map.setdefault(contig, ((), ()))
        return known_seqnames, dict(contig_map)


def _interval_overlaps_merged(
    intervals: tuple[tuple[int, ...], tuple[int, ...]],
    start: int,
    end: int,
) -> bool:
    starts, ends = intervals
    if not starts:
        return False
    idx = bisect.bisect_right(starts, end) - 1
    return idx >= 0 and ends[idx] >= start


def _is_standard_small_germline_variant(variant, base_variant_cls) -> bool:
    if base_variant_cls is None or not isinstance(variant, base_variant_cls):
        return False
    if getattr(variant, "sv_type", None) is not None:
        return False
    if type(variant).effects is not base_variant_cls.effects:
        return False
    vdict = getattr(variant, "__dict__", None)
    if isinstance(vdict, dict) and "effects" in vdict:
        return False
    return (
        isinstance(getattr(variant, "start", None), int)
        and isinstance(getattr(variant, "end", None), int)
        and getattr(variant, "genome", None) is not None
    )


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
        try:
            from varcode import Variant as _VarcodeVariant
        except Exception:
            _VarcodeVariant = None

        contigs_by_genome: dict[int, tuple[Any, set[str]]] = {}
        standard_flags: list[bool] = []
        for variant in variants:
            is_std = _is_standard_small_germline_variant(variant, _VarcodeVariant)
            standard_flags.append(is_std)
            if is_std:
                genome = variant.genome
                gid = id(genome)
                entry = contigs_by_genome.get(gid)
                if entry is None:
                    contigs_by_genome[gid] = (genome, {str(variant.contig)})
                else:
                    entry[1].add(str(variant.contig))

        exon_index_by_genome: dict[
            int,
            Optional[tuple[frozenset[str], dict[str, tuple[tuple[int, ...], tuple[int, ...]]]]],
        ] = {
            gid: _exon_intervals_for_contigs(genome, contigs)
            for gid, (genome, contigs) in contigs_by_genome.items()
        }

        sources_by_sequence: dict[str, set[SelfReferenceSource]] = {}
        margin = _GERMLINE_EXON_MARGIN_BP
        for variant, is_std in zip(variants, standard_flags):
            if is_std:
                exon_info = exon_index_by_genome.get(id(variant.genome))
                if exon_info is not None:
                    known_seqnames, contig_map = exon_info
                    contig_key = str(variant.contig)
                    if contig_key in known_seqnames:
                        intervals = contig_map.get(contig_key)
                        if intervals is not None and not _interval_overlaps_merged(
                            intervals, variant.start, variant.end
                        ):
                            continue
                transcripts = getattr(variant, "transcripts", None) or ()
                coding_txs = [
                    t for t in transcripts if getattr(t, "protein_sequence", None)
                ]
                if not coding_txs:
                    continue
                v_start, v_end = variant.start, variant.end
                effects = []
                for transcript in coding_txs:
                    exons = getattr(transcript, "exons", None)
                    if exons and not any(
                        v_end >= ex.start - margin and v_start <= ex.end + margin
                        for ex in exons
                    ):
                        continue
                    try:
                        effect = variant.effect_on_transcript(transcript)
                    except Exception:
                        continue
                    if effect is not None:
                        effects.append(effect)
            else:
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
    snapshot = _protein_source_snapshot(genome)
    germline_overlay = GermlineProteomeOverlay.from_variants(
        germline_variants,
        max_kmer_length=max(len(p) for p in unique_peptides),
    )
    germline_matches = (
        germline_overlay.matching_sources(unique_peptides, excluded_gene_ids)
        if germline_overlay is not None
        else {}
    )

    def _source_sort_key(source: SelfReferenceSource):
        return (
            source.gene_id,
            source.transcript_id,
            source.protein_id,
            source.gene_name,
            source.species,
            source.transcript_biotype,
            source.reference_entry,
        )

    # Memoize sorted reference-source tuples by matched entry-index tuple so
    # adjacent k-mers from the same protein isoform set share one tuple without
    # re-decoding, re-merging, and re-sorting thousands of identical sets (#1389).
    ordered_ref_by_entries: dict[int | frozenset[int], tuple[SelfReferenceSource, ...]] = {}
    ref_sources_by_peptide: dict[str, tuple[SelfReferenceSource, ...]] = {}
    if snapshot:
        source_index = _protein_source_index(genome, snapshot)
        use_fast_sources = isinstance(snapshot, DiskProteinSourceSnapshot)
        for peptide in unique_peptides:
            if not peptide:
                ref_sources_by_peptide[peptide] = ()
                continue
            entry_indices = source_index.matching_entry_indices(peptide)
            if not entry_indices:
                ref_sources_by_peptide[peptide] = ()
                continue
            if len(entry_indices) == 1:
                only_idx = next(iter(entry_indices))
                cache_key: int | frozenset[int] = only_idx
            else:
                only_idx = -1
                cache_key = frozenset(entry_indices)
            cached_sources = ordered_ref_by_entries.get(cache_key)
            if cached_sources is None:
                if only_idx >= 0:
                    seq_sources = (
                        snapshot.sources_at(only_idx)
                        if use_fast_sources
                        else snapshot[only_idx][1]
                    )
                    if excluded_gene_ids:
                        cached_sources = tuple(
                            s for s in seq_sources if s.gene_id not in excluded_gene_ids
                        )
                    else:
                        # Disk and in-memory snapshots store per-entry sources pre-sorted.
                        cached_sources = tuple(seq_sources)
                else:
                    merged: set[SelfReferenceSource] = set()
                    for entry_idx in entry_indices:
                        seq_sources = (
                            snapshot.sources_at(entry_idx)
                            if use_fast_sources
                            else snapshot[entry_idx][1]
                        )
                        if excluded_gene_ids:
                            for source in seq_sources:
                                if source.gene_id not in excluded_gene_ids:
                                    merged.add(source)
                        else:
                            merged.update(seq_sources)
                    cached_sources = tuple(sorted(merged, key=_source_sort_key))
                ordered_ref_by_entries[cache_key] = cached_sources
            ref_sources_by_peptide[peptide] = cached_sources

    result = {}
    for peptide in unique_peptides:
        ref_sources = ref_sources_by_peptide.get(peptide, ())
        germ_sources = germline_matches.get(peptide)
        if germ_sources:
            ordered_sources = tuple(sorted(set(ref_sources) | germ_sources, key=_source_sort_key))
        else:
            ordered_sources = ref_sources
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
                and unmodified_genome_cache_identity(genome) is not None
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
        gene_identity_contract_version: Optional[int] = None
        genome_identity = (
            unmodified_genome_cache_identity(genome)
            if not exclude_fasta
            else None
        )
        if exclude_cta_genes:
            cta_gene_ids = cta_source_gene_ids_for_genome(
                genome, selection_policy=cta_selection_policy
            )
            all_exclude_ids.update(cta_gene_ids)
            if genome_identity is not None:
                with _cta_gene_ids_cache_lock:
                    cached_meta = _cta_gene_ids_meta_cache.get(
                        (genome_identity, cta_selection_policy)
                    )
                if cached_meta is not None:
                    cta_policy_token, gene_identity_contract_version = cached_meta
            if cta_policy_token is None:
                cta_policy_token = _cta_selection_cache_token(cta_selection_policy)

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
        custom_identity_cache_key = None
        cache_key = None
        kmer_set = None

        if not exclude_fasta and genome_identity is not None:
            if gene_identity_contract_version is None and exclude_cta_genes:
                from oncoref.gene_identity import GENE_IDENTITY_CONTRACT_VERSION
                gene_identity_contract_version = int(GENE_IDENTITY_CONTRACT_VERSION)
            identity_cache_key = (
                gene_identity_contract_version,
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
        elif not exclude_fasta:
            patched_info = _instance_patched_transcripts_override(genome)
            custom_genome_id = (
                ensembl_dataset_cache_identity(genome)
                if patched_info is not None
                else None
            )
            if custom_genome_id is not None and patched_info is not None:
                _, instance_fn = patched_info
                if gene_identity_contract_version is None and exclude_cta_genes:
                    from oncoref.gene_identity import GENE_IDENTITY_CONTRACT_VERSION
                    gene_identity_contract_version = int(GENE_IDENTITY_CONTRACT_VERSION)
                custom_identity_cache_key = (
                    gene_identity_contract_version,
                    "custom_instance_identity",
                    custom_genome_id,
                    id(instance_fn),
                    cta_policy_token,
                    frozen_exclude_ids,
                    min_kmer_length,
                    max_kmer_length,
                )
                with _filtered_kmer_set_cache_lock:
                    per_genome = _custom_filtered_kmer_set_cache.get(genome)
                    if per_genome is not None:
                        kmer_set = per_genome.get(custom_identity_cache_key)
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
                if custom_identity_cache_key is not None:
                    try:
                        per_genome = _custom_filtered_kmer_set_cache.setdefault(genome, {})
                        per_genome[custom_identity_cache_key] = kmer_set
                    except TypeError:
                        pass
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
