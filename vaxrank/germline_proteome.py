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

"""Exon interval indexing, single-pass germline VCF loading, and proteome overlays.

Provides:

- :class:`CodingExonIndex`: thread-safe, weak-cached per-genome index of merged
  padded exon intervals backed by PyEnsembl's covering ``(seqname, start, end)``
  SQLite index, with scalar binary search, vectorized NumPy batch overlap, and
  :class:`parakeet.Intervals` export.
- :class:`GermlineProteomeOverlay`: lightweight per-run exact k-mer and
  provenance overlay for patient germline coding variants without mutating
  shared reference proteome caches.
- :func:`iter_filtered_vcf_records` and :func:`load_scoped_germline_contexts`:
  single-pass streaming ``--germline-vcf`` loader that skips deep-intronic and
  intergenic WGS records before ``varcode.Variant`` construction while
  preserving both somatic-windowed phasing evidence and genome-wide exonic
  germline self-screening.
"""

from __future__ import annotations

import bisect
from collections.abc import Iterable, Iterator, Sequence
import logging
import os
from pathlib import Path
import threading
from typing import Any, Optional
from urllib.parse import urlparse
import warnings
import weakref

import numpy as np

from .compact_kmer_index import CompactKmerIndex
from .vaccine_antigen import SelfReferenceSource

logger = logging.getLogger(__name__)

# Varcode's intronic splice margin is 7 bp; pad exons by 20 bp so splice-site
# and boundary indels are never pruned before Varcode annotation.
DEFAULT_GERMLINE_EXON_MARGIN_BP = 20

_EXON_INDEX_CACHE_LOCK = threading.Lock()
_EXON_INDEX_CACHE: weakref.WeakKeyDictionary[
    Any, dict[int, "CodingExonIndex"]
] = weakref.WeakKeyDictionary()


def _merge_sorted_spans(
    spans: Iterable[tuple[int, int]],
) -> tuple[list[int], list[int]]:
    """Merge 1-based inclusive ``(start, end)`` intervals sorted by ``start``."""
    starts: list[int] = []
    ends: list[int] = []
    cur_start: Optional[int] = None
    cur_end = -1
    for s, e in spans:
        if cur_start is None:
            cur_start = s
            cur_end = e
        elif s <= cur_end + 1:
            if e > cur_end:
                cur_end = e
        else:
            starts.append(cur_start)
            ends.append(cur_end)
            cur_start = s
            cur_end = e
    if cur_start is not None:
        starts.append(cur_start)
        ends.append(cur_end)
    return starts, ends


class CodingExonIndex:
    """Per-genome index of merged, padded 1-based inclusive exon intervals.

    Uses PyEnsembl's covering ``(seqname, start, end)`` SQLite index on the
    ``exon`` table so deep-intronic and intergenic variants skip per-variant
    SQLite lookups and ``varcode.Variant`` construction without dropping
    splice-site variants.
    """

    __slots__ = (
        "_connection",
        "margin",
        "known_contigs",
        "_lock",
        "_contig_lists",
        "_contig_arrays",
    )

    def __init__(
        self,
        connection: Any,
        known_contigs: frozenset[str],
        *,
        margin: int = DEFAULT_GERMLINE_EXON_MARGIN_BP,
    ):
        if isinstance(margin, bool) or not isinstance(margin, int) or margin < 0:
            raise ValueError(f"Exon interval margin must be a non-negative integer; got {margin!r}")
        self._connection = connection
        self.margin = margin
        self.known_contigs = known_contigs
        self._lock = threading.Lock()
        self._contig_lists: dict[str, tuple[list[int], list[int]]] = {}
        self._contig_arrays: dict[str, tuple[np.ndarray, np.ndarray]] = {}

    @classmethod
    def for_genome(
        cls,
        genome: Any,
        *,
        margin: int = DEFAULT_GERMLINE_EXON_MARGIN_BP,
    ) -> Optional["CodingExonIndex"]:
        """Return a cached :class:`CodingExonIndex` for ``genome``, or ``None`` if unsupported."""
        if isinstance(margin, bool) or not isinstance(margin, int) or margin < 0:
            raise ValueError(f"Exon interval margin must be a non-negative integer; got {margin!r}")
        try:
            db = getattr(genome, "db", None)
            con = getattr(db, "connection", None)
        except Exception:
            return None
        if con is None:
            return None
        with _EXON_INDEX_CACHE_LOCK:
            per_genome = _EXON_INDEX_CACHE.get(genome)
            if per_genome is not None:
                cached = per_genome.get(margin)
                if cached is not None:
                    return cached
            try:
                known_contigs = frozenset(
                    str(row[0])
                    for row in con.execute("SELECT DISTINCT seqname FROM exon").fetchall()
                )
            except Exception:
                return None
            index = cls(con, known_contigs, margin=margin)
            try:
                if per_genome is None:
                    per_genome = {}
                    _EXON_INDEX_CACHE[genome] = per_genome
                per_genome[margin] = index
            except TypeError:
                # Non-weakrefable custom genome object; return uncached.
                pass
            return index

    def ensure_contigs(self, contigs: Iterable[str]) -> None:
        """Lazily load and merge exon intervals for ``contigs`` from SQLite."""
        requested = {str(c) for c in contigs if c is not None}
        with self._lock:
            missing = sorted(
                c for c in requested if c in self.known_contigs and c not in self._contig_lists
            )
            if not missing:
                return
            placeholders = ",".join("?" * len(missing))
            rows = self._connection.execute(
                f"SELECT seqname, start, end FROM exon "
                f"WHERE seqname IN ({placeholders}) ORDER BY seqname, start",
                missing,
            ).fetchall()
            margin = self.margin
            cur_contig: Optional[str] = None
            cur_start = 0
            cur_end = -1
            cur_starts: list[int] = []
            cur_ends: list[int] = []
            for seqname, s, e in rows:
                seqname_str = str(seqname)
                s_adj = max(1, int(s) - margin)
                e_adj = int(e) + margin
                if seqname_str != cur_contig:
                    if cur_contig is not None:
                        cur_starts.append(cur_start)
                        cur_ends.append(cur_end)
                        self._store_contig_unlocked(cur_contig, cur_starts, cur_ends)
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
                self._store_contig_unlocked(cur_contig, cur_starts, cur_ends)
            for contig in missing:
                if contig not in self._contig_lists:
                    self._store_contig_unlocked(contig, [], [])

    def _store_contig_unlocked(
        self,
        contig: str,
        starts: list[int],
        ends: list[int],
    ) -> None:
        self._contig_lists[contig] = (starts, ends)
        self._contig_arrays[contig] = (
            np.asarray(starts, dtype=np.int64),
            np.asarray(ends, dtype=np.int64),
        )

    def has_contig(self, contig: str) -> bool:
        """Return whether ``contig`` appears in the genome's exon table."""
        return str(contig) in self.known_contigs

    def intervals_lists_for_contig(self, contig: str) -> tuple[list[int], list[int]]:
        """Return merged 1-based inclusive ``(starts, ends)`` Python lists for ``contig``."""
        contig_key = str(contig)
        if contig_key not in self.known_contigs:
            return ([], [])
        if contig_key not in self._contig_lists:
            self.ensure_contigs((contig_key,))
        return self._contig_lists[contig_key]

    def intervals_for_contig(self, contig: str) -> tuple[np.ndarray, np.ndarray]:
        """Return merged 1-based inclusive ``(starts, ends)`` ``int64`` arrays for ``contig``."""
        contig_key = str(contig)
        if contig_key not in self.known_contigs:
            empty = np.empty(0, dtype=np.int64)
            return empty, empty
        if contig_key not in self._contig_arrays:
            self.ensure_contigs((contig_key,))
        return self._contig_arrays[contig_key]

    def overlaps(self, contig: str, start: int, end: int) -> bool:
        """Return True if 1-based inclusive ``[start, end]`` overlaps any padded exon on ``contig``."""
        starts, ends = self.intervals_lists_for_contig(contig)
        if not starts:
            return False
        idx = bisect.bisect_right(starts, end) - 1
        return idx >= 0 and ends[idx] >= start

    def overlaps_batch(
        self,
        contig: str,
        starts: Sequence[int] | np.ndarray,
        ends: Sequence[int] | np.ndarray,
    ) -> np.ndarray:
        """Vectorized overlap check for 1-based inclusive ``[starts[i], ends[i]]`` on ``contig``."""
        q_starts = np.asarray(starts, dtype=np.int64)
        q_ends = np.asarray(ends, dtype=np.int64)
        if q_starts.ndim != 1 or q_ends.shape != q_starts.shape:
            raise ValueError("starts and ends must be 1D arrays of equal length")
        if len(q_starts) == 0:
            return np.empty(0, dtype=bool)
        ex_starts, ex_ends = self.intervals_for_contig(contig)
        if len(ex_starts) == 0:
            return np.zeros(len(q_starts), dtype=bool)
        idx = np.searchsorted(ex_starts, q_ends, side="right") - 1
        valid = idx >= 0
        out = np.zeros(len(q_starts), dtype=bool)
        if np.any(valid):
            out[valid] = ex_ends[idx[valid]] >= q_starts[valid]
        return out

    def merged_spans_for_contig(
        self,
        contig: str,
        extra_spans: Iterable[tuple[int, int]] = (),
    ) -> tuple[list[int], list[int]]:
        """Return merged 1-based inclusive ``(starts, ends)`` combining exons and ``extra_spans``."""
        ex_starts, ex_ends = self.intervals_lists_for_contig(contig)
        extras = list(extra_spans)
        if not extras:
            return ex_starts, ex_ends
        if not ex_starts:
            return _merge_sorted_spans(sorted(extras))
        combined = list(zip(ex_starts, ex_ends))
        combined.extend(extras)
        combined.sort()
        return _merge_sorted_spans(combined)

    def to_parakeet_intervals(
        self,
        contigs: Optional[Iterable[str]] = None,
    ):
        """Export merged padded exon intervals as a 0-based half-open ``parakeet.Intervals``.

        Parameters
        ----------
        contigs : iterable of str, optional
            Subset of contigs to include; defaults to all contigs in the exon table.

        Returns
        -------
        parakeet.Intervals
        """
        import parakeet

        target_contigs = (
            sorted({str(c) for c in contigs if str(c) in self.known_contigs})
            if contigs is not None
            else sorted(self.known_contigs)
        )
        if target_contigs:
            self.ensure_contigs(target_contigs)
        chroms: list[str] = []
        starts_chunks: list[np.ndarray] = []
        ends_chunks: list[np.ndarray] = []
        for contig in target_contigs:
            s_arr, e_arr = self.intervals_for_contig(contig)
            if len(s_arr) == 0:
                continue
            chroms.extend([contig] * len(s_arr))
            starts_chunks.append(s_arr)
            ends_chunks.append(e_arr)
        if not starts_chunks:
            empty = np.empty(0, dtype=np.int64)
            return parakeet.Intervals.from_columns([], empty, empty, coordinates="gff")
        return parakeet.Intervals.from_columns(
            chroms,
            np.concatenate(starts_chunks),
            np.concatenate(ends_chunks),
            coordinates="gff",
        )


def germline_altered_window(
    effect: Any,
    ref_protein: Optional[str],
    mut_protein: str,
    max_kmer_length: Optional[int],
) -> str:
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


def _is_standard_small_germline_variant(variant: Any, base_variant_cls: Any) -> bool:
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
    def _build_entries(variants: Sequence[Any], max_kmer_length: int):
        try:
            from varcode import Variant as _VarcodeVariant
        except Exception:
            _VarcodeVariant = None

        grouped_std: dict[int, tuple[Any, dict[str, list[int]]]] = {}
        standard_flags: list[bool] = []
        for idx, variant in enumerate(variants):
            is_std = _is_standard_small_germline_variant(variant, _VarcodeVariant)
            standard_flags.append(is_std)
            if is_std:
                genome = variant.genome
                gid = id(genome)
                entry = grouped_std.get(gid)
                if entry is None:
                    by_contig: dict[str, list[int]] = {str(variant.contig): [idx]}
                    grouped_std[gid] = (genome, by_contig)
                else:
                    entry[1].setdefault(str(variant.contig), []).append(idx)

        retain_mask = [True] * len(variants)
        margin = DEFAULT_GERMLINE_EXON_MARGIN_BP
        for genome, by_contig in grouped_std.values():
            exon_index = CodingExonIndex.for_genome(genome, margin=margin)
            if exon_index is None:
                continue
            exon_index.ensure_contigs(by_contig.keys())
            for contig_key, indices in by_contig.items():
                if not exon_index.has_contig(contig_key):
                    continue
                q_starts = np.fromiter(
                    (variants[i].start for i in indices), dtype=np.int64, count=len(indices)
                )
                q_ends = np.fromiter(
                    (variants[i].end for i in indices), dtype=np.int64, count=len(indices)
                )
                hits = exon_index.overlaps_batch(contig_key, q_starts, q_ends)
                for i, hit in zip(indices, hits.tolist()):
                    if not hit:
                        retain_mask[i] = False

        sources_by_sequence: dict[str, set[SelfReferenceSource]] = {}
        for variant, is_std, keep in zip(variants, standard_flags, retain_mask):
            if not keep:
                continue
            if is_std:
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
                window = germline_altered_window(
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


def iter_filtered_vcf_records(
    path: str | os.PathLike[str],
    *,
    exon_index: Optional[CodingExonIndex],
    extra_windows: dict[str, list[tuple[int, int]]],
    reference_name: str,
    chrm_is_rcrs: bool = False,
) -> Iterator[str]:
    """Stream a VCF/VCF.GZ once, yielding rows overlapping ``exon_index`` or ``extra_windows``.

    Filters raw VCF lines by contig and genomic span before DataFrame, INFO,
    genotype, or ``varcode.Variant`` construction. When ``exon_index`` is
    ``None``, yields every record without dropping lines.
    """
    from varcode.sv_allele_parser import vcf_record_span_end
    from varcode.vcf import annotation_contig_name, iter_vcf_records

    if exon_index is None:
        yield from iter_vcf_records(path)
        return

    spans_cache: dict[str, tuple[list[int], list[int]]] = {}
    bisect_right = bisect.bisect_right

    for line in iter_vcf_records(path):
        parts = line.split("\t", 4)
        if len(parts) < 5:
            yield line
            continue
        chrom, raw_pos, _, ref, rest = parts
        cached = spans_cache.get(chrom)
        if cached is None:
            norm_chrom = annotation_contig_name(chrom, reference_name, True, chrm_is_rcrs)
            cached = exon_index.merged_spans_for_contig(
                norm_chrom, extra_windows.get(norm_chrom, ())
            )
            spans_cache[chrom] = cached
        starts, ends = cached
        if not starts:
            continue
        try:
            pos = int(raw_pos)
        except ValueError:
            yield line
            continue
        pos_end = pos + len(ref) - 1
        idx = bisect_right(starts, pos_end) - 1
        if idx >= 0 and ends[idx] >= pos:
            yield line
            continue
        if "END=" in rest or "SVLEN=" in rest:
            rest_parts = rest.split("\t", 4)
            if len(rest_parts) >= 4:
                alt, _, _, info = rest_parts[:4]
                span_end = vcf_record_span_end(pos, ref, alt, info)
                idx = bisect_right(starts, span_end) - 1
                if idx >= 0 and ends[idx] >= pos:
                    yield line


def _slice_germline_context_to_windows(
    full_context: Any,
    somatic_windows: dict[str, list[tuple[int, int]]],
    *,
    window_bp: int,
) -> Any:
    """Derive a somatic-windowed ``GermlineContext`` in memory from a broader context."""
    from varcode import Completeness, GermlineContext

    scoped_ids: set[int] = set()
    for contig, spans in somatic_windows.items():
        for start, end in spans:
            for variant in full_context.variants_in_window(contig, start, end):
                scoped_ids.add(id(variant))
    scoped_vc = full_context.variants.filter(lambda v: id(v) in scoped_ids)
    meta = {
        k: v
        for k, v in dict(full_context.metadata).items()
        if k not in ("exon_filtered", "exon_margin_bp")
    }
    meta["window_bp"] = window_bp
    return GermlineContext(
        scoped_vc,
        Completeness.SPARSE,
        full_context.reference_name,
        meta,
        max_phase_hypotheses=full_context.max_phase_hypotheses,
    )


def _load_single_pass_local_germline_contexts(
    paths: list[str],
    *,
    somatic_variants: tuple[Any, ...],
    genome: Any,
    only_passing: bool,
    window_bp: int,
    overlap_policy: str,
) -> tuple[Any, Any]:
    """Stream local ``--germline-vcf`` files once into both scoped and exonic-normal contexts."""
    from varcode import Completeness, GermlineContext
    from varcode.errors import SampleNotFoundError
    from varcode.germline import GenomeBuildMismatchError
    from varcode.variant_collection import (
        RecordMetadataDict,
        VariantCollection,
        validate_collections_carrier_counts,
    )
    from varcode.vcf import (
        VCFHeader,
        _resolve_vcf_genome_and_header,
        assembly_in_file_name,
        dataframes_to_variant_collection,
        infer_genome,
        is_pinned_assembly,
        variant_ascending_position_sort_key,
        variant_windows,
        vcf_frames,
    )

    if overlap_policy not in ("keep", "drop", "error"):
        raise ValueError("overlap_policy must be keep, drop or error")

    collections = []
    merged_somatic_windows: dict[str, list[tuple[int, int]]] = {}
    any_exon_filtered = False

    for raw_path in paths:
        parsed = urlparse(raw_path)
        local_path = parsed.path if parsed.scheme and parsed.scheme.lower() == "file" else raw_path
        abs_path = str(Path(local_path).absolute())
        header = VCFHeader.from_path(abs_path)
        vcf_genome, convert_ucsc, chrm_is_rcrs = _resolve_vcf_genome_and_header(
            abs_path, header, genome, "reference", True, None
        )
        resolved = infer_genome(vcf_genome)[0]
        reference_name = resolved.reference_name
        assembly = getattr(resolved, "assembly", reference_name)
        if not is_pinned_assembly(assembly):
            reference = header.get_metadata("reference")
            declared = assembly_in_file_name(reference) if reference else None
            if declared and declared != assembly and not is_pinned_assembly(declared):
                raise GenomeBuildMismatchError(assembly, declared)

        somatic_windows = variant_windows(somatic_variants, reference_name, window_bp)
        for contig, spans in somatic_windows.items():
            merged_somatic_windows.setdefault(contig, []).extend(spans)

        exon_index = CodingExonIndex.for_genome(resolved)
        if exon_index is not None:
            any_exon_filtered = True
        records = iter_filtered_vcf_records(
            abs_path,
            exon_index=exon_index,
            extra_windows=somatic_windows,
            reference_name=reference_name,
            chrm_is_rcrs=chrm_is_rcrs,
        )
        df_iterator = vcf_frames(records, header, 10 ** 5, abs_path, True)
        variant_kwargs: dict[str, Any] = {
            "genome": vcf_genome,
            "allow_extended_nucleotides": False,
            "normalize_contig_names": True,
            "convert_ucsc_contig_names": convert_ucsc,
        }
        if chrm_is_rcrs:
            variant_kwargs["chrm_is_rcrs"] = True
        vc = dataframes_to_variant_collection(
            df_iterator,
            source_path=abs_path,
            info_parser=header.parse_info,
            vcf_sources=tuple(header.metadata.get("source", ())),
            retain_info=True,
            only_passing=only_passing,
            max_variants=None,
            sample_names=header.samples,
            sample_info_parser=header,
            variant_kwargs=variant_kwargs,
            variant_collection_kwargs={
                "declared_samples": header.samples or (),
                "sort_key": variant_ascending_position_sort_key,
                "distinct": False,
            },
            parse_structural_variants=False,
            warn_on_filtered=True,
        )
        collections.append(vc)

    assemblies = {ref for vc in collections for ref in vc.reference_names()}
    if len(assemblies) > 1:
        raise ValueError(
            "Germline VCF inputs span multiple reference assemblies: "
            + ", ".join(sorted(assemblies))
        )

    groups = [vc.declared_samples for vc in collections]
    names = sorted({name for group in groups for name in group})
    if len(names) > 1:
        raise ValueError(
            f"Multiple germline samples {names}. Select sample= or use from_multi_sample_vcf."
        )
    sample: Optional[str] = names[0] if names else None
    meta: dict[str, Any] = {"source_paths": tuple(paths)}
    if sample is not None:
        meta["sample"] = sample
        for i, group in enumerate(groups):
            if group and sample not in group:
                raise SampleNotFoundError(
                    f"Sample {sample!r} not present in {paths[i]}. Available samples: {group}"
                )
        validate_collections_carrier_counts(collections, groups, sample)

    for i, (vc, group) in enumerate(zip(collections, groups)):
        records_meta = vc.metadata
        if group and sample is not None:
            vc = vc.for_sample(sample)
        if isinstance(records_meta, RecordMetadataDict):
            records_meta = RecordMetadataDict.from_records(
                list(records_meta.record_items()), distinct=True
            )
        collections[i] = VariantCollection(
            vc,
            sort_key=vc.sort_key,
            declared_samples=vc.declared_samples,
            source_to_metadata_dict={vc.source: records_meta},
            spanning_deletion_records=vc.spanning_deletion_records,
        )

    combined_vc = (
        collections[0] if len(collections) == 1 else VariantCollection.union(*collections)
    )
    if any_exon_filtered:
        meta["exon_filtered"] = True
        meta["exon_margin_bp"] = DEFAULT_GERMLINE_EXON_MARGIN_BP

    patient_normal = GermlineContext(
        combined_vc,
        Completeness.COMPLETE,
        next(iter(assemblies), None),
        meta,
    ).resolve_overlaps(somatic_variants, overlap_policy)

    deduped_windows: dict[str, list[tuple[int, int]]] = {}
    for contig, spans in merged_somatic_windows.items():
        starts, ends = _merge_sorted_spans(sorted(spans))
        deduped_windows[contig] = list(zip(starts, ends))

    germline_variants = _slice_germline_context_to_windows(
        patient_normal,
        deduped_windows,
        window_bp=window_bp,
    )
    return germline_variants, patient_normal


def load_scoped_germline_contexts(
    args: Any,
    somatic_variants: Optional[Iterable[Any]],
    *,
    genome: Any = None,
    only_passing: Optional[bool] = None,
) -> tuple[Any, Any]:
    """Load Isovar-scoped and self-screening patient normal contexts in one VCF pass.

    Eliminates the double full-VCF parse when ``--germline-vcf`` is supplied
    with a finite ``--germline-window-bp`` (the default 10 kb):

    - Under ``--germline-window-bp all``, loads the complete VCF once and
      shares the single :class:`varcode.GermlineContext` across both stages.
    - Under a finite ``--germline-window-bp``, streams local VCFs once while
      skipping deep-intronic and intergenic records outside
      ``somatic_windows U CodingExonIndex(±20 bp)`` before ``varcode.Variant``
      construction, validates sample/overlap rules once, and derives the
      somatic-windowed Isovar context in memory.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed CLI arguments containing ``germline_vcf``, ``germline_window_bp``,
        ``germline_overlap``, ``include_filtered``, and optional ``genome``.
    somatic_variants : iterable of varcode.Variant, optional
        Nominated somatic variants (including SVs when a BAM is supplied).
    genome : pyensembl.Genome, str, int, or None, optional
        Optional reference genome override.
    only_passing : bool, optional
        Override ``--include-filtered`` handling.

    Returns
    -------
    tuple[GermlineContext | None, GermlineContext | None]
        ``(germline_variants_for_isovar, patient_normal_for_self_screening)``.
    """
    raw = getattr(args, "germline_vcf", None)
    if not raw:
        return None, None
    if isinstance(raw, (str, os.PathLike)):
        paths = [os.fspath(raw)]
    else:
        paths = [os.fspath(p) for p in raw if p]
    if not paths:
        return None, None

    from isovar.cli.validation import CommandInputError
    from varcode import DEFAULT_GERMLINE_OVERLAP, DEFAULT_GERMLINE_WINDOW_BP, DEFAULT_ONLY_PASSING
    from varcode.cli import germline_context_from_args

    somatic_tuple = tuple(somatic_variants) if somatic_variants is not None else None
    resolved_genome = (
        genome
        if genome is not None
        else (
            somatic_tuple[0].genome
            if somatic_tuple
            else getattr(args, "genome", None)
        )
    )
    resolved_only_passing = (
        not getattr(args, "include_filtered", not DEFAULT_ONLY_PASSING)
        if only_passing is None
        else bool(only_passing)
    )
    raw_window = getattr(args, "germline_window_bp", None)
    paths_label = raw if isinstance(raw, str) else ", ".join(str(p) for p in paths)
    try:
        if raw_window is not None and somatic_tuple is None:
            raise ValueError("--germline-window-bp requires somatic variants")
        if raw_window is None:
            window_bp: Optional[int] = DEFAULT_GERMLINE_WINDOW_BP
        elif raw_window == "all":
            window_bp = None
        else:
            if isinstance(raw_window, bool):
                raise ValueError("--germline-window-bp must be a nonnegative integer or all")
            try:
                window_bp = int(raw_window)
                if window_bp < 0:
                    raise ValueError
            except ValueError:
                raise ValueError(
                    "--germline-window-bp must be a nonnegative integer or all"
                ) from None

        is_remote = any(
            urlparse(p).scheme.lower() in ("http", "https", "ftp") for p in paths
        )
        if window_bp is None or somatic_tuple is None or is_remote:
            if window_bp is None or somatic_tuple is None:
                context = germline_context_from_args(
                    args,
                    genome=resolved_genome,
                    somatic_variants=somatic_tuple,
                    only_passing=resolved_only_passing,
                )
                return context, context
            # Remote URL with finite window: download/parse full VCF once, slice in memory.
            from copy import copy
            from varcode.vcf import variant_windows

            warnings.warn(
                f"Limiting the germline baseline to somatic spans and breakend mates "
                f"with {window_bp} bp flanks. Use --germline-window-bp all to include "
                "distant alleles on long transcripts.",
                stacklevel=2,
            )
            full_args = copy(args)
            full_args.germline_window_bp = "all"
            patient_normal = germline_context_from_args(
                full_args,
                genome=resolved_genome,
                somatic_variants=somatic_tuple,
                only_passing=resolved_only_passing,
            )
            if patient_normal is None:
                return None, None
            ref_name = patient_normal.reference_name or (
                somatic_tuple[0].reference_name if somatic_tuple else ""
            )
            somatic_windows = (
                variant_windows(somatic_tuple, ref_name, window_bp)
                if somatic_tuple and ref_name
                else {}
            )
            scoped = _slice_germline_context_to_windows(
                patient_normal,
                somatic_windows,
                window_bp=window_bp,
            )
            return scoped, patient_normal

        warnings.warn(
            f"Limiting the germline baseline to somatic spans and breakend mates "
            f"with {window_bp} bp flanks. Use --germline-window-bp all to include "
            "distant alleles on long transcripts.",
            stacklevel=2,
        )
        overlap_policy = getattr(args, "germline_overlap", DEFAULT_GERMLINE_OVERLAP)
        return _load_single_pass_local_germline_contexts(
            paths,
            somatic_variants=somatic_tuple,
            genome=resolved_genome,
            only_passing=resolved_only_passing,
            window_bp=window_bp,
            overlap_policy=overlap_policy,
        )
    except (OSError, ValueError) as error:
        raise CommandInputError(
            "Cannot load --germline-vcf %s: %s" % (paths_label, error)
        ) from error
