# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Stable identities for prediction records imported from external tools.

External reports routinely contain the same peptide and flanking sequence for
different variants, genes, or transcripts. Sequence position is therefore not
an identity. :class:`ExternalPredictionKey` is the public join key shared by
loading, Topiary evaluation, audit reports, native exports, and construct
selection. Its canonical JSON payload is hashed into a short content-addressed
token (``<source_format>:<16-hex-digest>``) for tables and reports, while full
payloads remain recoverable from provenance tables or legacy JSON identifiers.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import asdict, dataclass
import hashlib
import json
import re
from typing import Any

from . import cells

PREDICTION_ID_HEX_LENGTH = 16


def format_prediction_id_prefix(source_format: str) -> str:
    """Return a clean token prefix for ``source_format`` with no spaces or punctuation."""
    cleaned = re.sub(r"[^a-zA-Z0-9._-]+", "_", source_format.strip().lower()).strip("_")
    return cleaned or "ext"

# Re-exported under their historical names. :mod:`vaxrank.cells` is the one
# normalization vocabulary; these aliases exist so the many external-report
# call sites keep reading in the domain's language.
external_text = cells.text
external_values = cells.values


# pVACseq's two flavors spell the same fact differently; topiary normalizes
# both onto one of these names. Rows only ever reach this module already
# normalized, so the raw pVACseq spellings are deliberately absent — listing
# them would imply a second vocabulary is still in play here.
# Canonical names first, then the source-prefixed originals topiary 5.47.0
# publishes alongside them, then the pre-5.47 spellings. Canonical first
# because it means the same thing from every reader; the originals are the
# fallback for a frame that carries only what the tool printed.
_PVACSEQ_RNA_DEPTH_COLUMNS = (
    # Canonical first. "depth" presumes reads, and topiary's count may be
    # fragments, which is why its own name for this is n_rna_overlapping.
    "n_rna_overlapping",
    "pvacseq_tumor_rna_depth", "rna_depth", "tumor_rna_depth")
_PVACSEQ_RNA_VAF_COLUMNS = (
    "rna_vaf", "pvacseq_tumor_rna_vaf", "tumor_rna_vaf")
_PVACSEQ_DNA_VAF_COLUMNS = (
    "dna_vaf", "pvacseq_tumor_dna_vaf", "tumor_dna_vaf")


def pvacseq_variant_id(row) -> str:
    """Return one stable variant identifier from either pVACseq flavor.

    Precedence is **not** arbitrary: it mirrors ``topiary.read_pvacseq``,
    which prefers pVACseq's own ``Index`` when the column exists and only
    falls back to composing ``chrom-start-ref-alt`` when it does not. A reader
    that chose coordinates first would build identities that never join
    against topiary-normalized ones for any file carrying both.

    ``variant`` / ``ID`` come first because those are the already-normalized
    spellings (topiary's output column and pVACseq's aggregated-flavor column
    respectively); they carry the same value ``Index`` would have produced.
    """
    normalized = cells.first_text(row, "variant", "ID", "Index")
    if normalized:
        return normalized
    chrom = cells.text(row.get("Chromosome"))
    start = cells.text(row.get("Start"))
    ref = cells.text(row.get("Reference"))
    alt = cells.text(row.get("Variant"))
    if all((chrom, start, ref, alt)):
        return f"{chrom}-{start}-{ref}-{alt}"
    return ""


def lens_variant_id(row) -> str:
    """Return a stable LENS antigen identity.

    Point variants use coordinates plus alleles. Fusion rows deliberately have
    no ``variant_coords``; identify those by their caller fusion ID and paired
    breakpoints instead of collapsing every fusion in a report onto ``""``.
    """
    coords = external_text(row.get("variant"))
    ref = (
        external_text(row.get("snv_ref_allele"))
        or external_text(row.get("indel_ref_allele"))
    )
    alt = (
        external_text(row.get("snv_alt_allele"))
        or external_text(row.get("indel_alt_allele"))
    )
    if ref or alt:
        return f"{coords}:{ref}>{alt}"
    if external_text(row.get("antigen_source")).upper() == "FUSION":
        fusion_id = external_text(row.get("fusion_id"))
        left = external_text(row.get("fusion_left_breakpoint"))
        right = external_text(row.get("fusion_right_breakpoint"))
        parts = tuple(value for value in (fusion_id, left, right) if value)
        if parts:
            return "FUSION:" + "|".join(parts)
    antigen_source = external_text(row.get("antigen_source")).upper()
    if antigen_source == "SPLICE":
        parts = tuple(filter(None, (
            external_text(row.get("splice_description")),
            external_text(row.get("splice_coords")),
            external_text(row.get("gene_id")),
            external_text(row.get("origin_descriptor")),
        )))
        if parts:
            return "SPLICE:" + "|".join(parts)
    if antigen_source == "CTA/SELF":
        source = cells.first_text(
            row, "origin_descriptor", "gene_id", "gene_name", "gene"
        )
        if source:
            return "CTA/SELF:" + source
    if antigen_source == "ERV":
        source = cells.first_text(row, "erv_orf_id", "origin_descriptor")
        if source:
            return "ERV:" + source
    return coords


@dataclass(frozen=True)
class ExternalPredictionKey:
    """Complete provenance and peptide position for one score group.

    Allele and predictor are deliberately absent: they are leaves within one
    candidate score group. Variant, gene, transcript, source context, peptide,
    and offset are present because none of those fields is individually unique.
    """

    source_format: str
    schema_version: int = 1
    variant_id: str = ""
    antigen_source: str = ""
    gene_ids: tuple[str, ...] = ()
    gene_names: tuple[str, ...] = ()
    transcript_ids: tuple[str, ...] = ()
    # The row's own gene / transcript, before the multi-value columns are
    # folded in. The sets above are sorted so that two rows listing the same
    # genes in different orders resolve to one identity — which makes
    # ``gene_names[0]`` alphabetical, not primary. Anything labelling a
    # construct must use these instead.
    primary_gene_name: str = ""
    primary_transcript_id: str = ""
    species: str = ""
    peptide: str = ""
    source_sequence: str = ""
    offset: int = 0
    input_id: str = ""

    def __post_init__(self):
        if not self.source_format:
            raise ValueError("External prediction source format is required")
        if self.schema_version != 1:
            raise ValueError(
                f"Unsupported external prediction schema {self.schema_version}")
        if not self.peptide:
            raise ValueError("External prediction peptide is required")
        if self.offset < 0:
            raise ValueError("External prediction offset cannot be negative")
        # The key is only a usable join target if its position fields describe
        # a real position. Enforcing it here means every producer is held to
        # the same invariant instead of each one re-checking (or forgetting).
        if self.source_sequence:
            window = self.source_sequence[
                self.offset:self.offset + len(self.peptide)]
            if window != self.peptide:
                raise ValueError(
                    "External prediction peptide %r is not at offset %d of "
                    "its source sequence" % (self.peptide, self.offset))
        for name in ("gene_ids", "gene_names", "transcript_ids"):
            values = tuple(sorted(set(getattr(self, name))))
            object.__setattr__(self, name, values)

    # Annotation carried alongside the key but deliberately outside its
    # identity. Which gene a report *named first* for a row is presentation,
    # not biology: two rows listing the same genes in different orders
    # describe the same candidate, and folding order into the identity would
    # split them — the exact fragility the sorted sets above prevent.
    NON_IDENTITY_FIELDS = ("primary_gene_name", "primary_transcript_id")

    def payload(self, include_position=True) -> dict:
        """Return the canonical JSON-compatible identity fields."""
        result = asdict(self)
        if not self.input_id:
            result.pop("input_id")
        for name in self.NON_IDENTITY_FIELDS:
            result.pop(name, None)
        if not include_position:
            result.pop("peptide")
            result.pop("offset")
        return result

    @property
    def ordered_transcript_ids(self) -> tuple[str, ...]:
        """Transcript IDs with the row's own first.

        ``transcript_ids`` is sorted for identity stability, so its first
        element is alphabetical. Anything that treats one transcript as
        representative — construct annotation, varcode cross-checks — wants
        the one the report actually named for this row.
        """
        if not self.primary_transcript_id:
            return self.transcript_ids
        return (self.primary_transcript_id,) + tuple(
            t for t in self.transcript_ids if t != self.primary_transcript_id)

    def canonical_json(self, *, include_position: bool = True) -> str:
        """Canonical sorted JSON serialization of the identity payload."""
        return json.dumps(
            self.payload(include_position=include_position),
            sort_keys=True,
            separators=(",", ":"),
        )

    @property
    def legacy_identifier(self) -> str:
        """Historical JSON-blob prediction identifier retained for legacy archive lookup."""
        return self.canonical_json(include_position=True)

    @property
    def legacy_construct_identifier(self) -> str:
        """Historical JSON-blob construct identifier retained for legacy lookup."""
        return self.canonical_json(include_position=False)

    @property
    def identifier(self) -> str:
        """Short deterministic content-addressed prediction-group token."""
        digest = hashlib.sha256(
            self.canonical_json(include_position=True).encode("utf-8")
        ).hexdigest()[:PREDICTION_ID_HEX_LENGTH]
        return f"{format_prediction_id_prefix(self.source_format)}:{digest}"

    @property
    def construct_identifier(self) -> str:
        """Short deterministic identity of the source context for one construct.

        Multiple candidate epitopes from the same source window share this
        value. The peptide and offset are omitted while all biological source
        provenance — including ``source_sequence`` — remains.

        On formats that ship no flanking source-protein window (notably
        pVACseq, where ``source_sequence == peptide`` and ``offset == 0``),
        each distinct peptide intentionally has its own construct identity:
        sibling candidate peptides from the same variant cannot be bundled
        into one construct without a shared source window (#356).
        """
        digest = hashlib.sha256(
            self.canonical_json(include_position=False).encode("utf-8")
        ).hexdigest()[:PREDICTION_ID_HEX_LENGTH]
        return f"{format_prediction_id_prefix(self.source_format)}:ctx:{digest}"

    def matches_identifier(self, candidate_id: str) -> bool:
        """Return True if *candidate_id* matches this key's token or legacy JSON form."""
        return candidate_id == self.identifier or candidate_id == self.legacy_identifier

    @classmethod
    def from_payload(cls, payload: Mapping[str, Any]) -> "ExternalPredictionKey":
        """Construct a key from a canonical identity payload mapping."""
        data = dict(payload)
        for name in ("gene_ids", "gene_names", "transcript_ids"):
            data[name] = tuple(data.get(name) or ())
        return cls(**data)

    @classmethod
    def from_identifier(
        cls,
        identifier: str,
        *,
        provenance: Mapping[str, Any] | None = None,
    ) -> "ExternalPredictionKey":
        """Reconstruct a key from a compact token (via *provenance*) or legacy JSON.

        The annotation fields in :data:`NON_IDENTITY_FIELDS` are absent from
        the identity by design, so a reconstructed key carries the identity
        but not the report's own naming order.
        """
        if provenance is not None and identifier in provenance:
            entry = provenance[identifier]
            if isinstance(entry, cls):
                return cls.from_payload(entry.payload())
            if isinstance(entry, Mapping):
                return cls.from_payload(entry)
            if isinstance(entry, str):
                return cls.from_payload(json.loads(entry))
            raise TypeError(
                f"Unsupported provenance entry type for {identifier!r}: {type(entry).__name__}"
            )
        if isinstance(identifier, str) and identifier.lstrip().startswith("{"):
            return cls.from_payload(json.loads(identifier))
        raise ValueError(
            f"Compact prediction identifier {identifier!r} cannot be decoded "
            "without a provenance mapping; pass provenance=..."
        )

    @classmethod
    def from_lens_row(cls, row) -> "ExternalPredictionKey | None":
        """Build the exact score-group key for one raw LENS row."""
        peptide = external_text(row.get("peptide"))
        source_sequence = external_text(row.get("pep_context"))
        if not peptide:
            return None
        if source_sequence:
            offset = source_sequence.find(peptide)
            if offset < 0:
                return None
        else:
            source_sequence = peptide
            offset = 0
        return cls(
            source_format="lens",
            variant_id=lens_variant_id(row),
            antigen_source=external_text(row.get("antigen_source")),
            gene_ids=external_values(
                row.get("gene_id"),
                row.get("all_gene_ids_encoding_peptide"),
            ),
            gene_names=external_values(
                row.get("gene"),
                row.get("all_gene_names_encoding_peptide"),
            ),
            transcript_ids=external_values(
                row.get("transcript_id"),
                row.get("all_transcript_ids_encoding_peptide"),
            ),
            primary_gene_name=cells.text(row.get("gene")),
            primary_transcript_id=cells.text(row.get("transcript_id")),
            species=external_text(row.get("species")),
            peptide=peptide,
            source_sequence=source_sequence,
            offset=offset,
        )

    @classmethod
    def from_pvacseq_row(cls, row) -> "ExternalPredictionKey | None":
        """Build the exact score-group key for either pVACseq flavor."""
        peptide = (
            external_text(row.get("peptide"))
            or external_text(row.get("Best Peptide"))
            or external_text(row.get("MT Epitope Seq"))
        )
        if not peptide:
            return None
        return cls(
            source_format="pvacseq",
            variant_id=pvacseq_variant_id(row),
            # The aggregated and all-epitopes readers do not expose effect
            # type consistently. Variant/gene/transcript carry the stable
            # provenance; effect remains a report annotation, not identity.
            antigen_source="",
            gene_names=external_values(
                row.get("gene"), row.get("Gene"), row.get("Gene Name")),
            transcript_ids=external_values(
                row.get("transcript"),
                row.get("Best Transcript"),
                row.get("Transcript"),
            ),
            primary_gene_name=cells.first_text(
                row, "gene", "Gene", "Gene Name"),
            primary_transcript_id=cells.first_text(
                row, "transcript", "Best Transcript", "Transcript"),
            species=external_text(row.get("species")),
            peptide=peptide,
            # pVACseq ships no source-protein context, so the peptide is its
            # own window and its offset within that window is 0 by
            # definition. Carrying a source-protein offset here instead would
            # describe the peptide as sitting partway inside itself, which
            # the position invariant rejects — and rejecting it mid-load
            # would take down the whole run, where every other malformed-row
            # case skips the row.
            source_sequence=peptide,
            offset=0,
        )


def external_prediction_provenance(
    keys: Iterable[ExternalPredictionKey],
) -> dict[str, dict[str, Any]]:
    """Build a deduplicated ``{prediction_id: payload}`` lookup table once per identity.

    Parameters
    ----------
    keys : Iterable[ExternalPredictionKey]
        External prediction keys collected from one or more reports.

    Returns
    -------
    dict[str, dict[str, Any]]
        Mapping from compact ``key.identifier`` token to canonical JSON-compatible
        payload dict, suitable for writing to a companion provenance file or
        passing to ``ExternalPredictionKey.from_identifier(..., provenance=...)``.
    """
    table: dict[str, dict[str, Any]] = {}
    for key in keys:
        token = key.identifier
        payload = key.payload()
        existing = table.get(token)
        if existing is not None and existing != payload:
            raise ValueError(
                f"ExternalPredictionKey digest collision for token {token!r}"
            )
        table[token] = payload
    return table
