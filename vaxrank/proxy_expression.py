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

"""Whole-gene patient bulk-RNA and OncoRef cohort proxy expression for DNA-only ranking.

Delegates expression table loading, transcript-to-gene TPM roll-up, Ensembl ID /
``_PAR_Y`` normalization, and OncoRef cancer-type cohort surrogate lookup to
``topiary.rna`` (:class:`~topiary.rna.BulkGeneExpressionLookup`,
:class:`~topiary.rna.CohortProxyExpressionLookup`,
:func:`~topiary.rna.rollup_transcript_tpm_to_gene`, and
:func:`~topiary.rna.validate_human_host_for_cohort_expression`).

Cohort reference expression (e.g. TCGA/Treehouse median clean TPM for ``SKCM``)
stays tagged as ``"approximated"`` cohort proxy expression and *never* populates
variant-covering RNA read counts (``n_alt_reads`` remains ``0``).
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from topiary.rna import (
    BulkGeneExpressionLookup,
    CohortProxyExpressionLookup,
    GeneExpressionLookupEntry,
    HUMAN_TAXON_ID,
    PATIENT_BULK_RNA_SOURCE,
    classify_expression_unit,
    rollup_transcript_tpm_to_gene as _topiary_rollup_transcript_tpm_to_gene,
    validate_human_host_for_cohort_expression,
)

PATIENT_BULK_RNA_CODE = PATIENT_BULK_RNA_SOURCE

__all__ = [
    "HUMAN_TAXON_ID",
    "PATIENT_BULK_RNA_CODE",
    "ProxyGeneExpression",
    "OncoRefProxyExpressionLookup",
    "PatientBulkExpressionLookup",
    "classify_non_tpm_expression_unit",
    "rollup_transcript_tpm_to_gene",
    "validate_human_host_for_proxy_expression",
    "resolve_proxy_expression_gene",
]

_NON_TPM_UNIT_LABELS = {
    "counts": "counts",
    "fpkm": "FPKM",
    "rpkm": "RPKM",
    "cpm": "CPM",
    "log_expression": "log-transformed expression",
    "zscore": "z-score",
}


@dataclass(frozen=True)
class ProxyGeneExpression(GeneExpressionLookupEntry):
    """Whole-gene expression summary for one gene from OncoRef or patient bulk RNA.

    Subclasses :class:`topiary.rna.GeneExpressionLookupEntry` and exposes
    ``.normalization`` as an alias for ``.unit`` for Vaxrank callers.
    """

    @property
    def normalization(self) -> str:
        return self.unit

    @classmethod
    def from_topiary_entry(
        cls,
        entry: GeneExpressionLookupEntry,
        *,
        cancer_code: Optional[str] = None,
        normalization: Optional[str] = None,
    ) -> "ProxyGeneExpression":
        """Convert a :class:`topiary.rna.GeneExpressionLookupEntry` into ``ProxyGeneExpression``."""
        return cls(
            tpm=entry.tpm,
            source=entry.source,
            provenance=entry.provenance,
            unit=normalization if normalization is not None else entry.unit,
            cancer_code=cancer_code if cancer_code is not None else (entry.cancer_code or ""),
            q1_tpm=entry.q1_tpm,
            q3_tpm=entry.q3_tpm,
            n_samples=entry.n_samples,
            source_cohort=entry.source_cohort,
            data_version=entry.data_version,
            matched_by=entry.matched_by,
        )


class OncoRefProxyExpressionLookup(CohortProxyExpressionLookup):
    """Whole-gene median TPM lookup for a single OncoRef human cancer type.

    Thin Vaxrank adapter over :class:`topiary.rna.CohortProxyExpressionLookup`
    returning :class:`ProxyGeneExpression` records tagged ``provenance="approximated"``.

    Parameters
    ----------
    cancer_type : str
        Canonical OncoRef cancer code (e.g. ``SKCM``, ``BRCA``, ``SARC_OS``)
        or common-name alias (e.g. ``melanoma``, ``breast``, ``osteosarcoma``).
    """

    def __init__(self, cancer_type: str):
        if not isinstance(cancer_type, str) or not cancer_type.strip():
            raise ValueError("--proxy-expression-cancer-type must be a non-empty cancer code or name")
        super().__init__(cancer_type)

    def lookup(
        self,
        *,
        gene_id: Optional[str] = None,
        gene_name: Optional[str] = None,
    ) -> Optional[ProxyGeneExpression]:
        """Look up whole-gene cohort median clean TPM by Ensembl gene ID, then symbol."""
        entry = super().lookup(gene_id=gene_id, gene_name=gene_name)
        if entry is None:
            return None
        return ProxyGeneExpression.from_topiary_entry(entry)


def classify_non_tpm_expression_unit(column_name: str) -> Optional[str]:
    """Return a human-readable unit label if ``column_name`` denotes a non-TPM unit.

    Delegates unit classification to :func:`topiary.rna.classify_expression_unit`.
    Returns ``None`` for linear TPM / nTPM columns or custom column names without
    a recognized non-TPM unit marker.
    """
    unit = classify_expression_unit(str(column_name or ""))
    if unit is None:
        return None
    return _NON_TPM_UNIT_LABELS.get(unit)


def rollup_transcript_tpm_to_gene(
    input_path: str | Path,
    output_path: str | Path,
    *,
    genome=None,
    id_column: Optional[str] = None,
    value_column: Optional[str] = None,
    allow_unmapped: bool = False,
) -> Path:
    """Roll up a transcript-level TPM table to a gene-level ``gene_id\\tgene_symbol\\ttpm`` TSV.

    Delegates directly to :func:`topiary.rna.rollup_transcript_tpm_to_gene`.
    """
    return _topiary_rollup_transcript_tpm_to_gene(
        input_path,
        output_path,
        genome=genome,
        id_column=id_column,
        value_column=value_column,
        allow_unmapped=allow_unmapped,
    )


class PatientBulkExpressionLookup(BulkGeneExpressionLookup):
    """Whole-gene patient bulk-RNA TPM lookup for 0-read DNA-only loci.

    Thin Vaxrank adapter over :class:`topiary.rna.BulkGeneExpressionLookup`
    exposing the same ``.lookup(gene_id=..., gene_name=...)`` interface as
    :class:`OncoRefProxyExpressionLookup` while preserving ``provenance="measured"``
    and never fabricating variant-covering alt RNA read counts (``n_alt_reads``
    remains ``0``).
    """

    def __init__(
        self,
        path: str | Path,
        *,
        id_column: Optional[str] = None,
        value_column: Optional[str] = None,
        genome=None,
        require_transcript_rollup: bool = False,
        allow_unmapped: bool = False,
    ):
        super().__init__(
            path,
            id_column=id_column,
            value_column=value_column,
            genome=genome,
            require_unit=("tpm", "ntpm"),
            require_transcript_rollup=require_transcript_rollup,
            allow_unmapped=allow_unmapped,
        )
        self.cancer_code = PATIENT_BULK_RNA_CODE
        if self.unit == "ntpm" or self.value_column.strip().lower() in (
            "ntpm",
            "n_tpm",
            "normalized_tpm",
        ):
            self.normalization = "nTPM"
        else:
            self.normalization = "TPM"

    def lookup(
        self,
        *,
        gene_id: Optional[str] = None,
        gene_name: Optional[str] = None,
    ) -> Optional[ProxyGeneExpression]:
        """Look up patient bulk-RNA whole-gene expression by gene ID, then symbol."""
        entry = super().lookup(gene_id=gene_id, gene_name=gene_name)
        if entry is None:
            return None
        return ProxyGeneExpression.from_topiary_entry(
            entry,
            cancer_code=self.cancer_code,
            normalization=self.normalization,
        )


def validate_human_host_for_proxy_expression(host_taxon_id: Optional[int], cancer_type: str) -> None:
    """Reject non-human hosts when human OncoRef cohort expression is requested."""
    validate_human_host_for_cohort_expression(
        species=None,
        host_taxon_id=host_taxon_id,
        cancer_type=cancer_type,
    )


def _transcript_gene_identity(transcript) -> tuple[Optional[str], Optional[str]]:
    if transcript is None:
        return None, None
    gene_id = getattr(transcript, "gene_id", None) or getattr(getattr(transcript, "gene", None), "id", None)
    gene_name = getattr(transcript, "gene_name", None) or getattr(getattr(transcript, "gene", None), "name", None)
    return (str(gene_id) if gene_id else None), (str(gene_name) if gene_name else None)


def _resolve_transcript_by_id(transcript_id: Optional[str], transcripts_by_id: dict, genome) -> object:
    if not transcript_id:
        return None
    if transcript_id in transcripts_by_id:
        return transcripts_by_id[transcript_id]
    if genome is not None and hasattr(genome, "transcript_by_id"):
        try:
            return genome.transcript_by_id(transcript_id)
        except Exception:
            return None
    return None


def resolve_proxy_expression_gene(fragment) -> tuple[Optional[str], Optional[str], bool]:
    """Resolve ``(gene_id, gene_name, is_upstream_complex)`` for cohort proxy lookup.

    For structural / complex variants (e.g. gene fusions, translocations,
    multi-segment rearrangements), transcription of the chimeric product is
    driven by the 5' gene *upstream of the breakpoint* rather than the 3'
    downstream partner. Resolution priority:

    1. Explicit 5' (upstream-of-breakpoint) transcript from
       ``dna_effect_selection['five_prime_transcript_id']`` or
       ``effect.five_prime_transcript``.
    2. First (5'-most, upstream-of-breakpoint) transcript segment in
       ``effect.mutant_transcript.reference_segments`` for multi-segment
       rearrangements.
    3. If ``dna_effect_selection['three_prime_transcript_id']`` matches the
       primary transcript on a two-transcript fusion without an explicit 5' ID,
       select the partner transcript as the 5' upstream gene.
    4. Primary transcript (``supporting_reference_transcripts[0]`` /
       ``effect.transcript``) and ``fragment.gene_name``.
    """
    transcripts = tuple(getattr(fragment, "supporting_reference_transcripts", ()) or ())
    transcripts_by_id = {
        str(getattr(t, "id", None) or getattr(t, "transcript_id", "")): t
        for t in transcripts
        if getattr(t, "id", None) or getattr(t, "transcript_id", None)
    }
    variant = getattr(fragment, "variant", None)
    genome = getattr(variant, "genome", None)
    selection = getattr(fragment, "dna_effect_selection", None) or {}

    # 1. Explicit 5' (upstream-of-breakpoint) transcript from selection provenance
    five_prime_id = selection.get("five_prime_transcript_id")
    if five_prime_id:
        tx = _resolve_transcript_by_id(str(five_prime_id), transcripts_by_id, genome)
        gene_id, gene_name = _transcript_gene_identity(tx)
        if gene_id or gene_name:
            return gene_id, gene_name, True

    # Inspect predicted effect for complex / structural variants when available.
    effect = None
    try:
        effect = fragment.predicted_effect() if hasattr(fragment, "predicted_effect") else None
    except Exception:
        effect = None

    five_prime_tx = getattr(effect, "five_prime_transcript", None)
    if five_prime_tx is not None:
        gene_id, gene_name = _transcript_gene_identity(five_prime_tx)
        if gene_id or gene_name:
            return gene_id, gene_name, True

    # 2. First (5'-most / upstream-of-breakpoint) segment in multi-segment MutantTranscript
    model = getattr(effect, "mutant_transcript", None)
    segments = getattr(model, "reference_segments", None) or ()
    if segments:
        first_source = getattr(segments[0], "source", None)
        if isinstance(first_source, str):
            first_tx = _resolve_transcript_by_id(first_source, transcripts_by_id, genome)
        else:
            first_tx = first_source
        gene_id, gene_name = _transcript_gene_identity(first_tx)
        if gene_id or gene_name:
            is_complex = len(segments) > 1 or bool(selection.get("partner_transcript_id"))
            return gene_id, gene_name, is_complex

    # 3. If primary transcript is explicitly the 3' partner, pick the other transcript
    three_prime_id = selection.get("three_prime_transcript_id")
    primary_id = selection.get("transcript_id")
    partner_id = selection.get("partner_transcript_id")
    if three_prime_id and primary_id and three_prime_id == primary_id and partner_id:
        tx = _resolve_transcript_by_id(str(partner_id), transcripts_by_id, genome)
        gene_id, gene_name = _transcript_gene_identity(tx)
        if gene_id or gene_name:
            return gene_id, gene_name, True

    # 4. Default: primary transcript / fragment gene
    primary_tx = transcripts[0] if transcripts else getattr(effect, "transcript", None)
    gene_id, gene_name = _transcript_gene_identity(primary_tx)
    gene_name = gene_name or (getattr(fragment, "gene_name", None) or None)
    return gene_id, gene_name, False
