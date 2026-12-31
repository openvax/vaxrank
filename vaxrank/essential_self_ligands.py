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

"""Conservative self-epitope avoidance from OncoRef essential tissues and Hitlist MS ligands.

Implements Vaxrank's default, non-disruptive ("milquetoast") safety screen:

1. Resolve essential adult human tissues from :mod:`oncoref` (reviewed ``vital``
   tissues from :mod:`oncoref.tissue_tiers`, or explicit safety tissue groups
   from :func:`oncoref.safety_tissue_mapping_table`) and identify their highly
   expressed genes from :func:`oncoref.hpa.hpa_rna_consensus` (default
   ``nTPM >= 50.0``). No cancer-testis antigen (CTA) exemption is applied: any
   gene expressed above threshold in a safety-list tissue enters the safety
   list, and even if a peptide is inside a CTA antigen it is treated as unsafe
   when encoded by a safety-list-tissue gene.
2. Query locally installed :mod:`hitlist` mass-spectrometry immunopeptidomics
   data (read-only; never downloads or rebuilds) via candidate-k-mer pushdown
   to find experimentally validated MHC ligands originating from those highly
   expressed essential-tissue genes and compatible with the patient's MHC alleles.
3. Try to avoid encoding those validated self epitopes by shifting then trimming
   vaccine antigen windows while preserving target neoepitopes, and by scanning
   final emitted peptide/mRNA constructs. Candidates are never dropped or
   hard-aborted when an unavoidable self epitope remains; instead, the window
   with fewest encoded validated self ligands is retained with an explicit
   advisory finding.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from functools import lru_cache
import json
import logging
import math
from pathlib import Path
import re
from typing import Any, Optional

import pandas as pd
from serializable import DataclassSerializable

from .amino_acids import has_only_standard_amino_acids
from .file_digest import file_sha256
from .identifiers import normalize_ensembl_gene_id, normalize_mhc_allele
from .ms_evidence import mhc_species_compatible

logger = logging.getLogger(__name__)

DEFAULT_ESSENTIAL_TISSUE_TIERS: tuple[str, ...] = ("vital",)
VALID_ESSENTIAL_TISSUE_TIERS: tuple[str, ...] = ("vital", "protected", "manageable", "disposable")
DEFAULT_MIN_ESSENTIAL_NTPM: float = 50.0
DEFAULT_VALIDATED_LIGAND_LENGTHS: tuple[int, ...] = (8, 9, 10, 11, 12, 13, 14, 15)
DEFAULT_MIN_MS_OBSERVATIONS: int = 1
HITLIST_V1_NEGATIVE_OUTCOMES: frozenset[str] = frozenset({
    "negative",
    "not_detected",
    "absent",
    "below_threshold",
    "non_positive",
})

HPA_RNA_CONSENSUS_SOURCE = "hpa_rna_consensus"

HITLIST_SOURCE_V2_RELEASE = "hitlist_v2_release"
HITLIST_SOURCE_V1_BUNDLE = "hitlist_v1_bundle"
HITLIST_SOURCE_INJECTED = "injected"

HITLIST_STATUS_CAPTURED = "captured"
HITLIST_STATUS_NOT_INSTALLED = "hitlist_not_installed"
HITLIST_STATUS_NON_HUMAN = "unavailable_non_human_species"
HITLIST_STATUS_NO_CANDIDATES = "no_candidates"

_V2_REQUIRED_FILES: tuple[str, ...] = (
    "manifest.json",
    "proteins.parquet",
    "peptide_mappings.parquet",
    "mhc_ms_peptides.parquet",
    "samples.parquet",
    "mhc.parquet",
)
_V2_RELEASE_NAME_RE = re.compile(r"^v(\d+)$")


@dataclass(frozen=True)
class EssentialTissueSet(DataclassSerializable):
    """Resolved adult human essential HPA RNA tissues from OncoRef."""

    tissues: tuple[str, ...]
    tissue_group_by_tissue: dict[str, str]
    tissue_tiers: tuple[str, ...] = DEFAULT_ESSENTIAL_TISSUE_TIERS
    tissue_groups: Optional[tuple[str, ...]] = None
    oncoref_version: str = ""
    tissue_tiers_policy_id: str = ""

    def __post_init__(self):
        cleaned = tuple(sorted({str(t).strip() for t in self.tissues if str(t).strip()}))
        if not cleaned:
            raise ValueError("EssentialTissueSet requires at least one tissue")
        object.__setattr__(self, "tissues", cleaned)


@dataclass(frozen=True)
class EssentialTissueGene(DataclassSerializable):
    """One non-CTA gene highly expressed in one or more essential tissues."""

    gene_id: str
    gene_name: str
    max_ntpm: float
    max_tissue: str
    tissue_ntpm: tuple[tuple[str, float], ...]
    tissue_groups: tuple[str, ...] = ()

    def __post_init__(self):
        gid = normalize_ensembl_gene_id(self.gene_id)
        if not gid:
            raise ValueError("EssentialTissueGene requires a valid gene_id")
        if isinstance(self.max_ntpm, bool) or not math.isfinite(float(self.max_ntpm)):
            raise ValueError(f"max_ntpm must be finite; got {self.max_ntpm!r}")
        object.__setattr__(self, "gene_id", gid)
        object.__setattr__(self, "max_ntpm", float(self.max_ntpm))
        object.__setattr__(self, "tissue_groups", tuple(sorted(set(self.tissue_groups))))


@dataclass(frozen=True)
class EssentialTissueGeneSet(DataclassSerializable):
    """Genes exceeding ``min_ntpm`` in OncoRef essential tissues."""

    tissues: EssentialTissueSet
    min_ntpm: float
    genes: tuple[EssentialTissueGene, ...]
    hpa_version: str = ""
    hpa_source_sha256: str = ""
    hpa_source_path: str = ""

    def __post_init__(self):
        if isinstance(self.min_ntpm, bool) or not math.isfinite(float(self.min_ntpm)) or float(self.min_ntpm) < 0.0:
            raise ValueError(f"min_ntpm must be finite and >= 0; got {self.min_ntpm!r}")
        object.__setattr__(self, "min_ntpm", float(self.min_ntpm))
        object.__setattr__(
            self,
            "genes",
            tuple(sorted(self.genes, key=lambda g: g.gene_id)),
        )

    def gene_map(self) -> dict[str, EssentialTissueGene]:
        """Return ``{gene_id: EssentialTissueGene}`` lookup dictionary."""
        return {gene.gene_id: gene for gene in self.genes}


@dataclass(frozen=True)
class ValidatedEssentialSelfLigand(DataclassSerializable):
    """One MS-validated self MHC ligand from a highly expressed essential-tissue gene."""

    peptide: str
    gene_ids: tuple[str, ...]
    gene_names: tuple[str, ...]
    max_essential_ntpm: float
    essential_tissues: tuple[str, ...]
    essential_tissue_groups: tuple[str, ...] = ()
    n_ms_observations: int = 1
    n_monoallelic_observations: int = 0
    n_healthy_tissue_observations: int = 0
    observed_alleles: tuple[str, ...] = ()
    matched_patient_alleles: tuple[str, ...] = ()

    def __post_init__(self):
        pep = str(self.peptide).strip().upper()
        if not pep or not has_only_standard_amino_acids(pep):
            raise ValueError(f"Validated ligand peptide must use standard amino acids: {self.peptide!r}")
        object.__setattr__(self, "peptide", pep)
        object.__setattr__(self, "gene_ids", tuple(sorted({normalize_ensembl_gene_id(g) for g in self.gene_ids if str(g).strip()})))
        object.__setattr__(self, "gene_names", tuple(sorted({str(g).strip() for g in self.gene_names if str(g).strip()})))
        object.__setattr__(self, "essential_tissues", tuple(sorted({str(t).strip() for t in self.essential_tissues if str(t).strip()})))
        object.__setattr__(self, "essential_tissue_groups", tuple(sorted({str(g).strip() for g in self.essential_tissue_groups if str(g).strip()})))
        object.__setattr__(self, "observed_alleles", tuple(sorted(set(self.observed_alleles))))
        object.__setattr__(self, "matched_patient_alleles", tuple(sorted(set(self.matched_patient_alleles))))


@dataclass(frozen=True)
class ValidatedEssentialSelfIndex(DataclassSerializable):
    """Candidate-scoped index of Hitlist MS-validated essential-tissue self ligands."""

    status: str
    ligands: tuple[ValidatedEssentialSelfLigand, ...] = ()
    patient_alleles: tuple[str, ...] = ()
    peptide_lengths: tuple[int, ...] = DEFAULT_VALIDATED_LIGAND_LENGTHS
    essential_gene_count: int = 0
    essential_tissues: tuple[str, ...] = ()
    min_essential_ntpm: float = DEFAULT_MIN_ESSENTIAL_NTPM
    hitlist_source: str = ""
    hitlist_path: str = ""
    hitlist_version: str = ""
    provenance: dict[str, Any] = field(default_factory=dict)
    queried_kmers: tuple[str, ...] = ()

    def __post_init__(self):
        object.__setattr__(
            self,
            "ligands",
            tuple(sorted(self.ligands, key=lambda lig: lig.peptide)),
        )
        object.__setattr__(
            self,
            "peptide_lengths",
            tuple(sorted({int(x) for x in self.peptide_lengths if int(x) > 0})),
        )
        if self.queried_kmers:
            object.__setattr__(
                self,
                "queried_kmers",
                tuple(sorted({str(k).strip().upper() for k in self.queried_kmers if str(k).strip()})),
            )

    def ligands_by_peptide(self) -> dict[str, ValidatedEssentialSelfLigand]:
        """Return ``{peptide: ValidatedEssentialSelfLigand}`` lookup dictionary."""
        return {lig.peptide: lig for lig in self.ligands}

    def find_encoded_ligands(
        self,
        sequence: str,
    ) -> tuple[tuple[int, int, ValidatedEssentialSelfLigand], ...]:
        """Return every ``(start, end, ligand)`` occurrence encoded inside ``sequence``."""
        if not sequence or not self.ligands:
            return ()
        seq = str(sequence).upper()
        by_pep = self.ligands_by_peptide()
        lengths = sorted({len(pep) for pep in by_pep})
        hits: list[tuple[int, int, ValidatedEssentialSelfLigand]] = []
        seq_len = len(seq)
        for length in lengths:
            if length > seq_len:
                continue
            for offset in range(0, seq_len - length + 1):
                sub = seq[offset:offset + length]
                lig = by_pep.get(sub)
                if lig is not None:
                    hits.append((offset, offset + length, lig))
        hits.sort(key=lambda item: (item[0], item[1], item[2].peptide))
        return tuple(hits)


def resolve_host_species(
    genome: Any = None,
    host_reference: Any = None,
) -> Optional[str]:
    """Extract the host species label from a PyEnsembl genome or HostReference."""
    if genome is not None and not isinstance(genome, str):
        latin = str(getattr(getattr(genome, "species", None), "latin_name", "") or "").strip()
        if latin:
            return latin
    if host_reference is not None:
        proteome_sp = str(
            getattr(getattr(host_reference, "proteome", None), "species", "") or ""
        ).strip()
        if proteome_sp:
            return proteome_sp
    return None


def species_is_human(
    species: Optional[str] = None,
    patient_alleles: Sequence[str] = (),
) -> bool:
    """Return True when ``species`` or ``patient_alleles`` resolves to *Homo sapiens* via mhcgnomes."""
    from mhcgnomes import ParseError, Species, parse

    human_species = Species.get("Homo sapiens")
    if species:
        raw = str(species).strip()
        if raw:
            parsed_sp = Species.get(raw)
            return parsed_sp is not None and parsed_sp == human_species
    for raw_allele in patient_alleles:
        text = str(raw_allele or "").strip()
        if not text:
            continue
        try:
            parsed = parse(text, infer_class2_pairing=False)
        except (ParseError, TypeError, ValueError):
            continue
        sp = getattr(parsed, "species", None)
        if sp is not None and sp == human_species:
            return True
    return False


def _coerce_int_ids(raw: Any) -> tuple[int, ...]:
    if raw is None or isinstance(raw, (bool, float, str, bytes)):
        return ()
    try:
        return tuple(
            int(mid)
            for mid in raw
            if mid is not None and (isinstance(mid, int) or not pd.isna(mid))
        )
    except TypeError:
        return ()


def extract_hitlist_row_mhc_ids(row: Mapping[str, Any]) -> tuple[int, ...]:
    """Return integer MHC IDs for one Hitlist v2 MS row, falling back to sample MHC IDs."""
    row_ids = _coerce_int_ids(row.get("mhc_ids"))
    if row_ids:
        return row_ids
    return _coerce_int_ids(row.get("mhc_ids_sample"))


def normalize_allele_set(alleles: Iterable[str]) -> tuple[str, ...]:
    """Normalize valid MHC allele strings via mhcgnomes, skipping coarse/unparseable labels."""
    normalized: set[str] = set()
    for raw in alleles:
        text = str(raw or "").strip()
        if not text:
            continue
        try:
            normalized.add(normalize_mhc_allele(text))
        except ValueError:
            continue
    return tuple(sorted(normalized))


def resolve_essential_tissues_from_oncoref(
    *,
    tissue_tiers: Sequence[str] = DEFAULT_ESSENTIAL_TISSUE_TIERS,
    tissue_groups: Optional[Sequence[str]] = None,
    additional_tissues: Sequence[str] = (),
    excluded_tissues: Sequence[str] = (),
) -> EssentialTissueSet:
    """Resolve essential adult human HPA RNA tissues from OncoRef.

    Parameters
    ----------
    tissue_tiers : sequence of str, default ("vital",)
        OncoRef :mod:`oncoref.tissue_tiers` severity tiers to include when
        ``tissue_groups`` is not explicitly specified.
    tissue_groups : sequence of str, optional
        Explicit OncoRef HPA safety tissue group names (e.g. ``("heart", "brain")``)
        resolved via :func:`oncoref.safety_tissue_mapping_table`. Overrides
        ``tissue_tiers`` when provided.
    additional_tissues : sequence of str, optional
        Extra HPA consensus tissue names to include.
    excluded_tissues : sequence of str, optional
        HPA consensus tissue names to exclude (case-insensitive).

    Returns
    -------
    EssentialTissueSet
    """
    import oncoref
    from oncoref import normal_tissues as oncoref_normal_tissues
    from oncoref import tissue_tiers as oncoref_tissue_tiers

    valid_tiers = tuple(oncoref_tissue_tiers.TIERS)
    selected_tiers = tuple(dict.fromkeys(str(t).strip().lower() for t in tissue_tiers if str(t).strip()))
    unknown_tiers = set(selected_tiers) - set(valid_tiers)
    if unknown_tiers:
        raise ValueError(
            f"Unknown OncoRef tissue tiers {sorted(unknown_tiers)}; expected subset of {valid_tiers}"
        )

    excluded_cf = {str(t).strip().casefold() for t in excluded_tissues if str(t).strip()}
    group_by_tissue: dict[str, str] = {}
    selected_groups: Optional[tuple[str, ...]] = None

    if tissue_groups:
        table = oncoref.safety_tissue_mapping_table()
        hpa = table.loc[table["source_name"] == HPA_RNA_CONSENSUS_SOURCE]
        available_groups = {str(g) for g in hpa["safety_group"].dropna().unique()}
        requested = tuple(sorted({str(g).strip().lower() for g in tissue_groups if str(g).strip()}))
        unknown_groups = set(requested) - available_groups
        if unknown_groups:
            raise ValueError(
                f"Unknown OncoRef safety tissue groups {sorted(unknown_groups)}; "
                f"available: {sorted(available_groups)}"
            )
        selected_groups = requested
        for row in hpa.loc[hpa["safety_group"].isin(requested)].to_dict(orient="records"):
            tissue = str(row.get("source_tissue") or "").strip()
            if tissue and tissue.casefold() not in excluded_cf:
                group_by_tissue[tissue] = str(row["safety_group"]).strip()
    else:
        if not selected_tiers:
            raise ValueError("At least one OncoRef tissue tier or tissue group must be selected")
        mappings = oncoref_normal_tissues.normal_tissue_mappings(
            species="human",
            source_id=HPA_RNA_CONSENSUS_SOURCE,
        )
        candidate_tissues = sorted({
            str(row.get("source_tissue") or "").strip()
            for row in mappings
            if str(row.get("source_tissue") or "").strip()
        })
        for tissue in candidate_tissues:
            if tissue.casefold() in excluded_cf:
                continue
            assessment = oncoref_tissue_tiers.assess(tissue, resolution="bulk")
            if assessment.get("tier") in selected_tiers:
                group_label = str(assessment.get("assessment_id") or assessment.get("tier") or "vital")
                group_by_tissue[tissue] = group_label

    for extra in additional_tissues:
        tissue = str(extra).strip()
        if tissue and tissue.casefold() not in excluded_cf and tissue not in group_by_tissue:
            group_by_tissue[tissue] = "additional"

    if not group_by_tissue:
        raise ValueError("No essential HPA tissues remained after applying tissue filters")

    return EssentialTissueSet(
        tissues=tuple(sorted(group_by_tissue)),
        tissue_group_by_tissue=dict(sorted(group_by_tissue.items())),
        tissue_tiers=selected_tiers,
        tissue_groups=selected_groups,
        oncoref_version=str(getattr(oncoref, "__version__", "")),
        tissue_tiers_policy_id=str(oncoref_tissue_tiers.policy_id()),
    )


@lru_cache(maxsize=16)
def _cached_essential_genes_from_oncoref(
    min_ntpm: float,
    tissue_tiers: tuple[str, ...],
    tissue_groups: Optional[tuple[str, ...]],
    additional_tissues: tuple[str, ...],
    excluded_tissues: tuple[str, ...],
) -> EssentialTissueGeneSet:
    return _compute_highly_expressed_essential_genes(
        min_ntpm=min_ntpm,
        tissue_tiers=tissue_tiers,
        tissue_groups=tissue_groups,
        additional_tissues=additional_tissues,
        excluded_tissues=excluded_tissues,
        hpa_rna_frame=None,
    )


def _compute_highly_expressed_essential_genes(
    *,
    min_ntpm: float,
    tissue_tiers: tuple[str, ...],
    tissue_groups: Optional[tuple[str, ...]],
    additional_tissues: tuple[str, ...],
    excluded_tissues: tuple[str, ...],
    hpa_rna_frame: Optional[pd.DataFrame],
) -> EssentialTissueGeneSet:
    if isinstance(min_ntpm, bool) or not math.isfinite(float(min_ntpm)) or float(min_ntpm) < 0.0:
        raise ValueError(f"min_ntpm must be finite and >= 0; got {min_ntpm!r}")

    essential_tissues = resolve_essential_tissues_from_oncoref(
        tissue_tiers=tissue_tiers,
        tissue_groups=tissue_groups,
        additional_tissues=additional_tissues,
        excluded_tissues=excluded_tissues,
    )
    hpa_version = ""
    hpa_sha256 = ""
    hpa_source_path = ""
    if hpa_rna_frame is None:
        from oncoref import reference_data
        from oncoref.hpa import hpa_rna_consensus

        hpa_version = str(reference_data.resolve_version(HPA_RNA_CONSENSUS_SOURCE, None))
        source_path = Path(reference_data.ensure(HPA_RNA_CONSENSUS_SOURCE, hpa_version))
        hpa_source_path = str(source_path)
        hpa_sha256 = file_sha256(source_path)
        frame = hpa_rna_consensus(version=hpa_version)
    else:
        frame = hpa_rna_frame
        attrs = getattr(frame, "attrs", None)
        if isinstance(attrs, Mapping):
            hpa_version = str(attrs.get("version") or "")
            hpa_source_path = str(attrs.get("path") or "")
            hpa_sha256 = str(attrs.get("sha256") or "")

    required_cols = {"Gene", "Gene name", "Tissue", "nTPM"}
    missing = required_cols - set(frame.columns)
    if missing:
        raise ValueError(f"HPA RNA consensus table is missing required columns: {sorted(missing)}")

    tissue_lookup_cf = {t.casefold(): t for t in essential_tissues.tissues}
    tissue_series = frame["Tissue"].astype(str).str.strip().str.casefold()
    ntpm_series = pd.to_numeric(frame["nTPM"], errors="coerce")
    qualifying = frame.loc[
        tissue_series.isin(tissue_lookup_cf) & (ntpm_series >= float(min_ntpm))
    ].copy()
    if qualifying.empty:
        return EssentialTissueGeneSet(
            tissues=essential_tissues,
            min_ntpm=float(min_ntpm),
            genes=(),
            hpa_version=hpa_version,
            hpa_source_sha256=hpa_sha256,
            hpa_source_path=hpa_source_path,
        )

    qualifying["nTPM"] = pd.to_numeric(qualifying["nTPM"], errors="coerce")
    by_gene: dict[str, dict[str, Any]] = {}
    for row in qualifying.to_dict(orient="records"):
        raw_gid = row.get("Gene")
        if raw_gid is None or pd.isna(raw_gid):
            continue
        gid = normalize_ensembl_gene_id(str(raw_gid))
        if not gid:
            continue
        raw_name = row.get("Gene name")
        gname = "" if raw_name is None or pd.isna(raw_name) else str(raw_name).strip()
        raw_tissue = str(row.get("Tissue") or "").strip()
        canonical_tissue = tissue_lookup_cf.get(raw_tissue.casefold(), raw_tissue)
        val = float(row["nTPM"])
        if not math.isfinite(val):
            continue
        slot = by_gene.setdefault(gid, {"gene_name": gname, "tissue_ntpm": {}})
        if gname and not slot["gene_name"]:
            slot["gene_name"] = gname
        prev = slot["tissue_ntpm"].get(canonical_tissue, -1.0)
        if val > prev:
            slot["tissue_ntpm"][canonical_tissue] = val

    genes: list[EssentialTissueGene] = []
    for gid, slot in sorted(by_gene.items()):
        pairs = tuple(
            sorted(slot["tissue_ntpm"].items(), key=lambda item: (-item[1], item[0]))
        )
        max_tissue, max_val = pairs[0]
        groups = tuple(
            sorted({
                essential_tissues.tissue_group_by_tissue.get(tissue, "essential")
                for tissue, _ in pairs
            })
        )
        genes.append(
            EssentialTissueGene(
                gene_id=gid,
                gene_name=slot["gene_name"],
                max_ntpm=max_val,
                max_tissue=max_tissue,
                tissue_ntpm=pairs,
                tissue_groups=groups,
            )
        )

    return EssentialTissueGeneSet(
        tissues=essential_tissues,
        min_ntpm=float(min_ntpm),
        genes=tuple(genes),
        hpa_version=hpa_version,
        hpa_source_sha256=hpa_sha256,
        hpa_source_path=hpa_source_path,
    )


def resolve_highly_expressed_essential_genes(
    *,
    min_ntpm: float = DEFAULT_MIN_ESSENTIAL_NTPM,
    tissue_tiers: Sequence[str] = DEFAULT_ESSENTIAL_TISSUE_TIERS,
    tissue_groups: Optional[Sequence[str]] = None,
    additional_tissues: Sequence[str] = (),
    excluded_tissues: Sequence[str] = (),
    hpa_rna_frame: Optional[pd.DataFrame] = None,
) -> EssentialTissueGeneSet:
    """Resolve genes highly expressed in OncoRef essential tissues.

    No CTA exemption is applied: any gene expressed at or above ``min_ntpm`` in
    a safety-list tissue qualifies (canonical screened CTAs are absent from the
    default ``vital`` tier purely by expression, while any CTA gene or shared
    peptide expressed in a safety-list tissue remains protected).

    Parameters
    ----------
    min_ntpm : float, default 50.0
        Minimum HPA consensus RNA expression in nTPM for a gene to qualify as
        highly expressed in an essential tissue.
    tissue_tiers : sequence of str, default ("vital",)
        OncoRef :mod:`oncoref.tissue_tiers` severity tiers to include when
        ``tissue_groups`` is omitted.
    tissue_groups : sequence of str, optional
        Optional subset of OncoRef HPA safety tissue groups (``brain``, ``heart``,
        ``liver``, ``lung``, ``pancreas``).
    additional_tissues, excluded_tissues : sequence of str, optional
        Explicit HPA tissue additions or exclusions.
    hpa_rna_frame : pandas.DataFrame, optional
        Optional injected HPA RNA table (``Gene``, ``Gene name``, ``Tissue``,
        ``nTPM``) for deterministic offline testing.

    Returns
    -------
    EssentialTissueGeneSet
    """
    tiers_tuple = tuple(dict.fromkeys(str(t).strip().lower() for t in tissue_tiers if str(t).strip()))
    groups_tuple = (
        tuple(sorted({str(g).strip().lower() for g in tissue_groups if str(g).strip()}))
        if tissue_groups
        else None
    )
    add_tuple = tuple(sorted({str(t).strip() for t in additional_tissues if str(t).strip()}))
    excl_tuple = tuple(sorted({str(t).strip() for t in excluded_tissues if str(t).strip()}))
    if hpa_rna_frame is None:
        return _cached_essential_genes_from_oncoref(
            float(min_ntpm),
            tiers_tuple,
            groups_tuple,
            add_tuple,
            excl_tuple,
        )
    return _compute_highly_expressed_essential_genes(
        min_ntpm=float(min_ntpm),
        tissue_tiers=tiers_tuple,
        tissue_groups=groups_tuple,
        additional_tissues=add_tuple,
        excluded_tissues=excl_tuple,
        hpa_rna_frame=hpa_rna_frame,
    )


def is_hitlist_v2_release_dir(directory: Path) -> bool:
    """Return True when ``directory`` is a complete Hitlist v2 star-schema release."""
    if not directory.is_dir():
        return False
    if not all((directory / name).is_file() for name in _V2_REQUIRED_FILES):
        return False
    try:
        manifest = json.loads((directory / "manifest.json").read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return False
    return isinstance(manifest, dict) and manifest.get("format") == "hitlist-release-v2"


def hitlist_v1_bundle_files(directory: Path) -> Optional[tuple[Path, Path]]:
    """Return ``(ms_observations_path, peptide_mappings_path)`` if ``directory`` is a Hitlist v1 bundle."""
    if not directory.is_dir():
        return None
    mappings = directory / "peptide_mappings.parquet"
    if not mappings.is_file():
        return None
    for obs_name in ("mhc_ligand_ms_observations.parquet", "observations.parquet"):
        obs = directory / obs_name
        if obs.is_file():
            return obs, mappings
    return None


def discover_local_hitlist_source(
    explicit_path: Optional[str | Path] = None,
) -> tuple[str, Optional[Path]]:
    """Discover a local read-only Hitlist v2 release or v1 bundle without downloading.

    Parameters
    ----------
    explicit_path : str or pathlib.Path, optional
        Explicit local Hitlist v2 release directory or v1 bundle directory.
        Raises ``ValueError`` when explicitly supplied but invalid.

    Returns
    -------
    tuple[str, Optional[Path]]
        ``(source_kind, directory)`` where ``source_kind`` is
        ``"hitlist_v2_release"``, ``"hitlist_v1_bundle"``, or ``""`` when no
        local Hitlist corpus is installed.
    """
    if explicit_path is not None and str(explicit_path).strip():
        target = Path(explicit_path).expanduser().resolve()
        if is_hitlist_v2_release_dir(target):
            return HITLIST_SOURCE_V2_RELEASE, target
        if hitlist_v1_bundle_files(target) is not None:
            return HITLIST_SOURCE_V1_BUNDLE, target
        raise ValueError(
            f"Explicit Hitlist path {target} is neither a valid Hitlist v2 release "
            "nor a Hitlist v1 bundle containing MS observations and peptide_mappings.parquet"
        )

    try:
        import hitlist

        root = Path(hitlist.data_dir())
    except Exception:
        return "", None

    if not root.is_dir():
        return "", None

    # 1. Prefer the newest complete local Hitlist v2 release under <data_dir>/releases/v<N>.
    releases_dir = root / "releases"
    if releases_dir.is_dir():
        numbered: list[tuple[int, Path]] = []
        other: list[Path] = []
        for entry in releases_dir.iterdir():
            if not entry.is_dir():
                continue
            match = _V2_RELEASE_NAME_RE.match(entry.name)
            if match:
                numbered.append((int(match.group(1)), entry))
            else:
                other.append(entry)
        for _, candidate in sorted(numbered, key=lambda item: item[0], reverse=True):
            if is_hitlist_v2_release_dir(candidate):
                return HITLIST_SOURCE_V2_RELEASE, candidate
        for candidate in sorted(other, reverse=True):
            if is_hitlist_v2_release_dir(candidate):
                return HITLIST_SOURCE_V2_RELEASE, candidate

    # 2. Check Hitlist v1 dataset bundles (current pointer, then newest timestamped bundle, then root).
    bundles_dir = root / "dataset" / "bundles"
    v1_candidates: list[Path] = []
    if bundles_dir.is_dir():
        current = bundles_dir / "current"
        if current.exists():
            v1_candidates.append(current.resolve())
        for entry in sorted(bundles_dir.iterdir(), key=lambda p: p.name, reverse=True):
            if entry.name != "current" and entry.is_dir():
                v1_candidates.append(entry)
    v1_candidates.append(root)
    for candidate in v1_candidates:
        if hitlist_v1_bundle_files(candidate) is not None:
            return HITLIST_SOURCE_V1_BUNDLE, candidate

    return "", None


def extract_candidate_kmers(
    sequences: Iterable[str],
    peptide_lengths: Sequence[int] = DEFAULT_VALIDATED_LIGAND_LENGTHS,
) -> tuple[str, ...]:
    """Extract sorted unique standard-amino-acid k-mers across ``sequences``."""
    lengths = tuple(sorted({int(x) for x in peptide_lengths if int(x) > 0}))
    if not lengths:
        return ()
    kmers: set[str] = set()
    for raw_seq in sequences:
        if not isinstance(raw_seq, str):
            continue
        seq = raw_seq.strip().upper()
        seq_len = len(seq)
        for length in lengths:
            if length > seq_len:
                continue
            for offset in range(0, seq_len - length + 1):
                sub = seq[offset:offset + length]
                if has_only_standard_amino_acids(sub):
                    kmers.add(sub)
    return tuple(sorted(kmers))


def _query_hitlist_v2_release(
    release_dir: Path,
    candidate_peptides: Sequence[str],
    essential_gene_map: Mapping[str, EssentialTissueGene],
    *,
    patient_alleles: tuple[str, ...],
    match_patient_alleles: bool,
    min_ms_observations: int,
    require_monoallelic: bool,
    require_healthy_tissue: bool,
) -> tuple[tuple[ValidatedEssentialSelfLigand, ...], str, dict[str, Any]]:
    import pyarrow.dataset as ds
    import pyarrow.parquet as pq

    manifest = json.loads((release_dir / "manifest.json").read_text(encoding="utf-8"))
    hitlist_ver = str((manifest.get("versions") or {}).get("hitlist") or "")
    provenance = {
        "hitlist_release_format": manifest.get("format"),
        "hitlist_schema_version": manifest.get("schema_version"),
        "hitlist_built_at": manifest.get("built_at"),
        "hitlist_manifest_sha256": file_sha256(release_dir / "manifest.json"),
    }

    # Step 1: Map candidate k-mers -> protein_id -> human essential genes in pure PyArrow.
    pmap_tbl = ds.dataset(release_dir / "peptide_mappings.parquet", format="parquet").to_table(
        columns=["peptide", "protein_id"],
        filter=ds.field("peptide").isin(list(candidate_peptides)),
    )
    if pmap_tbl.num_rows == 0:
        return (), hitlist_ver, provenance

    protein_ids = pmap_tbl["protein_id"].unique().to_pylist()
    prots_tbl = ds.dataset(release_dir / "proteins.parquet", format="parquet").to_table(
        columns=["protein_id", "species", "gene_id"],
        filter=ds.field("protein_id").isin(protein_ids),
    )
    if prots_tbl.num_rows == 0:
        return (), hitlist_ver, provenance

    # Evaluate mhc_species_compatible once per unique species string, then filter in C++ Arrow.
    human_species = [
        sp
        for sp in prots_tbl["species"].unique().to_pylist()
        if sp is not None and mhc_species_compatible(str(sp), "Homo sapiens")
    ]
    if not human_species:
        return (), hitlist_ver, provenance
    prots_tbl = prots_tbl.filter(ds.field("species").isin(human_species))
    if prots_tbl.num_rows == 0:
        return (), hitlist_ver, provenance

    raw_to_norm_gene: dict[str, str] = {}
    for raw_gid in prots_tbl["gene_id"].unique().to_pylist():
        if raw_gid is None:
            continue
        raw_str = str(raw_gid)
        norm_gid = normalize_ensembl_gene_id(raw_str)
        if norm_gid in essential_gene_map:
            raw_to_norm_gene[raw_str] = norm_gid
    if not raw_to_norm_gene:
        return (), hitlist_ver, provenance

    prots_tbl = prots_tbl.filter(
        ds.field("gene_id").isin(list(raw_to_norm_gene))
    ).select(["protein_id", "gene_id"])
    joined_tbl = pmap_tbl.join(prots_tbl, keys="protein_id", join_type="inner")
    if joined_tbl.num_rows == 0:
        return (), hitlist_ver, provenance

    genes_by_peptide: dict[str, set[str]] = {}
    for pep, raw_gid in zip(
        joined_tbl["peptide"].to_pylist(),
        joined_tbl["gene_id"].to_pylist(),
    ):
        norm_gid = raw_to_norm_gene.get(str(raw_gid))
        if pep is not None and norm_gid is not None:
            genes_by_peptide.setdefault(str(pep).upper(), set()).add(norm_gid)
    essential_peptides = sorted(genes_by_peptide)
    if not essential_peptides:
        return (), hitlist_ver, provenance

    # Step 2: Query MS-eluted MHC ligands strictly for those essential-gene k-mers.
    ms_path = release_dir / "mhc_ms_peptides.parquet"
    ms_schema = set(pq.read_schema(ms_path).names)
    ms_filter = (
        ds.field("peptide").isin(essential_peptides)
        & (ds.field("detected") == True)  # noqa: E712
        & (ds.field("is_potential_contaminant") == False)  # noqa: E712
    )
    if "eligibility_status" in ms_schema:
        ms_filter = ms_filter & (ds.field("eligibility_status") == "admitted")
    if "is_predicted_restriction" in ms_schema:
        ms_filter = ms_filter & (ds.field("is_predicted_restriction") == False)  # noqa: E712

    ms_tbl = ds.dataset(ms_path, format="parquet").to_table(
        columns=["peptide", "sample_id", "mhc_ids"],
        filter=ms_filter,
    )
    if ms_tbl.num_rows == 0:
        return (), hitlist_ver, provenance

    sample_ids = ms_tbl["sample_id"].unique().to_pylist()
    samples_filter = ds.field("sample_id").isin(sample_ids)
    if require_monoallelic:
        samples_filter = samples_filter & (ds.field("is_monoallelic") == True)  # noqa: E712
    samples_tbl = ds.dataset(release_dir / "samples.parquet", format="parquet").to_table(
        columns=["sample_id", "species_mhc", "is_monoallelic", "disease_category", "mhc_ids"],
        filter=samples_filter,
    )
    if samples_tbl.num_rows == 0:
        return (), hitlist_ver, provenance

    human_mhc_species = [
        sp
        for sp in samples_tbl["species_mhc"].unique().to_pylist()
        if sp is not None and mhc_species_compatible(str(sp), "Homo sapiens")
    ]
    if not human_mhc_species:
        return (), hitlist_ver, provenance
    sample_expr = ds.field("species_mhc").isin(human_mhc_species)
    if require_healthy_tissue:
        healthy_vals = [
            cat
            for cat in samples_tbl["disease_category"].unique().to_pylist()
            if cat is not None and str(cat).strip().lower() == "healthy"
        ]
        if not healthy_vals:
            return (), hitlist_ver, provenance
        sample_expr = sample_expr & ds.field("disease_category").isin(healthy_vals)
    samples_tbl = samples_tbl.filter(sample_expr).select(
        ["sample_id", "is_monoallelic", "disease_category", "mhc_ids"]
    )
    if samples_tbl.num_rows == 0:
        return (), hitlist_ver, provenance

    sample_meta_by_id: dict[Any, tuple[bool, bool, tuple[int, ...]]] = {}
    for sid, raw_mono, raw_disease, raw_s_mhc in zip(
        samples_tbl["sample_id"].to_pylist(),
        samples_tbl["is_monoallelic"].to_pylist(),
        samples_tbl["disease_category"].to_pylist(),
        samples_tbl["mhc_ids"].to_pylist(),
    ):
        if sid is None:
            continue
        sample_meta_by_id[sid] = (
            bool(raw_mono),
            str(raw_disease or "").strip().lower() == "healthy",
            _coerce_int_ids(raw_s_mhc),
        )
    if not sample_meta_by_id:
        return (), hitlist_ver, provenance

    ms_rows: list[tuple[str, tuple[int, ...], bool, bool]] = []
    referenced_mhc_ids: set[int] = set()
    for raw_pep, sid, raw_r_mhc in zip(
        ms_tbl["peptide"].to_pylist(),
        ms_tbl["sample_id"].to_pylist(),
        ms_tbl["mhc_ids"].to_pylist(),
    ):
        sample_meta = sample_meta_by_id.get(sid)
        if sample_meta is None:
            continue
        is_mono, is_healthy, sample_mhc_ids = sample_meta
        mhc_ids = _coerce_int_ids(raw_r_mhc) or sample_mhc_ids
        referenced_mhc_ids.update(mhc_ids)
        ms_rows.append((str(raw_pep).upper(), mhc_ids, is_mono, is_healthy))
    if not ms_rows:
        return (), hitlist_ver, provenance

    id_to_allele: dict[int, str] = {}
    if referenced_mhc_ids:
        mhc_path = release_dir / "mhc.parquet"
        mhc_schema = set(pq.read_schema(mhc_path).names)
        mhc_filter = ds.field("mhc_id").isin(sorted(referenced_mhc_ids))
        if "is_mutant" in mhc_schema:
            mhc_filter = mhc_filter & (ds.field("is_mutant") == False)  # noqa: E712
        mhc_tbl = ds.dataset(mhc_path, format="parquet").to_table(
            columns=["mhc_id", "canonical_allele"],
            filter=mhc_filter,
        )
        for mid, raw_allele in zip(
            mhc_tbl["mhc_id"].to_pylist(),
            mhc_tbl["canonical_allele"].to_pylist(),
        ):
            if mid is None or raw_allele is None:
                continue
            try:
                id_to_allele[int(mid)] = normalize_mhc_allele(str(raw_allele))
            except ValueError:
                continue

    patient_set = set(patient_alleles)
    per_pep_obs: dict[str, dict[str, Any]] = {}
    for pep, mhc_ids, is_mono, is_healthy in ms_rows:
        row_alleles = {
            allele
            for mid in mhc_ids
            if (allele := id_to_allele.get(mid)) is not None
        }
        matched_alleles = row_alleles & patient_set if patient_set else set()
        if match_patient_alleles and patient_set and not matched_alleles:
            continue

        slot = per_pep_obs.setdefault(
            pep,
            {
                "n_obs": 0,
                "n_mono": 0,
                "n_healthy": 0,
                "observed_alleles": set(),
                "matched_alleles": set(),
            },
        )
        slot["n_obs"] += 1
        slot["n_mono"] += int(is_mono)
        slot["n_healthy"] += int(is_healthy)
        slot["observed_alleles"].update(row_alleles)
        slot["matched_alleles"].update(matched_alleles)

    return (
        _assemble_validated_ligands(
            per_pep_obs,
            genes_by_peptide,
            essential_gene_map,
            min_ms_observations=min_ms_observations,
        ),
        hitlist_ver,
        provenance,
    )


def _query_hitlist_v1_bundle(
    bundle_dir: Path,
    candidate_peptides: Sequence[str],
    essential_gene_map: Mapping[str, EssentialTissueGene],
    *,
    patient_alleles: tuple[str, ...],
    match_patient_alleles: bool,
    min_ms_observations: int,
    require_monoallelic: bool,
    require_healthy_tissue: bool,
) -> tuple[tuple[ValidatedEssentialSelfLigand, ...], str, dict[str, Any]]:
    import pyarrow.dataset as ds
    import pyarrow.parquet as pq

    files = hitlist_v1_bundle_files(bundle_dir)
    if files is None:
        return (), "", {}
    obs_path, mappings_path = files
    provenance: dict[str, Any] = {
        "hitlist_observations_file": obs_path.name,
        "hitlist_mappings_file": mappings_path.name,
    }
    meta_path = bundle_dir / "observations_meta.json"
    hitlist_ver = ""
    if meta_path.is_file():
        provenance["hitlist_observations_meta_sha256"] = file_sha256(meta_path)
        try:
            meta = json.loads(meta_path.read_text(encoding="utf-8"))
            hitlist_ver = str(meta.get("hitlist_version") or "")
        except (OSError, UnicodeDecodeError, json.JSONDecodeError):
            pass

    pmap_schema = set(pq.read_schema(mappings_path).names)
    pmap_cols = [c for c in ("peptide", "gene_id", "proteome") if c in pmap_schema]
    if "peptide" not in pmap_cols or "gene_id" not in pmap_cols:
        return (), hitlist_ver, provenance

    pmap_df = ds.dataset(mappings_path, format="parquet").to_table(
        columns=pmap_cols,
        filter=ds.field("peptide").isin(list(candidate_peptides)),
    ).to_pandas()
    if pmap_df.empty:
        return (), hitlist_ver, provenance

    if "proteome" in pmap_df.columns:
        human_mask = pmap_df["proteome"].astype(str).map(
            lambda s: not s.strip() or mhc_species_compatible(s, "Homo sapiens")
        )
        pmap_df = pmap_df.loc[human_mask]
    pmap_df["gene_id_norm"] = pmap_df["gene_id"].astype(str).map(normalize_ensembl_gene_id)
    pmap_df = pmap_df.loc[pmap_df["gene_id_norm"].isin(essential_gene_map)]
    if pmap_df.empty:
        return (), hitlist_ver, provenance

    genes_by_peptide: dict[str, set[str]] = {}
    for pep, gid in zip(pmap_df["peptide"], pmap_df["gene_id_norm"]):
        genes_by_peptide.setdefault(str(pep).upper(), set()).add(str(gid))
    essential_peptides = sorted(genes_by_peptide)

    obs_schema = set(pq.read_schema(obs_path).names)
    wanted_cols = [
        c
        for c in (
            "peptide",
            "mhc_species",
            "mhc_restriction",
            "mhc_allele_set",
            "is_monoallelic",
            "restriction_evidence",
            "is_predicted_restriction",
            "is_potential_contaminant",
            "is_non_peptide_ligand",
            "ms_outcome_status",
            "qualitative_measurement",
            "src_healthy_tissue",
        )
        if c in obs_schema
    ]
    obs_df = ds.dataset(obs_path, format="parquet").to_table(
        columns=wanted_cols,
        filter=ds.field("peptide").isin(essential_peptides),
    ).to_pandas()
    if obs_df.empty:
        return (), hitlist_ver, provenance

    patient_set = set(patient_alleles)
    per_pep_obs: dict[str, dict[str, Any]] = {}
    for row in obs_df.to_dict(orient="records"):
        if bool(row.get("is_potential_contaminant")) or bool(row.get("is_non_peptide_ligand")):
            continue
        restriction_ev = str(row.get("restriction_evidence") or "").strip().lower()
        if bool(row.get("is_predicted_restriction")) or restriction_ev == "predicted":
            continue
        outcome = str(row.get("ms_outcome_status") or row.get("qualitative_measurement") or "").strip().lower()
        if outcome in HITLIST_V1_NEGATIVE_OUTCOMES:
            continue
        sp = str(row.get("mhc_species") or "").strip()
        if sp and not mhc_species_compatible(sp, "Homo sapiens"):
            continue

        is_mono = bool(row.get("is_monoallelic")) or restriction_ev == "monoallelic"
        is_healthy = bool(row.get("src_healthy_tissue"))
        if require_monoallelic and not is_mono:
            continue
        if require_healthy_tissue and not is_healthy:
            continue

        raw_tokens: list[str] = []
        for field_name in ("mhc_restriction", "mhc_allele_set"):
            val = row.get(field_name)
            if val is None or isinstance(val, (bool, float)):
                continue
            if isinstance(val, str):
                raw_tokens.extend(tok.strip() for tok in val.replace(",", ";").split(";") if tok.strip())
            elif isinstance(val, Iterable):
                raw_tokens.extend(str(tok).strip() for tok in val if not pd.isna(tok) and str(tok).strip())
        row_alleles = set(normalize_allele_set(raw_tokens))
        matched_alleles = row_alleles & patient_set if patient_set else set()
        if match_patient_alleles and patient_set and not matched_alleles:
            continue

        pep = str(row["peptide"]).upper()
        slot = per_pep_obs.setdefault(
            pep,
            {
                "n_obs": 0,
                "n_mono": 0,
                "n_healthy": 0,
                "observed_alleles": set(),
                "matched_alleles": set(),
            },
        )
        slot["n_obs"] += 1
        slot["n_mono"] += int(is_mono)
        slot["n_healthy"] += int(is_healthy)
        slot["observed_alleles"].update(row_alleles)
        slot["matched_alleles"].update(matched_alleles)

    return (
        _assemble_validated_ligands(
            per_pep_obs,
            genes_by_peptide,
            essential_gene_map,
            min_ms_observations=min_ms_observations,
        ),
        hitlist_ver,
        provenance,
    )


def _assemble_validated_ligands(
    per_pep_obs: Mapping[str, Mapping[str, Any]],
    genes_by_peptide: Mapping[str, set[str]],
    essential_gene_map: Mapping[str, EssentialTissueGene],
    *,
    min_ms_observations: int,
) -> tuple[ValidatedEssentialSelfLigand, ...]:
    ligands: list[ValidatedEssentialSelfLigand] = []
    for pep, stats in sorted(per_pep_obs.items()):
        if int(stats["n_obs"]) < int(min_ms_observations):
            continue
        gids = sorted(genes_by_peptide.get(pep, ()))
        genes = [essential_gene_map[g] for g in gids if g in essential_gene_map]
        if not genes:
            continue
        max_ntpm = max(g.max_ntpm for g in genes)
        tissues = tuple(sorted({tissue for g in genes for tissue, _ in g.tissue_ntpm}))
        groups = tuple(sorted({grp for g in genes for grp in g.tissue_groups}))
        ligands.append(
            ValidatedEssentialSelfLigand(
                peptide=pep,
                gene_ids=tuple(g.gene_id for g in genes),
                gene_names=tuple(sorted({g.gene_name for g in genes if g.gene_name})),
                max_essential_ntpm=max_ntpm,
                essential_tissues=tissues,
                essential_tissue_groups=groups,
                n_ms_observations=int(stats["n_obs"]),
                n_monoallelic_observations=int(stats["n_mono"]),
                n_healthy_tissue_observations=int(stats["n_healthy"]),
                observed_alleles=tuple(sorted(stats["observed_alleles"])),
                matched_patient_alleles=tuple(sorted(stats["matched_alleles"])),
            )
        )
    return tuple(ligands)


def query_validated_essential_self_ligands(
    candidate_peptides: Iterable[str],
    essential_genes: Optional[EssentialTissueGeneSet] = None,
    *,
    patient_alleles: Sequence[str] = (),
    peptide_lengths: Sequence[int] = DEFAULT_VALIDATED_LIGAND_LENGTHS,
    match_patient_alleles: bool = True,
    min_ms_observations: int = DEFAULT_MIN_MS_OBSERVATIONS,
    require_monoallelic: bool = False,
    require_healthy_tissue: bool = False,
    hitlist_path: Optional[str | Path] = None,
    validated_ligands: Optional[Sequence[ValidatedEssentialSelfLigand]] = None,
    species: Optional[str] = None,
    min_essential_ntpm: float = DEFAULT_MIN_ESSENTIAL_NTPM,
    tissue_tiers: Sequence[str] = DEFAULT_ESSENTIAL_TISSUE_TIERS,
    tissue_groups: Optional[Sequence[str]] = None,
    additional_tissues: Sequence[str] = (),
    excluded_tissues: Sequence[str] = (),
) -> ValidatedEssentialSelfIndex:
    """Query locally installed Hitlist for MS-validated self ligands from OncoRef essential genes.

    Never downloads data or builds indexes. When Hitlist is not installed locally
    or the host species is non-human, returns an empty index with an explicit
    ``status`` rather than raising.

    Parameters
    ----------
    candidate_peptides : iterable of str
        Candidate k-mers extracted from vaccine antigen windows or final constructs.
    essential_genes : EssentialTissueGeneSet, optional
        Pre-resolved OncoRef essential-tissue highly expressed gene set. Resolved
        lazily from OncoRef only when a local Hitlist store is actually present.
    patient_alleles : sequence of str, optional
        Patient MHC alleles normalized via :mod:`mhcgnomes`.
    peptide_lengths : sequence of int, default (8..15)
        Peptide lengths considered when filtering ``candidate_peptides``.
    match_patient_alleles : bool, default True
        When True and ``patient_alleles`` are provided, require each Hitlist
        observation's observed/sample MHC alleles to overlap ``patient_alleles``.
    min_ms_observations : int, default 1
        Minimum qualifying MS observations required per peptide.
    require_monoallelic : bool, default False
        Require monoallelic MS observations only.
    require_healthy_tissue : bool, default False
        Require observations explicitly annotated as healthy tissue.
    hitlist_path : str or pathlib.Path, optional
        Optional explicit local Hitlist v2 release or v1 bundle directory.
    validated_ligands : sequence of ValidatedEssentialSelfLigand, optional
        Optional pre-supplied validated ligands (for offline/unit testing).
    species : str, optional
        Host species name (e.g. ``"Homo sapiens"``); non-human species cleanly
        return ``status="unavailable_non_human_species"``.

    Returns
    -------
    ValidatedEssentialSelfIndex
    """
    if isinstance(min_ms_observations, bool) or not isinstance(min_ms_observations, int) or min_ms_observations < 1:
        raise ValueError(f"min_ms_observations must be a positive integer; got {min_ms_observations!r}")

    norm_lengths = tuple(sorted({int(x) for x in peptide_lengths if int(x) > 0})) or DEFAULT_VALIDATED_LIGAND_LENGTHS
    length_set = set(norm_lengths)
    norm_patient_alleles = normalize_allele_set(patient_alleles)
    cleaned_peptides = tuple(sorted({
        str(p).strip().upper()
        for p in candidate_peptides
        if isinstance(p, str)
        and len(str(p).strip()) in length_set
        and has_only_standard_amino_acids(str(p).strip().upper())
    }))

    if validated_ligands is not None:
        patient_set = set(norm_patient_alleles)
        cand_set = set(cleaned_peptides)
        filtered: list[ValidatedEssentialSelfLigand] = []
        for lig in validated_ligands:
            if cand_set and lig.peptide not in cand_set:
                continue
            if lig.n_ms_observations < min_ms_observations:
                continue
            if require_monoallelic and lig.n_monoallelic_observations < 1:
                continue
            if require_healthy_tissue and lig.n_healthy_tissue_observations < 1:
                continue
            matched = tuple(sorted(set(lig.observed_alleles) & patient_set)) if patient_set else ()
            if match_patient_alleles and patient_set and lig.observed_alleles and not matched:
                continue
            filtered.append(
                ValidatedEssentialSelfLigand(
                    peptide=lig.peptide,
                    gene_ids=lig.gene_ids,
                    gene_names=lig.gene_names,
                    max_essential_ntpm=lig.max_essential_ntpm,
                    essential_tissues=lig.essential_tissues,
                    essential_tissue_groups=lig.essential_tissue_groups,
                    n_ms_observations=lig.n_ms_observations,
                    n_monoallelic_observations=lig.n_monoallelic_observations,
                    n_healthy_tissue_observations=lig.n_healthy_tissue_observations,
                    observed_alleles=lig.observed_alleles,
                    matched_patient_alleles=matched or lig.matched_patient_alleles,
                )
            )
        return ValidatedEssentialSelfIndex(
            status=HITLIST_STATUS_CAPTURED,
            ligands=tuple(filtered),
            patient_alleles=norm_patient_alleles,
            peptide_lengths=norm_lengths,
            essential_gene_count=len(essential_genes.genes) if essential_genes is not None else len({g for lig in filtered for g in lig.gene_ids}),
            essential_tissues=essential_genes.tissues.tissues if essential_genes is not None else tuple(sorted({t for lig in filtered for t in lig.essential_tissues})),
            min_essential_ntpm=essential_genes.min_ntpm if essential_genes is not None else float(min_essential_ntpm),
            hitlist_source=HITLIST_SOURCE_INJECTED,
            provenance={"source": HITLIST_SOURCE_INJECTED},
            queried_kmers=cleaned_peptides,
        )

    if species is not None or norm_patient_alleles:
        if not species_is_human(species=species, patient_alleles=norm_patient_alleles):
            return ValidatedEssentialSelfIndex(
                status=HITLIST_STATUS_NON_HUMAN,
                patient_alleles=norm_patient_alleles,
                peptide_lengths=norm_lengths,
                min_essential_ntpm=float(min_essential_ntpm),
                provenance={"species": str(species or ""), "status": HITLIST_STATUS_NON_HUMAN},
            )

    if not cleaned_peptides:
        return ValidatedEssentialSelfIndex(
            status=HITLIST_STATUS_NO_CANDIDATES,
            patient_alleles=norm_patient_alleles,
            peptide_lengths=norm_lengths,
            min_essential_ntpm=float(min_essential_ntpm),
            provenance={"status": HITLIST_STATUS_NO_CANDIDATES},
        )

    source_kind, source_dir = discover_local_hitlist_source(hitlist_path)
    if not source_kind or source_dir is None:
        return ValidatedEssentialSelfIndex(
            status=HITLIST_STATUS_NOT_INSTALLED,
            patient_alleles=norm_patient_alleles,
            peptide_lengths=norm_lengths,
            min_essential_ntpm=float(min_essential_ntpm),
            provenance={"status": HITLIST_STATUS_NOT_INSTALLED},
        )

    if essential_genes is None:
        essential_genes = resolve_highly_expressed_essential_genes(
            min_ntpm=min_essential_ntpm,
            tissue_tiers=tissue_tiers,
            tissue_groups=tissue_groups,
            additional_tissues=additional_tissues,
            excluded_tissues=excluded_tissues,
        )

    gene_map = essential_genes.gene_map()
    if source_kind == HITLIST_SOURCE_V2_RELEASE:
        ligands, hitlist_ver, source_prov = _query_hitlist_v2_release(
            source_dir,
            cleaned_peptides,
            gene_map,
            patient_alleles=norm_patient_alleles,
            match_patient_alleles=match_patient_alleles,
            min_ms_observations=min_ms_observations,
            require_monoallelic=require_monoallelic,
            require_healthy_tissue=require_healthy_tissue,
        )
    else:
        ligands, hitlist_ver, source_prov = _query_hitlist_v1_bundle(
            source_dir,
            cleaned_peptides,
            gene_map,
            patient_alleles=norm_patient_alleles,
            match_patient_alleles=match_patient_alleles,
            min_ms_observations=min_ms_observations,
            require_monoallelic=require_monoallelic,
            require_healthy_tissue=require_healthy_tissue,
        )

    provenance = {
        "status": HITLIST_STATUS_CAPTURED,
        "oncoref_version": essential_genes.tissues.oncoref_version,
        "tissue_tiers_policy_id": essential_genes.tissues.tissue_tiers_policy_id,
        "hpa_source_name": HPA_RNA_CONSENSUS_SOURCE,
        "hpa_version": essential_genes.hpa_version,
        "hpa_rna_source_path": essential_genes.hpa_source_path,
        "hpa_rna_source_sha256": essential_genes.hpa_source_sha256,
        "essential_tissue_count": len(essential_genes.tissues.tissues),
        "essential_gene_count": len(essential_genes.genes),
        "min_essential_ntpm": essential_genes.min_ntpm,
        "queried_candidate_kmer_count": len(cleaned_peptides),
        "matched_validated_ligand_count": len(ligands),
        **source_prov,
    }
    return ValidatedEssentialSelfIndex(
        status=HITLIST_STATUS_CAPTURED,
        ligands=ligands,
        patient_alleles=norm_patient_alleles,
        peptide_lengths=norm_lengths,
        essential_gene_count=len(essential_genes.genes),
        essential_tissues=essential_genes.tissues.tissues,
        min_essential_ntpm=essential_genes.min_ntpm,
        hitlist_source=source_kind,
        hitlist_path=str(source_dir),
        hitlist_version=hitlist_ver,
        provenance=provenance,
        queried_kmers=cleaned_peptides,
    )


def extend_validated_essential_self_index(
    existing_index: ValidatedEssentialSelfIndex,
    candidate_peptides: Iterable[str],
    *,
    patient_alleles: Sequence[str] = (),
    peptide_lengths: Optional[Sequence[int]] = None,
    match_patient_alleles: bool = True,
    min_ms_observations: int = DEFAULT_MIN_MS_OBSERVATIONS,
    require_monoallelic: bool = False,
    require_healthy_tissue: bool = False,
    hitlist_path: Optional[str | Path] = None,
    species: Optional[str] = None,
    min_essential_ntpm: Optional[float] = None,
    tissue_tiers: Sequence[str] = DEFAULT_ESSENTIAL_TISSUE_TIERS,
    tissue_groups: Optional[Sequence[str]] = None,
    additional_tissues: Sequence[str] = (),
    excluded_tissues: Sequence[str] = (),
) -> ValidatedEssentialSelfIndex:
    """Reuse ``existing_index`` and query Hitlist only for previously unseen k-mers.

    Avoids redundant full Hitlist Parquet scans during final-construct
    rescanning: when every construct k-mer was already queried during window
    avoidance (for example peptide SLPs), returns ``existing_index`` with zero
    disk I/O. When mRNA linkers or boundaries introduce novel junction k-mers,
    queries Hitlist strictly for those unseen k-mers and merges the hits.

    Parameters
    ----------
    existing_index : ValidatedEssentialSelfIndex
        Previously built index (e.g. from window avoidance).
    candidate_peptides : iterable of str
        Additional candidate k-mers to ensure are covered by the index.

    Returns
    -------
    ValidatedEssentialSelfIndex
    """
    if (
        existing_index.status != HITLIST_STATUS_CAPTURED
        or existing_index.hitlist_source == HITLIST_SOURCE_INJECTED
        or not existing_index.hitlist_path
    ):
        return existing_index

    lengths = (
        tuple(sorted({int(x) for x in peptide_lengths if int(x) > 0}))
        if peptide_lengths
        else existing_index.peptide_lengths
    )
    length_set = set(lengths)
    cleaned = {
        str(p).strip().upper()
        for p in candidate_peptides
        if isinstance(p, str)
        and len(str(p).strip()) in length_set
        and has_only_standard_amino_acids(str(p).strip().upper())
    }
    if not cleaned:
        return existing_index

    already_queried = set(existing_index.queried_kmers)
    missing_kmers = sorted(cleaned - already_queried)
    if not missing_kmers:
        return existing_index

    delta_index = query_validated_essential_self_ligands(
        missing_kmers,
        patient_alleles=patient_alleles or existing_index.patient_alleles,
        peptide_lengths=lengths,
        match_patient_alleles=match_patient_alleles,
        min_ms_observations=min_ms_observations,
        require_monoallelic=require_monoallelic,
        require_healthy_tissue=require_healthy_tissue,
        hitlist_path=existing_index.hitlist_path or hitlist_path,
        species=species,
        min_essential_ntpm=(
            existing_index.min_essential_ntpm
            if min_essential_ntpm is None
            else min_essential_ntpm
        ),
        tissue_tiers=tissue_tiers,
        tissue_groups=tissue_groups,
        additional_tissues=additional_tissues,
        excluded_tissues=excluded_tissues,
    )
    if delta_index.status != HITLIST_STATUS_CAPTURED:
        return existing_index

    merged_ligands = existing_index.ligands_by_peptide()
    for lig in delta_index.ligands:
        merged_ligands.setdefault(lig.peptide, lig)
    all_queried = tuple(sorted(already_queried | set(delta_index.queried_kmers) | set(missing_kmers)))
    merged_prov = dict(existing_index.provenance)
    merged_prov["queried_candidate_kmer_count"] = len(all_queried)
    merged_prov["matched_validated_ligand_count"] = len(merged_ligands)
    return ValidatedEssentialSelfIndex(
        status=existing_index.status,
        ligands=tuple(merged_ligands.values()),
        patient_alleles=existing_index.patient_alleles or delta_index.patient_alleles,
        peptide_lengths=tuple(sorted(set(existing_index.peptide_lengths) | set(lengths))),
        essential_gene_count=existing_index.essential_gene_count or delta_index.essential_gene_count,
        essential_tissues=existing_index.essential_tissues or delta_index.essential_tissues,
        min_essential_ntpm=existing_index.min_essential_ntpm,
        hitlist_source=existing_index.hitlist_source or delta_index.hitlist_source,
        hitlist_path=existing_index.hitlist_path or delta_index.hitlist_path,
        hitlist_version=existing_index.hitlist_version or delta_index.hitlist_version,
        provenance=merged_prov,
        queried_kmers=all_queried,
    )
