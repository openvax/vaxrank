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

"""Curated oncovirus antigen catalog and on-target/off-target ligand classification.

Bundles canonical UniProtKB/Swiss-Prot reference sequences for the four
established therapeutic cancer vaccine oncoviruses (HPV16/18 E6/E7, EBV
LMP1/LMP2A/EBNA1, HBV preS/S [LargeS]/X/Core, and MCPyV LT/sT) with explicit
primary-source provenance and supports trial-specific viral FASTA overrides
via ``--viral-antigens-fasta`` (openvax/vaxrank#258).
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import importlib
from importlib.resources import files
import json
from pathlib import Path
import re
from typing import Any, Iterable, Optional

from serializable import DataclassSerializable

from .amino_acids import validate_amino_acid_sequence
from .file_digest import file_sha256
from .identifiers import normalize_ensembl_gene_id
from .vaccine_antigen import (
    ANTIGEN_KIND_CTA,
    ANTIGEN_KIND_FUSION,
    ANTIGEN_KIND_MUTATION,
    ANTIGEN_KIND_SV,
    ANTIGEN_KIND_VIRAL,
    AminoAcidInterval,
    SelfReferenceMatch,
    SelfReferenceSource,
    TargetableMask,
    TumorSpecificityAttestation,
    VaccineAntigen,
)

LIGAND_SOURCE_VIRAL = "viral"
LIGAND_SOURCE_CTA = "cta"
LIGAND_SOURCE_MUTANT = "mutant"
LIGAND_SOURCE_WILDTYPE_SELF = "wildtype_self_proteome"
LIGAND_SOURCE_UNMATCHED = "unmatched"

TARGET_CLASS_ON_TARGET_VIRAL = "on_target_viral"
TARGET_CLASS_ON_TARGET_CTA = "on_target_cta"
TARGET_CLASS_ON_TARGET_MUTANT = "on_target_mutant"
TARGET_CLASS_OFF_TARGET_WILDTYPE_SELF = "off_target_wildtype_self"
TARGET_CLASS_UNMATCHED = "unmatched"

BUNDLED_ONCOVIRUS_SOURCE = "bundled_oncovirus_catalog"
USER_VIRAL_FASTA_SOURCE = "user_viral_fasta"

_KV_PATTERN = re.compile(r"([A-Za-z0-9_]+)=([^\s]+)")
_SAFE_ID_PATTERN = re.compile(r"^[A-Za-z0-9_.:|-]+$")


@dataclass(frozen=True)
class OncovirusProtein(DataclassSerializable):
    """One canonical or user-supplied viral protein entry."""

    record_id: str
    virus: str
    protein: str
    sequence: str
    accession: str = ""
    organism: str = ""
    taxon_id: Optional[int] = None
    description: str = ""
    refseq_accessions: tuple[str, ...] = ()
    source: str = BUNDLED_ONCOVIRUS_SOURCE

    def __post_init__(self):
        if not self.record_id or not _SAFE_ID_PATTERN.match(self.record_id):
            raise ValueError(
                f"Oncovirus record_id must be a clean identifier without spaces or parens: {self.record_id!r}"
            )
        if not self.virus or not self.protein:
            raise ValueError(
                f"Oncovirus protein {self.record_id!r} requires non-empty virus and protein names"
            )
        seq = self.sequence.strip().upper()
        validate_amino_acid_sequence(seq, f"Oncovirus protein {self.record_id}")
        object.__setattr__(self, "sequence", seq)
        object.__setattr__(self, "refseq_accessions", tuple(self.refseq_accessions))


@dataclass(frozen=True)
class OncovirusMatch(DataclassSerializable):
    """One exact peptide match inside an oncovirus antigen protein."""

    peptide: str
    record_id: str
    virus: str
    protein: str
    accession: str = ""
    offset: int = 0
    source: str = BUNDLED_ONCOVIRUS_SOURCE


@dataclass(frozen=True)
class LigandSourceClassification(DataclassSerializable):
    """Structured source classification for one MHC peptide ligand.

    Preserves host self-proteome provenance even when a peptide matches a
    viral protein so incidental host-genome viral integrations or conserved
    motifs are never hidden.
    """

    peptide: str
    source: str
    target_class: str
    viral_matches: tuple[OncovirusMatch, ...] = ()
    cta_gene_ids: tuple[str, ...] = ()
    cta_tiers: tuple[str, ...] = ()
    non_cta_self_matches: tuple[SelfReferenceSource, ...] = ()
    also_matches_host_self: bool = False

    def __post_init__(self):
        object.__setattr__(self, "viral_matches", tuple(self.viral_matches))
        object.__setattr__(self, "cta_gene_ids", tuple(self.cta_gene_ids))
        object.__setattr__(self, "cta_tiers", tuple(self.cta_tiers))
        object.__setattr__(self, "non_cta_self_matches", tuple(self.non_cta_self_matches))

    @property
    def virus(self) -> str:
        """Primary matched virus label, or empty string when non-viral."""
        return self.viral_matches[0].virus if self.viral_matches else ""

    @property
    def protein(self) -> str:
        """Primary matched viral protein label, or empty string when non-viral."""
        return self.viral_matches[0].protein if self.viral_matches else ""

    @property
    def is_on_target(self) -> bool:
        """True when classified into an on-target bucket (viral, CTA, mutant)."""
        return self.target_class.startswith("on_target_")


def bundled_oncovirus_fasta_path() -> Path:
    """Return the path to Vaxrank's bundled canonical oncovirus FASTA."""
    return Path(str(files("vaxrank").joinpath("data/oncovirus_antigens.fa")))


def bundled_oncovirus_metadata_path() -> Path:
    """Return the path to Vaxrank's bundled oncovirus provenance JSON."""
    return Path(str(files("vaxrank").joinpath("data/oncovirus_antigens.json")))


@lru_cache(maxsize=1)
def bundled_oncovirus_metadata() -> dict[str, Any]:
    """Load and SHA-256-verify the bundled oncovirus catalog metadata."""
    meta_path = bundled_oncovirus_metadata_path()
    fasta_path = bundled_oncovirus_fasta_path()
    metadata = json.loads(meta_path.read_text(encoding="utf-8"))
    actual_sha = file_sha256(fasta_path)
    expected_sha = metadata.get("fasta_sha256", "")
    if actual_sha != expected_sha:
        raise ValueError(
            f"Bundled oncovirus FASTA checksum mismatch: expected {expected_sha!r}, got {actual_sha!r}"
        )
    return metadata


def parse_viral_header(header_line: str) -> dict[str, Any]:
    """Extract clean record_id, virus, protein, and accession from a FASTA header.

    Supports structured ``>HPV16_E7 virus=HPV16 protein=E7 uniprot=P03129``
    headers, standard UniProt ``>sp|P03129|VE7_HPV16 ...`` headers, and
    simple ``>VIRUS_PROTEIN`` identifiers.
    """
    text = header_line.lstrip(">").strip()
    if not text:
        raise ValueError("Empty FASTA header in viral antigen file")
    tokens = text.split(None, 1)
    raw_id = tokens[0]
    rest = tokens[1] if len(tokens) > 1 else ""
    attrs = dict(_KV_PATTERN.findall(rest))

    record_id = raw_id
    accession = attrs.get("uniprot", "") or attrs.get("accession", "")
    virus = attrs.get("virus", "")
    protein = attrs.get("protein", "")
    taxon_raw = attrs.get("taxon_id", "")
    taxon_id = int(taxon_raw) if taxon_raw.isdigit() else None

    if "|" in raw_id:
        parts = [p for p in raw_id.split("|") if p]
        if len(parts) >= 3 and parts[0] in {"sp", "tr"}:
            if not accession:
                accession = parts[1]
            entry_name = parts[2]
            record_id = entry_name
            if "_" in entry_name:
                prot_tok, virus_tok = entry_name.rsplit("_", 1)
                if not virus:
                    virus = virus_tok
                if not protein:
                    protein = prot_tok
        elif len(parts) >= 2:
            if not virus:
                virus = parts[0]
            if not protein:
                protein = parts[1]
            record_id = f"{parts[0]}_{parts[1]}"

    if not virus or not protein:
        if "_" in record_id:
            v_tok, p_tok = record_id.split("_", 1)
            if not virus:
                virus = v_tok
            if not protein:
                protein = p_tok
        else:
            if not virus:
                virus = record_id
            if not protein:
                protein = record_id

    return {
        "record_id": record_id,
        "virus": virus,
        "protein": protein,
        "accession": accession,
        "taxon_id": taxon_id,
        "description": rest,
    }


def parse_viral_fasta(
    fasta_path: str | Path,
    *,
    source_label: str = USER_VIRAL_FASTA_SOURCE,
    metadata_by_id: Optional[dict[str, dict[str, Any]]] = None,
) -> tuple[OncovirusProtein, ...]:
    """Parse and validate a viral protein FASTA file.

    Parameters
    ----------
    fasta_path : str or Path
        Path to a protein FASTA file.
    source_label : str
        Provenance label attached to each parsed :class:`OncovirusProtein`.
    metadata_by_id : dict, optional
        Optional record-ID keyed provenance dictionary (used for the bundled
        Swiss-Prot catalog).

    Returns
    -------
    tuple[OncovirusProtein, ...]
    """
    path = Path(fasta_path)
    if not path.is_file():
        raise FileNotFoundError(f"Viral antigen FASTA not found: {path}")

    entries: list[tuple[str, list[str]]] = []
    current_header: Optional[str] = None
    current_seq: list[str] = []
    for line_no, raw_line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        line = raw_line.strip()
        if not line or line.startswith(";"):
            continue
        if line.startswith(">"):
            if current_header is not None:
                entries.append((current_header, current_seq))
            current_header = line
            current_seq = []
        else:
            if current_header is None:
                raise ValueError(
                    f"Viral antigen FASTA {path} has sequence text before any '>' header (line {line_no})"
                )
            current_seq.append(line)
    if current_header is not None:
        entries.append((current_header, current_seq))
    if not entries:
        raise ValueError(f"Viral antigen FASTA {path} contains no protein records")

    proteins: list[OncovirusProtein] = []
    seen_ids: set[str] = set()
    meta_map = metadata_by_id or {}
    for header, seq_chunks in entries:
        parsed = parse_viral_header(header)
        rec_id = parsed["record_id"]
        if rec_id in seen_ids:
            raise ValueError(
                f"Duplicate viral antigen record_id {rec_id!r} in FASTA {path}"
            )
        seen_ids.add(rec_id)
        meta = meta_map.get(rec_id, {})
        sequence = "".join(seq_chunks).upper()
        proteins.append(
            OncovirusProtein(
                record_id=rec_id,
                virus=meta.get("virus", parsed["virus"]),
                protein=meta.get("protein", parsed["protein"]),
                sequence=sequence,
                accession=meta.get("uniprot_accession", parsed["accession"]),
                organism=meta.get("organism", ""),
                taxon_id=meta.get("taxon_id", parsed["taxon_id"]),
                description=meta.get("description", parsed["description"]),
                refseq_accessions=tuple(meta.get("refseq_accessions", ())),
                source=source_label,
            )
        )
    return tuple(proteins)


class OncovirusCatalog:
    """Indexed collection of reference or user-supplied oncovirus proteins."""

    def __init__(
        self,
        proteins: Iterable[OncovirusProtein],
        *,
        source: str = BUNDLED_ONCOVIRUS_SOURCE,
        fasta_sha256: str = "",
    ):
        protein_tuple = tuple(proteins)
        if not protein_tuple:
            raise ValueError("OncovirusCatalog requires at least one protein")
        seen: set[str] = set()
        for p in protein_tuple:
            if p.record_id in seen:
                raise ValueError(f"Duplicate oncovirus record_id: {p.record_id!r}")
            seen.add(p.record_id)
        self.proteins: tuple[OncovirusProtein, ...] = protein_tuple
        self.source: str = source
        self.fasta_sha256: str = fasta_sha256

    def viruses(self) -> tuple[str, ...]:
        """Return unique virus identifiers in catalog order."""
        return tuple(dict.fromkeys(p.virus for p in self.proteins))

    def match_peptide(self, peptide: str) -> tuple[OncovirusMatch, ...]:
        """Return all exact matches for *peptide* across catalog proteins."""
        pep = peptide.strip().upper()
        validate_amino_acid_sequence(pep, "Peptide")
        matches: list[OncovirusMatch] = []
        for prot in self.proteins:
            start = 0
            while True:
                idx = prot.sequence.find(pep, start)
                if idx < 0:
                    break
                matches.append(
                    OncovirusMatch(
                        peptide=pep,
                        record_id=prot.record_id,
                        virus=prot.virus,
                        protein=prot.protein,
                        accession=prot.accession,
                        offset=idx,
                        source=prot.source,
                    )
                )
                start = idx + 1
        matches.sort(key=lambda m: (m.virus, m.protein, m.record_id, m.offset))
        return tuple(matches)

    def match_peptides(self, peptides: Iterable[str]) -> dict[str, tuple[OncovirusMatch, ...]]:
        """Batch-match peptides against all catalog proteins with Aho-Corasick."""
        normalized: list[str] = []
        seen: set[str] = set()
        for raw in peptides:
            pep = raw.strip().upper()
            validate_amino_acid_sequence(pep, "Peptide")
            if pep not in seen:
                seen.add(pep)
                normalized.append(pep)
        if not normalized:
            return {}
        ahocorasick = importlib.import_module("ahocorasick")
        automaton = ahocorasick.Automaton()
        for pep in normalized:
            automaton.add_word(pep, pep)
        automaton.make_automaton()

        hits: dict[str, list[OncovirusMatch]] = {pep: [] for pep in normalized}
        for prot in self.proteins:
            for end_idx, pep in automaton.iter(prot.sequence):
                start_idx = end_idx - len(pep) + 1
                hits[pep].append(
                    OncovirusMatch(
                        peptide=pep,
                        record_id=prot.record_id,
                        virus=prot.virus,
                        protein=prot.protein,
                        accession=prot.accession,
                        offset=start_idx,
                        source=prot.source,
                    )
                )
        result: dict[str, tuple[OncovirusMatch, ...]] = {}
        for pep, match_list in hits.items():
            match_list.sort(key=lambda m: (m.virus, m.protein, m.record_id, m.offset))
            result[pep] = tuple(match_list)
        return result

    def contains(self, peptide: str) -> bool:
        """Return True if *peptide* occurs exactly in any catalog protein."""
        return bool(self.match_peptide(peptide))


@lru_cache(maxsize=1)
def _bundled_catalog() -> OncovirusCatalog:
    meta = bundled_oncovirus_metadata()
    meta_by_id = {row["record_id"]: row for row in meta["records"]}
    proteins = parse_viral_fasta(
        bundled_oncovirus_fasta_path(),
        source_label=BUNDLED_ONCOVIRUS_SOURCE,
        metadata_by_id=meta_by_id,
    )
    return OncovirusCatalog(
        proteins,
        source=BUNDLED_ONCOVIRUS_SOURCE,
        fasta_sha256=meta["fasta_sha256"],
    )


def load_oncovirus_catalog(
    fasta_path: str | Path | None = None,
    *,
    include_bundled: bool = False,
) -> OncovirusCatalog:
    """Load the bundled canonical oncovirus catalog or a user FASTA override.

    Parameters
    ----------
    fasta_path : str or Path, optional
        Custom viral protein FASTA for trial-specific viral strains. When
        omitted, returns the bundled UniProtKB/Swiss-Prot catalog covering
        HPV16/18 (E6, E7), EBV (LMP1, LMP2A, EBNA1), HBV (LargeS [preS/S],
        X, Core), and MCPyV (LT, sT).
    include_bundled : bool, default False
        When True alongside *fasta_path*, appends the user FASTA proteins to
        the bundled reference catalog instead of replacing it.

    Returns
    -------
    OncovirusCatalog
    """
    if fasta_path is None:
        return _bundled_catalog()
    path = Path(fasta_path)
    user_proteins = parse_viral_fasta(path, source_label=f"{USER_VIRAL_FASTA_SOURCE}:{path.name}")
    sha = file_sha256(path)
    if include_bundled:
        bundled = _bundled_catalog()
        return OncovirusCatalog(
            bundled.proteins + user_proteins,
            source=f"{BUNDLED_ONCOVIRUS_SOURCE}+{USER_VIRAL_FASTA_SOURCE}:{path.name}",
            fasta_sha256=sha,
        )
    return OncovirusCatalog(
        user_proteins,
        source=f"{USER_VIRAL_FASTA_SOURCE}:{path.name}",
        fasta_sha256=sha,
    )


def _cta_gene_id_set(explicit_cta_gene_ids: Optional[Iterable[str]]) -> frozenset[str]:
    if explicit_cta_gene_ids is not None:
        return frozenset(normalize_ensembl_gene_id(g) for g in explicit_cta_gene_ids if g)
    from .reference_proteome import oncoref_cta_source_gene_ids

    return oncoref_cta_source_gene_ids()


def _resolve_self_reference_match(
    peptide: str,
    *,
    self_reference_match: Optional[SelfReferenceMatch],
    antigen: Optional[VaccineAntigen],
    genome: Any,
) -> Optional[SelfReferenceMatch]:
    if self_reference_match is not None:
        if self_reference_match.peptide != peptide:
            raise ValueError(
                f"self_reference_match peptide {self_reference_match.peptide!r} "
                f"does not match query peptide {peptide!r}"
            )
        return self_reference_match
    if genome is None:
        return None
    from .reference_proteome import self_reference_matches

    probe_antigen = antigen
    if probe_antigen is None:
        probe_antigen = VaccineAntigen(
            kind=ANTIGEN_KIND_VIRAL,
            amino_acids=peptide,
            targetable_mask=TargetableMask((AminoAcidInterval(0, len(peptide)),)),
            tumor_specificity=TumorSpecificityAttestation(
                status="held_out",
                evidence_kind="ligand_source_probe",
                evidence_source="vaxrank.oncovirus.ligand_source",
                rationale_code="probe_only",
                requires_review=True,
            ),
            source_identifier=f"probe:{peptide}",
        )
    return self_reference_matches((peptide,), probe_antigen, genome)[peptide]


def ligand_source(
    peptide: str,
    *,
    viral_catalog: Optional[OncovirusCatalog] = None,
    viral_fasta: str | Path | None = None,
    self_reference_match: Optional[SelfReferenceMatch] = None,
    antigen: Optional[VaccineAntigen] = None,
    genome: Any = None,
    cta_gene_ids: Optional[Iterable[str]] = None,
    cta_tiers: Optional[dict[str, str]] = None,
) -> LigandSourceClassification:
    """Classify an MHC peptide ligand into its on-target or off-target source.

    Parameters
    ----------
    peptide : str
        Candidate MHC ligand amino-acid sequence.
    viral_catalog : OncovirusCatalog, optional
        Preloaded oncovirus catalog (defaults to bundled catalog unless
        *viral_fasta* is supplied).
    viral_fasta : str or Path, optional
        Optional trial-specific viral FASTA overriding the bundled catalog.
    self_reference_match : SelfReferenceMatch, optional
        Precomputed host self-reference match carrying gene/transcript
        provenance.
    antigen : VaccineAntigen, optional
        Source antigen context (used to distinguish somatic mutant / CTA /
        viral origin when host self-reference does not match).
    genome : pyensembl.Genome, optional
        Host reference genome used to compute provenance-complete self matches
        when *self_reference_match* is not supplied.
    cta_gene_ids : iterable of str, optional
        Explicit CTA gene ID set (defaults to current OncoRef CTA selection
        when evaluating host self-reference sources).
    cta_tiers : dict[str, str], optional
        Optional mapping from Ensembl gene ID to CTA restriction/tier label.

    Returns
    -------
    LigandSourceClassification
    """
    if viral_catalog is not None and viral_fasta is not None:
        raise ValueError("Pass viral_catalog or viral_fasta, not both")
    pep = peptide.strip().upper()
    validate_amino_acid_sequence(pep, "Peptide")

    catalog = viral_catalog if viral_catalog is not None else load_oncovirus_catalog(viral_fasta)
    viral_matches = catalog.match_peptide(pep)

    resolved_self = _resolve_self_reference_match(
        pep,
        self_reference_match=self_reference_match,
        antigen=antigen,
        genome=genome,
    )

    non_cta_sources: list[SelfReferenceSource] = []
    matched_cta_ids: list[str] = []
    has_non_cta_self = False
    if resolved_self is not None:
        if resolved_self.sources:
            cta_set = _cta_gene_id_set(cta_gene_ids)
            for src in resolved_self.sources:
                gid = normalize_ensembl_gene_id(src.gene_id) if src.gene_id else ""
                if gid and gid in cta_set:
                    if gid not in matched_cta_ids:
                        matched_cta_ids.append(gid)
                else:
                    non_cta_sources.append(src)
            has_non_cta_self = bool(non_cta_sources)
        elif resolved_self.occurs:
            has_non_cta_self = True

    tier_map = {
        normalize_ensembl_gene_id(k): str(v)
        for k, v in (cta_tiers or {}).items()
        if k
    }
    matched_tiers = tuple(
        sorted({tier_map[g] for g in matched_cta_ids if g in tier_map})
    )

    if viral_matches:
        return LigandSourceClassification(
            peptide=pep,
            source=LIGAND_SOURCE_VIRAL,
            target_class=TARGET_CLASS_ON_TARGET_VIRAL,
            viral_matches=viral_matches,
            cta_gene_ids=tuple(sorted(matched_cta_ids)),
            cta_tiers=matched_tiers,
            non_cta_self_matches=tuple(non_cta_sources),
            also_matches_host_self=has_non_cta_self,
        )

    if has_non_cta_self:
        return LigandSourceClassification(
            peptide=pep,
            source=LIGAND_SOURCE_WILDTYPE_SELF,
            target_class=TARGET_CLASS_OFF_TARGET_WILDTYPE_SELF,
            cta_gene_ids=tuple(sorted(matched_cta_ids)),
            cta_tiers=matched_tiers,
            non_cta_self_matches=tuple(non_cta_sources),
            also_matches_host_self=True,
        )

    if matched_cta_ids or (antigen is not None and antigen.kind == ANTIGEN_KIND_CTA):
        cta_ids_out = list(matched_cta_ids)
        if antigen is not None and antigen.kind == ANTIGEN_KIND_CTA and antigen.gene_id:
            gid = normalize_ensembl_gene_id(antigen.gene_id)
            if gid not in cta_ids_out:
                cta_ids_out.append(gid)
        cta_tiers_out = tuple(
            sorted({tier_map[g] for g in cta_ids_out if g in tier_map})
        )
        return LigandSourceClassification(
            peptide=pep,
            source=LIGAND_SOURCE_CTA,
            target_class=TARGET_CLASS_ON_TARGET_CTA,
            cta_gene_ids=tuple(sorted(cta_ids_out)),
            cta_tiers=cta_tiers_out,
        )

    if antigen is not None and antigen.kind == ANTIGEN_KIND_VIRAL:
        return LigandSourceClassification(
            peptide=pep,
            source=LIGAND_SOURCE_VIRAL,
            target_class=TARGET_CLASS_ON_TARGET_VIRAL,
        )

    if antigen is not None and antigen.kind in (
        ANTIGEN_KIND_MUTATION,
        ANTIGEN_KIND_FUSION,
        ANTIGEN_KIND_SV,
    ):
        return LigandSourceClassification(
            peptide=pep,
            source=LIGAND_SOURCE_MUTANT,
            target_class=TARGET_CLASS_ON_TARGET_MUTANT,
        )

    return LigandSourceClassification(
        peptide=pep,
        source=LIGAND_SOURCE_UNMATCHED,
        target_class=TARGET_CLASS_UNMATCHED,
    )


def classify_ranked_ligands(
    ranked_variants_with_vaccine_peptides,
    *,
    viral_catalog: Optional[OncovirusCatalog] = None,
    viral_fasta: str | Path | None = None,
) -> dict[str, Any]:
    """Classify candidate ligands across ranked vaccine peptides against an oncovirus catalog.

    Uses batch Aho-Corasick matching over the catalog and reuses each
    ``CandidateEpitope``'s existing self-proteome flags and source
    ``VaccineAntigen`` context without re-loading a reference genome.

    Parameters
    ----------
    ranked_variants_with_vaccine_peptides : iterable
        Ranked ``(source, [VaccinePeptide, ...])`` pairs.
    viral_catalog : OncovirusCatalog, optional
        Preloaded catalog (defaults to bundled catalog unless *viral_fasta* is
        supplied).
    viral_fasta : str or Path, optional
        Custom viral protein FASTA overriding the bundled catalog.

    Returns
    -------
    dict[str, Any]
        JSON-serializable summary carrying catalog provenance, source counts,
        matched viral ligands, and per-peptide classifications.
    """
    if viral_catalog is not None and viral_fasta is not None:
        raise ValueError("Pass viral_catalog or viral_fasta, not both")
    catalog = viral_catalog if viral_catalog is not None else load_oncovirus_catalog(viral_fasta)

    # Collect unique candidate ligands in deterministic ranked order.
    # For each peptide keep its first-seen antigen context and aggregated
    # host-self flags across occurrences.
    order: list[str] = []
    meta_by_peptide: dict[str, dict[str, Any]] = {}
    for _, peptides in ranked_variants_with_vaccine_peptides:
        for vp in peptides or ():
            antigen = getattr(vp, "antigen", None)
            epitopes = list(getattr(vp, "epitopes", ()) or ())
            if epitopes:
                for ep in epitopes:
                    raw = getattr(ep, "sequence", None)
                    if not isinstance(raw, str) or not raw.strip():
                        continue
                    pep = raw.strip().upper()
                    try:
                        validate_amino_acid_sequence(pep, "Peptide")
                    except ValueError:
                        continue
                    occurs_self = bool(getattr(ep, "occurs_in_reference", False))
                    occurs_non_cta = bool(
                        getattr(ep, "occurs_in_non_cta_reference", occurs_self)
                    )
                    if pep not in meta_by_peptide:
                        order.append(pep)
                        meta_by_peptide[pep] = {
                            "antigen": antigen,
                            "occurs_self": occurs_self,
                            "occurs_non_cta": occurs_non_cta,
                        }
                    else:
                        meta_by_peptide[pep]["occurs_self"] |= occurs_self
                        meta_by_peptide[pep]["occurs_non_cta"] |= occurs_non_cta
            else:
                raw = getattr(vp, "amino_acids", None)
                if isinstance(raw, str) and raw.strip():
                    pep = raw.strip().upper()
                    try:
                        validate_amino_acid_sequence(pep, "Peptide")
                    except ValueError:
                        continue
                    if pep not in meta_by_peptide:
                        order.append(pep)
                        meta_by_peptide[pep] = {
                            "antigen": antigen,
                            "occurs_self": False,
                            "occurs_non_cta": False,
                        }

    viral_matches_by_pep = catalog.match_peptides(order)
    counts_by_source: dict[str, int] = {}
    ligands_out: dict[str, dict[str, Any]] = {}
    viral_ligands: list[dict[str, Any]] = []

    for pep in order:
        info = meta_by_peptide[pep]
        antigen = info["antigen"]
        occurs_self = info["occurs_self"]
        occurs_non_cta = info["occurs_non_cta"]
        vmatches = viral_matches_by_pep.get(pep, ())

        if vmatches:
            classification = LigandSourceClassification(
                peptide=pep,
                source=LIGAND_SOURCE_VIRAL,
                target_class=TARGET_CLASS_ON_TARGET_VIRAL,
                viral_matches=vmatches,
                also_matches_host_self=occurs_non_cta,
            )
        elif occurs_non_cta:
            classification = LigandSourceClassification(
                peptide=pep,
                source=LIGAND_SOURCE_WILDTYPE_SELF,
                target_class=TARGET_CLASS_OFF_TARGET_WILDTYPE_SELF,
                also_matches_host_self=True,
            )
        elif occurs_self or (antigen is not None and antigen.kind == ANTIGEN_KIND_CTA):
            cta_ids = (
                (normalize_ensembl_gene_id(antigen.gene_id),)
                if antigen is not None and getattr(antigen, "gene_id", None)
                else ()
            )
            classification = LigandSourceClassification(
                peptide=pep,
                source=LIGAND_SOURCE_CTA,
                target_class=TARGET_CLASS_ON_TARGET_CTA,
                cta_gene_ids=cta_ids,
            )
        elif antigen is not None and antigen.kind == ANTIGEN_KIND_VIRAL:
            classification = LigandSourceClassification(
                peptide=pep,
                source=LIGAND_SOURCE_VIRAL,
                target_class=TARGET_CLASS_ON_TARGET_VIRAL,
            )
        elif antigen is not None and antigen.kind in (
            ANTIGEN_KIND_MUTATION,
            ANTIGEN_KIND_FUSION,
            ANTIGEN_KIND_SV,
        ):
            classification = LigandSourceClassification(
                peptide=pep,
                source=LIGAND_SOURCE_MUTANT,
                target_class=TARGET_CLASS_ON_TARGET_MUTANT,
            )
        else:
            classification = LigandSourceClassification(
                peptide=pep,
                source=LIGAND_SOURCE_UNMATCHED,
                target_class=TARGET_CLASS_UNMATCHED,
            )

        counts_by_source[classification.source] = (
            counts_by_source.get(classification.source, 0) + 1
        )
        entry = {
            "source": classification.source,
            "target_class": classification.target_class,
            "virus": classification.virus,
            "protein": classification.protein,
            "also_matches_host_self": classification.also_matches_host_self,
            "viral_matches": [m.to_dict() for m in classification.viral_matches],
        }
        ligands_out[pep] = entry
        if classification.source == LIGAND_SOURCE_VIRAL:
            viral_ligands.append({"peptide": pep, **entry})

    return {
        "catalog_source": catalog.source,
        "catalog_fasta_sha256": catalog.fasta_sha256,
        "catalog_protein_count": len(catalog.proteins),
        "classified_ligand_count": len(order),
        "viral_ligand_count": len(viral_ligands),
        "counts_by_source": counts_by_source,
        "viral_ligands": viral_ligands,
        "ligands": ligands_out,
    }
