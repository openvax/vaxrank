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

"""Allowlisted JSON serialization for native epitope object graphs."""

import dataclasses
from enum import Enum
import json
import math
import os
import threading
import weakref
from collections import OrderedDict
from functools import lru_cache
from typing import Any

import msgspec
from serializable.helpers import to_serializable_repr

from .file_digest import canonical_json_sha256


# Resolve ``serializable`` type metadata through a static schema so native
# files have a deterministic, constrained object graph. Adding a new non-
# primitive CandidateEpitope field fails loudly until its value type is
# reviewed and added here; the field can never silently disappear.

_CLASS_FIELD = "__class__"
_VALUE_FIELD = "__value__"
_MEMBER_FIELD = "__member__"
_SERIALIZED_KEYS_FIELD = "__serialized_keys__"
_SERIALIZED_KEY_PREFIX = _SERIALIZED_KEYS_FIELD + "element_"
_EXACT_PRIMITIVE_TYPES = (str, int, float, bool)


_VARCODE_GENOME_CACHE_LOCK = threading.Lock()
_VARCODE_GENOME_CACHE: weakref.WeakValueDictionary = weakref.WeakValueDictionary()


@lru_cache(maxsize=1)
def _varcode_graph_classes():
    """Canonical Varcode 14 archive keys for the Varcode types Vaxrank accepts."""
    from varcode import effect_serialization_classes

    return dict(effect_serialization_classes(effect_graph_only=True))


@lru_cache(maxsize=1)
def native_graph_node_classes():
    """Allowlisted standalone class references inside Varcode effect graph node tables."""
    from pyensembl import EnsemblRelease, Exon, Gene, Genome, Transcript
    from pyensembl.genetic_code import GeneticCodeAssignment
    from pyensembl.pinned_genomes import PinnedGenome
    from pyensembl.protein import Protein
    from pyensembl.species import Species
    from varcode import ProteinCompleteness, StructuralVariant, Variant
    from varcode.genome import Genome as VarcodeGenome
    from varcode.structural_variant import Breakend

    registry = dict(_varcode_graph_classes())
    registry.update({
        (cls.__module__, cls.__name__): cls
        for cls in (
            ProteinCompleteness,
            Variant,
            StructuralVariant,
            Breakend,
            VarcodeGenome,
            Genome,
            EnsemblRelease,
            PinnedGenome,
            GeneticCodeAssignment,
            Species,
            Gene,
            Transcript,
            Exon,
            Protein,
            OrderedDict,
        )
    })
    registry[("builtins", "dict")] = dict
    registry[("builtins", "frozenset")] = frozenset
    registry[("builtins", "set")] = set
    registry[("builtins", "tuple")] = tuple
    return registry


@lru_cache(maxsize=1)
def _native_serializable_classes():
    """Return the native class registry without creating an import cycle."""
    from mhctools.pred import Prediction
    from varcode import ProteinCompleteness, Variant, StructuralVariant
    from varcode.genome import Genome as VarcodeGenome
    from varcode.structural_variant import Breakend
    from pyensembl import EnsemblRelease, Exon, Gene, Genome, Transcript
    from pyensembl.genetic_code import GeneticCodeAssignment
    from pyensembl.pinned_genomes import PinnedGenome
    from pyensembl.protein import Protein
    from pyensembl.species import Species
    from .mutant_protein_fragment import MutantProteinFragment
    from .external_report import ExternalRecord
    from .external_prediction import ExternalPredictionKey
    from mhctools import PeptideInput
    from mhctools.cleavage import CleavageModel, CleavageSite

    from .allele_evidence import AlleleAttribution
    from .input_scope import InputScope, InputProvenance
    from .cta_admission import (
        CTAAdmissionAssessment, CTAAdmissionPolicy, CTAOverrideEvidence,
        CTAReferenceEvidence, CTAReferenceResolution, PatientTumorExpressionEvidence,
    )
    from .cta_expression import (
        CTACurrentSelectionAssessment, CTAExpressionInput, CTAExpressionDecision,
        CTAExpressionResult, CTASequenceAssessment, CTATargetExclusionPolicy,
    )
    from .cta_identity import CTAAnnotationReference
    from .species_cta import (
        SpeciesCTAAdmission, SpeciesCTAExpressionDecision, SpeciesCTAExpressionInput,
        SpeciesCTAExpressionResult,
    )
    from .cta_restriction import (
        CTARestrictionAssessment, CTARestrictionEvidence, CTARestrictionFinding,
        CTARestrictionObservation, CTARestrictionOccurrence, CTARestrictionPolicy,
    )
    from .candidate_epitope import CandidateEpitope, Peptide
    from .construct_sequence import (
        ConstructChemicalModification,
        ConstructEvidence,
        ConstructPlacement,
        ConstructSequence,
        ConstructSequenceEdit,
    )
    from .construct_audit import (
        ConstructAudit,
        ConstructComparisonEntry,
        ConstructComparisonReport,
        NonTargetSelfFinding,
        TargetLigandCleavageOverlay,
    )
    from .construct_half_life import (
        ConstructHalfLifeAssessment,
        WholePeptideHalfLifeObservation,
    )
    from .cleavage_profile import CleavageProfile, CleavageIntervalEvidence
    from .processing_prediction import ProcessingPrediction
    from .mrna import RNAConstruct
    from .peptide import PeptideConstruct
    from .near_self import (
        AminoAcidSubstitutionMatrix,
        NearSelfAssessment,
        NearSelfQuery,
        NearestRiskLigandHit,
        SimilarityComparatorProvenance,
        SubstitutionEvidence,
    )
    from .oncovirus import (
        LigandSourceClassification,
        OncovirusMatch,
        OncovirusProtein,
    )
    from .risk_ligand import (
        PatientHLARiskLigandIndex,
        ProteinResolutionCoverage,
        RiskCoverageGap,
        RiskLigand,
        RiskLigandCoverage,
        RiskLigandIndexProvenance,
        RiskLigandPrediction,
        RiskLigandSelectionPolicy,
        RiskLigandSource,
        RiskPercentileThreshold,
    )
    from .safety_assessment import (
        AntigenSafetyAssessment,
        ConstructBoundary,
        EmittedSafetyLigand,
        MHCRequest,
        SafetyPrediction,
        SafetyPredictionCoverage,
        WindowSafetyAssessment,
    )
    from .tissue_risk import TissueRiskEvidence
    from .rna_support import RNAFeatureEvidence
    from .normal_observations import MatchedNormalObservation
    from .antigen_origin import AntigenOrigin, CodingReference, VariantOrigin, GenomicEndpoint, JunctionOrigin
    from .vaccine_antigen import (
        AminoAcidInterval,
        SelfReferenceMatch,
        SelfReferenceSource,
        TargetableMask,
        TumorSpecificityAttestation,
        TumorSpecificityEvidence,
        VaccineAntigen,
    )

    return {
        **_varcode_graph_classes(),
        ("vaxrank.peptide", "PeptideConstruct"): PeptideConstruct,
        **{(cls.__module__, cls.__name__): cls for cls in (
            ProteinCompleteness, Variant, StructuralVariant, Breakend, VarcodeGenome,
            Genome, EnsemblRelease, PinnedGenome, GeneticCodeAssignment,
            Species, Gene, Transcript, Exon, Protein, OrderedDict,
            AntigenOrigin, CodingReference, VariantOrigin, GenomicEndpoint, JunctionOrigin,
            MutantProteinFragment, ExternalRecord, ExternalPredictionKey)},
        **{(cls.__module__, cls.__name__): cls for cls in (
            CTAAdmissionAssessment, CTAAdmissionPolicy, CTAOverrideEvidence,
            CTAReferenceEvidence, CTAReferenceResolution, PatientTumorExpressionEvidence,
            CTACurrentSelectionAssessment, CTAExpressionInput, CTAExpressionDecision,
            CTAExpressionResult, CTASequenceAssessment, CTATargetExclusionPolicy,
            SpeciesCTAAdmission, SpeciesCTAExpressionDecision,
            SpeciesCTAExpressionInput, SpeciesCTAExpressionResult,
            CTARestrictionAssessment, CTARestrictionEvidence, CTARestrictionFinding,
            CTARestrictionObservation, CTARestrictionOccurrence, CTARestrictionPolicy)},
        (CTAAnnotationReference.__module__, CTAAnnotationReference.__name__): CTAAnnotationReference,
        ("builtins", "dict"): dict,
        ("builtins", "frozenset"): frozenset,
        ("builtins", "set"): set,
        ("builtins", "tuple"): tuple,
        ("vaxrank.input_scope", "InputScope"): InputScope,
        ("vaxrank.input_scope", "InputProvenance"): InputProvenance,
        ("mhctools.pred", "Prediction"): Prediction,
        ("mhctools.peptide_input", "PeptideInput"): PeptideInput,
        ("mhctools.cleavage", "CleavageInput"): PeptideInput,
        ("mhctools.cleavage", "CleavageModel"): CleavageModel,
        ("mhctools.cleavage", "CleavageSite"): CleavageSite,
        ("vaxrank.cleavage_profile", "CleavageProfile"): CleavageProfile,
        ("vaxrank.cleavage_profile", "CleavageIntervalEvidence"): CleavageIntervalEvidence,
        ("vaxrank.processing_prediction", "ProcessingPrediction"): ProcessingPrediction,
        ("vaxrank.mrna", "RNAConstruct"): RNAConstruct,
        ("vaxrank.context_audit", "MHCRequest"): MHCRequest,
        ("vaxrank.allele_evidence", "AlleleAttribution"): AlleleAttribution,
        ("vaxrank.candidate_epitope", "CandidateEpitope"): CandidateEpitope,
        ("vaxrank.candidate_epitope", "Peptide"): Peptide,
        ("vaxrank.vaccine_antigen", "SelfReferenceMatch"): SelfReferenceMatch,
        ("vaxrank.vaccine_antigen", "SelfReferenceSource"): SelfReferenceSource,
        ("vaxrank.vaccine_antigen", "AminoAcidInterval"): AminoAcidInterval,
        ("vaxrank.vaccine_antigen", "TargetableMask"): TargetableMask,
        ("vaxrank.vaccine_antigen", "TumorSpecificityAttestation"): TumorSpecificityAttestation,
        ("vaxrank.vaccine_antigen", "TumorSpecificityEvidence"): TumorSpecificityEvidence,
        ("vaxrank.vaccine_antigen", "VaccineAntigen"): VaccineAntigen,
        ("vaxrank.oncovirus", "OncovirusProtein"): OncovirusProtein,
        ("vaxrank.oncovirus", "OncovirusMatch"): OncovirusMatch,
        ("vaxrank.oncovirus", "LigandSourceClassification"): LigandSourceClassification,
        ("vaxrank.rna_support", "RNAFeatureEvidence"): RNAFeatureEvidence,
        ("vaxrank.normal_observations", "MatchedNormalObservation"): MatchedNormalObservation,
        ("vaxrank.construct_sequence", "ConstructEvidence"): ConstructEvidence,
        ("vaxrank.construct_sequence", "ConstructPlacement"): ConstructPlacement,
        ("vaxrank.construct_sequence", "ConstructSequenceEdit"): ConstructSequenceEdit,
        ("vaxrank.construct_sequence", "ConstructChemicalModification"): ConstructChemicalModification,
        ("vaxrank.construct_sequence", "ConstructSequence"): ConstructSequence,
        ("vaxrank.construct_audit", "ConstructAudit"): ConstructAudit,
        ("vaxrank.construct_audit", "TargetLigandCleavageOverlay"): TargetLigandCleavageOverlay,
        ("vaxrank.construct_audit", "NonTargetSelfFinding"): NonTargetSelfFinding,
        ("vaxrank.construct_audit", "ConstructComparisonEntry"): ConstructComparisonEntry,
        ("vaxrank.construct_audit", "ConstructComparisonReport"): ConstructComparisonReport,
        ("vaxrank.construct_half_life", "WholePeptideHalfLifeObservation"): WholePeptideHalfLifeObservation,
        ("vaxrank.construct_half_life", "ConstructHalfLifeAssessment"): ConstructHalfLifeAssessment,
        ("vaxrank.safety_assessment", "AntigenSafetyAssessment"): AntigenSafetyAssessment,
        ("vaxrank.safety_assessment", "ConstructBoundary"): ConstructBoundary,
        ("vaxrank.safety_assessment", "EmittedSafetyLigand"): EmittedSafetyLigand,
        ("vaxrank.safety_assessment", "SafetyPrediction"): SafetyPrediction,
        ("vaxrank.safety_assessment", "MHCRequest"): MHCRequest,
        ("vaxrank.safety_assessment", "SafetyPredictionCoverage"): SafetyPredictionCoverage,
        ("vaxrank.safety_assessment", "WindowSafetyAssessment"): WindowSafetyAssessment,
        ("vaxrank.near_self", "AminoAcidSubstitutionMatrix"): AminoAcidSubstitutionMatrix,
        ("vaxrank.near_self", "NearSelfAssessment"): NearSelfAssessment,
        ("vaxrank.near_self", "NearSelfQuery"): NearSelfQuery,
        ("vaxrank.near_self", "NearestRiskLigandHit"): NearestRiskLigandHit,
        ("vaxrank.near_self", "SimilarityComparatorProvenance"): SimilarityComparatorProvenance,
        ("vaxrank.near_self", "SubstitutionEvidence"): SubstitutionEvidence,
        ("vaxrank.risk_ligand", "PatientHLARiskLigandIndex"): PatientHLARiskLigandIndex,
        ("vaxrank.risk_ligand", "ProteinResolutionCoverage"): ProteinResolutionCoverage,
        ("vaxrank.risk_ligand", "RiskCoverageGap"): RiskCoverageGap,
        ("vaxrank.risk_ligand", "RiskLigand"): RiskLigand,
        ("vaxrank.risk_ligand", "RiskLigandCoverage"): RiskLigandCoverage,
        ("vaxrank.risk_ligand", "RiskLigandIndexProvenance"): RiskLigandIndexProvenance,
        ("vaxrank.risk_ligand", "RiskLigandPrediction"): RiskLigandPrediction,
        ("vaxrank.risk_ligand", "RiskLigandSelectionPolicy"): RiskLigandSelectionPolicy,
        ("vaxrank.risk_ligand", "RiskLigandSource"): RiskLigandSource,
        ("vaxrank.risk_ligand", "RiskPercentileThreshold"): RiskPercentileThreshold,
        ("vaxrank.tissue_risk", "TissueRiskEvidence"): TissueRiskEvidence,
    }


def _json_loads(payload):
    """Parse JSON while rejecting ambiguous duplicate object keys."""
    def unique_object(pairs):
        result = dict(pairs)
        if len(result) != len(pairs):
            seen = set()
            for key, _ in pairs:
                if key in seen:
                    raise ValueError("Duplicate key in native serialized JSON: %r" % key)
                seen.add(key)
        return result

    return json.loads(payload, object_pairs_hook=unique_object)


class WindowAuditArchive:
    """Share repeated window decisions within one native file.

    Operate only on serialized window audits. A selected region, its product
    and the assembly inputs can all cite the same ordered alternatives. Each
    row keeps its own scores, coordinates and source, even for identical peptides.
    """

    table = "shared_window_evidence"
    marker = "__vaxrank_window_ref__"

    def __init__(self, *, payload=None):
        self.reading = payload is not None
        self.records = {} if payload is None else payload.pop(self.table, {})
        self._ref_by_id: dict[int, tuple[Any, str]] = {}
        self._ref_by_str: dict[str, str] = {}
        self._alt_by_id: dict[int, tuple[Any, dict[str, str]]] = {}
        self._resolved_alt_by_digest: dict[str, list[dict[str, Any]]] = {}
        if not isinstance(self.records, dict):
            raise ValueError("Expected a native window evidence table")
        for digest, value in self.records.items():
            if canonical_json_sha256(value) != digest:
                raise ValueError("Native window evidence checksum mismatch")

    def reference(self, value):
        if type(value) is str:
            digest = self._ref_by_str.get(value)
            if digest is not None:
                return {self.marker: digest}
            digest = canonical_json_sha256(value)
            self.records.setdefault(digest, value)
            self._ref_by_str[value] = digest
            return {self.marker: digest}
        obj_id = id(value)
        cached = self._ref_by_id.get(obj_id)
        if cached is not None and cached[0] is value:
            return {self.marker: cached[1]}
        digest = canonical_json_sha256(value)
        self.records.setdefault(digest, value)
        self._ref_by_id[obj_id] = (value, digest)
        return {self.marker: digest}

    def resolve(self, pointer, expected):
        if not isinstance(pointer, dict) or set(pointer) != {self.marker}:
            raise ValueError("Malformed native window evidence reference")
        digest = pointer[self.marker]
        value = self.records.get(digest) if isinstance(digest, str) else None
        if not isinstance(value, expected) or (isinstance(value, dict) and self.marker in value):
            raise ValueError("Missing or invalid native window evidence")
        return value

    def alternatives(self, rows):
        if self.reading:
            if isinstance(rows, list):  # Inline records, including historical archives.
                return rows
            if isinstance(rows, dict) and set(rows) == {self.marker}:
                digest = rows[self.marker]
                cached_alt = self._resolved_alt_by_digest.get(digest) if isinstance(digest, str) else None
                if cached_alt is not None:
                    return cached_alt
            else:
                digest = None
            rows = self.resolve(rows, list)
        elif not isinstance(rows, list):
            raise ValueError("Expected a list of window alternatives")
        elif len(rows) < 2:
            return rows
        else:
            cached_ref = self._alt_by_id.get(id(rows))
            if cached_ref is not None and cached_ref[0] is rows:
                return dict(cached_ref[1])
            digest = None
        result = []
        prev_source = None
        prev_source_ref = None
        for row in rows:
            if not isinstance(row, dict):
                raise ValueError("Invalid window alternative")
            item = dict(row)
            if isinstance(row.get("source"), dict):
                source = row["source"]
                if self.reading:
                    item["source"] = self.resolve(source, dict)
                elif prev_source_ref is not None and (source is prev_source or source == prev_source):
                    item["source"] = dict(prev_source_ref)
                else:
                    if self.marker in source:
                        raise ValueError("Reserved window reference in source")
                    ref = self.reference(source)
                    prev_source = source
                    prev_source_ref = ref
                    item["source"] = ref
            parent = row.get("parent_window")
            if isinstance(parent, dict) and "sequence" in parent:
                sequence = parent["sequence"]
                if self.reading:
                    sequence = self.resolve(sequence, str)
                elif isinstance(sequence, str):
                    sequence = self.reference(sequence)
                else:
                    raise ValueError("Expected a parent window sequence")
                item["parent_window"] = dict(parent, sequence=sequence)
            result.append(item)
        if self.reading:
            if isinstance(digest, str):
                self._resolved_alt_by_digest[digest] = result
            return result
        ref = self.reference(result)
        self._alt_by_id[id(rows)] = (rows, ref)
        return dict(ref)

    _WALK_KEYS = (
        "inputs", "candidates", "products", "peptide", "mrna",
        "components", "selected_regions", "final_product_audit",
    )

    def _transform_parent_list(self, rows):
        if not isinstance(rows, list):
            return rows
        changed = False
        result = []
        for row in rows:
            if not isinstance(row, dict):
                result.append(row)
                continue
            parent = row.get("parent_window")
            if isinstance(parent, dict) and "sequence" in parent:
                sequence = parent["sequence"]
                if self.reading:
                    if isinstance(sequence, dict) and self.marker in sequence:
                        sequence = self.resolve(sequence, str)
                        result.append(dict(row, parent_window=dict(parent, sequence=sequence)))
                        changed = True
                        continue
                elif isinstance(sequence, str):
                    sequence = self.reference(sequence)
                    result.append(dict(row, parent_window=dict(parent, sequence=sequence)))
                    changed = True
                    continue
            result.append(row)
        return result if changed else rows

    def transform(self, node):
        """Visit only the window-bearing parts of a native product or source graph."""
        if isinstance(node, list):
            for item in node:
                self.transform(item)
        elif isinstance(node, dict):
            audit = node.get("window_selection")
            if isinstance(audit, dict):
                if "alternatives" in audit:
                    audit["alternatives"] = self.alternatives(audit["alternatives"])
                if "manufacturing_alternatives" in audit:
                    audit["manufacturing_alternatives"] = self._transform_parent_list(
                        audit["manufacturing_alternatives"]
                    )
            for key in self._WALK_KEYS:
                if key in node:
                    self.transform(node[key])

    def _copy_transform(self, node):
        """Non-mutating copy-on-write variant of :meth:`transform`."""
        if isinstance(node, list):
            out = None
            for idx, item in enumerate(node):
                if isinstance(item, (dict, list)):
                    new_item = self._copy_transform(item)
                    if new_item is not item:
                        if out is None:
                            out = list(node)
                        out[idx] = new_item
            return node if out is None else out
        if not isinstance(node, dict):
            return node
        out = None
        audit = node.get("window_selection")
        if isinstance(audit, dict) and (
            "alternatives" in audit or "manufacturing_alternatives" in audit
        ):
            new_audit = dict(audit)
            audit_changed = False
            if "alternatives" in new_audit:
                new_alts = self.alternatives(new_audit["alternatives"])
                if new_alts is not new_audit["alternatives"]:
                    new_audit["alternatives"] = new_alts
                    audit_changed = True
            if "manufacturing_alternatives" in new_audit:
                new_mfg = self._transform_parent_list(new_audit["manufacturing_alternatives"])
                if new_mfg is not new_audit["manufacturing_alternatives"]:
                    new_audit["manufacturing_alternatives"] = new_mfg
                    audit_changed = True
            if audit_changed:
                out = dict(node)
                out["window_selection"] = new_audit
        for key in self._WALK_KEYS:
            if key in node:
                item = node[key]
                if isinstance(item, (dict, list)):
                    new_item = self._copy_transform(item)
                    if new_item is not item:
                        if out is None:
                            out = dict(node)
                        out[key] = new_item
        return node if out is None else out

    @classmethod
    def compact_copy(cls, node: dict[str, Any]) -> dict[str, Any]:
        """Return a self-contained compacted copy of a native dict without mutating ``node``."""
        archive = cls()
        compacted = archive._copy_transform(node)
        if archive.records:
            if compacted is node:
                compacted = dict(node)
            compacted[cls.table] = archive.records
        return compacted

    @classmethod
    def restore(cls, node: Any) -> Any:
        """Resolve a self-contained ``shared_window_evidence`` table on a native dict, if present."""
        if isinstance(node, dict) and cls.table in node:
            archive = cls(payload=node)
            archive.transform(node)
        return node

    def transform_json(self, payload):
        """Transform an embedded native JSON string without touching unrelated records."""
        if f'"{self.table}"' in payload:
            return payload
        if '"window_selection"' not in payload or (
            self.marker if self.reading else '"alternatives"'
        ) not in payload:
            return payload
        if not hasattr(self, "_json_cache"):
            self._json_cache = {}
        cached = self._json_cache.get(payload)
        if cached is not None:
            return cached
        node = _json_loads(payload) if self.reading else json.loads(payload)
        self.transform(node)
        transformed = json.dumps(node, allow_nan=False)
        self._json_cache[payload] = transformed
        return transformed


def _class_from_metadata(metadata, registry):
    """Resolve exact class metadata through the static native registry."""
    if not isinstance(metadata, dict):
        raise ValueError("Native serialized class metadata must be an object")
    if set(metadata) != {"__module__", "__name__"}:
        raise ValueError("Malformed native serialized class metadata")
    class_key = (metadata["__module__"], metadata["__name__"])
    try:
        return registry[class_key]
    except KeyError:
        raise ValueError(
            "Native serialized class %r is not permitted"
            % "%s.%s" % class_key
        ) from None


def _decode_varcode_genome(class_object, state):
    """Intern deserialized ``varcode.genome.Genome`` wrappers sharing one FASTA path.

    ``varcode.genome.Genome.from_dict`` opens a fresh ``pyfaidx.Fasta`` handle on
    each call (openvax/varcode#884), which exhausts ``RLIMIT_NOFILE`` when an
    archive holds hundreds of variants sharing one ``--genome-fasta``. Keying a
    ``WeakValueDictionary`` by the wrapped annotation plus resolved FASTA stat
    reuses one handle while staying sensitive to on-disk file changes.
    """
    fasta = state.get("fasta")
    ensembl = state.get("ensembl_release")
    if isinstance(fasta, str) and not state.get("verify", False):
        try:
            resolved_path = os.path.realpath(fasta)
            stat = os.stat(resolved_path)
            cache_key = (
                ensembl,
                resolved_path,
                stat.st_dev,
                stat.st_ino,
                stat.st_size,
                stat.st_mtime_ns,
            )
            hash(cache_key)
        except (OSError, TypeError):
            cache_key = None
        if cache_key is not None:
            with _VARCODE_GENOME_CACHE_LOCK:
                cached = _VARCODE_GENOME_CACHE.get(cache_key)
            if cached is not None:
                return cached
            instance = class_object.from_dict(state)
            with _VARCODE_GENOME_CACHE_LOCK:
                return _VARCODE_GENOME_CACHE.setdefault(cache_key, instance)
    return class_object.from_dict(state)


def _decode_native_repr(value, registry, graph_registry=None, memo=None):
    """Decode one representation without importing input-selected objects."""
    if value is None or type(value) in _EXACT_PRIMITIVE_TYPES:
        return value
    if isinstance(value, list):
        if memo is not None and len(value) >= 8:
            cached = memo.get(id(value))
            if cached is not None and cached[0] is value:
                return cached[1]
        decoded_list = [
            item if item is None or type(item) in _EXACT_PRIMITIVE_TYPES
            else _decode_native_repr(item, registry, graph_registry, memo)
            for item in value
        ]
        if memo is not None and len(value) >= 8:
            memo[id(value)] = (value, decoded_list)
        return decoded_list
    if not isinstance(value, dict):
        if isinstance(value, (bool, float, int, str)):
            return value
        raise TypeError("Invalid native serialized value %r" % (value,))

    # Varcode's graph node table names reviewed classes as inert values. Other
    # standalone metadata remains forbidden, including every function.
    if "__module__" in value or "__name__" in value:
        if graph_registry is None:
            graph_registry = native_graph_node_classes()
        return _class_from_metadata(value, graph_registry)

    class_metadata = value.get(_CLASS_FIELD)
    class_object = (
        _class_from_metadata(class_metadata, registry)
        if class_metadata is not None else None
    )

    if _SERIALIZED_KEYS_FIELD not in value:
        memoizable = (
            memo is not None
            and class_object is None
            and len(value) >= 4
            and "window_selection" not in value
            and "alternatives" not in value
        )
        if memoizable:
            cached = memo.get(id(value))
            if cached is not None and cached[0] is value:
                return cached[1]
        state = {}
        for key, item in value.items():
            if key == _CLASS_FIELD:
                continue
            if key.startswith(_SERIALIZED_KEY_PREFIX):
                raise ValueError("Invalid native serialized dictionary key reference %r" % key)
            state[key] = (
                item if item is None or type(item) in _EXACT_PRIMITIVE_TYPES
                else _decode_native_repr(item, registry, graph_registry, memo)
            )
        if memoizable:
            memo[id(value)] = (value, state)
            return state
    else:
        serialized_keys = value.get(_SERIALIZED_KEYS_FIELD, [])
        if not isinstance(serialized_keys, list):
            raise ValueError("Native serialized dictionary keys must be a list")
        decoded_keys = []
        for serialized_key in serialized_keys:
            if not isinstance(serialized_key, str):
                raise ValueError("A native serialized dictionary key must be JSON")
            decoded_keys.append(_decode_native_repr(
                _json_loads(serialized_key), registry, graph_registry, memo))

        state = {}
        used_key_indexes = set()
        for key, item in value.items():
            if key in {_CLASS_FIELD, _SERIALIZED_KEYS_FIELD}:
                continue
            if key.startswith(_SERIALIZED_KEY_PREFIX):
                index_text = key[len(_SERIALIZED_KEY_PREFIX):]
                try:
                    index = int(index_text)
                    decoded_key = decoded_keys[index]
                except (IndexError, ValueError):
                    raise ValueError(
                        "Invalid native serialized dictionary key reference %r" % key
                    ) from None
                if index < 0 or index in used_key_indexes:
                    raise ValueError(
                        "Invalid native serialized dictionary key reference %r" % key
                    )
                key = decoded_key
                used_key_indexes.add(index)
            decoded_item = (
                item if item is None or type(item) in _EXACT_PRIMITIVE_TYPES
                else _decode_native_repr(item, registry, graph_registry, memo)
            )
            if key in state:
                raise ValueError("Duplicate decoded native dictionary key %r" % (key,))
            state[key] = decoded_item
        if len(used_key_indexes) != len(decoded_keys):
            raise ValueError("Unused native serialized dictionary key metadata")

    if class_object is None:
        return state
    if issubclass(class_object, Enum):
        if _MEMBER_FIELD in state and len(state) == 1:
            member = state[_MEMBER_FIELD]
            if not isinstance(member, str):
                raise ValueError("Invalid enum member %r for %s" % (member, class_object.__name__))
            try:
                return class_object[member]
            except KeyError:
                raise ValueError(
                    "%s has no member named %r" % (class_object.__name__, member)
                ) from None
        if _VALUE_FIELD in state and len(state) == 1:
            return class_object(state[_VALUE_FIELD])
        if _MEMBER_FIELD in state or _VALUE_FIELD in state:
            raise ValueError("Malformed native serialized enum %s" % class_object.__name__)
    if class_object in (frozenset, set, tuple):
        if set(state) != {_VALUE_FIELD}:
            raise ValueError("Malformed native serialized collection")
        return class_object(state[_VALUE_FIELD])
    if class_object in (dict, OrderedDict):
        if set(state) != {_VALUE_FIELD} or not isinstance(state[_VALUE_FIELD], list):
            raise ValueError("Malformed native serialized mapping")
        restored_map = class_object()
        for entry in state[_VALUE_FIELD]:
            if not isinstance(entry, list) or len(entry) != 2:
                raise ValueError("Expected [key, value] pair in native serialized mapping")
            k, v = entry
            if k in restored_map:
                raise ValueError("Duplicate decoded native dictionary key %r" % (k,))
            restored_map[k] = v
        return restored_map
    if _VALUE_FIELD in state:
        raise ValueError("Unexpected value wrapper for native serialized class")
    if class_metadata == {"__module__": "mhctools.cleavage", "__name__": "CleavageInput"}:
        if "source_sequence_name" in state and "source_id" in state:
            raise ValueError("Archived cleavage input has conflicting source names")
        if "source_id" in state:
            state["source_sequence_name"] = state.pop("source_id")
    if class_metadata == {"__module__": "varcode.genome", "__name__": "Genome"}:
        return _decode_varcode_genome(class_object, state)
    state = _migrate_state(class_object, state)
    if hasattr(class_object, "from_dict"):
        return class_object.from_dict(state)
    return class_object(**state)


def validate_native_repr(
    value, registry, graph_registry=None, memo=None, *, strict_floats: bool = False
):
    """Validate one parsed native JSON graph and return its resolved root type.

    Enforces the exact same class allowlist, standalone graph-node registry,
    serialized-key integrity, and collection wrappers as :func:`_decode_native_repr`
    without re-instantiating every object or opening external resources (such as
    ``pyfaidx.Fasta`` handles inside ``varcode.genome.Genome``) on write.
    """
    val_type = type(value)
    if value is None or val_type in (str, int, bool):
        return val_type
    if val_type is float:
        if strict_floats and not math.isfinite(value):
            raise ValueError("Out of range float values are not JSON compliant")
        return float
    if isinstance(value, list):
        if memo is not None and len(value) >= 8:
            cached = memo.get(id(value))
            if cached is not None and cached[0] is value:
                return list
        for item in value:
            item_type = type(item)
            if item is None or item_type in (str, int, bool):
                continue
            if item_type is float:
                if strict_floats and not math.isfinite(item):
                    raise ValueError("Out of range float values are not JSON compliant")
                continue
            validate_native_repr(item, registry, graph_registry, memo, strict_floats=strict_floats)
        if memo is not None and len(value) >= 8:
            memo[id(value)] = (value, list)
        return list
    if not isinstance(value, dict):
        if isinstance(value, (bool, float, int, str)):
            if isinstance(value, float) and strict_floats and not math.isfinite(value):
                raise ValueError("Out of range float values are not JSON compliant")
            return type(value)
        raise TypeError("Invalid native serialized value %r" % (value,))
    if memo is not None and len(value) >= 4:
        cached = memo.get(id(value))
        if cached is not None and cached[0] is value:
            return cached[1]

    if "__module__" in value or "__name__" in value:
        if graph_registry is None:
            graph_registry = native_graph_node_classes()
        return type(_class_from_metadata(value, graph_registry))

    class_metadata = value.get(_CLASS_FIELD)
    class_object = (
        _class_from_metadata(class_metadata, registry)
        if class_metadata is not None else None
    )

    if _SERIALIZED_KEYS_FIELD not in value:
        # Fast path: plain dict (keys are already unique in Python / _json_loads).
        if class_object is not None and issubclass(class_object, Enum):
            if len(value) == 2 and _MEMBER_FIELD in value:
                member = value[_MEMBER_FIELD]
                if not isinstance(member, str) or member not in class_object.__members__:
                    raise ValueError(
                        "Invalid native serialized enum member %r for %s"
                        % (member, class_object.__qualname__)
                    )
                return class_object
            if len(value) == 2 and _VALUE_FIELD in value:
                validate_native_repr(
                    value[_VALUE_FIELD], registry, graph_registry, strict_floats=strict_floats
                )
                return class_object
            raise ValueError("Malformed native serialized enum %s" % class_object.__qualname__)
        if class_object in (frozenset, set, tuple):
            if len(value) != 2 or _VALUE_FIELD not in value or not isinstance(value[_VALUE_FIELD], list):
                raise ValueError("Malformed native serialized collection")
            validate_native_repr(
                value[_VALUE_FIELD], registry, graph_registry, strict_floats=strict_floats
            )
            return class_object
        if class_object in (dict, OrderedDict):
            if len(value) != 2 or _VALUE_FIELD not in value or not isinstance(value[_VALUE_FIELD], list):
                raise ValueError("Malformed native serialized mapping")
            for entry in value[_VALUE_FIELD]:
                if not isinstance(entry, list) or len(entry) != 2:
                    raise ValueError("Malformed native serialized mapping item")
                validate_native_repr(entry[0], registry, graph_registry, strict_floats=strict_floats)
                validate_native_repr(entry[1], registry, graph_registry, strict_floats=strict_floats)
            return class_object
        if class_object is not None and _VALUE_FIELD in value:
            raise ValueError("Unexpected value wrapper for native serialized class")
        if class_metadata == {"__module__": "mhctools.cleavage", "__name__": "CleavageInput"}:
            if "source_sequence_name" in value and "source_id" in value:
                raise ValueError("Archived cleavage input has conflicting source names")
        for key, item in value.items():
            if key == _CLASS_FIELD:
                continue
            if key.startswith(_SERIALIZED_KEY_PREFIX):
                raise ValueError("Invalid native serialized dictionary key reference %r" % key)
            item_type = type(item)
            if item is None or item_type in (str, int, bool):
                continue
            if item_type is float:
                if strict_floats and not math.isfinite(item):
                    raise ValueError("Out of range float values are not JSON compliant")
                continue
            validate_native_repr(item, registry, graph_registry, memo, strict_floats=strict_floats)
        resolved = dict if class_object is None else class_object
        if memo is not None and len(value) >= 4:
            memo[id(value)] = (value, resolved)
        return resolved

    serialized_keys = value.get(_SERIALIZED_KEYS_FIELD, [])
    if not isinstance(serialized_keys, list):
        raise ValueError("Native serialized dictionary keys must be a list")
    decoded_keys = []
    for serialized_key in serialized_keys:
        if not isinstance(serialized_key, str):
            raise ValueError("A native serialized dictionary key must be JSON")
        decoded_keys.append(_decode_native_repr(
            _json_loads(serialized_key), registry, graph_registry))

    seen_items = {}
    used_key_indexes = set()
    for key, item in value.items():
        if key in {_CLASS_FIELD, _SERIALIZED_KEYS_FIELD}:
            continue
        if key.startswith(_SERIALIZED_KEY_PREFIX):
            index_text = key[len(_SERIALIZED_KEY_PREFIX):]
            try:
                index = int(index_text)
                decoded_key = decoded_keys[index]
            except (IndexError, ValueError):
                raise ValueError(
                    "Invalid native serialized dictionary key reference %r" % key
                ) from None
            if index < 0 or index in used_key_indexes:
                raise ValueError(
                    "Invalid native serialized dictionary key reference %r" % key
                )
            key = decoded_key
            used_key_indexes.add(index)
        validate_native_repr(item, registry, graph_registry)
        if key in seen_items:
            raise ValueError("Duplicate decoded native dictionary key %r" % (key,))
        seen_items[key] = item
    if len(used_key_indexes) != len(decoded_keys):
        raise ValueError("Unused native serialized dictionary key metadata")

    seen_keys = set(seen_items)
    if class_object is None:
        return dict
    if issubclass(class_object, Enum):
        if seen_keys == {_MEMBER_FIELD}:
            member = seen_items[_MEMBER_FIELD]
            if not isinstance(member, str) or member not in class_object.__members__:
                raise ValueError(
                    "Invalid native serialized enum member %r for %s"
                    % (member, class_object.__qualname__)
                )
            return class_object
        if seen_keys == {_VALUE_FIELD}:
            return class_object
        raise ValueError("Malformed native serialized enum %s" % class_object.__qualname__)
    if class_object in (frozenset, set, tuple):
        if seen_keys != {_VALUE_FIELD} or not isinstance(seen_items[_VALUE_FIELD], list):
            raise ValueError("Malformed native serialized collection")
        return class_object
    if class_object in (dict, OrderedDict):
        if seen_keys != {_VALUE_FIELD} or not isinstance(seen_items[_VALUE_FIELD], list):
            raise ValueError("Malformed native serialized mapping")
        for entry in seen_items[_VALUE_FIELD]:
            if not isinstance(entry, list) or len(entry) != 2:
                raise ValueError("Malformed native serialized mapping item")
        return class_object
    if _VALUE_FIELD in seen_keys:
        raise ValueError("Unexpected value wrapper for native serialized class")
    if class_metadata == {"__module__": "mhctools.cleavage", "__name__": "CleavageInput"}:
        if "source_sequence_name" in seen_keys and "source_id" in seen_keys:
            raise ValueError("Archived cleavage input has conflicting source names")
    return class_object


def _migrate_state(class_object, state):
    """Fill fields a newer dependency requires but an older archive lacks.

    A dependency can add a required field to a class vaxrank persists, which
    makes every previously written archive of that class unloadable through
    ``class_object(**state)``. Only migrations whose correct value is
    determined by the archive itself belong here; anything requiring a guess
    about provenance must fail loudly instead, because a wrong default is
    indistinguishable from recorded evidence once it round-trips.
    """
    if class_object.__name__ != "CleavageModel":
        return state
    if state.get("evidence") != "quantitative_model":
        return state
    if state.get("scored_endpoint"):
        return state
    # mhctools 3.44.0 made scored_endpoint required for quantitative models.
    # vaxrank has only ever written one such model, Pepsickle's per-bond
    # cleavage probability, whose endpoint is known; see
    # vaxrank.cleavage_inference. Anything else predates the field with no
    # recoverable answer.
    name = str(state.get("name", ""))
    if name.startswith("pepsickle-epitope-"):
        return dict(state, scored_endpoint="site_cleavage")
    raise ValueError(
        "Archived CleavageModel %r records quantitative_model evidence with no "
        "scored_endpoint. mhctools >=3.44.0 requires the benchmark endpoint the "
        "native score answers, and it cannot be inferred for this model. "
        "Regenerate the archive, or add the endpoint the source model reports."
        % (name or "<unnamed>",))


_PREDICTION_CLASS_META = {"__module__": "mhctools.pred", "__name__": "Prediction"}
_ALLELE_ATTR_CLASS_META = {"__module__": "vaxrank.allele_evidence", "__name__": "AlleleAttribution"}
_TUPLE_CLASS_META = {"__module__": "builtins", "__name__": "tuple"}
_SET_CLASS_META = {"__module__": "builtins", "__name__": "set"}
_FROZENSET_CLASS_META = {"__module__": "builtins", "__name__": "frozenset"}
_MEASUREMENT_CONTEXT_CACHE: dict = {}
_MEASUREMENT_CONTEXT_COMPACT_CACHE: dict = {}
_MEASUREMENT_CONTEXT_CACHE_LOCK = threading.Lock()
_NO_DEFAULT = object()


def _field_default_value(field_obj):
    if field_obj.default is not dataclasses.MISSING:
        return field_obj.default
    if field_obj.default_factory is not dataclasses.MISSING:
        try:
            default_val = field_obj.default_factory()
        except Exception:
            return _NO_DEFAULT
        if isinstance(default_val, (dict, list, tuple, set, frozenset)) and len(default_val) == 0:
            return default_val
    return _NO_DEFAULT


def _is_dataclass_default(val, default) -> bool:
    return default is not _NO_DEFAULT and type(val) is type(default) and val == default


@lru_cache(maxsize=1)
def _prediction_serialization_schema():
    from mhctools.pred import Prediction

    field_specs = tuple((f.name, _field_default_value(f)) for f in dataclasses.fields(Prediction))
    return Prediction, field_specs


@lru_cache(maxsize=16)
def _dataclass_field_specs(cls):
    return tuple((f.name, _field_default_value(f)) for f in dataclasses.fields(cls))


def _serialize_prediction_fast(prediction, registry, graph_registry, *, compact: bool = False):
    """Serialize an mhctools.Prediction without dataclasses.asdict overhead (mhctools#742, #1331)."""
    _, field_specs = _prediction_serialization_schema()
    mc_cache = _MEASUREMENT_CONTEXT_COMPACT_CACHE if compact else _MEASUREMENT_CONTEXT_CACHE
    result = {}
    for name, default in field_specs:
        val = getattr(prediction, name)
        if compact and _is_dataclass_default(val, default):
            continue
        if val is None or type(val) in (str, int, float, bool):
            result[name] = val
        elif name == "measurement_context" and dataclasses.is_dataclass(val):
            mc_cls = type(val)
            with _MEASUREMENT_CONTEXT_CACHE_LOCK:
                cached = mc_cache.get(val)
            if cached is not None:
                result[name] = cached
            else:
                mc_specs = _dataclass_field_specs(mc_cls)
                mc_dict = {}
                all_primitive = True
                for k, mc_default in mc_specs:
                    v = getattr(val, k)
                    if compact and _is_dataclass_default(v, mc_default):
                        continue
                    if not (v is None or type(v) in (str, int, float, bool)):
                        all_primitive = False
                        break
                    mc_dict[k] = v
                if all_primitive:
                    with _MEASUREMENT_CONTEXT_CACHE_LOCK:
                        if len(mc_cache) < 1024:
                            mc_cache[val] = mc_dict
                    result[name] = mc_dict
                else:
                    raw = to_serializable_repr(val)
                    validate_native_repr(raw, registry, graph_registry)
                    result[name] = raw
        else:
            result[name] = _serialize_native_value(val, registry, graph_registry, compact=compact)
    result[_CLASS_FIELD] = _PREDICTION_CLASS_META
    return result


_MEMOIZABLE_IMMUTABLE_CLASSES = frozenset({
    ("mhctools.pred", "Prediction"),
    ("vaxrank.candidate_epitope", "CandidateEpitope"),
    ("vaxrank.candidate_epitope", "Peptide"),
    ("vaxrank.allele_evidence", "AlleleAttribution"),
    ("vaxrank.vaccine_antigen", "VaccineAntigen"),
    ("vaxrank.vaccine_antigen", "SelfReferenceMatch"),
    ("vaxrank.vaccine_antigen", "SelfReferenceSource"),
    ("vaxrank.mutant_protein_fragment", "MutantProteinFragment"),
    ("vaxrank.input_scope", "InputScope"),
    ("vaxrank.input_scope", "InputProvenance"),
    ("varcode.variant", "Variant"),
    ("varcode.structural_variant", "StructuralVariant"),
    ("pyensembl.ensembl_release", "EnsemblRelease"),
    ("pyensembl.genome", "Genome"),
})


def _serialize_native_value(
    value,
    registry,
    graph_registry,
    *,
    compact: bool = False,
    memo=None,
    strict_floats: bool = False,
):
    """Single-pass validated native serialization with fast paths for hot epitope graphs."""
    val_type = type(value)
    if value is None or val_type in (str, int, bool):
        return value
    if val_type is float:
        if strict_floats and not math.isfinite(value):
            raise ValueError("Out of range float values are not JSON compliant")
        return value
    pred_cls, _ = _prediction_serialization_schema()
    if val_type is pred_cls:
        if memo is not None:
            cached = memo.get(id(value))
            if cached is not None and cached[0] is value:
                return cached[1]
        out_pred = _serialize_prediction_fast(value, registry, graph_registry, compact=compact)
        if strict_floats:
            for v in out_pred.values():
                if type(v) is float and not math.isfinite(v):
                    raise ValueError("Out of range float values are not JSON compliant")
        if memo is not None:
            memo[id(value)] = (value, out_pred)
        return out_pred
    if val_type is list:
        if memo is not None and len(value) >= 8:
            cached = memo.get(id(value))
            if cached is not None and cached[0] is value:
                return cached[1]
        out_list = [
            item
            if item is None
            or type(item) in (str, int, bool)
            or (type(item) is float and (not strict_floats or math.isfinite(item)))
            else _serialize_native_value(
                item,
                registry,
                graph_registry,
                compact=compact,
                memo=memo,
                strict_floats=strict_floats,
            )
            for item in value
        ]
        if memo is not None and len(value) >= 8:
            memo[id(value)] = (value, out_list)
        return out_list
    if val_type is tuple:
        if memo is not None and len(value) >= 2:
            cached = memo.get(id(value))
            if cached is not None and cached[0] is value:
                return cached[1]
        out_tuple = {
            _CLASS_FIELD: _TUPLE_CLASS_META,
            _VALUE_FIELD: [
                item
                if item is None
                or type(item) in (str, int, bool)
                or (type(item) is float and (not strict_floats or math.isfinite(item)))
                else _serialize_native_value(
                    item,
                    registry,
                    graph_registry,
                    compact=compact,
                    memo=memo,
                    strict_floats=strict_floats,
                )
                for item in value
            ],
        }
        if memo is not None and len(value) >= 2:
            memo[id(value)] = (value, out_tuple)
        return out_tuple
    if val_type is set or val_type is frozenset:
        items = [
            item
            if item is None
            or type(item) in (str, int, bool)
            or (type(item) is float and (not strict_floats or math.isfinite(item)))
            else _serialize_native_value(
                item,
                registry,
                graph_registry,
                compact=compact,
                memo=memo,
                strict_floats=strict_floats,
            )
            for item in value
        ]
        if len(items) > 1:
            items.sort(key=lambda item: msgspec.msgpack.encode(item, order="deterministic"))
        return {
            _CLASS_FIELD: _SET_CLASS_META if val_type is set else _FROZENSET_CLASS_META,
            _VALUE_FIELD: items,
        }
    if val_type is dict:
        if "__module__" in value or "__name__" in value:
            _class_from_metadata(value, graph_registry)
        if all(
            type(k) is str and k not in {
                _CLASS_FIELD, _SERIALIZED_KEYS_FIELD, "__module__", "__name__",
            }
            and not k.startswith(_SERIALIZED_KEY_PREFIX)
            for k in value
        ):
            # Memoize plain read-only dicts (such as shared window source
            # metadata) while keeping mutable window-audit wrappers distinct.
            memoizable = (
                memo is not None
                and len(value) >= 4
                and "window_selection" not in value
                and "alternatives" not in value
            )
            if memoizable:
                cached = memo.get(id(value))
                if cached is not None and cached[0] is value:
                    return cached[1]
            out_dict = {
                k: (
                    v
                    if v is None
                    or type(v) in (str, int, bool)
                    or (type(v) is float and (not strict_floats or math.isfinite(v)))
                    else _serialize_native_value(
                        v,
                        registry,
                        graph_registry,
                        compact=compact,
                        memo=memo,
                        strict_floats=strict_floats,
                    )
                )
                for k, v in value.items()
            }
            if memoizable:
                memo[id(value)] = (value, out_dict)
            return out_dict
        repr_obj = to_serializable_repr(value)
        validate_native_repr(repr_obj, registry, graph_registry, strict_floats=strict_floats)
        return repr_obj
    class_key = (val_type.__module__, val_type.__name__)
    is_memoizable_obj = memo is not None and class_key in _MEMOIZABLE_IMMUTABLE_CLASSES
    if is_memoizable_obj:
        cached = memo.get(id(value))
        if cached is not None and cached[0] is value:
            return cached[1]
    if class_key in registry and class_key in {
        ("vaxrank.peptide", "PeptideConstruct"),
        ("vaxrank.mrna", "RNAConstruct"),
    }:
        field_specs = _dataclass_field_specs(val_type)
        serialized = {}
        for name, default in field_specs:
            v = getattr(value, name)
            if compact and _is_dataclass_default(v, default):
                continue
            serialized[name] = (
                v
                if v is None
                or type(v) in (str, int, bool)
                or (type(v) is float and (not strict_floats or math.isfinite(v)))
                else _serialize_native_value(
                    v,
                    registry,
                    graph_registry,
                    compact=compact,
                    memo=memo,
                    strict_floats=strict_floats,
                )
            )
        serialized[_CLASS_FIELD] = {"__module__": val_type.__module__, "__name__": val_type.__name__}
        return serialized
    if class_key in registry and class_key in {
        ("vaxrank.candidate_epitope", "CandidateEpitope"),
        ("vaxrank.candidate_epitope", "Peptide"),
        ("vaxrank.allele_evidence", "AlleleAttribution"),
    }:
        field_defaults = dict(_dataclass_field_specs(val_type)) if compact else {}
        state = value.to_dict()
        serialized = {}
        for k, v in state.items():
            if compact and _is_dataclass_default(v, field_defaults.get(k, _NO_DEFAULT)):
                continue
            serialized[k] = _serialize_native_value(
                v,
                registry,
                graph_registry,
                compact=compact,
                memo=memo,
                strict_floats=strict_floats,
            )
        serialized[_CLASS_FIELD] = {"__module__": val_type.__module__, "__name__": val_type.__name__}
        if is_memoizable_obj:
            memo[id(value)] = (value, serialized)
        return serialized
    repr_obj = to_serializable_repr(value)
    validate_native_repr(repr_obj, registry, graph_registry, strict_floats=strict_floats)
    if is_memoizable_obj:
        memo[id(value)] = (value, repr_obj)
    return repr_obj


def to_native_repr(value, *, _memo=None, _strict_floats: bool = False):
    """Encode one native object into a validated serializable dict/list tree."""
    registry = _native_serializable_classes()
    graph_registry = native_graph_node_classes()
    repr_obj = _serialize_native_value(
        value,
        registry,
        graph_registry,
        memo={} if _memo is None else _memo,
        strict_floats=_strict_floats,
    )
    # Enforce exact root type semantics (e.g. NamedTuple/OrderedDict subclasses).
    val_type = type(value)
    if val_type not in (
        type(None), bool, int, float, str, list, tuple, set, frozenset, dict,
    ):
        expected_key = (val_type.__module__, val_type.__name__)
        if (
            not isinstance(repr_obj, dict)
            or _CLASS_FIELD not in repr_obj
            or (repr_obj[_CLASS_FIELD].get("__module__"), repr_obj[_CLASS_FIELD].get("__name__"))
            != expected_key
        ):
            resolved_type = validate_native_repr(repr_obj, registry, graph_registry)
            if resolved_type is not val_type:
                raise ValueError(
                    "Native payload decoded to %s, expected %s"
                    % (resolved_type.__name__, val_type.__name__)
                )
    return repr_obj


def to_native_json(value):
    """Encode one native object after validating its complete class graph."""
    return json.dumps(to_native_repr(value), allow_nan=False)


def from_native_repr(node, expected_type):
    """Decode one already-parsed native object graph and enforce its root type."""
    if isinstance(node, dict) and (
        WindowAuditArchive.table in node or "final_product_audit" in node
    ):
        archive = WindowAuditArchive(payload=node)
        archive.transform(node)
    value = _decode_native_repr(
        node, _native_serializable_classes(), native_graph_node_classes(), memo={}
    )
    expected_types = expected_type if isinstance(expected_type, tuple) else (expected_type,)
    if type(value) not in expected_types:
        raise ValueError(
            "Native payload decoded to %s, expected %s"
            % (type(value).__name__, " or ".join(t.__name__ for t in expected_types))
        )
    return value


def from_native_json(payload, expected_type):
    """Decode one allowlisted native object and enforce its root type."""
    return from_native_repr(_json_loads(payload), expected_type)


_SELF_REFERENCE_MATCH_CLASS_META = {
    "__module__": "vaxrank.vaccine_antigen",
    "__name__": "SelfReferenceMatch",
}
_SELF_REFERENCE_SOURCE_CLASS_META = {
    "__module__": "vaxrank.vaccine_antigen",
    "__name__": "SelfReferenceSource",
}


@lru_cache(maxsize=1)
def _prediction_valid_fields() -> frozenset[str]:
    from mhctools.pred import Prediction

    return frozenset(f.name for f in dataclasses.fields(Prediction))


class EpitopeFieldArchive:
    """Share repeated heavy CandidateEpitope fields within one native dataset (#1331).

    Deduplicates repeated immutable ``CandidateEpitope`` fields
    (``input_provenance``, ``self_reference_match``, ``host_reference_match``,
    ``allele_attributions``, ``patient_alleles``, ``source_sequence``) into one
    checksummed table so large datasets avoid repeating identical multi-kilobyte
    metadata across tens of thousands of epitopes and decode each shared value
    only once on replay.
    """

    table = "shared_epitope_fields"
    checksum_field = "shared_epitope_fields_sha256"
    marker = "__vaxrank_field_ref__"
    shared_fields = frozenset({
        "input_provenance",
        "self_reference_match",
        "host_reference_match",
        "allele_attributions",
        "patient_alleles",
        "source_sequence",
    })

    def __init__(self, *, payload=None):
        self.reading = payload is not None
        self._registry = _native_serializable_classes()
        self._graph_registry = native_graph_node_classes()
        self._by_digest: dict[str, int] = {}
        self._by_obj: dict[tuple[str, Any], int] = {}
        self._by_id: dict[tuple[str, int], tuple[Any, int]] = {}
        self._by_mc_key: dict[tuple[tuple[str, Any], ...], dict[str, int]] = {}
        self._decoded: dict[int, Any] = {}
        self._decoded_mc: dict[int, Any] = {}
        self._decoded_self_sources: dict[tuple[Any, ...], Any] = {}
        if payload is None:
            self.records: list[Any] = []
            return
        has_table = self.table in payload
        has_checksum = self.checksum_field in payload
        if has_table != has_checksum:
            raise ValueError("Incomplete native shared epitope field table metadata")
        if not has_table:
            self.records = []
            return
        records = payload.pop(self.table)
        expected_checksum = payload.pop(self.checksum_field)
        if not isinstance(records, list) or not isinstance(expected_checksum, str):
            raise ValueError("Invalid native shared epitope field table")
        if canonical_json_sha256(records) != expected_checksum:
            raise ValueError("Native shared epitope fields checksum mismatch")
        self.records = records

    def _intern_value(self, field_name: str, value: Any) -> dict[str, int]:
        # Fast path for hashable immutable objects (str, tuple, SelfReferenceMatch).
        hash_key = None
        if isinstance(value, (str, tuple)) or field_name in ("self_reference_match", "host_reference_match"):
            try:
                hash(value)
                hash_key = (field_name, value)
            except TypeError:
                hash_key = None
        if hash_key is not None:
            existing = self._by_obj.get(hash_key)
            if existing is not None:
                return {self.marker: existing}
        else:
            id_key = (field_name, id(value))
            cached = self._by_id.get(id_key)
            if cached is not None and cached[0] is value:
                return {self.marker: cached[1]}

        repr_val = _serialize_native_value(value, self._registry, self._graph_registry, compact=True)
        if isinstance(repr_val, dict) and self.marker in repr_val:
            raise ValueError("Reserved shared epitope field reference in unencoded payload")
        digest = canonical_json_sha256(repr_val)
        idx = self._by_digest.get(digest)
        if idx is None:
            idx = len(self.records)
            self.records.append(repr_val)
            self._by_digest[digest] = idx
        if hash_key is not None:
            self._by_obj[hash_key] = idx
        else:
            self._by_id[(field_name, id(value))] = (value, idx)
        return {self.marker: idx}

    def _intern_repr_value(self, repr_val: Any) -> dict[str, int]:
        if isinstance(repr_val, dict) and self.marker in repr_val:
            raise ValueError("Reserved shared epitope field reference in unencoded payload")
        digest = canonical_json_sha256(repr_val)
        idx = self._by_digest.get(digest)
        if idx is None:
            idx = len(self.records)
            self.records.append(repr_val)
            self._by_digest[digest] = idx
        return {self.marker: idx}

    def _intern_mc_dict(self, mc: dict[str, Any]) -> dict[str, int]:
        try:
            key = tuple(mc.items())
            cached = self._by_mc_key.get(key)
            if cached is not None:
                return cached
        except TypeError:
            key = None
        ref = self._intern_repr_value(mc)
        if key is not None:
            self._by_mc_key[key] = ref
        return ref

    def _intern_measurement_contexts(self, node: Any) -> Any:
        """Intern repeated Prediction.measurement_context dicts into shared_epitope_fields (#1346)."""
        if isinstance(node, list):
            return [self._intern_measurement_contexts(item) for item in node]
        if not isinstance(node, dict):
            return node
        if node.get(_CLASS_FIELD) == _PREDICTION_CLASS_META:
            mc = node.get("measurement_context")
            if isinstance(mc, dict) and mc:
                updated = dict(node)
                updated["measurement_context"] = self._intern_mc_dict(mc)
                return updated
            return node
        out = {}
        changed = False
        for k, v in node.items():
            nv = self._intern_measurement_contexts(v)
            if nv is not v:
                changed = True
            out[k] = nv
        return out if changed else node

    def _resolve_mc_ref(self, pointer: dict[str, Any]) -> Any:
        if set(pointer) != {self.marker}:
            raise ValueError("Malformed native shared epitope field reference")
        idx = pointer[self.marker]
        if type(idx) is not int or not 0 <= idx < len(self.records):
            raise ValueError("Missing or invalid native shared epitope field reference")
        cached = self._decoded_mc.get(idx)
        if cached is not None:
            return cached
        raw = self.records[idx]
        if isinstance(raw, dict) and self.marker in raw:
            raise ValueError("Nested native shared epitope field reference")
        decoded = _decode_native_repr(raw, self._registry, self._graph_registry)
        from mhctools.pred import MeasurementContext

        mc_obj = MeasurementContext.from_dict(decoded) if isinstance(decoded, dict) else decoded
        self._decoded_mc[idx] = mc_obj
        return mc_obj

    def _decode_prediction_dict(self, node: dict[str, Any]) -> Any:
        from mhctools.pred import MeasurementContext, PeptideInput, Prediction

        valid_fields = _prediction_valid_fields()
        state: dict[str, Any] = {}
        for k, v in node.items():
            if k == _CLASS_FIELD or k not in valid_fields:
                continue
            if k == "measurement_context":
                if isinstance(v, dict) and self.marker in v:
                    state[k] = self._resolve_mc_ref(v)
                elif isinstance(v, dict):
                    state[k] = MeasurementContext.from_dict(
                        _decode_native_repr(v, self._registry, self._graph_registry)
                    )
                else:
                    state[k] = v
            elif k == "peptide_input" and isinstance(v, dict):
                decoded_pi = _decode_native_repr(v, self._registry, self._graph_registry)
                state[k] = (
                    PeptideInput.from_dict(decoded_pi)
                    if isinstance(decoded_pi, dict)
                    else decoded_pi
                )
            elif v is None or type(v) in _EXACT_PRIMITIVE_TYPES:
                state[k] = v
            else:
                state[k] = _decode_native_repr(v, self._registry, self._graph_registry)
        return Prediction(**state)

    def _decode_prediction_tree(self, node: Any) -> Any:
        """Fast-path recursive decoder for predictions/comparators resolving interned MeasurementContext."""
        if node is None or isinstance(node, (bool, float, int, str)):
            return node
        if isinstance(node, list):
            return [self._decode_prediction_tree(item) for item in node]
        if not isinstance(node, dict):
            return _decode_native_repr(node, self._registry, self._graph_registry)
        cls_meta = node.get(_CLASS_FIELD)
        if cls_meta == _PREDICTION_CLASS_META and _SERIALIZED_KEYS_FIELD not in node:
            return self._decode_prediction_dict(node)
        if cls_meta is None and _SERIALIZED_KEYS_FIELD not in node and "__module__" not in node and "__name__" not in node:
            return {k: self._decode_prediction_tree(v) for k, v in node.items()}
        if (
            cls_meta == {"__module__": "builtins", "__name__": "tuple"}
            and set(node) == {_CLASS_FIELD, _VALUE_FIELD}
            and isinstance(node.get(_VALUE_FIELD), list)
        ):
            return tuple(self._decode_prediction_tree(item) for item in node[_VALUE_FIELD])
        if (
            cls_meta == {"__module__": "vaxrank.candidate_epitope", "__name__": "Peptide"}
            and _SERIALIZED_KEYS_FIELD not in node
        ):
            from .candidate_epitope import Peptide

            p_state = {}
            for pk, pv in node.items():
                if pk == _CLASS_FIELD:
                    continue
                if pk == "predictions":
                    p_state[pk] = self._decode_prediction_tree(pv)
                elif pv is None or isinstance(pv, (bool, float, int, str)):
                    p_state[pk] = pv
                else:
                    p_state[pk] = _decode_native_repr(pv, self._registry, self._graph_registry)
            return Peptide.from_dict(p_state)
        return _decode_native_repr(node, self._registry, self._graph_registry)

    def _encode_self_reference_match(self, value: Any) -> dict[str, Any]:
        """Encode SelfReferenceMatch by interning its repeated ``sources`` tuple (#1390).

        Every WT peptide from the same protein shares an identical
        ``tuple[SelfReferenceSource, ...]`` while differing only in ``peptide``.
        Interning ``sources`` collapses hundreds of thousands of duplicate
        isoform dicts down to one entry per distinct protein isoform set.
        """
        val_type = type(value)
        field_defaults = dict(_dataclass_field_specs(val_type))
        state = value.to_dict()
        encoded: dict[str, Any] = {}
        for k, v in state.items():
            if _is_dataclass_default(v, field_defaults.get(k, _NO_DEFAULT)):
                continue
            if k == "sources" and v:
                encoded[k] = self._intern_value("self_reference_sources", tuple(v))
            else:
                encoded[k] = _serialize_native_value(
                    v, self._registry, self._graph_registry, compact=True
                )
        encoded[_CLASS_FIELD] = _SELF_REFERENCE_MATCH_CLASS_META
        return encoded

    def _decode_self_reference_source(self, raw: Any) -> Any:
        from .vaccine_antigen import SelfReferenceSource

        if (
            isinstance(raw, dict)
            and raw.get(_CLASS_FIELD) == _SELF_REFERENCE_SOURCE_CLASS_META
            and _SERIALIZED_KEYS_FIELD not in raw
        ):
            cache_key = tuple(
                (k, v)
                for k, v in raw.items()
                if k != _CLASS_FIELD and (v is None or type(v) in _EXACT_PRIMITIVE_TYPES)
            )
            if len(cache_key) == len(raw) - 1:
                cached = self._decoded_self_sources.get(cache_key)
                if cached is not None:
                    return cached
                obj = SelfReferenceSource(**dict(cache_key))
                self._decoded_self_sources[cache_key] = obj
                return obj
        return _decode_native_repr(raw, self._registry, self._graph_registry)

    def _decode_self_reference_match(self, node: dict[str, Any]) -> Any:
        from .vaccine_antigen import SelfReferenceMatch

        state: dict[str, Any] = {}
        for k, v in node.items():
            if k == _CLASS_FIELD:
                continue
            if k == "sources" and isinstance(v, dict) and self.marker in v:
                state[k] = self._resolve_ref(v)
            elif (
                k == "sources"
                and isinstance(v, dict)
                and v.get(_CLASS_FIELD) == {"__module__": "builtins", "__name__": "tuple"}
                and set(v) == {_CLASS_FIELD, _VALUE_FIELD}
                and isinstance(v.get(_VALUE_FIELD), list)
            ):
                state[k] = tuple(
                    self._decode_self_reference_source(item) for item in v[_VALUE_FIELD]
                )
            elif v is None or type(v) in _EXACT_PRIMITIVE_TYPES:
                state[k] = v
            else:
                state[k] = _decode_native_repr(v, self._registry, self._graph_registry)
        return SelfReferenceMatch(**state)

    def encode_epitope(self, epitope) -> dict[str, Any]:
        """Serialize one CandidateEpitope to a native dict with shared heavy fields interned."""
        val_type = type(epitope)
        field_defaults = dict(_dataclass_field_specs(val_type))
        state = epitope.to_dict()
        encoded: dict[str, Any] = {}
        for k, v in state.items():
            if _is_dataclass_default(v, field_defaults.get(k, _NO_DEFAULT)):
                continue
            if k in ("self_reference_match", "host_reference_match") and getattr(v, "sources", ()):
                encoded[k] = self._encode_self_reference_match(v)
            elif k in self.shared_fields:
                encoded[k] = self._intern_value(k, v)
            else:
                ser = _serialize_native_value(v, self._registry, self._graph_registry, compact=True)
                if k in ("predictions", "comparators"):
                    ser = self._intern_measurement_contexts(ser)
                encoded[k] = ser
        encoded[_CLASS_FIELD] = {"__module__": val_type.__module__, "__name__": val_type.__name__}
        return encoded

    def write_to_payload(self, payload: dict[str, Any]) -> None:
        if self.records:
            payload[self.table] = self.records
            payload[self.checksum_field] = canonical_json_sha256(self.records)

    def _resolve_ref(self, pointer: dict[str, Any]) -> Any:
        if set(pointer) != {self.marker}:
            raise ValueError("Malformed native shared epitope field reference")
        idx = pointer[self.marker]
        if type(idx) is not int or not 0 <= idx < len(self.records):
            raise ValueError("Missing or invalid native shared epitope field reference")
        if idx in self._decoded:
            return self._decoded[idx]
        raw = self.records[idx]
        if isinstance(raw, dict) and self.marker in raw:
            raise ValueError("Nested native shared epitope field reference")
        if (
            isinstance(raw, dict)
            and raw.get(_CLASS_FIELD) == _SELF_REFERENCE_MATCH_CLASS_META
            and _SERIALIZED_KEYS_FIELD not in raw
        ):
            decoded = self._decode_self_reference_match(raw)
        elif (
            isinstance(raw, dict)
            and raw.get(_CLASS_FIELD) == {"__module__": "builtins", "__name__": "tuple"}
            and set(raw) == {_CLASS_FIELD, _VALUE_FIELD}
            and isinstance(raw.get(_VALUE_FIELD), list)
            and raw[_VALUE_FIELD]
            and isinstance(raw[_VALUE_FIELD][0], dict)
            and raw[_VALUE_FIELD][0].get(_CLASS_FIELD) == _SELF_REFERENCE_SOURCE_CLASS_META
        ):
            decoded = tuple(self._decode_self_reference_source(item) for item in raw[_VALUE_FIELD])
        else:
            decoded = _decode_native_repr(raw, self._registry, self._graph_registry)
        self._decoded[idx] = decoded
        return decoded

    def decode_epitope(self, node: dict[str, Any], expected_type):
        """Decode one native CandidateEpitope dict, reusing decoded immutable shared fields."""
        if not isinstance(node, dict):
            raise TypeError("Expected a native epitope object")
        class_metadata = node.get(_CLASS_FIELD)
        class_object = (
            _class_from_metadata(class_metadata, self._registry)
            if class_metadata is not None else None
        )
        expected_types = expected_type if isinstance(expected_type, tuple) else (expected_type,)
        if class_object is None or class_object not in expected_types:
            raise ValueError(
                "Native payload decoded to %s, expected %s"
                % (
                    class_object.__name__ if class_object is not None else "dict",
                    " or ".join(t.__name__ for t in expected_types),
                )
            )
        if _SERIALIZED_KEYS_FIELD in node:
            # Delegate unusual non-string-key dicts to full decoder after resolving refs.
            expanded = {
                k: (
                    self.records[v[self.marker]]
                    if isinstance(v, dict) and self.marker in v and set(v) == {self.marker}
                    and type(v[self.marker]) is int and 0 <= v[self.marker] < len(self.records)
                    else v
                )
                for k, v in node.items()
            }
            return from_native_repr(expanded, expected_type)
        state = {}
        for key, item in node.items():
            if key == _CLASS_FIELD:
                continue
            if key.startswith(_SERIALIZED_KEY_PREFIX):
                raise ValueError("Invalid native serialized dictionary key reference %r" % key)
            if isinstance(item, dict) and self.marker in item:
                state[key] = self._resolve_ref(item)
            elif (
                key in ("self_reference_match", "host_reference_match")
                and isinstance(item, dict)
                and item.get(_CLASS_FIELD) == _SELF_REFERENCE_MATCH_CLASS_META
                and _SERIALIZED_KEYS_FIELD not in item
            ):
                state[key] = self._decode_self_reference_match(item)
            elif key in ("predictions", "comparators"):
                state[key] = self._decode_prediction_tree(item)
            elif item is None or isinstance(item, (bool, float, int, str)):
                state[key] = item
            else:
                state[key] = _decode_native_repr(item, self._registry, self._graph_registry)
        if hasattr(class_object, "from_dict"):
            return class_object.from_dict(state)
        return class_object(**state)
