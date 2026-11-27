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

import hashlib
import json
from functools import lru_cache

from serializable import to_json


# Resolve ``serializable`` type metadata through a static schema so native
# files have a deterministic, constrained object graph. Adding a new non-
# primitive CandidateEpitope field fails loudly until its value type is
# reviewed and added here; the field can never silently disappear.

_CLASS_FIELD = "__class__"
_VALUE_FIELD = "__value__"
_SERIALIZED_KEYS_FIELD = "__serialized_keys__"
_SERIALIZED_KEY_PREFIX = _SERIALIZED_KEYS_FIELD + "element_"


@lru_cache(maxsize=1)
def _varcode_graph_classes():
    """Reviewed Varcode 11 graph records; never import a class named by input."""
    from varcode.effects import effect_classes
    from varcode import effect_hypotheses, mutant_transcript
    from varcode.effect_candidates import EffectCandidate
    from varcode.splice_outcomes import SpliceOutcomeSet
    from varcode.effects.structural_serialization import _EffectReference

    names = (
        "MutationEffect MultiOutcomeEffect TranscriptMutationEffect NonsilentCodingMutation "
        "Failure GermlineAlleleOverlap Unresolved IncompleteTranscript "
        "Intergenic Intragenic NoncodingTranscript Intronic ThreePrimeUTR FivePrimeUTR "
        "Silent Substitution Insertion Deletion ComplexSubstitution AlternateStartCodon "
        "IntronicSpliceSite ExonicSpliceSite StopLoss SpliceDonor SpliceAcceptor PrematureStop "
        "FrameShiftTruncation StartLoss FrameShift ExonLoss CrypticExonCandidate GeneFusion "
        "Inversion LargeDeletion LargeDuplication StructuralVariantEffect TranslocationToIntergenic "
        "SpliceMechanismEffect NormalSplicing ExonSkipping IntronRetention CrypticDonor "
        "CrypticAcceptor PhaseCandidateSet HaplotypeEffect"
    ).split()
    classes = [getattr(effect_classes, name) for name in names]
    # Varcode 11.9 adds TranslocationToUnannotatedContig (openvax/varcode#709);
    # Varcode 13.4 folds HypothesisLimit into Unresolved (openvax/varcode#784,
    # openvax/vaxrank#955). Keep both optional without failing on removal.
    for optional_name in ("TranslocationToUnannotatedContig", "HypothesisLimit"):
        cls = getattr(effect_classes, optional_name, None)
        if cls is not None:
            classes.append(cls)
    classes += [getattr(effect_hypotheses, name) for name in (
        "ClassifiedOutcome EffectHypothesis RealizedEffectCandidate RealizedTranscriptProduct "
        "SpliceOption SplicePlan SpliceSiteKey SpliceAxis").split()]
    classes += [getattr(mutant_transcript, name) for name in (
        "MutantTranscript ReferenceSegment TranscriptEdit").split()]
    assembled = getattr(
        mutant_transcript,
        "AssembledAllele",
        getattr(mutant_transcript, "_AssembledAllele", None),
    )
    if assembled is not None:
        classes.append(assembled)
    classes += [EffectCandidate, SpliceOutcomeSet, _EffectReference]
    registry = {(cls.__module__, cls.__name__): cls for cls in classes}
    # Preserve decoding of pre-13.4 native archives that recorded HypothesisLimit
    # even after varcode removes its PEP 562 compatibility alias.
    hypothesis_limit_cls = getattr(effect_classes, "HypothesisLimit", effect_classes.Unresolved)
    for legacy_module in (effect_classes.__name__, effect_classes.Unresolved.__module__):
        registry.setdefault((legacy_module, "HypothesisLimit"), hypothesis_limit_cls)
    return registry


def _native_serializable_classes():
    """Return the native class registry without creating an import cycle."""
    from mhctools.pred import Prediction
    from varcode import Variant, StructuralVariant
    from pyensembl import EnsemblRelease, Genome, Transcript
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
        CTAExpressionInput, CTAExpressionDecision, CTAExpressionResult, CTASequenceAssessment,
        CTATargetExclusionPolicy,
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
    from .construct_audit import ConstructAudit
    from .cleavage_profile import CleavageProfile, CleavageIntervalEvidence
    from .processing_prediction import ProcessingPrediction
    from .mrna import RNAConstruct
    from .peptide import PeptideConstruct
    from .safety_assessment import (
        ConstructBoundary,
        EmittedSafetyLigand,
        MHCRequest,
        SafetyPrediction,
        SafetyPredictionCoverage,
        WindowSafetyAssessment,
    )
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
            Variant, StructuralVariant, Genome, EnsemblRelease, Transcript, Species,
            AntigenOrigin, CodingReference, VariantOrigin, GenomicEndpoint, JunctionOrigin,
            MutantProteinFragment, ExternalRecord, ExternalPredictionKey)},
        **{(cls.__module__, cls.__name__): cls for cls in (
            CTAAdmissionAssessment, CTAAdmissionPolicy, CTAOverrideEvidence,
            CTAReferenceEvidence, CTAReferenceResolution, PatientTumorExpressionEvidence,
            CTAExpressionInput, CTAExpressionDecision, CTAExpressionResult, CTASequenceAssessment,
            CTATargetExclusionPolicy, SpeciesCTAAdmission, SpeciesCTAExpressionDecision,
            SpeciesCTAExpressionInput, SpeciesCTAExpressionResult,
            CTARestrictionAssessment, CTARestrictionEvidence, CTARestrictionFinding,
            CTARestrictionObservation, CTARestrictionOccurrence, CTARestrictionPolicy)},
        (CTAAnnotationReference.__module__, CTAAnnotationReference.__name__): CTAAnnotationReference,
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
        ("vaxrank.rna_support", "RNAFeatureEvidence"): RNAFeatureEvidence,
        ("vaxrank.normal_observations", "MatchedNormalObservation"): MatchedNormalObservation,
        ("vaxrank.construct_sequence", "ConstructEvidence"): ConstructEvidence,
        ("vaxrank.construct_sequence", "ConstructPlacement"): ConstructPlacement,
        ("vaxrank.construct_sequence", "ConstructSequenceEdit"): ConstructSequenceEdit,
        ("vaxrank.construct_sequence", "ConstructChemicalModification"): ConstructChemicalModification,
        ("vaxrank.construct_sequence", "ConstructSequence"): ConstructSequence,
        ("vaxrank.construct_audit", "ConstructAudit"): ConstructAudit,
        ("vaxrank.safety_assessment", "ConstructBoundary"): ConstructBoundary,
        ("vaxrank.safety_assessment", "EmittedSafetyLigand"): EmittedSafetyLigand,
        ("vaxrank.safety_assessment", "SafetyPrediction"): SafetyPrediction,
        ("vaxrank.safety_assessment", "MHCRequest"): MHCRequest,
        ("vaxrank.safety_assessment", "SafetyPredictionCoverage"): SafetyPredictionCoverage,
        ("vaxrank.safety_assessment", "WindowSafetyAssessment"): WindowSafetyAssessment,
    }


def _json_loads(payload):
    """Parse JSON while rejecting ambiguous duplicate object keys."""
    def unique_object(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError("Duplicate key in native serialized JSON: %r" % key)
            result[key] = value
        return result

    return json.loads(payload, object_pairs_hook=unique_object)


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


def _decode_native_repr(value, registry):
    """Decode one representation without importing input-selected objects."""
    if value is None or isinstance(value, (bool, float, int, str)):
        return value
    if isinstance(value, list):
        return [_decode_native_repr(item, registry) for item in value]
    if not isinstance(value, dict):
        raise TypeError("Invalid native serialized value %r" % (value,))

    # Varcode's graph node table names reviewed classes as inert values. Other
    # standalone metadata remains forbidden, including every function.
    if "__module__" in value or "__name__" in value:
        graph_registry = dict(_varcode_graph_classes())
        from varcode import Variant, StructuralVariant
        graph_registry.update({(cls.__module__, cls.__name__): cls
                               for cls in (Variant, StructuralVariant)})
        return _class_from_metadata(value, graph_registry)

    class_metadata = value.get(_CLASS_FIELD)
    class_object = (
        _class_from_metadata(class_metadata, registry)
        if class_metadata is not None else None
    )

    serialized_keys = value.get(_SERIALIZED_KEYS_FIELD, [])
    if not isinstance(serialized_keys, list):
        raise ValueError("Native serialized dictionary keys must be a list")
    decoded_keys = []
    for serialized_key in serialized_keys:
        if not isinstance(serialized_key, str):
            raise ValueError("A native serialized dictionary key must be JSON")
        decoded_keys.append(_decode_native_repr(
            _json_loads(serialized_key), registry))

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
        decoded_item = _decode_native_repr(item, registry)
        if key in state:
            raise ValueError("Duplicate decoded native dictionary key %r" % (key,))
        state[key] = decoded_item
    if len(used_key_indexes) != len(decoded_keys):
        raise ValueError("Unused native serialized dictionary key metadata")

    if class_object is None:
        return state
    if class_object in (set, tuple):
        if set(state) != {_VALUE_FIELD}:
            raise ValueError("Malformed native serialized collection")
        return class_object(state[_VALUE_FIELD])
    if _VALUE_FIELD in state:
        raise ValueError("Unexpected value wrapper for native serialized class")
    if class_metadata == {"__module__": "mhctools.cleavage", "__name__": "CleavageInput"}:
        if "source_sequence_name" in state and "source_id" in state:
            raise ValueError("Archived cleavage input has conflicting source names")
        if "source_id" in state:
            state["source_sequence_name"] = state.pop("source_id")
    if hasattr(class_object, "from_dict"):
        return class_object.from_dict(state)
    state = _migrate_state(class_object, state)
    return class_object(**state)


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


def _compact_genomic_positions(value):
    """Replace per-base ``genomic_positions`` arrays inside Varcode evidence dicts.

    ``RealizedTranscriptProduct.evidence['genomic_positions']`` carries one
    integer per cDNA nucleotide (up to ~220k ints for ``TTN`` across baseline
    and mutant), bloating native serialized ``annotated_effect`` payloads to
    multiple megabytes per variant even when ``exon_runs`` is already present
    (openvax/vaxrank#908, openvax/topiary#624). Replacing it with its count
    and SHA-256 preserves exact round-trip matching with
    ``MutantProteinFragment.dna_effect_selection``.
    """
    if isinstance(value, list):
        changed = False
        for item in value:
            if _compact_genomic_positions(item):
                changed = True
        return changed
    if not isinstance(value, dict):
        return False
    changed = False
    if "genomic_positions" in value and "exon_runs" in value:
        raw = value["genomic_positions"]
        seq = None
        if isinstance(raw, list):
            seq = raw
        elif (
            isinstance(raw, dict)
            and raw.get(_CLASS_FIELD) == {"__module__": "builtins", "__name__": "tuple"}
            and isinstance(raw.get(_VALUE_FIELD), list)
        ):
            seq = raw[_VALUE_FIELD]
        if seq is not None:
            encoded = json.dumps(seq, separators=(",", ":")).encode("ascii")
            value.pop("genomic_positions")
            value["genomic_positions_count"] = len(seq)
            value["genomic_positions_sha256"] = hashlib.sha256(encoded).hexdigest()
            changed = True
    for item in value.values():
        if _compact_genomic_positions(item):
            changed = True
    return changed


def to_native_json(value):
    """Encode one native object after validating its complete class graph."""
    payload = to_json(value)
    parsed = _json_loads(payload)
    if '"genomic_positions"' in payload and _compact_genomic_positions(parsed):
        payload = json.dumps(parsed, allow_nan=False)
    restored = _decode_native_repr(
        parsed, _native_serializable_classes())
    if type(restored) is not type(value):
        raise ValueError(
            "Native payload decoded to %s, expected %s"
            % (type(restored).__name__, type(value).__name__)
        )
    return payload


def from_native_json(payload, expected_type):
    """Decode one allowlisted native object and enforce its root type."""
    value = _decode_native_repr(
        _json_loads(payload), _native_serializable_classes())
    expected_types = expected_type if isinstance(expected_type, tuple) else (expected_type,)
    if type(value) not in expected_types:
        raise ValueError(
            "Native payload decoded to %s, expected %s"
            % (type(value).__name__, " or ".join(t.__name__ for t in expected_types))
        )
    return value
