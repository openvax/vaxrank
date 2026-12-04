"""Native replay across Varcode's effect-class and germline module splits."""

from dataclasses import replace
from pathlib import Path

from varcode import Unresolved, effect_serialization_classes
from varcode.germline_phasing import PhasePartition
from varcode.effects import Substitution, TranslocationToUnannotatedContig

from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.native_serialization import _varcode_graph_classes, from_native_json, to_native_json


# Written with Varcode 13.1.0, before effect classes and phase records moved.
# fragment: Vaxrank 3.90.1, from_variant_dna(..., 25, effects=[fast_effect]).
# limit: HypothesisLimit(variant, transcript, 1, phase, fast_effect).to_json().
ARCHIVES = Path(__file__).parent / "data" / "native-archives"


def test_reviewed_graph_types_retain_varcode_archive_names():
    native = _varcode_graph_classes()
    registry = effect_serialization_classes()
    for name, cls in (("Substitution", Substitution),
                      ("TranslocationToUnannotatedContig", TranslocationToUnannotatedContig),
                      ("HypothesisLimit", Unresolved)):
        key = ("varcode.effects.effect_classes", name)
        assert native[key] is registry[key] is cls
    assert TranslocationToUnannotatedContig in native.values()
    assert native[("varcode.germline", "PhasePartition")] is registry[("varcode.germline", "PhasePartition")] is PhasePartition
    assert ("varcode.germline", "GermlineContext") in registry
    assert ("varcode.germline", "GermlineContext") not in native


def test_read_old_fragment_and_replay_phase_limit():
    fragment = from_native_json((ARCHIVES / "fragment-varcode-13.1.json").read_text(),
                                MutantProteinFragment)
    assert type(fragment.annotated_effect) is Substitution
    assert fragment.annotated_effect.short_description == "p.L159M"

    limit = from_native_json((ARCHIVES / "limit-varcode-13.1.json").read_text(), Unresolved)
    current = replace(fragment, annotated_effect=limit)
    replayed = from_native_json(to_native_json(current), MutantProteinFragment)
    effect = replayed.annotated_effect
    assert isinstance(effect, Unresolved)
    assert effect.mechanism == "hypothesis_limit"
    assert effect.reference_effect.short_description == fragment.annotated_effect.short_description
    # Releases before 13.4 expose the same evidence directly on the effect.
    if hasattr(effect, "details"):
        phase, cap = effect.details["phase"], effect.details["max_hypotheses"]
    else:
        phase, cap = effect.phase, effect.max_hypotheses
    assert isinstance(phase, PhasePartition)
    assert cap == 1
    assert [v.start for v in phase.unphased] == [117531101]
