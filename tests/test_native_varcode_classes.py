"""Native replay for canonical Varcode 14 effect and phase-partition archives."""

from dataclasses import replace
from pathlib import Path

from varcode import Unresolved, effect_serialization_classes
from varcode.germline_phasing import PhasePartition
from varcode.effects import Substitution, TranslocationToUnannotatedContig

from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.native_serialization import _varcode_graph_classes, from_native_json, to_native_json


# Written with Varcode 14 canonical module paths.
# fragment: MutantProteinFragment.from_variant_dna(..., 25, effects=[fast_effect]).
# limit: unresolved_hypothesis_limit(variant, transcript, 1, phase, fast_effect).
ARCHIVES = Path(__file__).parent / "data" / "native-archives"


def test_reviewed_graph_types_expose_canonical_varcode_archive_names():
    native = _varcode_graph_classes()
    registry = effect_serialization_classes()
    for cls in (Substitution, TranslocationToUnannotatedContig, Unresolved, PhasePartition):
        key = (cls.__module__, cls.__qualname__)
        assert native[key] is registry[key] is cls
    assert TranslocationToUnannotatedContig in native.values()
    assert ("varcode.germline", "GermlineContext") in registry
    assert ("varcode.germline", "GermlineContext") not in native


def test_read_fragment_and_replay_phase_limit():
    fragment = from_native_json((ARCHIVES / "fragment-varcode-14.json").read_text(),
                                MutantProteinFragment)
    assert type(fragment.annotated_effect) is Substitution
    assert fragment.annotated_effect.short_description == "p.L159M"

    limit = from_native_json((ARCHIVES / "limit-varcode-14.json").read_text(), Unresolved)
    current = replace(fragment, annotated_effect=limit)
    replayed = from_native_json(to_native_json(current), MutantProteinFragment)
    effect = replayed.annotated_effect
    assert isinstance(effect, Unresolved)
    assert effect.mechanism == "hypothesis_limit"
    assert effect.reference_effect.short_description == fragment.annotated_effect.short_description
    phase, cap = effect.details["phase"], effect.details["max_hypotheses"]
    assert isinstance(phase, PhasePartition)
    assert cap == 1
    assert [v.start for v in phase.unphased] == [117531101]
