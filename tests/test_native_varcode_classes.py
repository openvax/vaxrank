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


def _three_exon_genome(tmp_path):
    """Build a tiny self-contained 3-exon coding genome for SV serialization tests."""
    from pyensembl import Genome

    exons = [
        (1, "e1", 1001, 1030),
        (2, "e2", 2001, 2030),
        (3, "e3", 3001, 3033),
    ]
    base_attrs = (
        'gene_id "g1"; gene_name "SVGENE"; transcript_id "t1"; transcript_name "T1"; '
        'protein_id "p1"; gene_biotype "protein_coding"; transcript_biotype "protein_coding";'
    )
    lines = [
        f'1\ttest\tgene\t1001\t3033\t.\t+\t.\t{base_attrs}\n',
        f'1\ttest\ttranscript\t1001\t3033\t.\t+\t.\t{base_attrs}\n',
    ]
    for num, exon_id, start, end in exons:
        attrs = f'{base_attrs} exon_number "{num}"; exon_id "{exon_id}";'
        lines.append(f'1\ttest\texon\t{start}\t{end}\t.\t+\t.\t{attrs}\n')
        cds_end = end - 3 if num == 3 else end
        lines.append(f'1\ttest\tCDS\t{start}\t{cds_end}\t.\t+\t0\t{attrs}\n')
    lines.append(f'1\ttest\tstart_codon\t1001\t1003\t.\t+\t0\t{base_attrs}\n')
    lines.append(f'1\ttest\tstop_codon\t3031\t3033\t.\t+\t0\t{base_attrs}\n')
    gtf = tmp_path / "sv_ref.gtf"
    gtf.write_text("".join(lines))
    cdna_seq = "ATG" + "GCT" * 9 + "AAA" * 10 + "GGC" * 10 + "TAA"
    protein_seq = "M" + "A" * 9 + "K" * 10 + "G" * 10
    cdna = tmp_path / "sv_cdna.fa"
    protein = tmp_path / "sv_protein.fa"
    cdna.write_text(f">t1\n{cdna_seq}\n")
    protein.write_text(f">p1 transcript:t1\n{protein_seq}\n")
    genome = Genome(
        reference_name="sv-test-ref",
        annotation_name="test",
        annotation_version=1,
        gtf_path_or_url=str(gtf),
        transcript_fasta_paths_or_urls=[str(cdna)],
        protein_fasta_paths_or_urls=[str(protein)],
        cache_directory_path=str(tmp_path / "sv_cache"),
    )
    genome.index()
    return genome


def test_structural_variant_effect_with_exons_and_breakends_roundtrip(tmp_path):
    """SV effects containing pyensembl.Exon, Breakend, and frozenset serialize cleanly."""
    import json
    import pytest
    from varcode import StructuralVariant
    from varcode.effects import Inversion, StructuralVariantEffect
    from varcode.structural_variant import Breakend

    from vaxrank.epitope_dataset import EpitopeDataset
    from vaxrank.input_scope import InputProvenance, InputScope
    from .test_core_logic_config import _make_epitope

    genome = _three_exon_genome(tmp_path)
    sv = StructuralVariant(
        contig="1", start=1500, end=2500, sv_type="INV", genome=genome,
    )
    sv_effects = [e for e in sv.effects() if isinstance(e, StructuralVariantEffect)]
    assert sv_effects, "Expected a StructuralVariantEffect spanning internal coding exon"
    effect = sv_effects[0]
    assert type(effect) is Inversion

    payload = to_native_json(effect)
    assert "pyensembl.exon" in payload
    # The native format validates the exact root class, including SV subtypes.
    with pytest.raises(ValueError, match="decoded to Inversion, expected StructuralVariantEffect"):
        from_native_json(payload, StructuralVariantEffect)
    replayed_effect = from_native_json(payload, Inversion)
    assert type(replayed_effect) is Inversion
    assert replayed_effect.variant == sv

    # Fragment + EpitopeDataset.add_mutation + save/load round-trip (the CLI SV path)
    transcript = genome.transcript_by_id("t1")
    fragment = MutantProteinFragment(
        variant=sv,
        gene_name="SVGENE",
        amino_acids="MAAAAAAAAAKKKKKKKKKKGGGGGGGGGG",
        mutant_amino_acid_start_offset=10,
        mutant_amino_acid_end_offset=20,
        supporting_reference_transcripts=[transcript],
        n_overlapping_reads=0,
        n_alt_reads=0,
        n_ref_reads=0,
        n_alt_reads_supporting_protein_sequence=0,
        annotated_effect=effect,
    )
    replayed_frag = from_native_json(to_native_json(fragment), MutantProteinFragment)
    assert type(replayed_frag.annotated_effect) is Inversion

    prov = InputProvenance(
        input_id="vcf_bam:sv-test",
        source_format="vcf_bam",
        path="sv.vcf",
        content_sha256="0" * 64,
        scope=InputScope(patient_id="P1", reference_assembly="sv-test-ref", mhc_alleles=("HLA-A*02:01",)),
    )
    dataset = EpitopeDataset.from_predictions(())
    dataset.provenance = (prov,)
    ep = _make_epitope("AAAKKKKKK", ic50=50.0, source_sequence=fragment.amino_acids, offset=7)
    dataset.add_mutation(fragment, [ep])
    archive = tmp_path / "sv_dataset.tsv"
    dataset.save(archive)
    loaded = EpitopeDataset.load(archive)
    assert len(loaded.mutation_fragments) == 1
    loaded_frag = next(iter(loaded.mutation_fragments.values()))
    assert type(loaded_frag.annotated_effect) is Inversion

    # Breakend and frozenset also round-trip cleanly
    bnd = Breakend(contig="1", position=1500, keeps="left")
    assert from_native_json(to_native_json(bnd), Breakend) == bnd
    fs = frozenset(["a", "b"])
    assert from_native_json(to_native_json(fs), frozenset) == fs

    # Standalone graph node table still forbids unreviewed/arbitrary classes
    tampered = json.loads(payload)
    tampered["nodes"]["__value__"][0]["__value__"][0] = {
        "__module__": "varcode.germline",
        "__name__": "GermlineContext",
    }
    with pytest.raises(ValueError, match="not permitted"):
        from_native_json(json.dumps(tampered), Inversion)
