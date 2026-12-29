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

"""Regression tests for PR 2: mRNA CDS validation, direct-run genome/cis-SV
handling, GENCODE _PAR_Y proteome resolution, custom Genome cache isolation,
and patient-background deletion boundary projection.

Issues covered: #1274, #1233, #1235, #1218, #1219, #1221.
"""

from __future__ import annotations

from dataclasses import replace
import sqlite3
from types import SimpleNamespace
from unittest.mock import MagicMock

from pyensembl import EnsemblRelease
import pytest
from varcode import StructuralVariant, Variant, VariantCollection

from vaxrank.direct_input import (
    recombine_variant_collections,
    resolve_variants_genome,
    run_direct_variants,
)
from vaxrank.identifiers import normalize_ensembl_gene_id
from vaxrank.mrna import (
    RNAConstructConfig,
    assemble_mrna_constructs,
    write_mrna_outputs,
)
from vaxrank.mrna_cds import (
    MRNACDSOptimizationPolicy,
    optimize_cds_dna,
    validate_cds_inputs,
)
from vaxrank.patient_background import _project_pair
from vaxrank.reference_proteome import (
    ReferenceProteome,
    clear_reference_proteome_caches,
    load_kmer_set_index,
    prebake_reference_proteome,
    read_annotated_protein_records,
    self_reference_matches,
    source_proteome_cache_dir,
)
from vaxrank.vaccine_antigen import (
    ATTESTATION_ADMITTED,
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    VaccineAntigen,
)
from tests.test_mrna import _variant_pair
from tests.test_reference_proteome import (
    _standard_release_with_local_sources,
    create_mock_transcript,
)


# ---------------------------------------------------------------------------
# #1274: mRNA CDS input validation & post-optimization translation integrity
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("bad_aa", ["MKXAL", "MK*AL", "MKBAL", "mkal", "MK AL"])
def test_validate_cds_inputs_and_optimize_cds_dna_reject_non_canonical_aa(bad_aa):
    with pytest.raises(ValueError, match="non-canonical"):
        validate_cds_inputs(bad_aa)
    with pytest.raises(ValueError, match="non-canonical"):
        optimize_cds_dna(bad_aa, species="h_sapiens")


def test_optimize_cds_dna_rejects_bad_frozen_segments_and_stop_codon():
    # Wrong amino-acid translation in blessed DNA (ATG -> M, not A)
    with pytest.raises(ValueError, match="translates to"):
        optimize_cds_dna(
            "MAAK",
            species="h_sapiens",
            frozen_segments=((1, 2, "ATG"),),
        )
    # Internal stop codon inside blessed DNA
    with pytest.raises(ValueError, match="translates to"):
        optimize_cds_dna(
            "MAAK",
            species="h_sapiens",
            frozen_segments=((1, 2, "TAA"),),
        )
    # Non-ACGT base inside blessed DNA
    with pytest.raises(ValueError, match="non-ACGT"):
        optimize_cds_dna(
            "MAAK",
            species="h_sapiens",
            frozen_segments=((1, 2, "GCN"),),
        )
    # Out-of-bounds window
    with pytest.raises(ValueError, match="out of bounds"):
        optimize_cds_dna(
            "MAAK",
            species="h_sapiens",
            frozen_segments=((2, 6, "GCCGCCGCCGCC"),),
        )
    # Overlapping frozen segments
    with pytest.raises(ValueError, match="must not overlap"):
        optimize_cds_dna(
            "MAAAAK",
            species="h_sapiens",
            frozen_segments=((1, 3, "GCCGCC"), (2, 4, "GCCGCC")),
        )
    # Non-stop stop_codon
    with pytest.raises(ValueError, match="stop_codon"):
        optimize_cds_dna("MAAK", species="h_sapiens", stop_codon="ATG")

    # Valid frozen segment with RNA U->T normalization succeeds and translates cleanly
    dna = optimize_cds_dna(
        "MAAK",
        species="h_sapiens",
        frozen_segments=((1, 2, "gcu"),),
        stop_codon="UAA",
    )
    assert dna[3:6] == "GCT"
    assert len(dna) == 12


def test_dnachisel_post_optimization_verifies_translation(monkeypatch):
    from vaxrank import mrna_cds

    class CorruptProblem:
        def __init__(self, sequence, constraints, objectives, logger=None):
            self.sequence = sequence

        def resolve_constraints(self):
            # Silently mutate a codon to a stop codon (TAA)
            self.sequence = "ATGTAA" + self.sequence[6:]

        def optimize(self):
            pass

    monkeypatch.setattr(mrna_cds, "DnaOptimizationProblem", CorruptProblem)
    with pytest.raises(RuntimeError, match="did not translate back"):
        optimize_cds_dna("MAAAAK", species="h_sapiens")


def test_lineardesign_post_optimization_verifies_frozen_segments(monkeypatch):
    from vaxrank import mrna_cds

    # LinearDesign segment succeeds on prefix/suffix, but verify final verification runs
    monkeypatch.setattr(
        mrna_cds,
        "_run_lineardesign_segment",
        lambda aa, policy: "ATG" * len(aa),  # wrong translation for non-M residues
    )
    policy = MRNACDSOptimizationPolicy(optimizer="lineardesign")
    with pytest.raises(RuntimeError, match="did not translate back"):
        optimize_cds_dna("MAAK", species="h_sapiens", policy=policy)


def test_write_mrna_outputs_validates_translation_even_without_placements(tmp_path):
    pairs = [_variant_pair("KLQGHSAPVL", gene_name="GENEA")]
    options = RNAConstructConfig(
        signal_peptide=None,
        include_mitd=False,
        utr_3p="HBB",
        poly_a_length=20,
        antigens_per_construct=1,
    )
    construct = assemble_mrna_constructs(pairs, options=options)[0]
    assert not construct.construct_placements

    # Mutate CDS to introduce an internal stop codon without touching construct_placements
    corrupted_cds = construct.cds_nt[:3] + "TAA" + construct.cds_nt[6:]
    utr_5p = construct.elements["utr_5p"]["nt"]
    utr_3p = construct.elements["utr_3p"]["nt"]
    corrupted_no_polya = utr_5p + corrupted_cds + utr_3p
    corrupted_full = corrupted_no_polya + construct.poly_a_nt
    corrupted = replace(
        construct,
        cds_nt=corrupted_cds,
        no_polya_nt=corrupted_no_polya,
        full_nt=corrupted_full,
        sequence=corrupted_full,
    )
    out_dir = tmp_path / "corrupted_mrna"
    with pytest.raises(ValueError, match="internal stop codon"):
        write_mrna_outputs([corrupted], str(out_dir))
    assert not out_dir.exists()


# ---------------------------------------------------------------------------
# #1233 & #1235: direct_input genome resolution & DNA-only cis-combined + SV
# ---------------------------------------------------------------------------


def test_resolve_variants_genome_extracts_from_variant_collection():
    mouse_genome = SimpleNamespace(
        species=SimpleNamespace(latin_name="mus_musculus", taxon_id=10090),
        reference_name="GRCm38",
    )
    v = SimpleNamespace(genome=mouse_genome)
    # Real VariantCollection has no .genome attribute (getattr returns None)
    vc = SimpleNamespace(__iter__=lambda self: iter([v]))
    assert getattr(vc, "genome", None) is None
    assert resolve_variants_genome([v]) is mouse_genome
    assert resolve_variants_genome([], references=[mouse_genome]) is mouse_genome
    assert resolve_variants_genome([], fallback_genome=mouse_genome) is mouse_genome
    assert resolve_variants_genome([]) is None


def test_direct_input_passes_resolved_genome_and_preserves_cis_mnv_with_sv(monkeypatch):
    from vaxrank import direct_input as di
    from vaxrank.epitope_config import EpitopeConfig
    from vaxrank.vaccine_config import VaccineConfig

    fake_genome = EnsemblRelease(release=102, species="mouse")
    snv1 = Variant("1", 100, "A", "T", fake_genome)
    snv2 = Variant("1", 101, "C", "G", fake_genome)
    mnv = Variant("1", 100, "AC", "TG", fake_genome)
    sv = StructuralVariant(
        "1",
        500,
        "DEL",
        end=900,
        genome=fake_genome,
    )
    initial_vc = VariantCollection(
        [snv1, snv2, sv],
        sources=["sample.vcf"],
        source_to_metadata_dict={"sample.vcf": {sv: {"INFO": "SV"}}},
        declared_samples=("TUMOR",),
    )
    combined_small_vc = VariantCollection(
        [mnv],
        sources=["sample.vcf"],
        source_to_metadata_dict={"sample.vcf": {mnv: {"INFO": "MNV"}}},
        declared_samples=("TUMOR",),
    )

    recombined = recombine_variant_collections(
        combined_small_vc,
        VariantCollection([sv], sources=["sample.vcf"], source_to_metadata_dict={"sample.vcf": {sv: {"INFO": "SV"}}}),
        base_collection=initial_vc,
    )
    assert list(recombined) == [mnv, sv]
    assert mnv in recombined.source_to_metadata_dict["sample.vcf"]
    assert sv in recombined.source_to_metadata_dict["sample.vcf"]
    assert tuple(recombined.declared_samples) == ("TUMOR",)

    observed = {}

    def fake_validate_candidate_models(predictor, *, host_taxon_id=None):
        observed["host_taxon_id"] = host_taxon_id

    def fake_attach_nc_orfs(
        epitope_dataset, isovar_results, *, args, predictor, genome, **kwargs
    ):
        observed["nc_orf_genome"] = genome

    def fake_dna_only_isovar(variants, **kwargs):
        observed["dna_only_variants"] = list(variants)
        return []

    class FakeVaxrankResults:
        isovar_results = []
        variant_counts = {}
        ranked_variants_with_vaccine_peptides = []

    monkeypatch.setattr("vaxrank.epitope_logic.validate_candidate_models", fake_validate_candidate_models)
    monkeypatch.setattr(di, "attach_direct_nc_orf_candidates", fake_attach_nc_orfs)
    monkeypatch.setattr(di, "dna_only_isovar_results", fake_dna_only_isovar)
    monkeypatch.setattr(
        "vaxrank.prediction_policy.configured_prediction_models",
        lambda args, alleles, state=None: [SimpleNamespace(alleles=alleles)],
    )
    monkeypatch.setattr("vaxrank.selection_policy.write_run_policy", lambda *a, **kw: None)
    monkeypatch.setattr(
        "vaxrank.input_coverage.record_direct_coverage", lambda *a, **kw: None
    )

    args = SimpleNamespace(
        vcf=["sample.vcf"],
        bam=None,
        combine_cis_snvs=True,
        vaccine_types=["peptide"],
        config=None,
        mhc_alleles=["H2-Kb"],
        reference_fallback="always",
        protein_sequence_length=None,
        protein_context_peptide_length=None,
        protein_sequence_preference=None,
        min_protein_sequence_support_fraction=None,
        min_variant_sequence_coverage=None,
        fallback_min_alt_reads=None,
        min_flank_aa=None,
        output_epitopes=None,
        output_antigens=None,
        output_ascii_report=None,
        output_html_report=None,
        output_pdf_report=None,
    )
    fake_dataset = SimpleNamespace(provenance=[], selection={}, epitopes=[])

    run_direct_variants(
        args,
        epitope_dataset=fake_dataset,
        epitope_config_override=EpitopeConfig(),
        loaded_variants=initial_vc,
        hooks={
            "resolve_config": lambda _args: {},
            "resolve_epitope_config": lambda _args, merged_config=None: EpitopeConfig(),
            "resolve_vaccine_config": lambda _args, merged_config=None: VaccineConfig(),
            "filter_unannotatable_variants": lambda vc: vc,
            "maybe_combine_cis_snvs": lambda small, _args: combined_small_vc,
            "mhc_alleles_from_args": lambda _args: ["H2-Kb"],
            "germline_variants_from_args": lambda _args, _nominated: None,
            "filter_threshold_dict_from_args": lambda _args: {},
            "run_vaxrank": lambda **kw: FakeVaxrankResults(),
            "extract_dna_vaf_by_variant": lambda *a, **kw: {},
            "VariantCollection": VariantCollection,
        },
    )

    assert observed["host_taxon_id"] == 10090
    assert observed["nc_orf_genome"] is fake_genome
    assert observed["dna_only_variants"] == [mnv, sv]


# ---------------------------------------------------------------------------
# #1218: GENCODE _PAR_Y preservation in gene IDs and SQLite proteome fast path
# ---------------------------------------------------------------------------


def test_normalize_ensembl_gene_id_preserves_par_y_suffix():
    assert normalize_ensembl_gene_id("ENSG00000169093.15_PAR_Y") == "ENSG00000169093_PAR_Y"
    assert normalize_ensembl_gene_id(" ENSG00000169093.15_PAR_Y ") == "ENSG00000169093_PAR_Y"
    assert normalize_ensembl_gene_id("ENSG00000169093.15") == "ENSG00000169093"
    assert normalize_ensembl_gene_id("ENSG00000169093_PAR_Y") == "ENSG00000169093_PAR_Y"
    assert normalize_ensembl_gene_id("ENSG_SAFE.4") == "ENSG_SAFE"
    assert normalize_ensembl_gene_id("ENSG_SAFE.4_PAR_Y") == "ENSG_SAFE_PAR_Y"
    assert (
        normalize_ensembl_gene_id("ENSG00000169093.15_PAR_Y")
        != normalize_ensembl_gene_id("ENSG00000169093.15")
    )


def _attach_par_y_sqlite_db(genome: EnsemblRelease, *, bare_fasta: bool = False) -> None:
    """Attach an in-memory SQLite annotation DB with both X and _PAR_Y entries."""
    conn = sqlite3.connect(":memory:")
    conn.execute("CREATE TABLE gene (gene_id TEXT, gene_name TEXT)")
    conn.execute(
        "CREATE TABLE transcript (transcript_id TEXT, gene_id TEXT, transcript_biotype TEXT)"
    )
    conn.execute("CREATE TABLE CDS (transcript_id TEXT, protein_id TEXT, protein_version INT)")
    conn.executemany(
        "INSERT INTO gene VALUES (?, ?)",
        [
            ("ENSG00000169093.15", "ASMT"),
            ("ENSG00000169093.15_PAR_Y", "ASMT"),
        ],
    )
    conn.executemany(
        "INSERT INTO transcript VALUES (?, ?, ?)",
        [
            ("ENST00000381185.8", "ENSG00000169093.15", "protein_coding"),
            ("ENST00000381185.8_PAR_Y", "ENSG00000169093.15_PAR_Y", "protein_coding"),
        ],
    )
    if bare_fasta:
        # GTF has versioned IDs (GENCODE style), FASTA has bare IDs (still _PAR_Y suffixed)
        conn.executemany(
            "INSERT INTO CDS VALUES (?, ?, ?)",
            [
                ("ENST00000381185.8", "ENSP00000370577.4", None),
                ("ENST00000381185.8_PAR_Y", "ENSP00000370577.4_PAR_Y", None),
            ],
        )
        fasta_dict = {
            "ENSP00000370577": "ACDEFGHIKLMN",
            "ENSP00000370577_PAR_Y": "PQRSTVWYACDE",
        }
    else:
        # GTF has bare protein_id + integer protein_version, FASTA has versioned GENCODE IDs
        conn.executemany(
            "INSERT INTO CDS VALUES (?, ?, ?)",
            [
                ("ENST00000381185.8", "ENSP00000370577", 4),
                ("ENST00000381185.8_PAR_Y", "ENSP00000370577_PAR_Y", 4),
            ],
        )
        fasta_dict = {
            "ENSP00000370577.4": "ACDEFGHIKLMN",
            "ENSP00000370577.4_PAR_Y": "PQRSTVWYACDE",
        }

    class FakeDB:
        def __init__(self, connection):
            self.connection = connection

        def column_exists(self, table, column):
            rows = self.connection.execute(f'PRAGMA table_info("{table}")').fetchall()
            return any(r[1] == column for r in rows)

    genome._db = FakeDB(conn)
    genome._protein_sequences = SimpleNamespace(
        fasta_dictionary=fasta_dict,
        _stripped_index={},
    )


@pytest.mark.parametrize("bare_fasta", [False, True])
def test_sqlite_fast_path_preserves_gencode_par_y_proteins(tmp_path, monkeypatch, bare_fasta):
    monkeypatch.setenv("VAXRANK_REF_PEPTIDES_DIR", str(tmp_path / "cache"))
    clear_reference_proteome_caches()
    genome, _ = _standard_release_with_local_sources(tmp_path / f"ref_{bare_fasta}")
    _attach_par_y_sqlite_db(genome, bare_fasta=bare_fasta)

    records = read_annotated_protein_records(genome)
    by_tid = {rec[0]: rec for rec in records}
    assert by_tid["ENST00000381185.8"][5] == "ACDEFGHIKLMN"
    assert by_tid["ENST00000381185.8_PAR_Y"][5] == "PQRSTVWYACDE"

    # Excluding X gene ENSG00000169093 must NOT exclude _PAR_Y gene ENSG00000169093_PAR_Y
    antigen = VaccineAntigen(
        kind="cta",
        amino_acids="PQRSTVWYACDE",
        targetable_mask=TargetableMask((AminoAcidInterval(0, 12),)),
        self_reference_excluded_gene_ids=("ENSG00000169093",),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="test",
            evidence_source="offline fixture",
        ),
    )
    matches = self_reference_matches(["ACDEFGHI", "PQRSTVWY"], antigen, genome)
    assert matches["ACDEFGHI"].occurs is False
    assert matches["PQRSTVWY"].occurs is True
    assert matches["PQRSTVWY"].sources[0].gene_id == "ENSG00000169093_PAR_Y"


# ---------------------------------------------------------------------------
# #1219: Custom Genome subclass / patched Genome cache isolation
# ---------------------------------------------------------------------------


def test_custom_genome_subclasses_never_poison_real_or_sibling_caches(tmp_path, monkeypatch):
    monkeypatch.setenv("VAXRANK_REF_PEPTIDES_DIR", str(tmp_path / "cache"))
    clear_reference_proteome_caches()

    real_genome, files = _standard_release_with_local_sources(tmp_path / "shared_ref")
    _attach_par_y_sqlite_db(real_genome, bare_fasta=False)

    class SubsetGenomeA(EnsemblRelease):
        def transcripts(self, *args, **kwargs):
            return [create_mock_transcript("TA", "VVVVVVVVVV", gene_id="ENSG00000000001")]

    class SubsetGenomeB(EnsemblRelease):
        def transcripts(self, *args, **kwargs):
            return [create_mock_transcript("TB", "WWWWWWWWWW", gene_id="ENSG00000000002")]

    def _make_subclass(cls):
        obj = cls(release=real_genome.release)
        obj.required_local_files = MagicMock(return_value=[str(p) for p in files])
        return obj

    sub_a = _make_subclass(SubsetGenomeA)
    sub_b = _make_subclass(SubsetGenomeB)
    patched = _make_subclass(EnsemblRelease)
    patched.transcripts = MagicMock(
        return_value=[create_mock_transcript("TP", "YYYYYYYYYY", gene_id="ENSG00000000003")]
    )

    antigen = VaccineAntigen(
        kind="mutation",
        amino_acids="ACDEFGHIKLMN",
        targetable_mask=TargetableMask((AminoAcidInterval(0, 12),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="test",
            evidence_source="offline fixture",
        ),
    )

    # Run custom subclasses and patched instance FIRST (worst case for poisoning)
    assert source_proteome_cache_dir(sub_a) is None
    assert source_proteome_cache_dir(patched) is None
    with pytest.raises(ValueError, match="unmodified"):
        prebake_reference_proteome(sub_a, include_cta=False)

    m_a = self_reference_matches(["VVVVVVVV", "WWWWWWWW", "ACDEFGHI"], antigen, sub_a)
    assert m_a["VVVVVVVV"].occurs is True
    assert m_a["WWWWWWWW"].occurs is False
    assert m_a["ACDEFGHI"].occurs is False

    m_b = self_reference_matches(["VVVVVVVV", "WWWWWWWW", "ACDEFGHI"], antigen, sub_b)
    assert m_b["VVVVVVVV"].occurs is False
    assert m_b["WWWWWWWW"].occurs is True
    assert m_b["ACDEFGHI"].occurs is False

    m_p = self_reference_matches(["YYYYYYYY", "ACDEFGHI"], antigen, patched)
    assert m_p["YYYYYYYY"].occurs is True
    assert m_p["ACDEFGHI"].occurs is False

    # Now run the real unmodified genome: must NOT see poisoned sub_a/sub_b/patched proteins
    m_real = self_reference_matches(
        ["VVVVVVVV", "WWWWWWWW", "YYYYYYYY", "ACDEFGHI"], antigen, real_genome
    )
    assert m_real["VVVVVVVV"].occurs is False
    assert m_real["WWWWWWWW"].occurs is False
    assert m_real["YYYYYYYY"].occurs is False
    assert m_real["ACDEFGHI"].occurs is True

    # And after real_genome populated global + disk caches, sub_a/sub_b must still see their own!
    rp_real = ReferenceProteome.from_genome(real_genome, min_kmer_length=8, max_kmer_length=8)
    rp_a = ReferenceProteome.from_genome(sub_a, min_kmer_length=8, max_kmer_length=8)
    rp_b = ReferenceProteome.from_genome(sub_b, min_kmer_length=8, max_kmer_length=8)
    assert rp_real.contains("ACDEFGHI") and not rp_real.contains("VVVVVVVV")
    assert rp_a.contains("VVVVVVVV") and not rp_a.contains("ACDEFGHI")
    assert rp_b.contains("WWWWWWWW") and not rp_b.contains("VVVVVVVV")

    # load_kmer_set_index must also stay isolated
    ks_a = load_kmer_set_index(sub_a, 8, 8)
    ks_real = load_kmer_set_index(real_genome, 8, 8)
    assert "VVVVVVVV" in ks_a and "ACDEFGHI" not in ks_a
    assert "ACDEFGHI" in ks_real and "VVVVVVVV" not in ks_real


# ---------------------------------------------------------------------------
# #1221: Patient-background zero-width deletion boundary projection
# ---------------------------------------------------------------------------


def test_project_pair_zero_width_deletion_boundaries():
    # Baseline protein: M A C D (codons ATG GCC TGC GAT, 12 nt)
    # Mutant deletes codon 1 (GCC, 'A') -> mutant protein M C D (ATG TGC GAT, 9 nt)
    # Removed edit at mutant cDNA offset [3, 3) restores reference_bases='GCC'
    pair = {
        "pair_id": "pair_del",
        "translation_id": "tx_1",
        "transcript_id": "ENST000001",
        "reason": None,
        "mutant": {"coding_interval": [0, 9]},
        "baseline": {"coding_interval": [0, 12], "protein_sequence": "MACD"},
        "removed_edits": [{"observed_interval": [3, 3], "reference_bases": "GCC"}],
    }

    # Peptide immediately BEFORE the deletion: mutant [0, 1) -> 'M', baseline [0, 1) -> 'M'
    before = _project_pair(pair, 0, 1)
    assert before["state"] == "available"
    assert before["sequence"] == "M"
    assert before["baseline_protein_interval"] == [0, 1]
    assert before["same_length"] is True
    assert before["position_aligned"] is True

    # Peptide immediately AFTER the deletion: mutant [1, 3) -> 'CD', baseline [2, 4) -> 'CD'
    after = _project_pair(pair, 1, 3)
    assert after["state"] == "available"
    assert after["sequence"] == "CD"
    assert after["baseline_protein_interval"] == [2, 4]
    assert after["same_length"] is True
    assert after["position_aligned"] is True

    # Peptide SPANNING the deletion: mutant [0, 2) -> 'MC', baseline [0, 3) -> 'MAC'
    spanning = _project_pair(pair, 0, 2)
    assert spanning["state"] == "available"
    assert spanning["sequence"] == "MAC"
    assert spanning["baseline_protein_interval"] == [0, 3]
    assert spanning["same_length"] is False
    assert spanning["position_aligned"] is False
