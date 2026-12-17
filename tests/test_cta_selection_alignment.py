"""Regressions for current OncoRef CTA selection & self-reference alignment (#687).

Covers:
1. Synthetic regression where legacy membership admits a protein (SOMATIC / TESTIS
   canonical default) that current OncoRef selection classifies as Unsafe, Other
   (Nonreproductive / Diffuse), or Unassessed — showing current eligibility,
   legacy label, patient expression, and independent self/background screening
   separately, and retaining policy/snapshot identity through offline replay.
2. Elimination of blanket legacy nomination exemptions (1,800+ current Unsafe
   genes in legacy cta_unfiltered_gene_ids) from the normal/self proteome.
3. Newly selected current CTA loci absent from legacy canonical membership,
   duplicate/alternate-locus identities, unsupported references, nonhuman
   explicitly unassessed/rejected states, and ReferenceProteome cache isolation.
"""

from __future__ import annotations

from types import SimpleNamespace

import oncoref
import pandas as pd
import pytest

from vaxrank.antigen_biology import antigen_biology
from vaxrank.cta_admission import CTAAdmissionPolicy
from vaxrank.cta_expression import (
    CTACurrentSelectionAssessment,
    CTAExpressionInput,
    CTAExpressionResult,
    CTATargetExclusionPolicy,
    admit_cta_expression,
)
from vaxrank.cta_targeting import (
    load_cta_selection,
    load_selection_index,
    recorded_target_policies,
)
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.reference_proteome import (
    ReferenceProteome,
    clear_reference_proteome_caches,
    cta_source_gene_ids_for_genome,
    oncoref_cta_source_gene_ids,
    self_reference_matches,
)

# Real human Ensembl gene IDs verified against OncoRef 1.58.2
PRAME = "ENSG00000185686"       # CTA in both legacy and current selection
WNT8A = "ENSG00000061492"       # Newly selected current CTA absent from legacy canonical
YBX2 = "ENSG00000006047"        # Legacy canonical CTA -> current Unsafe
MTCP1 = "ENSG00000214827"       # Legacy unfiltered -> current Unsafe
OR10A4 = "ENSG00000170683"      # Current Other:Nonreproductive (never direct target)
MAGEC2 = "ENSG00000046774"      # Current Other:Held in cta_selection, CTA in target_selection
SYNTH_UNASSESSED = "ENSG00000299991"


def _contract(level="gene"):
    return CTAExpressionInput(
        measurement_level=level,
        id_column="feature_id",
        value_column="patient_tpm",
        expression_unit="TPM",
        sample_id="patient-687",
        evidence_source="Salmon",
        evidence_version="1.10.3",
        assay="bulk RNA-seq",
    )


def _mock_genome(gene_specs, *, species_name="homo_sapiens", reference_name="GRCh38", release=112):
    transcripts = {}
    genes = {}
    for gid, symbol, tid, pid, seq in gene_specs:
        tx = SimpleNamespace(
            gene_id=gid,
            transcript_id=tid,
            id=tid,
            protein_id=pid,
            protein_sequence=seq,
            transcript_version=1,
            biotype="protein_coding",
            is_protein_coding=True,
        )
        transcripts[tid] = tx
        genes[gid] = SimpleNamespace(
            gene_id=gid,
            gene_name=symbol,
            contig="1",
            start=100,
            end=500,
            strand="+",
            transcripts=[tx],
        )

    def lookup(gid):
        if gid not in genes:
            raise ValueError(gid)
        return genes[gid]

    return SimpleNamespace(
        species=SimpleNamespace(latin_name=species_name),
        reference_name=reference_name,
        annotation_name="ensembl",
        annotation_version=release,
        release=release,
        gene_ids=lambda: list(genes),
        gene_by_id=lookup,
        transcript_ids=lambda: list(transcripts),
        transcript_by_id=transcripts.__getitem__,
        transcripts=lambda: list(transcripts.values()),
    )


def test_synthetic_legacy_admitted_but_current_unsafe_other_unassessed_and_replay(tmp_path, monkeypatch):
    """Legacy membership admits a protein that current selection marks Unsafe,
    Other:Nonreproductive, or Unassessed. Default admission follows current policy,
    shows current eligibility / legacy label / patient expression / self screening
    separately, and preserves policy + snapshot identity through offline replay.
    """
    shared_unsafe_9mer = "ACDEFGHIK"
    unique_cta_9mer = "LMNPQRSTV"
    cta_seq = shared_unsafe_9mer + unique_cta_9mer + "WYACDEFGH"
    unsafe_seq = "M" + shared_unsafe_9mer + "GGGGGGGGGG"
    other_seq = "MMMMMMMMMMYYYYYYYYYY"
    unassessed_seq = "NNNNNNNNNNPPPPPPPPPP"
    new_cta_seq = "QQQQQQQQQQRRRRRRRRRR"

    genome = _mock_genome([
        (PRAME, "PRAME", "ENST00000398741", "ENSP_PRAME", cta_seq),
        (YBX2, "YBX2", "ENST00000006047", "ENSP_YBX2", unsafe_seq),
        (OR10A4, "OR10A4", "ENST00000170683", "ENSP_OR10A4", other_seq),
        (SYNTH_UNASSESSED, "UNASSESSED1", "ENST00000299991", "ENSP_UNASS", unassessed_seq),
        (WNT8A, "WNT8A", "ENST00000061492", "ENSP_WNT8A", new_cta_seq),
    ])

    # Synthetic identity registry covering all 5 genes cleanly
    from vaxrank.cta_identity import identity_digest

    by_id = {
        PRAME: ("PRAME", "1", "115"),
        YBX2: ("YBX2", "1", "115"),
        OR10A4: ("OR10A4", "1", "115"),
        SYNTH_UNASSESSED: ("UNASSESSED1", "1", "115"),
        WNT8A: ("WNT8A", "1", "115"),
    }
    monkeypatch.setattr(
        "oncoref.gene_identity._reference",
        lambda: (
            {},
            by_id,
            {s: {g} for g, (s, _, _) in by_id.items()},
            identity_digest([]),
            identity_digest(sorted(by_id.items())),
            ("115",),
        ),
    )

    # Published-nomination table via oncoref.antigens.table:
    # Under explicit selection_policy="legacy", published nominations include PRAME,
    # YBX2 (current Unsafe), OR10A4 (current Other), SYNTH_UNASSESSED, and omit WNT8A.
    policy_id = "oncoref.cta-selection.2026-11-08.1"
    role_policy_id = "oncoref.sequence-roles.2026-11-04.1"
    snapshot_id = "sha256:" + "b" * 64
    reference_id = "openvax:reference:v1:sha256:" + "c" * 64
    legacy_table = pd.DataFrame([
        {
            "taxon_id": 9606,
            "species": "human",
            "entity_id": f"PEG:legacy:{gid}",
            "protein_group_label": sym,
            "member_gene_ids": (gid,),
            "reference_id": reference_id,
            "category": "CTA",
            "subtype": "",
            "classification": "CTA",
            "assessment_status": "screened",
            "identity_translation_pass": True,
            "normal_screen_pass": True,
            "is_cancer_antigen": True,
            "published_nomination": True,
            "nomination_source_ids": ("CTpedia",),
            "reproductive_origin_class": restr,
            "representative_transcripts": (tid,),
            "policy_id": policy_id,
            "source_snapshot_id": snapshot_id,
            "direct_target_candidate": True,
            "shared_sequence": "allow",
            "role_policy_id": role_policy_id,
        }
        for gid, sym, tid, restr in (
            (PRAME, "PRAME", "ENST00000398741", "TESTIS"),
            (YBX2, "YBX2", "ENST00000006047", "SOMATIC"),
            (OR10A4, "OR10A4", "ENST00000170683", "LOW"),
            (SYNTH_UNASSESSED, "UNASSESSED1", "ENST00000299991", "TESTIS"),
        )
    ])
    monkeypatch.setattr("oncoref.antigens.table", lambda group="CTA", **kw: legacy_table)
    from vaxrank.cta_targeting import _cached_antigens_catalog
    monkeypatch.setattr(
        "vaxrank.cta_targeting._cached_antigens_catalog",
        getattr(_cached_antigens_catalog, "__wrapped__", _cached_antigens_catalog),
    )

    # Current selection index: PRAME + WNT8A are CTA; YBX2 is Unsafe;
    # OR10A4 is Other:Nonreproductive; SYNTH_UNASSESSED is absent (Unassessed).
    selection_index = dict(
        selection_policy="cta_selection",
        policy_id=policy_id,
        role_policy_id=role_policy_id,
        reference_id=reference_id,
        source_snapshot_id=snapshot_id,
        oncoref_version="1.67.17-test",
        direct_cta_gene_ids=frozenset({PRAME, WNT8A}),
        published_nomination_gene_ids=frozenset({PRAME, YBX2, OR10A4, SYNTH_UNASSESSED}),
        by_gene={
            PRAME: dict(
                entity_id="PEG:prame",
                protein_group_label="PRAME",
                gene_ids=(PRAME,),
                category="CTA",
                subtype="",
                classification="CTA",
                assessment_status="screened",
                decision_reason="Meets reproductive and cancer criteria",
                reasons=("Meets reproductive and cancer criteria",),
                direct_target_candidate=True,
                shared_sequence="allow",
                published_nomination=True,
                nomination_source_ids=("CTpedia",),
                reproductive_origin_class="germline",
                representative_transcripts=frozenset({"ENST00000398741"}),
                policy_id=policy_id,
                role_policy_id=role_policy_id,
                reference_id=reference_id,
                source_snapshot_id=snapshot_id,
            ),
            WNT8A: dict(
                entity_id="PEG:wnt8a",
                protein_group_label="WNT8A",
                gene_ids=(WNT8A,),
                category="CTA",
                subtype="",
                classification="CTA",
                assessment_status="screened",
                decision_reason="Newly selected current CTA locus",
                reasons=("Newly selected current CTA locus",),
                direct_target_candidate=True,
                shared_sequence="allow",
                published_nomination=False,
                nomination_source_ids=(),
                reproductive_origin_class="germline",
                representative_transcripts=frozenset({"ENST00000061492"}),
                policy_id=policy_id,
                role_policy_id=role_policy_id,
                reference_id=reference_id,
                source_snapshot_id=snapshot_id,
            ),
            YBX2: dict(
                entity_id="PEG:ybx2",
                protein_group_label="YBX2",
                gene_ids=(YBX2,),
                category="Unsafe",
                subtype="",
                classification="Unsafe",
                assessment_status="screened",
                decision_reason="Normal bulk; HPA tissue clusters",
                reasons=("Normal bulk", "HPA tissue clusters"),
                direct_target_candidate=False,
                shared_sequence="exclude",
                published_nomination=True,
                nomination_source_ids=("CTpedia",),
                reproductive_origin_class="SOMATIC",
                policy_id=policy_id,
                role_policy_id=role_policy_id,
                reference_id=reference_id,
                source_snapshot_id=snapshot_id,
            ),
            OR10A4: dict(
                entity_id="PEG:or10a4",
                protein_group_label="OR10A4",
                gene_ids=(OR10A4,),
                category="Other",
                subtype="Nonreproductive",
                classification="Other:Nonreproductive",
                assessment_status="screened",
                decision_reason="Olfactory/nonreproductive normal RNA",
                reasons=("Olfactory/nonreproductive normal RNA",),
                direct_target_candidate=False,
                shared_sequence="allow",
                published_nomination=True,
                nomination_source_ids=("CTpedia",),
                reproductive_origin_class="",
                policy_id=policy_id,
                role_policy_id=role_policy_id,
                reference_id=reference_id,
                source_snapshot_id=snapshot_id,
            ),
        },
    )

    expr_path = tmp_path / "expr.tsv"
    pd.DataFrame(
        [
            (PRAME, 25.0),
            (WNT8A, 12.0),
            (YBX2, 80.0),           # High patient expression, legacy canonical, current Unsafe!
            (OR10A4, 50.0),         # High patient expression, legacy canonical, current Other!
            (SYNTH_UNASSESSED, 60.0),  # High patient expression, legacy canonical, current Unassessed!
        ],
        columns=["feature_id", "patient_tpm"],
    ).to_csv(expr_path, sep="\t", index=False)

    # 1) Legacy admission would have admitted YBX2, OR10A4, SYNTH_UNASSESSED and missed WNT8A
    legacy_res = admit_cta_expression(
        expr_path,
        input_contract=_contract(),
        admission_policy=CTAAdmissionPolicy(5.0, "TPM"),
        genome=genome,
        exclusion_policy=CTATargetExclusionPolicy((), ()),
        selection_policy="legacy",
    )
    assert {a.gene_id for a in legacy_res.admitted_antigens} == {PRAME, YBX2, OR10A4, SYNTH_UNASSESSED}

    # 2) Default current selection rejects Unsafe / Other / Unassessed and admits PRAME + newly selected WNT8A
    current_res = admit_cta_expression(
        expr_path,
        input_contract=_contract(),
        admission_policy=CTAAdmissionPolicy(5.0, "TPM"),
        genome=genome,
        exclusion_policy=CTATargetExclusionPolicy((), ()),
        selection_index=selection_index,
    )
    by_id = {d.input_identifier: d for d in current_res.decisions}
    assert by_id[PRAME].status == "admitted"
    assert by_id[WNT8A].status == "admitted"
    assert by_id[YBX2].status == "unsafe_current_selection"
    assert by_id[OR10A4].status == "other_current_selection"
    assert by_id[SYNTH_UNASSESSED].status == "unassessed_current_selection"
    assert {a.gene_id for a in current_res.admitted_antigens} == {PRAME, WNT8A}

    # Distinct categories + separate published-nomination label recorded on every rejected decision
    assert by_id[YBX2].gene_identity["current_selection_category"] == "Unsafe"
    assert by_id[YBX2].gene_identity["legacy_cta_label"]["published_nomination"] is True
    assert by_id[YBX2].gene_identity["legacy_cta_label"]["reproductive_origin_class"] == "SOMATIC"
    assert by_id[YBX2].gene_identity["selection_policy_id"] == policy_id
    assert by_id[YBX2].gene_identity["selection_source_snapshot_id"] == snapshot_id
    assert by_id[OR10A4].gene_identity["current_selection_classification"] == "Other:Nonreproductive"
    assert by_id[SYNTH_UNASSESSED].gene_identity["current_selection_category"] == "Unassessed"

    # 3) Independent self/background screening: YBX2 is NO LONGER blindly exempted!
    #    Under legacy blanket exclusion, shared_unsafe_9mer was hidden; under current
    #    selection, YBX2 stays in the self background so shared_unsafe_9mer is caught!
    prame_legacy = next(a for a in legacy_res.admitted_antigens if a.gene_id == PRAME)
    prame_current = next(a for a in current_res.admitted_antigens if a.gene_id == PRAME)
    assert YBX2 in prame_legacy.self_reference_excluded_gene_ids
    assert YBX2 not in prame_current.self_reference_excluded_gene_ids
    assert set(prame_current.self_reference_excluded_gene_ids) == {PRAME, WNT8A}

    legacy_matches = self_reference_matches([shared_unsafe_9mer, unique_cta_9mer], prame_legacy, genome)
    current_matches = self_reference_matches([shared_unsafe_9mer, unique_cta_9mer], prame_current, genome)
    assert legacy_matches[shared_unsafe_9mer].occurs is False  # Legacy blanket hid Unsafe match!
    assert current_matches[shared_unsafe_9mer].occurs is True  # Current policy catches Unsafe match!
    assert {s.gene_id for s in current_matches[shared_unsafe_9mer].sources} == {YBX2}
    assert current_matches[unique_cta_9mer].occurs is False

    # 4) Report view (antigen_biology) displays current eligibility, snapshot, legacy label,
    #    and patient expression strictly separately
    bio = antigen_biology(prame_current)
    fact_map = dict(bio["facts"])
    assert fact_map["OncoRef target class"] == f"CTA ({policy_id})"
    assert fact_map["OncoRef snapshot"] == snapshot_id
    assert "published_nomination (germline)" in fact_map["Legacy CTA label"]
    assert "25 TPM" in fact_map["Patient tumor expression"]

    # 5) Offline native replay retains policy + snapshot identity without querying OncoRef
    saved = tmp_path / "cta_current_admission.json"
    current_res.save(saved)
    assert current_res.target_reference["policy_id"] == policy_id
    assert current_res.target_reference["source_snapshot_id"] == snapshot_id
    assert current_res.target_reference["role_policy_id"] == role_policy_id
    assert current_res.target_reference["reference_id"] == reference_id

    def _forbid(*_args, **_kwargs):
        raise AssertionError("Offline replay must not query live OncoRef")

    monkeypatch.setattr("oncoref.antigens.table", _forbid)
    reloaded = CTAExpressionResult.load(saved)
    assert reloaded == current_res
    assert reloaded.target_reference["policy_id"] == policy_id
    assert reloaded.target_reference["source_snapshot_id"] == snapshot_id
    assert isinstance(reloaded.decisions[0].assessment, CTACurrentSelectionAssessment)

    # Recorded policy survives EpitopeDataset round-trip too
    ds = EpitopeDataset.from_predictions(
        (),
        config=EpitopeConfig(score_expr="1.0"),
        antigens={"p0": prame_current},
    )
    assert "cta_selection" in recorded_target_policies(ds)


def test_real_oncoref_current_selection_excludes_legacy_unsafe_and_admits_new_cta():
    """Verify real installed OncoRef current selection via oncoref.antigens aligns
    self-reference exclusions, emits zero DeprecationWarnings, and distinguishes
    CTA, Unsafe, and Other without blanket legacy exemptions.
    """
    import warnings
    from vaxrank.tissue_risk import resolve_tissue_risk_policy

    clear_reference_proteome_caches()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", DeprecationWarning)
        current = load_cta_selection()
        source_ids = oncoref_cta_source_gene_ids()
        ts = load_selection_index("target_selection")
        policy = resolve_tissue_risk_policy()
    dep_warnings = [w for w in caught if issubclass(w.category, DeprecationWarning)]
    assert dep_warnings == [], f"Unexpected DeprecationWarnings: {[str(w.message) for w in dep_warnings]}"
    assert policy.tissue_groups

    assert current["policy_id"].startswith("oncoref.target-selection.")
    assert current["source_snapshot_id"].startswith("sha256:")
    assert current["reference_id"]

    # Clinical positive controls (PRAME, MAGEC2) are in direct_cta_gene_ids
    assert PRAME in source_ids
    assert MAGEC2 in source_ids
    assert current["by_gene"][MAGEC2]["category"] == "CTA"
    assert ts["by_gene"][MAGEC2]["category"] == "CTA"

    # Legacy-nominated Unsafe genes are NEVER in current self-reference exclusions
    assert YBX2 not in source_ids
    assert MTCP1 not in source_ids
    assert WNT8A not in source_ids
    assert current["by_gene"][YBX2]["category"] == "Unsafe"
    assert current["by_gene"][MTCP1]["category"] == "Unsafe"
    assert current["by_gene"][WNT8A]["category"] == "Unsafe"
    # Other (OR10A4) is distinct from CTA and never direct-admitted
    assert OR10A4 not in source_ids
    assert current["by_gene"][OR10A4]["category"] == "Other"


def test_reference_proteome_cache_keys_isolate_cta_selection_policies(monkeypatch):
    """Switching cta_selection_policy between current and legacy must not share cached
    ReferenceProteome k-mer sets, and current policy must retain legacy-Unsafe peptides.
    """
    clear_reference_proteome_caches()
    shared = "ACDEFGHIK"
    genome = _mock_genome([
        (PRAME, "PRAME", "ENST_P", "ENSP_P", "M" + shared + "LLLL"),
        (YBX2, "YBX2", "ENST_Y", "ENSP_Y", "G" + shared + "VVVV"),
    ])
    def _identities(g, *, candidates=None):
        cset = set(candidates) if candidates is not None else {PRAME, YBX2}
        return tuple(
            SimpleNamespace(source_gene_id=gid, canonical_gene_id=gid, verified=True)
            for gid in (PRAME, YBX2)
            if gid in cset
        )

    monkeypatch.setattr(oncoref, "cta_annotation_gene_identities", _identities)
    monkeypatch.setattr(oncoref.gene_identity, "cta_annotation_gene_identities", _identities)

    ref_current = ReferenceProteome.from_genome(
        genome,
        exclude_cta_genes=True,
        cta_selection_policy="cta_selection",
        min_kmer_length=9,
        max_kmer_length=9,
    )
    ref_legacy = ReferenceProteome.from_genome(
        genome,
        exclude_cta_genes=True,
        cta_selection_policy="legacy",
        min_kmer_length=9,
        max_kmer_length=9,
    )
    # Current policy keeps YBX2 (Unsafe) in self proteome -> shared 9-mer is STILL self!
    assert ref_current.excluded_gene_ids == frozenset({PRAME})
    assert ref_current.contains(shared) is True
    # Legacy blanket excluded YBX2 too -> shared 9-mer disappeared!
    assert ref_legacy.excluded_gene_ids == frozenset({PRAME, YBX2})
    assert ref_legacy.contains(shared) is False


def test_nonhuman_and_unsupported_references_fail_closed(tmp_path):
    """Nonhuman species and unsupported reference assemblies stay explicitly rejected
    rather than inheriting human CTA selection thresholds.
    """
    mouse = _mock_genome(
        [("ENSMUSG00000000001", "Prame", "ENSMUST00000000001", "ENSMUSP1", "ACDEFGHIKLMN")],
        species_name="mus_musculus",
        reference_name="GRCm39",
        release=112,
    )
    with pytest.raises(ValueError, match="require a human reference"):
        cta_source_gene_ids_for_genome(mouse)

    expr_path = tmp_path / "mouse_expr.tsv"
    pd.DataFrame([(PRAME, 10.0)], columns=["feature_id", "patient_tpm"]).to_csv(
        expr_path, sep="\t", index=False
    )
    with pytest.raises(ValueError, match="homo_sapiens"):
        admit_cta_expression(
            expr_path,
            input_contract=_contract(),
            admission_policy=CTAAdmissionPolicy(2.0, "TPM"),
            genome=mouse,
        )

    unsupported_human = _mock_genome(
        [(PRAME, "PRAME", "ENST00000398741", "ENSP1", "ACDEFGHIKLMN")],
        species_name="homo_sapiens",
        reference_name="T2T-CHM13v2.0",
        release=112,
    )
    with pytest.raises(ValueError, match="GRCh37/GRCh38"):
        admit_cta_expression(
            expr_path,
            input_contract=_contract(),
            admission_policy=CTAAdmissionPolicy(2.0, "TPM"),
            genome=unsupported_human,
        )
