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

"""Regression tests for PR 4: Hitlist EvidenceStore schema/revision alignment,
perturbation gating, non-human MHC species compatibility, np.bool_ handling,
and MSLookup multi-species/no_candidates resilience.

Issues covered: #1309, #1310, #1311, #1312, #1314, #1317, #1318, #1319.
"""

from __future__ import annotations

import json
from types import SimpleNamespace

import hitlist.condition_categories as hcc
import numpy as np
import pandas as pd

from vaxrank.epitope_config import EpitopeConfig
from vaxrank.hitlist_evidence import hitlist_annotations
from vaxrank.ms_evidence import mhc_species_compatible, score_frame
from vaxrank.ms_lookup import (
    MSLookup,
    RECORDS_COLUMN,
    _PERTURBATION_FACTOR_TYPES,
    _capture_evidence_store_package,
    normalize_observation,
)
from vaxrank.ms_report import captured_summaries


# ---------------------------------------------------------------------------
# #1309 & #1310: Hitlist EvidenceStore FACTOR_FIELDS, arm_mhc_claim & revisions
# ---------------------------------------------------------------------------


def test_perturbation_factor_types_match_hitlist_intervention_vocabulary():
    hitlist_interventions = {
        col.removeprefix("condition_") for col in hcc.INTERVENTION_CONDITION_COLUMNS
    }
    assert hitlist_interventions
    assert hitlist_interventions <= _PERTURBATION_FACTOR_TYPES


def test_evidence_store_filters_current_revision_and_reads_real_schemas(tmp_path, monkeypatch):
    manifest_path = tmp_path / "manifest.json"
    manifest_payload = {"schema_version": 2, "package_family": "evidence_store"}
    manifest_path.write_text(json.dumps(manifest_payload), encoding="utf-8")

    # Build tables mirroring live hitlist.context_evidence schemas with BOTH
    # historical 'cohort_1_78' and 'current' revisions (#1309, #1310).
    tables = {
        "mhc_positive_ms": pd.DataFrame([
            {
                "observation_id": "obs_clean",
                "peptide_sequence": "GILGFVFTL",
                "has_ptm": False,
                "mhc_species": "Homo sapiens",
                "mhc_class": "I",
                "pmid": "39000001",
            },
            {
                "observation_id": "obs_perturbed",
                "peptide_sequence": "NLVPMVATV",
                "has_ptm": False,
                "mhc_species": "Homo sapiens",
                "mhc_class": "I",
                "pmid": "39000002",
            },
            {
                "observation_id": "obs_absent_factor",
                "peptide_sequence": "GLCTLVAML",
                "has_ptm": False,
                "mhc_species": "Homo sapiens",
                "mhc_class": "I",
                "pmid": "39000003",
            },
        ]),
        "assay_context": pd.DataFrame([
            {"observation_id": "obs_clean", "arm_id": "arm_clean"},
            {"observation_id": "obs_perturbed", "arm_id": "arm_perturbed"},
            {"observation_id": "obs_absent_factor", "arm_id": "arm_absent"},
        ]),
        "curated_material_arm": pd.DataFrame([
            # Superseded cohort_1_78 row tries to mark arm_clean as perturbed!
            {
                "arm_id": "arm_clean",
                "curation_revision": "cohort_1_78",
                "condition_status": "perturbed",
                "condition_text": "stale drug treatment",
            },
            {
                "arm_id": "arm_clean",
                "curation_revision": "current",
                "condition_status": "unperturbed",
                "condition_text": "untreated",
            },
            {
                "arm_id": "arm_perturbed",
                "curation_revision": "current",
                "condition_status": "unperturbed",
                "condition_text": "",
            },
            {
                "arm_id": "arm_absent",
                "curation_revision": "current",
                "condition_status": "unperturbed",
                "condition_text": "untreated",
            },
        ]),
        "arm_control_link": pd.DataFrame([
            # Superseded cohort_1_78 row marks arm_perturbed as a control arm
            {"control_arm_id": "arm_perturbed", "curation_revision": "cohort_1_78"},
            {"control_arm_id": "arm_clean", "curation_revision": "current"},
        ]),
        "arm_mhc_claim": pd.DataFrame([
            # Superseded claim must be ignored
            {
                "arm_id": "arm_clean",
                "curation_revision": "cohort_1_78",
                "role": "cellular_mhc_genotype",
                "raw_value": "HLA-B*99:99",
                "basis": "independent_cellular_typing",
                "evidence_basis": "independent_cellular_typing_source",
                "complete_loci_raw": "A",
            },
            # Real Hitlist current claims using live schema column names & roles
            {
                "arm_id": "arm_clean",
                "curation_revision": "current",
                "role": "cellular_mhc_genotype",
                "raw_value": "HLA-A*02:01;HLA-B*07:02",
                "basis": "independent_cellular_typing",
                "evidence_basis": "independent_cellular_typing_source",
                "complete_loci_raw": "HLA-A,HLA-B,HLA-C",
            },
            {
                "arm_id": "arm_clean",
                "curation_revision": "current",
                "role": "selected_restriction",
                "raw_value": "HLA-A*02:01",
                "basis": "selected_restriction",
                "evidence_basis": "experimental",
                "complete_loci_raw": "",
            },
            {
                "arm_id": "arm_absent",
                "curation_revision": "current",
                "role": "presenting_sample_candidates",
                "raw_value": "HLA-A*02:01",
                "basis": "sample_typing",
                "evidence_basis": "curated_mhc",
                "complete_loci_raw": "",
            },
        ]),
        "arm_factor": pd.DataFrame([
            # Superseded perturbation on arm_clean must NOT leak!
            {
                "arm_id": "arm_clean",
                "curation_revision": "cohort_1_78",
                "factor_type": "drugs",
                "token": "decitabine",
                "claim_status": "reported",
            },
            # Real current perturbation on arm_perturbed using Hitlist plural factor_type
            {
                "arm_id": "arm_perturbed",
                "curation_revision": "current",
                "factor_type": "knockout_genes",
                "token": "ERAP1",
                "claim_status": "reported",
            },
            # Hitlist explicit_absence on arm_absent must NOT trigger perturbation exclusion!
            {
                "arm_id": "arm_absent",
                "curation_revision": "current",
                "factor_type": "drugs",
                "token": "IFN-gamma",
                "claim_status": "explicit_absence",
            },
        ]),
    }

    fake_store = SimpleNamespace(
        bindings=set(tables),
        manifest=manifest_payload,
        query=lambda name, where=None, limit=None: tables[name].copy(),
    )
    from vaxrank.file_digest import file_sha256

    digest = file_sha256(manifest_path)
    monkeypatch.setattr("vaxrank.ms_lookup.verified_evidence_store", lambda _d, _h: fake_store)

    captured = _capture_evidence_store_package(
        tmp_path,
        digest,
        ["GILGFVFTL", "NLVPMVATV", "GLCTLVAML"],
        ["Homo sapiens"],
    )
    rows = {
        r["observation_id"]: normalize_observation(r)
        for r in captured["species_observations"]["Homo sapiens"]["rows"]
    }

    # arm_clean: current revision wins; real arm_mhc_claim schema populated typing + restriction
    clean = rows["obs_clean"]
    assert clean["eligible"] is True
    assert clean["restriction"] == "HLA-A*02:01"
    assert clean["restriction_basis"] == "experimental"
    assert set(clean["typed_alleles"]) == {"HLA-A*02:01", "HLA-B*07:02"}
    assert "HLA-B*99:99" not in clean["typed_alleles"]
    assert clean["genotype_uncertainty"] == "complete"

    # arm_perturbed: Hitlist plural 'knockout_genes' ERAP1 triggers perturbation + APM gating
    pert = rows["obs_perturbed"]
    assert pert["eligible"] is False
    assert "perturbed_condition" in pert["exclusion_reasons"]
    assert "apm_perturbed" in pert["exclusion_reasons"]

    # arm_absent: claim_status='explicit_absence' is NOT treated as perturbed,
    # and 'presenting_sample_candidates' populates typed_alleles
    absent = rows["obs_absent_factor"]
    assert absent["eligible"] is True
    assert absent["typed_alleles"] == ["HLA-A*02:01"]


# ---------------------------------------------------------------------------
# #1311: Non-human species compatibility (Canis sp. <-> Canis lupus familiaris)
# ---------------------------------------------------------------------------


def test_non_human_species_compatibility_end_to_end():
    assert mhc_species_compatible("Canis sp.", "Canis lupus familiaris") is True
    assert mhc_species_compatible("Canis lupus familiaris", "Canis sp.") is True
    assert mhc_species_compatible("Bos sp.", "Bos taurus") is True
    assert mhc_species_compatible("Sus sp.", "Sus scrofa") is True
    assert mhc_species_compatible("Rattus sp.", "Rattus norvegicus") is True
    assert mhc_species_compatible("Canis sp.", "Homo sapiens") is False

    canine_obs = {
        "observation_id": "dog_1",
        "peptide": "KLMNPQRST",
        "has_ptm": False,
        "mhc_species": "Canis lupus familiaris",
        "mhc_class": "I",
        "mhc_restriction": "DLA-88*001:01",
        "restriction_evidence": "monoallelic",
        "is_monoallelic": True,
        "pmid": "35000001",
    }

    # 1. hitlist_annotations retains canine observation for DLA-88*001:01
    ev = {
        "status": "captured",
        "query": {"peptides": ["KLMNPQRST"], "mhc_species": ["Canis lupus familiaris"]},
        "species_observations": {
            "Canis lupus familiaris": {"columns": list(canine_obs), "rows": [canine_obs]}
        },
    }
    ann = hitlist_annotations(["KLMNPQRST"], None, ["DLA-88*001:01"], local_evidence=ev)
    assert ann.loc[0, "hitlist_ms_observations"] == 1
    assert ann.loc[0, "hitlist_ms_monoallelic"] == 1

    # 2. captured_summaries retains canine observation for DLA-88*001:01
    summaries = captured_summaries({"hitlist_local_evidence": ev}, {}, ["DLA-88*001:01"])
    assert "KLMNPQRST" in summaries
    assert summaries["KLMNPQRST"]["tier"] == "direct_matching_restriction"

    # 3. score_frame credits canine MS observation on DLA-88*001:01
    norm = normalize_observation(canine_obs)
    frame = pd.DataFrame([
        {
            "source_sequence_name": "dog_mut",
            "peptide_offset": 0,
            "peptide": "KLMNPQRST",
            "peptide_length": 9,
            "allele": "DLA-88*001:01",
            "kind": "pMHC_affinity",
            "prediction_method_name": "netmhcpan",
            "predictor_version": "4.1",
            "value": 600.0,
            "score": 0.25,
            "percentile_rank": 3.0,
            RECORDS_COLUMN: json.dumps([norm]),
            "hitlist_ms_availability": "captured",
        }
    ])
    cfg = EpitopeConfig(
        binding_affinity_cutoff=500.0,
        min_epitope_score=0.0,
        ms_evidence={"lookup": "off"},
    )
    scores = score_frame(
        frame,
        cfg,
        group_keys=("source_sequence_name", "peptide_offset", "peptide", "allele"),
    )
    assert len(scores) == 1
    assert float(scores.iloc[0]) > 0.25


# ---------------------------------------------------------------------------
# #1312, #1318, #1319: Control-arm gating, np.bool_ safety, source_pmid fallback
# ---------------------------------------------------------------------------


def test_normalize_observation_control_arm_gating_numpy_bools_and_source_pmid():
    base = dict(
        observation_id="o1",
        peptide="GILGFVFTL",
        has_ptm=False,
        mhc_species="Homo sapiens",
        mhc_class="I",
        mhc_restriction="HLA-A*02:01",
        restriction_evidence="monoallelic",
        is_monoallelic=True,
        pmid="12345678",
    )

    # Plain unperturbed vehicle control stays eligible
    clean_ctrl = normalize_observation(
        dict(base, condition_control="vehicle", condition_status="unperturbed")
    )
    assert clean_ctrl["eligible"] is True

    # #1312: explicit apm_perturbed / gene_perturbation / cytokine_exposure on vehicle control
    for extra in (
        {"apm_perturbed": True, "condition_control": "vehicle"},
        {"gene_perturbation": "ERAP1 KO", "condition_control": "vehicle"},
        {"cytokine_exposure": "IFN-gamma", "is_control_arm": True},
        {"condition_status": "perturbed"},
    ):
        norm = normalize_observation(dict(base, **extra))
        assert norm["eligible"] is False, extra
        assert "perturbed_condition" in norm["exclusion_reasons"], extra

    # #1318: pandas Series row with np.bool_ scalars
    df = pd.DataFrame([
        dict(
            base,
            is_non_peptide_ligand=False,
            is_potential_contaminant=True,
            mhc_species_context_disagrees=False,
        )
    ])
    series_row = df.iloc[0]
    assert isinstance(series_row["has_ptm"], np.bool_)
    norm_np = normalize_observation(series_row)
    assert "modified_or_unknown_chemical_form" not in norm_np["exclusion_reasons"]
    assert "potential_contaminant" in norm_np["exclusion_reasons"]
    assert norm_np["monoallelic_verified"] is True
    assert norm_np["chemical_form_status"] == "unmodified"

    # #1319: empty string or NaN pmid falls back to source_pmid
    for empty_pmid in ("", float("nan"), None):
        norm_pmid = normalize_observation(
            dict(base, pmid=empty_pmid, source_pmid="38000001")
        )
        assert norm_pmid["references"] == ["pmid:38000001"], empty_pmid


# ---------------------------------------------------------------------------
# #1314: EvidenceStore columns & canonical candidate alleles in hitlist_annotations
# ---------------------------------------------------------------------------


def test_hitlist_annotations_evidence_store_columns_and_canonical_candidates():
    ev_mouse = {
        "status": "captured",
        "query": {"peptides": ["SIINFEKL"], "mhc_species": ["Mus musculus"]},
        "species_observations": {
            "Mus musculus": {
                "columns": [],
                "rows": [
                    {
                        "peptide": "SIINFEKL",
                        "mhc_restriction": "",
                        "mhc_allele_provenance": "sample_allele_match",
                        "mhc_allele_set": "H2-Kb;H2-Db",
                    }
                ],
            }
        },
    }
    df_mouse = hitlist_annotations(["SIINFEKL"], None, ["H2-Kb"], local_evidence=ev_mouse)
    assert df_mouse.loc[0, "hitlist_ms_donor_hla_candidate"] == 1

    ev_store = {
        "status": "captured",
        "query": {"peptides": ["GILGFVFTL"], "mhc_species": ["Homo sapiens"]},
        "species_observations": {
            "Homo sapiens": {
                "columns": [],
                "rows": [
                    {
                        "peptide_sequence": "GILGFVFTL",
                        "peptide_mhc_restriction": "HLA-A*02:01",
                        "restriction_evidence": "experimental",
                        "cellular_mhc_genotype": ["A*02:01", "B*07:02"],
                        "mhc_allele_provenance": "reviewed_arm_genotype",
                    }
                ],
            }
        },
    }
    df_store = hitlist_annotations(["GILGFVFTL"], None, ["HLA-A*02:01"], local_evidence=ev_store)
    assert df_store.loc[0, "hitlist_ms_experimental_restriction"] == 1
    assert df_store.loc[0, "hitlist_ms_donor_hla_candidate"] == 1
    assert df_store.loc[0, "hitlist_ms_coarse_or_untyped"] == 0


# ---------------------------------------------------------------------------
# #1317: MSLookup no_candidates transition & species-isolated annotate_captured
# ---------------------------------------------------------------------------


def test_ms_lookup_no_candidates_transition_and_species_isolated_annotate_captured(monkeypatch):
    # 1. no_candidates followed by captured must NOT raise 'Hitlist data changed'
    captured_payload = {
        "status": "captured",
        "hitlist_version": "2.151.0",
        "data_directory": "/fake",
        "index_metadata_sha256": "abc123",
        "query": {"peptides": ["GILGFVFTL"], "mhc_species": ["Homo sapiens"]},
        "species_observations": {
            "Homo sapiens": {
                "columns": [],
                "rows": [
                    {
                        "observation_id": "h1",
                        "peptide": "GILGFVFTL",
                        "has_ptm": False,
                        "mhc_species": "Homo sapiens",
                        "mhc_class": "I",
                        "mhc_restriction": "HLA-A*02:01",
                        "restriction_evidence": "monoallelic",
                        "is_monoallelic": True,
                    }
                ],
            }
        },
    }
    responses = [
        {
            "status": "no_candidates",
            "hitlist_version": "2.151.0",
            "query": {"peptides": ["AAAAAAAAA"], "mhc_species": []},
            "species_observations": {},
        },
        captured_payload,
    ]
    monkeypatch.setattr(
        "vaxrank.hitlist_evidence.capture_local_hitlist_evidence",
        lambda _peps, _alleles: responses.pop(0),
    )
    ml = MSLookup({"lookup": "auto"})
    f1 = pd.DataFrame([{"peptide": "AAAAAAAAA", "allele": ""}])
    f2 = pd.DataFrame([{"peptide": "GILGFVFTL", "allele": "HLA-A*02:01"}])
    ml(f1)
    ml(f2)
    assert len(ml.queries) == 2
    assert f2.loc[0, "hitlist_ms_availability"] == "captured"

    # 2. annotate_captured must not overwrite human observations with an empty mouse query
    ml2 = MSLookup({"lookup": "auto"})
    ml2.queries = [
        {
            "status": "captured",
            "query": {"peptides": ["SIINFEKLA"], "mhc_species": ["Homo sapiens"]},
            "species_observations": {
                "Homo sapiens": {
                    "rows": [
                        {
                            "observation_id": "h1",
                            "peptide": "SIINFEKLA",
                            "has_ptm": False,
                            "mhc_species": "Homo sapiens",
                            "mhc_class": "I",
                            "mhc_restriction": "HLA-A*02:01",
                            "restriction_evidence": "monoallelic",
                            "is_monoallelic": True,
                        }
                    ]
                }
            },
        },
        {
            "status": "captured",
            "query": {"peptides": ["SIINFEKLA"], "mhc_species": ["Mus musculus"]},
            "species_observations": {"Mus musculus": {"rows": []}},
        },
    ]
    mixed = pd.DataFrame([
        {"peptide": "SIINFEKLA", "allele": "HLA-A*02:01"},
        {"peptide": "SIINFEKLA", "allele": "H2-Kb"},
    ])
    ml2.annotate_captured(mixed)
    human_records = json.loads(mixed.loc[0, RECORDS_COLUMN])
    mouse_records = json.loads(mixed.loc[1, RECORDS_COLUMN])
    assert len(human_records) == 1
    assert human_records[0]["observation_id"] == "h1"
    assert mouse_records == []
