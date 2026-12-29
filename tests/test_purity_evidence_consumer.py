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

"""Tests for openvax2.purity_evidence.v1 consumer and CLI wiring (openvax/openvax#7, #991)."""

from dataclasses import dataclass
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

import vaxrank
from vaxrank.clonality import build_direct_dna_clonality_records, estimate_direct_dna_ccf
from vaxrank.cli.entry_point import run_cli
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.purity_evidence import (
    PURITY_EVIDENCE_SCHEMA,
    ResolvedPurityEvidence,
    load_purity_evidence_file,
    resolve_purity_evidence,
)


def _dna_estimate(
    *,
    estimate_id="purple-wgs-dna01",
    specimen_id="PT001-T1",
    aliquot_id="DNA-T1-A",
    fraction="unsorted_bulk",
    point=0.62,
    lower=0.56,
    upper=0.68,
    interval_type="model_range",
    is_calibrated_ci=False,
    method_name="purple",
    method_version="4.0",
    qc_status="pass",
):
    uncertainty = (
        {
            "status": "interval",
            "lower": lower,
            "upper": upper,
            "interval_type": interval_type,
            "confidence_level": None,
            "is_calibrated_ci": is_calibrated_ci,
            "notes": "PURPLE min/max purity fit range.",
        }
        if lower is not None and upper is not None
        else {
            "status": "point_only_unquantified",
            "lower": None,
            "upper": None,
            "interval_type": None,
            "confidence_level": None,
            "is_calibrated_ci": False,
            "notes": "",
        }
    )
    return {
        "estimate_id": estimate_id,
        "specimen": {
            "specimen_id": specimen_id,
            "aliquot_id": aliquot_id,
            "fraction": fraction,
            "collection_timepoint": "baseline",
            "anatomic_region": "primary_lung",
            "patient_id": "PT001",
            "preservation": "fresh_frozen",
        },
        "assay": "dna_wgs",
        "modality": "dna",
        "quantity": "dna_tumor_cell_fraction",
        "units": "fraction_of_cells",
        "point_estimate": point,
        "uncertainty": uncertainty,
        "method": {
            "name": method_name,
            "version": method_version,
            "calibration_reference": None,
            "fallback_path": None,
            "components": {"ploidy": 2.1},
        },
        "qc": {"status": qc_status, "flags": [], "caveats": []},
        "source": None,
        "notes": [],
    }


def _rna_estimate(
    *,
    estimate_id="trufflepig-rna-bulk",
    specimen_id="PT001-T1",
    aliquot_id="RNA-T1-A",
    fraction="unsorted_bulk",
    point=0.54,
    lower=0.38,
    upper=0.70,
    interval_type="method_spread",
    is_calibrated_ci=False,
    qc_status="warn",
):
    return {
        "estimate_id": estimate_id,
        "specimen": {
            "specimen_id": specimen_id,
            "aliquot_id": aliquot_id,
            "fraction": fraction,
            "collection_timepoint": "baseline",
            "anatomic_region": "primary_lung",
            "patient_id": "PT001",
            "preservation": "ffpe",
        },
        "assay": "rna_bulk",
        "modality": "rna",
        "quantity": "rna_tumor_content_estimate",
        "units": "fraction_of_rna_reference_calibrated",
        "point_estimate": point,
        "uncertainty": {
            "status": "interval",
            "lower": lower,
            "upper": upper,
            "interval_type": interval_type,
            "confidence_level": None,
            "is_calibrated_ci": is_calibrated_ci,
            "notes": "Range across RNA signature and deconvolution components.",
        },
        "method": {
            "name": "trufflepig",
            "version": "0.12.0",
            "calibration_reference": "TCGA-LUAD",
            "fallback_path": "lineage_signature_fallback",
            "components": {"signature": 0.58, "stroma": 0.49},
        },
        "qc": {
            "status": qc_status,
            "flags": ["ffpe_degraded_rna"],
            "caveats": ["RNA tumor content reflects transcript abundance, not DNA cellularity."],
        },
        "source": None,
        "notes": [],
    }


def _record(specimen_id, estimates, *, conflicts=None):
    return {
        "schema": PURITY_EVIDENCE_SCHEMA,
        "schema_version": 1,
        "specimen_id": specimen_id,
        "estimates": estimates,
        "conflicts": conflicts or [],
        "notes": [],
    }


def test_purity_evidence_submodule_exports():
    from vaxrank import purity_evidence as pe

    assert pe.PURITY_EVIDENCE_SCHEMA == PURITY_EVIDENCE_SCHEMA
    assert pe.ResolvedPurityEvidence is ResolvedPurityEvidence
    assert pe.load_purity_evidence_file is load_purity_evidence_file
    assert pe.resolve_purity_evidence is resolve_purity_evidence
    assert "PURITY_EVIDENCE_SCHEMA" not in vaxrank.__all__


def test_resolve_matched_dna_over_rna_and_preserves_non_calibrated_interval(tmp_path):
    payload = _record(
        "PT001-T1",
        [
            _dna_estimate(point=0.62, lower=0.56, upper=0.68),
            _rna_estimate(point=0.54, lower=0.38, upper=0.70),
        ],
    )
    path = tmp_path / "matched_dna.v1.json"
    path.write_text(json.dumps(payload), encoding="utf-8")

    loaded = load_purity_evidence_file(path)
    assert loaded["specimen_id"] == "PT001-T1"

    resolved = resolve_purity_evidence(path, target_aliquot_id="DNA-T1-A")
    assert resolved.status == "matched_dna_aliquot"
    assert resolved.estimate_id == "purple-wgs-dna01"
    assert resolved.tumor_purity == pytest.approx(0.62)
    assert resolved.purity_ci == (0.56, 0.68)
    assert resolved.purity_modality == "dna"
    assert resolved.allow_rna_purity_proxy is False
    assert resolved.purity_source == "purple@4.0:purple-wgs-dna01"
    assert resolved.quantity == "dna_tumor_cell_fraction"
    assert resolved.units == "fraction_of_cells"
    assert resolved.interval_type == "model_range"
    assert resolved.is_calibrated_ci is False
    assert resolved.source_path == str(path)

    est = estimate_direct_dna_ccf(
        alt_reads=31,
        total_depth=100,
        contig="chr7",
        **resolved.to_direct_ccf_kwargs(),
    )
    assert est.ccf is not None
    assert est.ccf >= 0.85
    assert est.provenance["purity"]["source"] == "purple@4.0:purple-wgs-dna01"
    assert est.provenance["purity"]["modality"] == "dna"
    assert est.provenance["aliquot_id"] == "DNA-T1-A"


def test_resolve_rna_only_requires_explicit_opt_in_and_widens_ccf_ci():
    payload = _record("PT002-T1", [_rna_estimate(specimen_id="PT002-T1", point=0.50, lower=0.30, upper=0.70)])

    with pytest.raises(ValueError, match="allow_rna_purity_proxy"):
        resolve_purity_evidence(payload)

    resolved = resolve_purity_evidence(payload, allow_rna_purity_proxy=True)
    assert resolved.status == "rna_proxy_fallback"
    assert resolved.purity_modality == "rna_proxy"
    assert resolved.allow_rna_purity_proxy is True
    assert resolved.tumor_purity == pytest.approx(0.50)
    assert resolved.purity_ci == (0.30, 0.70)
    assert resolved.quantity == "rna_tumor_content_estimate"
    assert resolved.units == "fraction_of_rna_reference_calibrated"
    assert resolved.is_calibrated_ci is False
    assert any("RNA-derived tumor content proxy" in w for w in resolved.warnings)

    est_point = estimate_direct_dna_ccf(
        alt_reads=25, total_depth=100, tumor_purity=0.50, contig="chr7",
    )
    est_proxy = estimate_direct_dna_ccf(
        alt_reads=25, total_depth=100, contig="chr7", **resolved.to_direct_ccf_kwargs(),
    )
    assert est_proxy.ci_lower is not None and est_proxy.ci_upper is not None
    assert est_point.ci_lower is not None and est_point.ci_upper is not None
    assert (est_proxy.ci_upper - est_proxy.ci_lower) > (est_point.ci_upper - est_point.ci_lower)
    assert "rna_derived_purity_proxy_uncertainty" in est_proxy.notes


def test_resolve_conflicting_assays_and_discordant_dna_callers():
    # Cross-assay discordance: DNA=0.30 vs RNA=0.75 selects DNA without averaging
    cross_payload = _record(
        "PT003-T1",
        [
            _dna_estimate(specimen_id="PT003-T1", point=0.30, lower=0.25, upper=0.36),
            _rna_estimate(specimen_id="PT003-T1", point=0.75, lower=0.60, upper=0.88),
        ],
    )
    resolved = resolve_purity_evidence(cross_payload)
    assert resolved.status == "matched_dna_aliquot"
    assert resolved.tumor_purity == pytest.approx(0.30)
    assert any(c["kind"] == "cross_assay_discordance" for c in resolved.conflicts)
    assert any("without averaging" in w for w in resolved.warnings)

    # Discordant same-aliquot DNA callers: refuses under fail_ambiguous, honors precedence otherwise
    discordant_dna = _record(
        "PT003-T1",
        [
            _dna_estimate(
                estimate_id="purple-dna", specimen_id="PT003-T1",
                point=0.35, lower=0.30, upper=0.40, method_name="purple",
            ),
            _dna_estimate(
                estimate_id="facets-dna", specimen_id="PT003-T1",
                point=0.68, lower=0.60, upper=0.75, method_name="facets",
            ),
        ],
    )
    with pytest.raises(ValueError, match="refusing silent averaging"):
        resolve_purity_evidence(discordant_dna)

    resolved_prec = resolve_purity_evidence(discordant_dna, conflict_policy="precedence")
    assert resolved_prec.estimate_id == "purple-dna"
    assert resolved_prec.tumor_purity == pytest.approx(0.35)
    assert any(c["kind"] == "same_aliquot_discordance" for c in resolved_prec.conflicts)


def test_resolve_enriched_aliquots_disambiguation_and_non_borrowing():
    payload = _record(
        "PT004-T1",
        [
            _dna_estimate(
                estimate_id="dna-unsorted",
                specimen_id="PT004-T1",
                aliquot_id="DNA-BULK",
                fraction="unsorted_bulk",
                point=0.28,
                lower=0.22,
                upper=0.34,
            ),
            _dna_estimate(
                estimate_id="dna-epcam",
                specimen_id="PT004-T1",
                aliquot_id="DNA-EPCAM",
                fraction="epcam_enriched",
                point=0.86,
                lower=0.81,
                upper=0.90,
            ),
        ],
    )

    with pytest.raises(ValueError, match="Ambiguous DNA purity aliquots"):
        resolve_purity_evidence(payload)

    resolved_bulk = resolve_purity_evidence(payload, target_aliquot_id="DNA-BULK")
    assert resolved_bulk.estimate_id == "dna-unsorted"
    assert resolved_bulk.tumor_purity == pytest.approx(0.28)
    assert any(c["kind"] == "different_enrichment_fractions" for c in resolved_bulk.conflicts)

    resolved_epcam = resolve_purity_evidence(payload, target_fraction="epcam_enriched")
    assert resolved_epcam.estimate_id == "dna-epcam"
    assert resolved_epcam.tumor_purity == pytest.approx(0.86)

    with pytest.raises(ValueError, match="refusing to silently borrow"):
        resolve_purity_evidence(payload, target_aliquot_id="DNA-UNKNOWN")


def test_rejects_missing_failed_and_malformed_records(tmp_path):
    missing_payload = _record(
        "PT005-T1",
        [
            {
                "estimate_id": "dna-failed",
                "specimen": {"specimen_id": "PT005-T1", "aliquot_id": "DNA-1"},
                "assay": "dna_wgs",
                "modality": "dna",
                "quantity": "dna_tumor_cell_fraction",
                "units": "fraction_of_cells",
                "point_estimate": None,
                "uncertainty": {
                    "status": "unavailable",
                    "lower": None,
                    "upper": None,
                    "interval_type": None,
                    "confidence_level": None,
                    "is_calibrated_ci": False,
                    "notes": "Low tumor signal; purity unavailable.",
                },
                "method": {"name": "purple", "version": "4.0"},
                "qc": {"status": "unavailable", "flags": ["low_tumor_signal"], "caveats": []},
                "source": None,
                "notes": [],
            }
        ],
    )
    with pytest.raises(ValueError, match="never coerced to 0.0"):
        resolve_purity_evidence(missing_payload)

    # Non-calibrated interval type claiming is_calibrated_ci=True must fail validation
    bad_ci = _record(
        "PT005-T1",
        [_dna_estimate(specimen_id="PT005-T1", interval_type="model_range", is_calibrated_ci=True)],
    )
    with pytest.raises(ValueError, match="not a calibrated confidence interval"):
        resolve_purity_evidence(bad_ci)

    # Duplicate JSON keys must fail on load
    dup_path = tmp_path / "dup.json"
    dup_path.write_text('{"schema": "openvax2.purity_evidence.v1", "schema": "x"}', encoding="utf-8")
    with pytest.raises(ValueError, match="Duplicate key"):
        load_purity_evidence_file(dup_path)

    # build_direct_dna_clonality_records accepts kwargs directly from ResolvedPurityEvidence
    @dataclass(frozen=True)
    class _DummyVariant:
        contig: str
        start: int
        ref: str
        alt: str

    resolved = resolve_purity_evidence(
        _record("PT005-T1", [_dna_estimate(specimen_id="PT005-T1", point=0.60, lower=0.52, upper=0.68)])
    )
    variant = _DummyVariant(contig="chr7", start=100, ref="A", alt="T")
    depth = SimpleNamespace(
        status="measured", alt_reads=30, total_depth=100,
        sample_id="DNA-T1-A", source_path="somatic.vcf", depth_source="FORMAT:AD",
    )
    recs, summary = build_direct_dna_clonality_records(
        [(variant, [])], {variant: depth}, **resolved.to_direct_ccf_kwargs(),
    )
    assert "7:100:A:T" in recs
    assert summary["purity"]["source"] == "purple@4.0:purple-wgs-dna01"
    assert summary["aliquot_id"] == "DNA-T1-A"


def test_cli_purity_evidence_validation_and_end_to_end(tmp_path):
    vcf_path = tmp_path / "b16_depths.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=mm10\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Total depth">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR_SPECIMEN\n"
        "chr9\t82927102\t.\tG\tT\t.\tPASS\t.\tGT:AD:DP\t0/1:70,30:100\n",
        encoding="utf-8",
    )
    seg_path = tmp_path / "b16_segments.txt"
    seg_path.write_text(
        "chromosome\tstart.pos\tend.pos\tCNt\tA\tB\n"
        "chr9\t82000000\t83500000\t2\t1\t1\n",
        encoding="utf-8",
    )
    dna_ev_path = tmp_path / "dna_purity.v1.json"
    dna_ev_path.write_text(
        json.dumps(
            _record(
                "B16-SPEC-1",
                [
                    _dna_estimate(
                        estimate_id="purple-b16",
                        specimen_id="B16-SPEC-1",
                        aliquot_id="B16-DNA-A",
                        point=0.60,
                        lower=0.54,
                        upper=0.66,
                    ),
                    _rna_estimate(
                        estimate_id="trufflepig-b16",
                        specimen_id="B16-SPEC-1",
                        aliquot_id="B16-RNA-A",
                        point=0.40,
                        lower=0.25,
                        upper=0.55,
                    ),
                ],
            )
        ),
        encoding="utf-8",
    )
    rna_ev_path = tmp_path / "rna_purity.v1.json"
    rna_ev_path.write_text(
        json.dumps(
            _record(
                "B16-SPEC-RNA",
                [
                    _rna_estimate(
                        estimate_id="trufflepig-b16-only",
                        specimen_id="B16-SPEC-RNA",
                        aliquot_id="B16-RNA-ONLY",
                        point=0.55,
                        lower=0.35,
                        upper=0.75,
                    ),
                ],
            )
        ),
        encoding="utf-8",
    )
    bam_path = Path("tests/data/b16.f10/b16.combined.bam")
    base_args = [
        "--vcf", str(vcf_path),
        "--bam", str(bam_path),
        "--mhc-predictor", "random",
        "--mhc-alleles", "H2-Kb,H2-Db",
        "--mhc-peptide-lengths", "8",
        "--vaccine-peptide-length", "15",
        "--padding-around-mutation", "0",
        "--min-epitope-score", "1e-100",
        "--no-processing-aware-annotation",
    ]

    # Fail-fast flag validation
    with pytest.raises(ValueError, match="mutually exclusive"):
        run_cli([
            *base_args,
            "--tumor-purity", "0.60",
            "--purity-evidence", str(dna_ev_path),
            "--output-ascii-report", str(tmp_path / "bad1.txt"),
        ])

    with pytest.raises(ValueError, match="--purity-aliquot-id requires --purity-evidence"):
        run_cli([
            *base_args,
            "--purity-aliquot-id", "B16-DNA-A",
            "--output-ascii-report", str(tmp_path / "bad2.txt"),
        ])

    with pytest.raises(ValueError, match="--allow-rna-purity-proxy requires --purity-evidence"):
        run_cli([
            *base_args,
            "--allow-rna-purity-proxy",
            "--output-ascii-report", str(tmp_path / "bad3.txt"),
        ])

    with pytest.raises(ValueError, match="--allow-rna-purity-proxy"):
        run_cli([
            *base_args,
            "--purity-evidence", str(rna_ev_path),
            "--output-ascii-report", str(tmp_path / "bad4.txt"),
        ])

    # End-to-end matched DNA purity evidence with --cn-segments
    dna_tsv = tmp_path / "dna_ev.tsv"
    dna_txt = tmp_path / "dna_ev.txt"
    run_cli([
        *base_args,
        "--purity-evidence", str(dna_ev_path),
        "--purity-aliquot-id", "B16-DNA-A",
        "--cn-segments", str(seg_path),
        "--output-epitopes", str(dna_tsv),
        "--output-ascii-report", str(dna_txt),
    ])
    reloaded = EpitopeDataset.load(dna_tsv)
    audit = reloaded.selection["clonality_audit"]
    purity_prov = audit["direct_dna_provenance"]["purity"]
    assert purity_prov["schema"] == PURITY_EVIDENCE_SCHEMA
    assert purity_prov["status"] == "matched_dna_aliquot"
    assert purity_prov["source"] == "purple@4.0:purple-b16"
    assert purity_prov["modality"] == "dna"
    assert purity_prov["quantity"] == "dna_tumor_cell_fraction"
    assert purity_prov["is_calibrated_ci"] is False
    assert any(c["kind"] == "cross_assay_discordance" for c in purity_prov["conflicts"])
    assert "purple@4.0:purple-b16" in dna_txt.read_text(encoding="utf-8")

    # End-to-end RNA-only purity proxy fallback with explicit --allow-rna-purity-proxy
    rna_tsv = tmp_path / "rna_ev.tsv"
    rna_txt = tmp_path / "rna_ev.txt"
    run_cli([
        *base_args,
        "--purity-evidence", str(rna_ev_path),
        "--allow-rna-purity-proxy",
        "--cn-segments", str(seg_path),
        "--output-epitopes", str(rna_tsv),
        "--output-ascii-report", str(rna_txt),
    ])
    reloaded_rna = EpitopeDataset.load(rna_tsv)
    rna_audit = reloaded_rna.selection["clonality_audit"]
    rna_purity_prov = rna_audit["direct_dna_provenance"]["purity"]
    assert rna_purity_prov["status"] == "rna_proxy_fallback"
    assert rna_purity_prov["modality"] == "rna_proxy"
    assert rna_purity_prov["allow_rna_purity_proxy"] is True
    assert rna_purity_prov["quantity"] == "rna_tumor_content_estimate"
    assert rna_purity_prov["ci"] == [0.35, 0.75]
    assert "trufflepig@0.12.0:trufflepig-b16-only" in rna_txt.read_text(encoding="utf-8")


def test_rna_purity_proxy_preserves_explicit_region_timepoint_and_fraction_constraints():
    """RNA purity proxy fallback must never bypass target_region, target_timepoint, or target_fraction (#1181)."""
    rna_est = _rna_estimate(
        specimen_id="PT010-T1",
        aliquot_id="RNA-T1-A",
        point=0.54,
        lower=0.38,
        upper=0.70,
        fraction="unsorted_bulk",
    )
    rna_est["specimen"]["collection_timepoint"] = "baseline"
    rna_est["specimen"]["anatomic_region"] = "primary_lung"
    payload = _record("PT010-T1", [rna_est])

    # Incompatible timepoint -> rejected
    with pytest.raises(ValueError, match="specimen scope constraints"):
        resolve_purity_evidence(
            payload,
            target_timepoint="relapse",
            allow_rna_purity_proxy=True,
        )

    # Incompatible region -> rejected
    with pytest.raises(ValueError, match="specimen scope constraints"):
        resolve_purity_evidence(
            payload,
            target_region="metastasis",
            allow_rna_purity_proxy=True,
        )

    # Combined incompatible timepoint + region -> rejected
    with pytest.raises(ValueError, match="specimen scope constraints"):
        resolve_purity_evidence(
            payload,
            target_timepoint="relapse",
            target_region="metastasis",
            allow_rna_purity_proxy=True,
        )

    # Incompatible enrichment fraction -> rejected even when sole RNA estimate
    with pytest.raises(ValueError, match="specimen scope constraints"):
        resolve_purity_evidence(
            payload,
            target_fraction="sorted_tumor",
            allow_rna_purity_proxy=True,
        )

    # Legitimate distinct DNA vs RNA aliquot ID within MATCHED (fraction, timepoint, region) succeeds with warning
    matched_diff_aliquot = resolve_purity_evidence(
        payload,
        target_aliquot_id="DNA-T1-A",
        target_fraction="unsorted_bulk",
        target_timepoint="baseline",
        target_region="primary_lung",
        allow_rna_purity_proxy=True,
    )
    assert matched_diff_aliquot.status == "rna_proxy_fallback"
    assert matched_diff_aliquot.tumor_purity == pytest.approx(0.54)
    assert any("distinct from requested target aliquot" in w for w in matched_diff_aliquot.warnings)

    # Distinct aliquot ID WITH mismatched region/timepoint/fraction still rejected
    with pytest.raises(ValueError, match="specimen scope constraints"):
        resolve_purity_evidence(
            payload,
            target_aliquot_id="DNA-T1-A",
            target_fraction="sorted_tumor",
            target_timepoint="baseline",
            target_region="primary_lung",
            allow_rna_purity_proxy=True,
        )


@pytest.mark.parametrize("bad_bool", ["false", "true", "0", 0, 1])
def test_purity_evidence_rejects_non_boolean_is_calibrated_ci(bad_bool):
    """Non-boolean is_calibrated_ci values such as string 'false' must be rejected (#1183)."""
    est = _dna_estimate(
        specimen_id="PT011-T1",
        point=0.60,
        lower=0.52,
        upper=0.68,
        interval_type="bootstrap_interval",
        is_calibrated_ci=bad_bool,
    )
    payload = _record("PT011-T1", [est])
    with pytest.raises(TypeError, match="is_calibrated_ci must be a JSON boolean"):
        resolve_purity_evidence(payload)

    # Literal booleans remain accepted with exact semantics
    est_false = _dna_estimate(
        specimen_id="PT011-T1",
        point=0.60,
        lower=0.52,
        upper=0.68,
        interval_type="bootstrap_interval",
        is_calibrated_ci=False,
    )
    resolved_false = resolve_purity_evidence(_record("PT011-T1", [est_false]))
    assert resolved_false.is_calibrated_ci is False

    est_true = _dna_estimate(
        specimen_id="PT011-T1",
        point=0.60,
        lower=0.52,
        upper=0.68,
        interval_type="bootstrap_interval",
        is_calibrated_ci=True,
    )
    resolved_true = resolve_purity_evidence(_record("PT011-T1", [est_true]))
    assert resolved_true.is_calibrated_ci is True
