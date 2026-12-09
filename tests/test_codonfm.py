"""Tests for the opt-in NVIDIA/Arc CodonFM (Encodon) mRNA CDS backend (#1037)."""

from __future__ import annotations

import json
import stat
import sys
from pathlib import Path

from biotite.sequence import NucleotideSequence
import pytest

from vaxrank.cli.arg_parser import parse_vaxrank_args
from vaxrank.codonfm import (
    CODONFM_MAX_CODONS,
    CODONFM_MODELS,
    resolve_codonfm_model,
    score_cds_candidates_with_codonfm,
)
from vaxrank.config.loader import load_vaxrank_config
from vaxrank.mrna import codon_optimize
from vaxrank.mrna_cds import MRNACDSOptimizationPolicy, compute_mrna_sequence_qc


def _write_mock_sidecar(tmp_path: Path, body: str, name: str = "mock_codonfm.py") -> Path:
    script = tmp_path / name
    script.write_text(f"#!{sys.executable}\n{body}\n", encoding="utf8")
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    return script


@pytest.mark.parametrize(
    "alias,expected_repo",
    [
        ("80m", "nvidia/NV-CodonFM-Encodon-80M-v1"),
        ("600m", "nvidia/NV-CodonFM-Encodon-600M-v1"),
        ("1b", "nvidia/NV-CodonFM-Encodon-1B-v1"),
        ("1b-cdwt", "nvidia/NV-CodonFM-Encodon-Cdwt-1B-v1"),
        ("5b", "nvidia/CodonFM-Encodon-5B-v1"),
        ("5b-cdwt", "nvidia/CodonFM-Encodon-5B-CDWT-v1"),
    ],
)
def test_resolve_codonfm_model_aliases(alias, expected_repo):
    assert resolve_codonfm_model(alias) == expected_repo
    assert resolve_codonfm_model(alias.upper()) == expected_repo
    assert alias in CODONFM_MODELS
    assert set(CODONFM_MODELS) == {"80m", "600m", "1b", "1b-cdwt", "5b", "5b-cdwt"}


def test_resolve_codonfm_model_custom_repo_path_and_invalid(tmp_path):
    assert resolve_codonfm_model("org/custom-encodon") == "org/custom-encodon"
    ckpt = tmp_path / "model.safetensors"
    ckpt.write_bytes(b"")
    assert resolve_codonfm_model(str(ckpt)) == str(ckpt)
    with pytest.raises(ValueError, match="Unknown CodonFM model alias"):
        resolve_codonfm_model("not-a-model")


def test_codonfm_rerank_scores_diverse_synthesis_safe_candidates_and_respects_frozen(tmp_path):
    aa = "MKLAVLVAGLSLGSVQAAKRFHATISFDTDTGLKQALETGSGSG"
    blessed = "TTCCATGCT"  # FHA at aa[20:23]
    assert aa[20:23] == "FHA"
    log_path = tmp_path / "payload.json"

    # Mock sidecar prefers candidates with higher 'A' content (distinct from default best-codon GC-rich choice)
    sidecar = _write_mock_sidecar(
        tmp_path,
        f"""
import json, sys
payload = json.loads(sys.stdin.read())
open({str(log_path)!r}, "w").write(json.dumps(payload))
assert payload["mode"] == "score"
assert payload["model"] == "nvidia/NV-CodonFM-Encodon-600M-v1"
scores = [seq.count("A") / len(seq) for seq in payload["sequences"]]
sys.stdout.write(json.dumps({{"scores": scores, "model": payload["model"], "device": "cpu"}}))
""",
    )

    policy = MRNACDSOptimizationPolicy.synthesis_safe(
        optimizer="codonfm",
        codonfm_model="600m",
        codonfm_mode="rerank",
        codonfm_num_candidates=6,
        codonfm_seed=7,
        codonfm_executable=str(sidecar),
        avoid_restriction_sites=("BsaI",),
    )
    dna = codon_optimize(
        aa,
        species="h_sapiens",
        frozen_segments=[(20, 23, blessed)],
        cds_optimization=policy,
    )
    assert len(dna) == len(aa) * 3
    assert str(NucleotideSequence(dna).translate(complete=True)) == aa
    assert dna[20 * 3:23 * 3] == blessed

    recorded = json.loads(log_path.read_text(encoding="utf8"))
    assert len(recorded["sequences"]) >= 4
    assert len(set(recorded["sequences"])) == len(recorded["sequences"])
    # Selected sequence must be the max-scoring candidate returned by the sidecar.
    expected_best = max(recorded["sequences"], key=lambda s: s.count("A") / len(s))
    assert dna == expected_best

    # Synthesis constraints stay enforced on the selected candidate.
    qc = compute_mrna_sequence_qc(dna, species="h_sapiens", policy=policy)
    assert qc["max_homopolymer_length"] <= 5
    assert qc["t7_terminator_count"] == 0
    assert qc["synthesis_flags"] == []


def test_codonfm_iterative_refines_synonymously_and_repairs_hard_constraints(tmp_path):
    # Include a peptide containing a BsaI-able sequence region (GGTCTC = Gly-Leu)
    aa = "MGLAVLVAGLSLGSVQAGL"
    blessed = "GCTGTATTG"  # AVL at aa[3:6]

    # Mock iterative sidecar intentionally introduces a BsaI site (GGTCTC) at GL (aa[1:3])
    # and switches synonymous codons elsewhere while preserving translation and frozen_segments.
    sidecar = _write_mock_sidecar(
        tmp_path,
        """
import json, sys
payload = json.loads(sys.stdin.read())
assert payload["mode"] == "refine"
assert payload["model"] == "nvidia/NV-CodonFM-Encodon-Cdwt-1B-v1"
assert payload["frozen_codon_indices"] == [3, 4, 5]
codons = [payload["sequence"][i:i+3] for i in range(0, len(payload["sequence"]), 3)]
codons[1] = "GGT"  # G
codons[2] = "CTC"  # L -> GGTCTC is a BsaI recognition site!
codons[6] = "GTA"  # V (synonymous change away from default GTG)
sys.stdout.write(json.dumps({"sequence": "".join(codons), "model": payload["model"], "device": "cpu"}))
""",
    )

    policy = MRNACDSOptimizationPolicy(
        optimizer="codonfm",
        codonfm_model="1b-cdwt",
        codonfm_mode="iterative",
        codonfm_rounds=2,
        codonfm_executable=str(sidecar),
        avoid_restriction_sites=("BsaI",),
    )
    dna = codon_optimize(
        aa,
        species="h_sapiens",
        frozen_segments=[(3, 6, blessed)],
        cds_optimization=policy,
    )
    assert str(NucleotideSequence(dna).translate(complete=True)) == aa
    assert dna[3 * 3:6 * 3] == blessed
    # BsaI site introduced by the model was repaired by DnaChisel constraint-only pass
    assert "GGTCTC" not in dna and "GAGACC" not in dna
    # Non-violating synonymous CodonFM choice at codon 6 was preserved!
    assert dna[6 * 3:7 * 3] == "GTA"


def test_codonfm_fails_closed_on_bad_translation_frozen_mutation_and_missing_runtime(tmp_path):
    aa = "MKLAVLVAGL"
    blessed = "GCTGTATTG"  # AVL at aa[3:6]

    bad_translate = _write_mock_sidecar(
        tmp_path,
        """
import json, sys
payload = json.loads(sys.stdin.read())
# Mutate codon 0 from ATG (M) to TTT (F)
bad = "TTT" + payload["sequence"][3:]
sys.stdout.write(json.dumps({"sequence": bad}))
""",
        name="bad_translate.py",
    )
    with pytest.raises(RuntimeError, match="did not translate back"):
        codon_optimize(
            aa,
            species="h_sapiens",
            cds_optimization=MRNACDSOptimizationPolicy(
                optimizer="codonfm",
                codonfm_mode="iterative",
                codonfm_executable=str(bad_translate),
            ),
        )

    bad_frozen = _write_mock_sidecar(
        tmp_path,
        """
import json, sys
payload = json.loads(sys.stdin.read())
# Synonymous mutation inside frozen_segment [3:6]: GCT->GCC
codons = [payload["sequence"][i:i+3] for i in range(0, len(payload["sequence"]), 3)]
codons[3] = "GCC"
sys.stdout.write(json.dumps({"sequence": "".join(codons)}))
""",
        name="bad_frozen.py",
    )
    with pytest.raises(RuntimeError, match="mutated frozen segment"):
        codon_optimize(
            aa,
            species="h_sapiens",
            frozen_segments=[(3, 6, blessed)],
            cds_optimization=MRNACDSOptimizationPolicy(
                optimizer="codonfm",
                codonfm_mode="iterative",
                codonfm_executable=str(bad_frozen),
            ),
        )

    bad_score = _write_mock_sidecar(
        tmp_path,
        """
import json, sys
sys.stdin.read()
sys.stdout.write(json.dumps({"scores": [float("nan")]}))
""",
        name="bad_score.py",
    )
    with pytest.raises(RuntimeError, match="non-finite|invalid JSON"):
        score_cds_candidates_with_codonfm(["ATGAAAGCT"], codonfm_executable=str(bad_score))

    with pytest.raises(RuntimeError, match="not found"):
        codon_optimize(
            aa,
            species="h_sapiens",
            cds_optimization=MRNACDSOptimizationPolicy(
                optimizer="codonfm",
                codonfm_executable=str(tmp_path / "missing_codonfm"),
            ),
        )

    with pytest.raises(ValueError, match="exceeds CodonFM context window"):
        codon_optimize(
            "A" * (CODONFM_MAX_CODONS + 1),
            species="h_sapiens",
            cds_optimization=MRNACDSOptimizationPolicy(optimizer="codonfm"),
        )


def test_codonfm_cli_flags_and_yaml_schema_roundtrip(tmp_path):
    parsed = parse_vaxrank_args([
        "--mhc-predictor", "random",
        "--mrna-codon-optimizer", "codonfm",
        "--mrna-codonfm-model", "5b-cdwt",
        "--mrna-codonfm-mode", "iterative",
    ])
    assert parsed.mrna_codon_optimizer == "codonfm"
    assert parsed.mrna_codonfm_model == "5b-cdwt"
    assert parsed.mrna_codonfm_mode == "iterative"

    cfg_path = tmp_path / "codonfm.yaml"
    cfg_path.write_text(
        "mrna:\n"
        "  cds_optimization:\n"
        "    optimizer: codonfm\n"
        "    codonfm_model: 1b-cdwt\n"
        "    codonfm_mode: rerank\n"
        "    codonfm_num_candidates: 4\n"
        "    codonfm_device: cpu\n",
        encoding="utf8",
    )
    merged = load_vaxrank_config(config_path=str(cfg_path))
    policy = MRNACDSOptimizationPolicy.resolve(merged["mrna"]["cds_optimization"])
    assert policy.optimizer == "codonfm"
    assert policy.codonfm_model == "1b-cdwt"
    assert policy.codonfm_mode == "rerank"
    assert policy.codonfm_num_candidates == 4
    assert policy.codonfm_device == "cpu"
    assert policy.has_active_constraints() is True

    # Default policy stays dnachisel with no active constraints.
    default_policy = MRNACDSOptimizationPolicy()
    assert default_policy.optimizer == "dnachisel"
    assert default_policy.has_active_constraints() is False


def test_codonfm_worker_script_runtime_invariants():
    from vaxrank.codonfm import _build_worker_script

    src = _build_worker_script()
    # Must parse cleanly as Python
    compile(src, "<codonfm-worker>", "exec")
    # Protocol stdout redirected so HF/Lightning logs never corrupt JSON
    assert "sys.stdout = sys.stderr" in src
    # Multiple-of-8 padding required by upstream CodonFM mha.py
    assert "pad_len = (-len(full_ids)) % 8" in src
    # CLS/SEP framing and idx + 1 offset for masked refinement
    assert "tokenizer.cls_token_id" in src
    assert "tokenizer.sep_token_id" in src
    assert "full_ids[idx + 1] = mask_id" in src
    # SDPA fallback when xformers/mslk is unavailable
    assert "scaled_dot_product_attention" in src
    # bf16 gated on Ampere+ (sm_80+) so Turing GPUs use fp16
    assert "major >= 8" in src
    # Local checkpoint directories resolved to *.safetensors/*.ckpt, and missing local paths fail without HF download
    assert "if model_path.is_dir():" in src
    assert "Local CodonFM checkpoint path does not exist" in src
    # Indexed CUDA devices (e.g. cuda:1) handled alongside bare cuda
    assert 'device.startswith("cuda:")' in src
    # Helpful diagnostic if a user passes an incompatible TE checkpoint to the built-in worker
    assert "TransformerEngine (TE) checkpoints" in src


def test_codonfm_tilde_executable_and_unsupported_aa(tmp_path, monkeypatch):
    from vaxrank.codonfm import refine_cds_with_codonfm

    monkeypatch.setenv("HOME", str(tmp_path))
    exe = _write_mock_sidecar(
        tmp_path,
        """
import json, sys
payload = json.loads(sys.stdin.read())
sys.stdout.write(json.dumps({"scores": [0.5 for _ in payload["sequences"]]}))
""",
        name="tilde_codonfm.py",
    )
    assert score_cds_candidates_with_codonfm(
        ["ATGAAAGCT"],
        codonfm_executable=f"~/{exe.name}",
    ) == [0.5]

    with pytest.raises(ValueError, match="Unsupported amino acid"):
        refine_cds_with_codonfm("ATGAAATGA", "MK*", codonfm_executable=str(exe))
