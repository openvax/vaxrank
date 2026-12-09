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

"""Opt-in NVIDIA/Arc CodonFM (Encodon) mRNA CDS scoring and optimization backend.

Provides an isolated subprocess integration for the open-weight CodonFM Encodon
family (https://github.com/NVIDIA-BioNeMo/CodonFM; 80M, 600M, 1B, 1B-CDWT, 5B,
and 5B-CDWT checkpoints) without pulling PyTorch/BioNeMo into Vaxrank's core
runtime.

Scientific caveats:
- CodonFM is pretrained on natural coding sequences and validated on intact
  proteins (GFP, luciferase, antibodies). Concatenated polyepitope mRNA
  constructs lack natural inter-epitope codon coevolution, so this backend is
  strictly opt-in/experimental.
- Manufacturing and IVT constraints (GC bounds, homopolymers, cryptic T7
  terminators, restriction sites, uridine depletion, frozen_segments) are still
  enforced via DnaChisel; exact translation is always verified after inference.

Issue: openvax/vaxrank#1037.
"""

from __future__ import annotations

from dataclasses import dataclass
import json
import math
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
from typing import Any, Optional

from biotite.sequence import NucleotideSequence


CODONFM_MAX_CODONS = 2046


@dataclass(frozen=True)
class CodonFMModelSpec:
    """Published CodonFM Encodon checkpoint metadata."""

    alias: str
    repo_id: str
    params_millions: int
    layers: int
    hidden_size: int
    masking: str
    max_codons: int = CODONFM_MAX_CODONS


CODONFM_MODELS: dict[str, CodonFMModelSpec] = {
    "80m": CodonFMModelSpec(
        alias="80m",
        repo_id="nvidia/NV-CodonFM-Encodon-80M-v1",
        params_millions=77,
        layers=6,
        hidden_size=1024,
        masking="random_mlm",
    ),
    "600m": CodonFMModelSpec(
        alias="600m",
        repo_id="nvidia/NV-CodonFM-Encodon-600M-v1",
        params_millions=609,
        layers=12,
        hidden_size=2048,
        masking="random_mlm",
    ),
    "1b": CodonFMModelSpec(
        alias="1b",
        repo_id="nvidia/NV-CodonFM-Encodon-1B-v1",
        params_millions=911,
        layers=18,
        hidden_size=2048,
        masking="random_mlm",
    ),
    "1b-cdwt": CodonFMModelSpec(
        alias="1b-cdwt",
        repo_id="nvidia/NV-CodonFM-Encodon-Cdwt-1B-v1",
        params_millions=911,
        layers=18,
        hidden_size=2048,
        masking="codon_frequency_weighted",
    ),
    "5b": CodonFMModelSpec(
        alias="5b",
        repo_id="nvidia/CodonFM-Encodon-5B-v1",
        params_millions=5000,
        layers=24,
        hidden_size=4096,
        masking="random_mlm",
    ),
    "5b-cdwt": CodonFMModelSpec(
        alias="5b-cdwt",
        repo_id="nvidia/CodonFM-Encodon-5B-CDWT-v1",
        params_millions=5000,
        layers=24,
        hidden_size=4096,
        masking="codon_frequency_weighted",
    ),
}

# Standard genetic code (DNA codons -> 1-letter amino acid).
STANDARD_SYNONYMOUS_CODONS: dict[str, tuple[str, ...]] = {
    "A": ("GCT", "GCC", "GCA", "GCG"),
    "C": ("TGT", "TGC"),
    "D": ("GAT", "GAC"),
    "E": ("GAA", "GAG"),
    "F": ("TTT", "TTC"),
    "G": ("GGT", "GGC", "GGA", "GGG"),
    "H": ("CAT", "CAC"),
    "I": ("ATT", "ATC", "ATA"),
    "K": ("AAA", "AAG"),
    "L": ("TTA", "TTG", "CTT", "CTC", "CTA", "CTG"),
    "M": ("ATG",),
    "N": ("AAT", "AAC"),
    "P": ("CCT", "CCC", "CCA", "CCG"),
    "Q": ("CAA", "CAG"),
    "R": ("CGT", "CGC", "CGA", "CGG", "AGA", "AGG"),
    "S": ("TCT", "TCC", "TCA", "TCG", "AGT", "AGC"),
    "T": ("ACT", "ACC", "ACA", "ACG"),
    "V": ("GTT", "GTC", "GTA", "GTG"),
    "W": ("TGG",),
    "Y": ("TAT", "TAC"),
}


def resolve_codonfm_model(model: str) -> str:
    """Resolve a CodonFM size alias, Hugging Face repo ID, or local checkpoint path."""
    raw = str(model or "").strip()
    if not raw:
        raise ValueError("CodonFM model identifier must be nonempty")
    key = raw.lower()
    if key in CODONFM_MODELS:
        return CODONFM_MODELS[key].repo_id
    expanded = os.path.expanduser(raw)
    if (
        raw.startswith(("/", "./", "../", "~"))
        or Path(expanded).exists()
        or "/" in raw
    ):
        return expanded if raw.startswith("~") else raw
    known = ", ".join(sorted(CODONFM_MODELS))
    raise ValueError(
        f"Unknown CodonFM model alias {model!r}. Use one of ({known}), "
        f"a Hugging Face repo ID (org/model), or a local checkpoint path."
    )


def random_synonymous_reverse_translate(amino_acids: str, rng: random.Random) -> str:
    """Deterministically sample a valid synonymous DNA CDS for ``amino_acids``."""
    codons = []
    for aa in amino_acids:
        choices = STANDARD_SYNONYMOUS_CODONS.get(aa)
        if not choices:
            raise ValueError(f"Unsupported amino acid {aa!r} for synonymous reverse translation")
        codons.append(rng.choice(choices))
    return "".join(codons)


def _verify_cds_translation(
    dna: str,
    amino_acids: str,
    frozen_segments: tuple[tuple[int, int, str], ...] = (),
    *,
    label: str = "CodonFM",
) -> str:
    seq = str(dna or "").strip().upper().replace("U", "T")
    expected_len = len(amino_acids) * 3
    if len(seq) != expected_len or any(ch not in "ACGT" for ch in seq):
        raise RuntimeError(
            f"{label} returned invalid CDS length/alphabet (expected {expected_len} ACGT nt, "
            f"got {len(seq)} nt)."
        )
    translated = str(NucleotideSequence(seq).translate(complete=True))
    if translated != amino_acids:
        raise RuntimeError(
            f"{label} output did not translate back to the requested amino-acid sequence."
        )
    for start_aa, end_aa, blessed_dna in frozen_segments:
        expected_slice = blessed_dna.upper().replace("U", "T")
        actual_slice = seq[start_aa * 3:end_aa * 3]
        if actual_slice != expected_slice:
            raise RuntimeError(
                f"{label} mutated frozen segment [{start_aa}:{end_aa}] "
                f"(expected {expected_slice!r}, got {actual_slice!r})."
            )
    return seq


def _build_worker_script() -> str:
    """Self-contained isolated worker script invoking NVIDIA-BioNeMo/CodonFM."""
    return r"""
import gc
import json
import os
from pathlib import Path
import sys

_protocol_stdout = sys.stdout
sys.stdout = sys.stderr

payload = json.loads(sys.stdin.read())
codonfm_home = payload.get("codonfm_home") or os.environ.get("CODONFM_HOME") or ""
if codonfm_home:
    sys.path.insert(0, str(Path(codonfm_home).expanduser().resolve()))

try:
    import types
    import torch
    import torch.nn.functional as F

    # Upstream CodonFM imports xformers.ops.memory_efficient_attention unconditionally.
    # Fall back to PyTorch's native scaled_dot_product_attention when xformers or
    # its optional mslk backend is unavailable (e.g. CPU, MPS, or mismatched CUDA wheels).
    _need_xformers_shim = False
    try:
        import xformers.ops as _xops
        _ = getattr(_xops, "memory_efficient_attention")
    except Exception:
        _need_xformers_shim = True

    if _need_xformers_shim:
        def _sdpa_memory_efficient_attention(query, key, value, attn_bias=None, p=0.0, scale=None, op=None):
            q = query.transpose(1, 2)
            k = key.transpose(1, 2)
            v = value.transpose(1, 2)
            out = F.scaled_dot_product_attention(
                q, k, v, attn_mask=attn_bias, dropout_p=p, scale=scale,
            )
            return out.transpose(1, 2).contiguous()

        _xops_mod = types.ModuleType("xformers.ops")
        _xops_mod.memory_efficient_attention = _sdpa_memory_efficient_attention
        _xformers_mod = sys.modules.get("xformers")
        if _xformers_mod is None:
            _xformers_mod = types.ModuleType("xformers")
            sys.modules["xformers"] = _xformers_mod
        _xformers_mod.ops = _xops_mod
        sys.modules["xformers.ops"] = _xops_mod

    from src.data.metadata import MetadataFields
    from src.inference.encodon import EncodonInference
    from src.inference.task_types import TaskTypes
except ImportError as error:
    sys.stderr.write(
        "CodonFM backend unavailable: could not import NVIDIA-BioNeMo/CodonFM "
        f"(src.inference.encodon) or torch ({error}). Clone "
        "https://github.com/NVIDIA-BioNeMo/CodonFM and set CODONFM_HOME "
        "(and CODONFM_PYTHON if using a dedicated environment), or supply "
        "mrna.cds_optimization.codonfm_executable.\n"
    )
    raise SystemExit(2)

model_ref = payload["model"]
model_path = Path(model_ref).expanduser()
_looks_local = (
    model_ref.startswith(("/", "./", "../", "~"))
    or model_ref.endswith((".safetensors", ".ckpt"))
)
if model_path.exists():
    if model_path.is_dir():
        safetensors = sorted(model_path.glob("*.safetensors"))
        ckpts = sorted(model_path.glob("*.ckpt"))
        if safetensors:
            model_path = safetensors[0]
        elif ckpts:
            model_path = ckpts[0]
        else:
            sys.stderr.write(
                f"No .safetensors or .ckpt checkpoint found in local directory {model_path}.\n"
            )
            raise SystemExit(2)
elif _looks_local:
    sys.stderr.write(f"Local CodonFM checkpoint path does not exist: {model_path}\n")
    raise SystemExit(2)
else:
    try:
        from huggingface_hub import snapshot_download
    except ImportError as error:
        sys.stderr.write(
            f"CodonFM model {model_ref!r} is not a local path and huggingface_hub "
            f"is unavailable ({error}).\n"
        )
        raise SystemExit(2)
    snap_dir = Path(
        snapshot_download(
            repo_id=model_ref,
            allow_patterns=["*.safetensors", "*.ckpt", "config.json"],
        )
    )
    safetensors = sorted(snap_dir.glob("*.safetensors"))
    ckpts = sorted(snap_dir.glob("*.ckpt"))
    if safetensors:
        model_path = safetensors[0]
    elif ckpts:
        model_path = ckpts[0]
    else:
        sys.stderr.write(
            f"No .safetensors or .ckpt checkpoint found in Hugging Face snapshot {snap_dir}.\n"
        )
        raise SystemExit(2)

device_req = str(payload.get("device") or "auto").lower()
if device_req == "auto":
    if torch.cuda.is_available():
        device = "cuda"
    elif getattr(torch.backends, "mps", None) is not None and torch.backends.mps.is_available():
        device = "mps"
    else:
        device = "cpu"
else:
    device = device_req

is_cuda = device == "cuda" or device.startswith("cuda:")
if is_cuda and not torch.cuda.is_available():
    sys.stderr.write(f"Requested CodonFM device {device!r} but CUDA is unavailable.\n")
    raise SystemExit(2)

dtype = torch.float32
if is_cuda:
    major, _ = torch.cuda.get_device_capability(device)
    dtype = (
        torch.bfloat16
        if major >= 8 and torch.cuda.is_bf16_supported()
        else torch.float16
    )

mode = payload["mode"]
task_type = (
    TaskTypes.FITNESS_PREDICTION
    if mode == "score"
    else TaskTypes.MASKED_LANGUAGE_MODELING
)
runner = EncodonInference(model_path=str(model_path), task_type=task_type)
try:
    runner.configure_model()
except RuntimeError as error:
    msg = str(error)
    if "layer_norm_weight" in msg or "Missing key(s) in state_dict" in msg:
        sys.stderr.write(
            f"Failed to load CodonFM checkpoint {model_ref!r} into EncodonInference ({msg}). "
            "TransformerEngine (TE) checkpoints require bionemo-recipes + transformer_engine "
            "via a custom codonfm_executable; use a standard Encodon checkpoint "
            "(80m, 600m, 1b, 1b-cdwt, 5b, 5b-cdwt) with the built-in worker.\n"
        )
        raise SystemExit(2)
    raise
runner.model.to(device=device, dtype=dtype)
runner.model.eval()
tokenizer = runner.tokenizer


def _make_batch(full_ids):
    pad_len = (-len(full_ids)) % 8
    padded_ids = full_ids + [tokenizer.pad_token_id] * pad_len
    mask = [1] * len(full_ids) + [0] * pad_len
    input_ids = torch.tensor([padded_ids], dtype=torch.long, device=device)
    attention_mask = torch.tensor([mask], dtype=torch.long, device=device)
    return {
        MetadataFields.INPUT_IDS: input_ids,
        MetadataFields.ATTENTION_MASK: attention_mask,
    }


if mode == "score":
    sequences = payload["sequences"]
    scores = []
    with torch.no_grad():
        for seq in sequences:
            codons = [seq[i:i + 3] for i in range(0, len(seq), 3)]
            full_ids = [tokenizer.cls_token_id] + tokenizer.convert_tokens_to_ids(codons) + [tokenizer.sep_token_id]
            batch = _make_batch(full_ids)
            out = runner.predict_fitness(batch)
            scores.append(float(out.fitness[0]))
    _protocol_stdout.write(json.dumps({"scores": scores, "model": str(model_ref), "device": device}))
    _protocol_stdout.flush()
elif mode == "refine":
    seq = payload["sequence"]
    amino_acids = payload["amino_acids"]
    synonymous = payload["synonymous_codons"]
    frozen_positions = set(payload.get("frozen_codon_indices", []))
    rounds = int(payload.get("rounds", 2))
    mask_id = tokenizer.mask_token_id
    codons = [seq[i:i + 3] for i in range(0, len(seq), 3)]
    with torch.no_grad():
        for _ in range(rounds):
            changed = False
            for idx, aa in enumerate(amino_acids):
                if idx in frozen_positions:
                    continue
                options = synonymous[aa]
                if len(options) <= 1:
                    continue
                codon_ids = tokenizer.convert_tokens_to_ids(codons)
                full_ids = [tokenizer.cls_token_id] + codon_ids + [tokenizer.sep_token_id]
                full_ids[idx + 1] = mask_id
                output = runner.model(_make_batch(full_ids))
                pos_logits = output.logits[0, idx + 1].float()
                opt_ids = tokenizer.convert_tokens_to_ids(list(options))
                best_opt = max(
                    zip(options, opt_ids),
                    key=lambda pair: float(pos_logits[pair[1]].item()),
                )[0]
                if best_opt != codons[idx]:
                    codons[idx] = best_opt
                    changed = True
            if not changed:
                break
    refined = "".join(codons)
    _protocol_stdout.write(json.dumps({"sequence": refined, "model": str(model_ref), "device": device}))
    _protocol_stdout.flush()
else:
    sys.stderr.write(f"Unknown CodonFM worker mode: {mode!r}\n")
    raise SystemExit(2)

del runner
gc.collect()
if is_cuda:
    torch.cuda.empty_cache()
"""


def _invoke_codonfm_sidecar(
    payload: dict[str, Any],
    *,
    codonfm_executable: Optional[str] = None,
    codonfm_python: Optional[str] = None,
    codonfm_home: Optional[str] = None,
    timeout_seconds: float = 300.0,
) -> dict[str, Any]:
    """Run CodonFM inference in an isolated subprocess via JSON stdin/stdout."""
    exe_setting = (
        codonfm_executable
        or os.environ.get("CODONFM_EXECUTABLE")
        or ""
    ).strip()
    if exe_setting:
        expanded_exe = os.path.expanduser(exe_setting)
        resolved_exe = shutil.which(expanded_exe) or (
            expanded_exe if Path(expanded_exe).is_file() else None
        )
        if resolved_exe is None:
            raise RuntimeError(
                f"CodonFM executable {exe_setting!r} not found. "
                "Set mrna.cds_optimization.codonfm_executable or CODONFM_EXECUTABLE to a valid path."
            )
        cmd = [resolved_exe]
    else:
        py_setting = (
            codonfm_python
            or os.environ.get("CODONFM_PYTHON")
            or sys.executable
        )
        expanded_py = os.path.expanduser(py_setting)
        resolved_py = shutil.which(expanded_py) or (
            expanded_py if Path(expanded_py).is_file() else None
        )
        if resolved_py is None:
            raise RuntimeError(
                f"CodonFM Python interpreter {py_setting!r} not found. "
                "Set mrna.cds_optimization.codonfm_python or CODONFM_PYTHON."
            )
        cmd = [resolved_py, "-c", _build_worker_script()]

    wire_payload = dict(payload)
    if codonfm_home:
        wire_payload["codonfm_home"] = codonfm_home
    elif os.environ.get("CODONFM_HOME"):
        wire_payload["codonfm_home"] = os.environ["CODONFM_HOME"]

    try:
        proc = subprocess.run(
            cmd,
            input=json.dumps(wire_payload),
            text=True,
            capture_output=True,
            timeout=timeout_seconds,
            check=False,
        )
    except subprocess.TimeoutExpired as error:
        raise RuntimeError(
            f"CodonFM subprocess timed out after {timeout_seconds:g}s."
        ) from error

    if proc.returncode != 0:
        detail = (proc.stderr or proc.stdout or "").strip()
        raise RuntimeError(
            f"CodonFM exited with status {proc.returncode}: {detail}"
        )
    try:
        result = json.loads(proc.stdout)
    except json.JSONDecodeError as error:
        raise RuntimeError(
            f"CodonFM returned invalid JSON output: {proc.stdout[:200]!r}"
        ) from error
    if not isinstance(result, dict):
        raise RuntimeError("CodonFM worker must return a JSON object")
    return result


def score_cds_candidates_with_codonfm(
    candidates: list[str],
    *,
    model: str = "80m",
    device: str = "auto",
    codonfm_executable: Optional[str] = None,
    codonfm_python: Optional[str] = None,
    codonfm_home: Optional[str] = None,
    timeout_seconds: float = 300.0,
) -> list[float]:
    """Score complete coding DNA candidates via CodonFM fitness/log-likelihood."""
    if not candidates:
        return []
    resolved_model = resolve_codonfm_model(model)
    max_codons = CODONFM_MODELS.get(str(model).strip().lower(), CodonFMModelSpec(
        alias="custom", repo_id=resolved_model, params_millions=0, layers=0,
        hidden_size=0, masking="unknown",
    )).max_codons
    normalized: list[str] = []
    for seq in candidates:
        clean = str(seq).strip().upper().replace("U", "T")
        if not clean or len(clean) % 3 != 0 or any(ch not in "ACGT" for ch in clean):
            raise ValueError(
                f"CodonFM expects ACGT coding sequences divisible by 3; got length {len(clean)}"
            )
        if len(clean) // 3 > max_codons:
            raise ValueError(
                f"CDS length {len(clean) // 3} codons exceeds CodonFM context window "
                f"({max_codons} codons)."
            )
        normalized.append(clean)

    response = _invoke_codonfm_sidecar(
        {
            "mode": "score",
            "model": resolved_model,
            "device": device,
            "sequences": normalized,
        },
        codonfm_executable=codonfm_executable,
        codonfm_python=codonfm_python,
        codonfm_home=codonfm_home,
        timeout_seconds=timeout_seconds,
    )
    raw_scores = response.get("scores")
    if not isinstance(raw_scores, list) or len(raw_scores) != len(normalized):
        raise RuntimeError(
            f"CodonFM returned {type(raw_scores).__name__} scores; expected {len(normalized)} numbers"
        )
    scores: list[float] = []
    for val in raw_scores:
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(float(val)):
            raise RuntimeError(f"CodonFM returned non-finite score: {val!r}")
        scores.append(float(val))
    return scores


def refine_cds_with_codonfm(
    seed_dna: str,
    amino_acids: str,
    *,
    frozen_segments: tuple[tuple[int, int, str], ...] = (),
    model: str = "80m",
    device: str = "auto",
    rounds: int = 2,
    codonfm_executable: Optional[str] = None,
    codonfm_python: Optional[str] = None,
    codonfm_home: Optional[str] = None,
    timeout_seconds: float = 300.0,
) -> str:
    """Run bounded synonymous masked-codon refinement on ``seed_dna`` via CodonFM."""
    clean_seed = _verify_cds_translation(
        seed_dna, amino_acids, frozen_segments, label="CodonFM seed"
    )
    unsupported = sorted({aa for aa in amino_acids if aa not in STANDARD_SYNONYMOUS_CODONS})
    if unsupported:
        raise ValueError(
            f"Unsupported amino acid(s) {unsupported!r} for CodonFM synonymous refinement"
        )
    resolved_model = resolve_codonfm_model(model)
    n_codons = len(amino_acids)
    if n_codons > CODONFM_MAX_CODONS:
        raise ValueError(
            f"CDS length {n_codons} codons exceeds CodonFM context window "
            f"({CODONFM_MAX_CODONS} codons)."
        )
    frozen_codon_indices = sorted({
        pos
        for start_aa, end_aa, _ in frozen_segments
        for pos in range(start_aa, end_aa)
    })
    response = _invoke_codonfm_sidecar(
        {
            "mode": "refine",
            "model": resolved_model,
            "device": device,
            "sequence": clean_seed,
            "amino_acids": amino_acids,
            "synonymous_codons": {
                aa: list(codons) for aa, codons in STANDARD_SYNONYMOUS_CODONS.items()
            },
            "frozen_codon_indices": frozen_codon_indices,
            "rounds": int(rounds),
        },
        codonfm_executable=codonfm_executable,
        codonfm_python=codonfm_python,
        codonfm_home=codonfm_home,
        timeout_seconds=timeout_seconds,
    )
    refined = response.get("sequence")
    if not isinstance(refined, str):
        raise RuntimeError("CodonFM refine response missing 'sequence' string")
    return _verify_cds_translation(
        refined, amino_acids, frozen_segments, label="CodonFM"
    )
