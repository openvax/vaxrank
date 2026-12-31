"""Exercise MHCtools' interpreter selection and actual subprocess protocol (#1128)."""

import hashlib
import importlib.util
import os
from pathlib import Path
import subprocess
import sys
import venv

from mhctools import PeptideInput
import pytest

from vaxrank.cleavage_inference import audit_pepsickle_inputs
from vaxrank.cli import entry_point
from vaxrank.processing import pepsickle_installed


def install_worker(tmp_path, monkeypatch):
    """An isolated Python with distinct package metadata, weights and deterministic scores."""
    import numpy as _host_numpy

    root = tmp_path / "worker"
    venv.EnvBuilder(symlinks=True).create(root)
    python = root / "bin" / "python"
    monkeypatch.delenv("PYTHONPATH", raising=False)
    site = Path(subprocess.check_output(
        [python, "-c", "import sysconfig; print(sysconfig.get_path('purelib'))"], text=True).strip())
    # Expose only host numpy (and any companion numpy.libs on manylinux) inside
    # the isolated worker venv without exposing host pepsickle or other packages.
    host_site = Path(_host_numpy.__file__).resolve().parent.parent
    for entry in host_site.glob("numpy*"):
        dest = site / entry.name
        if not dest.exists():
            dest.symlink_to(entry)
    # Lightweight pure-Python torch stub matching mhctools>=4.52.30's
    # predict_pepsickle_neural_batch protocol without importing full PyTorch.
    (site / "torch.py").write_text("""
from contextlib import nullcontext
import numpy as np

float32 = np.float32
float16 = np.float16
bfloat16 = np.float32

class _Device:
    def __init__(self, spec):
        self.type = str(spec).split(':', 1)[0].lower()
    def __eq__(self, other):
        return isinstance(other, _Device) and self.type == other.type

def device(spec):
    return spec if isinstance(spec, _Device) else _Device(spec)

def no_grad():
    return nullcontext()

def inference_mode():
    return nullcontext()

class _Tensor:
    def __init__(self, arr):
        self._arr = np.asarray(arr)
    def to(self, _dev, **_kw):
        return self
    def long(self):
        return _Tensor(self._arr.astype(np.int64))
    def float(self):
        return _Tensor(self._arr.astype(np.float32))
    def cpu(self):
        return self
    def numpy(self):
        return self._arr
    def numel(self):
        return int(self._arr.size)
    def pin_memory(self):
        return self
    def __getitem__(self, key):
        if isinstance(key, _Tensor):
            return _Tensor(self._arr[key._arr])
        return _Tensor(self._arr[key])
    def __add__(self, other):
        return _Tensor(self._arr + (other._arr if isinstance(other, _Tensor) else other))
    def __mul__(self, other):
        return _Tensor(self._arr * (other._arr if isinstance(other, _Tensor) else other))

def from_numpy(arr):
    return _Tensor(arr)

def full(shape, fill_value, **_kw):
    return _Tensor(np.full(shape, fill_value, dtype=np.float32))

def exp(t):
    return _Tensor(np.exp(t._arr))
""")
    package = site / "pepsickle"
    package.mkdir()
    (package / "__init__.py").touch()
    (package / "sequence_featurization_tools.py").write_text("""
_features = {ch: [0.0] * 40 for ch in "ABCDEFGHIJKLMNPQRSTUVWXYZ*"}
""")
    (package / "model_functions.py").write_text("""
import math
from pathlib import Path
import numpy as np
import torch

class _Param:
    def __init__(self):
        self.device = torch.device('cpu')

class _StubModel:
    def __init__(self, prob):
        self.prob = float(prob)
    def parameters(self):
        return iter([_Param()])
    def to(self, _device):
        return self
    def eval(self):
        return self
    def __call__(self, seq_in, *_extra):
        bsz = seq_in._arr.shape[0]
        log_p = math.log(max(self.prob, 1e-12))
        return torch._Tensor(np.full((bsz, 2), log_p, dtype=np.float32))

def initialize_epitope_model(human_only):
    if human_only and Path(__file__).with_name('missing-human').exists():
        raise RuntimeError('missing human weights')
    prob = 0.7 if human_only else 0.2
    return [_StubModel(prob), _StubModel(prob)]

initialize_digestion_gb_model = initialize_digestion_model = initialize_epitope_model

def predict_protein_cleavage_locations(sequence, model, **options):
    prob = model[0].prob if isinstance(model, (list, tuple)) else float(model)
    return [(i, aa, prob if i+1 < len(sequence) else 0.0) for i, aa in enumerate(sequence)]
""")
    weights = b"worker weights"
    (package / "trained_model_dict.pickle").write_bytes(weights)
    metadata = site / "pepsickle-9.8.7.dist-info"
    metadata.mkdir()
    (metadata / "METADATA").write_text("Metadata-Version: 2.1\nName: pepsickle\nVersion: 9.8.7\n")
    monkeypatch.setenv("PEPSICKLE_PYTHON", str(python))
    return hashlib.sha256(weights).hexdigest()


@pytest.mark.parametrize("host_installed", [False, True])
def test_audit_uses_selected_worker_even_when_host_differs(tmp_path, monkeypatch, caplog, host_installed):
    digest = install_worker(tmp_path, monkeypatch)
    if host_installed:
        host = tmp_path / "pepsickle"
        host.mkdir()
        (host / "__init__.py").touch()
        (host / "trained_model_dict.pickle").write_bytes(b"different host weights")
        monkeypatch.syspath_prepend(str(tmp_path))
    else:
        original = importlib.util.find_spec
        monkeypatch.setattr(importlib.util, "find_spec",
                            lambda name, *a, **kw: None if name == "pepsickle" else original(name, *a, **kw))
    entry_point.require_pepsickle_if_requested(["--processing-aware-annotation"])
    assert pepsickle_installed()
    assert not caplog.records
    for human_only, score in ((False, .2), (True, .7)):
        profile, = audit_pepsickle_inputs([PeptideInput("ACDE")], human_only=human_only)
        assert profile.status == "observations_returned", profile.error_message
        assert profile.model.version == "9.8.7"
        assert profile.model_asset_sha256 == digest
        assert profile.raw_residue_scores == (score, score, score, 0.)


def test_gb_override_does_not_supply_an_epitope_model(tmp_path, monkeypatch):
    install_worker(tmp_path, monkeypatch)
    host = tmp_path / "host"
    venv.EnvBuilder(symlinks=True).create(host)
    monkeypatch.setenv("PEPSICKLE_GB_PYTHON", os.environ["PEPSICKLE_PYTHON"])
    monkeypatch.delenv("PEPSICKLE_PYTHON")
    monkeypatch.setattr(sys, "executable", str(host / "bin" / "python"))
    assert not pepsickle_installed()


def test_changed_worker_after_cli_preflight_cannot_label_new_scores_with_old_hash(tmp_path, monkeypatch):
    from .test_processing import _ep

    original = install_worker(tmp_path, monkeypatch)
    status = entry_point.require_pepsickle_if_requested(["--processing-aware-annotation"])
    package, = (tmp_path / "worker").glob("lib/python*/site-packages/pepsickle")
    weights = b"new placeholder asset"
    (package / "trained_model_dict.pickle").write_bytes(weights)
    model = package / "model_functions.py"
    model.write_text(model.read_text().replace("else 0.2", "else 0.82"))
    epitopes = [_ep("ACDE", "AAACDEFFF", 2)]
    with pytest.raises(ValueError, match="Pepsickle runtime changed"):
        entry_point.annotate_predictions_with_processing([], epitopes, runtime_status=status)

    count, records = entry_point.annotate_predictions_with_processing([], epitopes)
    record, = records.values()
    assert count == 1 and record.c_term_cleavage_prob == 0.82
    assert record.model_asset_sha256 == hashlib.sha256(weights).hexdigest() != original


def test_audit_rejects_worker_replaced_between_probe_and_batch(tmp_path, monkeypatch):
    import mhctools

    install_worker(tmp_path, monkeypatch)
    probe = mhctools.pepsickle_runtime_status

    def replace_after_probe(*args, **kwargs):
        status = probe(*args, **kwargs)
        package, = (tmp_path / "worker").glob("lib/python*/site-packages/pepsickle")
        (package / "trained_model_dict.pickle").write_bytes(b"replacement weights")
        return status

    monkeypatch.setattr(mhctools, "pepsickle_runtime_status", replace_after_probe)
    profile, = audit_pepsickle_inputs([PeptideInput("ACDE")])
    assert profile.status == "failed"
    assert "Pepsickle runtime changed" in profile.error_message
    assert not profile.model_asset_sha256 and not profile.raw_residue_scores


def test_empty_worker_cannot_use_host_weights(tmp_path, monkeypatch):
    venv.EnvBuilder(symlinks=True).create(tmp_path)
    monkeypatch.delenv("PYTHONPATH", raising=False)
    monkeypatch.setenv("PEPSICKLE_PYTHON", str(tmp_path / "bin" / "python"))
    assert not pepsickle_installed()
    with pytest.raises(ValueError, match="PEPSICKLE_PYTHON"):
        entry_point.require_pepsickle_if_requested(["--processing-aware-annotation"])
    profile, = audit_pepsickle_inputs([PeptideInput("ACDE")])
    assert profile.status == "unassessed"
    assert profile.reason_codes == ("pepsickle_model_assets_unavailable",)
    assert profile.model_asset_sha256 == ""


def test_fresh_direct_input_checks_the_worker_by_default_but_replay_does_not(tmp_path, monkeypatch):
    from varcode import Variant, VariantCollection
    from vaxrank.epitope_dataset import EpitopeDataset
    from vaxrank.prediction_policy import retained_processing

    from .test_cram_reference_1114 import _build_detached_cram_fixture

    genome, cram, fasta, vcf = _build_detached_cram_fixture(tmp_path, monkeypatch)
    variants = VariantCollection([Variant("1", 1016, "A", "C", genome=genome)])
    monkeypatch.setattr("varcode.cli.variant_collection_from_args", lambda args: variants)
    digest = install_worker(tmp_path, monkeypatch)
    evidence = tmp_path / "direct.tsv.gz"
    flags = [
        "--vcf", str(vcf), "--bam", str(cram), "--cram-reference", str(fasta),
        "--mhc-predictor", "random", "--mhc-alleles", "H2-Kb", "--peptide-lengths", "8",
        "--vaccine-peptide-length", "10", "--min-alt-rna-reads", "1",
        "--config-text", "epitopes.score_expr=1.0",
    ]
    entry_point.run_cli([*flags, "--output-epitopes", str(evidence)])
    original = retained_processing([EpitopeDataset.load(evidence)])
    assert original and {p.model_asset_sha256 for p in original.values()} == {digest}

    def unexpected_probe(*args, **kwargs):
        raise AssertionError("Replay and explicit opt-out must not probe the worker")

    monkeypatch.setattr("mhctools.pepsickle_runtime_status", unexpected_probe)
    replay = tmp_path / "replay.tsv.gz"
    entry_point.run_cli(["--external-input", str(evidence), "--output-epitopes", str(replay)])
    assert retained_processing([EpitopeDataset.load(replay)]) == original
    disabled = tmp_path / "disabled.tsv.gz"
    entry_point.run_cli([*flags, "--no-processing-aware-annotation", "--output-epitopes", str(disabled)])
    assert not retained_processing([EpitopeDataset.load(disabled)])


def test_model_that_cannot_load_is_unavailable_before_scoring(tmp_path, monkeypatch):
    install_worker(tmp_path, monkeypatch)
    package, = (tmp_path / "worker").glob("lib/python*/site-packages/pepsickle")
    (package / "missing-human").touch()
    assert pepsickle_installed()
    assert not pepsickle_installed(human_only=True)
    with pytest.raises(ValueError, match="missing human weights"):
        entry_point.require_pepsickle_if_requested(["--processing-aware-annotation", "--pepsickle-human-only"])


def test_replay_preserves_missing_hash_and_rejects_conflicting_worker_weights():
    from types import SimpleNamespace
    from vaxrank.prediction_policy import retained_processing

    def dataset(**extra):
        record = dict(peptide_sequence="ACDE", source_sequence="ACDEF", peptide_offset=0,
                      predictor_name="pepsickle", predictor_version="1.0", **extra)
        return SimpleNamespace(selection={"processing_annotations": [record]})

    old, = retained_processing([dataset()]).values()
    assert old.model_asset_sha256 == ""
    with pytest.raises(ValueError, match="weight SHA-256"):
        retained_processing([dataset(model_asset_sha256="invalid")])
    with pytest.raises(ValueError, match="conflicting processing annotations"):
        retained_processing([dataset(model_asset_sha256="a" * 64), dataset(model_asset_sha256="b" * 64)])


def test_annotate_processing_skips_unsupported_residues_and_scores_valid_sources(
        tmp_path, monkeypatch, caplog):
    """Regression for #1372: stop-codon '*' or unsupported residues in LENS
    pep_context must not abort Pepsickle scoring for valid contexts."""
    from .test_processing import _ep

    digest = install_worker(tmp_path, monkeypatch)
    valid_source = "MIVYLENPIVSAQNLKLISNFSKVSGY"
    stop_tail_source = "GPTRVEAELLPQCWEQPLSLYLGNHLHLQQK*"
    stop_mid_source = "GCSFGIRCHWGLYQFILALEQTLRGQH*NRGP"
    pyrrolysine_source = "AAACDEOFFF"
    epitopes = [
        _ep("CWEQPLSL", stop_tail_source, 12),
        _ep("IVYLENPI", valid_source, 1),
        _ep("ILALEQTLR", stop_mid_source, 15),
        _ep("ACDE", pyrrolysine_source, 2),
        _ep("ACDE", "   ", 0),
    ]
    with caplog.at_level("WARNING", logger="vaxrank.processing"):
        count, records = entry_point.annotate_predictions_with_processing([], epitopes)

    assert count == 1
    assert list(records) == [("IVYLENPI", valid_source, 1, "pepsickle")]
    record = records[("IVYLENPI", valid_source, 1, "pepsickle")]
    assert record.c_term_cleavage_prob == pytest.approx(0.2)
    assert record.model_asset_sha256 == digest
    assert any(
        "skipped 3 / 4 unique source sequence(s)" in msg and "*O" in msg
        for msg in caplog.messages
    )


def test_unsupported_residue_recovery_still_raises_on_changed_runtime_weights(
        tmp_path, monkeypatch):
    from .test_processing import _ep

    install_worker(tmp_path, monkeypatch)
    status = entry_point.require_pepsickle_if_requested(["--processing-aware-annotation"])
    package, = (tmp_path / "worker").glob("lib/python*/site-packages/pepsickle")
    (package / "trained_model_dict.pickle").write_bytes(b"tampered weights")
    epitopes = [
        _ep("CWEQPLSL", "GPTRVEAELLPQCWEQPLSLYLGNHLHLQQK*", 12),
        _ep("ACDE", "AAACDEFFF", 2),
    ]
    with pytest.raises(ValueError, match="Pepsickle runtime changed"):
        entry_point.annotate_predictions_with_processing([], epitopes, runtime_status=status)


def test_annotate_processing_all_unsupported_sources_returns_empty_without_crash(
        tmp_path, monkeypatch, caplog):
    from .test_processing import _ep

    install_worker(tmp_path, monkeypatch)
    epitopes = [
        _ep("CWEQPLSL", "GPTRVEAELLPQCWEQPLSLYLGNHLHLQQK*", 12),
        _ep("ILALEQTLR", "GCSFGIRCHWGLYQFILALEQTLRGQH*NRGP", 15),
    ]
    with caplog.at_level("WARNING", logger="vaxrank.processing"):
        count, records = entry_point.annotate_predictions_with_processing([], epitopes)
    assert count == 0
    assert records == {}
    assert any("skipped 2 / 2 unique source sequence(s)" in msg for msg in caplog.messages)


def test_real_lens_stop_codon_fixtures_succeed_with_active_pepsickle_worker(
        tmp_path, monkeypatch):
    """End-to-end CLI regression for #1372 under an active Pepsickle worker
    (runs even in environments where host pepsickle is absent)."""
    install_worker(tmp_path, monkeypatch)
    fixture_dir = Path(__file__).parent / "data" / "epitope_fixtures" / "real_lens_subsets"
    for name in ("lens_v1.4_real_subset.tsv", "lens_v1.9_with_stop_codons.tsv"):
        csv_path = tmp_path / f"{name}.csv"
        xlsx_path = tmp_path / f"{name}.xlsx"
        entry_point.main([
            "--external-input", str(fixture_dir / name),
            "--output-csv", str(csv_path),
            "--output-neoepitope-report", str(xlsx_path),
        ])
        assert csv_path.exists()
        assert xlsx_path.exists()
