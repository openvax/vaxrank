"""Paired benchmark driver for #1442 post-MHC window selection experiments.

Measures:
  1. Single-source dense/sparse 707-aa 9-mer (exact Wave 3 fixture) and
     707-aa 8-11mer 5-allele frameshift.
  2. 68-source mixed dataset_ranking_result (50 SNVs, 5 frameshifts 150-500aa,
     10 fusions 60aa, 3 CTAs 250-500aa; 12,418 epitopes / 62,090 allele rows),
     comparing serial execution and optional ProcessPoolExecutor(workers=W)
     over independent sources (including worker spawn, pickle transfer, and
     ordered reduction).
  3. Local public COLO829 selected VCF + CCLE RNA BAM end-to-end run with
     disjoint stage timers (load, isovar, prediction, dataset, selection,
     exports).
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import random
import resource
import runpy
import sys
import tempfile
import time

import pandas as pd
from mhctools import Prediction
from pyensembl import cached_release
from topiary import TopiaryResult
import varcode

from vaxrank.candidate_epitope import CandidateEpitope
from vaxrank.core_logic import vaccine_peptides_from_epitopes
from vaxrank.epitope_dataset import EpitopeDataset, dataset_ranking_result
from vaxrank.external_input import ExternalConstructOptions
from vaxrank.external_report import ExternalReport
from vaxrank.input_scope import InputProvenance, InputScope
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.vaccine_antigen import (
    ANTIGEN_KIND_CTA,
    ATTESTATION_ADMITTED,
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    VaccineAntigen,
)
from vaxrank.vaccine_config import VaccineConfig
from vaxrank.version import __version__


ALLELES = ("HLA-A*01:01", "HLA-B*08:01", "HLA-B*40:02", "HLA-C*03:04", "HLA-C*07:06")
REPO_ROOT = Path(__file__).resolve().parents[2]


def _digest(value) -> str:
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def _peak_rss_mib() -> float:
    raw = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # macOS reports bytes; Linux reports KiB.
    return raw / (1024 * 1024) if sys.platform == "darwin" else raw / 1024.0


def _make_multi_allele_epitopes(aa: str, mut_start: int, mut_end: int, prefix: str) -> list[CandidateEpitope]:
    eps: list[CandidateEpitope] = []
    length = len(aa)
    for k in (8, 9, 10, 11):
        for pos in range(0, length - k + 1):
            if pos + k <= mut_start or pos >= mut_end:
                continue
            seq = aa[pos : pos + k]
            preds = []
            scores = {}
            for allele in ALLELES:
                h = int(hashlib.blake2b(f"{seq}:{allele}".encode(), digest_size=4).hexdigest(), 16)
                ic50 = 10.0 + (h % 4900)
                sc = 1.0 / (1.0 + (ic50 / 350.0))
                preds.append(
                    Prediction(
                        source_sequence_name=prefix,
                        offset=pos,
                        peptide=seq,
                        allele=allele,
                        kind="pMHC_affinity",
                        score=sc,
                        value=ic50,
                        percentile_rank=ic50 / 500.0,
                        predictor_name="netmhcpan",
                        predictor_version="4.2c",
                    )
                )
                scores[allele] = sc
            eps.append(
                CandidateEpitope(
                    sequence=seq,
                    offset=pos,
                    source_sequence=aa,
                    predictions={"pMHC_affinity": {"netmhcpan": {"4.2c": preds}}},
                    per_allele_scores=scores,
                    overlaps_targetable=True,
                    occurs_in_reference=False,
                )
            )
    return eps


def _select_mutation_worker(args):
    idx, fragment, epitopes, vaccine_config = args
    return idx, vaccine_peptides_from_epitopes(
        fragment.variant,
        fragment,
        epitopes,
        vaccine_config=vaccine_config,
        vaccine_peptide_length=25,
    )


def _summarize_ranked(ranked) -> str:
    payload = []
    for _source, vps in ranked:
        entries = []
        for vp in vps:
            audit = vp.window_selection_audit or {}
            alts = [
                {k: v for k, v in row.items() if k != "ordering_key"}
                for row in audit.get("alternatives", ())
            ]
            entries.append(
                [
                    vp.amino_acids,
                    vp.combined_score,
                    vp.target_epitope_score,
                    audit.get("source_window"),
                    audit.get("decision"),
                    len(alts),
                    _digest(alts),
                ]
            )
        payload.append(entries)
    return _digest(payload)


def run_wave3(step: int) -> None:
    fixture = runpy.run_path(str(REPO_ROOT / "tests/test_perf_1420.py"))
    variant, fragment, epitopes = fixture["_make_fragment_and_epitopes"](
        707, range(20, 707 - 8, step), seed=7
    )
    config = VaccineConfig(
        window_selection={},
        min_peptide_length=15,
        max_peptide_length=35,
        preferred_peptide_length=25,
        max_windows_per_antigen_source=3,
    )
    t_wall0 = time.perf_counter()
    t_cpu0 = time.process_time()
    selected = vaccine_peptides_from_epitopes(
        variant=variant,
        long_protein_fragment=fragment,
        epitopes=epitopes,
        vaccine_config=config,
    )
    wall = time.perf_counter() - t_wall0
    cpu = time.process_time() - t_cpu0
    decisions = selected[0].window_selection_audit["alternatives"]
    evidence = [
        (
            p.amino_acids,
            p.combined_score,
            p.window_selection_audit["source_window"],
            p.window_selection_audit["decision"],
        )
        for p in selected
    ]
    rows = [{k: v for k, v in row.items() if k != "ordering_key"} for row in decisions]
    print(
        f"wave3_707_step{step}",
        __version__,
        1,
        len(epitopes),
        len(rows),
        _digest([evidence, rows]),
        f"{wall:.5f}",
        f"{cpu:.5f}",
        f"{_peak_rss_mib():.1f}",
        sep="\t",
    )


def run_long_multi_allele() -> None:
    genome = cached_release(93)
    rng = random.Random(42)
    length = 707
    aa = "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=length))
    variant = varcode.Variant("1", 69511, "A", "AT", genome=genome)
    frag = MutantProteinFragment(
        variant=variant,
        gene_name="FS707",
        amino_acids=aa,
        mutant_amino_acid_start_offset=24,
        mutant_amino_acid_end_offset=length,
        supporting_reference_transcripts=(),
        n_overlapping_reads=50,
        n_alt_reads=25,
        n_ref_reads=25,
        n_alt_reads_supporting_protein_sequence=25,
    )
    epitopes = _make_multi_allele_epitopes(aa, 24, length, "FS707")
    config = VaccineConfig(
        window_selection={},
        min_peptide_length=15,
        max_peptide_length=35,
        preferred_peptide_length=25,
        max_windows_per_antigen_source=3,
    )
    t_wall0 = time.perf_counter()
    t_cpu0 = time.process_time()
    selected = vaccine_peptides_from_epitopes(
        variant=variant,
        long_protein_fragment=frag,
        epitopes=epitopes,
        vaccine_config=config,
    )
    wall = time.perf_counter() - t_wall0
    cpu = time.process_time() - t_cpu0
    n_alts = len(selected[0].window_selection_audit["alternatives"])
    print(
        "frameshift_707_8to11_5hla",
        __version__,
        1,
        len(epitopes),
        n_alts,
        _summarize_ranked([(variant, selected)]),
        f"{wall:.5f}",
        f"{cpu:.5f}",
        f"{_peak_rss_mib():.1f}",
        sep="\t",
    )


def _build_mixed_68():
    genome = cached_release(93)
    rng = random.Random(42)
    prov = InputProvenance(
        input_id="direct",
        source_format="vcf_bam",
        path="colo829_mixed.vcf",
        content_sha256="0" * 64,
        scope=InputScope(patient_id="COLO829"),
    )
    empty_df = pd.DataFrame(columns=["prediction_id", "peptide", "peptide_offset", "allele", "kind"])
    ds = EpitopeDataset(
        result=TopiaryResult(empty_df, form="long"),
        provenance=(prov,),
        policy_evaluations=[],
    )
    mut_items = []
    with ds.batch_mutations():
        for i in range(50):
            aa = "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=49))
            v = varcode.Variant("1", 69511 + i * 3, "A", "G", genome=genome)
            frag = MutantProteinFragment(
                variant=v,
                gene_name=f"SNV{i}",
                amino_acids=aa,
                mutant_amino_acid_start_offset=24,
                mutant_amino_acid_end_offset=25,
                supporting_reference_transcripts=(),
                n_overlapping_reads=50,
                n_alt_reads=25,
                n_ref_reads=25,
                n_alt_reads_supporting_protein_sequence=25,
            )
            eps = _make_multi_allele_epitopes(aa, 24, 25, f"SNV{i}")
            mut_items.append((frag, eps))
            ds.add_mutation(frag, eps)
        for i, length in enumerate([150, 220, 300, 400, 500]):
            aa = "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=length))
            v = varcode.Variant("1", 80000 + i * 10, "A", "AT", genome=genome)
            frag = MutantProteinFragment(
                variant=v,
                gene_name=f"FS{i}",
                amino_acids=aa,
                mutant_amino_acid_start_offset=24,
                mutant_amino_acid_end_offset=length,
                supporting_reference_transcripts=(),
                n_overlapping_reads=40,
                n_alt_reads=20,
                n_ref_reads=20,
                n_alt_reads_supporting_protein_sequence=20,
            )
            eps = _make_multi_allele_epitopes(aa, 24, length, f"FS{i}")
            mut_items.append((frag, eps))
            ds.add_mutation(frag, eps)
    extra_eps = []
    for i in range(10):
        aa = "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=60))
        ag = VaccineAntigen.from_fusion_sequence(
            amino_acids=aa,
            junction_offset=30,
            tumor_specificity=TumorSpecificityAttestation(
                status=ATTESTATION_ADMITTED,
                evidence_kind="fusion",
                evidence_source="benchmark",
                patient_specific=True,
                rationale_code="benchmark",
            ),
            gene_name=f"FUS{i}A--FUS{i}B",
            source_identifier=f"FUS{i}",
        )
        for e in _make_multi_allele_epitopes(aa, 29, 31, f"FUS{i}"):
            pid = f"fus:{i}:{e.offset}:{e.sequence}"
            ds.antigens[pid] = ag
            extra_eps.append(e.__class__(**{**e.__dict__, "prediction_id": pid}))
    for i, length in enumerate([250, 350, 500]):
        aa = "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=length))
        ag = VaccineAntigen(
            kind=ANTIGEN_KIND_CTA,
            amino_acids=aa,
            targetable_mask=TargetableMask((AminoAcidInterval(0, length),)),
            tumor_specificity=TumorSpecificityAttestation(
                status=ATTESTATION_ADMITTED,
                evidence_kind="cta",
                evidence_source="benchmark",
                patient_specific=False,
                rationale_code="benchmark",
            ),
            gene_name=f"CTA{i}",
            source_identifier=f"CTA{i}",
        )
        for e in _make_multi_allele_epitopes(aa, 0, length, f"CTA{i}"):
            pid = f"cta:{i}:{e.offset}:{e.sequence}"
            ds.antigens[pid] = ag
            extra_eps.append(e.__class__(**{**e.__dict__, "prediction_id": pid}))
    ds.epitopes = (*ds.epitopes, *extra_eps)
    return genome, ds, mut_items


def run_mixed_68(workers: int) -> None:
    genome, ds, mut_items = _build_mixed_68()
    vc = VaccineConfig(
        window_selection={},
        min_peptide_length=15,
        max_peptide_length=35,
        preferred_peptide_length=25,
        max_windows_per_antigen_source=3,
    )
    if workers <= 1:
        opts = ExternalConstructOptions(vaccine_config=vc, vaccine_peptide_length=25)
        report = ExternalReport("epitopes", "mem", epitopes=ds.epitopes, dataset=ds)
        t_wall0 = time.perf_counter()
        t_cpu0 = time.process_time()
        res = dataset_ranking_result(report, ds.epitopes, genome=genome, options=opts)
        wall = time.perf_counter() - t_wall0
        cpu = time.process_time() - t_cpu0
        total_windows = sum(
            len(vps[0].window_selection_audit.get("alternatives", ()))
            for _, vps in res.ranked
            if vps
        )
        print(
            "mixed_68_serial",
            __version__,
            len(res.ranked),
            len(ds.epitopes),
            total_windows,
            _summarize_ranked(res.ranked),
            f"{wall:.5f}",
            f"{cpu:.5f}",
            f"{_peak_rss_mib():.1f}",
            sep="\t",
        )
        return

    # Bounded multiprocessing comparison over the 55 independent mutation sources
    # (includes process pool spawn, pickle transfer, and ordered reduction).
    payloads = [(idx, frag, eps, vc) for idx, (frag, eps) in enumerate(mut_items)]
    t_wall0 = time.perf_counter()
    t_cpu0 = time.process_time()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        ordered = sorted(pool.map(_select_mutation_worker, payloads), key=lambda pair: pair[0])
    wall = time.perf_counter() - t_wall0
    cpu = time.process_time() - t_cpu0
    total_windows = sum(
        len(vps[0].window_selection_audit.get("alternatives", ()))
        for _, vps in ordered
        if vps
    )
    ranked_muts = [(mut_items[idx][0].variant, vps) for idx, vps in ordered]
    print(
        f"mixed_55mut_mp{workers}",
        __version__,
        len(ranked_muts),
        sum(len(eps) for _, eps in mut_items),
        total_windows,
        _summarize_ranked(ranked_muts),
        f"{wall:.5f}",
        f"{cpu:.5f}",
        f"{_peak_rss_mib():.1f}",
        sep="\t",
    )


def run_colo829_local_control() -> None:
    """Disjoint stage timers on the bundled COLO829 selected VCF + CCLE BAM fixture."""
    import random
    from mhctools import RandomBindingPredictor
    from isovar import run_isovar
    import varcode as vc_mod
    from vaxrank.core_logic import create_vaccine_peptides_dict, ranked_vaccine_peptides
    from vaxrank.report import make_csv_report

    data_dir = REPO_ROOT / "tests/data/hcc1395_colo829_original"
    vcf_path = data_dir / "colo829_selected.vcf"
    bam_path = data_dir / "colo829_srr8615617.bam"

    t0 = time.perf_counter()
    variants = vc_mod.load_vcf(str(vcf_path), genome="GRCh38", distinct=True)
    t_load = time.perf_counter() - t0

    t1 = time.perf_counter()
    isovar_results = run_isovar(variants=variants, alignment_file=str(bam_path))
    t_isovar = time.perf_counter() - t1

    predictor = RandomBindingPredictor(alleles=list(ALLELES), default_peptide_lengths=[8, 9, 10, 11])
    vaccine_cfg = VaccineConfig(
        window_selection={},
        min_peptide_length=15,
        max_peptide_length=35,
        preferred_peptide_length=25,
        max_windows_per_antigen_source=3,
    )

    # Keep prediction and selection timers strictly disjoint via spy wrapper.
    import vaxrank.core_logic as cl

    pred_time = [0.0]
    orig_pred = cl.predict_epitopes_batch

    def timed_pred(*args, **kwargs):
        s = time.perf_counter()
        out = orig_pred(*args, **kwargs)
        pred_time[0] += time.perf_counter() - s
        return out

    random.seed(1442)
    cl.predict_epitopes_batch = timed_pred
    try:
        t2 = time.perf_counter()
        vp_dict = create_vaccine_peptides_dict(
            isovar_results=isovar_results,
            mhc_predictor=predictor,
            vaccine_config=vaccine_cfg,
            defer_window_selection=False,
        )
        total_rank_call = time.perf_counter() - t2
    finally:
        cl.predict_epitopes_batch = orig_pred

    t_pred = pred_time[0]
    t_select = max(0.0, total_rank_call - t_pred)

    t3 = time.perf_counter()
    ranked = ranked_vaccine_peptides(vp_dict)
    t_sort = time.perf_counter() - t3

    with tempfile.TemporaryDirectory() as tmp:
        t4 = time.perf_counter()
        make_csv_report(ranked, csv_report_path=str(Path(tmp) / "ranked.csv"))
        t_export = time.perf_counter() - t4

    digest = _summarize_ranked(ranked)
    print(
        "colo829_local_control",
        __version__,
        len(ranked),
        digest,
        f"{t_load:.5f}",
        f"{t_isovar:.5f}",
        f"{t_pred:.5f}",
        f"{t_select:.5f}",
        f"{t_sort:.5f}",
        f"{t_export:.5f}",
        f"{_peak_rss_mib():.1f}",
        sep="\t",
    )


def main() -> int:
    mode = sys.argv[1]
    if mode == "wave3":
        run_wave3(int(sys.argv[2]))
    elif mode == "long8to11":
        run_long_multi_allele()
    elif mode == "mixed68":
        run_mixed_68(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    elif mode == "colo829_local":
        run_colo829_local_control()
    else:
        raise SystemExit(f"Unknown mode: {mode}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
