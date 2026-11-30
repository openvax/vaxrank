"""Printable MS evidence attribution, strongest-evidence badges, citations, and counts (#745)."""

from __future__ import annotations

from collections import OrderedDict
from typing import Any


TIER_DIRECT = "direct_matching_restriction"
TIER_TYPED = "typed_source_overlap"
TIER_DIFF_ALLELE = "different_allele_monoallelic"
TIER_ELSEWHERE = "exact_ligand_observed_elsewhere"
TIER_UNAVAILABLE = "unavailable"
TIER_NONE = "none"

TIER_PRIORITY = {
    TIER_DIRECT: 5,
    TIER_TYPED: 4,
    TIER_DIFF_ALLELE: 3,
    TIER_ELSEWHERE: 2,
    TIER_UNAVAILABLE: 1,
    TIER_NONE: 0,
}

TIER_LABELS = {
    TIER_DIRECT: "MS: direct matching restriction",
    TIER_TYPED: "MS: source typed for relevant allele",
    TIER_DIFF_ALLELE: "MS: verified monoallelic on different allele",
    TIER_ELSEWHERE: "MS: exact ligand observed elsewhere",
    TIER_UNAVAILABLE: "MS: query unavailable",
    TIER_NONE: "MS: no eligible public observation",
}

TIER_BADGE_CLASSES = {
    TIER_DIRECT: "badge-ms-direct",
    TIER_TYPED: "badge-ms-typed",
    TIER_DIFF_ALLELE: "badge-ms-other",
    TIER_ELSEWHERE: "badge-ms-other",
    TIER_UNAVAILABLE: "badge-ms-unavail",
    TIER_NONE: "",
}

_UNAVAILABLE_STATUSES = frozenset({"unavailable", "missing", "disabled", "error"})


def _format_reference(ref: str) -> tuple[str, str]:
    """Return (display_label, stable_url_or_empty) for one MS reference token."""
    raw = str(ref or "").strip()
    if not raw:
        return "", ""
    lower = raw.lower()
    if lower.startswith("pmid:"):
        pmid_num = raw.split(":", 1)[1].strip()
        if pmid_num:
            return f"PMID:{pmid_num}", f"https://pubmed.ncbi.nlm.nih.gov/{pmid_num}/"
    if lower.startswith(("http://", "https://")):
        return raw, raw
    return raw, ""


def _build_citation(obs: dict[str, Any]) -> tuple[str, str]:
    """Build a compact human-readable citation and optional stable URL for one observation."""
    parts: list[str] = []
    stable_url = ""

    dataset = str(obs.get("source_dataset") or "").strip()
    assay = str(obs.get("source_assay_id") or "").strip()
    obs_id = str(obs.get("observation_id") or "").strip()

    if dataset:
        parts.append(dataset)
    if assay:
        lbl, url = _format_reference(assay)
        parts.append(lbl if lbl.lower().startswith(("http://", "https://", "assay")) else f"Assay {lbl}")
        if url and not stable_url:
            stable_url = url

    refs = obs.get("references") or ()
    seen_refs = set()
    for ref in refs:
        lbl, url = _format_reference(ref)
        if lbl and lbl not in seen_refs:
            seen_refs.add(lbl)
            parts.append(lbl)
            if url and not stable_url:
                stable_url = url

    if not parts and obs_id and not obs_id.startswith("unresolved:"):
        parts.append(obs_id)

    return ", ".join(parts), stable_url


def _classify_observation(obs: dict[str, Any], patient_allele: str) -> tuple[str, str]:
    """Return (tier, observed_different_allele) for one eligible MS observation."""
    if not obs.get("eligible"):
        return TIER_NONE, ""
    facet = str(obs.get("facet") or "")
    applicable = set(obs.get("applicable_facets") or ())
    if obs.get("monoallelic_verified") and obs.get("matched_patient_allele"):
        return TIER_DIRECT, ""
    if facet in ("monoallelic", "experimental") or bool(applicable & {"monoallelic", "experimental"}):
        return TIER_DIRECT, ""
    if obs.get("typed_patient_allele") or facet in ("typed", "recorded", "predicted") or bool(
        applicable & {"typed", "recorded", "predicted"}
    ):
        return TIER_TYPED, ""
    if obs.get("different_allele_monoallelic"):
        return TIER_DIFF_ALLELE, str(obs.get("restriction") or "")
    if obs.get("monoallelic_verified") and obs.get("restriction") and obs.get("restriction") != patient_allele:
        return TIER_DIFF_ALLELE, str(obs.get("restriction") or "")
    return TIER_ELSEWHERE, ""


def _trace_score_increment(trace: dict[str, Any]) -> float:
    if trace.get("score_increment") is not None:
        return max(0.0, float(trace["score_increment"]))
    adj = trace.get("adjusted")
    base0 = trace.get("baseline")
    if adj is not None and base0 is not None:
        return max(0.0, float(adj) - float(base0))
    return 0.0


def _trace_affected_eligibility(trace: dict[str, Any]) -> bool:
    if trace.get("affected_eligibility") is not None:
        return bool(trace["affected_eligibility"])
    base0 = float(trace.get("baseline") or 0.0)
    adj = float(trace.get("adjusted") or 0.0)
    return base0 <= 0.0 and adj > 0.0


def _format_score_effect(score_inc: float, affected_eligibility: bool) -> str:
    inc_str = f"+{score_inc:.4g}" if score_inc > 0 else "+0"
    if affected_eligibility:
        return f"score {inc_str}, admitted via MS"
    return f"score {inc_str}, eligibility unchanged"


def _format_printable_summary(entry: dict[str, Any]) -> str:
    """Produce one concise paper-printable line without needing expandable HTML controls."""
    tier = entry["tier"]
    if tier == TIER_NONE:
        return ""
    if tier == TIER_UNAVAILABLE:
        allele_part = f" ({entry['credited_allele']})" if entry.get("credited_allele") else ""
        return f"{entry['label']}{allele_part}; score +0, eligibility unchanged"

    bits: list[str] = []
    if tier == TIER_DIFF_ALLELE and entry.get("observed_allele"):
        obs_al = entry["observed_allele"]
        cred_al = entry.get("credited_allele") or ""
        if cred_al:
            bits.append(f"observed on {obs_al} (different from patient {cred_al})")
        else:
            bits.append(f"observed on {obs_al} (different allele)")
    elif entry.get("credited_allele"):
        bits.append(f"allele {entry['credited_allele']}")

    bits.append(
        _format_score_effect(
            float(entry.get("score_increment") or 0.0),
            bool(entry.get("affected_eligibility")),
        )
    )
    if entry.get("citation"):
        bits.append(entry["citation"])

    return f"{entry['label']} ({'; '.join(bits)})"


def summarize_epitope_ms(epitope) -> dict[str, Any] | None:
    """Summarize strongest captured MS evidence for one CandidateEpitope occurrence."""
    ms_scoring = getattr(epitope, "ms_scoring", None) or {}
    if not ms_scoring:
        return None

    best: dict[str, Any] | None = None
    any_unavailable = False
    any_queried = False
    has_eligible_obs = False
    has_typed_overlap = False
    has_direct_match = False
    has_diff_allele_mono = False

    for allele, trace in sorted(ms_scoring.items()):
        if not isinstance(trace, dict):
            continue
        any_queried = True
        avail = str(trace.get("availability") or "captured").strip().lower()
        score_inc = _trace_score_increment(trace)
        affected_elig = _trace_affected_eligibility(trace)
        obs_list = trace.get("observations") or ()

        if avail in _UNAVAILABLE_STATUSES:
            any_unavailable = True
            cand = dict(
                peptide=getattr(epitope, "sequence", ""),
                tier=TIER_UNAVAILABLE,
                label=TIER_LABELS[TIER_UNAVAILABLE],
                badge_class=TIER_BADGE_CLASSES[TIER_UNAVAILABLE],
                credited_allele=allele,
                observed_allele="",
                citation="",
                citation_url="",
                score_increment=0.0,
                affected_eligibility=False,
                affected_score=False,
                availability=avail,
                has_eligible_observation=False,
            )
            if best is None or TIER_PRIORITY[cand["tier"]] > TIER_PRIORITY[best["tier"]]:
                best = cand
            continue

        # Handle traces from older archives without observations[] detail dicts
        if not obs_list and (
            trace.get("direct")
            or float(trace.get("resolved") or 0.0) > 0
            or float(trace.get("presence") or 0.0) > 0
            or float(trace.get("reference") or 0.0) > 0
        ):
            has_eligible_obs = True
            tier = TIER_DIRECT if trace.get("direct") else TIER_ELSEWHERE
            if tier == TIER_DIRECT:
                has_direct_match = True
                has_typed_overlap = True
            cand = dict(
                peptide=getattr(epitope, "sequence", ""),
                tier=tier,
                label=TIER_LABELS[tier],
                badge_class=TIER_BADGE_CLASSES[tier],
                credited_allele=allele,
                observed_allele="",
                citation="",
                citation_url="",
                score_increment=score_inc,
                affected_eligibility=affected_elig,
                affected_score=score_inc > 0.0,
                availability=avail,
                has_eligible_observation=True,
            )
            if best is None or (
                TIER_PRIORITY[cand["tier"]], cand["score_increment"]
            ) > (TIER_PRIORITY[best["tier"]], best["score_increment"]):
                best = cand
            continue

        for obs in obs_list:
            if not isinstance(obs, dict) or not obs.get("eligible"):
                continue
            has_eligible_obs = True
            tier, diff_allele = _classify_observation(obs, allele)
            if tier == TIER_DIRECT:
                has_direct_match = True
                has_typed_overlap = True
            elif tier == TIER_TYPED:
                has_typed_overlap = True
            elif tier == TIER_DIFF_ALLELE:
                has_diff_allele_mono = True

            citation, citation_url = _build_citation(obs)
            cand = dict(
                peptide=getattr(epitope, "sequence", ""),
                tier=tier,
                label=TIER_LABELS[tier],
                badge_class=TIER_BADGE_CLASSES[tier],
                credited_allele=allele,
                observed_allele=diff_allele,
                citation=citation,
                citation_url=citation_url,
                score_increment=score_inc,
                affected_eligibility=affected_elig,
                affected_score=score_inc > 0.0,
                availability=avail,
                has_eligible_observation=True,
                observation_id=str(obs.get("observation_id") or ""),
                source_dataset=str(obs.get("source_dataset") or ""),
                source_assay_id=str(obs.get("source_assay_id") or ""),
                references=list(obs.get("references") or ()),
                typed_alleles=list(obs.get("typed_alleles") or ()),
            )
            if best is None or (
                TIER_PRIORITY[cand["tier"]],
                cand["score_increment"],
                bool(cand["citation"]),
            ) > (
                TIER_PRIORITY[best["tier"]],
                best["score_increment"],
                bool(best["citation"]),
            ):
                best = cand

    if not any_queried:
        return None

    if best is None:
        best = dict(
            peptide=getattr(epitope, "sequence", ""),
            tier=TIER_NONE,
            label=TIER_LABELS[TIER_NONE],
            badge_class="",
            credited_allele="",
            observed_allele="",
            citation="",
            citation_url="",
            score_increment=0.0,
            affected_eligibility=False,
            affected_score=False,
            availability="captured",
            has_eligible_observation=False,
        )

    best["queried"] = True
    best["unavailable"] = any_unavailable and not has_eligible_obs
    best["has_eligible_public_observation"] = has_eligible_obs
    best["has_typed_source_overlap"] = has_typed_overlap
    best["has_direct_matching_restriction"] = has_direct_match
    best["has_different_allele_monoallelic"] = has_diff_allele_mono
    best["score_increment_display"] = f"+{best['score_increment']:.4g}" if best["score_increment"] > 0 else "+0"
    best["printable_summary"] = _format_printable_summary(best)
    return best


def summarize_window_ms(target_epitopes) -> dict[str, Any] | None:
    """Summarize strongest captured MS evidence across a window's target epitopes."""
    best: dict[str, Any] | None = None
    total_increment_by_seq: dict[str, float] = {}
    any_queried = False
    any_affected_elig = False

    for ep in target_epitopes or ():
        ep_sum = summarize_epitope_ms(ep)
        if ep_sum is None:
            continue
        any_queried = True
        seq = ep_sum["peptide"]
        ep_inc = float(getattr(ep, "ms_increment", 0.0) or 0.0)
        if ep_inc <= 0.0 and ep_sum["score_increment"] > 0.0:
            ep_inc = float(ep_sum["score_increment"])
        total_increment_by_seq[seq] = max(total_increment_by_seq.get(seq, 0.0), ep_inc)
        any_affected_elig |= bool(ep_sum["affected_eligibility"])
        if best is None or (
            TIER_PRIORITY[ep_sum["tier"]],
            ep_sum["score_increment"],
            bool(ep_sum["citation"]),
        ) > (
            TIER_PRIORITY[best["tier"]],
            best["score_increment"],
            bool(best["citation"]),
        ):
            best = dict(ep_sum)

    if not any_queried or best is None:
        return None

    window_inc = sum(total_increment_by_seq.values())
    best["window_score_increment"] = window_inc
    best["score_increment"] = window_inc
    best["affected_score"] = window_inc > 0.0
    best["affected_eligibility"] = any_affected_elig
    best["score_increment_display"] = f"+{window_inc:.4g}" if window_inc > 0 else "+0"
    best["printable_summary"] = _format_printable_summary(best)
    return best


def _aggregate_peptide_counts(epitope_summaries: list[dict[str, Any]]) -> dict[str, int]:
    """Deduplicate by exact short peptide sequence and compute labeled counts."""
    by_seq: dict[str, dict[str, bool]] = {}
    for s in epitope_summaries:
        seq = s["peptide"]
        slot = by_seq.setdefault(
            seq,
            dict(
                queried=False,
                eligible=False,
                typed=False,
                direct=False,
                diff_allele=False,
                unavailable=False,
            ),
        )
        slot["queried"] |= bool(s.get("queried"))
        slot["eligible"] |= bool(s.get("has_eligible_public_observation"))
        slot["typed"] |= bool(s.get("has_typed_source_overlap"))
        slot["direct"] |= bool(s.get("has_direct_matching_restriction"))
        slot["diff_allele"] |= bool(s.get("has_different_allele_monoallelic"))
        slot["unavailable"] |= bool(s.get("unavailable"))

    return OrderedDict([
        ("queried_distinct_peptides", sum(1 for v in by_seq.values() if v["queried"])),
        ("with_eligible_public_observations", sum(1 for v in by_seq.values() if v["eligible"])),
        ("with_typed_source_overlap", sum(1 for v in by_seq.values() if v["typed"])),
        ("with_direct_matching_restriction", sum(1 for v in by_seq.values() if v["direct"])),
        ("with_different_allele_monoallelic", sum(1 for v in by_seq.values() if v["diff_allele"])),
        ("unavailable_queries", sum(1 for v in by_seq.values() if v["unavailable"])),
    ])


def build_ms_report_summary(
    ranked_variants_with_vaccine_peptides,
    product_groups=None,
) -> dict[str, Any] | None:
    """Build run-level, per-design, and detail-table MS summaries for HTML/PDF/ASCII reports.

    Separates source rows that gained score from unique emitted antigen windows
    that gained score (preserving shared-source deduplication).
    """
    run_ep_summaries: list[dict[str, Any]] = []
    source_rows_with_score_gain = 0
    window_seq_to_ep_summaries: dict[str, list[dict[str, Any]]] = {}
    window_seq_to_window_ms: dict[str, dict[str, Any]] = {}
    detail_by_key: dict[tuple[str, str, str], dict[str, Any]] = {}

    for _source, peptides in ranked_variants_with_vaccine_peptides or ():
        if not peptides:
            continue
        top = peptides[0]
        gene_name = (
            getattr(top.antigen, "gene_name", None)
            or getattr(getattr(top, "mutant_protein_fragment", None), "gene_name", None)
            or ""
        )
        source_id = getattr(top.antigen, "source_identifier", "") or ""
        target_eps = list(getattr(top, "target_epitopes", ()) or ())
        win_ms = summarize_window_ms(target_eps)
        if win_ms is not None:
            if win_ms["affected_score"]:
                source_rows_with_score_gain += 1
            prev_win = window_seq_to_window_ms.get(top.amino_acids)
            if prev_win is None or (
                TIER_PRIORITY[win_ms["tier"]],
                win_ms["score_increment"],
            ) > (
                TIER_PRIORITY[prev_win["tier"]],
                prev_win["score_increment"],
            ):
                window_seq_to_window_ms[top.amino_acids] = win_ms

        for ep in target_eps:
            ep_sum = summarize_epitope_ms(ep)
            if ep_sum is None:
                continue
            run_ep_summaries.append(ep_sum)
            window_seq_to_ep_summaries.setdefault(top.amino_acids, []).append(ep_sum)
            dkey = (ep_sum["peptide"], ep_sum["tier"], ep_sum["credited_allele"])
            slot = detail_by_key.get(dkey)
            if slot is None:
                detail_by_key[dkey] = dict(
                    ep_sum,
                    genes=[gene_name] if gene_name else [],
                    source_ids=[source_id] if source_id else [],
                    emitted_windows=[top.amino_acids],
                )
            else:
                if gene_name and gene_name not in slot["genes"]:
                    slot["genes"].append(gene_name)
                if source_id and source_id not in slot["source_ids"]:
                    slot["source_ids"].append(source_id)
                if top.amino_acids not in slot["emitted_windows"]:
                    slot["emitted_windows"].append(top.amino_acids)
                if ep_sum["score_increment"] > slot["score_increment"]:
                    slot["score_increment"] = ep_sum["score_increment"]
                    slot["score_increment_display"] = ep_sum["score_increment_display"]
                    slot["affected_score"] = ep_sum["affected_score"]
                if ep_sum["citation"] and not slot["citation"]:
                    slot["citation"] = ep_sum["citation"]
                    slot["citation_url"] = ep_sum["citation_url"]

    if not run_ep_summaries:
        return None

    run_counts = _aggregate_peptide_counts(run_ep_summaries)

    # Per-design counts over emitted products (deduplicating identical emitted windows!)
    all_emitted_windows_with_gain: set[str] = set()
    design_summaries = []
    for group in product_groups or ():
        modality = group.get("modality") or "design"
        design_ep_summaries: list[dict[str, Any]] = []
        emitted_windows_seen: set[str] = set()
        emitted_windows_with_gain: set[str] = set()
        design_source_rows_with_gain = 0

        for product in group.get("products") or ():
            for ag in product.get("antigens") or ():
                ag_seq = ag.get("sequence") or ""
                if not ag_seq:
                    continue
                emitted_windows_seen.add(ag_seq)
                ag_eps = window_seq_to_ep_summaries.get(ag_seq, ())
                design_ep_summaries.extend(ag_eps)
                ag_win_ms = window_seq_to_window_ms.get(ag_seq)
                if ag_win_ms is not None and ag_win_ms["affected_score"]:
                    emitted_windows_with_gain.add(ag_seq)
                    all_emitted_windows_with_gain.add(ag_seq)
                    n_sources = int(ag.get("sources") or len(ag.get("source_ids") or ()) or 1)
                    design_source_rows_with_gain += n_sources

        d_counts = _aggregate_peptide_counts(design_ep_summaries)
        d_counts["source_rows_with_score_gain"] = design_source_rows_with_gain
        d_counts["unique_emitted_windows_with_score_gain"] = len(emitted_windows_with_gain)
        d_counts["unique_emitted_windows_total"] = len(emitted_windows_seen)
        design_summaries.append(dict(modality=modality, counts=d_counts))

    # If no product_groups were supplied (analysis-only report), count unique ranked windows
    if not product_groups:
        all_emitted_windows_with_gain = {
            seq for seq, wms in window_seq_to_window_ms.items() if wms["affected_score"]
        }

    run_counts["source_rows_with_score_gain"] = source_rows_with_score_gain
    run_counts["unique_emitted_windows_with_score_gain"] = len(all_emitted_windows_with_gain)

    detail_rows = sorted(
        detail_by_key.values(),
        key=lambda r: (
            -TIER_PRIORITY[r["tier"]],
            -float(r["score_increment"]),
            r["peptide"],
            r["credited_allele"],
        ),
    )

    return dict(
        run_counts=run_counts,
        designs=design_summaries,
        detail_rows=detail_rows,
        window_ms_by_sequence=window_seq_to_window_ms,
    )
