# Vaccine Safety Enforcement & Near-Self Screening

Vaxrank `4.3.0` adds an opt-in, policy-driven safety enforcement engine for
vaccine window repair, vital-organ near-self gating, post-assembly construct
rescanning, and counterfactual safety reporting
([openvax/vaxrank#311](https://github.com/openvax/vaxrank/issues/311)).

In `4.3.0`, `vaccine_peptides.safety.mode` defaults to `"off"` so existing
pipelines remain unchanged while clinical teams evaluate counterfactual
`audit` and `enforce` results across cohorts.

## Operating modes

| Mode | Effect on vaccine selection | Counterfactual reports written | Missing coverage / unsafe final construct |
| :--- | :--- | :--- | :--- |
| `"off"` *(default)* | None | None | Not evaluated |
| `"audit"` | None (byte-identical downstream selection to `"off"`) | HTML, CSV, JSON | Recorded in reports; does not abort run |
| `"enforce"` | Replaces unsafe windows via shift-then-trim; drops unrepairable candidates | HTML, CSV, JSON | Fails closed with `SafetyEnforcementError` |

## How safety screening works

### 1. Targeted vital-organ risk-ligand index

Scoring every 8–11-mer across all human vital-organ proteins exhaustively for
each patient HLA allele requires hundreds of millions of predictions per run.
Vaxrank avoids brute-force prediction without losing exactness inside the
configured Hamming search radius via a two-stage index
(`vaxrank.build_targeted_risk_ligand_index`):

1. **Tissue-risk protein resolution** (`vaxrank.resolve_safety_tissue_risk`):
   Reads the verified [OncoRef](https://github.com/pirl-unc/oncoref) Human
   Protein Atlas (HPA) immunohistochemistry (IHC) safety-tissue mapping
   (`High`/`Medium` protein level; `Approved`/`Enhanced`/`Supported`
   reliability). Screened direct cancer–testis antigens (such as `PRAME`) are
   excluded by source gene while any peptide shared with a non-CTA vital-organ
   protein remains active.
2. **Stage 1 — Parakeet-accelerated Hamming pre-filter**:
   Indexes all resolved vital-organ protein isoforms in a cached
   [Topiary](https://github.com/openvax/topiary) `SelfProteome` and finds every
   vital-organ k-mer within `max_mismatches` substitutions of any candidate
   window peptide.
3. **Stage 2 — Flank-aware MHC scoring on merged slices**:
   Merges overlapping `±15 aa` native-flank intervals around Stage 1 matches
   and invokes the patient's active MHC predictor only on those slices, then
   maps predictions back to exact global protein coordinates. For every query
   peptide within `max_mismatches`, the resulting `PatientHLARiskLigandIndex`
   is mathematically identical to exhaustive whole-proteome prediction,
   including flank-sensitive presentation models.

### 2. Complete-window near-self gate

Every threshold-meeting peptide emitted from a candidate window (default:
`pMHC_affinity <= 1.0%` or `pMHC_presentation <= 1.0%` percentile rank under
`model_combination: union`) is screened by `vaxrank.evaluate_window_safety`:

- **Exact-self & non-target flank/junction ligands**: Any threshold-meeting
  ligand matching the host self-proteome verbatim or falling outside the
  antigen's targetable mask fails the window.
- **Vital-organ near-self target ligands**: Targetable ligands are compared
  against same-allele, same-length ligands in the vital-organ risk index:
  - Hamming distance `< min_distance` (default `2`, so distance `0` or `1`)
    fails unconditionally (`near_self_distance_0` / `near_self_distance_1`).
  - Hamming distance `< conservative_min_distance` (default `3`, so distance
    `2`) fails (`near_self_conservative_distance_2`) whenever any differing
    position is a conservative substitution (`BLOSUM62 >= 2` by default, which
    includes Leu/Ile `+2`, Lys/Arg `+2`, Asp/Glu `+2`, Val/Ile `+3`, and
    Phe/Tyr `+3`, plus any explicit `additional_conservative_pairs`).

### 3. Deterministic shift-then-trim window repair

When a baseline window fails safety (`vaxrank.repair_antigen_window`):

1. All allowed alternative windows overlapping targetable residues are scored
   in a single batched predictor call so newly exposed boundary ligands are
   always evaluated.
2. **Fixed-length shifts** (`allow_shift: true`, bounded optionally by
   `max_shift_aa`) are strictly preferred over shorter windows.
3. **Trimmed windows** (`allow_trim: true`, down to `min_repaired_length_aa`,
   default `15`) are considered only when no safe fixed-length shift exists.
4. Among safe alternatives preserving at least one safe target epitope (and
   any `required_target_peptides`), Vaxrank chooses the highest target score,
   breaking ties deterministically by smallest length change, smallest shift,
   and coordinates.
5. Candidates with no safe repair window are marked `excluded` (removed in
   `enforce` mode, recorded counterfactually in `audit` mode).

### 4. Post-assembly final-construct rescanning

After peptide SLP or mRNA construct assembly (`rescan_final_construct: true`),
`vaxrank.rescan_final_constructs` scans every final translated sequence—including
peptide solubility tails, terminal edits, mRNA signal peptides, linkers,
antigen–antigen junctions, and MITD domains—for newly created boundary or
near-self ligands. In `audit` mode, unsafe constructs are flagged in the
report; in `enforce` mode, any unsafe or unassessed final construct raises
`SafetyEnforcementError`.

## Configuration (CLI, YAML, and Python)

All safety parameters share the same semantics across CLI flags, YAML config,
and Python API. Inspect every safety CLI flag with `vaxrank help safety`.

### CLI quick start

```sh
# Counterfactual audit without altering vaccine selection
vaxrank \
  --vcf somatic.vcf --bam tumor.bam \
  --mhc-predictor netmhcpan --mhc-alleles 'HLA-A*02:01,HLA-B*07:02' \
  --safety-mode audit \
  --output-dir vaccine_out/

# Hard enforcement with custom tissue and distance policy
vaxrank \
  --vcf somatic.vcf --bam tumor.bam \
  --mhc-predictor netmhcpan --mhc-alleles 'HLA-A*02:01,HLA-B*07:02' \
  --safety-mode enforce \
  --safety-binding-percentile-max 1.0 \
  --safety-presentation-percentile-max 1.0 \
  --safety-min-distance 2 \
  --safety-conservative-min-distance 3 \
  --safety-min-repaired-length-aa 15 \
  --safety-tissue-group heart --safety-tissue-group brain \
  --output-dir vaccine_out/
```

When `--output-dir` is set and `--safety-mode` is `audit` or `enforce`,
Vaxrank automatically writes `safety-exclusions.html`,
`safety-exclusions.csv`, and `safety-audit.json` inside `--output-dir` (each
overridable via `--output-safety-exclusions-html`,
`--output-safety-exclusions-csv`, and `--output-safety-audit-json`).

### YAML configuration

Put safety settings under `vaccine_peptides.safety:` (note that `"off"` should
be quoted in YAML 1.1 files, though Vaxrank also normalizes unquoted
`mode: off`):

```yaml
vaccine_peptides:
  safety:
    mode: "audit"                      # "off" | "audit" | "enforce"
    binding_percentile_max: 1.0
    presentation_percentile_max: 1.0
    model_combination: union           # union (any) | intersection (all)
    min_distance: 2                    # Hamming 0 or 1 fails
    conservative_min_distance: 3       # Hamming 2 fails on conservative swap
    conservative_blosum62_min_score: 2 # BLOSUM62 >= 2 (includes Leu/Ile)
    additional_conservative_pairs: []  # e.g. ["DE", "KR"]
    allow_shift: true
    allow_trim: true
    max_shift_aa: null
    min_repaired_length_aa: 15
    preserve_required_safe_targets: true
    rescan_final_construct: true
    cta_set: screened                  # screened | unfiltered
    additional_cta_gene_ids: []
    force_negative_gene_ids: []
    tissue_groups: null                # null = all OncoRef HPA safety groups
    additional_tissues: []
    excluded_tissues: []
    ihc_levels: [High, Medium]
    ihc_reliabilities: [Approved, Enhanced, Supported]
```

### Python API

```python
from vaxrank import (
    SafetyPolicyConfig,
    build_targeted_risk_ligand_index,
    enforce_safety_on_antigen_candidates,
    rescan_final_constructs,
    resolve_safety_tissue_risk,
    write_safety_exclusion_reports,
)
from vaxrank.risk_ligand import resolve_tissue_risk_protein_sequences

policy = SafetyPolicyConfig(mode="enforce", binding_percentile_max=1.0)
tissue_risk = resolve_safety_tissue_risk(policy)
risk_proteins = resolve_tissue_risk_protein_sequences(tissue_risk, genome)
risk_index = build_targeted_risk_ligand_index(
    mhc_predictor,
    risk_proteins,
    query_peptides=candidate_kmers,
    alleles=("HLA-A*02:01",),
    peptide_lengths=(8, 9, 10, 11),
    max_mismatches=policy.risk_search_radius,
    selection_policy=policy.selection_policy(),
)
final_windows, safety_result = enforce_safety_on_antigen_candidates(
    baseline_windows,
    mhc_predictor=mhc_predictor,
    genome=genome,
    risk_index=risk_index,
    policy=policy,
)
write_safety_exclusion_reports(
    safety_result,
    html_path="vaccine_out/safety-exclusions.html",
    csv_path="vaccine_out/safety-exclusions.csv",
    json_path="vaccine_out/safety-audit.json",
)
```

## Counterfactual exclusion reports & documented assumptions

Every `audit` or `enforce` run can write three standalone artifacts kept
separate from the main vaccine selection tables:

- **`safety-exclusions.html`**: Summary cards (`kept`, `shifted`,
  `trimmed`, `excluded`), per-candidate baseline-vs-repaired sequence and
  score diff table, final-construct rescan findings, counts by reason, tissue
  group, allele, and model, and documented biological assumptions.
- **`safety-exclusions.csv`**: Machine-readable per-candidate table with
  baseline and final coordinates, sequences, target scores, preserved safe
  targets, removed unsafe ligands, risk genes, tissue groups, and minimum
  Hamming distance.
- **`safety-audit.json`**: Complete structured JSON serialization including
  policy parameters, provenance digests (`hpa_source_sha256`,
  `risk_index_cache_identity_sha256`), every evaluated repair alternative,
  final construct scans, and `assumptions`.

Automated safety screening reduces predictable off-target risk but does not
replace tumor-board review or experimental cross-reactivity testing: HPA IHC
abundance is an indirect proxy for antigen presentation, percentile cutoffs
are policy thresholds rather than biological boundaries, Hamming/BLOSUM62
similarity cannot prove absence of TCR cross-reactivity, and missing IHC data
is not proof of absent normal-tissue expression.
