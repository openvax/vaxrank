# Peptide Manufacturability (SPPS)

Synthetic long peptides (SLPs, typically 15–30 amino acids) are widely used in
personalized cancer vaccines because dendritic cells internalize and
cross-present them onto both MHC class I and class II molecules. In clinical
practice, however, solid-phase peptide synthesis (SPPS) fails far more often
than short 8–10mer assay peptides: in commercial GMP SLP campaigns, roughly
one-third of top-ranked neoantigen sequences fail synthesis or high-purity
RP-HPLC release ([Truex et al., *Sci. Rep.* 2020](https://doi.org/10.1038/s41598-020-58565-2):
400/598 = 67% commercial batch success;
[PGV001 Phase I, Saxena et al., *Cancer Discovery* 2025](https://pubmed.ncbi.nlm.nih.gov/40094414/):
68% of top-10 ranked neoantigens manufactured despite Vaxrank's 2017 heuristics).

Starting in Vaxrank `4.2.0`, the default peptide manufacturability engine
replaces the fixed 2017 10-rule tuple with a **chemistry-parameterized,
data-grounded risk model** backed by ~430,000 curated synthesis and stability
observations in [pepsynth](https://github.com/openvax/pepsynth) `v0.5.0` (model
schema `2.0`) and [Topiary](https://github.com/openvax/topiary) `>=6.70.0`. The
historical 2017 tie-breaker remains preserved under the `openvax-v1` preset for
exact reproducibility and replay parity.

## Separation of responsibilities across OpenVax

Vaxrank splits peptide manufacturability cleanly across three repositories so
sequence-level models remain reusable outside vaccine design while synthesis
chemistry and clinical delivery math stay in Vaxrank:

| Repository | Responsibility |
| :--- | :--- |
| [**pepsynth**](https://github.com/openvax/pepsynth) (`v0.5.0`) | Curated empirical datasets (~430k peptides across PepSySco ambient batch, JPT SPOT HLA-II and tryptic recovery, CRG 21-day aqueous stability, AI4Aggregation/Peptimizer fast-flow AFPS, Truex clinical SLPs, and Robinson Asn/Gln deamidation tables), censoring/MS-blind-spot audits, and source-calibrated L2 model fitting (`model_schema 2.0`). |
| [**Topiary**](https://github.com/openvax/topiary) (`>=6.70.0`, `topiary.properties`) | 164 fast, process-agnostic single-peptide descriptors and 7 source-calibrated dataset-level probability models accelerated in batch by [Parakeet](https://github.com/openvax/parakeet). Useful to any Topiary caller (immunopeptidomics QC, ELISPOT/multimer validation library filtering, or epitope DSL expressions). |
| [**Vaxrank**](https://github.com/openvax/vaxrank) (`>=4.2.0`, `vaxrank.spps_manufacturability`) | Explicit synthesis and formulation process profiles, four orthogonal risk axes (including mechanistic chiral risk invisible to MS datasets), empirically verified 90%–100% precision hard-stop cliffs, out-of-distribution blind-spot flags, window-selection rules, chemist advisories, and exact Poisson-binomial vaccine-pool delivery forecasting. |

## Empirical failure-risk curves

All failure-risk curves below were computed directly with Topiary descriptors
across 201,784 unique peptides in `pepsynth` (`1,771` PepSySco ambient-batch
Fmoc peptides, `73,464` JPT SPOT HLA-II recovery peptides, `124,955` JPT
tryptic LC-MS recovery peptides, `820` fast-flow AFPS on-resin aggregation
sequences, and `101,903` CRG 21-day aqueous stability sequences; shaded bands
indicate 95% Wilson confidence intervals).

### 1. Reverse-phase HPLC retention (Guo index)

The Guo reverse-phase HPLC retention index (sum of residue retention
coefficients) is the single strongest cross-platform predictor of synthesis and
purification failure. In PepSySco ambient batch synthesis, empirical failure
climbs from **2.4%** (Guo 10–20) to **16.0%** (40–50), **43.8%** (60–70), and
**53.9%** (70–80). On JPT SPOT cellulose membranes, failure jumps from **5.5%**
(10–20) to **48.6%** (60–70), **64.9%** (70–80), and **97.1%** above Guo 80
(100% in both the 80–90 and >100 bins). On JPT tryptic recovery, unrecovered
rates climb from **15.9%** (20–30) to **58.4%** (80–90), **73.8%** (90–100),
and **90.2%** above Guo 100.

![Empirical failure rate vs Guo RP-HPLC retention index](assets/technical-report/figures/fig7_spps_failure_vs_guo_retention.svg)

*Guo retention above `100` triggers a universal hard stop across all processes (`extreme_hplc_retention_gt_100`); Guo retention above `80` triggers a SPOT-specific hard stop (`spot_extreme_hplc_retention_gt_80`) and an SLP out-of-distribution warning at length >= 20 aa.*

### 2. Peak 7-mer hydrophobicity (Kyte–Doolittle GRAVY)

Peak local hydrophobicity shows why Vaxrank separates **probabilistic risk**
from **verified hard stops**. Vaxrank's legacy 2017 high-priority cutoff
(`max 7-mer GRAVY > 2.5`) enters a rising slope (~24–40% failure), and
`GRAVY > 3.0` reaches **60.0%** failure in PepSySco (50.0% in the 3.0–3.4 bin,
34.1% in JPT SPOT HLA-II, 32.8% in JPT tryptic). Because 40% of peptides above
3.0 still synthesize cleanly, `GRAVY > 3.0` is scored as a probabilistic
purification penalty rather than a hard stop. Only above **`GRAVY > 3.8`** does
empirical failure cross the 90%–100% hard-stop frontier (**96.2%** in JPT SPOT
HLA-II, 25/26 unrecovered; **95.8%** overall verified precision).

![Empirical failure rate vs peak 7-mer GRAVY](assets/technical-report/figures/fig8_spps_failure_vs_max_7mer_gravy.svg)

### 3. Peptide length and the 20–30 aa clinical SLP regime

Synthesis difficulty scales steeply with chain length across every dataset.
PepSySco ambient-batch failure jumps from **1.3%** for 9-mers to **19.5%** for
15-mers; JPT SPOT HLA-II unrecovered rates rise from **4.4%** (10–12 aa) to
**14.2%** (15 aa) and **20.2%** (23–25 aa); JPT tryptic unrecovered rates rise
from **9.1%** (9 aa) to **19.1%** (15 aa) and **39.8%** (26–31 aa). In 90 °C
fast-flow AFPS, in-line UV on-resin aggregation increases monotonically from
**31.8%** (6–9 aa) to **60.0%** (16–18 aa) and **83.7%** (26–34 aa). Because
open ambient-batch MS datasets contain very few 20–30 aa clinical SLPs,
Vaxrank explicitly attaches `out_of_distribution_flags` whenever a long SLP
(>= 20 aa) enters high-retention, aspartimide-prone, or multi-cysteine regimes.

![Empirical failure and on-resin aggregation rate vs peptide length](assets/technical-report/figures/fig9_spps_failure_vs_peptide_length.svg)

### 4. Cumulative oxidation burden (Met + Trp + Cys)

Oxidation-prone residues (`Met + Trp + Cys`) compound purification loss during
acid cleavage and RP-HPLC isolation at >= 95% purity. Across 124,955 JPT
tryptic peptides, the empirical unrecovered rate rises strictly monotonically
from **12.2%** (0 M/W/C) to **24.9%** (1), **41.6%** (2), **62.1%** (3),
**78.4%** (4), **87.9%** (5), and **95.8%** (>= 6 residues; 68/71 failed).
Under >= 95% purity profiles, `Met + Trp + Cys >= 6` triggers the
`extreme_oxidation_burden_mwc_ge_6` hard stop.

![Empirical failure and 21-day degradation rate vs oxidation burden](assets/technical-report/figures/fig10_spps_failure_vs_oxidation_burden.svg)

### 5. Exact Poisson-binomial vaccine-pool delivery forecasting

Clinical vaccine manufacturing is a **portfolio** decision: even if individual
peptides succeed 80% of the time, ordering 20 peptides gives only a **65.1%**
chance of delivering at least 16 constructs. At the historical unfiltered GMP
baseline (67.0% per-peptide success, as in Truex 2020 and PGV001), ordering 20
peptides yields just a **15.9%** chance of delivering >= 16 peptides (requiring
**28 peptides ordered** to hit 90% delivery confidence). Dropping the highest-risk
candidates to lift mean success to **89.5%** raises `P(>= 16 of 20 delivered)`
to **94.8%** without increasing batch size.

![Exact Poisson-binomial portfolio delivery probability across order sizes](assets/technical-report/figures/fig11_spps_portfolio_delivery_curve.svg)

## Process profiles (`SppsProcessProfile`)

Rather than assuming one hidden synthesis chemistry, Vaxrank parameterizes
manufacturability by an explicit `SppsProcessProfile`. Six built-in presets
cover the most common clinical and research workflows:

| Preset | Synthesis mode | Resin | Coupling | Purity | Formulation | Default mitigations |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `gmp_batch_wang` *(default)* | `batch_fmoc` | `wang` | `uronium_base` | 95% | `lyophilized` | None |
| `gmp_batch_2ctc` | `batch_fmoc` | `2ctc` | `carbodiimide_oxyma` | 95% | `lyophilized` | Pseudoprolines, Asp(OMpe), His(Boc) |
| `gmp_batch_rink` | `batch_fmoc` | `rink_amide` | `carbodiimide_oxyma` | 95% | `lyophilized` | None |
| `fast_flow_afps` | `fast_flow_afps` | `rink_amide` | `pyaop` | 95% | `lyophilized` | None |
| `jpt_spot` | `spot_cellulose` | `cellulose_ester` | `carbodiimide_oxyma` | 70% | `lyophilized` | None |
| `screening_crude` | `batch_fmoc` | `wang` | `carbodiimide_oxyma` | 70% | `aqueous_acidic` | None |

Every field on `SppsProcessProfile` can also be overridden individually from
CLI, YAML, or Python:

- `synthesis_mode`: `batch_fmoc`, `microwave_fmoc`, `fast_flow_afps`, `spot_cellulose`
- `resin`: `wang`, `2ctc`, `rink_amide`, `cellulose_ester`
- `coupling`: `uronium_base` (HBTU/HATU/DIEA), `carbodiimide_oxyma` (DIC/Oxyma), `pyaop`
- `purity_spec_percent`: target RP-HPLC purity in `[0, 100]` (synced automatically with `peptide.purity_percent` / `--peptide-purity-percent`)
- `formulation`: `lyophilized`, `aqueous_acidic`, `aqueous_neutral`
- `use_pseudoprolines`: Ser/Thr pseudoproline dipeptides to disrupt on-resin beta-sheet aggregation
- `use_backbone_asp_protection`: Asp(OMpe)/Dmb-Gly protection against aspartimide formation
- `use_his_boc`: `Fmoc-His(Boc)-OH` low-epimerization side-chain protection
- `max_failure_probability`: threshold in `(0, 1]` above which a peptide is classified as `high_risk` (default `0.50`)

How chemistry changes the assessment:

- **Resin & diketopiperazine (DKP) cleavage**: C-terminal `Pro-Pro` (60.3% empirical failure on ester supports) is heavily penalized on `wang` and `cellulose_ester`, mildly penalized on `rink_amide`, and suppressed on sterically hindered `2ctc`.
- **Resin/coupling & chiral integrity**: C-terminal `Cys` and `His` epimerization (plus piperidine beta-elimination of Cys on Wang) carry high `chiral_risk` under `gmp_batch_wang` (`0.85` / `0.75`), dropping to `0.10` under `2ctc` or `use_his_boc=True`.
- **Formulation & storage stability**: `Asn-Gly` deamidation (Robinson neutral-pH half-life ~1 day) is strongly penalized in `aqueous_neutral` (`>=2` sites triggers a hard stop), mildly flagged in `lyophilized`, and attenuated in `aqueous_acidic`. Conversely, `Asp-Pro` acid cleavage and N-terminal `Gln` pyroglutamate cyclization spike under `aqueous_acidic`.
- **Elevated temperature & mitigations**: `microwave_fmoc` and `fast_flow_afps` raise heat-driven aspartimide and internal Cys/His epimerization weights unless `use_backbone_asp_protection` or `use_his_boc` is enabled.

## Orthogonal risk axes, hard stops, and OOD flags

Each peptide receives a `ManufacturabilityAssessment` with four orthogonal
`[0, 1]` risk axes, one process-matched failure probability estimate
(grounded strictly in the process-matched source model:
`ambient_batch_failure_prob`, `jpt_spot_unrecovered_prob`, or
`on_resin_aggregation_prob`, never overridden by the uncalibrated CRG tryptic
LC-MS table-absence proxy; clinical GMP target calibration remains
unestablished), a discrete risk tier, and actionable advisories:

1. **`synthesis_risk`** — on-resin chain elongation: process-matched source model (`ambient_batch_failure_prob`, `jpt_spot_unrecovered_prob`, or `on_resin_aggregation_prob`) combined via noisy-OR with on-resin aggregation, resin-gated DKP, protection/heat-gated aspartimide exposure, and beta-branched (`V`/`I`/`T`) steric runs.
2. **`chiral_risk`** — strictly mechanistic C-terminal and internal `Cys`/`His` epimerization. Deliberately decoupled from MS-trained models because D-His/L-His and D-Cys/L-Cys are isobaric and invisible in mass-spectrometry datasets.
3. **`purification_risk`** — RP-HPLC isolation and solubility: `crg_filtered_absence_prob` (CRG filtered stability-table absence transfer proxy, replacing retired `gmp_purity_risk_prob` in `topiary>=6.70.0` / `pepsynth v0.5.0`), `solution_aggregation_prob`, `protected_insolubility_prob`, Guo retention index, peak 7-mer GRAVY, neutral-pI / low-net-charge precipitation risk, and >= 95% purity `Met + Trp + Cys` oxidation burden.
4. **`stability_risk`** — formulation-gated chemical stability: `aqueous_21d_degradation_prob`, N-terminal `Cys` thiazolidine/dimerization, cysteine disulfide scrambling, `Met`/`Trp` oxidation, N-terminal `Gln`/`Glu`/`Asn` cyclization, `Asp-Pro` hydrolysis, and Robinson `Asn` deamidation kinetics.

### Verified hard-stop cliffs (`hard_stop_reasons`)

Hard stops are reserved strictly for rules verified at **90%–100% failure
precision** in `pepsynth`:

| Hard-stop code | Trigger condition | Empirical failure precision |
| :--- | :--- | :--- |
| `extreme_hplc_retention_gt_100` | Guo RP-HPLC retention > 100 | 90.2%–100% (tryptic / SPOT) |
| `extreme_7mer_hydrophobicity_gt_3.8` | Max 7-mer GRAVY > 3.8 | 95.8%–96.2% (JPT SPOT HLA-II) |
| `spot_extreme_hplc_retention_gt_80` | `spot_cellulose` and Guo retention > 80 | 97.1% (JPT SPOT HLA-II) |
| `extreme_oxidation_burden_mwc_ge_6` | `purity_spec_percent >= 95` and `Met+Trp+Cys >= 6` | 95.8% (JPT tryptic) |
| `extreme_neutral_deamidation_ng_ge_2` | `formulation == aqueous_neutral` and `Asn-Gly >= 2` | >90% (Robinson `t50 ~ 1 d`) |

### Risk tiers (`risk_tier`)

Peptides fall into one of four ordered tiers (used directly by the `risk_tier`
window-selection rule):

- `high_confidence`: no hard stops, `predicted_failure_probability < 0.25`, and all four risk axes `< 0.50`
- `moderate_risk`: `predicted_failure_probability >= 0.25` or any risk axis `>= 0.50`
- `high_risk`: `predicted_failure_probability >= max_failure_probability` (default `0.50`) or `chiral_risk >= 0.70`
- `hard_stop`: one or more verified `hard_stop_reasons` triggered (`predicted_failure_probability` floored at `>= 0.90`)

### Out-of-distribution & MS blind-spot flags (`out_of_distribution_flags`)

Open synthesis datasets carry systematic sampling and detection blind spots.
Vaxrank surfaces these explicitly rather than extrapolating silently:

- `c_terminal_histidine_ms_blind_spot` / `c_terminal_cysteine_ms_blind_spot`: isobaric stereochemical epimerization on non-2-CTC resin (missed by MS readouts)
- `long_slp_high_hplc_retention_gt_80`: peptide length >= 20 aa with Guo retention > 80
- `long_slp_asp_gly_aspartimide_exposure`: length >= 20 aa with unprotected `Asp-Gly` motifs
- `long_slp_multiple_cysteines`: length >= 20 aa with >= 2 cysteines

## Configuration: symmetric across CLI, YAML, and Python

CLI flags, YAML config, and the Python API expose the **exact same** presets,
chemistry overrides, and window-selection rule sets.

### Default vs. `openvax-v1` rule sets

Window placement selects the best flanking amino-acid window around each
mutation or targetable region among candidates within
`vaccine_peptides.score_fraction_of_best` (default `0.99`) of the top binding
score. Manufacturability breaks ties during window placement without altering
biological antigen ranking.

- **`default`** (`DEFAULT_MANUFACTURABILITY_RULES`, default in Vaxrank `>=4.2.0`):
  `[hard_stop_cliff, risk_tier, predicted_failure_probability, chiral_risk, purification_risk, synthesis_risk, stability_risk]`
- **`openvax-v1`** (`OPENVAX_V1_MANUFACTURABILITY_RULES`, pinned automatically by `--config builtin:openvax-v1`):
  the historical 2017 10-rule tuple `[cysteine_count, cterm_hydropathy, max_hydropathy_high, difficult_n_terminal, c_terminal_cysteine, c_terminal_proline, n_terminal_asparagine, aspartate_proline, max_hydropathy_low, min_hydropathy]`

### 1. CLI

Select a preset, override any individual synthesis/formulation knob, or switch
rule sets directly on the command line (all flags appear under
`vaxrank help peptide`):

```sh
# Use a preset profile (data-grounded default rules active automatically)
vaxrank \
  --vcf somatic.vcf \
  --bam tumor.bam \
  --mhc-predictor netmhcpan \
  --mhc-alleles 'HLA-A*02:01,HLA-B*07:02' \
  --vaccine-type peptide \
  --peptide-process-profile gmp_batch_2ctc \
  --peptide-purity-percent 95 \
  --output-dir vaccine_out/

# Customize chemistry directly on top of a preset
vaxrank ... \
  --vaccine-type peptide \
  --peptide-process-profile gmp_batch_wang \
  --peptide-resin 2ctc \
  --peptide-coupling carbodiimide_oxyma \
  --peptide-formulation aqueous_neutral \
  --peptide-pseudoprolines \
  --peptide-backbone-asp-protection \
  --peptide-his-boc \
  --peptide-max-failure-probability 0.40 \
  --peptide-manufacturability-rules default

# Reproduce historical 2017 window tie-breaking
vaxrank ... --peptide-manufacturability-rules openvax-v1

# Or pass a custom comma-separated rule list
vaxrank ... --peptide-manufacturability-rules hard_stop_cliff,c_terminal_histidine,c_terminal_pro_pro,predicted_failure_probability
```

Complete peptide manufacturability CLI flags:

| Flag | Values / Type | Purpose |
| :--- | :--- | :--- |
| `--peptide-process-profile` | `gmp_batch_wang`, `gmp_batch_2ctc`, `gmp_batch_rink`, `fast_flow_afps`, `jpt_spot`, `screening_crude` | Base SPPS synthesis and formulation preset |
| `--peptide-synthesis-mode` | `batch_fmoc`, `microwave_fmoc`, `fast_flow_afps`, `spot_cellulose` | Override synthesis mode |
| `--peptide-resin` | `wang`, `2ctc`, `rink_amide`, `cellulose_ester` | Override solid support resin |
| `--peptide-coupling` | `uronium_base`, `carbodiimide_oxyma`, `pyaop` | Override activation chemistry |
| `--peptide-formulation` | `lyophilized`, `aqueous_acidic`, `aqueous_neutral` | Override formulation storage mode |
| `--peptide-purity-percent` | float in `[0, 100]` (default `95.0`) | Target RP-HPLC purity specification |
| `--[no-]peptide-pseudoprolines` | bool | Toggle Ser/Thr pseudoproline mitigation |
| `--[no-]peptide-backbone-asp-protection` | bool | Toggle Asp(OMpe)/Dmb aspartimide protection |
| `--[no-]peptide-his-boc` | bool | Toggle `Fmoc-His(Boc)-OH` chiral protection |
| `--peptide-max-failure-probability` | float in `(0, 1]` (default `0.50`) | Calibrated `high_risk` failure cutoff |
| `--peptide-manufacturability-rules` | `default`, `openvax-v1`, or comma-separated rule names | Window tie-break rule set |

### 2. YAML config

Place settings under `peptide.manufacturability:` (run `vaxrank config > trial.yaml`
to start from the full commented template). `process_profile` accepts either a
preset name string or a mapping overriding any field of `SppsProcessProfile`,
and `rules` accepts `"default"`, `"openvax-v1"`, or an explicit list of rules:

```yaml
peptide:
  purity_percent: 95.0
  max_constructs: 20
  num_pools: 4
  manufacturability:
    # Option A: preset name
    # process_profile: gmp_batch_2ctc

    # Option B: preset name + custom chemistry/formulation overrides
    process_profile:
      name: gmp_batch_wang
      resin: 2ctc
      coupling: carbodiimide_oxyma
      formulation: aqueous_neutral
      use_pseudoprolines: true
      use_backbone_asp_protection: true
      use_his_boc: true

    max_failure_probability: 0.40

    # Preset name ("default" or "openvax-v1") or explicit ordered list:
    rules: default
```

### 3. Python API

```python
from vaxrank import (
    DEFAULT_MANUFACTURABILITY_RULES,
    OPENVAX_V1_MANUFACTURABILITY_RULES,
    ManufacturabilityConfig,
    SppsProcessProfile,
    assess_peptide_manufacturability,
    assess_peptides_manufacturability_batch,
    forecast_portfolio_delivery,
    min_order_size_for_target,
)

# 1. Assess one peptide under a preset or custom chemistry mapping/profile
assessment = assess_peptide_manufacturability(
    "KLAENGSTVDKLAENGSTVH",
    {
        "name": "gmp_batch_wang",
        "resin": "2ctc",
        "coupling": "carbodiimide_oxyma",
        "formulation": "aqueous_neutral",
        "use_pseudoprolines": True,
        "max_failure_probability": 0.40,
    },
)
print(
    assessment.risk_tier,
    round(assessment.predicted_success_probability, 3),
    assessment.hard_stop_reasons,
    assessment.chemist_advisories,
)

# 2. Batch-score a candidate pool (via Topiary's Parakeet kernel) + delivery forecast
assessments = assess_peptides_manufacturability_batch(
    candidate_sequences,
    profile="gmp_batch_2ctc",
)
forecast = forecast_portfolio_delivery(
    list(assessments.values()),
    target_successes=16,
    confidence=0.90,
)
print(
    f"Expected {forecast.expected_successes:.1f}/{forecast.pool_size}, "
    f"P(>=16)={forecast.prob_at_least_16:.1%}, "
    f"recommended order size={forecast.recommended_order_size}"
)

# 3. Configure ranking / assembly identically to YAML and CLI
mfg_cfg = ManufacturabilityConfig(
    process_profile=SppsProcessProfile(
        name="custom_gmp",
        resin="2ctc",
        coupling="carbodiimide_oxyma",
        formulation="lyophilized",
        use_pseudoprolines=True,
        use_his_boc=True,
        max_failure_probability=0.40,
    ),
    rules="default",  # or "openvax-v1" or explicit tuple of rule names
)
```

### Complete registered rule catalog (30 rules)

Every rule in `MANUFACTURABILITY_RULE_REGISTRY` returns a numeric penalty
(lower is better) evaluated left-to-right during window tie-breaking:

| Group | Registered rule names |
| :--- | :--- |
| **Default data-grounded (`default`, 7)** | `hard_stop_cliff`, `risk_tier`, `predicted_failure_probability`, `chiral_risk`, `purification_risk`, `synthesis_risk`, `stability_risk` |
| **Historical 2017 (`openvax-v1`, 10 + 1)** | `cysteine_count`, `cterm_hydropathy`, `max_hydropathy_high`, `difficult_n_terminal`, `c_terminal_cysteine`, `c_terminal_proline`, `n_terminal_asparagine`, `aspartate_proline`, `max_hydropathy_low`, `min_hydropathy` (plus optional `n_terminal_methionine`) |
| **Fine-grained Topiary-backed (12)** | `c_terminal_histidine`, `c_terminal_pro_pro`, `n_terminal_cysteine`, `n_terminal_glutamine`, `n_terminal_glutamate`, `methionine_count`, `oxidation_prone_count`, `hplc_retention_index`, `asn_gly_count`, `fast_deamidation_sites`, `neutral_pi_low_charge`, `aspartimide_cycle_exposure` |

## Construct outputs & portfolio delivery schema

When `assemble_peptide_constructs()` emits a peptide vaccine pool:

- **Per-construct manifest (`manifest.json`)**: each construct's `manufacturability`
  object preserves legacy GRAVY/motif metrics alongside the flattened SPPS
  assessment fields (`process_profile`, four risk axes,
  `predicted_failure_probability`, `predicted_success_probability`, `risk_tier`,
  `hard_stop_reasons`, `out_of_distribution_flags`, `chemist_advisories`).
- **Compact HTML/PDF/ASCII reports**: product summary tables display calibrated
  `P(succeed)` and `Risk` tier per construct without cluttering the biological
  ranking view.
- **Portfolio delivery audit (`selection_audit["portfolio_delivery_forecast"]`)**:
  records `process_profile`, `pool_size`, `expected_successes`,
  `mean_success_probability`, `target_successes`, `prob_at_least_target`,
  `prob_at_least_16`, `prob_at_least_18`, `high_risk_count`, `hard_stop_count`,
  and `recommended_order_size` (computed via exact Poisson-binomial dynamic
  programming over the heterogeneous per-peptide probabilities).

## Do SPPS manufacturability heuristics apply to mRNA constructs?

**No.** None of the solid-phase synthesis heuristics above apply to translated
mRNA polyepitopes, and Vaxrank automatically skips peptide manufacturability
tie-breaking and SPPS report sections when designing mRNA-only runs
(`--vaccine-type mrna`):

- **Why SPPS rules do not transfer**: Ribosomal translation does not attach a
  C-terminal ester to a solid resin (so Wang/2-CTC DKP cleavage and C-terminal
  Cys/His base-catalyzed epimerization do not occur), does not run TFA cleavage
  or RP-HPLC elution (so Guo retention index, Asp-Pro acid cleavage, and
  protected-chain DMF insolubility do not apply), and does not store naked
  peptides in aqueous or lyophilized vials (so 21-day vial degradation and
  disulfide scrambling in formulation buffer are irrelevant).
- **What Vaxrank already checks for mRNA**: In vitro transcription (IVT) and
  nucleotide synthesis constraints live in `vaxrank/mrna_cds.py` (windowed GC
  bounds, homopolymer caps, T7 class II terminator avoidance, Type IIS
  restriction sites, sense-strand uridine depletion, and Biotite translation
  verification), while chimeric junction neoepitopes are minimized in
  `vaxrank/junction_swap.py` via Held-Karp DP.
- **Separate in-vivo polypeptide biology for Sec/MITD mRNA**: For mRNA
  constructs carrying an N-terminal ER signal peptide and C-terminal MITD
  trafficking domain (BioNTech FixVac/iNeST architecture), three distinct
  secretory-pathway polypeptide checks (separate from SPPS rules) are
  biologically relevant and belong in a dedicated mRNA polypeptide QC layer
  rather than SPPS scoring:
  1. **Unintended ER stop-transfer transmembrane helices** (~18–22 consecutive
     hydrophobic residues) that can arrest translocation in the Sec61
     translocon rather than entering the ER lumen.
  2. **Cryptic N-linked glycosylation motifs (`N-X-[S/T]`, `X != P`)** that get
     glycosylated in the ER lumen and can either sterically mask epitopes or
     deamidate `Asn -> Asp` upon cytosolic PNGase deglycosylation during ERAD.
  3. **Unpaired luminal cysteines** that can form aberrant intermolecular
     disulfides in the oxidizing ER lumen and trigger ER-retention/UPR stress
     (distinct from cytosolic proteasome/DRiP processing of non-secreted mRNA
     constructs).
