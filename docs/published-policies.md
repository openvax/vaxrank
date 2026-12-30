# Published comparison policies

Inspect the bundled definitions without providing biological inputs:

```sh
vaxrank policies
vaxrank policies show lens-v1
vaxrank policies show pvacseq-aggregate-v1
vaxrank policies show tesla-presentation-v1
vaxrank policies show tesla-recognition-v1
```

Select a bundle with `--config builtin:NAME`. `vaxrank policies show NAME` prints its resolved
configuration, expanded Topiary expressions, required evidence, source version
and citation. The frozen `openvax-v1` bundle remains available. Overrides create
a derived configuration; the saved effective definition and digest identify it.

| Bundle | Evidence and behavior |
| --- | --- |
| `lens-v1` | LENS 1.9 documented score: `max(0, 1 − IC50/1000) × log2(coding-support reads)/max(log2(coding-support reads)) × CCF`. Missing optional CCF contributes 1. |
| `pvacseq-aggregate-v1` | Retains upstream best-peptide/Tier decisions and reproduces pVACtools 7.1.4 default aggregate ordering: Tier, summed dense ranks of expression/IC50/percentile, IC50 rank, Gene, AA Change. |
| `tesla-presentation-v1` | Experimental Wells et al. presentation gates: affinity `<34 nM`, tumor epitope abundance `>33 TPM`, and pMHC binding stability `>1.4 hours`. Passing epitopes order by affinity. |
| `tesla-recognition-v1` | Adds recognition gates: mutant/WT affinity `<0.1` with positive WT affinity, or published foreignness `>10⁻¹⁶`. A known passing OR branch is sufficient; otherwise missing evidence excludes the occurrence. |
| `protein-synthesis-odds-v1` | Uncompressed MHCflurry presentation odds `p / (1 - min(p, 0.9999))` × `HLA-C 0.35x` × `log2(1 + protein_synthesis_rate)` with `target_epitope_score` mutation summation. |
| `protein-synthesis-inv-rank-v1` | Uncompressed inverse percentile rank `1 / (max(%Rank, 0) + 0.01)` × `HLA-C 0.35x` × `log2(1 + protein_synthesis_rate)` with `target_epitope_score` mutation summation. |

These bundles compare epitope selection. Vaccine construction, multiple-epitope
aggregation and manufacturability remain Vaxrank procedures. Their combined
score uses `target_epitope_score`, preventing an additional RNA factor.

## LENS evidence and normalization

Use a LENS report or normalized Topiary evidence with the reader's actual
`lens_rna_reads_covering_genomic_origin_with_peptide_cds` column. This is the
reported coding-sequence support count, not Isovar partial support, gene TPM or
arbitrary coverage. Affinity is in nM and optional `ccf` is a fraction.

Normalization covers all occurrences in each input report/source partition.
Evaluate patients/reports separately; report-wide operations reject mixed named
samples. Repeated predictor rows do not add support. No pseudocount is added:
zero support or a zero log-support maximum stays unscorable. Upstream discovery
and filtering are retained in the input, not reconstructed by this score.

[LENS 1.9 scoring specification](https://uselens.io/en/lens-v1.9.0/faq.html#how-is-the-prioritization-score-calculated)

## pVACseq aggregate scope

Use the aggregate report columns `Tier`, `Allele Expr`, `IC50 MT`, `%ile MT`,
`Gene`, and `AA Change`. The Topiary reader exposes these as `pvacseq_tier`,
`rna_alt_expression`, `affinity.value`, `affinity.rank`, `gene`, and `aa_change`.
The preset requires the default median IC50/combined percentile metric choices.
Nondefault source metrics need a derived policy.

The upstream Tier carries presentation, binding, expression, clonality,
transcript, reference-match and mutation-anchor decisions. This bundle consumes
those decisions; it does not assign tiers to raw all-epitopes rows. Missing
numeric sort measurements rank at the bottom. Unknown tiers are excluded.
Expression ranks descending, matching the pinned implementation despite the
documentation's ascending wording. The score `1/ordinal_rank(...)` represents
the ordering and exact sort-key ties remain tied. Conflicting scores for multiple
occurrences of one candidate require an explicit duplicate-resolution choice.

[pVACseq aggregate criteria](https://pvactools.readthedocs.io/en/stable/pvacseq/output_files.html#the-pvacseq-aggregate-report-tiers),
[pVACtools 7.1.4 sorting implementation](https://github.com/griffithlab/pVACtools/blob/v7.1.4/pvactools/lib/sort.py)

## TESLA evidence

Provide normalized Topiary rows with affinity in nM, `pMHC_stability` values in
hours, and `tumor_abundance_tpm` containing tumor epitope abundance. Gene TPM and
read counts are not automatically substituted. Recognition also requires matched
WT affinity and/or the published IEDB similarity-derived `foreignness` feature.
The CLI does not calculate foreignness or obtain missing experimental measures.

Thresholds are strict; missing required evidence stays unknown. These
experimental bundles apply the published gates, then order survivors by affinity.

[Wells et al., Cell 2020](https://doi.org/10.1016/j.cell.2020.09.015)

## Protein synthesis and uncompressed presentation scoring

Vaxrank adopts the standardized four-quantity abundance vocabulary shared with
[ORFdata](https://github.com/openvax/orfdata), `tsamerge`, and
[Topiary](https://github.com/openvax/topiary):

| Quantity | Canonical columns | Notes |
| --- | --- | --- |
| mRNA abundance (linear TPM) | `tpm`, `gene_tpm`, `transcript_tpm`, `peptide_tpm`, `alt_tpm` | `peptide_tpm` sums linear TPM across encoding coding transcripts (excluding retained-intron, NMD, and non-coding biotypes). |
| Translation efficiency / rate | `translation_rate`, `log2_translation_efficiency`, `ln_translation_efficiency` vs. `relative_translation_weight`, `ln_translation_efficiency_residual` | Explicit `ln_` / `log2_` / `linear_` scale prefixes (`2^(alpha * log2_translation_efficiency)`, `exp(alpha * ln_translation_efficiency)`, `exp(ln_translation_efficiency_residual)`). `linear_mean_ribosome_load` is rejected from log exponentiation. Missing estimates stay `NaN` in tables and act neutrally as `1.0` inside RNA synthesis sums or via `.fillna(1.0)` in DNA-only expressions. |
| Nascent protein synthesis rate (turnover-free) | `protein_synthesis_rate`, `alt_protein_synthesis_rate`, `relative_protein_synthesis_rate` | `protein_synthesis_rate` is turnover-free nascent production flux; `relative_protein_synthesis_rate` uses per-transcript `exp(ln_translation_efficiency_residual)` weighted TPM from ORFdata RiboNN / CPU translation tables. Both stay `NaN` without mRNA TPM. |
| Steady-state MS proteomics | `protein_abundance` | Reserved strictly for steady-state protein mass or copies per cell (includes half-life/turnover); missing detections stay `NaN` and are distinct from `0.0`. |

Multiplying sigmoid-saturated presentation probabilities (`p` near `1.0`) by raw
abundance compresses large odds gaps among top binders. `protein-synthesis-odds-v1`
and `protein-synthesis-inv-rank-v1` operate in uncompressed odds or inverse-rank
space with `mhcgnomes`-backed `HLA-C 0.35x` locus weighting and
`log2(1 + protein_synthesis_rate)`. Scores remain non-negative, so
`vaccine_peptides.combined_score_expr: target_epitope_score` sums directly to
the mutation level without double-counting abundance. For mutant-allele or
multi-model consensus ranking, derive an overlay via
`protein_synthesis_epitope_config()` or `--config-text` using
`inv_rank_geomean(...)` and `alt_protein_synthesis_rate` or
`relative_protein_synthesis_rate`.

## Save and replay

For a report, select its corresponding bundle and save native evidence:

```sh
vaxrank --external-input report.tsv --no-processing-aware-annotation --config builtin:lens-v1 \
  --output-epitopes evidence.tsv --output-neoepitope-report lens-comparison.csv
vaxrank --external-input aggregate.tsv --no-processing-aware-annotation --config builtin:pvacseq-aggregate-v1 \
  --output-epitopes evidence.tsv --output-neoepitope-report pvacseq-comparison.csv
vaxrank --external-input measured.tsv --config builtin:tesla-recognition-v1 \
  --output-epitopes evidence.tsv --output-neoepitope-report tesla-comparison.csv
vaxrank --external-input evidence.tsv --output-neoepitope-report replay.csv
```

Native evidence retains the effective policy, all source measurements and
per-occurrence decisions, configuration derivation, source citations and model
choices. Add `--output-policy-dir DIR` to export separate replayable Topiary audit
tables. Use `--output-csv candidates.csv` for ranked candidate windows.
Evaluation and replay do not run predictors. Percentile-only rows remain in the
evidence even when they cannot create a quantitative native prediction object.
