# MHC binding predictors

Vaxrank runs MHC binding predictors through
[MHCTools](https://github.com/openvax/mhctools). Run `vaxrank list-predictors`
to see names and aliases offline, then `vaxrank help predict` for prediction
and runtime options. Select one or more models with `--predictor`. Supply
`--alleles` or `--alleles-file` and optional `--peptide-lengths`. Repeat
the length option to add distinct lengths. The `--mhc-predictor`,
`--mhc-alleles`, `--mhc-alleles-file` and `--mhc-peptide-lengths` spellings
remain available. Replace `--mhc-epitope-lengths` with `--peptide-lengths`.

Use `--mhc-num-workers` for prediction and `--num-workers` for RNA processing.
Set `MIXMHCPRED_PYTHON` to the backend interpreter for MixMHCpred and PRIME.

Names marked "requires local install" need the
vendor's own executable on your `PATH`. The historical IEDB names also run
local tools; they do not call a web API or fall back to HTTP.

MHCflurry also needs model weights (`mhcflurry-downloads fetch`). Check the
[MHCtools predictor guide](https://openvax.github.io/mhctools/) for model
installation and allele/length support.

| `--predictor` | Tool | MHC Class | Notes |
|--------------------|------|-----------|-------|
| `mhcflurry` | [MHCflurry](https://github.com/openvax/mhcflurry) | I | Open-source neural network; Python package installed with MHCtools; fetch model weights separately |
| `mhcflurry-processing` | MHCflurry processing | I | Allele-independent flanking-context antigen processing model |
| `class1-processing` | Topiary/MHCtools Class I processing | I | Human-calibrated class I processing composite (MHCflurry processing + DeepTAP, or Pepsickle + DeepTAP) |
| `class1-presentation` | Topiary/MHCtools Class I presentation | I | Human-calibrated class I presentation composite (MHCflurry + NetMHCpan 4.2 + DeepTAP) |
| `deeptap` | DeepTAP | -- | Human TAP1/TAP2 peptide transport predictor |
| `tap-smm`, `tap-smm-human`, `tap-smm-mouse` | TAP-SMM | -- | Species-specific TAP transport predictors (Peters 2003 human; Burgevin 2008 mouse) |
| `eramer` | ERAMER | -- | Human ERAP1 N-terminal trimming predictor |
| `bigmhc` | [BigMHC](https://github.com/KarchinLab/bigmhc) | I | Defaults to the EL model |
| `bigmhc-el` | [BigMHC](https://github.com/KarchinLab/bigmhc) EL | I | Presentation (eluted ligand) model |
| `bigmhc-im` | [BigMHC](https://github.com/KarchinLab/bigmhc) IM | I | Immunogenicity model |
| `pepsickle` | [Pepsickle](https://github.com/pdxgx/pepsickle) | -- | Proteasomal cleavage predictor |
| `netmhc` | [NetMHC](https://services.healthtech.dtu.dk/services/NetMHC-4.0/) | I | Auto-detects NetMHC3 or NetMHC4 |
| `netmhc3` | NetMHC 3.x | I | Requires local install |
| `netmhc4` | [NetMHC 4.0](https://services.healthtech.dtu.dk/services/NetMHC-4.0/) | I | Requires local install |
| `netmhcpan` | [NetMHCpan](https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/) | I | Auto-detects installed version |
| `netmhcpan28` | NetMHCpan 2.8 | I | Requires local install |
| `netmhcpan3` | NetMHCpan 3.x | I | Requires local install |
| `netmhcpan4` | [NetMHCpan 4.0](https://services.healthtech.dtu.dk/services/NetMHCpan-4.0/) | I | Default mode (EL + BA) |
| `netmhcpan4-ba` | NetMHCpan 4.0 | I | Binding affinity mode only |
| `netmhcpan4-el` | NetMHCpan 4.0 | I | Eluted ligand mode only |
| `netmhcpan41` | [NetMHCpan 4.1](https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/) | I | Default mode (EL + BA) |
| `netmhcpan41-ba` | NetMHCpan 4.1 | I | Binding affinity mode only |
| `netmhcpan41-el` | NetMHCpan 4.1 | I | Eluted ligand mode only |
| `netmhcpan42` | NetMHCpan 4.2 | I | Default mode (EL + BA) |
| `netmhcpan42-ba` | NetMHCpan 4.2 | I | Binding affinity mode only |
| `netmhcpan42-el` | NetMHCpan 4.2 | I | Eluted ligand mode only |
| `netmhccons` | [NetMHCcons](https://services.healthtech.dtu.dk/services/NetMHCcons-1.1/) | I | Requires local install |
| `netmhcstabpan` | [NetMHCstabpan](https://services.healthtech.dtu.dk/services/NetMHCstabpan-1.0/) | I | Stability predictor; requires local install |
| `netchop` | [NetChop](https://services.healthtech.dtu.dk/services/NetChop-3.1/) | -- | Proteasomal cleavage predictor |
| `netmhciipan` | [NetMHCIIpan](https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.3/) | II | Auto-detects installed version |
| `netmhciipan3` | NetMHCIIpan 3.x | II | Requires local install |
| `netmhciipan4` | [NetMHCIIpan 4.0](https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.0/) | II | Default mode (EL + BA) |
| `netmhciipan4-ba` | NetMHCIIpan 4.0 | II | Binding affinity mode only |
| `netmhciipan4-el` | NetMHCIIpan 4.0 | II | Eluted ligand mode only |
| `netmhciipan43` | [NetMHCIIpan 4.3](https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.3/) | II | Default mode (EL + BA) |
| `netmhciipan43-ba` | NetMHCIIpan 4.3 | II | Binding affinity mode only |
| `netmhciipan43-el` | NetMHCIIpan 4.3 | II | Eluted ligand mode only |
| `mixmhcpred` | [MixMHCpred](https://github.com/GfellerLab/MixMHCpred) | I | Requires local install |
| `netmhcpan-iedb` | NetMHCpan compatibility wrapper | I | Requires local NetMHCpan 4.1 BA |
| `netmhccons-iedb` | NetMHCcons compatibility wrapper | I | Requires local NetMHCcons |
| `netmhciipan-iedb` | NetMHCIIpan compatibility wrapper | II | Requires local NetMHCIIpan 4.3 BA |
| `smm-iedb` | SMM compatibility wrapper | I | Requires local SMM |
| `smm-pmbec-iedb` | SMM-PMBEC compatibility wrapper | I | Requires local SMM-PMBEC |
| `random` | Random | -- | Returns random scores; for testing only |

## Optional Weirdo category scores

[Topiary](https://github.com/openvax/topiary) includes the released
[WEIRDO](https://openvax.github.io/mhctools/predictors/foreignness/) model in
its ordinary installation. Its `foreignness` predictions are allele-independent
and retain their exact model/artifact version and score policy through Topiary
tables, native `CandidateEpitope` records, and saved Vaxrank datasets. Imported
matched-comparator rows also retain their own measurement context.

For a dataset that already contains Weirdo predictions, opt into the score
with `epitopes.score_expr=peptide_view(foreignness[weirdo].score)`. Ordinary
binding-based scoring is unchanged when these observations are merely present.
Keep the complete `predictor_version` and `measurement_context` columns when
transporting the table; native dataset save/load preserves them automatically.

The released policy is `human-self-complement-v1`: one minus the model's
human-category output. It accepts canonical 8–11-residue peptides and only a
human reference host (taxon 9606). Do not apply this policy as a mouse/B16
self reference; a rodent training category is not a mouse-specific model.
This is an experimental category score, with no confirmed immune-response
ranking benefit. It is not a self-safety verdict or a substitute for binding,
presentation, or self-proteome evidence. It is also distinct from the published
IEDB similarity feature used by `tesla-recognition-v1`.

## Effective prediction stages

The normal text/HTML/PDF reports and `run_summary.txt` include the effective
prediction configuration. Native output embeds the same record under
`run_configuration.effective_predictions`; it includes actual model/version
identities, endpoints, recorded alleles and peptide lengths, context, cache
behavior, coverage and whether each stage executed, skipped or replayed evidence.
Unknown historical versions and unrecorded coverage remain explicit.

Candidate and junction inference both use Topiary's public prediction contract.
Candidate selection uses `epitopes.selection_policy`, or the legacy controls
translated to the displayed Topiary DSL expression. See
[selection policies](selection-policies.md). The separate RNA support, vaccine
window ranking and construct assembly settings continue to apply afterward.

Junction optimization selects one percentile-rank endpoint:

```bash
vaxrank ... --mrna-junction-predictor netmhcpan42 \
  --mrna-junction-rank-kind pMHC_presentation \
  --mrna-junction-rank-strong 0.5 --mrna-junction-rank-mild 2.0
```

The API counterpart is `RNAConstructConfig(junction_rank_kind=...)`;
YAML uses `mrna.junction_rank_kind`. `auto` preserves the historical preference:
use affinity when the model declares it, otherwise presentation. It never pools
endpoints. Every requested peptide/allele needs a finite percentile rank from
one model/version. Missing coverage now fails; it cannot win as zero burden.
The thresholds count ranks **at or below** their values. They are configurable
selection heuristics, not calibrated probabilities of an immune response.
NetMHCpan's BA and EL ranks describe different trained endpoints
([DTU output documentation](https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/)).

Configured candidate and junction models are described through Topiary's public
`describe_prediction_models` API. The report keeps this configuration separate
from identities observed in prediction rows: configuring a model is not proof
that it returned complete coverage. Older native files without that inventory
continue to report only the evidence they actually retained.

External/native replay runs no candidate or junction inference implicitly.
Select fresh/additive candidate inference or an explicit junction model to
request it. Direct VCF/BAM runs may reuse their single candidate model for
junctions; multiple candidate models require an explicit junction choice.

## Pepsickle runtime

[MHCtools](https://openvax.github.io/mhctools/predictors/processing/#pepsickle)
runs the Pepsickle epitope model in a subprocess. For a separate installation,
set `PEPSICKLE_PYTHON` to the compatible Python executable or launcher.
`PEPSICKLE_GB_PYTHON` applies only to the gradient-boosted digestion model.
Without an override, MHCtools uses the current Python environment.

Fresh VCF/BAM runs check the selected model by default. If the model cannot
load, Vaxrank logs the reason and skips annotation. When you explicitly request
`--processing-aware-annotation`, an unavailable model stops the run before ranking.
Use `--no-processing-aware-annotation` to disable this step.

MHCtools returns the software version and weight digest with the batch scores.
If either differs from the initial probe, annotation stops and a
cleavage audit reports a failed batch without scores or a weight hash. Restart
the run with a stable worker environment.

The native annotation records the worker's package version in `predictor_version`
and the weight SHA-256 in `model_asset_sha256`. Cleavage audits report the same
identity in `model.version` and `model_asset_sha256`. Replaying saved evidence
does not inspect the current installation or fill in missing historical hashes.
Each annotation applies to one source sequence and offset. A sequence endpoint
has no C-boundary score. The geometric mean is a review aid and leaves ranking
unchanged. It has no interpretation as a calibrated presentation probability.
