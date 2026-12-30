# Varcode, Isovar, Topiary, and Vaxrank

| Library | Responsibility |
| --- | --- |
| [**Varcode**](https://github.com/openvax/varcode) | Interpret genomic alterations on transcript paths, phase variants against patient baselines, and predict coding consequences. |
| [**Isovar**](https://github.com/openvax/isovar) | Reconstruct observed RNA paths, quantify sample-scoped read and fragment support, and reconcile RNA assemblies with DNA hypotheses. |
| [**Topiary**](https://github.com/openvax/topiary) | Project protein consequences and boundaries onto `ProteinFragment` target intervals, compute process-agnostic single-peptide physicochemical properties and calibrated synthesis/stability models (`topiary.properties`), and run MHC/epitope prediction. |
| [**Vaxrank**](https://github.com/openvax/vaxrank) | Enforce antigen admission and evidence policies, screen self-proteome and safety gates, select windows, apply chemistry-parameterized SPPS risk rules and exact Poisson-binomial portfolio delivery forecasting (`vaxrank.spps_manufacturability`), and assemble peptide/mRNA vaccines. |

## Separation of concerns across layers

- **Molecular origin (`AntigenOrigin`)** records source variants, fusion partners,
  transcript paths, and genomic junctions without requiring a DNA event when an
  RNA-supported fusion or splice product lacks an identified genomic cause.
- **Target overlap (`TargetableMask`)** records zero-based half-open amino-acid
  intervals (including zero-width clean junctions `(k, k)` and disjoint targets
  such as `[(10, 10), (35, 36)]`) and preserves source protein offsets and
  completeness (`complete`, `partial`, `unassessed`) through slicing. Overlap
  alone does not imply tumor specificity.
- **Admission evidence (`TumorSpecificityAttestation`)** records why each target
  was admitted or held out, keeping measured units (`supporting_reads`,
  `supporting_fragments`, including zero), embedded sample identity, and
  explicit policy rationales distinct across DNA predictions, RNA-supported
  paths, and supplied attestations.
- Identical emitted sequences may share scoring work while retaining every
  contributing origin and independent evidence record separately.

<a id="what-vaxrank-receives"></a>

## Available today and remaining work

- Direct VCF/BAM runs still consume `IsovarResult` coding paths alongside the
  unified `ProteinFragment` / `AntigenDataset` ingestion path for saved Isovar,
  fusion, CTA, and external inputs; export and prediction-path parity are
  tracked in [vaxrank#1192](https://github.com/openvax/vaxrank/issues/1192) and
  [vaxrank#1193](https://github.com/openvax/vaxrank/issues/1193).
- Fusion caller tables (Arriba, STAR-Fusion, generic) and Isovar fusion
  candidates share Topiary's `fragments_from_fusions` reader and Vaxrank's
  `FusionAdmissionPolicy` / `evaluate_antigen_admission` boundary.
- Opt-in DNA fallback selects a usable changed protein from Varcode outcomes
  with zero patient RNA support explicitly preserved.
- Automatic fusion discovery from RNA remains upstream work in
  [Isovar #305](https://github.com/openvax/isovar/issues/305).

## Other library guides

- [Varcode: hypotheses and coding consequences](https://openvax.github.io/varcode/library_roles/) ([varcode#953](https://github.com/openvax/varcode/issues/953)).
- [Isovar: RNA reconstruction and reconciliation](https://github.com/openvax/isovar/blob/master/docs/library-responsibilities.md) ([isovar#948](https://github.com/openvax/isovar/issues/948)).
- [Topiary: protein fragments and target intervals](https://github.com/openvax/topiary/blob/master/docs/fragments.md) ([topiary#808](https://github.com/openvax/topiary/issues/808)).
