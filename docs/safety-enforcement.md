# Vaccine Safety Screening & Self-Epitope Avoidance

Vaxrank makes conservative, evidence-grounded self-epitope avoidance the
default safety mode (`vaccine_peptides.safety.mode: "avoid"`), alongside
opt-in counterfactual auditing (`"audit"`) and strict predicted near-self
enforcement (`"enforce"`) ([openvax/vaxrank#311](https://github.com/openvax/vaxrank/issues/311)).

## Operating modes

| Mode | Evidence source | Effect on vaccine selection | Missing local Hitlist / unavoidable hit |
| :--- | :--- | :--- | :--- |
| `"avoid"` *(default)* | [OncoRef](https://github.com/pirl-unc/oncoref) essential tissues & highly expressed genes + [Hitlist](https://github.com/pirl-unc/hitlist) MS-validated MHC ligands | Shifts then trims candidate windows to avoid encoding validated self epitopes while preserving target neoepitopes; scans final constructs | Clean no-op when local Hitlist is absent or species is non-human; retains best-effort window with advisory warning (`retained_with_warning`), never drops candidates or aborts |
| `"off"` | None | None | Not evaluated |
| `"audit"` | Exact self-proteome + OncoRef HPA IHC vital-organ predicted near-self index | None (byte-identical downstream selection to `"off"`); writes HTML, CSV, and JSON reports | Recorded in reports; does not abort run |
| `"enforce"` | Exact self-proteome + OncoRef HPA IHC vital-organ predicted near-self index | Replaces unsafe windows via shift-then-trim; excludes unrepairable candidates; writes HTML, CSV, and JSON reports | Fails closed with `SafetyEnforcementError` |

## Default `"avoid"` mode: OncoRef essential tissues + Hitlist validated MHC ligands

Instead of predicting speculative near-self cross-reactivity across tens of
thousands of normal protein isoforms, default `"avoid"` mode acts only on
direct experimental evidence:

1. **Essential tissues and highly expressed genes from OncoRef**
   (`vaxrank.resolve_essential_tissues_from_oncoref`,
   `vaxrank.resolve_highly_expressed_essential_genes`):
   Selects adult human tissues classified in the `vital` tier of
   `oncoref.tissue_tiers` (22 Human Protein Atlas consensus RNA tissues covering
   heart muscle, brain regions, spinal cord, retina, liver, lung, pancreas,
   kidney, bone marrow, adrenal gland, pituitary gland, small intestine,
   duodenum, skeletal muscle, and smooth muscle; or a caller-chosen subset via
   `tissue_groups`). Keeps every gene reaching at least `min_essential_ntpm`
   (default `50.0` nTPM; **7,073** of 20,162 HPA v25.1 consensus RNA genes, 35.1%) in
   `oncoref.hpa.hpa_rna_consensus`. **No CTA exemption is applied**: canonical
   screened CTAs are already absent from the default `vital >= 50 nTPM` set by
   expression alone (`0 / 371` screened CTAs reach `10 nTPM` in vital tissues;
   `PRAME` peaks at `3.6` nTPM), and even if a peptide occurs inside a CTA
   antigen it is treated as unsafe whenever it maps to a gene expressed in a
   safety-list tissue (see also [pirl-unc/oncoref#978](https://github.com/pirl-unc/oncoref/issues/978)).
2. **Validated MHC ligands from Hitlist**
   (`vaxrank.query_validated_essential_self_ligands`):
   Reads the local installed [Hitlist](https://github.com/pirl-unc/hitlist)
   immunopeptidomics corpus read-only (auto-discovering the newest Hitlist v2
   release under `HITLIST_DATA_DIR/releases/` or a local v1 bundle, or using
   `--safety-hitlist-release`; never downloads or rebuilds). Using candidate
   k-mer pushdown (8–15-mers across the candidate antigen sequences), it retains
   positive, non-contaminant human MHC mass-spectrometry ligands mapped to those
   highly expressed essential-tissue genes and compatible with the patient's
   MHC alleles (normalized via [MHCgnomes](https://github.com/pirl-unc/mhcgnomes)).
3. **Conservative window avoidance**
   (`vaxrank.avoid_validated_essential_self_in_window`):
   For any candidate whose baseline window encodes one or more of those
   validated self epitopes (typically in wild-type flanks), Vaxrank searches
   alternative windows on the full parent antigen sequence without running extra
   MHC predictions:
   - Fixed-length shifts are preferred over shorter trimmed windows (down to
     `min_repaired_length_aa`, default `15`).
   - Target neoepitope content is preserved (preferring at least
     `min_target_score_fraction`, default `0.95`, of baseline safe target score;
     peptides that are themselves validated safety-list self ligands receive no
     safe target score credit, so CTA or mutation windows shift cleanly off
     them while retaining remaining safe target epitopes).
   - Windows encoding zero validated essential-tissue self ligands are chosen
     first; if every valid window still encodes one, the window minimizing the
     count is chosen, or the baseline window is retained with
     `action="retained_with_warning"`. Candidates are never dropped.
   - Final assembled peptide SLPs and translated mRNA ORFs are also scanned
     (`vaxrank.scan_constructs_for_validated_essential_self_ligands`) for
     validated essential-tissue self epitopes, including construct boundaries.
   - When `--output-dir` is set, `safety-exclusions.html`,
     `safety-exclusions.csv`, and `safety-audit.json` are written automatically
     whenever any window is shifted, trimmed, or flagged (or whenever explicit
     `--output-safety-*` paths are requested).

## Opt-in strict screening (`"audit"` and `"enforce"`)

For teams that also want predicted near-self screening (Hamming distance and
BLOSUM62 conservative substitutions) against OncoRef HPA immunohistochemistry
vital-organ proteins, pass `--safety-mode audit` (counterfactual report only) or
`--safety-mode enforce` (hard repair, exclusion of unrepairable candidates, and
fail-closed final-construct rescanning):

1. **Targeted vital-organ risk-ligand index** (`vaxrank.build_targeted_risk_ligand_index`):
   Resolves OncoRef HPA IHC `High`/`Medium` (`Approved`/`Enhanced`/`Supported`)
   proteins, runs a Parakeet-accelerated [Topiary](https://github.com/openvax/topiary)
   `SelfProteome` Hamming pre-filter, and scores only merged `±15 aa` native
   flank slices with the patient's active MHC predictor.
2. **Complete-window near-self gate** (`vaxrank.evaluate_window_safety`):
   Screens threshold-meeting ligands (`pMHC_affinity <= 1.0%` or
   `pMHC_presentation <= 1.0%` under `model_combination: union`) for exact-self
   flanks/junctions and vital-organ near-self matches (Hamming `< min_distance`
   default `2`, or `< conservative_min_distance` default `3` with a conservative
   substitution `BLOSUM62 >= 2`).
3. **Deterministic shift-then-trim repair & post-assembly rescanning**
   (`vaxrank.repair_antigen_window`, `vaxrank.rescan_final_constructs`):
   Batch-rescans all shift/trim windows and final peptide/mRNA constructs;
   raises `SafetyEnforcementError` in `"enforce"` mode if any final construct
   is unsafe or unassessed.

## Configuration (CLI, YAML, and Python)

All safety parameters share identical semantics across CLI flags, YAML config,
and the Python API. Inspect every safety CLI flag with `vaxrank help safety`.

### CLI quick start

```sh
# Default conservative safety (mode="avoid"): uses local Hitlist + OncoRef if installed
vaxrank \
  --vcf somatic.vcf --bam tumor.bam \
  --mhc-predictor netmhcpan --mhc-alleles 'HLA-A*02:01,HLA-B*08:01' \
  --output-dir vaccine_out/

# Customize essential-tissue threshold or point to an explicit local Hitlist v2 release
vaxrank \
  --vcf somatic.vcf --bam tumor.bam \
  --mhc-predictor netmhcpan --mhc-alleles 'HLA-A*02:01,HLA-B*08:01' \
  --safety-mode avoid \
  --safety-min-essential-ntpm 100.0 \
  --safety-hitlist-release ~/.hitlist/releases/v20 \
  --output-dir vaccine_out/

# Disable safety screening completely
vaxrank ... --safety-mode off --output-dir vaccine_out/

# Opt-in counterfactual audit or strict predicted near-self enforcement
vaxrank ... --safety-mode audit --output-dir vaccine_out/
vaxrank ... --safety-mode enforce --output-dir vaccine_out/
```

### YAML configuration

Put safety settings under `vaccine_peptides.safety:` (note that `"off"` should
be quoted in YAML 1.1 files, though Vaxrank also normalizes unquoted
`mode: off`):

```yaml
vaccine_peptides:
  safety:
    mode: "avoid"                      # "avoid" (default) | "off" | "audit" | "enforce"
    essential_tissue_tiers: [vital]    # OncoRef tissue_tiers for avoid mode
    min_essential_ntpm: 50.0           # HPA consensus RNA cutoff (nTPM)
    min_ms_observations: 1             # Minimum Hitlist MS observations per peptide
    match_patient_alleles: true        # Restrict to patient-compatible MHC alleles
    min_target_score_fraction: 0.95    # Preferred target-score retention during shifts/trims
    hitlist_release_path: null         # Optional explicit local Hitlist release/bundle dir
    allow_shift: true
    allow_trim: true
    max_shift_aa: null
    min_repaired_length_aa: 15
    preserve_required_safe_targets: true
    rescan_final_construct: true
    cta_set: screened                  # screened | unfiltered
    additional_cta_gene_ids: []
    force_negative_gene_ids: []
    tissue_groups: null                # null = vital tier (avoid) or all HPA safety groups (audit/enforce)
    additional_tissues: []
    excluded_tissues: []
    # Predicted near-self parameters (used in audit / enforce modes):
    binding_percentile_max: 1.0
    presentation_percentile_max: 1.0
    model_combination: union           # union (any) | intersection (all)
    min_distance: 2
    conservative_min_distance: 3
    conservative_blosum62_min_score: 2
    additional_conservative_pairs: []
    ihc_levels: [High, Medium]
    ihc_reliabilities: [Approved, Enhanced, Supported]
```

### Python API

```python
from vaxrank import (
    SafetyPolicyConfig,
    avoid_validated_essential_self_in_window,
    query_validated_essential_self_ligands,
    resolve_highly_expressed_essential_genes,
)

essential_genes = resolve_highly_expressed_essential_genes(min_ntpm=50.0)
self_index = query_validated_essential_self_ligands(
    candidate_kmers,
    essential_genes,
    patient_alleles=("HLA-A*02:01", "HLA-B*08:01"),
)
outcome = avoid_validated_essential_self_in_window(
    antigen,
    baseline_start=0,
    baseline_end=25,
    self_index=self_index,
    policy=SafetyPolicyConfig(mode="avoid"),
    epitopes=parent_epitopes,
)
```

## Reports & documented assumptions

Safety reports are kept separate from the main vaccine selection tables:

- **`safety-exclusions.html`**: Summary cards (`kept`, `shifted`, `trimmed`,
  `retained_with_warning`, `excluded`), baseline-vs-final window sequence and
  score diff table, final-construct scan findings, counts by reason, tissue
  group, allele, and source, and documented biological assumptions.
- **`safety-exclusions.csv`**: Machine-readable per-candidate table with
  baseline and final coordinates, sequences, target scores, preserved safe
  targets, removed unsafe ligands, risk genes, and tissue groups.
- **`safety-audit.json`**: Complete structured JSON serialization including
  policy parameters, OncoRef/Hitlist provenance digests, evaluated repair
  alternatives, final construct scans, and `assumptions`.

Automated safety screening reduces predictable off-target risk but does not
replace tumor-board review or experimental cross-reactivity testing: absence of
a peptide from mass-spectrometry immunopeptidomics databases is not proof of
absent presentation in normal tissues, RNA abundance is an indirect proxy for
antigen presentation, and exact-sequence screening does not rule out TCR
cross-reactivity.
