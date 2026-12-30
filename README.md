[![Tests](https://github.com/openvax/vaxrank/actions/workflows/tests.yml/badge.svg)](https://github.com/openvax/vaxrank/actions/workflows/tests.yml)
[![Coverage Status](https://coveralls.io/repos/github/openvax/vaxrank/badge.svg?branch=main)](https://coveralls.io/repos/github/openvax/vaxrank?branch=main)
[![Docs](https://github.com/openvax/vaxrank/actions/workflows/docs.yml/badge.svg)](https://openvax.github.io/vaxrank/)
[![PyPI](https://img.shields.io/pypi/v/vaxrank.svg?maxAge=1000)](https://pypi.org/project/vaxrank/)

# Vaxrank

Vaxrank selects mutated protein fragments for personalized therapeutic cancer
vaccines. It is the antigen ranking and vaccine design layer of the
[OpenVax](https://www.openvax.org/) stack:
[Varcode](https://github.com/openvax/varcode) annotates somatic variants,
[Isovar](https://github.com/openvax/isovar) assembles mutant protein sequence
from tumor RNA, and [Topiary](https://github.com/openvax/topiary) with
[MHCtools](https://github.com/openvax/mhctools) predicts and ranks MHC ligands.

Given somatic variants, tumor RNA-seq alignments, and MHC alleles, or
previously scored candidate epitopes, Vaxrank writes ranked antigen windows,
peptide or mRNA construct files, and reports for reviewing the evidence behind
each design. Unified mutation, cancer-testis antigen (CTA), and viral workflows
and expanded peptide/mRNA designs are experimental.

## Install

Requires Python 3.11 or newer. Install Vaxrank and an
[Ensembl](https://www.ensembl.org/) reference matching the genome your variants
were called against:

```sh
pip install vaxrank
pyensembl install --release 113 --species human
```

PDF reports use [WeasyPrint](https://doc.courtbouillon.org/weasyprint/stable/first_steps.html)
by default (requiring Pango and Cairo system libraries, or legacy wkhtmltopdf
via `--pdf-backend=pdfkit`). See
[Installation](https://openvax.github.io/vaxrank/installation/) for system
dependencies, Apple Silicon library paths, and companion package versions.

## Quick start

### 1. Choose an input workflow

| Starting from | Entry point | Guide |
|---|---|---|
| Somatic VCF + tumor RNA-seq BAM | `--vcf`, `--bam`, `--mhc-predictor`, `--mhc-alleles` | [Input workflows](https://openvax.github.io/vaxrank/input-workflows/) |
| Scored report (LENS, pVACseq, Topiary, Exacto, or saved Vaxrank evidence) | `--external-input FILE` | [Input workflows](https://openvax.github.io/vaxrank/input-workflows/) |
| RNA fusion calls (Arriba, STAR-Fusion, generic TSV, or Isovar JSON) | `--fusions FILE` | [Unified antigen workflow](https://openvax.github.io/vaxrank/unified-antigen-workflow/) |
| Resolved antigens or CTA expression tables (experimental) | `--input-antigens` or `--gene-expression` | [Antigen inputs](https://openvax.github.io/vaxrank/antigen-inputs/) |

### 2. Generate a first vaccine report

Choose `--vaccine-type` (`peptide`, `mrna`, or both). This smoke example uses
the mouse B16 melanoma files in a repository checkout and the `random` test
predictor. It exercises the end-to-end pipeline; its scores are random numbers,
not biological predictions.

```sh
vaxrank \
    --vaccine-type peptide \
    --download-reference-genome-data \
    --vcf tests/data/b16.f10/b16.vcf \
    --bam tests/data/b16.f10/b16.combined.bam \
    --mhc-predictor random \
    --mhc-alleles 'H2-Kb,H2-Db' \
    --output-ascii-report vaccine-peptides.txt
```

### 3. Read the report and emit construct files

The text report opens with input counts and what survived each stage:

```
Vaccine Design Report
Vaccine type: peptide
MHC alleles: H2-K*b H2-D*b
...
Parsed variants loaded: 5
Variants with annotation results: 5
Coding-effect variants: 4
Coding-effect variants with an RNA-derived protein: 2
```

Below the summary, the report lists the selection policy, ranked antigen
windows with their scored epitopes, per-source outcomes, and provenance. Add
`--output-pdf-report vaccine-peptides.pdf` for a PDF report, or `--output-dir
vaccine_out/` to write peptide and/or mRNA construct FASTAs, manifests,
`ranked_candidates.csv`, and replayable `candidate_predictions.parquet`. See
[Vaccine designs](https://openvax.github.io/vaxrank/vaccine-designs/) and
[Analysis outputs](https://openvax.github.io/vaxrank/outputs/) for file formats
and ranking interpretation.

For a real VCF + RNA run, replace the test inputs with your somatic `--vcf`,
tumor RNA-seq `--bam`, a biological `--mhc-predictor` such as NetMHCpan or
MHCflurry ([available predictors](https://openvax.github.io/vaxrank/mhc-predictors/)),
and quoted patient `--mhc-alleles` (for example `'HLA-A*02:01,HLA-B*07:02'`;
quotes prevent shells from expanding `*`). For an offline canine DNA/RNA
replay, see the
[WLOS_0001 TP53 example](https://github.com/openvax/vaxrank/tree/main/examples/wlos0001_tp53).

## Command line

`vaxrank` runs a design directly from flags (`vaxrank --vcf ... --bam ...`,
`vaxrank --external-input ...`, `vaxrank --fusions ...`; `vaxrank run FLAGS` is
equivalent). Run `vaxrank --help` for a one-screen summary, `vaxrank help
TOPIC` for one option group (`variants`, `isovar`, `imports`, `cta`, `predict`,
`design`, `peptide`, `mrna`, `annotation`, `output`, `config`, `advanced`,
`replay`), `vaxrank help all` for every flag, and `vaxrank --version` for the
installed release.

Additional subcommands cover post-design analysis and local data:
`vaxrank audit` (construct cleavage, half-life, and opt-in safety inventories),
`vaxrank compare` (diff rankings and constructs across runs),
`vaxrank mhc-status` (cross-species MHC allele loss and expression masking),
`vaxrank policies` (bundled selection policies), `vaxrank config` (default YAML),
`vaxrank replay` (re-emit a saved run), and `vaxrank data` (local caches and
Sid test data).

Shell tab completion uses `argcomplete`:

```sh
eval "$(register-python-argcomplete vaxrank)"
```

Or run `activate-global-python-argcomplete` once to enable completion across
OpenVax tools.

## Documentation

Full documentation: <https://openvax.github.io/vaxrank/>.

- [Installation](https://openvax.github.io/vaxrank/installation/) and
  [Input workflows](https://openvax.github.io/vaxrank/input-workflows/):
  reference genomes, PDF backends, manifests, and LENS/pVACseq/Topiary imports.
- [Vaccine designs](https://openvax.github.io/vaxrank/vaccine-designs/) and
  [Analysis outputs](https://openvax.github.io/vaxrank/outputs/):
  peptide pools, mRNA CDS and junction optimization, reports, tumor-board
  reports, `vaxrank compare`, and `vaxrank audit`.
- [Configuration](https://openvax.github.io/vaxrank/configuration/) and
  [MHC binding predictors](https://openvax.github.io/vaxrank/mhc-predictors/):
  YAML config, Topiary scoring DSL, MHC allele-status masking, and predictors.
- [How Vaxrank works](https://openvax.github.io/vaxrank/how-it-works/) and
  [Selection policies](https://openvax.github.io/vaxrank/selection-policies/):
  pipeline stages, data model, named policies, and MS/Hitlist evidence.
- [Technical Report](https://openvax.github.io/vaxrank/technical-report/)
  ([PDF](https://github.com/openvax/vaxrank/blob/main/docs/assets/technical-report/vaxrank-technical-report.pdf))
  and [Preprint Snapshot (v3.112.0)](https://github.com/openvax/vaxrank/blob/main/preprint/vaxrank-preprint-main.pdf)
  ([Supplement](https://github.com/openvax/vaxrank/blob/main/preprint/vaxrank-preprint-supplement.pdf)):
  architecture, multi-species benchmarks, and construct engineering results.

## Development

```sh
./develop.sh
./lint.sh
./test.sh
```

Run tests through `./test.sh` rather than bare `pytest`. Every pull request
bumps `vaxrank/version.py`. See
[Development](https://openvax.github.io/vaxrank/development/) and
[Documentation style](https://openvax.github.io/vaxrank/documentation-style/)
for test data, docs checks, and releases.

<a id="clinical-use"></a>

## Clinical studies

The OpenVax pipeline has used Vaxrank in these Mount Sinai trials:

- [PGV001 / NCT02721043](https://clinicaltrials.gov/study/NCT02721043): personalized vaccines for solid and hematologic malignancies.
- [NCT03359239](https://clinicaltrials.gov/study/NCT03359239): PGV001 with atezolizumab in urothelial cancer.
- [NCT03223103](https://clinicaltrials.gov/study/NCT03223103): PGV001 with tumor treating fields and temozolomide in glioblastoma.

<a id="papers--citations"></a>

## Citation

Vaxrank algorithm:

> Rubinsteyn, A., Hodes, I., Kodysh, J. & Hammerbacher, J.
> [Vaxrank: A Computational Tool For Designing Personalized Cancer Vaccines.](https://doi.org/10.1101/142919)
> *bioRxiv* (2017).

OpenVax pipeline (methods):

> Kodysh, J. & Rubinsteyn, A.
> [OpenVax: An Open-Source Computational Pipeline for Cancer Neoantigen Prediction.](https://link.springer.com/protocol/10.1007/978-1-0716-0327-7_10)
> *Methods Mol. Biol.* 2120, 147–160 (2020).

PGV001 clinical results:

> Saxena, Marron, Kodysh, et al.
> [PGV001, a Multi-Peptide Personalized Neoantigen Vaccine Platform: Phase I Study in Patients with Solid and Hematologic Malignancies in the Adjuvant Setting.](https://pubmed.ncbi.nlm.nih.gov/40094414/)
> *Cancer Discovery* 15(5), 930–947 (2025).

> Saxena, Anker, Kodysh, et al.
> [Atezolizumab plus personalized neoantigen vaccination in urothelial cancer: a phase 1 trial.](https://pubmed.ncbi.nlm.nih.gov/40346292/)
> *Nature Cancer* 6(6), 988–999 (2025).

BibTeX for the Vaxrank paper:

    @article {Rubinsteyn142919,
        author = {Rubinsteyn, Alex and Hodes, Isaac and Kodysh, Julia and Hammerbacher, Jeffrey},
        title = {Vaxrank: A Computational Tool For Designing Personalized Cancer Vaccines},
        year = {2017},
        doi = {10.1101/142919},
        publisher = {Cold Spring Harbor Laboratory},
        URL = {https://www.biorxiv.org/content/early/2017/05/27/142919},
        journal = {bioRxiv}
    }

## License

Apache 2.0. Contributions are welcome; see
[CONTRIBUTING.md](https://github.com/openvax/vaxrank/blob/main/CONTRIBUTING.md)
and the
[code of conduct](https://github.com/openvax/vaxrank/blob/main/code-of-conduct.md).
