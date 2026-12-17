# Installation

What to install besides the package itself: reference annotation, the PDF
backends and compatible companion releases. Read this before a first real run.

```sh
pip install vaxrank
```

Vaxrank requires Python 3.11 or newer.

Hitlist is included in the ordinary installation. Its evidence datasets are
installed separately. CTA expression inputs automatically use a current local
MS index when available; missing data leave the evidence unknown and never
trigger a download. See [Hitlist evidence](design/expression-cta-inputs.md#hitlist-evidence)
for data setup, explicit bundles and saved-run replay.

## Common CTA evidence

The ordinary installation includes [OncoRef](https://github.com/pirl-unc/oncoref),
[ORFdata](https://github.com/pirl-unc/orfdata), and
[Topiary](https://github.com/openvax/topiary) with no optional extra required.
Resolve upgrades across the OpenVax stack together and verify compatibility:

```sh
pip install --upgrade vaxrank topiary oncoref orfdata hitlist
pip check
```

Do not bypass dependency bounds with `--no-deps`. The
[common RNA restriction policy](antigen-inputs.md#common-rna-restriction-policy-experimental)
remains opt-in: supply `restriction_policy`, its RNA evidence, and the complete
host reference. Installing a newer reference package does not admit a target,
change historical CTA defaults, or reinterpret saved decisions. OncoRef's
[TCR-T evidence](https://pirl-unc.github.io/oncoref/cta-release-1.24.0/)
retains its peptide, HLA, and product limits; it is not an automatic admission
override for vaccine windows.

## Reference annotation

Vaxrank uses [PyEnsembl](https://github.com/openvax/pyensembl) for reference
genome annotation. Install an Ensembl release matching the reference genome your
variants were called against:

```sh
# GRCh38
pyensembl install --release 113 --species human
# GRCh37 (legacy)
pyensembl install --release 75 --species human
```

## PDF reports

PDF generation uses [WeasyPrint](https://doc.courtbouillon.org/weasyprint/stable/first_steps.html)
by default. WeasyPrint is installed with Vaxrank and needs system libraries
such as Pango and Cairo:

```sh
# macOS
brew install pango
# Debian / Ubuntu
sudo apt-get install -y libpango-1.0-0 libpangocairo-1.0-0 libgdk-pixbuf2.0-0
```

On Apple Silicon, WeasyPrint loads Pango through dyld, which does not search
Homebrew's `/opt/homebrew/lib` by default. Add this to your shell profile:

```sh
export DYLD_FALLBACK_LIBRARY_PATH="/opt/homebrew/lib:$DYLD_FALLBACK_LIBRARY_PATH"
```

The legacy [wkhtmltopdf](https://wkhtmltopdf.org/downloads.html) backend remains
available via `--pdf-backend=pdfkit` if `wkhtmltopdf` is installed on `PATH`.

Intel macOS already includes Homebrew's `/usr/local/lib` in dyld's default
fallback path.

## Isovar version window

RNA reconstruction requires a compatible [Isovar](https://github.com/openvax/isovar)
release; see [Isovar support compatibility](isovar-support.md) for the tested
range and the measurements Vaxrank retains from it.

## Next step

Verify the installation with the [Quick start](index.md#quick-start) B16 smoke
test, then pick your [input workflow](input-workflows.md) and
[MHC binding predictor](mhc-predictors.md).
