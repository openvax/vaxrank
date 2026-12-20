# Sid test data

Vaxrank's Sid regression tests use **1,840 selected alignment records in 67
cohorts** from the public
[CC0 Sid dataset](https://registry.opendata.aws/sid-osteosarc/). The Sid recipe
stores no reads. The records come from **openvax-v3**, the OpenVax libraries' shared
Sid test data, published by osteosarc 0.15.17
([iskandr/osteosarc#121](https://github.com/iskandr/osteosarc/issues/121)). The
recipe pins the parent manifest digest. In the generated provenance, `member`
identifies the shared input and `path` identifies the local file. For example,
the member `vaxrank/osteosarc/shared-v1/00-ABCF2-chr7-151218156-f30f618fb76a0e49.bam`
becomes `osteosarc/vaxrank-retrieval-v1/vaxrank-00-ABCF2-chr7-151218156-f30f618fb76a0e49.bam`.

The reviewed recipe ships in the package, in `vaxrank/testdata/sid-recipe`:

* `selection.json.gz` lists every cohort's records by exact digest, in order
  and with multiplicity;
* `headers/` holds reviewed SAM headers for the original cohorts (no records);
* `fusion/` holds the two fusion inputs' RNA windows and reference hypotheses;
* `catalog.json` pins the native `osteosarc.File` and `Variant` identities from
  snapshot `e4224eeedc18b9a0e66d9e57afcb5f9d613ed76a775e58cd56d320937cd6cf6f`;
* `support/` holds the non-read inputs: small Ensembl reference subsets,
  documented biological expectations, cached NetMHCpan outputs and report
  expectations.

The selection is explicit:

* 49 native-coordinate retrieval cases cover the 44 original vaccine loci.
  Each retains one template, including its already-selected mate/alternative
  alignments. NTF3 retains a template carrying the compound AG>GT evidence.
* Five reconstruction/ranking cohorts and two context cohorts retain their
  reviewed records. Their counts, competing alignments, low-quality reads and
  ambiguity are part of the regressions, so these are not resampled.
* Nine [construct audit cohorts](SID_CONSTRUCT_AUDIT.md) supply 692 records
  across independent RNA sources. Their headers stay in the shared bundle.
* Two fusion cases retain seven original SAM records and their reviewed RNA
  windows/reference hypotheses.

These are selected test cohorts, **not coverage, VAF or expression estimates**.
Mates and supplementary records are explicitly listed; this does not claim all
mates or all alignments of every template in the original BAM were recovered.

Osteosarc supplies the Sid reads and variant identities; it does not supply
the independent Ensembl annotations or MHC prediction expectations.

## Canine WLOS_0001 example

The source distribution also includes a separate, 38 KB region-extracted
tumor RNA BAM and its index for one canine TP53 locus. The matched-normal
somatic call is transcribed from the published study; the DNA reads are not
included. [The example README](examples/wlos0001_tp53/README.md) documents
the source, checksums, pinned CanFam3.1/Ensembl 98 reference subsets, run
command, and limits of the random MHC test predictor. These files are not part
of the Sid recipe or the installed wheel.

## Fixtures Osteosarc does not supply

Osteosarc publishes the human Sid dataset, so four groups of fixtures stay in
this repository permanently rather than pending migration:

- `tests/data/b16.f10/` — mouse B16-F10 reads and VCFs. They drive the CLI and
  report smoke (`run-vaxrank-b16-test-data.sh`) and the mutant-protein-sequence
  tests. Osteosarc has no mouse content, so there is nothing to migrate to.
- `tests/data/epitope_fixtures/` — LENS and pVACseq epitope tables for the
  external-input, rescoring and report paths. Osteosarc publishes reads, not
  epitope tables.
- `tests/data/siha_hpv16/` — bounded SiHa-1 cervical carcinoma (`GSM4785628` /
  `SRR12650977`) HPV16 E7 viral RNA reads, SAM header, and HPV16 GDC reference
  copied verbatim from `openvax/isovar` for viral antigen provenance, admission,
  and partial-coding regressions (`tests/test_siha_hpv16.py`, `#656`).
- `tests/data/hcc1395_colo829_original/` — bounded matched-normal human cancer
  reference-line fixtures copied from `openvax/isovar` for HCC1395/BL (SEQC2 +
  `PRJNA934933` ONT cDNA `SRR23456710` & ONT direct RNA `SRR23456709`) and
  COLO829/BL (SMaHT + CCLE paired RNA `SRR8615617`), driving end-to-end somatic
  RNA translation and no-RNA-support boundary tests (`tests/test_hcc1395_colo829.py`,
  `#658`).

All four groups are pinned by sha256 in `tests/data/manifest.json` and verified by
`tests/test_data_manifest.py`, which also fails on a fixture nobody pinned. That
check is the substitute for osteosarc's provenance, not an equivalent of it:
these files carry digests, not a recorded upstream source. Regenerate the
digests with `python tests/test_data_manifest.py` when changing a fixture is the
point of the commit.

## Use

```python
import json
from vaxrank.testdata import RETRIEVAL_DIRECTORY
from vaxrank.testdata.sid import sid_test_data, sid_reads, sid_variants

root = sid_test_data()  # builds the test files once per process
cases = json.loads((root / RETRIEVAL_DIRECTORY / "manifest.json").read_text())["cases"]
subset = sid_reads(RETRIEVAL_DIRECTORY + "/" + cases[0]["bam"])
variants = sid_variants(["MAP2-chr2-209694768"])
```

`sid_test_data()` builds the files into a temporary process directory. It
reads 67 members from openvax-v3 with `osteosarc.bundle_file`. The 58 original
cohorts use the recipe's header and order to reproduce the files shipped
through 3.25. The nine additional cohorts use the complete shared members
and their indexes. A `bundle` header in the recipe selects this mode. The build
checks record digests, order and multiplicity before copying these files.

The first build downloads and verifies openvax-v3 (28 MB) into the osteosarc
cache (`OSTEOSARC_CACHE`, else the shared OpenVax cache) and exports the
members there; later builds reuse them offline. `provenance.json` in the built directory records the recipe hashes,
the openvax-v3 manifest checksum, each cohort's source identity and the
osteosarc version.

`vaxrank data test-data` exports the 49 retrieval cases (`python -m
vaxrank.testdata.download` is equivalent):

```bash
vaxrank data test-data --output /tmp/sid-retrieval-tests --offline
vaxrank data test-data --output /tmp/sid-retrieval-tests --verify-only
```

New exports identify themselves as `vaxrank-retrieval-v1`. The 49 case IDs
are unchanged. Each BAM and index has a `vaxrank-` prefix and retains its
original bytes. Use the manifest to find files. The Python function
`sid_reads` also accepts original recipe paths under `osteosarc/shared-v1/`.
Existing `minimal-vaccine-rna-v2` exports are verified in place against the
previous manifest rebuilt from the shared panel. They are never renamed or
overwritten. Explicit custom `--manifest`
downloads retain the generic shared OpenVax cache API for existing callers.
They do not participate in the Sid tests.

Every run prints one JSON object and exits non-zero only on failure, so a
caller reads a status rather than parsing prose:

```json
{
  "action": "export",
  "assets": 98,
  "cached_paths": null,
  "data_version": "vaxrank-retrieval-v1",
  "dataset": "osteosarc",
  "error": null,
  "files": {"vaxrank-00-ABCF2-chr7-151218156-f30f618fb76a0e49.bam": {"status": "available", "verified": true}},
  "output": "/tmp/sid-retrieval-tests",
  "status": "available"
}
```

`status` is `available` only when every asset's digest and size were checked
and matched. Otherwise it names the problem — `corrupt`, `missing`,
`inaccessible`, `unexpected_contents`, `manifest_mismatch`, `symlink`,
`not_a_directory`, or `unavailable` when the manifest itself could not be
read — and `error` carries the prose. Without `--output`, `status` is `cached`
and `cached_paths` gives each asset's location in the shared cache.
`--progress`, `--timeout` and `--max-retries` apply to custom manifests, whose
assets are the only ones this command downloads.

Environment cache paths are trimmed and `~` is expanded; blank variables are
skipped. This matches Osteosarc. Resolving a root alone creates no directories.

The cache root is `--cache-root`, else `OSTEOSARC_CACHE`, else
`OPENVAX_DATA_CACHE`, else the platform cache directory — the order osteosarc
itself resolves, so the bundled reads and any custom assets in one invocation
always come from the same root.

From Python:

```python
from vaxrank.testdata.download import (
    download_test_data, inspect_dataset, verify_dataset)

report = inspect_dataset("/tmp/sid-retrieval-tests")  # never raises
if report["status"] != "available":
    print(report["detail"], report["files"])

verify_dataset("/tmp/sid-retrieval-tests")  # raises on the first problem
download_test_data("/tmp/sid-retrieval-tests", offline=True)
```

`inspect_dataset` answers "what is wrong with this dataset", `verify_dataset`
answers "is it usable". Both check structure that datacache cannot express:
`inspect_files` follows symlinks and inspects only the inventory it is handed,
so it would accept a symlinked asset and never notice an extra file.

## Test cache environments

Before each test, an autouse fixture clears `OSTEOSARC_CACHE` and
`OPENVAX_DATA_CACHE`. Cache precedence tests set the variables they need with
`monkeypatch.setenv`; those changes are restored after the test. This keeps a
developer's shell and CI's configured shared-read cache from changing unit-test
behavior.

Tests that reopen the real openvax-v3 cache, including installed-package tests,
opt in with `@pytest.mark.shared_read_cache`. They inherit the caller's cache
settings. Sid fixture materialization during collection also uses that cache;
tests that only read the resulting temporary files need no opt-in. An autouse
fixture that sets its own shared-read cache should depend on
`isolate_shared_read_cache` so its explicit settings run after isolation.

To exercise the suite with CI-style shared-read cache settings:

```bash
OSTEOSARC_CACHE="$PWD/.ci-cache/osteosarc" \
OPENVAX_DATA_CACHE="$PWD/.ci-cache/fallback" ./test.sh
```

The first run may fetch openvax-v3 into the configured cache. Ensembl data and
reference-peptide caches (`PYENSEMBL_CACHE_DIR` and `VAXRANK_REF_PEPTIDES_DIR`)
remain separate integration inputs, as in CI. Tests of their routing must set
or clear the relevant variable explicitly.

## Selection cache

The five selection cohorts have separate offline NetMHCpan 4.2c predictions.
The package stores a compressed table and materializes `netmhcpan42.tsv`.
The manifest records the shared panel and snapshot, reconstruction inputs,
model assets, tool versions and output digest. The 3.139.5 rebuild retained
all 6,140 scores, affinity values and percentile ranks. Presentation scores
live in `score`. The new table leaves `value` empty for those rows.

The regression suite checks the shared members offline with
`osteosarc.check_fixtures` and replays the selection cache without a live
predictor. The archived construct audit has its own independent evidence.

## Changing the recipe

The allowlist stores alignment digests, order and multiplicity, not read bases.
Native BAM digests include float-tag bits lost by SAM text formatting.
Historical SAM/fusion inputs use their original text representation. A cohort
can only use records that openvax-v3 holds; adding records means adding them
to the shared test data in osteosarc first.

To update the source catalogue deliberately, first review/update the recipe and
create the named osteosarc metadata snapshot, then run:

```bash
python examples/osteosarc_test_data/pin_catalog.py --cache /path/to/snapshot-cache
```

The published-allele baseline is explicit (`corrections=False`). In particular,
MAP2's old deletion remains the historical selection baseline; the separate
corrected-complex-allele regression runs against the same selected original
reads.

After a change, run `./lint.sh` and `./test.sh`. The tests check every
selected record, native mitochondrial/GRCh37 retrieval, reconstruction and
ranking, and the actual wheel/sdist payload.
