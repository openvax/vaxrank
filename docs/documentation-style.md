# Documentation style

Write for someone who wants to design a vaccine candidate set, choose an input
workflow, or interpret a report. Start with the task, show the smallest useful
example, and explain what the output means. Put complete lists of options,
schema fields, and policy metadata on linked reference pages.

These conventions adapt the
[MHCtools documentation style](https://openvax.github.io/mhctools/dev/documentation-style/)
and follow the organization of the
[scikit-learn getting started guide](https://scikit-learn.org/stable/getting_started.html),
the [pandas tutorials](https://pandas.pydata.org/docs/getting_started/intro_tutorials/index.html),
and [MHCflurry's documentation](https://openvax.github.io/mhcflurry/).

## Structure

- The entry page (`README.md`, rendered as `docs/index.md` via
  `scripts/prepare_docs.py`) states what Vaxrank does, shows installation and
  one complete first-run path (choose a workflow, run a report, understand the
  ranking and output files), and links to the main guides.
- Getting started pages take a reader from installation to a first real run
  and explain how to choose an input workflow.
- Task guides explain vaccine designs, analysis outputs, configuration,
  predictors, and selection policies, including their limits.
- Reference and experimental pages hold complete option tables, schema fields,
  and policy inventories.
- The [Technical Report](technical-report.md) evolves with the codebase and
  carries the package version and date; published snapshots under `preprint/`
  remain frozen point-in-time artifacts.

Use descriptive headings such as "Choose an input workflow" or "Read the
report". Avoid repeating the sidebar or table of contents in the page body;
a short list of related pages is useful when it explains where to go next.

## Prose

Use ordinary paragraphs for explanations, numbered lists for ordered steps,
and bullets for parallel choices. Use compact tables when readers need to
compare short entries. Move long explanations below a table rather than
packing paragraphs into cells.

Describe behavior directly. Remove introductions that repeat the heading,
promotional claims, and internal implementation commentary unless it affects
how a reader runs Vaxrank or interprets its output.

Keep scientific qualifications close to the claim they constrain. Preserve
units, input restrictions, species and reference-genome scope, assay context,
and source links when shortening a page. Distinguish predicted scores or
heuristics from experimental presentation, immunogenicity, or clinical safety.

## Inline code

Reserve inline code for literal syntax a reader can type or look up:

| Use inline code | Use ordinary text |
|---|---|
| Commands and flags: `vaxrank audit`, `--output-dir`, `--vaccine-type` | Library and tool names: Varcode, Isovar, Topiary, MHCtools, NetMHCpan, MHCflurry |
| YAML keys and config paths: `epitopes.score_expr`, `mrna.cds_optimization` | Concepts: binding affinity, presentation, antigen window, junction burden |
| Python symbols and fields: `VaccineAntigen`, `source_rank`, `window_rank` | Units: nM, aa, nt, TPM, hours |
| Literal values and file names: `peptide`, `mrna`, `manifest.json` | Descriptions of those values and navigation links |

A Python class belongs in inline code when discussing the API itself (for
example, "`VaccineAntigen` carries sequence, targetable intervals, and
provenance"). When referring to an upstream tool or model in prose, use its
ordinary name ("NetMHCpan 4.2", not `NetMHCpan42`, unless the class or CLI
token is the subject).

Link sibling libraries and upstream models on first use in a section and in
comparison tables, keeping the link text in ordinary prose (for example,
[MHCflurry](mhc-predictors.md)).

Do not combine bold and code styling just to emphasize a flag or field name.
Explain it in a sentence or give it a row in a reference table.

## Examples and presentation

Prefer complete, copyable commands or Python snippets with explicit inputs.
When a smoke example uses the `random` predictor or a subset reference, state
that restriction right beside the command so scores are never mistaken for
biological predictions.

Keep prose within the site's typography and line length (`docs/stylesheets/docs.css`)
and let wide reference tables scroll horizontally. Use callouts only when a
reader needs a distinct warning to run an example or interpret an output
correctly.

## Checks

Before submitting documentation changes, run:

```sh
python scripts/prepare_docs.py
mkdocs build --strict
./lint.sh
./test.sh
```

`scripts/prepare_docs.py` regenerates `docs/index.md` from `README.md` and
verifies that every `https://openvax.github.io/vaxrank/...` link resolves to
a local page. Review the rendered first-run and reference pages in a browser
at both desktop and narrow widths. Keep existing page URLs and linked heading
anchors intact when editing pages, and update internal links whenever a
heading changes.
