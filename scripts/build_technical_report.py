#!/usr/bin/env python3
"""Build the living Vaxrank Technical Report PDF via WeasyPrint.

Reads ``docs/technical-report.md`` (structured as Main -> Supplement -> Appendices)
and builds:

- ``docs/assets/technical-report/vaxrank-technical-report.pdf``

This script never touches the frozen bioRxiv preprint snapshot in ``preprint/``;
rebuild the preprint independently via ``python preprint/build_preprint.py``.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import markdown

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
REPORT_MD = DOCS / "technical-report.md"
OUT_REPORT_PDF = DOCS / "assets" / "technical-report" / "vaxrank-technical-report.pdf"

SUPPLEMENT_MARKER = "<!-- PART: SUPPLEMENT -->"
APPENDICES_MARKER = "<!-- PART: APPENDICES -->"
KICKER_RE = re.compile(
    r"^\*(Architecture|Methods|Results|Discussion|Back matter|Supplementary Information|Appendix\s+[A-Z])\*$",
    re.IGNORECASE,
)

PRINT_CSS = """
@page {
  size: letter;
  margin: 0.85in 0.82in 0.82in 0.82in;
  @top-left {
    content: "Rubinsteyn et al. · Vaxrank Technical Report";
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 7.8pt;
    color: #525860;
    font-style: italic;
    border-bottom: 0.5pt solid #d2d7dc;
    padding-bottom: 4pt;
    margin-bottom: 8pt;
  }
  @top-right {
    content: "Living Technical Report__REPORT_MONTH__";
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 7.5pt;
    color: #525860;
    border-bottom: 0.5pt solid #d2d7dc;
    padding-bottom: 4pt;
    margin-bottom: 8pt;
  }
  @bottom-center {
    content: counter(page);
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 8.5pt;
    color: #525860;
  }
}

@page :first {
  @top-left { content: none; border: none; }
  @top-right { content: none; border: none; }
}

body {
  font-family: "Palatino Linotype", "Book Antiqua", Palatino, Georgia, serif;
  font-size: 9.8pt;
  line-height: 1.50;
  color: #141414;
  margin: 0;
}

.eyebrow {
  font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
  font-size: 7.4pt;
  font-weight: 700;
  letter-spacing: 0.11em;
  text-transform: uppercase;
  color: #1b4f72;
  margin: 0 0 4pt 0;
}

h1 {
  font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
  font-size: 16.5pt;
  font-weight: 700;
  line-height: 1.22;
  color: #111111;
  margin: 0 0 5pt 0;
}

.subtitle {
  font-style: italic;
  font-size: 10.4pt;
  color: #525860;
  margin: 0 0 6pt 0;
}

.authors {
  font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
  font-size: 9.4pt;
  font-weight: 700;
  color: #141414;
  margin: 0 0 3pt 0;
}

.affiliation {
  font-style: italic;
  font-size: 8.4pt;
  color: #525860;
  margin: 0 0 6pt 0;
}

.meta-bar {
  font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
  font-size: 7.9pt;
  color: #525860;
  padding-bottom: 7pt;
  margin: 0 0 12pt 0;
  border-bottom: 0.75pt solid #1c1c1c;
}

.abstract-box {
  background: #f7f8fa;
  border-left: 2.2pt solid #1b4f72;
  border-top: 0.5pt solid #d2d7dc;
  border-bottom: 0.5pt solid #d2d7dc;
  padding: 9pt 12pt 5pt 12pt;
  margin: 0 0 14pt 0;
}

.abstract-box h3 {
  font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
  font-size: 8pt;
  font-weight: 700;
  letter-spacing: 0.1em;
  text-transform: uppercase;
  color: #1b4f72;
  margin: 0 0 5pt 0;
}

.abstract-box p {
  font-size: 9.2pt;
  line-height: 1.46;
  margin: 0 0 5pt 0;
}

.kicker {
  font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
  font-size: 7.1pt;
  font-weight: 700;
  letter-spacing: 0.1em;
  text-transform: uppercase;
  color: #1b4f72;
  margin: 14pt 0 2pt 0;
  padding-top: 6pt;
  border-top: 0.4pt solid #e6e9ec;
  page-break-after: avoid;
}

h2 {
  font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
  font-size: 12pt;
  font-weight: 700;
  color: #111111;
  margin: 4pt 0 5pt 0;
  page-break-after: avoid;
}

h3 {
  font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
  font-size: 9.8pt;
  font-weight: 700;
  color: #111111;
  margin: 10pt 0 3.5pt 0;
  page-break-after: avoid;
}

p {
  margin: 0 0 6pt 0;
  text-align: justify;
}

a {
  color: #1b4f72;
  text-decoration: none;
}

code {
  font-family: Menlo, Consolas, monospace;
  font-size: 8.1pt;
  color: #26323d;
  background: #f3f5f7;
  padding: 0.5pt 2.5pt;
  border-radius: 2pt;
}

pre {
  background: #f7f8fa;
  border: 0.5pt solid #d2d7dc;
  border-left: 2pt solid #1b4f72;
  padding: 7pt 9pt;
  font-family: Menlo, Consolas, monospace;
  font-size: 7.7pt;
  line-height: 1.38;
  overflow-wrap: break-word;
  white-space: pre-wrap;
  page-break-inside: avoid;
}

pre code {
  background: transparent;
  padding: 0;
}

blockquote {
  background: #f7f8fa;
  border-left: 2.2pt solid #1b4f72;
  padding: 6pt 10pt;
  margin: 8pt 0 10pt 0;
  font-size: 9.1pt;
}

figure {
  margin: 10pt 0 11pt 0;
  padding: 0;
  page-break-inside: avoid;
}

figure img {
  display: block;
  margin: 0 auto;
  max-width: 100%;
  max-height: 5.4in;
  width: auto;
  height: auto;
}

figcaption {
  font-size: 8.4pt;
  line-height: 1.4;
  color: #525860;
  margin-top: 4pt;
  text-align: justify;
}

table {
  width: 100%;
  border-collapse: collapse;
  margin: 6pt 0 10pt 0;
  border-top: 1.2pt solid #1c1c1c;
  border-bottom: 1.2pt solid #1c1c1c;
  font-size: 8.1pt;
  line-height: 1.36;
  page-break-inside: auto;
}

tr {
  page-break-inside: avoid;
}

thead th {
  font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
  font-weight: 700;
  font-size: 7.8pt;
  color: #111111;
  border-bottom: 0.75pt solid #1c1c1c;
  padding: 4pt 5pt;
  text-align: left;
  vertical-align: bottom;
}

tbody td {
  border-bottom: 0.4pt solid #e6e9ec;
  padding: 3.8pt 5pt;
  vertical-align: top;
  text-align: left;
}

tbody tr:last-child td {
  border-bottom: none;
}

.part-break {
  page-break-before: always;
}

ul, ol {
  margin: 0 0 7pt 0;
  padding-left: 16pt;
}

li {
  margin-bottom: 2.5pt;
}
"""


def render_report_html(md_text: str) -> str:
    """Convert ``docs/technical-report.md`` into print-styled HTML for WeasyPrint."""
    lines = md_text.splitlines()
    out_md: list[str] = []
    i = 0

    # Extract structured header block: H1, subtitle, authors, affiliation, meta bar
    title_html = ""
    report_month = ""
    if i < len(lines) and lines[i].startswith("# "):
        h1 = lines[i][2:].strip()
        i += 1
        header_paras: list[str] = []
        while i < len(lines) and not lines[i].startswith("### Abstract"):
            if lines[i].strip():
                header_paras.append(lines[i].strip())
            i += 1
        subtitle = header_paras[0] if len(header_paras) > 0 else ""
        authors = header_paras[1] if len(header_paras) > 1 else ""
        affil = header_paras[2] if len(header_paras) > 2 else ""
        meta = header_paras[3] if len(header_paras) > 3 else ""
        date = re.match(r"\*\*([A-Za-z]+) [0-9]{1,2}, ([0-9]{4})\*\*", meta)
        if date:
            report_month = f" · {date[1]} {date[2]}"
        md_conv = markdown.Markdown(extensions=["tables", "fenced_code"])
        def _inline(s: str) -> str:
            html = md_conv.reset().convert(s).strip()
            return re.sub(r"^<p>(.*)</p>$", r"\1", html, flags=re.S)

        title_html = (
            '<div class="eyebrow">LIVING TECHNICAL REPORT &middot; ARCHITECTURE, METHODS &amp; BENCHMARKS</div>\n'
            f"<h1>{_inline(h1)}</h1>\n"
            f'<p class="subtitle">{_inline(subtitle)}</p>\n'
            f'<p class="authors">{_inline(authors)}</p>\n'
            f'<p class="affiliation">{_inline(affil)}</p>\n'
            f'<p class="meta-bar">{_inline(meta)}</p>\n'
        )

    # Extract Abstract block
    abstract_html = ""
    if i < len(lines) and lines[i].strip() == "### Abstract":
        i += 1
        abs_lines: list[str] = []
        while i < len(lines) and not lines[i].startswith("#"):
            abs_lines.append(lines[i])
            i += 1
        abs_body = markdown.markdown("\n".join(abs_lines), extensions=["tables", "fenced_code"])
        abstract_html = f'<section class="abstract-box"><h3>Abstract</h3>{abs_body}</section>\n'

    # Preprocess remaining markdown: section kickers, part page breaks, semantic figures
    while i < len(lines):
        line = lines[i]
        stripped = line.strip()
        if stripped in (SUPPLEMENT_MARKER, APPENDICES_MARKER):
            out_md.append('<div class="part-break"></div>')
            i += 1
            continue
        if stripped.startswith("## "):
            heading = stripped[3:].strip()
            j = i + 1
            while j < len(lines) and not lines[j].strip():
                j += 1
            if j < len(lines) and KICKER_RE.match(lines[j].strip()):
                kicker = lines[j].strip()[1:-1]
                out_md.append(f'<div class="kicker">{kicker}</div>')
                out_md.append(f"## {heading}")
                i = j + 1
                continue
        m_img = re.match(r"^!\[([^\]]*)\]\(([^)]+)\)$", stripped)
        if m_img:
            alt, src = m_img.group(1), m_img.group(2)
            j = i + 1
            while j < len(lines) and not lines[j].strip():
                j += 1
            cap_html = ""
            if j < len(lines) and lines[j].strip().startswith("*Figure ") and lines[j].strip().endswith("*"):
                cap_md = lines[j].strip()[1:-1]
                cap_html = markdown.markdown(cap_md).strip()
                cap_html = re.sub(r"^<p>(.*)</p>$", r"\1", cap_html, flags=re.S)
                i = j + 1
            else:
                i += 1
            out_md.append(
                f'<figure><img src="{src}" alt="{alt}"/>'
                + (f"<figcaption>{cap_html}</figcaption>" if cap_html else "")
                + "</figure>"
            )
            continue
        out_md.append(line)
        i += 1

    body_html = markdown.markdown(
        "\n".join(out_md),
        extensions=["tables", "fenced_code", "toc"],
    )
    css = PRINT_CSS.replace("__REPORT_MONTH__", report_month)
    html = (
        "<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>"
        f"<style>{css}</style></head><body>"
        f"{title_html}{abstract_html}{body_html}</body></html>"
    )
    # Keep figure sources local for rendering, but send readers of the
    # downloaded PDF to the published MkDocs pages and assets.
    site = "https://openvax.github.io/vaxrank/"
    html = re.sub(r'href="([\w-]+)\.md(?=["#])', r'href="' + site + r'\1/', html)
    return html.replace('href="assets/', 'href="' + site + 'assets/')


def build_pdf(report_md: Path = REPORT_MD, out_pdf: Path = OUT_REPORT_PDF) -> Path:
    import weasyprint

    html = render_report_html(report_md.read_text(encoding="utf-8"))
    out_pdf.parent.mkdir(parents=True, exist_ok=True)
    weasyprint.HTML(string=html, base_url=str(report_md.parent)).write_pdf(str(out_pdf))
    print(f"Built: {out_pdf.relative_to(ROOT)} ({out_pdf.stat().st_size / 1e6:.2f} MB)")
    return out_pdf


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=REPORT_MD)
    parser.add_argument("--output", type=Path, default=OUT_REPORT_PDF)
    args = parser.parse_args(argv)
    build_pdf(args.input, args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
