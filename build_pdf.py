#!/usr/bin/env python3
"""Compile NRAS_Translational_Pharmacology_Preprint.md into a publication-grade
US Letter PDF (NRAS_Translational_Pharmacology_Preprint.pdf) via Headless Chrome.

Exact 1.000x figure print width:
  US Letter 8.50 in - 2 x 0.53 in left/right margins = 7.44 in print column,
  rendering all 300-DPI 7.44 in figures at exact width: 7.44in; height: auto;
  with ZERO max-height downscaling or clamping.
Uses base64-embedded PNG images (zero file:// URIs in HTML), strict CSS print
hygiene (hyphens: none on code, white-space: nowrap on td em / CIs / exponents),
and exit code 0 verification.
"""

from __future__ import annotations

import base64
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "NRAS_Translational_Pharmacology_Preprint.md"
PDF_PATH = BASE_DIR / "NRAS_Translational_Pharmacology_Preprint.pdf"
HTML_CACHE = BASE_DIR / ".cache" / "manuscript_build.html"
HTML_CACHE.parent.mkdir(parents=True, exist_ok=True)

PRINT_CSS = """
@page {
  size: letter;
  margin: 0.40in 0.53in 0.44in 0.53in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8.3pt;
    color: #475569;
  }
}
* { box-sizing: border-box; }
body {
  font-family: Georgia, "Times New Roman", serif;
  font-size: 8.25pt;
  line-height: 1.26;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 15.0pt;
  line-height: 1.22;
  color: #0F172A;
  margin: 0 0 8px 0;
  border-bottom: 2px solid #1E3A5F;
  padding-bottom: 6px;
}
h2 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 11.2pt;
  color: #1E3A5F;
  margin: 11px 0 4.5px 0;
  border-bottom: 1px solid #CBD5E1;
  padding-bottom: 2.5px;
  page-break-after: avoid;
  break-after: avoid;
}
h3 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 9.7pt;
  color: #0F172A;
  margin: 8.5px 0 3px 0;
  page-break-after: avoid;
  break-after: avoid;
}
p { margin: 0 0 4.5px 0; text-align: justify; orphans: 3; widows: 3; }
ul, ol { margin: 3.5px 0 6px 0; padding-left: 18px; }
li { margin-bottom: 2.8px; text-align: left; }
blockquote {
  margin: 6px 0 8px 0;
  padding: 6px 10px;
  background: #F8FAFC;
  border-left: 3px solid #1E3A5F;
  font-size: 8.3pt;
}
hr { border: none; border-top: 1px solid #CBD5E1; margin: 7px 0; }
a { color: #1D4ED8; text-decoration: none; }
code, pre {
  font-family: "SFMono-Regular", Menlo, Monaco, Consolas, monospace;
  font-size: 7.8pt;
  background: #F1F5F9;
  padding: 0.5px 2.5px;
  border-radius: 2px;
  hyphens: none;
  -webkit-hyphens: none;
  word-break: break-word;
}
table {
  width: 100%;
  border-collapse: collapse;
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 7.3pt;
  line-height: 1.22;
  margin: 4px 0 5px 0;
  page-break-inside: avoid;
  break-inside: avoid;
}
thead { display: table-header-group; }
tr { page-break-inside: avoid; break-inside: avoid; }
th, td {
  border: 1px solid #CBD5E1;
  padding: 1.75px 3.4px;
  vertical-align: top;
}
th {
  background: #1E3A5F;
  color: #FFFFFF;
  font-weight: 600;
  text-align: left;
}
tbody tr:nth-child(even) { background: #F8FAFC; }
td em {
  white-space: nowrap;
  font-style: italic;
}
.nowrap {
  white-space: nowrap;
  font-style: normal;
}
.table-title {
  page-break-after: avoid;
  break-after: avoid;
  margin: 6.5px 0 2.5px 0;
}
.table-note {
  font-size: 7.5pt;
  line-height: 1.24;
  color: #334155;
  margin: 2px 0 5px 0;
  page-break-before: avoid;
  break-before: avoid;
}
.fig-block {
  page-break-inside: avoid;
  break-inside: avoid;
  margin: 7px 0 9px 0;
  text-align: center;
}
.fig-block img {
  width: 7.44in;
  height: auto;
  display: block;
  margin: 0 auto 4px auto;
}
.fig-caption {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 7.9pt;
  line-height: 1.33;
  color: #334155;
  text-align: left;
  margin: 0;
}
.refs ol {
  font-size: 7.2pt;
  line-height: 1.20;
  padding-left: 21px;
}
.refs li { margin-bottom: 1.2px; text-align: left; }
ul { padding-left: 18px; margin: 3px 0 6px 0; }
ul li { margin-bottom: 2.5px; text-align: left; }
"""


def find_chrome() -> str:
    env_bin = os.environ.get("CHROME_BIN")
    if env_bin and Path(env_bin).exists():
        return env_bin
    candidates = [
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
        "/Applications/Chromium.app/Contents/MacOS/Chromium",
        shutil.which("google-chrome"),
        shutil.which("chromium"),
        shutil.which("chromium-browser"),
    ]
    for c in candidates:
        if c and Path(c).exists():
            return c
    raise FileNotFoundError("Headless Chrome / Chromium binary not found.")


def embed_images_as_base64(html: str) -> str:
    img_re = re.compile(
        r'<p><img alt="([^"]*)" src="([^"]+)"\s*/?></p>\s*<p>(<em>Figure \d+\..*?)</p>',
        re.S,
    )

    def repl_fig(m: re.Match[str]) -> str:
        alt, src, cap = m.group(1), m.group(2), m.group(3)
        img_path = (BASE_DIR / src).resolve()
        if not img_path.exists():
            raise FileNotFoundError(f"Missing figure image: {src}")
        b64 = base64.b64encode(img_path.read_bytes()).decode("ascii")
        return (
            '<div class="fig-block">'
            f'<img alt="{alt}" src="data:image/png;base64,{b64}" />'
            f'<p class="fig-caption">{cap}</p>'
            '</div>'
        )

    out = img_re.sub(repl_fig, html)
    rem_re = re.compile(r'<img([^>]+)src="([^"]+)"([^>]*)>')

    def repl_rem(m: re.Match[str]) -> str:
        src = m.group(2)
        if src.startswith(("data:", "http://", "https://")):
            return m.group(0)
        img_path = (BASE_DIR / src).resolve()
        b64 = base64.b64encode(img_path.read_bytes()).decode("ascii")
        return f'<img{m.group(1)}src="data:image/png;base64,{b64}"{m.group(3)}>'

    return rem_re.sub(repl_rem, out)


def main() -> int:
    md_text = MD_PATH.read_text(encoding="utf-8")
    html_body = markdown.markdown(
        md_text,
        extensions=["tables", "fenced_code", "sane_lists", "smarty"],
    )
    html_body = embed_images_as_base64(html_body)
    html_body = re.sub(
        r'<p>(<strong>Table \d+\..*?</strong>)</p>',
        r'<p class="table-title">\1</p>',
        html_body,
        flags=re.S,
    )
    html_body = re.sub(
        r'<p>(<em>(?:\*|†|Note:).*?</em>)</p>',
        r'<p class="table-note">\1</p>',
        html_body,
        flags=re.S,
    )

    def apply_nowrap_tokens(text: str) -> str:
        # Compound IDs, drug/cluster shorthand, and clinical trial / code identifiers
        text = re.sub(
            r'\b(NRAS-DEG-\d+|RMC-\d+|IACS-\d+|BI-\d+|RLY-\d+|HL-\d+|RO-\d+|BVD-\d+|SHP\d+|PLX\d+|LXH\d+|ERAS-\d+|LY\d+|AB-MPS\*|2020Q1[–-]2026Q3|14-PT|Type\s+II|Class\s+I)\b',
            r'<span class="nowrap">\1</span>',
            text,
        )
        # Stereochemical E3 labels and residue-95 sub-distances
        text = re.sub(r'(C4-\(<em>S</em>\)-Len)', r'<span class="nowrap">\1</span>', text)
        text = re.sub(r'(\(\(<em>S</em>,2<em>S</em>,4<em>R</em>\)-VH032\))', r'<span class="nowrap">\1</span>', text)
        text = re.sub(r'(\((?:SC|NE2)\s+\d+\.\d+\))', r'<span class="nowrap">\1</span>', text)
        # Numeric ranges, CIs, ratios, and (3 vs 3) sample counts
        text = re.sub(r'(\(\d+(?:\.\d+)?[–-]\d+(?:\.\d+)?%?\))', r'<span class="nowrap">\1</span>', text)
        text = re.sub(r'(<em>n</em>\s*=\s*\d+[–-]\d+)', r'<span class="nowrap">\1</span>', text)
        text = re.sub(r'(\(\d+\s+vs\s+\d+[^)]*\))', r'<span class="nowrap">\1</span>', text)
        # Operators, inequalities (incl. HTML &lt;/&gt;), scientific p/q values, sample n, Delta, and Angstrom units
        op = r'(?:&lt;|&gt;|[=≤≥])'
        text = re.sub(rf'(\(?(?:<em>[pq]</em>\s*{op}\s*)?\d+(?:\.\d+)?e[+-]?\d+\)?)', r'<span class="nowrap">\1</span>', text)
        text = re.sub(rf'(\(?<em>[pq]</em>\s*{op}\s*0?\.\d+\)?)', r'<span class="nowrap">\1</span>', text)
        text = re.sub(r'(\(?<em>n</em>\s*=\s*[\d,]+(?:/arm)?\)?)', r'<span class="nowrap">\1</span>', text)
        text = re.sub(rf'(\({op}\s*[+-]?\d+(?:\.\d+)?\))', r'<span class="nowrap">\1</span>', text)
        text = re.sub(r'(<em>L</em>\s*=\s*\d+\)?)', r'<span class="nowrap">\1</span>', text)
        text = re.sub(r'(Δ\s*=\s*[+-]?\d+(?:\.\d+)?)', r'<span class="nowrap">\1</span>', text)
        text = re.sub(rf'(\|log2FC\|\s*{op}\s*\d+(?:\.\d+)?)', r'<span class="nowrap">\1</span>', text)
        text = re.sub(rf'((?:&lt;|&gt;|[≤≥])?\s*[+-]?\d+(?:\.\d+)?\s*Å²?)', r'<span class="nowrap">\1</span>', text)
        return text

    def nowrap_cell(m: re.Match[str]) -> str:
        tag, attrs, inner = m.group(1), m.group(2), m.group(3)
        return f"<{tag}{attrs}>{apply_nowrap_tokens(inner)}</{tag}>"

    html_body = re.sub(r'<(td|th)([^>]*)>(.*?)</\1>', nowrap_cell, html_body, flags=re.S)

    def nowrap_inline(m: re.Match[str]) -> str:
        tag, attrs, inner = m.group(1), m.group(2), m.group(3)
        if 'class="refs"' in attrs:
            return m.group(0)
        return f"<{tag}{attrs}>{apply_nowrap_tokens(inner)}</{tag}>"

    html_body = re.sub(r'<(p|li)([^>]*)>(.*?)</\1>', nowrap_inline, html_body, flags=re.S)
    html_body = re.sub(
        r'(<h2[^>]*>(?:\d+\.\s*)?References</h2>\s*<ol>.*</ol>)',
        r'<div class="refs">\1</div>',
        html_body,
        flags=re.S,
    )

    full_html = (
        "<!DOCTYPE html>\n<html lang='en'>\n<head>\n<meta charset='utf-8'>\n"
        "<title>NRAS Translational Pharmacology Preprint</title>\n"
        f"<style>{PRINT_CSS}</style>\n</head>\n<body>\n{html_body}\n</body>\n</html>\n"
    )
    HTML_CACHE.write_text(full_html, encoding="utf-8")
    assert "file://" not in full_html, "Unexpected file:// URI found in HTML!"

    chrome = find_chrome()
    cmd = [
        chrome,
        "--headless=new",
        "--no-sandbox",
        "--disable-gpu",
        "--disable-background-networking",
        "--disable-component-update",
        "--disable-default-apps",
        "--disable-sync",
        "--no-first-run",
        "--disable-extensions",
        "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH}",
        f"file://{HTML_CACHE}",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0 or not PDF_PATH.exists():
        print(proc.stderr, file=sys.stderr)
        raise RuntimeError(f"Headless Chrome PDF build failed (rc={proc.returncode})")

    print(f"Built {PDF_PATH.name}: {PDF_PATH.stat().st_size:,} bytes (exit code 0)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
