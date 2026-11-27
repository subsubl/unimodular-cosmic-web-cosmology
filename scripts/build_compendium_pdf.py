"""
Build docs/adiabatic_timescape_compendium.html and docs/adiabatic_timescape_compendium.pdf
from docs/adiabatic_timescape_master_compendium.md using Python-Markdown, KaTeX,
and headless Google Chrome print-to-pdf.
"""
import os
import re
import html
import subprocess
import markdown


CSS = """
@page {
  size: A4;
  margin: 18mm 16mm 18mm 16mm;
}
body {
  font-family: "Liberation Serif", "DejaVu Serif", Georgia, serif;
  font-size: 10.5pt;
  line-height: 1.48;
  color: #1a202c;
  max-width: 920px;
  margin: 0 auto;
  padding: 16px 24px;
}
h1, h2, h3, h4 {
  font-family: "Liberation Sans", "DejaVu Sans", Arial, sans-serif;
  color: #0f172a;
  margin-top: 1.3em;
  margin-bottom: 0.45em;
  page-break-after: avoid;
}
h1 { font-size: 18pt; border-bottom: 2px solid #1e3a8a; padding-bottom: 6px; }
h2 { font-size: 13.5pt; border-bottom: 1px solid #cbd5e1; padding-bottom: 4px; }
h3 { font-size: 11.5pt; color: #1e3a8a; }
h4 { font-size: 10.5pt; }
table {
  width: 100%;
  border-collapse: collapse;
  margin: 12px 0 16px 0;
  font-size: 8.6pt;
  page-break-inside: avoid;
}
th, td {
  border: 1px solid #cbd5e1;
  padding: 5px 7px;
  text-align: left;
  vertical-align: top;
}
th {
  background-color: #f1f5f9;
  font-weight: bold;
  color: #0f172a;
}
tr:nth-child(even) td {
  background-color: #f8fafc;
}
code {
  font-family: "DejaVu Sans Mono", monospace;
  font-size: 8.8pt;
  background-color: #f1f5f9;
  padding: 1px 4px;
  border-radius: 3px;
}
pre {
  background-color: #f8fafc;
  border: 1px solid #cbd5e1;
  padding: 8px 10px;
  border-radius: 4px;
  overflow-x: auto;
  font-size: 8.5pt;
}
img {
  max-width: 100%;
  height: auto;
  display: block;
  margin: 12px auto;
  border: 1px solid #e2e8f0;
  page-break-inside: avoid;
}
blockquote {
  border-left: 3px solid #1e3a8a;
  margin: 10px 0;
  padding: 4px 12px;
  color: #334155;
  background-color: #f8fafc;
}
hr {
  border: none;
  border-top: 1px solid #cbd5e1;
  margin: 16px 0;
}
.katex-display {
  margin: 0.7em 0;
  overflow-x: auto;
}
"""


def protect_math(md_text):
    """Replace $$...$$ and $...$ blocks with safe placeholders before Markdown parsing."""
    math_blocks = []

    def store(m):
        idx = len(math_blocks)
        math_blocks.append(m.group(0))
        return f"MATHPLACEHOLDERTOKEN{idx}END"

    # Display math first
    text = re.sub(r"\$\$.+?\$\$", store, md_text, flags=re.DOTALL)
    # Inline math (avoid escaped \$ and currency like $10^10$ works cleanly)
    text = re.sub(r"(?<!\\)\$(?!\s)([^\n$]+?)(?<!\s)(?<!\\)\$", store, text)
    return text, math_blocks


def restore_math(html_text, math_blocks):
    for idx, block in enumerate(math_blocks):
        safe_block = html.escape(block, quote=False)
        html_text = html_text.replace(f"MATHPLACEHOLDERTOKEN{idx}END", safe_block)
    return html_text


def main():
    md_path = "docs/adiabatic_timescape_master_compendium.md"
    html_path = "docs/adiabatic_timescape_compendium.html"
    pdf_path = "docs/adiabatic_timescape_compendium.pdf"

    with open(md_path, "r", encoding="utf-8") as f:
        md_text = f.read()

    protected_md, math_blocks = protect_math(md_text)
    body_html = markdown.markdown(
        protected_md,
        extensions=["tables", "fenced_code", "toc"],
    )
    body_html = restore_math(body_html, math_blocks)

    full_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <title>Adiabatic Tidal-Torque Timescape Cosmology (Route B) — Master Compendium</title>
  <link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.css">
  <script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.js"></script>
  <script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/contrib/auto-render.min.js"
    onload="renderMathInElement(document.body, {{
      delimiters: [
        {{left: '$$', right: '$$', display: true}},
        {{left: '$', right: '$', display: false}}
      ],
      throwOnError: false
    }});"></script>
  <style>{CSS}</style>
</head>
<body>
{body_html}
</body>
</html>
"""

    with open(html_path, "w", encoding="utf-8") as f:
        f.write(full_html)
    print(f"Wrote {html_path} ({os.path.getsize(html_path)/1024:.1f} KB)")

    abs_html = os.path.abspath(html_path)
    abs_pdf = os.path.abspath(pdf_path)
    cmd = [
        "google-chrome",
        "--headless",
        "--disable-gpu",
        "--no-sandbox",
        "--virtual-time-budget=10000",
        "--no-pdf-header-footer",
        f"--print-to-pdf={abs_pdf}",
        f"file://{abs_html}",
    ]
    subprocess.run(cmd, check=True)
    print(f"Wrote {pdf_path} ({os.path.getsize(pdf_path)/1024:.1f} KB)")


if __name__ == "__main__":
    main()
