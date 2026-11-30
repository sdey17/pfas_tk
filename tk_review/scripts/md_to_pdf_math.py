#!/usr/bin/env python3
"""Render a markdown report with real typeset mathematics to PDF.

    python3 -I scripts/md_to_pdf_math.py report/IN.md report/OUT.pdf

The project's other renderer, md_to_pdf.py, lays out tables and figures well
but has no mathematics: it prints "$f_u$" literally, and a "<" inside maths is
swallowed. This one exists for documents whose content IS the equations.

Pipeline: pandoc converts the markdown to standalone HTML with the maths as
MathML, and headless Chromium prints that to PDF. MathML is rendered natively
by the browser, so nothing is fetched from the network -- no MathJax CDN, no
LaTeX installation. Both tools are already present in this environment.

Unsupported by pandoc's LaTeX reader, so do not use them in the source:
\\vphantom, \\boxed is fine, \\underbrace is fine, \\tag is fine.
"""
import pathlib
import re
import shutil
import subprocess
import sys

CHROMIUM = "/opt/pw-browsers/chromium"

CSS = """
@page { size: A4; margin: 20mm 18mm; }
body { font-family: "Times New Roman", Times, serif; font-size: 10.5pt;
       line-height: 1.45; color: #111; max-width: none; margin: 0; }
h1 { font-size: 17pt; margin: 0 0 2pt; line-height: 1.2; }
h2 { font-size: 13pt; margin: 20pt 0 6pt; border-bottom: 0.7pt solid #111;
     padding-bottom: 3pt; }
h3 { font-size: 11.5pt; margin: 14pt 0 4pt; }
h1 + p { color: #55534f; margin-top: 2pt; }
p { margin: 6pt 0; text-align: justify; }
strong { font-weight: 700; }
blockquote { margin: 8pt 0 8pt 12pt; padding-left: 10pt;
             border-left: 2pt solid #c9c6c2; color: #403e3b; }
table { border-collapse: collapse; width: 100%; margin: 9pt 0;
        font-size: 9.5pt; page-break-inside: avoid; }
th { border-bottom: 0.7pt solid #111; text-align: left; padding: 3pt 5pt;
     font-weight: 700; }
td { border-bottom: 0.25pt solid #ddd; padding: 3pt 5pt; vertical-align: top; }
tr:last-child td { border-bottom: 0.7pt solid #111; }
code { font-family: "DejaVu Sans Mono", monospace; font-size: 9pt;
       background: #f4f3f1; padding: 0 2pt; }
pre { background: #f4f3f1; padding: 6pt 8pt; font-size: 8.5pt;
      overflow-x: auto; page-break-inside: avoid; }
hr { border: none; border-top: 0.5pt solid #c9c6c2; margin: 16pt 0; }
/* display maths: give each equation room and never split one across pages */
math[display="block"] { display: block; margin: 10pt 0; font-size: 11pt;
                        page-break-inside: avoid; }
math { font-size: 1.02em; }
h2, h3 { page-break-after: avoid; }
"""


def main(src, out):
    src, out = pathlib.Path(src), pathlib.Path(out)
    if not src.is_file():
        sys.exit(f"no such file: {src}")
    for tool, name in ((shutil.which("pandoc"), "pandoc"),
                       (CHROMIUM if pathlib.Path(CHROMIUM).exists() else None,
                        "chromium")):
        if not tool:
            sys.exit(f"{name} is required and was not found")

    work = out.parent / (out.stem + ".build")
    work.mkdir(exist_ok=True)
    css, html, md = work / "style.css", work / "page.html", work / "src.md"
    css.write_text(CSS)

    # pandoc PARSES \tag{n} and then drops it from the MathML, so equation
    # numbers vanish. Rewrite them as ordinary trailing text here rather than
    # in the source, which stays canonical LaTeX for Jupyter.
    text = re.sub(r"\\tag\{([^}]*)\}", r"\\qquad\\mathrm{(\1)}",
                  src.read_text())
    md.write_text(text)

    subprocess.run(
        ["pandoc", "--standalone", "--mathml", "--css", css.name,
         "--metadata", f"title={src.stem.replace('_', ' ')}",
         str(md.resolve()), "-o", str(html.resolve())],
        check=True, cwd=work)

    subprocess.run(
        [CHROMIUM, "--headless", "--no-sandbox", "--disable-gpu",
         "--run-all-compositor-stages-before-draw",
         "--virtual-time-budget=10000", "--no-pdf-header-footer",
         f"--print-to-pdf={out.resolve()}", html.resolve().as_uri()],
        check=True, capture_output=True)

    shutil.rmtree(work, ignore_errors=True)
    kb = out.stat().st_size // 1024
    print(f"wrote {out}  ({kb} KB)")
    if kb < 20:
        print("  WARNING: suspiciously small; check the maths rendered")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
