#!/usr/bin/env python3
"""Render a markdown report with real typeset mathematics to PDF.

    python3 -I scripts/md_to_pdf_math.py report/IN.md report/OUT.pdf

The project's other renderer, md_to_pdf.py, lays out tables and figures well
but has no mathematics: it prints "$f_u$" literally, and a "<" inside maths is
swallowed. This one exists for documents whose content IS the equations.

Pipeline: pandoc converts the markdown to standalone HTML wiring in a LOCAL
MathJax, and headless Chromium prints that to PDF. Nothing is fetched from
the network -- no CDN, no
LaTeX installation. Needs pandoc, the pre-installed Chromium, and MathJax
from the system package libjs-mathjax (apt-get install -y libjs-mathjax);
each is checked for by name below, with the fix printed if one is missing.

\\boxed, \\underbrace and \\tag all render. \\vphantom does not: pandoc's
LaTeX reader rejects it.
"""
import pathlib
import re
import shutil
import subprocess
import sys

CHROMIUM = "/opt/pw-browsers/chromium"
MATHJAX = ("file:///usr/share/javascript/mathjax/MathJax.js?config=TeX-AMS_CHTML")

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
/* MathJax output: room for each equation, never split one across pages */
.MathJax_Display { margin: 11pt 0 !important; page-break-inside: avoid; }
.MathJax { font-size: 108% !important; }
.MathJax_Display .MathJax { font-size: 112% !important; }
h2, h3 { page-break-after: avoid; }

/* FIGURES. Each figure and its caption occupy one page at the end of the
   document, so a tall image never splits a run of body text. The height cap
   is the A4 text block (297mm less 2x20mm margin) minus room for a caption;
   width is capped first, so wide figures scale on width and tall ones on
   height, and neither can overflow the page. */
img { display: block; margin: 0 auto; max-width: 100%;
      max-height: 205mm; height: auto; }
.figpage { page-break-before: always; page-break-inside: avoid; }
/* wide two-panel figures get their own landscape page, so the panels are
   printed at a readable size instead of being squeezed to the portrait
   text width. Named @page + the page property; Chromium honours both. */
@page land { size: A4 landscape; margin: 16mm 18mm; }
.figland { page: land; page-break-before: always; page-break-inside: avoid; }
.figland img { max-height: 150mm; }
.figpage p { text-align: left; }
.figpage .cap { font-size: 9.5pt; color: #403e3b; margin: 10pt 0 0; }
.figpage .cap em { font-style: normal; }
/* table of contents, for the long working report */
nav#TOC { page-break-after: always; }
nav#TOC::before { content: "Contents"; display: block;
  font-size: 15pt; font-weight: 600; margin: 0 0 10pt; }
nav#TOC ul { list-style: none; padding-left: 0; margin: 0; }
nav#TOC ul ul { padding-left: 14pt; }
nav#TOC > ul > li { margin-top: 9pt; font-weight: 600; }
nav#TOC > ul > li > ul > li { margin-top: 1pt; font-weight: 400;
  font-size: 10pt; }
nav#TOC a { text-decoration: none; color: #1a1a18; }
/* the first figure page follows the figure-legend list, so it still breaks */
h2#figures + p { margin-top: 4pt; }
"""


def main(src, out, toc=False):
    src, out = pathlib.Path(src), pathlib.Path(out)
    if not src.is_file():
        sys.exit(f"no such file: {src}")
    mathjax = pathlib.Path(MATHJAX.removeprefix("file://").split("?")[0])
    for ok, name, fix in (
            (shutil.which("pandoc"), "pandoc", "apt-get install -y pandoc"),
            (pathlib.Path(CHROMIUM).exists(), "chromium",
             "expected the pre-installed browser at " + CHROMIUM),
            (mathjax.is_file(), "MathJax", "apt-get install -y libjs-mathjax")):
        if not ok:
            sys.exit(f"{name} is required and was not found -- {fix}")

    work = out.parent / (out.stem + ".build")
    work.mkdir(exist_ok=True)
    css, html, md = work / "style.css", work / "page.html", work / "src.md"
    css.write_text(CSS)

    # Image paths in the source are relative to the SOURCE file, but pandoc
    # runs in the build directory and Chromium resolves against the generated
    # HTML, so a relative path would silently produce a missing image. Make
    # them absolute here.
    def absolutise(m):
        target = m.group(2)
        if target.startswith(("http:", "https:", "/", "data:")):
            return m.group(0)
        return "![%s](%s)" % (m.group(1),
                              (src.parent / target).resolve().as_posix())

    body = re.sub(r"!\[([^\]]*)\]\(([^)]+)\)", absolutise, src.read_text())
    md.write_text(body)

    # MathJax, loaded from the local install -- no network. Unlike MathML it
    # typesets \tag and \boxed properly and uses real TeX fonts, so the source
    # needs no rewriting and the output looks like LaTeX rather than like a
    # browser's best guess.
    # Only supply a title when the document has no H1 of its own; otherwise
    # pandoc prints the filename above the real heading, which reads as a
    # duplicate.
    cmd = ["pandoc", "--standalone", f"--mathjax={MATHJAX}", "--css", css.name]
    if toc:
        # depth 2 lists the parts and their sections but not the subsections,
        # which is the level a reader navigates by in a document this long.
        cmd += ["--toc", "--toc-depth=2"]
    if not any(l.startswith("# ") for l in body.splitlines()):
        cmd += ["--metadata", f"title={src.stem.replace('_', ' ')}"]
    cmd += [str(md.resolve()), "-o", str(html.resolve())]
    subprocess.run(cmd, check=True, cwd=work)

    subprocess.run(
        [CHROMIUM, "--headless", "--no-sandbox", "--disable-gpu",
         "--run-all-compositor-stages-before-draw",
         "--virtual-time-budget=60000", "--no-pdf-header-footer",
         f"--print-to-pdf={out.resolve()}", html.resolve().as_uri()],
        check=True, capture_output=True)

    shutil.rmtree(work, ignore_errors=True)
    kb = out.stat().st_size // 1024
    print(f"wrote {out}  ({kb} KB)")
    if kb < 20:
        print("  WARNING: suspiciously small; check the maths rendered")


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a != "--toc"]
    if len(args) != 2:
        sys.exit(__doc__)
    main(args[0], args[1], toc="--toc" in sys.argv[1:])
