#!/usr/bin/env python3
"""Render a slide-structured markdown file to a landscape slide PDF.

    python3 -I scripts/md_to_slides_pdf.py report/MEETING_SLIDES.md out.pdf

Same pipeline as md_to_pdf_math.py -- pandoc to standalone HTML wiring in a
LOCAL MathJax, then headless Chromium prints it -- but laid out as slides
rather than as a report: A4 landscape, one slide per page, larger type, and
tables sized to be read from a screen share rather than from the page.

The source convention is the one MEETING_SLIDES.md already uses: an H1 title
block, then one H2 per slide ("## Slide 3 - ..."), separated by horizontal
rules. Each H2 starts a new page; the rules themselves are hidden, since a
page break already does that work.

A slide whose content overflows its page is a real error rather than a
cosmetic one -- it silently loses the bottom of the slide -- so the page
count is checked against the slide count at the end and a mismatch is
reported.
"""
import pathlib
import re
import shutil
import subprocess
import sys

CHROMIUM = "/opt/pw-browsers/chromium"
MATHJAX = "file:///usr/share/javascript/mathjax/MathJax.js?config=TeX-AMS_CHTML"

CSS = """
@page { size: A4 landscape; margin: 9mm 11mm 7mm; }
body { font-family: Georgia, "Times New Roman", serif; font-size: 10.2pt;
       line-height: 1.26; color: #14110e; margin: 0; max-width: none; }

/* the title block is its own page */
h1 { font-size: 24pt; line-height: 1.15; margin: 0 0 6pt;
     color: #14110e; }
h1 + p { color: #6a645c; font-size: 12pt; margin: 0 0 14pt;
         page-break-after: always; }

/* one slide per page */
h2 { font-size: 15pt; line-height: 1.15; margin: 0 0 6pt;
     padding-bottom: 3pt; border-bottom: 1.2pt solid #c8623a;
     color: #14110e; page-break-before: always; page-break-after: avoid; }
h3 { font-size: 11pt; margin: 7pt 0 2pt; page-break-after: avoid; }

p { margin: 4pt 0; }
strong { font-weight: 700; }
em { font-style: italic; }

/* "**Headline:**" and the other run-in labels carry the slide */
p > strong:first-child { color: #a84c26; }

ul, ol { margin: 3pt 0 3pt 15pt; padding: 0; }
li { margin: 1.8pt 0; }

table { border-collapse: collapse; width: 100%; margin: 5pt 0;
        font-size: 9.2pt; page-break-inside: avoid; }
th { text-align: left; font-weight: 700; border-bottom: 0.9pt solid #14110e;
     padding: 2pt 6pt 2pt 0; }
td { padding: 1.8pt 6pt 1.8pt 0; border-bottom: 0.4pt solid #ddd7cf;
     vertical-align: top; }
tr:last-child td { border-bottom: none; }

code { font-family: "DejaVu Sans Mono", monospace; font-size: 10pt;
       background: #f4f1ec; padding: 0.5pt 3pt; }

blockquote { margin: 5pt 0 5pt 10pt; padding-left: 9pt;
             border-left: 2.5pt solid #c8623a; color: #403b35; }

/* the script credit at the foot of each slide */
p > em:only-child { font-size: 9.5pt; color: #7d766c; font-style: normal; }

/* the rules between slides are redundant once each H2 breaks the page */
hr { display: none; }

.MathJax_Display { margin: 8pt 0 !important; page-break-inside: avoid; }
"""


def main(src, out):
    src, out = pathlib.Path(src), pathlib.Path(out)
    if not src.is_file():
        sys.exit("no such file: %s" % src)
    mathjax = pathlib.Path(MATHJAX.removeprefix("file://").split("?")[0])
    for ok, name, fix in (
            (shutil.which("pandoc"), "pandoc", "apt-get install -y pandoc"),
            (pathlib.Path(CHROMIUM).exists(), "chromium",
             "expected the pre-installed browser at " + CHROMIUM),
            (mathjax.is_file(), "MathJax",
             "apt-get install -y libjs-mathjax")):
        if not ok:
            sys.exit("%s is required and was not found -- %s" % (name, fix))

    body = src.read_text()
    n_slides = len(re.findall(r"(?m)^## ", body))

    work = out.parent / (out.stem + ".build")
    work.mkdir(exist_ok=True)
    css, html, md = work / "style.css", work / "page.html", work / "src.md"
    css.write_text(CSS)

    def absolutise(m):
        target = m.group(2)
        if target.startswith(("http:", "https:", "/", "data:")):
            return m.group(0)
        return "![%s](%s)" % (m.group(1),
                              (src.parent / target).resolve().as_posix())

    md.write_text(re.sub(r"!\[([^\]]*)\]\(([^)]+)\)", absolutise, body))

    cmd = ["pandoc", "--standalone", "--mathjax=%s" % MATHJAX,
           "--css", css.name]
    # pagetitle sets <title> without emitting a visible title block, so the
    # document's own H1 is not duplicated and pandoc does not warn about an
    # empty title. --metadata title= would do both of those things.
    cmd += ["--variable", "pagetitle=%s" % src.stem.replace("_", " ")]
    cmd += [str(md.resolve()), "-o", str(html.resolve())]
    subprocess.run(cmd, check=True, cwd=work)

    subprocess.run(
        [CHROMIUM, "--headless", "--no-sandbox", "--disable-gpu",
         "--run-all-compositor-stages-before-draw",
         "--virtual-time-budget=60000", "--no-pdf-header-footer",
         "--print-to-pdf=%s" % out.resolve(), html.resolve().as_uri()],
        check=True, capture_output=True)

    shutil.rmtree(work, ignore_errors=True)

    # A slide that overflows its page loses content silently, so compare the
    # page count against the slide count: title page plus one per slide.
    pages = out.read_bytes().count(b"/Type /Page\n") or \
        out.read_bytes().count(b"/Type/Page")
    kb = out.stat().st_size // 1024
    print("wrote %s  (%d KB, %d slides, %d pages)" % (out, kb, n_slides, pages))
    if pages and pages > n_slides + 1:
        print("  WARNING: %d pages for %d slides + title -- a slide is "
              "overflowing onto a second page" % (pages, n_slides))
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2]))
