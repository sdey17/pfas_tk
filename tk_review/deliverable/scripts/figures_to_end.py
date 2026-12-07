"""Move every figure in a markdown document to a figure section at the end.

Each figure gets one page: image plus caption, nothing else. In the body the
image is replaced by a parenthetical cross-reference, so the prose runs
continuously instead of being broken by a page-height image.

    python3 -I scripts/figures_to_end.py report/FOO.md [report/BAR.md ...]

Idempotent: a document already carrying <div class="figpage"> is left alone.
"""
import pathlib
import re
import sys

IMG = re.compile(r"^!\[([^\]]*)\]\(([^)]+)\)\s*$", re.M)


def convert(path):
    p = pathlib.Path(path)
    s = p.read_text()
    if 'class="figpage"' in s:
        return "already converted"
    blocks = s.split("\n\n")
    figs, out = [], []
    for b in blocks:
        m = IMG.match(b.strip())
        if not m:
            out.append(b)
            continue
        figs.append([m.group(2), None])          # [src, caption]
        out.append("@@FIGREF%d@@" % len(figs))
    # an italic paragraph immediately after an image is that image's caption
    for i, b in enumerate(out):
        if not b.startswith("@@FIGREF"):
            continue
        n = int(b[8:-2])
        nxt = out[i + 1].strip() if i + 1 < len(out) else ""
        if nxt.startswith("*") and nxt.endswith("*") and not nxt.startswith("**"):
            figs[n - 1][1] = nxt.strip("*").strip()
            out[i + 1] = "@@DROP@@"
    out = [b for b in out if b != "@@DROP@@"]

    # the body keeps a cross-reference where each figure was
    for i, b in enumerate(out):
        if b.startswith("@@FIGREF"):
            out[i] = "*(Figure %s, at end.)*" % b[8:-2]
    body = "\n\n".join(out).rstrip()

    # a document may already list its figure legends; keep that list and put
    # the plates after it rather than duplicating the captions
    pages = []
    for i, (src, cap) in enumerate(figs, 1):
        pages.append('<div class="figpage">\n\n![](%s)\n\n<p class="cap">'
                     "<strong>Figure %d.</strong> %s</p>\n\n</div>"
                     % (src, i, cap or ""))
    tail = "\n\n" + "\n\n".join(pages) + "\n"
    if "\n## Figures\n" not in body:
        tail = "\n\n## Figures\n" + tail
    p.write_text(body + tail)
    return "%d figures moved to the end" % len(figs)


if __name__ == "__main__":
    for f in sys.argv[1:]:
        print("%-40s %s" % (f, convert(f)))
