"""Impose a reading order on ALBUMIN_TK_TWO_MODELS.md.

The document accreted in the order the work happened, which is not the order
anyone wants to read it in. This splits it into its ## sections, reorders
them into seven parts, and inserts part dividers. It is idempotent: running
it again on the reordered file produces the same file.

Every section is carried verbatim, including its GENERATED markers, so
assemble_report.py still works afterwards. Run reorder FIRST, then assemble.

Run from tk_review/ :  python3 -I scripts/reorder_report.py
"""
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
REPORT = HERE.parent / "report" / "ALBUMIN_TK_TWO_MODELS.md"

# (part title, part standfirst, [section headings in order])
PARTS = [
    ("Part I — What this is and what it concludes",
     "The result first, then the equations it rests on and the rules the "
     "document holds itself to.",
     ["The answer, in one table",
      "The chain",
      "What each model is",
      "Model naming",
      "How a number gets into this document"]),
    ("Part II — The inputs, and why each one was chosen",
     "Four quantities go in: a binding constant, a volume of distribution, a "
     "clearance and a target half-life. Each section says where the number "
     "comes from and what was rejected.",
     ["The two unbound fractions",
      "Every source for every compound, side by side",
      "Where the binding data comes from",
      "Why Fischer, out of twenty studies",
      "Assay conditions in the binding literature",
      "Equation (4), and where the clearance comes from",
      "The half-life target: observed, not modelled",
      "Half-life, volume and clearance for every compound",
      "Every input that is not a binding conversion",
      "What is excluded, and why"]),
    ("Part III — The models, in order of complexity",
     "M0 fits nothing, M1 fits the kidney, M2 swaps the unbound fraction for "
     "a measured one, M3 splits the kidney term in two.",
     ["M0 — binding only, nothing fitted",
      "M1 — fit the kidney, keep the binding $f_u$",
      "M2 — the same model on a measured $f_u$",
      "M3 — split the lumped $T$",
      "Do sulfonates need their own $\\hat T$?",
      "Per-compound performance of every model",
      "Descriptors: what actually predicts a PFAS half-life"]),
    ("Part IV — Testing the binding input itself",
     "The model's one substantive input is a binding scale. These sections "
     "ask whether the right scale was chosen, whether pooling would be "
     "better, and what every other study in the collection would have given.",
     ["Was a single-study source the right call?",
      "The three candidate sources, head to head",
      "One source or the pooled database?",
      "Graft audit of every source",
      "Every compound with a binding constant: $f_u$ in full"]),
    ("Part V — How wrong is it, and where does it fail?",
     "Two compounds miss badly and the reasons are known. The fitted "
     "parameter is then pinned down three ways and the domain of validity "
     "is established.",
     ["The two remaining misses: PFHpA and PFNA",
      "Is the PFHpS miss Fischer's binding constant?",
      "How well is $\\hat T$ pinned down?",
      "Robustness, and the prediction interval",
      "External check, and the search for a held-out compound",
      "Forward prediction, and the model's domain"]),
    ("Part VI — Mechanism: what the fitted term is made of",
     "$T$ is a residual. These sections ask what physiology sits inside it, "
     "using routes of elimination and species comparison.",
     ["Reabsorption, cord blood and breast milk",
      "Maternal transfer: a lactation scenario, and a descriptor that fails",
      "Faecal elimination, from human bile: PFOS is 5% renal",
      "Species: binding is conserved, half-lives are not"]),
    ("Part VII — Conclusions, corrections and what is next",
     "",
     ["What this establishes",
      "The selection rule",
      "Corrections since the previous version",
      "Next",
      "Figures"]),
]


def norm(h):
    return re.sub(r"\s+", " ", h.strip().rstrip(":")).lower()


def main():
    text = REPORT.read_text()
    lines = text.split("\n")
    # split into preamble + {heading: body}
    idx = [i for i, ln in enumerate(lines) if ln.startswith("## ")]
    if not idx:
        print("no ## sections found")
        return 1
    preamble = "\n".join(lines[:idx[0]]).rstrip()
    # drop any part dividers from a previous run
    preamble = re.sub(r"\n+# Part [IV]+ —.*?(?=\n## |\Z)", "", preamble,
                      flags=re.S)
    blocks = {}
    order_seen = []
    for k, i in enumerate(idx):
        j = idx[k + 1] if k + 1 < len(idx) else len(lines)
        head = lines[i][3:].strip()
        if head.startswith("Part "):          # a divider from a previous run
            continue
        body = "\n".join(lines[i:j]).rstrip()
        # A previous run's part divider and its standfirst sit between two
        # '## ' headings, so they were being swept into the PRECEDING
        # section's body and then re-added -- which duplicated every
        # divider. Strip any trailing divider before storing the block.
        body = re.sub(r"\n+# Part [IVX]+ \u2014.*\Z", "", body, flags=re.S)
        blocks[norm(head)] = body.rstrip()
        order_seen.append(norm(head))

    out = [preamble, ""]
    used = set()
    missing = []
    for title, lead, heads in PARTS:
        out += ["", "# " + title, ""]
        if lead:
            out += [lead, ""]
        for hd in heads:
            key = norm(hd)
            if key not in blocks:
                missing.append(hd)
                continue
            out += [blocks[key], ""]
            used.add(key)
    left = [h for h in order_seen if h not in used]
    if left:
        out += ["", "# Part VIII — Not yet placed", ""]
        for h in left:
            out += [blocks[h], ""]
    REPORT.write_text("\n".join(out).rstrip() + "\n")
    print("placed %d sections into %d parts" % (len(used), len(PARTS)))
    if missing:
        print("LISTED BUT NOT FOUND (check the heading text):")
        for m in missing:
            print("   %s" % m)
    if left:
        print("FOUND BUT NOT LISTED -> parked in Part VIII:")
        for h in left:
            print("   %s" % h)
    return 0


if __name__ == "__main__":
    sys.exit(main())
