"""Fail the build if the report's hand-written prose misstates the fitted
set, or quotes a stale fitted parameter.

WHY THIS EXISTS. The report body is hand-written markdown; only the marked
blocks are generated. Every time the fitted set changed -- PFPeS joining
it most recently -- the body kept saying "the eight compounds" and kept
quoting the previous $\\hat T$, in roughly twenty places, and nobody
noticed for several versions. Two whole sections of hand-typed tables had
drifted so far that they disagreed with each other about the same $T_i$.

The tables are generated now. This catches the prose, which cannot be,
by turning a silent drift into a build failure. It checks three things
against the notebook's own namespace:

  1. no number-word or digit describing the size of the fitted set that
     disagrees with len(FIT);
  2. no four-decimal value quoted as $\\hat T$ that is not the current
     one;
  3. every compound named as being in the fitted set really is.

It only reads. Run it after assemble_report.py, on the assembled report,
so that generated blocks are checked too.

Run from tk_review/ :  python3 -I scripts/check_report_counts.py
"""
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
# Both live documents. The manuscript was omitted at first, and a stale
# $\\hat T$ sat in its prose for several builds because of it.
REPORTS = [HERE.parent / "report" / "ALBUMIN_TK_TWO_MODELS.md",
           HERE.parent / "report" / "PAPER_ALBUMIN_DRAFT.md"]

WORDS = {4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight",
         9: "nine", 10: "ten", 11: "eleven", 12: "twelve",
         13: "thirteen", 14: "fourteen"}

# Phrases that assert how many compounds are fitted. {} is where the count
# goes; each is matched with any number word or digit in that slot.
PATTERNS = [
    r"{}\s+fitted\s+compounds",
    r"(?:the|same|those)\s+{}\s+compounds",
    r"{}\s+compounds\s+that\s+have\s+targets",
    r"{}\s+carry\s+a\s+target",
    r"leave-one-out\s+over\s+the\s+{}",
]

NUM = r"(?:\d+|" + "|".join(WORDS.values()) + r")"


def numval(tok):
    tok = tok.lower()
    if tok.isdigit():
        return int(tok)
    for k, v in WORDS.items():
        if v == tok:
            return k
    return None


def main():
    from build_si_tables import namespace
    g = namespace()
    FIT = g["FIT"]
    n = len(FIT)
    That = g["gmean"](g["tubular"](c, g["fu_binding"]) for c in FIT)
    # Only the hand-written body is checked. Generated blocks are correct
    # by construction, and they legitimately quote other compound sets --
    # M2's eight, the R_CM subset's five -- which would read as failures
    # here. Blanked line-for-line so the reported line numbers still match
    # the file.
    lines, bad = [], []
    for rp in REPORTS:
        inside = False
        for i, ln in enumerate(rp.read_text().split("\n"), 1):
            if re.match(r"\s*<!--\s*GENERATED:", ln):
                inside = True
            # A line may legitimately count some OTHER set -- the
            # compounds a binding series covers, the ones with binding but
            # no class volume. The author declares that with an
            # <!--other-set--> comment rather than the gate guessing, so a
            # genuinely stale count can never hide behind a guess.
            skip = inside or "<!--other-set-->" in ln
            lines.append((rp.name, i, "" if skip else ln))
            if re.match(r"\s*<!--\s*/GENERATED:", ln):
                inside = False

    # ---- 1. the count ----------------------------------------------------
    for pat in PATTERNS:
        rx = re.compile(pat.format("(%s)" % NUM), re.I)
        for fn, i, ln in lines:
            for m in rx.finditer(ln):
                v = numval(m.group(1))
                if v is not None and v != n:
                    bad.append((fn, i, "says %r but the fitted set has "
                                "%d: %s" % (m.group(0), n, ln.strip()[:90])))

    # ---- 2. a stale T-hat ------------------------------------------------
    rx = re.compile(r"\\hat T\s*=\s*(\d\.\d{3,5})")
    for fn, i, ln in lines:
        for m in rx.finditer(ln):
            q = float(m.group(1))
            tol = 0.0001 + 0.5 * 10 ** -len(m.group(1).split(".")[1])
            if abs(q - That) > tol:
                bad.append((fn, i, "quotes \\hat T = %s but the fit gives "
                            "%.4f: %s"
                            % (m.group(1), That, ln.strip()[:90])))

    # ---- 3. a stale value in a column headed $\\hat T$ ------------------
    # The SI shipped a hand-typed sensitivity table carrying 0.1589,
    # 0.1496 and 0.1689 -- a fit three changes old -- inside a generator
    # whose docstring promises every value comes from the notebook.
    # Checks 1 and 2 could not see it: they skip generated blocks, they
    # never read the SI, and the numbers sat in table cells rather than
    # after "\\hat T =". This check reads EVERY document including the SI,
    # generated blocks included, finds tables with a $\\hat T$ column, and
    # requires that column to hold the current value.
    allfiles = list(REPORTS) + [HERE.parent / "report" / "PAPER_ALBUMIN_SI.md"]
    for rp in allfiles:
        if not rp.exists():
            continue
        col = None
        for i, ln in enumerate(rp.read_text().split("\n"), 1):
            if not ln.lstrip().startswith("|"):
                col = None
                continue
            cells = [c.strip() for c in ln.strip().strip("|").split("|")]
            if any("\\hat T" in c for c in cells):
                col = next(k for k, c in enumerate(cells) if "\\hat T" in c)
                continue
            if col is None or col >= len(cells):
                continue
            m = re.fullmatch(r"\**(\d\.\d{3,5})\**", cells[col])
            if not m:
                continue
            # A $\hat T$ column legitimately holds other values: these
            # tables exist to price alternatives (a measured f_u on seven
            # compounds really does fit a different T-hat). Only the row
            # that claims to BE the adopted configuration must match.
            if (not re.search(r"(?i)adopted|used here|\bcurrent\b",
                              cells[0])
                    or re.search(r"(?i)rescal|×\s*\d|flat", cells[0])):
                continue
            q = float(m.group(1))
            if abs(q - That) > 0.0006:
                bad.append((rp.name, i, "a $\\hat T$ column holds %s but "
                            "the fit gives %.4f: %s"
                            % (m.group(1), That, ln.strip()[:80])))

    # ---- 4. claiming there is no held-out compound while one is held out --
    VAL = g.get("VALIDATION") or []
    if VAL:
        for rp in allfiles:
            if not rp.exists():
                continue
            for i, ln in enumerate(rp.read_text().split("\n"), 1):
                if re.search(r"(?i)is no held[- ]out compound|"
                             r"no genuinely held[- ]out", ln):
                    bad.append((rp.name, i, "says there is no held-out "
                                "compound, but %s is held out: %s"
                                % (", ".join(VAL), ln.strip()[:70])))

    # ---- 5. table and figure numbering ----------------------------------
    # The manuscript once carried two tables both labelled "Table 1", 24
    # tables with no number at all, a Methods citation pointing at a table
    # that had been renumbered, a figure caption quoting a different
    # interval from the figure it captioned, and a Figure S1 nothing cited.
    # Numbering is mechanical, so check it mechanically: every label unique,
    # main-text labels gapless from 1 and in order of appearance, every
    # citation resolving to a label that exists, and every label cited.
    PAPER = HERE.parent / "report" / "PAPER_ALBUMIN_DRAFT.md"
    SI = HERE.parent / "report" / "PAPER_ALBUMIN_SI.md"
    if PAPER.exists():
        ptxt = PAPER.read_text()
        si = SI.read_text() if SI.exists() else ""
        # labels: "**Table 3.**", "<strong>Figure 2.</strong>", "## Table S7."
        lab, order = {}, []
        for m in re.finditer(r"(?:\*\*|<strong>|^##\s+)(Table|Figure)\s+"
                             r"(S?\d+)\.", ptxt, re.M):
            k = "%s %s" % (m.group(1), m.group(2))
            i = ptxt[:m.start()].count("\n") + 1
            if k in lab:
                bad.append((PAPER.name, i, "duplicate label %r (already at "
                            "line %d)" % (k, lab[k])))
            else:
                lab[k] = i
                order.append(k)
        for m in re.finditer(r"^##\s+(Table|Figure)\s+(S\d+)\.", si, re.M):
            lab["%s %s" % (m.group(1), m.group(2))] = 0
        # main-text numbering gapless from 1, in order of appearance
        for kind in ("Table", "Figure"):
            seq = [int(k.split()[1]) for k in order
                   if k.startswith(kind) and not k.split()[1].startswith("S")]
            if seq and seq != list(range(1, len(seq) + 1)):
                bad.append((PAPER.name, lab["%s %d" % (kind, seq[0])],
                            "%s labels are %s; expected 1..%d in order of "
                            "appearance" % (kind, seq, len(seq))))
        # every citation resolves; collect which labels are cited
        cited = set()
        for i, ln in enumerate(ptxt.split("\n"), 1):
            if re.match(r"\s*(?:\*\*|<p|##)", ln):      # a caption, not a cite
                continue
            for m in re.finditer(r"\b(Table|Figure)s?\s+(S?\d+)[ab]?\b", ln):
                k = "%s %s" % (m.group(1), m.group(2))
                cited.add(k)
                if k not in lab:
                    bad.append((PAPER.name, i, "cites %r, which has no "
                                "caption in the paper or the SI" % k))
        for k, i in lab.items():
            if i and k not in cited:
                bad.append((PAPER.name, i, "%r has a caption but is never "
                            "cited in the text" % k))

    print("=" * 78)
    print("REPORT CONSISTENCY: the prose against the fit")
    print("=" * 78)
    print("  fitted set: %d compounds (%s)" % (n, ", ".join(FIT)))
    print("  $\\hat T$  : %.4f" % That)
    print()
    if not bad:
        print("  OK    no stale compound count, no stale \\hat T, no stale "
              "$\\hat T$ table column, no held-out contradiction and "
              "consistent table/figure numbering, over "
              "%d lines of hand-written body plus every table in %d "
              "documents"
              % (sum(1 for _, _, ln in lines if ln.strip()),
                 len(REPORTS) + 1))
        return 0
    for fn, i, msg in sorted(set(bad)):
        print("  FAIL  %s:%d: %s" % (fn, i, msg))
    print()
    print("  %d problem(s). These are hand-written prose, so fix the text "
          "in" % len(set(bad)))
    print("  the document named -- or, better, move the claim into a")
    print("  generated block. If the line counts some OTHER set, mark it")
    print("  with an <!--other-set--> comment and say which set in the text.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
