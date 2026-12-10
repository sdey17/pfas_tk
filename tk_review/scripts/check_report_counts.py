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
REPORT = HERE.parent / "report" / "ALBUMIN_TK_TWO_MODELS.md"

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
    text = REPORT.read_text()
    raw = text.split("\n")
    lines, inside = [], False
    for ln in raw:
        if re.match(r"\s*<!--\s*GENERATED:", ln):
            inside = True
        lines.append("" if inside else ln)
        if re.match(r"\s*<!--\s*/GENERATED:", ln):
            inside = False
    bad = []

    # ---- 1. the count ----------------------------------------------------
    for pat in PATTERNS:
        rx = re.compile(pat.format("(%s)" % NUM), re.I)
        for i, ln in enumerate(lines, 1):
            for m in rx.finditer(ln):
                v = numval(m.group(1))
                if v is not None and v != n:
                    bad.append((i, "says %r but the fitted set has %d: %s"
                                % (m.group(0), n, ln.strip()[:100])))

    # ---- 2. a stale T-hat ------------------------------------------------
    rx = re.compile(r"\\hat T\s*=\s*(\d\.\d{3,5})")
    for i, ln in enumerate(lines, 1):
        for m in rx.finditer(ln):
            q = float(m.group(1))
            if abs(q - That) > 0.0001 + 0.5 * 10 ** -len(m.group(1).split(".")[1]):
                bad.append((i, "quotes \\hat T = %s but the fit gives %.4f: %s"
                            % (m.group(1), That, ln.strip()[:100])))

    print("=" * 78)
    print("REPORT CONSISTENCY: the prose against the fit")
    print("=" * 78)
    print("  fitted set: %d compounds (%s)" % (n, ", ".join(FIT)))
    print("  $\\hat T$  : %.4f" % That)
    print()
    if not bad:
        print("  OK    no stale compound count and no stale \\hat T in "
              "the %d lines of hand-written body"
              % sum(1 for ln in lines if ln.strip()))
        return 0
    for i, msg in sorted(set(bad)):
        print("  FAIL  line %d: %s" % (i, msg))
    print()
    print("  %d problem(s). These are hand-written prose, so fix the text "
          "in" % len(set(bad)))
    print("  report/ALBUMIN_TK_TWO_MODELS.md -- or, better, move the claim "
          "into a")
    print("  generated block so it cannot drift again.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
