"""Find numbers in hand-written prose that the code no longer produces.

Not a build gate -- an auditing tool. It reads every markdown file under
report/, strips any GENERATED block (those are correct by construction),
and then looks for numbers written in the formats this project uses for
MODEL OUTPUTS:

    $\\hat T = 0.1428        a fitted parameter
    1.5x  /  1.53 times     a fold error
    0.1154                  a per-compound T_i or f_u
    86% reabsorbed          1 - T-hat
    1969 d  /  5.39 y       a half-life target
    230 mL/kg               a volume of distribution

Each candidate is checked against every value the notebook currently
computes. A candidate that matches nothing is reported, with its line, so
a human can decide whether it is stale, a literature value this audit
does not know about, or a number about some other compound set.

It deliberately over-reports: a literature value quoted in prose looks
exactly like a model output. The useful output is the shortlist, not the
count. Run it after a build, so the generated blocks are current.

Run from tk_review/ :  python3 -I scripts/audit_hand_typed.py [file ...]
"""
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
REPORTS = HERE.parent / "report"


def strip_generated(text):
    """Blank generated blocks, keeping line numbers."""
    out, inside = [], False
    for ln in text.split("\n"):
        if re.match(r"\s*<!--\s*GENERATED:", ln):
            inside = True
        out.append("" if inside else ln)
        if re.match(r"\s*<!--\s*/GENERATED:", ln):
            inside = False
    return out


def computed(g):
    """Every number the notebook currently produces, as a flat set."""
    FIT, FIT_M, FIT_RYU = g["FIT"], g["FIT_M"], g["FIT_RYU"]
    fu_b, fu_m, fu_r = g["fu_binding"], g["fu_measured"], g["fu_ryu"]
    vd, t_half, LOGK = g["vd"], g["t_half"], g["LOGK_ALL"]
    tubular, gmean, median, fold = (g["tubular"], g["gmean"], g["median"],
                                    g["fold"])
    GFR, LN2 = g["GFR_HUMAN"], g["LN2"]
    vals = set()

    def add(x):
        if x is None:
            return
        try:
            x = float(x)
        except (TypeError, ValueError):
            return
        if x > 0:
            vals.add(x)

    for c in FIT:
        add(t_half(c))
        add(t_half(c) / 365.25)
        add(vd(c))
        add(fu_b(c))
        add(tubular(c, fu_b))
    for c in g["HUM_ALL"].index:
        add(g["HUM_ALL"].loc[c, "vd_mL_kg"])
        add(g["HUM_ALL"].loc[c, "t_half_d"])
    for c in LOGK:
        add(LOGK[c])
    for name, fu, pool in (("M1", fu_b, FIT), ("M2", fu_m, FIT_M),
                           ("M2R", fu_r, FIT_RYU)):
        Ti = {c: tubular(c, fu) for c in pool}
        That = gmean(Ti.values())
        add(That)
        add(1 - That)
        add(100 * (1 - That))
        f = {}
        for c in pool:
            add(Ti[c])
            add(fu(c))
            Tl = gmean([Ti[x] for x in pool if x != c])
            add(Tl)
            p = LN2 * vd(c) / (fu(c) * GFR * Tl)
            add(p)
            f[c] = fold(p, t_half(c))
            add(f[c])
        add(median(sorted(f.values())))
        add(max(f.values()))
        add(min(f.values()))
    for m, lst in g["SCORES"].items():
        for v in lst:
            add(v)
        add(median(sorted(lst)))
        add(max(lst))
    add(GFR)
    add(g["C_ALB_KG_L"])
    for c in FIT:
        add(LN2 * vd(c) / t_half(c))
    return vals


# (name, regex with one capturing group, how to read the group)
PATTERNS = [
    ("fitted T",   r"\\hat T\s*(?:=|is)\s*\$?(\d\.\d{2,5})", 1.0),
    ("fold error", r"(?<![\d.])(\d{1,3}\.\d)\s*(?:×|x)(?![\d])", 1.0),
    ("4-dp value", r"(?<![\d.])(0\.\d{4})(?![\d])", 1.0),
    ("reabsorbed", r"(\d{1,3}(?:\.\d)?)\s*(?:%|\\%)\s*(?:of what is "
                   r"filtered|reabsorbed)", 1.0),
    ("half-life d", r"(?<![\d.])(\d{2,5})\s*d\b", 1.0),
    ("half-life y", r"(?<![\d.])(\d\.\d{1,2})\s*y\b", 365.25),
    ("Vd",         r"(?<![\d.])(\d{2,4})\s*mL/kg", 1.0),
]

TOL = 0.015          # 1.5% -- generous, so rounding never reads as stale


def main(argv):
    from build_si_tables import namespace
    g = namespace()
    vals = sorted(computed(g))
    files = ([pathlib.Path(a) for a in argv]
             if argv else sorted(REPORTS.glob("*.md")))

    def known(x, scale):
        t = x * scale
        return any(abs(t - v) <= TOL * max(t, v) for v in vals)

    print("=" * 78)
    print("HAND-TYPED NUMBER AUDIT")
    print("=" * 78)
    print("  %d distinct values are currently computed by the notebook."
          % len(vals))
    print("  A candidate matching none of them within %.1f%% is listed."
          % (100 * TOL))
    print("  Over-reports by design: a literature value in prose looks the")
    print("  same as a model output. Read the shortlist, not the count.")
    print()

    grand = 0
    for f in files:
        if not f.exists():
            print("  (missing: %s)" % f)
            continue
        lines = strip_generated(f.read_text())
        hits = []
        for i, ln in enumerate(lines, 1):
            if not ln.strip() or ln.lstrip().startswith(("http", "|  DOI")):
                continue
            for name, pat, scale in PATTERNS:
                for m in re.finditer(pat, ln):
                    try:
                        x = float(m.group(1))
                    except ValueError:
                        continue
                    if not known(x, scale):
                        hits.append((i, name, m.group(0).strip(),
                                     ln.strip()[:88]))
        body = sum(1 for ln in lines if ln.strip())
        print("-" * 78)
        print("%-34s %4d body lines   %3d unmatched"
              % (f.name, body, len(hits)))
        if hits:
            seen = set()
            for i, name, tok, ctx in hits:
                k = (i, tok)
                if k in seen:
                    continue
                seen.add(k)
                print("   L%-5d %-12s %-12s %s" % (i, name, tok, ctx))
        grand += len(hits)
    print("-" * 78)
    print("TOTAL unmatched candidates: %d" % grand)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
