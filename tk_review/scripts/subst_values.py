"""Keep numbers that live inside sentences from going stale.

A generated block fixes a table. It cannot fix an abstract, where the
numbers are woven into prose: "improved the median fold error from 4.2x to
2.3x" is a sentence, not a table, and that sentence in the manuscript was
two fitted compounds out of date.

So prose numbers are marked in place:

    the median fold error from <!--v:QS1_median-->3.90×<!--/v--> to
    <!--v:QK1_median-->2.03×<!--/v-->

This script replaces whatever sits between each pair of markers with the
current value. It is idempotent -- the markers survive, so the next build
substitutes again -- and the text stays readable and editable where it is,
with no separate source file to remember to edit.

The markers are HTML comments, so pandoc drops them from the PDF.

An unknown key is an error, not a silent skip: a typo in a marker would
otherwise freeze a number forever, which is the failure this exists to
prevent. Run it after assemble_report.py so generated blocks are current;
spans inside a generated block are left alone, since that block is
rewritten from scratch anyway.

Run from tk_review/ :  python3 -I scripts/subst_values.py
"""
import math
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
TARGETS = [HERE.parent / "report" / "PAPER_ALBUMIN_DRAFT.md",
           HERE.parent / "report" / "ALBUMIN_TK_TWO_MODELS.md"]

SPAN = re.compile(r"(<!--v:([A-Za-z0-9_]+)-->)(.*?)(<!--/v-->)", re.S)


def values(g):
    """Every named quantity the prose is allowed to quote."""
    from build_si_tables import sigma_logT
    from tdist import t_crit
    FIT, SCORES = g["FIT"], g["SCORES"]
    median, gmean, fold = g["median"], g["gmean"], g["fold"]
    tubular, fu_binding = g["tubular"], g["fu_binding"]
    vd, t_half = g["vd"], g["t_half"]
    GFR, LN2 = g["GFR_HUMAN"], g["LN2"]
    n = len(FIT)
    Ti = {c: tubular(c, fu_binding) for c in FIT}
    That = gmean(Ti.values())
    sigma, _ = sigma_logT(g)
    se = sigma / math.sqrt(n)
    tq = t_crit(n - 1)

    v = {}
    for m, lst in SCORES.items():
        v["%s_median" % m] = "%.2f×" % median(sorted(lst))
        v["%s_worst" % m] = "%.2f×" % max(lst)
        v["%s_n" % m] = "%d" % len(lst)
    v["n_fit"] = "%d" % n
    v["n_fit_word"] = {7: "seven", 8: "eight", 9: "nine", 10: "ten",
                       11: "eleven", 12: "twelve"}.get(n, str(n))
    v["fit_list"] = ", ".join(FIT)
    v["That"] = "%.4f" % That
    v["That_2dp"] = "%.2f" % That
    v["reabsorbed_pct"] = "%.0f%%" % (100 * (1 - That))
    v["sigma"] = "%.4f" % sigma
    v["sigma_3dp"] = "%.3f" % sigma
    v["se_That"] = "%.4f" % se
    v["t_quantile"] = "%.3f" % tq
    v["That_ci"] = ("%.3f–%.3f" % (That * 10 ** (-tq * se),
                                   That * 10 ** (tq * se)))
    v["pred_interval"] = "×/÷ %.1f" % g["K95"]
    v["K95"] = "%.1f" % g["K95"]
    v["variance_share_scatter"] = "%.0f%%" % (100 * n / (n + 1.0))
    v["variance_share_That"] = "%.0f%%" % (100 / (n + 1.0))
    v["Ti_span"] = "%.0f-fold" % (max(Ti.values()) / min(Ti.values()))
    v["t_half_span"] = "%.0f-fold" % (max(t_half(c) for c in FIT)
                                      / min(t_half(c) for c in FIT))
    v["t_half_lo"] = "%.0f d" % min(t_half(c) for c in FIT)
    v["t_half_hi"] = "%.0f d" % max(t_half(c) for c in FIT)
    v["GFR"] = "%.0f" % GFR
    # M1 and M2 on the compounds they share, which is the only like-for-like
    # comparison of the two f_u routes.
    FITM = g["FIT_M"]
    f1m = {}
    for c in FITM:
        Tl = gmean([Ti[x] for x in FITM if x != c])
        f1m[c] = fold(LN2 * vd(c) / (fu_binding(c) * GFR * Tl), t_half(c))
    v["M1_median_on_M2_set"] = "%.2f×" % median(sorted(f1m.values()))
    v["M1_M2_median_gap"] = ("%.2f×" % abs(median(sorted(f1m.values()))
                                           - median(sorted(SCORES["M2"]))))
    return v


def main(argv):
    from build_si_tables import namespace
    g = namespace()
    v = values(g)
    files = [pathlib.Path(a) for a in argv] or TARGETS
    bad, total, changed = [], 0, 0

    print("=" * 78)
    print("PROSE VALUE SUBSTITUTION")
    print("=" * 78)
    print("  %d named values available" % len(v))
    for f in files:
        if not f.exists():
            print("  (missing: %s)" % f)
            continue
        text = f.read_text()
        hits = [0, 0]

        def repl(m):
            open_, key, old, close = m.groups()
            hits[0] += 1
            if key not in v:
                bad.append((f.name, key))
                return m.group(0)
            new = v[key]
            if old != new:
                hits[1] += 1
            return open_ + new + close

        text2 = SPAN.sub(repl, text)
        total += hits[0]
        changed += hits[1]
        if text2 != text:
            f.write_text(text2)
        print("  %-34s %3d spans, %3d updated" % (f.name, hits[0], hits[1]))
    if bad:
        print()
        for name, key in sorted(set(bad)):
            print("  FAIL  %s: unknown value name %r" % (name, key))
        print()
        print("  Known names: %s" % ", ".join(sorted(v)))
        return 1
    print("  OK    %d spans resolved, %d changed" % (total, changed))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
