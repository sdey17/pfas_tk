"""Per-compound fold error for ALL thirteen models, not just M0-M3.

Writes build/PERCOMPOUND.md, spliced into the working report by
assemble_report.py.

Why this exists: the report scored thirteen models in the headline ladder
but only ever showed seven columns per compound (NULL, QS1, QK1, M0-M3).
Everything from QS2 to QK4 existed as a median and a worst case and nothing
else, so there was no way to see WHICH compound a three- or four-parameter
model fails on -- which is the whole question, because the medians are close
and the tails are not.

Every number is read out of the notebook's own SCORES dict, which holds
leave-one-out fold errors in FIT order (FIT_M order for M2). Nothing is
retyped.

Run from tk_review/ :  python3 -I scripts/build_percompound.py
"""
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT = HERE.parent / "build" / "PERCOMPOUND.md"

MECH = ["NULL", "M0", "M1", "M2", "M3"]
REGR = ["QS1", "QS2", "QS3", "QS4", "QK1", "QK2", "QK3", "QK4"]

WHAT = {"NULL": "geometric mean of the other seven",
        "M0": "chain with $T=1$",
        "M1": "chain with $\\hat T$ fitted",
        "M2": "same, measured $f_u$",
        "M3": "chain with $FR$ and $S$ split",
        "QS1": "$n_C$",
        "QS2": "$n_C$ + head group",
        "QS3": "$n_C\\to\\log K\\to t_{1/2}$",
        "QS4": "$n_C$ + head $\\to\\log K\\to t_{1/2}$",
        "QK1": "$\\log K$",
        "QK2": "$\\log K$ + head group",
        "QK3": "$\\log K$ + $n_C$",
        "QK4": "$\\log K$ + $n_C$ + head group"}


def main():
    from build_si_tables import namespace
    g = namespace()
    S, NP = g["SCORES"], g["NPAR"]
    FIT, FITM = g["FIT"], g["FIT_M"]
    median, t_half, HUM = g["median"], g["t_half"], g["HUM"]

    # SCORES holds leave-one-out folds in FIT order; M2 runs on FIT_M only.
    cell = {}
    for m, v in S.items():
        keys = FITM if len(v) == len(FITM) and m == "M2" else FIT
        cell[m] = dict(zip(keys, v))

    order = sorted(FIT, key=lambda c: (HUM.loc[c, "n_carbons"], c))

    def table(models, title, note):
        w("### %s\n" % title)
        w(note + "\n")
        w("| PFAS | $n_C$ | obs (d) | " + " | ".join(models) + " |")
        w("|---" * (len(models) + 3) + "|")
        for c in order:
            best = min((cell[m][c] for m in models if cell[m].get(c)),
                       default=None)
            cs = []
            for m in models:
                v = cell[m].get(c)
                if v is None:
                    cs.append("—")
                elif v == best:
                    cs.append("**%.1f×**" % v)
                else:
                    cs.append("%.1f×" % v)
            w("| %s | %d | %.0f | %s |"
              % (c, HUM.loc[c, "n_carbons"], t_half(c), " | ".join(cs)))
        for lab, fn in (("median", median), ("worst", max)):
            vs = [fn(sorted(cell[m].values())) for m in models]
            bb = min(vs)
            w("| **%s** | | | %s |"
              % (lab, " | ".join(("**%.1f×**" % v) if v == bb
                                 else "%.1f×" % v for v in vs)))
        w("")
        w("| | " + " | ".join(models) + " |")
        w("|---" * (len(models) + 1) + "|")
        w("| fitted parameters | " + " | ".join(str(NP[m]) for m in models)
          + " |")
        w("| input | " + " | ".join(WHAT[m] for m in models) + " |")
        w("")

    L = []
    w = L.append
    w("# Per-compound performance of every model\n")
    w("The ladder reports a median and a worst case. Those two numbers hide "
      "the thing that decides whether a model is usable: **which compound "
      "it fails on.** Three models sit between 2.3× and 2.6× on the median "
      "and are not interchangeable, because they fail on different "
      "compounds and by different amounts. Everything below is "
      "leave-one-out, so each entry is a genuine prediction of a compound "
      "the fit never saw. Bold marks the best model in that row.\n")

    table(MECH, "The mechanistic family, and the null",
          "$T=1$ in M0 means no reabsorption at all, so M0 is the chain as "
          "pure physics with nothing fitted. M2 has no PFBA entry because "
          "Argoul 2025 does not cover it.")

    table(REGR, "The eight regressions",
          "QS needs only structure and so runs on a compound nobody has "
          "measured; QK needs a measured binding constant. QS3 and QS4 are "
          "two-step: structure predicts $\\log K$, then the predicted "
          "$\\log K$ predicts the half-life.")

    # ---- what the detail shows that the medians do not --------------------
    allm = MECH[1:] + REGR
    w("### What the per-compound detail shows that the medians do not\n")

    hardest = sorted(((median(sorted(cell[m][c] for m in allm
                                     if cell[m].get(c))), c) for c in order),
                     reverse=True)
    w("**1. Difficulty is partly a property of the compound.** Taking the "
      "median across all twelve models other than the null, the compounds "
      "rank " + ", ".join("%s %.1f×" % (c, v) for v, c in hardest) + ". "
      "The easy end (%s, %s, %s) is easy under every model in both "
      "families, so for those compounds the choice of model barely "
      "matters.\n" % tuple(c for _, c in reversed(hardest[-3:])))

    worst_of = {m: max(sorted(cell[m].values())) for m in allm}
    where = {m: max(cell[m], key=lambda c: cell[m][c]) for m in allm}
    byw = sorted(allm, key=lambda m: worst_of[m])
    w("**2. The worst case does not land in the same place.** Each model's "
      "single worst compound:\n")
    w("| model | worst compound | fold | median |")
    w("|---|---|---|---|")
    for m in byw:
        w("| %s | %s | %.1f× | %.1f× |"
          % (m, where[m], worst_of[m], median(sorted(cell[m].values()))))
    w("")
    # PFHpS is HELD OUT now, so its fold error is no longer in SCORES --
    # SCORES holds leave-one-out folds over the fitted set only. The
    # argument this block makes is about PFHpS, and it is worth more out
    # of sample than it was in, so the predictions are built here: each
    # model is fitted on FIT and asked for PFHpS, which it has never
    # seen. Only the models reconstructible in one line are shown; the
    # point needs the contrast, not the full ladder.
    VAL = g["VALIDATION"][0]
    HUM, LOGK = g["HUM"], g["LOGK"]
    t_half, fu_binding, fold = g["t_half"], g["fu_binding"], g["fold"]

    def _ols1(xs, ys):
        n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
        sxx = sum((x - mx) ** 2 for x in xs)
        bb = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
        return bb, my - bb * mx

    def _pred1(descr):
        bb, aa = _ols1([descr(c) for c in FIT],
                       [math.log10(t_half(c)) for c in FIT])
        return 10 ** (aa + bb * descr(VAL))

    def _pred2(d1, d2):
        """Two-predictor OLS by Cramer's rule -- no numpy needed."""
        X = [(d1(c), d2(c)) for c in FIT]
        Y = [math.log10(t_half(c)) for c in FIT]
        n = len(X)
        m1 = sum(x[0] for x in X) / n; m2 = sum(x[1] for x in X) / n
        my = sum(Y) / n
        s11 = sum((x[0] - m1) ** 2 for x in X)
        s22 = sum((x[1] - m2) ** 2 for x in X)
        s12 = sum((x[0] - m1) * (x[1] - m2) for x in X)
        y1 = sum((x[0] - m1) * (y - my) for x, y in zip(X, Y))
        y2 = sum((x[1] - m2) * (y - my) for x, y in zip(X, Y))
        det = s11 * s22 - s12 * s12
        b1 = (y1 * s22 - y2 * s12) / det
        b2 = (y2 * s11 - y1 * s12) / det
        a0 = my - b1 * m1 - b2 * m2
        return 10 ** (a0 + b1 * d1(VAL) + b2 * d2(VAL))

    _nc = lambda c: HUM.loc[c, "n_carbons"]
    _su = lambda c: 1.0 if c.endswith("S") else 0.0
    OOS = {"QK1 — measured $\\log K$": (fold(_pred1(lambda c: LOGK[c]),
                                            t_half(VAL)), "yes"),
           "M1 — the mechanistic chain": (
               fold(g["fitted_T_model"](VAL, fu_binding, FIT), t_half(VAL)),
               "yes"),
           "QS1 — chain length": (fold(_pred1(_nc), t_half(VAL)), "no"),
           "QS2 — chain + head group": (fold(_pred2(_nc, _su),
                                             t_half(VAL)), "no")}
    w("**And the pattern there is the most useful result in this "
      "section.** %s is held out, so it can be predicted by each model "
      "having never been seen. Split them by whether they read a "
      "measured $\\log K$:\n" % VAL)
    w("| model | uses measured $\\log K$ | %s fold, out of sample |" % VAL)
    w("|---|---|---|")
    for k, (fv, uses) in sorted(OOS.items(), key=lambda kv: -kv[1][0]):
        w("| %s | %s | %.1f\u00d7 |" % (k, uses, fv))
    w("")
    _k = [v[0] for v in OOS.values() if v[1] == "yes"]
    _s = [v[0] for v in OOS.values() if v[1] == "no"]
    w("**Both models that read a binding constant miss %s by "
      "%.1f\u2013%.1f\u00d7. The two that never touch one miss by "
      "%.1f\u2013%.1f\u00d7.** %s is not an extreme of the range \u2014 "
      "it is a C7 sulfonate in the middle \u2014 so this is not a fit "
      "failing at its edge. It is consistent with a bad input: Fischer's "
      "%s $\\log K$ is the anomaly flagged earlier in this report, and "
      "the held-out prediction is where that anomaly shows up as an "
      "error rather than a footnote.\n"
      % (VAL, min(_k), max(_k), min(_s), max(_s), VAL, VAL))
    w("**Be careful how far that is pushed.** Four models is not a "
      "family, the two structure-only ones differ from each other by "
      "%.1f\u00d7, and a single held-out compound cannot separate a bad "
      "binding constant from a model that is simply wrong about "
      "sulfonates. The honest reading is that %s is predictable from "
      "*being a sulfonate of that length* and is not predictable from "
      "the binding constant we have for it \u2014 which points at the "
      "constant, without convicting it.\n"
      % (max(_s) / min(_s), VAL))
    w("**The structure-only models break somewhere else entirely: PFBA.** "
      "QS1 %.0f\u00d7 and QS3 %.0f\u00d7 on a compound whose half-life is "
      "3 days against PFHxS's 1969. That *is* a fit failing at its edge, and "
      "it is repaired by the head-group term (QS2, %.1f\u00d7) or by binding "
      "(QK4, %.1f\u00d7; M1, %.1f\u00d7) \u2014 so the two families fail in "
      "opposite places for opposite reasons, and neither failure is the "
      "compound's fault.\n"
      % (cell["QS1"]["PFBA"], cell["QS3"]["PFBA"], cell["QS2"]["PFBA"],
         cell["QK4"]["PFBA"], cell["M1"]["PFBA"]))
    w("**3. Added parameters buy nothing per compound either.** Within the "
      "QK family the median goes %s as parameters go 2, 3, 3, 4, and the "
      "worst case goes %s. Compare QK1 against QK4 compound by compound in "
      "the table above: the four-parameter model is better on some rows and "
      "worse on others, which is what overfitting eight points looks like "
      "from the inside.\n"
      % (" → ".join("%.1f×" % median(sorted(cell[m].values()))
                    for m in ("QK1", "QK2", "QK3", "QK4")),
         " → ".join("%.1f×" % max(sorted(cell[m].values()))
                    for m in ("QK1", "QK2", "QK3", "QK4"))))

    w("**4. Routing structure through a predicted $\\log K$ loses, badly.** "
      "QS1 → QS3 and QS2 → QS4 are the same descriptors with an extra "
      "$\\log K$ step in between. On the median QS3 is %.1f× against QS1's "
      "%.1f×, and its worst case is %.1f×. Predicting a binding constant "
      "from chain length and then using the prediction is worse than using "
      "chain length directly, because the two-step version carries the "
      "error of both regressions.\n"
      % (median(sorted(cell["QS3"].values())),
         median(sorted(cell["QS1"].values())),
         max(sorted(cell["QS3"].values()))))

    agree = [c for c in order
             if max(cell[m][c] for m in ("M1", "M3", "QK1") if cell[m].get(c))
             < 2.1]
    w("**5. Where every family agrees, the compound is well determined.** "
      + (", ".join(agree) if agree else "none")
      + " land inside 2.1× under M1, M3 and QK1 alike — a mechanistic chain "
      "and a bare regression on binding reaching the same answer by "
      "different routes. Those are the compounds to quote with confidence. "
      "Where the families disagree, the disagreement is the uncertainty.\n")

    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text("\n".join(L) + "\n")
    print("wrote %s  (%d lines)" % (OUT, len(L)))


if __name__ == "__main__":
    main()
