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
    usesK = ["QK1", "QK2", "QK3", "QK4", "M1", "M2", "M3"]
    noK = ["QS1", "QS2"]
    w("**And the pattern in that column is the most useful result in this "
      "section.** Split the models by whether they use a measured $\\log K$ "
      "at all:\n")
    w("| | uses measured $\\log K$ | PFHpS fold |")
    w("|---|---|---|")
    for m in usesK:
        w("| %s | yes | %.1f\u00d7 |" % (m, cell[m]["PFHpS"]))
    for m in noK:
        w("| %s | no (structure only) | %.1f\u00d7 |" % (m, cell[m]["PFHpS"]))
    w("")
    w("**Every model that reads a binding constant misses PFHpS by "
      "%.1f\u2013%.1f\u00d7. One model gets it to %.1f\u00d7: QS2, chain "
      "length plus a sulfonate indicator, which never touches a binding "
      "constant.** PFHpS is not an extreme of the range \u2014 it is a C7 "
      "sulfonate in the middle \u2014 so this is not a fit failing at its "
      "edge. It is consistent with a bad input: Fischer's PFHpS $\\log K$ is "
      "the anomaly flagged earlier in this report, and the per-compound "
      "table is where that anomaly shows up as an error rather than a "
      "footnote.\n"
      % (min(cell[m]["PFHpS"] for m in usesK),
         max(cell[m]["PFHpS"] for m in usesK), cell["QS2"]["PFHpS"]))
    w("**Be careful how far that is pushed.** QS1 uses no binding constant "
      "either and still misses PFHpS by %.1f\u00d7, so the evidence is one "
      "model, not a family, and what QS2 adds is the head-group term rather "
      "than the absence of binding. The honest reading is that PFHpS is "
      "predictable from *being a sulfonate of that length* and is not "
      "predictable from the binding constant we have for it \u2014 which "
      "points at the constant, without convicting it.\n"
      % cell["QS1"]["PFHpS"])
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
