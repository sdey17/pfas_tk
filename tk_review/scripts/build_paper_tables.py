"""The manuscript's quantitative tables, generated.

PAPER_ALBUMIN_DRAFT.md was the last live document with no generated
content at all: 1030 lines of hand-typed prose that nothing in the build
checked. Its ladder table, drop-one table, variance shares, forward
predictions and PFHpS target sensitivity were all on the eight-compound
fit, and so was its abstract.

Five files, each spliced into both the manuscript and the working report
wherever the matching marker appears:

    LADDER_TABLE.md        every model, median / worst / n / parameters
    DROPONE_TABLE.md       refit on n-1 and rescore, for each compound
    VARIANCE_TABLE.md      what sets the prediction interval's width
    FORWARD_TABLE.md       predictions for compounds that entered no fit
    PFHPS_TARGET_TABLE.md  the adopted PFHpS target against the rejected one

sigma comes from sigma_logT() in build_si_tables, the one shared
definition, so these cannot disagree with Table S1 or with the report's
uncertainty section.

Run from tk_review/ :  python3 -I scripts/build_paper_tables.py
"""
import math
import pathlib
import re
import statistics as st
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
BUILD = HERE.parent / "build"

# Ordered worst to best on the median, which is how the ladder reads.
WHAT = {
    "NULL": ("one number for all", "—"),
    "M0": ("$f_u\\cdot$GFR, no reabsorption", "$\\log K$, $V_d$"),
    "M1": ("binding $f_u$, $\\hat T$ fitted", "$\\log K$, $V_d$"),
    "M2": ("measured $f_u$, $\\hat T$ fitted", "measured $f_u$, $V_d$"),
    "M3": ("binding $f_u$, $FR$ + $S$ split", "$\\log K$, $V_d$"),
    "QK1": ("$\\log K$", "$\\log K$"),
    "QK2": ("$\\log K$ + head group", "$\\log K$"),
    "QK3": ("$\\log K$ + chain length", "$\\log K$"),
    "QK4": ("$\\log K$ + chain + head group", "$\\log K$"),
    "QS1": ("chain length", "structure"),
    "QS2": ("chain length + head group", "structure"),
    "QS3": ("chain $\\to \\log K \\to t_{1/2}$", "structure"),
    "QS4": ("chain + head $\\to \\log K \\to t_{1/2}$", "structure"),
}


def main():
    from build_si_tables import namespace, sigma_logT
    from tdist import t_crit
    g = namespace()
    FIT = g["FIT"]
    SCORES, NPAR = g["SCORES"], g["NPAR"]
    median, gmean, fold = g["median"], g["gmean"], g["fold"]
    tubular, fu_binding, vd, t_half = (g["tubular"], g["fu_binding"],
                                       g["vd"], g["t_half"])
    GFR, LN2 = g["GFR_HUMAN"], g["LN2"]
    CLASSES, IN_DOMAIN, OBS = g["CLASSES"], g["IN_DOMAIN"], g["OBS"]
    LOGK_ALL, C_ALB = g["LOGK_ALL"], g["C_ALB_KG_L"]
    VD_PFCA, VD_PFSA = g["VD_PFCA"], g["VD_PFSA"]
    K95, T_FWD = g["K95"], g["T_FWD"]
    n = len(FIT)
    sigma, _ = sigma_logT(g)
    BUILD.mkdir(exist_ok=True)

    def write(name, lines):
        (BUILD / name).write_text("\n".join(lines) + "\n")
        return len(lines)

    stats = {m: (median(sorted(v)), max(v), len(v))
             for m, v in SCORES.items()}
    full = [m for m in stats if stats[m][2] == n]
    best = min(full, key=lambda m: stats[m][0])
    # Rows on fewer compounds are not comparable on the median, so they are
    # never declared best; any tie with one is reported as a tie.
    ties = [m for m in stats
            if m != best and abs(stats[m][0] - stats[best][0]) < 0.005]

    # ---- 0. the fitted set ----------------------------------------------
    # The manuscript's Table 1 was hand-typed and had fallen two revisions
    # behind: PFPeS was missing entirely, PFBA still carried the pre-
    # Allendorf log K of 2.33 with the f_u that follows from it, and three
    # of the volumes were the superseded class defaults.
    VD, PHG = g["VD"], g["PHG"]
    SULF = {c for c in FIT if c.endswith("S")}
    kinds = set()
    for c in FIT:
        pv = str(VD.loc[c, "provenance"]).split(".")[0].lower()
        kinds.add("single-subject" if "n=1" in pv
                  else "fitted" if pv.startswith("fitted")
                  else "primate surrogate" if "surrogate" in pv
                  else "class default")
    I = ["# The fitted set\n",
         "Every input with its source. $V_d$ provenance is stated because "
         "the volumes come from %s kinds of estimate: %s.\n"
         % ({1: "one", 2: "two", 3: "three"}.get(len(kinds), len(kinds)),
            ", ".join(sorted(kinds))),
         "| PFAS | $n_C$ | class | $t_{1/2}$ (d) | half-life source | "
         "$V_d$ (mL/kg) | $V_d$ source | $\\log K$ | $f_u$ |",
         "|---|---|---|---|---|---|---|---|---|"]
    for c in sorted(FIT, key=lambda x: (g["HUM"].loc[x, "n_carbons"],
                                        x in SULF, x)):
        # The provenance strings carry their full justification for the
        # SI; a manuscript table needs the label only, so take the text up
        # to the first comma or semicolon.
        # The study, plus a one-word note on what kind of value it is.
        # The full justification stays in the provenance column of
        # db/human_vd_adopted.csv and in the SI.
        # Only the FIRST sentence states what this row IS; later sentences
        # may describe an alternative that was considered and rejected, and
        # one of those mentions n=1. Classifying on the whole string put
        # "measured, n=1" against three class-default rows.
        pv = str(VD.loc[c, "provenance"]).split(".")[0].lower()
        kind = ("measured, $n=1$" if "n=1" in pv
                else "fitted" if pv.startswith("fitted")
                else "primate surrogate" if "surrogate" in pv
                else "class default" if "class default" in pv
                # PFHpA's row says "calibrated for PFOA, applied by
                # convention" -- a class default by another name.
                else "class default, by convention"
                if "convention" in pv or "calibrated for" in pv else "")
        prov = "%s%s" % (VD.loc[c, "study"],
                         ", %s" % kind if kind else "")
        fu = fu_binding(c)
        I.append("| %s | %d | %s | %.1f%s | %s | %.0f | %s | %.2f | %s |"
                 % (c, int(g["HUM"].loc[c, "n_carbons"]),
                    "PFSA" if c in SULF else "PFCA", t_half(c),
                    " **(weak)**" if PHG.loc[c, "target_weak"] else "",
                    PHG.loc[c, "study"], vd(c), prov, g["LOGK"][c],
                    ("%.4f" % fu) if fu >= 1e-3 else
                    ("$%.1f\\times10^{-4}$" % (fu * 1e4) if fu >= 1e-4
                     else "$%.1f\\times10^{-5}$" % (fu * 1e5))))
    I.append("")
    lo = min(FIT, key=t_half)
    hi = max(FIT, key=t_half)
    lk = [g["LOGK"][c] for c in FIT]
    I.append("Half-lives span %.0f d (%s) to %.0f d (%s), a %.0f-fold "
             "range; albumin $\\log K$ spans %.2f to %.2f, a %.0f-fold "
             "range in $K$. The two are correlated but not redundant.\n"
             % (t_half(lo), lo, t_half(hi), hi,
                t_half(hi) / t_half(lo), min(lk), max(lk),
                10 ** (max(lk) - min(lk))))
    print("INPUTS_TABLE.md        %d lines" % write("INPUTS_TABLE.md", I))

    # ---- 0b. how the V_d set is composed --------------------------------
    # The methods paragraph that described this was hand-typed and still
    # said PFBS was a macaque surrogate at 250 mL/kg and PFBA and PFHpA
    # were the 170 class default, all three of which were superseded by
    # Abraham's measured values. Composed from the table instead.
    groups = {}
    for c in FIT:
        pv = str(VD.loc[c, "provenance"]).split(".")[0].lower()
        kind = ("single-subject human measurement" if "n=1" in pv
                else "Bayesian hierarchical fit" if pv.startswith("fitted")
                else "primate surrogate" if "surrogate" in pv
                else "class default")
        groups.setdefault((kind, str(VD.loc[c, "study"])), []).append(c)
    W = ["# How the volume set is composed\n"]
    parts = []
    for (kind, study), cs in sorted(groups.items(),
                                    key=lambda kv: -len(kv[1])):
        PLURAL = {"single-subject human measurement":
                  "single-subject human measurements",
                  "Bayesian hierarchical fit": "Bayesian hierarchical fits",
                  "primate surrogate": "primate surrogates",
                  "class default": "class defaults"}
        parts.append("%s %s (%s: %s)"
                     % (len(cs), PLURAL[kind] if len(cs) > 1 else kind,
                        study,
                        ", ".join("%s %.0f" % (x, vd(x)) for x in
                                  sorted(cs, key=lambda y: vd(y)))))
    W.append("The adopted set is %s, all in mL/kg. Every row carries its "
             "provenance in the released data files.\n"
             % ("; ".join(parts[:-1]) + ", and " + parts[-1]
                if len(parts) > 1 else parts[0]))
    # The held-out compound is not in FIT, so the sentence above skips it
    # and its volume entered the one out-of-sample test unstated. Say so,
    # and count the assumed volumes over the whole set rather than the fit.
    _held = [c for c in g.get("VALIDATION", []) if c in VD.index]
    if _held:
        _all = list(FIT) + _held
        _assumed = [c for c in _all
                    if not str(VD.loc[c, "provenance"]).lower()
                    .startswith("fitted")]
        W.append(
            "The held-out compound %s takes the %s of %.0f mL/kg, the same "
            "value as %s, so %d of the %d volumes in this analysis are a "
            "class default or a primate surrogate rather than a human "
            "measurement.\n"
            % (", ".join(_held),
               str(VD.loc[_held[0], "provenance"]).split(".")[0]
               + " (" + str(VD.loc[_held[0], "study"]) + ")",
               vd(_held[0]),
               ", ".join(c for c in FIT
                         if abs(vd(c) - vd(_held[0])) < 1e-9) or "no other",
               len(_assumed), len(_all)))
    span = max(vd(c) for c in FIT) / min(vd(c) for c in FIT)
    W.append("The set spans %.1f-fold (%.0f to %.0f mL/kg), against a "
             "%s range in half-life, so $V_d$ is not what separates these "
             "compounds. An error in a single compound's $V_d$ does not "
             "cancel, however, and that is where the exposure lies.\n"
             % (span, min(vd(c) for c in FIT), max(vd(c) for c in FIT),
                "%.0f-fold" % (max(t_half(c) for c in FIT)
                               / min(t_half(c) for c in FIT))))
    print("VD_PROVENANCE.md      %d lines" % write("VD_PROVENANCE.md", W))

    # ---- 1. the ladder --------------------------------------------------
    L = ["# Every model, scored the same way\n",
         "Leave-one-out throughout, ordered worst to best on the median "
         "fold error $\\max(\\mathrm{pred}/\\mathrm{obs},\\ "
         "\\mathrm{obs}/\\mathrm{pred})$. **%s is the best of the models "
         "scored on all %d compounds**, at %.2f× on the median and %.2f× "
         "worst, fitting %d parameter%s.%s $n$ differs between rows only "
         "where an input is missing for a compound, and a row on fewer "
         "compounds is not directly comparable on the median.\n"
         % (best, n, stats[best][0], stats[best][1], NPAR[best],
            "" if NPAR[best] == 1 else "s",
            ("" if not ties else
             " %s matches it on the median (%.2f×) but runs on %d, so the "
             "two are a tie rather than a ranking."
             % (", ".join(ties), stats[ties[0]][0], stats[ties[0]][2]))),
         "| model | needs | fitted | median | worst | $n$ |",
         "|---|---|---|---|---|---|"]
    for m in sorted(stats, key=lambda x: -stats[x][0]):
        md, wr, nn = stats[m]
        lab, needs = WHAT.get(m, (m, "—"))
        hi = m == best
        L.append("| %s%s%s — %s | %s | %d | %s%.2f×%s | %.2f× | %d |"
                 % ("**" if hi else "", m, "**" if hi else "", lab, needs,
                    NPAR[m], "**" if hi else "", md, "**" if hi else "",
                    wr, nn))
    L.append("")
    # the two comparisons the paper turns on, both computed
    qs1, qk1 = stats["QS1"], stats["QK1"]
    m0, m1 = stats["M0"], stats["M1"]
    L.append("Two rows carry the argument, and both are single controlled "
             "substitutions:\n")
    L.append("- **At equal parameter count, binding beats structure.** QS1 "
             "and QK1 are the same regression on the same compounds with "
             "the same two fitted parameters; only the predictor differs. "
             "Median **%.2f× against %.2f×**, worst case %.2f× against "
             "%.2f×.\n" % (qs1[0], qk1[0], qs1[1], qk1[1]))
    L.append("- **Mechanism beats regression on fewer parameters.** M1 "
             "improves on QK1 (%.2f× → %.2f×) while fitting one parameter "
             "instead of two. The largest single step in the ladder is "
             "M0 → M1 (%.2f× → %.2f×): fitting the kidney with the "
             "binding-derived $f_u$ untouched.\n"
             % (qk1[0], m1[0], m0[0], m1[0]))
    nul, m0s = stats["NULL"], stats["M0"]
    if m0s[0] > nul[0]:
        L.append("- **M0 is worse than the null on the median (%.2f× "
                 "against %.2f×) and far better in the tail (%.2f× "
                 "against %.2f×).** That is not a paradox: the null is a "
                 "single geometric mean, so it is centred by construction "
                 "and fails only at the extremes, while M0 fits nothing "
                 "and is short for every compound. The comparison that "
                 "matters is the tail, where a central estimate is no "
                 "use.\n" % (m0s[0], nul[0], m0s[1], nul[1]))
    adds = [m for m in ("QK2", "QK3", "QK4") if m in stats]
    if adds and all(stats[m][0] > qk1[0] for m in adds):
        L.append("Every variant that adds a structural descriptor to a "
                 "measured $\\log K$ scores worse than $\\log K$ alone "
                 "(%s against %.2f×), so $\\log K$ already carries the "
                 "structural information.\n"
                 % ("–".join("%.2f×" % stats[m][0]
                             for m in (min(adds, key=lambda x: stats[x][0]),
                                       max(adds, key=lambda x: stats[x][0]))),
                    qk1[0]))
    print("LADDER_TABLE.md        %d lines" % write("LADDER_TABLE.md", L))

    # ---- 2. drop-one ----------------------------------------------------
    Ti = {c: tubular(c, fu_binding) for c in FIT}
    That = gmean(Ti.values())

    def loo(pool):
        return {c: fold(LN2 * vd(c)
                        / (fu_binding(c) * GFR
                           * gmean([Ti[x] for x in pool if x != c])),
                        t_half(c)) for c in pool}

    base = loo(FIT)
    weak = {c for c in FIT if bool(g["PHG"].loc[c, "target_weak"])}
    rows = []
    for d in FIT:
        pool = [c for c in FIT if c != d]
        f = loo(pool)
        rows.append((d, gmean([Ti[c] for c in pool]),
                     median(sorted(f.values())), max(f.values())))
    rows.sort(key=lambda r: r[2])
    D = ["# Drop-one\n",
         "Refit $\\hat T$ on %d compounds, rescore those %d.\n"
         % (n - 1, n - 1),
         "| dropped | $\\hat T$ | median | worst |",
         "|---|---|---|---|",
         "| *none* | %.4f | %.2f× | %.2f× |"
         % (That, median(sorted(base.values())), max(base.values()))]
    for d, th, md, wr in rows:
        D.append("| %s%s | %.4f | %.2f× | %.2f× |"
                 % ("**%s** (weak)" % d if d in weak else d, "",
                    th, md, wr))
    D.append("")
    meds = [r[2] for r in rows]
    wrs = [r[3] for r in rows]
    D.append("Median %.2f–%.2f×, worst %.2f–%.2f× across every deletion."
             % (min(meds), max(meds), min(wrs), max(wrs)))
    for c in sorted(weak):
        r = next(x for x in rows if x[0] == c)
        D.append(" Deleting %s, the one target flagged weak, leaves the "
                 "median at %.2f× against %.2f× with it in, so the result "
                 "does not rest on it.\n"
                 % (c, r[2], median(sorted(base.values()))))
    mover = max(rows, key=lambda r: abs(math.log(r[1] / That)))
    D.append("%s moves $\\hat T$ most, by %+.0f%%.\n"
             % (mover[0], 100 * (mover[1] / That - 1)))
    print("DROPONE_TABLE.md       %d lines" % write("DROPONE_TABLE.md", D))

    # ---- 3. variance shares ---------------------------------------------
    se = sigma / math.sqrt(n)
    tq = t_crit(n - 1)
    V = ["# What sets the width of the prediction interval\n",
         "| source | SD (log<sub>10</sub>) | share of variance |",
         "|---|---|---|",
         "| compound-to-compound scatter in the prediction error | %.4f | "
         "**%.0f%%** |" % (sigma, 100 * n / (n + 1.0)),
         "| uncertainty in $\\hat T$ (the $1/n$ term) | %.4f | %.0f%% |"
         % (se, 100 / (n + 1.0)), ""]
    tq20 = t_crit(19)
    hw = tq * sigma * math.sqrt(1 + 1.0 / n)
    hw20 = tq20 * sigma * math.sqrt(1 + 1.0 / 20)
    V.append("The interval is ×/÷ %.1f at $n=%d$. More compounds would "
             "barely narrow it: at $n=20$ it is ×/÷ %.1f, and most of that "
             "change is the $t$ quantile relaxing (%.3f → %.3f) rather "
             "than the $1/n$ term shrinking. The floor is the scatter "
             "itself, which is a %.0f-fold span in $T_i$ across the set.\n"
             % (10 ** hw, n, 10 ** hw20, tq, tq20,
                max(Ti.values()) / min(Ti.values())))
    print("VARIANCE_TABLE.md      %d lines" % write("VARIANCE_TABLE.md", V))

    # ---- 4. forward predictions -----------------------------------------
    def predict(c):
        k, nc = CLASSES[c]
        lk = LOGK_ALL[c]
        f = 1.0 / (1.0 + 10 ** lk * C_ALB)
        v = VD_PFCA if k == "PFCA" else VD_PFSA
        return nc, k, lk, f, LN2 * v / (f * GFR * T_FWD)

    F = ["# Forward predictions\n",
         "None of these entered any fit. $\\hat T = %.4f$ from the %d "
         "fitted compounds; the interval is ×/÷ %.1f. Published values are "
         "comparisons, not targets.\n" % (T_FWD, n, K95),
         "| PFAS | $n_C$ | class | $\\log K$ | $f_u$ | predicted | "
         "95% interval | published human value |",
         "|---|---|---|---|---|---|---|---|"]
    # Sort on (carbons, name), not carbons alone: IN_DOMAIN and CLASSES are
    # sets, so iteration order varies with Python's per-process string
    # hashing, and PFPeA and PFPeS both have five carbons. On carbons alone
    # those two rows swapped places between builds, which showed up as a
    # spurious diff in the manuscript every time it was rebuilt.
    def _ord(x):
        return (CLASSES[x][1], x)

    # A compound in the fitted set is not a forward prediction. PFPeS was
    # dropped from IN_DOMAIN when it joined the fit but stayed in CLASSES,
    # so the extrapolation half silently picked it up again and listed a
    # fitted compound among the held-out ones.
    fwd = {c for c in CLASSES if c not in FIT}
    for title, pool in (("Inside the validated C6–C10 domain",
                         sorted(set(IN_DOMAIN) & fwd, key=_ord)),
                        ("Extrapolation — upper bounds",
                         sorted(fwd - set(IN_DOMAIN), key=_ord))):
        F.append("| **%s** | | | | | | | |" % title)
        for c in pool:
            nc, k, lk, f, pr = predict(c)
            if c in OBS:
                src, obs = OBS[c]
                fo = fold(pr, obs)
                chk = ("%s, %.0f d (%s%.1f×%s)"
                       % (src, obs, "**" if fo > 3 else "", fo,
                          "**" if fo > 3 else ""))
            else:
                chk = "none"
            em = "**" if c in IN_DOMAIN else ""
            F.append("| %s | %d | %s | %.2f | %.6g | %s%.0f d%s | "
                     "%.0f – %.0f | %s |"
                     % (c, nc, k, lk, f, em, pr, em,
                        pr / K95, pr * K95, chk))
    F.append("")
    checked = [c for c in fwd if c in OBS]
    inside = [c for c in checked
              if OBS[c][1] / K95 <= predict(c)[4] <= OBS[c][1] * K95]
    assert not (fwd & set(FIT)), "a fitted compound reached Table 4"
    F.append("**%d of the %d with a published value fall inside the "
             "interval** (%s). The claim the interval makes is containment, "
             "not agreement of the point estimate.\n"
             % (len(inside), len(checked), ", ".join(sorted(inside))))
    print("FORWARD_TABLE.md       %d lines" % write("FORWARD_TABLE.md", F))

    # ---- 5. the PFHpS target, now that it is held out -------------------
    # This table used to ask what each candidate PFHpS half-life COST the
    # fit, because PFHpS was fitted and its disputed target pulled T-hat
    # for everyone else. It is held out now, so that question is gone and
    # a better one replaces it: the fit no longer depends on the target at
    # all, and the three candidates instead price the held-out PREDICTION.
    CAND = [("Xu 2020, 1.46 y", 1.46 * 365.25, "rejected: 152 d follow-up "
             "spans 0.29 of a half-life"),
            ("Li 2022, 4.55 y (adopted)", 4.55 * 365.25, "n=114, same "
             "cohort and method as the PFOS and PFHxS targets"),
            ("Nilsson 2022, 7.40 y", 7.40 * 365.25, "adequate follow-up, "
             "used in an earlier version")]
    pred = LN2 * vd("PFHpS") / (fu_binding("PFHpS") * GFR * gmean(Ti.values()))
    P = ["# The PFHpS target, now that PFHpS is held out\n",
         "PFHpS is no longer fitted, so **none of these candidates moves "
         "$\\hat T$, the median, the worst case or the interval.** That "
         "is the first thing holding it out bought: a target whose "
         "literature spans %.1f-fold no longer contaminates the estimate "
         "every other compound is scored against.\n"
         % (max(c[1] for c in CAND) / min(c[1] for c in CAND)),
         "What the candidates price instead is the out-of-sample "
         "prediction, which is %.0f d = %.1f y whichever target is "
         "adopted, because the prediction does not use it:\n"
         % (pred, pred / 365.25),
         "| PFHpS target | fold error of the held-out prediction | why |",
         "|---|---|---|"]
    for lab, th_d, why in CAND:
        P.append("| %s%s%s | %.2f× | %s |"
                 % ("**" if "adopted" in lab else "", lab,
                    "**" if "adopted" in lab else "", fold(pred, th_d), why))
    P += ["",
          "**The adopted target is not the one that flatters the model.** "
          "Nilsson's longer value would make the miss %.2f× instead of "
          "%.2f×. The target was fixed on provenance before any score was "
          "looked at (Li 2022 is the same cohort and method as the PFOS "
          "and PFHxS targets), and selecting it by fit would be the "
          "circularity this analysis rejects elsewhere.\n"
          % (fold(pred, CAND[2][1]), fold(pred, CAND[1][1])),
          "The miss is large against all three, which is the honest "
          "reading: it is dominated by PFHpS's binding constant, not by "
          "the choice of target. See *The held-out compound*.\n"]
    print("PFHPS_TARGET_TABLE.md  %d lines"
          % write("PFHPS_TARGET_TABLE.md", P))
    return 0


if __name__ == "__main__":
    sys.exit(main())
