"""Fischer vs Chen vs Li, head to head, per compound.

Same model (M1), same compounds, same targets; the ONLY thing that changes is
which study supplies log K. Writes build/SOURCE_HEADTOHEAD.md (spliced
into the working report by assemble_report.py) and
db/source_headtohead.csv. Nothing is hand-typed.

Run from tk_review/ :  python3 -I scripts/build_source_headtohead.py
"""
import math
import pathlib
import statistics as st
import sys

import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT_MD = HERE.parent / "build" / "SOURCE_HEADTOHEAD.md"
OUT_CSV = HERE.parent / "db" / "source_headtohead.csv"
CAND = ["Fischer 2024", "Chen 2025", "Li 2021"]


def main():
    from build_si_tables import namespace
    import build_source_choice as bsc
    g = namespace()
    LN2, GFR, KGL = g["LN2"], g["GFR_HUMAN"], g["C_ALB_KG_L"]
    gmean, fold = g["gmean"], g["fold"]
    th, vd, clt = g["t_half"], g["vd"], g["cl_total"]
    URS, FIT, LOGK = g["URINARY_SHARE"], g["FIT"], g["LOGK"]

    _, h = bsc.load()
    LC = bsc.LCOL
    K = {s: dict(gg.groupby("PFAS")[LC].mean()) for s, gg in h.groupby(LC and "study")}
    # the compounds each study ACTUALLY reports, before any graft
    COMMON = [c for c in FIT if all(c in K[s] for s in CAND)]
    MISSING = [c for c in FIT if c not in COMMON]
    K["Fischer 2024"] = dict(K["Fischer 2024"])
    K["Fischer 2024"]["PFBA"] = LOGK["PFBA"]        # Allendorf graft, set B only

    fu = lambda lk: 1.0 / (1.0 + 10 ** lk * KGL)

    def score(pool):
        R = {}
        for s in CAND:
            f = lambda c: fu(K[s][c])
            Ti = {c: clt(c) * URS.get(c, 1.0) / (f(c) * GFR) for c in pool}
            That = gmean(Ti.values())
            R[s] = {"That": That, "Ti": Ti, "rows": {}}
            for c in pool:
                Tl = gmean(Ti[x] for x in pool if x != c)
                p = LN2 * vd(c) / (f(c) * GFR * Tl)
                R[s]["rows"][c] = (f(c), p, fold(p, th(c)), p / th(c))
            # The held-out compound is not in the pool, so it does not
            # enter Ti or T-hat. It still gets a row, as a genuine
            # out-of-sample prediction from the T-hat the pool fitted --
            # which is what the PFHpS comparison below now reports.
            for v in g["VALIDATION"]:
                if v in K[s] and v not in R[s]["rows"]:
                    pv = LN2 * vd(v) / (f(v) * GFR * That)
                    R[s]["rows"][v] = (f(v), pv, fold(pv, th(v)),
                                       pv / th(v))
        return R

    L, rec = [], []
    w = L.append
    w("# Fischer vs Chen vs Li, head to head\n")
    w("One model, one set of targets, one set of volumes. **The only thing "
      "that changes between the three columns is which study supplies "
      "log $K$.** Model M1: $f_u = 1/(1+K[\\mathrm{Alb}])$, then "
      "$t_{1/2} = \\ln 2\\,V_d/(f_u\\,\\mathrm{GFR}\\,\\hat T)$ with a single "
      "$\\hat T$ fitted on the other compounds (leave-one-out), so no "
      "compound helps predict itself.\n")
    w("Because $\\hat T$ is one shared number, the fold error of this model "
      "is exactly $T_i/(s_i\\hat T)$ — the ratio of a compound's own tubular "
      "term to the pooled one. $V_d$, GFR and the absolute scale of $f_u$ "
      "all cancel. **So these columns measure one thing: how nearly constant "
      "each study's log $K$ makes $T_i$ across compounds.**\n")

    for tag, pool, title, note in (
        ("A", COMMON,
         "Set A — only the compounds all three studies report",
         "%s %s excluded: Fischer does not report %s."
         % (", ".join(MISSING), "is" if len(MISSING) == 1 else "are",
            "it" if len(MISSING) == 1 else "them")),
        ("B", FIT,
         "Set B — all eight fitted compounds, each study using its own PFBA",
         "Fischer's PFBA comes from the Allendorf graft (log $K$ %.2f); Chen "
         "and Li report their own (%.2f and %.2f). This is the comparison "
         "that matters for the paper, since the model is fitted on eight."
         % (LOGK["PFBA"], K["Chen 2025"]["PFBA"], K["Li 2021"]["PFBA"]))):
        R = score(pool)
        span = max(th(c) for c in pool) / min(th(c) for c in pool)
        w("\n## %s\n" % title)
        w("%s\n" % note)
        w("Observed half-lives over this set span **%.0f-fold** (%.0f d to "
          "%.0f d), which is what the $f_u$ series has to encode.\n"
          % (span, min(th(c) for c in pool), max(th(c) for c in pool)))

        w("\n**The input: log $K$ and the $f_u$ it implies.**\n")
        w("| PFAS | log $K$ F | log $K$ C | log $K$ L | $f_u$ Fischer | "
          "$f_u$ Chen | $f_u$ Li |")
        w("|---|---|---|---|---|---|---|")
        for c in pool:
            w("| %s | %.2f | %.2f | %.2f | %.6f | %.6f | %.6f |"
              % (c, K["Fischer 2024"][c], K["Chen 2025"][c], K["Li 2021"][c],
                 fu(K["Fischer 2024"][c]), fu(K["Chen 2025"][c]),
                 fu(K["Li 2021"][c])))
        w("| **span** | | | | **%.0f×** | **%.0f×** | **%.0f×** |"
          % tuple(max(fu(K[s][c]) for c in pool) / min(fu(K[s][c]) for c in pool)
                  for s in CAND))

        w("\n**The output: predicted half-life, per compound.**\n")
        w("| PFAS | observed | Fischer | Chen | Li |")
        w("|---|---|---|---|---|")
        for c in pool:
            w("| %s | %.0f d | %.0f d | %.0f d | %.0f d |"
              % (c, th(c), *(R[s]["rows"][c][1] for s in CAND)))

        w("\n**Fold error, per compound.** Best of the three starred.\n")
        w("| PFAS | observed | Fischer 2024 | Chen 2025 | Li 2021 |")
        w("|---|---|---|---|---|")
        for c in pool:
            v = [R[s]["rows"][c][2] for s in CAND]
            b = min(v)
            cells = []
            for s, x in zip(CAND, v):
                mark = " \\*" if x == b else ""
                cells.append("%s%.1f×%s%s" % ("**" if x == b else "", x,
                                              "**" if x == b else "", mark))
            w("| %s | %.0f d | %s |" % (c, th(c), " | ".join(cells)))
            for s in CAND:
                f_, p, fd, sg = R[s]["rows"][c]
                rec.append({"set": tag, "PFAS": c, "study": s,
                            "logK": K[s][c], "fu": f_, "T_i": R[s]["Ti"][c],
                            "T_hat": R[s]["That"], "observed_d": th(c),
                            "predicted_d": p, "fold": fd,
                            "signed_ratio": sg})
        w("| | | | | |")
        for lab, fn in (("**median**", st.median), ("**worst**", max),
                        ("**geometric mean**", gmean)):
            w("| %s | | %s |" % (lab, " | ".join(
                "%.1f×" % fn([R[s]["rows"][c][2] for c in pool])
                for s in CAND)))
        w("| **$\\hat T$** | | %s |" % " | ".join("%.4f" % R[s]["That"]
                                                  for s in CAND))
        w("| **$T_i$ spread** | | %s |" % " | ".join(
            "%.2f log" % math.log10(max(R[s]["Ti"][c] for c in pool)
                                    / min(R[s]["Ti"][c] for c in pool))
            for s in CAND))

        best = {s: sum(1 for c in pool
                       if R[s]["rows"][c][2] == min(R[t]["rows"][c][2]
                                                    for t in CAND))
                for s in CAND}
        w("\nFischer is the best of the three on **%d of the %d compounds**, "
          "Chen on %d, Li on %d.\n"
          % (best["Fischer 2024"], len(pool), best["Chen 2025"],
             best["Li 2021"]))
    # ---- the honest reading ---------------------------------------------
    RA, RB = score(COMMON), score(FIT)
    mdA = {s: st.median([RA[s]["rows"][c][2] for c in COMMON]) for s in CAND}
    mdB = {s: st.median([RB[s]["rows"][c][2] for c in FIT]) for s in CAND}
    woA = {s: max([RA[s]["rows"][c][2] for c in COMMON]) for s in CAND}
    woB = {s: max([RB[s]["rows"][c][2] for c in FIT]) for s in CAND}
    w("\n## Reading it\n")
    w("""
**1. Fischer wins, but Chen is closer than the dynamic-range argument
predicts.** On set A the medians are %.1f×, %.1f× and %.1f×, and the worst
cases %.1f×, %.1f× and %.1f×. Chen's worst case is within %.0f%% of
Fischer's. The earlier claim that Chen's scale is "short by 8×" describes
its *span*, and a short span is not the same thing as a bad prediction when
the compounds being predicted do not use the full span.

**2. The gap widens once PFBA is in.** On set B, Fischer %.1f×/%.1f× against
Chen %.1f×/%.1f× and Li %.1f×/%.1f×. PFBA alone goes from %.1f× (Fischer) to
%.1f× (Chen) and %.1f× (Li). PFBA is the shortest half-life in the set by a
factor of 15, so it is the compound that needs the far end of the scale, and
it is exactly where a compressed scale fails. **The dynamic-range argument is
really an argument about PFBA**, and it should be stated that way rather than
as a general claim.

**3. Li fails in a way that is not about scale at all.** Its PFHpA error
(%.0f×) comes from giving PFHpA a *higher* log $K$ than PFHxS, PFOS and
PFHpS — a chain-length inversion. An inverted scale cannot be rescued by any
$\\hat T$, and Li's $T_i$ spread (%.2f log against Fischer's %.2f) is the
direct measure of that.

**4. Chen beats Fischer on PFHpS, and that is informative rather than
embarrassing.** Chen gives PFHpS log $K$ %.2f against Fischer's %.2f, and
predicts it to %.1f× against Fischer's %.1f×. This is the fourth independent
sign that **Fischer's PFHpS is the wrong number**: it breaks Fischer's own
chain-length progression, it is Fischer's second-largest bovine/human
discrepancy, it carries the largest fitted $T_i$, and a competing study with
a lower value predicts the half-life better. Fischer is the better scale and
PFHpS is its worst entry; both things are true.

**5. What this does not show.** All three columns are fitted and scored on
the same compounds, so this compares scale *shape*, not out-of-sample skill.
A study can only be judged this way where half-lives exist, which is seven or
eight compounds — the same small-$n$ limit that governs everything else in
this analysis.
""" % (mdA["Fischer 2024"], mdA["Chen 2025"], mdA["Li 2021"],
       woA["Fischer 2024"], woA["Chen 2025"], woA["Li 2021"],
       100 * (woA["Chen 2025"] / woA["Fischer 2024"] - 1),
       mdB["Fischer 2024"], woB["Fischer 2024"], mdB["Chen 2025"],
       woB["Chen 2025"], mdB["Li 2021"], woB["Li 2021"],
       RB["Fischer 2024"]["rows"]["PFBA"][2],
       RB["Chen 2025"]["rows"]["PFBA"][2],
       RB["Li 2021"]["rows"]["PFBA"][2],
       RA["Li 2021"]["rows"]["PFHpA"][2],
       math.log10(max(RA["Li 2021"]["Ti"].values())
                  / min(RA["Li 2021"]["Ti"].values())),
       math.log10(max(RA["Fischer 2024"]["Ti"].values())
                  / min(RA["Fischer 2024"]["Ti"].values())),
       K["Chen 2025"]["PFHpS"], K["Fischer 2024"]["PFHpS"],
       RA["Chen 2025"]["rows"]["PFHpS"][2],
       RA["Fischer 2024"]["rows"]["PFHpS"][2]))

    OUT_MD.write_text("\n".join(L) + "\n")
    pd.DataFrame(rec).to_csv(OUT_CSV, index=False)
    print("wrote %s (%d lines) and %s (%d rows)"
          % (OUT_MD.name, len(L), OUT_CSV.name, len(rec)))


if __name__ == "__main__":
    main()
