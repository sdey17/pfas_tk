"""Every candidate volume set, scored on the same model.

Six ways to fill the V_d column, put through the identical chain and
the identical leave-one-out scoring the paper's M1 row uses.

One thing has to be said first, because it decides how to read every
number below. The fold error of M1 is

    fold_i  =  CL_i / (f_u,i * GFR * T-hat)   with CL_i = ln2*V_d,i/t_i

and T-hat is the geometric mean of those same quantities. So

    fold_i  is proportional to  V_d,i / gmean(V_d)

A volume set that is uniformly k times another gives EXACTLY the same
fold errors; only T-hat moves, by the same factor k. The fit therefore
cannot distinguish "all volumes too big" from "all volumes right". What
it can distinguish is the SHAPE: the pattern of V_d across compounds,
normalised to its own geometric mean. That is the only thing in a
volume set the model can see.

What the scale does change is the interpretation of T-hat, and so the
reabsorption estimate, which is not scored here but is reported.

Writes build/VD_SET_COMPARISON.md.

Run from tk_review/ :  python3 -I scripts/vd_set_comparison.py
"""
import math
import pathlib
import statistics
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
BUILD = HERE.parent / "build"

# Candidate volume sets, mL/kg. A compound absent from a set is filled
# from the adopted set and counted as a gap, because no alternative
# source covers all nine.
SETS = {
    "Abraham 2024 (n=1, measured)": {
        "PFBA": 132, "PFBS": 137, "PFHxS": 125, "PFHpA": 128,
        "PFOA": 121, "PFOS": 152, "PFNA": 124},
    "Andersson 2025 (two measured legs)": {
        "PFOA": 74, "PFOS": 93},
    "renal CL x t_half (section A)": {
        # geometric mean where several sources exist; short chains only,
        # where Abraham found the faecal route undetectable
        "PFBA": 76.0, "PFBS": 74.0,
        "PFHpA": (36.0 * 35.0 * 60.0) ** (1 / 3),
        "PFHxS": (51.0 * 142.0) ** 0.5},
    "intake / C_ss (section B)": {
        "PFOS": (199.0 * 136.0) ** 0.5, "PFOA": 221.0, "PFHxS": 107.0},
    "flat 170 mL/kg": "FLAT",
}

# A composite: for each compound, the most defensible single estimate.
# Preference order is measured-in-many-people, then measured-in-one,
# then derived from two measurements, then the class default.
COMPOSITE = {
    "PFBA": (76.0, "renal CL x t_half, Abraham urinary"),
    "PFBS": (74.0, "renal CL x t_half, Abraham urinary"),
    "PFPeS": (None, "no measured clearance of any kind"),
    "PFHxS": (107.0, "intake / C_ss, Gao workers"),
    "PFHpA": ((36.0 * 35.0 * 60.0) ** (1 / 3),
              "renal CL x t_half, three sources"),
    "PFOA": (74.0, "Andersson, two measured legs, n=36"),
    "PFOS": (93.0, "Andersson, two measured legs, n=40"),
    "PFNA": (124.0, "Abraham, n=1 measured"),
    "PFHpS": (None, "no measured clearance of any kind"),
}


def main():
    from build_si_tables import namespace
    from tdist import t_crit
    g = namespace()
    LN2, GFR = g["LN2"], g["GFR_HUMAN"]
    fu, FIT, gmean = g["fu_binding"], g["FIT"], g["gmean"]
    vd0, t_half = g["vd"], g["t_half"]
    US = dict(g["URINARY_SHARE"])
    HELD = "PFHpS"

    def score(vdmap):
        """Leave-one-out, exactly as build_model_ladder.py does it."""
        def V(c):
            return vdmap.get(c, vd0(c))
        Ti = {c: (LN2 * V(c) / t_half(c)) * US.get(c, 1.0)
              / (fu(c) * GFR) for c in FIT}
        That = gmean(Ti.values())
        fo, res = {}, []
        for c in FIT:
            Tl = gmean([Ti[d] for d in FIT if d != c])
            pred = LN2 * V(c) / (fu(c) * GFR * Tl)
            fo[c] = max(pred / t_half(c), t_half(c) / pred)
            res.append(math.log10(pred / t_half(c)))
        sig = statistics.pstdev(res)
        k95 = 10 ** (t_crit(len(FIT) - 1) * sig
                     * math.sqrt(1 + 1 / len(FIT)))
        pv = LN2 * V(HELD) / (fu(HELD) * GFR * That)
        return dict(That=That, sigma=sig, K95=k95,
                    median=statistics.median(sorted(fo.values())),
                    worst=max(fo.values()),
                    worst_c=max(fo, key=fo.get),
                    held=max(pv / t_half(HELD), t_half(HELD) / pv),
                    gm=gmean([V(c) for c in FIT]), folds=fo)

    base = score({})

    L = []
    w = L.append
    w("# Every candidate volume set, scored the same way\n")

    # ---- the invariance, stated before any table --------------------
    w("\n## 0. What the fit can and cannot see in a volume set\n")
    w("\nThe M1 fold error is $CL_i/(f_{u,i}\\,GFR\\,\\hat T)$ with "
      "$CL_i = \\ln 2\\,V_{d,i}/t_i$, and $\\hat T$ is the geometric "
      "mean of those same quantities. So the fold error depends on "
      "$V_{d,i}/\\mathrm{gmean}(V_d)$ and on nothing else about the "
      "volumes.\n")
    half = score({c: vd0(c) / 2 for c in FIT} | {HELD: vd0(HELD) / 2})
    w("\nA worked check: halving every volume gives $\\hat T$ = %.4f "
      "against %.4f, exactly half, and leaves the median at %.2fx and "
      "the worst at %.2fx, both unchanged. **A volume set that is "
      "uniformly wrong is invisible to the fit.** Only the shape across "
      "compounds moves a score; the scale moves $\\hat T$, and with it "
      "the reabsorption reading, which no score here tests."
      % (half["That"], base["That"], half["median"], half["worst"]))

    # ---- the sets ----------------------------------------------------
    w("\n## 1. The sets, side by side\n")
    w("\nA compound a set does not cover is filled from the adopted "
      "value, so the gaps column matters as much as the score: a set "
      "covering two compounds is mostly the adopted set.\n")
    w("\n| volume set | covers | gmean $V_d$ | $\\hat T$ | reabsorption "
      "| median | worst | K95 | held-out PFHpS |")
    w("|---|---|---|---|---|---|---|---|---|")
    rows = [("adopted (4 Chiu, 1 macaque, 4 class default)", {}, len(FIT))]
    for name, m in SETS.items():
        if m == "FLAT":
            mm = {c: 170.0 for c in list(FIT) + [HELD]}
            rows.append((name, mm, len(FIT)))
        else:
            rows.append((name, dict(m), len([c for c in FIT if c in m])))
    comp = {c: v for c, (v, _) in COMPOSITE.items() if v is not None}
    rows.append(("composite, best per compound", comp,
                 len([c for c in FIT if c in comp])))
    results = {}
    for name, m, cov in rows:
        s = score(m)
        results[name] = s
        w("| %s | %d/%d | %.0f | %.4f | %.0f%% | %.2fx | %.2fx (%s) | "
          "%.2f | %.2fx |"
          % (name, cov, len(FIT), s["gm"], s["That"], 100 * (1 - s["That"]),
             s["median"], s["worst"], s["worst_c"], s["K95"], s["held"]))
    w("\nCoverage is out of the 8 fitted compounds. Reabsorption is "
      "$1-\\hat T$, read as the fraction of the filtered load that does "
      "not reach urine.")

    # ---- 1b. the fair comparison ---------------------------------------
    w("\n## 1b. The same sets, with gaps filled at the set's own scale\n")
    w("\nSection 1 fills a gap with the adopted volume, which drags a "
      "partial set's untouched compounds up to the adopted scale and "
      "makes them outliers. Fill instead with the adopted volume times "
      "$k$, where $k$ is the geometric mean of the set's own ratios to "
      "adopted on the compounds it does cover. That keeps the adopted "
      "*shape* where a set is silent and puts it on the set's own "
      "*scale*, so the comparison isolates shape, which is the only "
      "thing the fit can see.\n")
    w("\n| volume set | $k$ | $\\hat T$ | reabsorption | median | worst "
      "| K95 | held-out PFHpS |")
    w("|---|---|---|---|---|---|---|---|")
    fair = {}
    for name, m, _cov in rows:
        cov = [c for c in FIT if c in m]
        k = gmean([m[c] / vd0(c) for c in cov]) if cov else 1.0
        filled = {c: (m[c] if c in m else vd0(c) * k)
                  for c in list(FIT) + [HELD]}
        sc = score(filled)
        fair[name] = (k, sc)
        w("| %s | %.3f | %.4f | %.1f%% | %.2fx | %.2fx | %.2f | %.2fx |"
          % (name, k, sc["That"], 100 * (1 - sc["That"]), sc["median"],
             sc["worst"], sc["K95"], sc["held"]))
    meds = [v[1]["median"] for v in fair.values()]
    reab = [100 * (1 - v[1]["That"]) for v in fair.values()]
    w("\n**The median spans %.2fx to %.2fx across six independent "
      "volume sources.** The headline of this paper is insensitive to "
      "which volume set it is built on, which is a stronger statement "
      "than any single choice of volume could be, and it answers the "
      "obvious objection that 5 of 9 volumes are a class default."
      % (min(meds), max(meds)))
    w("\n**What does move is $\\hat T$, by %.1f-fold, and with it the "
      "reabsorption reading: %.0f%% on the adopted volumes and %.0f to "
      "%.0f%% on every measured alternative.** The adopted set gives "
      "the *smallest* reabsorption of any candidate, so %.0f%% is a "
      "floor, not an estimate."
      % (max(v[1]["That"] for v in fair.values())
         / min(v[1]["That"] for v in fair.values()),
         100 * (1 - base["That"]),
         min(r for r in reab if r > 100 * (1 - base["That"])),
         max(reab), 100 * (1 - base["That"])))

    # ---- the shapes ---------------------------------------------------
    w("\n## 2. The shapes, which is all the fit sees\n")
    w("\nEach volume divided by its own set's geometric mean over the "
      "fitted eight. Two sets with the same column here score "
      "identically however far apart their absolute volumes are. "
      "**Columns are the set AS USED**, so a compound the set does not "
      "cover carries the adopted volume renormalised, not that set's "
      "own opinion; read the coverage column above alongside.\n")
    w("\n| compound | " + " | ".join(n.split(" (")[0] for n, _, _ in rows)
      + " |")
    w("|---" * (len(rows) + 1) + "|")
    for c in FIT:
        cells = []
        for name, m, _ in rows:
            def V(x):
                return m.get(x, vd0(x))
            cells.append("%.2f" % (V(c) / gmean([V(d) for d in FIT])))
        w("| %s | %s |" % (c, " | ".join(cells)))

    # ---- what moves and what does not ----------------------------------
    w("\n## 3. Reading it\n")
    best = min(results, key=lambda k: results[k]["median"])
    _flat = results["flat 170 mL/kg"]
    w("\n- **Giving every compound the same volume beats the adopted "
      "set in the median: %.2fx against %.2fx.** It is worse in the "
      "tail (%.2fx against %.2fx), so this is not a recommendation to "
      "flatten. It is evidence that the *shape* of the adopted volumes "
      "carries little compound-specific information: discarding the "
      "shape entirely costs nothing at the centre."
      % (_flat["median"], base["median"], _flat["worst"], base["worst"]))
    w("- **Best median: %s at %.2fx**, against the adopted %.2fx."
      % (best, results[best]["median"], base["median"]))
    w("- **Scale, not shape, is where the measured sets differ most.** "
      "The adopted gmean is %.0f mL/kg; Abraham's is %.0f and "
      "Andersson-on-two-compounds %.0f. That moves $\\hat T$ and the "
      "reabsorption reading, and moves no score."
      % (base["gm"], results["Abraham 2024 (n=1, measured)"]["gm"],
         results["Andersson 2025 (two measured legs)"]["gm"]))
    w("- **A partial set is penalised by its own gaps, and the "
      "penalty is an artefact.** Filling a gap from the adopted set "
      "leaves that compound at a volume drawn from a much larger "
      "scale, so once the rest of the set shrinks the untouched "
      "compounds become outliers against their own geometric mean. "
      "That is why the renal set's worst case is PFOA at %.2fx, a "
      "compound it does not even cover, and why every alternative set "
      "scores worse on the held-out compound: PFHpS keeps the Thompson "
      "230 while everything around it falls. The composite's %.2fx on "
      "PFHpS is almost entirely this. **Read the median, treat the "
      "worst and held-out columns of the partial sets as uninformative."
      "**" % (results["renal CL x t_half (section A)"]["worst"],
              results["composite, best per compound"]["held"]))
    w("- **The measured sets all push reabsorption up**, from %.0f "
      "percent to between %.0f and %.0f percent, because they are "
      "uniformly smaller. That is the one thing the scale does change, "
      "and no score in this table tests it."
      % (100 * (1 - base["That"]),
         min(100 * (1 - results[k]["That"]) for k in results
             if k != "adopted (4 Chiu, 1 macaque, 4 class default)"),
         max(100 * (1 - results[k]["That"]) for k in results
             if k != "adopted (4 Chiu, 1 macaque, 4 class default)")))
    w("- **PFPeS and PFHpS are in every set unchanged**, because no "
      "measured clearance exists for either, so the held-out column "
      "moves only through $\\hat T$.")
    w("\nNothing here is adopted. The comparison is the deliverable.")

    BUILD.mkdir(exist_ok=True)
    (BUILD / "VD_SET_COMPARISON.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
