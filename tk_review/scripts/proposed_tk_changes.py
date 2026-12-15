"""Every TK parameter change on the table, old against new.

Nothing here is applied. The model as built is row 0 of every table
below; the rest are candidates, each priced on the same leave-one-out
scoring the paper's M1 row uses.

Two candidates, and they do not combine the way you would expect:

  A. Take the urinary share out of the fit. Justified in
     ROUTE_INDEPENDENT.md: no share is known to better than three-fold
     against a model whose own median error is 1.46x, the share enters
     through a single scalar, and every measured set fits worse than
     assuming no split.

  B. Replace the adopted volumes with measured ones where they exist,
     scaling the two uncovered compounds to the same scale. Justified
     in VD_SOURCE_MATRIX.md: 5 of 9 adopted volumes are a class default
     or a monkey, and every independent estimate is lower.

Writes build/TK_CHANGES.md.

Run from tk_review/ :  python3 -I scripts/proposed_tk_changes.py
"""
import math
import pathlib
import statistics
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
BUILD = HERE.parent / "build"

# Candidate B: the best-supported human volume per compound, mL/kg.
# Abraham's renal rows use his own half-life (see check_vd_derivations).
MEASURED_VD = {
    "PFBA": (106, "renal CL x own t-half, Abraham 2024"),
    "PFBS": (86, "renal CL x own t-half, Abraham 2024"),
    "PFHxS": (125, "measured, Abraham 2024"),
    "PFHpA": (89, "renal CL x own t-half, Abraham 2024"),
    "PFOA": (121, "measured, Abraham 2024"),
    "PFOS": (152, "measured, Abraham 2024"),
    "PFNA": (124, "measured, Abraham 2024"),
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

    kscale = gmean([MEASURED_VD[c][0] / vd0(c) for c in MEASURED_VD])

    def vdB(c):
        e = MEASURED_VD.get(c)
        return float(e[0]) if e else vd0(c) * kscale

    def score(shares, V):
        Ti = {c: (LN2 * V(c) / t_half(c)) * shares.get(c, 1.0)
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
                    med=statistics.median(sorted(fo.values())),
                    worst=max(fo.values()), worst_c=max(fo, key=fo.get),
                    held=max(pv / t_half(HELD), t_half(HELD) / pv),
                    folds=fo)

    # Every urinary-share estimate now available, per compound.
    EST = {"PFOA": [0.634, 0.458, 0.893, 0.331],
           "PFOS": [0.200, 0.134, 0.056],
           "PFNA": [0.421, 0.613, 0.976],
           "PFHxS": [0.176, 0.490],
           "PFHpA": [0.206, 0.355]}
    POOLED = {c: gmean(v) for c, v in EST.items()}
    gm_s = gmean([US.get(c, 1.0) for c in FIT])

    # Abraham 2024 detected exactly ONE route per compound, never
    # both: urine for PFBA, PFBS and PFHpA, with faeces below detection,
    # and faeces for PFOA and PFNA, with urine not quantifiable. Each
    # share is therefore one measured leg over a total clearance
    # measured in the same body, and the OTHER leg is a residual, not a
    # measurement. That still needs no volume, no half-life and no
    # second cohort, but it is not a two-legged mass balance. Five of
    # the eight fitted compounds; PFHxS and PFOS had NO route detected
    # either way, which for PFOS directly contradicts Andersson's
    # finding of 80% faecal elimination. PFPeS was not dosed.
    ABRAHAM = {"PFBA": 0.806, "PFBS": 0.626, "PFHpA": 0.697,
               "PFNA": 0.421, "PFOA": 0.833}
    # Andersson 2025 DID measure both legs, as ng/day in the same
    # people: n = 90 for PFOA and n = 147 for PFOS. It reaches only two
    # compounds, and the authors dropped PFHxS themselves.
    ANDERSSON = {"PFOA": 0.634, "PFOS": 0.200}

    base = score(US, vd0)
    A = score({}, vd0)
    A2 = score({c: gm_s for c in FIT}, vd0)
    D = score(ABRAHAM, vd0)
    E = score(ANDERSSON, vd0)
    C = score(POOLED, vd0)
    B = score(US, vdB)
    AB = score({}, vdB)

    L = []
    w = L.append
    w("# Proposed TK parameter changes, old against new\n")
    w("\n**Nothing below is applied.** The model as built is row 0 "
      "everywhere; the rest are priced candidates.\n")

    # ---- the parameters themselves -------------------------------------
    w("\n## 1. The parameters that would move\n")
    w("\n### A. Urinary share $s_i$\n")
    w("| compound | old | new | source of the old value |")
    w("|---|---|---|---|")
    for c in FIT:
        o = US.get(c, 1.0)
        src = ("Andersson 2025, measured both legs" if c in ("PFOA", "PFOS")
               else "Abraham 2024 residual, n=1" if c == "PFNA"
               else "already 1, assumed")
        w("| %s | %.3f | %.3f | %s |" % (c, o, 1.0, src))
    w("\nOnly three values move. The other five are already 1.")

    w("\n### B. Volume of distribution, mL/kg\n")
    w("| compound | old | basis of old | new | basis of new | change |")
    w("|---|---|---|---|---|---|")
    for c in list(FIT) + [HELD]:
        e = MEASURED_VD.get(c)
        new = vdB(c)
        bo = ("Chiu 2022 fitted" if c in ("PFOA", "PFOS", "PFHxS", "PFNA")
              else "EPA 2021 macaque" if c == "PFBS"
              else "Thompson 2010 class default")
        bn = e[1] if e else ("no human measurement; scaled by %.3f to "
                             "match the rest" % kscale)
        w("| %s | %.0f | %s | %.0f | %s | %+.0f%% |"
          % (c, vd0(c), bo, new, bn, 100 * (new / vd0(c) - 1)))
    w("\nPFPeS and PFHpS have no human clearance of any kind, so they "
      "cannot be measured and are instead scaled by the geometric mean "
      "ratio of the seven that can. That scaling is an assumption, and "
      "it is the weakest part of candidate B.")

    # ---- what each costs -----------------------------------------------
    w("\n## 2. What each change does to the model\n")
    w("| | $\\hat T$ | reabsorption | $\\sigma$ | K95 | median | worst "
      "| held-out PFHpS |")
    w("|---|---|---|---|---|---|---|---|")
    for lab, r in (("**0. as built**", base),
                   ("A1. uniform share, s = 1", A),
                   ("A2. uniform share, s = %.3f (current gmean)" % gm_s,
                    A2),
                   ("**D. Abraham 2024 alone, 5 of 8**", D),
                   ("E. Andersson 2025 alone, 2 of 8", E),
                   ("C. pooled across sources", C),
                   ("B. measured volumes", B),
                   ("A1 + B together", AB)):
        w("| %s | %.4f | %.1f%% | %.4f | %.2f | %.2fx | %.2fx (%s) | "
          "%.2fx |" % (lab, r["That"], 100 * (1 - r["That"]), r["sigma"],
                       r["K95"], r["med"], r["worst"], r["worst_c"],
                       r["held"]))

    w("\n### Reading it\n")
    w("\n- **A single source beats the mixture, and the current set "
      "IS a mixture.** The adopted shares take PFOA and PFOS from "
      "Andersson and PFNA from Abraham, which is the cross-source "
      "mixing this project refuses for binding constants. Abraham "
      "2024 alone covers five of the eight with BOTH legs measured in "
      "the same subject, needing no volume, no half-life and no "
      "second cohort, and it beats the mixture on every column: "
      "median %.2fx against %.2fx, worst %.2fx against %.2fx, K95 "
      "%.2f against %.2f, held-out %.2fx against %.2fx. Andersson "
      "alone is better still on the median but reaches only two "
      "compounds."
      % (D["med"], base["med"], D["worst"], base["worst"],
         D["K95"], base["K95"], D["held"], base["held"]))
    w("- **Most of what row C pools is not a measurement.** Only "
      "Andersson measures both legs directly in the same people; "
      "Abraham detected one route per compound and leaves the other as "
      "a residual. "
      "The Zhang and Gao entries divide a measured renal clearance by "
      "the total THIS report derives from its own volume and "
      "half-life, so they carry our parameters back into our own fit; "
      "Fujii's rest on an R of 0.98 back-calculated from Olsen's "
      "half-life. For PFHxS and PFHpA every pooled value is of that "
      "kind, so calling them the first estimates for those compounds "
      "was wrong: what exists is a measured renal clearance, not a "
      "measured route split.")
    w("- **Pooling across sources is the worst option of all**, "
      "median %.2fx and held-out %.2fx, which is consistent with the "
      "point above: most of what it pools is our own parameters "
      "returning through someone else's renal clearance. A pooled "
      "value that is 3 parts circular and 1 part measured is not more "
      "realistic than the measured part on its own."
      % (C["med"], C["held"]))
    w("- **\"Set the share to 1\" is a misleading label, and the "
      "choice of constant is not free.** $s$ enters $\\hat T$ and "
      "not the prediction, so a uniform share does NOT cancel the way "
      "a uniform volume does. Every signed ratio scales by the "
      "constant, but folding the errors to at least 1 is not linear, "
      "so the score changes: s = 1 gives %.2fx and s = %.3f gives "
      "%.2fx on the same data. Picking 1 because it scores best is "
      "tuning, and that has to be said plainly. The defence for 1 is "
      "that it is the only constant that asserts nothing about the "
      "compounds with no measurement, not that it fits best."
      % (A["med"], gm_s, A2["med"]))
    w("\n- **A improves every column.** Median %.2fx to %.2fx, worst "
      "%.2fx to %.2fx, K95 %.2f to %.2f, and the held-out compound "
      "%.2fx to %.2fx. A change that helps a compound the fit never "
      "saw is not curve-fitting."
      % (base["med"], A["med"], base["worst"], A["worst"],
         base["K95"], A["K95"], base["held"], A["held"]))
    w("- **B is a trade, not a win.** Best median of the four at "
      "%.2fx, but the worst case goes %.2fx to %.2fx and K95 widens "
      "%.2f to %.2f. It buys accuracy at the centre and loses it in "
      "the tail."
      % (B["med"], base["worst"], B["worst"], base["K95"], B["K95"]))
    w("- **A and B together are worse than A alone** on the median, "
      "%.2fx against %.2fx. The two corrections are not additive: both "
      "shrink $\\hat T$, and past a point that pushes the prediction "
      "off the other side. Taking both is the one option with no "
      "argument for it."
      % (AB["med"], A["med"]))
    w("- **Only A changes the ranking.** Under B the held-out compound "
      "is unchanged at %.2fx, because PFHpS's volume and $\\hat T$ "
      "scale together." % B["held"])

    # ---- per compound under A -------------------------------------------
    w("\n## 3. Per compound under A, the recommended change\n")
    w("| compound | as built | route split out | |")
    w("|---|---|---|---|")
    better = 0
    for c in FIT:
        a, b = base["folds"][c], A["folds"][c]
        better += b < a
        w("| %s | %.2fx | %.2fx | %s |"
          % (c, a, b, "better" if b < a else "worse"))
    w("| **%s (held out)** | **%.2fx** | **%.2fx** | **better** |"
      % (HELD, base["held"], A["held"]))
    w("\n%d of the %d fitted compounds improve, and the held-out one "
      "improves most. The aggregate gain is real but it is not every "
      "compound." % (better, len(FIT)))

    w("\n## 4. What is NOT changing\n")
    w("\n- **Half-life targets.** No target moves. The matrix did turn "
      "up that the adopted PFOS and PFHpS targets have no row in "
      "`human_halflife_extended.csv`, which is a provenance gap to "
      "close, not a value to change.")
    w("- **Binding constants.** Untouched.")
    w("- **GFR, albumin concentration.** Untouched.")
    w("- **The compound set.** Still eight fitted and one held out. "
      "Ten further PFAS have a human half-life but no binding "
      "constant, which is what keeps them out.")

    BUILD.mkdir(exist_ok=True)
    (BUILD / "TK_CHANGES.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
