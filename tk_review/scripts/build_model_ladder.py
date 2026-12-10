"""The Part III model ladder: M0, M1, M2 on two measured series, M3, and
the sulfonate split. Every rung's per-compound table, generated.

These tables were hand-typed and had drifted to the point of being
internally inconsistent. The M1 table showed PFHpS at 4.3x while the
paragraph under it called the same number 2.6x; every table was missing
PFPeS, which joined the fitted set; $\\hat T$ was quoted as 0.1589 from
the eight-compound fit; and the M3 section carried two paragraphs from
different eras, one saying the secretion term "has come back from zero"
and the next saying it "has gone to exactly zero".

WHAT THE RUNGS ARE. All are scored leave-one-out, which for the fitted
rungs is not hygiene but necessity: using a compound's own $T_i$ makes
the chain cancel into $t_{1/2} = \\ln 2\\,V_d/CL$ and the model returns
1.000x by arithmetic.

  M0  the chain with T = 1, nothing fitted at all
  M1  the chain with one fitted T-hat, on the binding f_u
  M2  the same, on a measured f_u (Argoul 2025, and Ryu 2024 beside it)
  M3  the lumped T split into a reabsorbed fraction and a secretion term

The argument prose stays in the report body; only the numbers live here.

Writes build/MODEL_LADDER.md, spliced into the working report.
Run from tk_review/ :  python3 -I scripts/build_model_ladder.py
"""
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT = HERE.parent / "build" / "MODEL_LADDER.md"
OUT_M3 = HERE.parent / "build" / "MODEL_LADDER_M3.md"
OUT_BAND = HERE.parent / "build" / "T_BAND.md"


def main():
    from build_si_tables import namespace
    g = namespace()
    FIT, FIT_M, FIT_RYU = g["FIT"], g["FIT_M"], g["FIT_RYU"]
    fu_binding, fu_measured, fu_ryu = (g["fu_binding"], g["fu_measured"],
                                       g["fu_ryu"])
    vd, t_half, HUM = g["vd"], g["t_half"], g["HUM"]
    tubular, gmean, median, fold = (g["tubular"], g["gmean"], g["median"],
                                    g["fold"])
    GFR, LN2, URS = g["GFR_HUMAN"], g["LN2"], g["URINARY_SHARE"]
    SCORES = g["SCORES"]
    weak = {c for c in FIT if bool(g["PHG"].loc[c, "target_weak"])}

    def nc(c):
        return int(HUM.loc[c, "n_carbons"])

    def order(pool):
        return sorted(pool, key=lambda c: (nc(c), c))

    L = []
    w = L.append
    w("# The model ladder, rung by rung\n")
    w("Every table below is **leave-one-out**: each row is a prediction "
      "of a compound the fit never saw. For the fitted rungs that is not "
      "hygiene but necessity — using a compound's own $T_i$ makes the "
      "chain cancel into $t_{1/2} = \\ln 2\\,V_d/CL$ and the model "
      "returns 1.000× by arithmetic.\n")

    def rung(tag, title, eq, fu, pool, scores_key=None, note=""):
        """One fitted rung: T_i, T-hat, per-compound prediction and fold."""
        Ti = {c: tubular(c, fu) for c in pool}
        That = gmean(Ti.values())
        pred, f = {}, {}
        for c in pool:
            Tl = gmean([Ti[x] for x in pool if x != c])
            pred[c] = LN2 * vd(c) / (fu(c) * GFR * Tl)
            f[c] = fold(pred[c], t_half(c))
        w("## %s\n" % title)
        if eq:
            w("%s\n" % eq)
        if note:
            w("%s\n" % note)
        w("**$\\hat T = %.4f$** on %d compounds — about %.0f%% of what is "
          "filtered comes back. Median **%.2f×**, worst **%.2f×** (%s).\n"
          % (That, len(pool), 100 * (1 - That),
             median(sorted(f.values())), max(f.values()),
             max(f, key=f.get)))
        w("| PFAS | $n_C$ | $T_i$ | observed | %s | fold |" % tag)
        w("|---|---|---|---|---|---|")
        for c in order(pool):
            mark = "*%s* ⚠" % c if c in weak else c
            em = "*" if c in weak else ""
            w("| %s | %d | %s%.4f%s | %s%.0f d%s | %s%.0f d%s | %s%.1f×%s |"
              % (mark, nc(c), em, Ti[c], em, em, t_half(c), em,
                 em, pred[c], em, em, f[c], em))
        w("")
        if weak & set(pool):
            for c in sorted(weak & set(pool)):
                w("⚠ **%s carries a weak target** — see the half-life "
                  "table. Its %.1f× is not evidence about the model.\n"
                  % (c, f[c]))
        if scores_key and scores_key in SCORES:
            sk = dict(zip(pool if len(SCORES[scores_key]) == len(pool)
                          else FIT, SCORES[scores_key]))
            bad = [c for c in pool
                   if abs(sk.get(c, f[c]) - f[c]) > 0.05 * max(f[c], 1)]
            if bad:
                w("> Cross-check against the notebook's own `SCORES` dict "
                  "disagrees for %s. That is a bug, not a rounding "
                  "difference.\n" % ", ".join(bad))
        return Ti, That, f

    # ---- M0 --------------------------------------------------------------
    w("## M0 — binding only, nothing fitted\n")
    w("$$t_{1/2}=\\frac{\\ln2\\cdot V_d}{f_u\\cdot\\mathrm{GFR}}\\tag{4}$$\n")
    w("$T$ is set to 1: everything filtered leaves. There is no fitted "
      "parameter, so there is nothing to leave out.\n")
    f0, p0 = {}, {}
    for c in FIT:
        p0[c] = LN2 * vd(c) / (fu_binding(c) * GFR)
        f0[c] = fold(p0[c], t_half(c))
    w("| PFAS | $n_C$ | observed | M0 | fold |")
    w("|---|---|---|---|---|")
    for c in order(FIT):
        w("| %s | %d | %.0f d | %.1f d | %.0f |"
          % (c, nc(c), t_half(c), p0[c], f0[c]))
    w("")
    w("Median %.0f×, worst %.0f× (%s). Geometric mean %.0f d predicted "
      "against %.0f d observed, so M0 runs about **%.1f× short on "
      "average** — and it is short for every compound, by %.0f× to %.0f×. "
      "Unlike the fitted rungs, M0 has no $\\hat T$ for $V_d$ to cancel "
      "against, so this is the one rung where the choice of $V_d$ moves "
      "the score directly.\n"
      % (median(sorted(f0.values())), max(f0.values()),
         max(f0, key=f0.get), gmean(p0.values()),
         gmean([t_half(c) for c in FIT]),
         gmean([t_half(c) for c in FIT]) / gmean(p0.values()),
         min(f0.values()), max(f0.values())))
    w("That uniform bias is also why **M0 cannot referee an input**: its "
      "fold error is monotonic in $f_u$, so it rewards whichever binding "
      "series binds hardest, regardless of whether that series is "
      "right.\n")

    # ---- M1 --------------------------------------------------------------
    Ti1, That1, f1 = rung(
        "M1", "M1 — fit the kidney, keep the binding $f_u$",
        "$$t_{1/2}=\\frac{\\ln2\\cdot V_d}"
        "{f_u\\cdot\\mathrm{GFR}\\cdot\\hat T}\\tag{5}$$",
        fu_binding, FIT, "M1")
    # Split the compounds where the fold errors actually separate, rather
    # than at a round threshold a displayed value could straddle.
    # Weak targets are excluded: a compound whose published half-lives
    # disagree fivefold cannot tell us where the model's edge is.
    solid = [c for c in FIT if c not in weak]
    srt = sorted(solid, key=lambda c: f1[c])
    gaps = [(f1[srt[i + 1]] / f1[srt[i]], i) for i in range(len(srt) - 1)]
    _, cut = max(gaps)
    good, bad = srt[:cut + 1], srt[cut + 1:]
    w("Leaving the weak target aside, the fold errors fall into two "
      "groups with a %.2f-fold step between them. **%d of the %d solid "
      "targets sit inside %.1f×** (%s); the other %s %s, for reasons "
      "visible in the $T_i$ column.\n"
      % (max(gaps)[0], len(good), len(solid), f1[good[-1]],
         ", ".join("%s %.1f×" % (c, f1[c]) for c in good),
         "one is" if len(bad) == 1 else "%d are" % len(bad),
         ", ".join("%s at %.1f×" % (c, f1[c]) for c in bad)))

    # The claim that the misses are the thinnest targets is a claim about
    # the data, so test it rather than assert it.
    NS = {c: float(g["PHG"].loc[c, "n_subjects"]) for c in FIT}
    thin = sorted(solid, key=lambda c: NS[c])[:len(bad)]
    ma = sum(math.log10(f1[c]) for c in FIT) / len(FIT)
    mb = sum(math.log10(NS[c]) for c in FIT) / len(FIT)
    sa = math.sqrt(sum((math.log10(f1[c]) - ma) ** 2 for c in FIT))
    sb = math.sqrt(sum((math.log10(NS[c]) - mb) ** 2 for c in FIT))
    r_fn = sum((math.log10(f1[c]) - ma) * (math.log10(NS[c]) - mb)
               for c in FIT) / (sa * sb)
    overlap = sorted(set(bad) & set(thin))
    w("**Is the model worst where the targets are thinnest?** The %s "
      "thinnest of them %s %s; the %s outside the group %s %s, so %s. "
      "Across all %d fitted compounds $r(\\log\\ \\text{fold}, "
      "\\log N) = %+.2f$. %s\n"
      % ("one" if len(thin) == 1 else str(len(thin)),
         "is" if len(thin) == 1 else "are",
         ", ".join("%s ($N=%d$)" % (c, NS[c]) for c in thin),
         "one" if len(bad) == 1 else str(len(bad)),
         "is" if len(bad) == 1 else "are",
         ", ".join("%s ($N=%d$)" % (c, NS[c]) for c in bad),
         ("they coincide" if set(bad) == set(thin)
          else ("%s %s in both" % (", ".join(overlap),
                                   "is" if len(overlap) == 1 else "are")
                if overlap else "they do not overlap at all")),
         len(FIT), r_fn,
         ("That is a real negative relationship, so the model does look "
          "most accurate where the data is best." if r_fn < -0.5 else
          "That is too weak to support the claim, made in an earlier "
          "version of this report, that the model is most accurate where "
          "the data is best. On the current fitted set the misses are not "
          "the thin targets: %s miss for the reasons their $T_i$ show, "
          "and %s, the thinnest of all, is among the better rows."
          % (" and ".join("%s ($N=%d$)" % (c, NS[c]) for c in bad),
             min(solid, key=lambda c: NS[c])))))

    # ---- M2, both measured series ---------------------------------------
    Ti2, That2, f2 = rung(
        "M2", "M2 — the same model on a measured $f_u$", "",
        fu_measured, FIT_M, "M2",
        note="Argoul 2025 excludes PFBA for chromatographic "
             "contamination, so this rung reaches %d compounds, not %d."
             % (len(FIT_M), len(FIT)))
    f1m = {}
    for c in FIT_M:
        Tl = gmean([Ti1[x] for x in FIT_M if x != c])
        f1m[c] = fold(LN2 * vd(c) / (fu_binding(c) * GFR * Tl), t_half(c))
    w("**Scored on the same %d compounds, M1 gives %.2f× / %.2f×** "
      "against M2's %.2f× / %.2f×. On a like-for-like comparison the "
      "choice of $f_u$ route %s.\n"
      % (len(FIT_M), median(sorted(f1m.values())), max(f1m.values()),
         median(sorted(f2.values())), max(f2.values()),
         "barely registers"
         if abs(median(sorted(f1m.values()))
                - median(sorted(f2.values()))) < 0.2
         else "does move the score"))
    same = [c for c in FIT_M if f1m[c] > 2 and f2[c] > 2]
    if same:
        w("The same compounds miss under both $f_u$ routes (%s), by "
          "similar amounts. Neither route is the limiting factor on "
          "them.\n" % ", ".join(same))

    Ti3, That3, f3 = rung(
        "M2 (Ryu)", "The second measured series, for comparison", "",
        fu_ryu, FIT_RYU,
        note="Ryu 2024 is missing %s where Argoul is missing %s, so it "
             "reaches a different %d compounds. The two series are never "
             "spliced, because a combined series has no single provenance "
             "and the admission test could not be applied to it."
             % (" and ".join(sorted(set(FIT) - set(FIT_RYU))),
                " and ".join(sorted(set(FIT) - set(FIT_M))),
                len(FIT_RYU)))
    f1r = {}
    for c in FIT_RYU:
        Tl = gmean([Ti1[x] for x in FIT_RYU if x != c])
        f1r[c] = fold(LN2 * vd(c) / (fu_binding(c) * GFR * Tl), t_half(c))
    d_arg = median(sorted(f2.values())) - median(sorted(f1m.values()))
    d_ryu = median(sorted(f3.values())) - median(sorted(f1r.values()))
    w("Against M1's %.2f× / %.2f× on the same %d. So against the binding "
      "route on matched compounds, Argoul's series lands %+.2f× on the "
      "median and Ryu's %+.2f×. **Two mutually inconsistent measured "
      "inputs, and a binding-derived one, give medians inside %.1f× of "
      "each other** — which is evidence that the chain is doing the work, "
      "not the input. The qualification worth keeping is that Ryu's is "
      "the %s of the three and by the larger margin, so \"the input does "
      "not matter\" is true to about %.1f×, not exactly.\n"
      % (median(sorted(f1r.values())), max(f1r.values()), len(FIT_RYU),
         d_arg, d_ryu, max(abs(d_arg), abs(d_ryu)) + 1,
         "worse" if d_ryu > 0 else "better", max(abs(d_arg), abs(d_ryu))))

    # ---- M3 --------------------------------------------------------------
    # From here on the output goes to the second file, because the report
    # keeps a hand-written subsection (the equilibrium-dialysis timing
    # argument) between the M2 tables and M3.
    split_at = len(L)
    w("# Splitting the lumped $T$, and testing a head-group split\n")
    w("## M3 — split the lumped $T$\n")
    w("$$CL_R=\\mathrm{GFR}\\,f_u(1-FR)+S\n"
      "\\;\\Longrightarrow\\;\n"
      "T=(1-FR)+\\frac{S}{\\mathrm{GFR}\\cdot f_u}$$\n")
    a_all, S = g.get("a_all"), g.get("S_all")
    FR = None if a_all is None else 1.0 - a_all
    m3 = SCORES.get("M3")
    if FR is None or S is None:
        w("> The notebook does not expose the fitted $FR$ and $\\hat S$ "
          "in its namespace, so they are not quoted here. M3's scores "
          "are in the per-compound table further down.\n")
    else:
        w("**$FR = %.1f\\%%$ reabsorbed, $\\hat S = %.4f$ mL/d/kg.** "
          "Median %.2f×, worst %.2f×.\n"
          % (100 * FR, S, median(sorted(m3)), max(m3)))
        contrib = {c: S / (GFR * fu_binding(c)) /
                   ((1 - FR) + S / (GFR * fu_binding(c))) for c in FIT}
        top = max(contrib, key=contrib.get)
        w("The fitted secretion term contributes %.0f%% to %.0f%% of $T$ "
          "across the set, and the distribution is the diagnosis: it is "
          "largest for **%s** at %.0f%% and smallest for %s at %.1f%%, "
          "because the term scales as $1/f_u$ and %s is the hardest "
          "binder in the set. %s\n"
          % (100 * min(contrib.values()), 100 * max(contrib.values()),
             top, 100 * contrib[top], min(contrib, key=contrib.get),
             100 * min(contrib.values()), top,
             ("**%s is also the one compound with a target flagged weak**, "
              "so the second parameter is mostly absorbing the least "
              "reliable point in the fit. That is the signature of a free "
              "parameter taking up one awkward observation, not of a "
              "transporter." % top) if top in weak else
             "It is not concentrated on the weak target, so this is not "
             "simply a free parameter absorbing one awkward point."))
        w("**M3's score is %s than M1's** (%.2f× against %.2f× median) "
          "for one more fitted parameter, so **one parameter is enough "
          "across C4–C10**. The mechanism does not need splitting until a "
          "compound with measured urinary clearance and genuine evidence "
          "of secretion is in scope.\n"
          % ("worse" if median(sorted(m3)) > median(sorted(f1.values()))
             else "better", median(sorted(m3)),
             median(sorted(f1.values()))))
    w("**M3 does not read a clearance at all**, so OEHHA's values never "
      "reach it. It fits $FR$ and $S$ by least squares directly against "
      "the observed half-life. M1 and M3 are two different estimators of "
      "the same kidney: M1 builds $T$ from an observed clearance, M3 "
      "tunes the kidney until the half-life comes out right.\n")

    # ---- the sulfonate split --------------------------------------------
    w("## Do sulfonates need their own $\\hat T$?\n")
    w("Fit $\\hat T$ **within head-group class**, still leave-one-out. "
      "The cost is a second parameter, so it has to earn its place.\n")
    SUL = [c for c in FIT if c.endswith("S")]
    CAR = [c for c in FIT if not c.endswith("S")]
    w("| | compounds | $\\hat T$ |")
    w("|---|---|---|")
    ths = {}
    for lab, pool in (("PFSA", SUL), ("PFCA", CAR)):
        ths[lab] = gmean([Ti1[c] for c in pool])
        w("| %s ($n=%d$) | %s | %.4f |"
          % (lab, len(pool), ", ".join(order(pool)), ths[lab]))
    w("| **ratio** | | **%.2f×** |"
      % (max(ths.values()) / min(ths.values())))
    w("")

    def split_folds(fu, pool):
        out = {}
        for c in pool:
            cls = [x for x in pool
                   if (x.endswith("S") == c.endswith("S")) and x != c]
            if not cls:
                out[c] = float("nan")
                continue
            Tl = gmean([tubular(x, fu) for x in cls])
            out[c] = fold(LN2 * vd(c) / (fu(c) * GFR * Tl), t_half(c))
        return out

    w("| $f_u$ source | 1 parameter | worst | 2 parameters | worst |")
    w("|---|---|---|---|---|")
    verdict = []
    for lab, fu, pool, one in (("binding", fu_binding, FIT, f1),
                               ("measured", fu_measured, FIT_M, f2)):
        two = split_folds(fu, pool)
        tv = [v for v in two.values() if not math.isnan(v)]
        w("| %s | %.2f× | **%.2f×** | %.2f× | %.2f× |"
          % (lab, median(sorted(one.values())), max(one.values()),
             median(sorted(tv)), max(tv)))
        verdict.append((lab, max(one.values()), max(tv), two, one))
    w("")
    lab, w1, w2, two, one = verdict[0]
    worse = [c for c in two if not math.isnan(two[c]) and two[c] > one[c]]
    cas = max(worse, key=lambda c: two[c] / one[c]) if worse else None
    w("**It does not earn it.** The class difference is %.2f×, well "
      "inside the spread of the $T_i$ themselves (%.4f to %.4f, "
      "%.0f-fold). Splitting makes the worst case %s — %.2f× → %.2f× on "
      "the binding route — because each pool shrinks to %d or %d "
      "compounds.%s\n"
      % (max(ths.values()) / min(ths.values()),
         min(Ti1.values()), max(Ti1.values()),
         max(Ti1.values()) / min(Ti1.values()),
         "clearly worse" if w2 > w1 else "no better", w1, w2,
         min(len(SUL), len(CAR)), max(len(SUL), len(CAR)),
         (" %s is the casualty: estimated from %d same-class compounds "
          "instead of %d, it goes from %.1f× to %.1f×."
          % (cas, len([x for x in FIT
                       if x.endswith("S") == cas.endswith("S")]) - 1,
             len(FIT) - 1, one[cas], two[cas])) if cas else ""))

    # ---- the band diagnosis ---------------------------------------------
    # Lived in the report body as a second hand-typed T_i table, which had
    # drifted to a different PFHpS value than the first one.
    B = []
    b = B.append
    b("# What actually limits this model\n")
    b("The deeper diagnosis is not any single input. Sort by $T_i$:\n")
    b("| PFAS | $T_i$ | $T_i/\\hat T$ | M1 fold |")
    b("|---|---|---|---|")
    for c in sorted(FIT, key=lambda x: -Ti1[x]):
        em = "*" if c in weak else ""
        b("| %s | %s%.4f%s | %s%.2f×%s | %s%.1f×%s |"
          % ("*%s* ⚠" % c if c in weak else c, em, Ti1[c], em,
             em, Ti1[c] / That1, em, em, f1[c], em))
    b("")
    # The band: the widest set of compounds within a factor of 2 of T-hat.
    band = sorted(c for c in FIT
                  if 0.5 <= Ti1[c] / That1 <= 2.0 and c not in weak)
    out = sorted((c for c in FIT if c not in band and c not in weak),
                 key=lambda c: -Ti1[c])
    if band:
        worst_in = max(f1[c] for c in band)
        b("**%d of the %d solid targets sit within a factor of two of "
          "$\\hat T$** (%.4f to %.4f, a %.1f-fold band): %s. Every one of "
          "them is predicted inside %.1f×.\n"
          % (len(band), len([c for c in FIT if c not in weak]),
             min(Ti1[c] for c in band), max(Ti1[c] for c in band),
             max(Ti1[c] for c in band) / min(Ti1[c] for c in band),
             ", ".join(band), worst_in))
    if out:
        b("**The firm misses are the ones outside it**: %s. $\\hat T$ is a "
          "single number; it cannot cover a %.0f-fold range of $T_i$, and "
          "the compounds it fails are the ones furthest from its centre, "
          "by construction.\n"
          % (", ".join("%s at %.2f× of $\\hat T$ (%.1f× fold error)"
                       % (c, Ti1[c] / That1, f1[c]) for c in out),
             max(Ti1.values()) / min(Ti1.values())))
    for c in sorted(weak & set(FIT)):
        b("%s also sits outside the band, at %.2f× of $\\hat T$, but its "
          "$T_i$ inherits its uncertain half-life, so it is evidence of "
          "nothing.\n" % (c, Ti1[c] / That1))
    b("That is a statement about the one-parameter kidney, not about data "
      "quality. Splitting $\\hat T$ by head group does not help, and nor "
      "does the $FR$/$S$ split, which on the same %d compounds scores "
      "worse than the single parameter it replaces — both are shown "
      "below.\n" % len(FIT))

    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text("\n".join(L[:split_at]) + "\n")
    OUT_M3.write_text("\n".join(L[split_at:]) + "\n")
    OUT_BAND.write_text("\n".join(B) + "\n")
    print("wrote %s (%d), %s (%d) and %s (%d lines)"
          % (OUT.name, split_at, OUT_M3.name, len(L) - split_at,
             OUT_BAND.name, len(B)))


if __name__ == "__main__":
    main()
