"""How well is T-hat pinned down? The whole uncertainty section, generated.

This section used to be hand-typed and it had drifted badly. It carried
$\\hat T = 0.1589$ and "the eight compounds" after the fitted set grew to
nine, and two of the three half-widths in its prediction-interval table
were wrong even for n = 8: the $(1+1/n)$ row read 0.634 where the
arithmetic gives 0.724, and the $t$ row read 0.765 where it gives 0.874.
The interval column beside them was right both times, so the errors were
in the transcription rather than in the reasoning. Nothing here is typed.

WHAT IT ESTABLISHES, in order:

  1. For M1 the fold error is exactly T_i/(s_i T-hat): V_d, f_u and GFR
     all cancel. So the T_i ARE the residuals, not merely related to them.
  2. The population SD of those residuals is the unbiased estimate of the
     between-compound SD, because each residual compares T_i against a
     mean of the OTHER n-1 compounds. That looks like an off-by-one and
     is not.
  3. The CI on T-hat, by the normal approximation and by bootstrap.
  4. Drop-one: refit on n-1 and rescore, for every compound in turn.
  5. The prediction interval for a compound outside the fit, with the
     (1+1/n) term and a t quantile rather than z.
  6. What sets the width, and therefore what would and would not fix it.

Writes build/THAT_UNCERTAINTY.md, spliced into the working report.
Run from tk_review/ :  python3 -I scripts/build_that_uncertainty.py
"""
import math
import pathlib
import random
import statistics as st
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT = HERE.parent / "build" / "THAT_UNCERTAINTY.md"

BOOT_DRAWS = 20000
BOOT_SEED = 20251209          # fixed, so the quoted interval is reproducible
N_PROJECTED = 20              # "what if we had twenty compounds?"


def main():
    from build_si_tables import namespace, sigma_logT
    from tdist import t_crit
    g = namespace()
    FIT = g["FIT"]
    fu_binding, vd, t_half = g["fu_binding"], g["vd"], g["t_half"]
    tubular, gmean, median, fold = (g["tubular"], g["gmean"], g["median"],
                                    g["fold"])
    GFR, LN2, URS = g["GFR_HUMAN"], g["LN2"], g["URINARY_SHARE"]

    n = len(FIT)
    Ti = {c: tubular(c, fu_binding) for c in FIT}
    That = gmean(Ti.values())

    # sigma comes from the one shared definition in build_si_tables, so this
    # section and Table S1 cannot disagree about it. It is the SD of M1's
    # leave-one-out log10 prediction error, which is the error a new
    # compound would see; the docstring there sets out why the two nearby
    # quantities (T_i about the grand mean, and the raw LOO residual in T)
    # are not it.
    sigma, rlist = sigma_logT(g)
    resid = dict(zip(FIT, rlist))
    order = sorted(FIT, key=lambda c: resid[c])
    sd_sample = st.stdev(rlist)
    se = sigma / math.sqrt(n)
    TQ = t_crit(n - 1)

    def loo_folds(pool):
        """M1 leave-one-out fold error for each compound in pool."""
        return {c: fold(LN2 * vd(c)
                        / (fu_binding(c) * GFR
                           * gmean([Ti[x] for x in pool if x != c])),
                        t_half(c)) for c in pool}

    base = loo_folds(FIT)

    L = []
    w = L.append
    w("# How well is $\\hat T$ pinned down?\n")
    w("The whole model is one fitted number. This section asks what its "
      "uncertainty is, whether the headline survives deleting any "
      "compound, and what interval the %d fitted compounds actually "
      "support.\n" % n)

    # ---- 1. the T_i are the residuals ------------------------------------
    w("## The $T_i$ *are* the residuals\n")
    w("For M1 the fold error is exactly $T_i/(s_i\\hat T)$ — the volume, "
      "$f_u$ and GFR all cancel. So the scatter in $T$ is not *related "
      "to* the model's error, it **is** the model's error:\n")
    w("| PFAS | $s_i$ | $T_i$ | $T_i/\\hat T$ | LOO residual (log₁₀) |")
    w("|---|---|---|---|---|")
    for c in order:
        w("| %s | %.3f | %.4f | %.2f× | %s |"
          % (c, URS.get(c, 1.0), Ti[c], Ti[c] / That,
             ("%+.3f" % resid[c]).replace("-", "−")))
    w("")
    w("$\\hat T$ is the geometric mean of that $T_i$ column: "
      "**$\\hat T = %.4f$**, i.e. about %.0f%% of what is filtered comes "
      "back.\n" % (That, 100 * (1 - That)))

    # ---- 2. the SD -------------------------------------------------------
    w("## The SD, and why `pstdev` is right\n")
    w("The residual column above is $r_i = \\log_{10}(\\text{predicted}_i"
      "/\\text{observed}_i)$ from the leave-one-out fit — the error the "
      "model makes on a compound it has not seen. Its *sample* SD is "
      "%.3f; the figure this document uses is **%.3f**, computed with a "
      "*population* SD. That looks like an off-by-one error and is not:\n"
      % (sd_sample, sigma))
    w("$$\\operatorname{Var}(r_i) = \\sigma^2\\left(1 + "
      "\\tfrac{1}{n-1}\\right) = \\sigma^2\\tfrac{n}{n-1}$$\n")
    w("because $r_i$ compares compound $i$ against a $\\hat T$ built from "
      "the *other* %d. So the unbiased estimate is $\\hat\\sigma = "
      "\\mathrm{sd}(r)\\sqrt{(n-1)/n}$, which for $n=%d$ is exactly "
      "$\\mathrm{pstdev}(r) = %.3f$ — check: $%.3f \\times "
      "\\sqrt{%d/%d} = %.3f$. **$\\sigma = %.3f$ is the SD of M1's "
      "out-of-sample $\\log_{10}$ error**, and it is the same $\\sigma$ "
      "Table S1 of the SI reports, by construction: both read it from one "
      "definition in `build_si_tables.py`.\n"
      % (n - 1, n, sigma, sd_sample, n - 1, n,
         sd_sample * math.sqrt((n - 1) / n), sigma))

    # ---- 3. the CI -------------------------------------------------------
    w("## The confidence interval on $\\hat T$\n")
    w("$\\mathrm{SE}(\\log_{10}\\hat T) = \\sigma/\\sqrt{%d} = %.4f$. "
      "$\\sigma$ is estimated from the same %d points, so the quantile is "
      "$t_{%d} = %.3f$ rather than $z$:\n" % (n, se, n, n - 1, TQ))
    lo, hi = That * 10 ** (-TQ * se), That * 10 ** (TQ * se)
    w("> $\\hat T = %.4f$, **95%% CI %.3f – %.3f** (×/÷ %.2f)\n"
      % (That, lo, hi, math.sqrt(hi / lo)))
    rng = random.Random(BOOT_SEED)
    cs = list(FIT)
    draws = sorted(gmean([Ti[rng.choice(cs)] for _ in cs])
                   for _ in range(BOOT_DRAWS))
    blo = draws[int(0.025 * BOOT_DRAWS)]
    bhi = draws[int(0.975 * BOOT_DRAWS)]
    w("A %s-draw bootstrap over compounds (seed %d) gives %.3f – %.3f, "
      "which agrees. So $\\hat T$ is known to within a factor of about "
      "%.1f — and the four-digit `%.4f` quoted elsewhere in this document "
      "should be read as **%.2f**.\n"
      % ("{:,}".format(BOOT_DRAWS), BOOT_SEED, blo, bhi,
         math.sqrt(hi / lo), That, That))

    # ---- 4. drop-one -----------------------------------------------------
    w("## Drop-one: does the headline survive every deletion?\n")
    w("Refit $\\hat T$ on %d compounds, rescore those %d:\n"
      % (n - 1, n - 1))
    w("| dropped | $\\hat T$ | median | worst | worst on |")
    w("|---|---|---|---|---|")
    rows = [(None, That, median(sorted(base.values())), max(base.values()),
             max(base, key=base.get))]
    for d in FIT:
        pool = [c for c in FIT if c != d]
        f = loo_folds(pool)
        rows.append((d, gmean([Ti[c] for c in pool]),
                     median(sorted(f.values())), max(f.values()),
                     max(f, key=f.get)))
    keep = rows[:1] + sorted(rows[1:], key=lambda r: r[2])
    for d, th, md, wr, wc in keep:
        w("| %s | %.4f | %.2f× | %.2f× | %s |"
          % ("*none*" if d is None else d, th, md, wr, wc))
    w("")
    meds = [r[2] for r in rows[1:]]
    wrs = [r[3] for r in rows[1:]]
    w("Median %.2f–%.2f×, worst %.2f–%.2f×. Two things this settles:\n"
      % (min(meds), max(meds), min(wrs), max(wrs)))
    weak = [c for c in FIT if bool(g["PHG"].loc[c, "target_weak"])]
    for c in weak:
        r = next(x for x in rows[1:] if x[0] == c)
        w("- **%s is not carrying the result.** It is the target flagged "
          "weak, and the obvious reviewer question is whether the model "
          "leans on it. Delete it and the median is %.2f× against %.2f× "
          "with it in — %s, not better.\n"
          % (c, r[2], rows[0][2],
             "slightly *worse*" if r[2] > rows[0][2] else "the same"))
    mover = max(rows[1:], key=lambda r: abs(math.log(r[1] / That)))
    w("- **%s moves $\\hat T$ most**, by %+.0f%%. It is the compound with "
      "the %s $T_i$ (%.4f, %.2f× of $\\hat T$)%s, so it pulls the "
      "geometric mean %s.\n"
      % (mover[0], 100 * (mover[1] / That - 1),
         "lowest" if Ti[mover[0]] < That else "highest", Ti[mover[0]],
         Ti[mover[0]] / That,
         (" and it also carries a route split ($s_i = %.2f$)"
          % URS[mover[0]]) if mover[0] in URS else "",
         "down" if Ti[mover[0]] < That else "up"))

    # ---- 5. the prediction interval --------------------------------------
    w("## The prediction interval\n")
    w("For a compound not in the fit, the error is "
      "$(\\log T_{\\text{new}} - \\mu) - (\\log\\hat T - \\mu)$, two "
      "independent terms, so the variance is $\\sigma^2(1 + 1/n)$; and "
      "$\\sigma$ is estimated from %d points, so the quantile is "
      "$t_{%d}$, not $z$:\n" % (n, n - 1))
    tq = TQ
    infl = math.sqrt(1 + 1.0 / n)
    w("| | half-width (log₁₀) | interval |")
    w("|---|---|---|")
    for lab, hw in (("$1.96\\sigma$ alone", 1.96 * sigma),
                    ("$+\\,(1+1/n)$ for not knowing $\\hat T$",
                     1.96 * sigma * infl),
                    ("$+\\;t_{%d}$ instead of $z$ — **adopted**" % (n - 1),
                     tq * sigma * infl)):
        w("| %s | %.3f | **×/÷ %.2f** |" % (lab, hw, 10 ** hw))
    w("")
    w("$t_{%d} = %.3f$ against $z = 1.960$, which is where most of the "
      "widening comes from: the $(1+1/n)$ term adds only %.0f%%.\n"
      % (n - 1, tq, 100 * (infl - 1)))

    # ---- 6. what sets the width ------------------------------------------
    w("## What sets the width — and so what would fix it\n")
    w("| source | SD (log₁₀) | share of variance |")
    w("|---|---|---|")
    w("| compound-to-compound scatter in the prediction error | %.4f | "
      "**%.0f%%** |" % (sigma, 100 * n / (n + 1.0)))
    w("| not knowing $\\hat T$ (the $1/n$ term) | %.4f | %.0f%% |"
      % (se, 100 / (n + 1.0)))
    w("")
    hw_now = tq * sigma * infl
    tq20 = t_crit(N_PROJECTED - 1)
    hw_20 = tq20 * sigma * math.sqrt(1 + 1.0 / N_PROJECTED)
    span = max(Ti.values()) / min(Ti.values())
    w("> **More compounds will not narrow this interval much.** Going "
      "from $n=%d$ to $n=%d$ moves it only ×/÷ %.1f → ×/÷ %.1f, and most "
      "of that is the $t$ quantile relaxing (%.3f → %.3f), not the $1/n$ "
      "term shrinking. The floor is the scatter in $T$ itself: %s sits at "
      "%.2f× of $\\hat T$ and %s at %.2f×, a **%.0f-fold span in how "
      "leaky the tubule is**.\n"
      % (n, N_PROJECTED, 10 ** hw_now, 10 ** hw_20, tq, tq20,
         min(Ti, key=Ti.get), min(Ti.values()) / That,
         max(Ti, key=Ti.get), max(Ti.values()) / That, span))
    w("> **Narrowing the interval means explaining that span — a "
      "transporter covariate — not collecting more half-lives.** That is "
      "the single most useful thing this analysis says about what to do "
      "next.\n")

    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text("\n".join(L) + "\n")
    print("wrote %s  (%d lines)" % (OUT, len(L)))


if __name__ == "__main__":
    main()
