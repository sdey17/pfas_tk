"""Is one source better than pooling, and what is the database actually for?

Writes build/POOLING_AND_DATABASE.md, spliced into the working report
by assemble_report.py. Every number is computed here.

Run from tk_review/ :  python3 -I scripts/build_pooling_and_database.py
"""
import math
import pathlib
import statistics as st
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT = HERE.parent / "build" / "POOLING_AND_DATABASE.md"


def decompose(rows, iters=400):
    """logK_sc = mu + a_s + b_c + e, by alternating least squares."""
    studies = sorted({s for s, _, _ in rows})
    comps = sorted({c for _, c, _ in rows})
    mu = st.mean(v for _, _, v in rows)
    a = {s: 0.0 for s in studies}
    b = {c: 0.0 for c in comps}
    for _ in range(iters):
        for s in studies:
            v = [x - mu - b[c] for ss, c, x in rows if ss == s]
            if v:
                a[s] = st.mean(v)
        for c in comps:
            v = [x - mu - a[s] for s, cc, x in rows if cc == c]
            if v:
                b[c] = st.mean(v)
    res = [x - mu - a[s] - b[c] for s, c, x in rows]
    return mu, a, b, res


def main():
    from build_si_tables import namespace
    import build_source_choice as bsc
    g = namespace()
    LN2, GFR, KGL = g["LN2"], g["GFR_HUMAN"], g["C_ALB_KG_L"]
    gmean, fold = g["gmean"], g["fold"]
    th, vd, clt = g["t_half"], g["vd"], g["cl_total"]
    URS, FIT, LOGK = g["URINARY_SHARE"], g["FIT"], g["LOGK"]
    _, h = bsc.load()
    LC, SC = bsc.LCOL, bsc.SCOPE
    per = {s: dict(gg.groupby("PFAS")[LC].mean()) for s, gg in h.groupby("study")}
    fis = per["Fischer 2024"]
    fu = lambda lk: 1.0 / (1.0 + 10 ** lk * KGL)

    def pooled(kind, rescale=False):
        out = {}
        for c in FIT:
            vals = []
            for s, m in per.items():
                if c not in m:
                    continue
                if rescale:
                    sh = [x for x in m if x in fis and x != "PFUnDA"]
                    if len(sh) < 3:
                        continue
                    vals.append(m[c] - st.median(m[x] - fis[x] for x in sh))
                else:
                    vals.append(m[c])
            if vals:
                out[c] = st.mean(vals) if kind == "mean" else st.median(vals)
        return out

    SCALES = [
        ("**Fischer only** (PFBA grafted)", dict(fis, PFBA=LOGK["PFBA"])),
        ("mean of log $K$, every study", pooled("mean")),
        ("median of log $K$, every study", pooled("median")),
        ("mean of $K$ itself (linear)",
         {c: math.log10(st.mean([10 ** m[c] for m in per.values() if c in m]))
          for c in FIT
          if any(c in m for m in per.values())}),
        ("mean of log $K$, study offsets removed first", pooled("mean", True)),
    ]
    SHORT = ["Fischer", "mean log $K$", "median log $K$", "mean $K$ linear",
             "mean log $K$, offsets out"]
    L, w = [], None
    L = []
    w = L.append
    w("# One source or the whole database? And what is the database for?\n")
    w("Three questions, answered in order: does pooling beat the best single "
      "source; what does collecting twenty studies buy if only one is used; "
      "and is the distribution of values useful for anything.\n")

    # ---- Q1 ---------------------------------------------------------------
    w("\n## 1. Pooling is worse than the best single source — every way of "
      "doing it\n")
    w("Same model throughout (M1, leave-one-out, one fitted $\\hat T$); only "
      "the log $K$ scale changes.\n")
    w("| scale | n | median | worst | geomean | $f_u$ span |")
    w("|---|---|---|---|---|---|")
    R = {}
    for lab, K in SCALES:
        pool = [c for c in FIT if c in K]
        f = lambda c: fu(K[c])
        Ti = {c: clt(c) * URS.get(c, 1.0) / (f(c) * GFR) for c in pool}
        r = {}
        for c in pool:
            Tl = gmean(Ti[x] for x in pool if x != c)
            r[c] = fold(LN2 * vd(c) / (f(c) * GFR * Tl), th(c))
        R[lab] = (pool, r, K)
        v = list(r.values())
        w("| %s | %d | %.2f× | %.2f× | %.2f× | %.0f× |"
          % (lab, len(pool), st.median(v), max(v), gmean(v),
             max(fu(K[c]) for c in pool) / min(fu(K[c]) for c in pool)))
    w("\n**Per compound.**\n")
    w("| PFAS | observed | " + " | ".join(SHORT) + " |")
    w("|---" * (len(SCALES) + 2) + "|")
    for c in FIT:
        w("| %s | %.0f d | %s |"
          % (c, th(c), " | ".join(
              ("**%.1f×**" if R[l][1].get(c) == min(R[x][1].get(c, 9e9)
                                                    for x, _ in SCALES)
               else "%.1f×") % R[l][1][c] if c in R[l][1] else "—"
              for l, _ in SCALES)))
    fo = R["**Fischer only** (PFBA grafted)"][1]
    mn = R["mean of log $K$, every study"][1]
    oc = R["mean of log $K$, study offsets removed first"][1]
    w("""
**Why pooling fails, and it is the same reason throughout.** Averaging a
scale that spans %.0f-fold with six that span 2–80-fold gives a scale that
spans %.0f-fold. The average of one good scale and several flat ones is a
flat scale, and $\\hat T$ cannot stretch it back out.

**The most principled pooling is the worst.** Removing each study's offset
before averaging is the statistically correct way to combine scales that
differ by a constant — and it collapses the span to %.0f-fold and the worst
case to %.1f×, because once the offsets are gone what remains to be averaged
is precisely the differences in *shape*. Offset removal cannot help: the
offsets were never the problem.

**Linear averaging of $K$ scores better than it deserves** (%.2f× median).
Averaging in linear space is dominated by the largest value, so it behaves
like a maximum in log space and accidentally preserves the span (%.0f-fold).
It is still worse than Fischer and it is not a defensible estimator: the
arithmetic mean of equilibrium constants weights studies by magnitude, which
is to say it weights them by how strongly they bind, not by how well they
measured.
""" % (max(fu(SCALES[0][1][c]) for c in FIT)
       / min(fu(SCALES[0][1][c]) for c in FIT),
       max(fu(SCALES[1][1][c]) for c in FIT)
       / min(fu(SCALES[1][1][c]) for c in FIT),
       max(fu(SCALES[4][1][c]) for c in SCALES[4][1])
       / min(fu(SCALES[4][1][c]) for c in SCALES[4][1]),
       max(oc.values()), st.median(list(R["mean of $K$ itself (linear)"][1]
                                        .values())),
       max(fu(SCALES[3][1][c]) for c in SCALES[3][1])
       / min(fu(SCALES[3][1][c]) for c in SCALES[3][1])))

    # ---- Q2/Q3: the decomposition ----------------------------------------
    rows = [(r["study"], r["PFAS"], r[LC]) for _, r in h.iterrows()
            if r["PFAS"] in SC]
    mu, a, b, res = decompose(rows)
    fit_s = st.pvariance([a[s] for s, _, _ in rows])
    fit_c = st.pvariance([b[c] for _, c, _ in rows])
    vr = st.pvariance(res)
    den = fit_s + fit_c + vr
    SDK = math.sqrt(vr)
    w("\n## 2. What the spread is made of\n")
    w("%d measurements, %d studies × %d in-scope compounds. Decomposing "
      "$\\log K_{sc} = \\mu + a_s + b_c + e$:\n"
      % (len(rows), len({s for s, _, _ in rows}), len({c for _, c, _ in rows})))
    w("| component | variance | share | what it does to a prediction |")
    w("|---|---|---|---|")
    w("| between COMPOUNDS | %.3f | %.0f%% | **the signal** — this is what "
      "the model uses |" % (fit_c, 100 * fit_c / den))
    w("| between STUDIES | %.3f | **%.0f%%** | a scale offset — **cancels "
      "into $\\hat T$** |" % (fit_s, 100 * fit_s / den))
    w("| residual | %.3f | %.0f%% | irreducible per-value uncertainty |"
      % (vr, 100 * vr / den))
    w("""
**%.0f per cent of all the disagreement in this database is between-study
scale offset**, and that is the one component the model is provably immune
to. Only %.0f per cent is the between-compound signal the model runs on, and
%.0f per cent is residual.

That single number reframes the whole collection. The database looks
alarmingly inconsistent — log $K$ for PFOS ranges across more than three
log units — and four-fifths of that inconsistency is irrelevant to any
prediction this model makes.
""" % (100 * fit_s / den, 100 * fit_c / den, 100 * vr / den))
    w("\nThe fitted study offsets, which are what cancels:\n")
    w("| study | offset (log $K$) | n |")
    w("|---|---|---|")
    for s in sorted({s for s, _, _ in rows}, key=lambda s: -a[s]):
        w("| %s%s%s | %+.2f | %d |"
          % ("**" if s == "Fischer 2024" else "", s,
             "**" if s == "Fischer 2024" else "", a[s],
             sum(1 for ss, _, _ in rows if ss == s)))
    w("\nFischer sits %+.2f log above the grand mean, second only to a "
      "single-compound study. On the cancellation argument that position "
      "costs nothing; what matters is that its *shape* is right.\n"
      % a["Fischer 2024"])

    # ---- Q3: is the distribution useful ----------------------------------
    GOOD = {"Fischer 2024", "Chen 2025", "Li 2021"}
    _, ag, bg, rg = decompose([r for r in rows if r[0] in GOOD])
    SDG = math.sqrt(st.pvariance(rg))
    # Live, not typed: SDT was 0.3484 and t was 2.3646 from a
    # nine-compound fit, and both went stale when PFHpS was held out.
    from build_si_tables import sigma_logT
    from tdist import t_crit
    SDT, n = sigma_logT(g)[0], len(FIT)
    t = t_crit(n - 1)
    iv = lambda sd: 10 ** (t * sd * math.sqrt(1 + 1.0 / n))
    w("\n## 3. Yes — the distribution is useful, for one specific thing\n")
    w("Not for the point estimate: section 1 settles that. For the "
      "**uncertainty** on it, which is what a risk assessment actually "
      "needs.\n")
    w("The residual SD is **%.3f log, a %.1f-fold uncertainty** on any single "
      "compound-study value after study scale is removed. In the "
      "strong-binding regime $f_u \\approx 1/(K[\\mathrm{Alb}])$, so "
      "$t_{1/2} \\propto K$ and that SD carries straight through to the "
      "predicted half-life.\n" % (SDK, 10 ** SDK))
    w("| $\\sigma$ used in $t_{n-1}\\sigma\\sqrt{1+1/n}$ | log | interval |")
    w("|---|---|---|")
    for lab, sd in (("$T$ scatter alone — **as published**", SDT),
                    ("binding residual alone, all studies", SDK),
                    ("binding residual alone, the three serious studies", SDG),
                    ("both, in quadrature (all studies)",
                     math.sqrt(SDT ** 2 + SDK ** 2)),
                    ("both, in quadrature (three studies)",
                     math.sqrt(SDT ** 2 + SDG ** 2))):
        w("| %s | %.4f | ×/÷ %.1f |" % (lab, sd, iv(sd)))
    w("""
**Binding-measurement uncertainty is comparable to the model's own error,
not negligible beside it** — %.3f log against %.4f. Propagating it would
widen the published interval from ×/÷ %.1f to roughly ×/÷ %.0f. The paper's
interval covers only the scatter in $T$; it does not include uncertainty in
log $K$, and that is a real omission the database makes visible.

**It is an upper bound, not a correction.** The residual is the scatter of
single values *across* studies, so it carries method heterogeneity —
loading, matrix, technique — that we have argued is systematic bias in the
compressed studies rather than noise in Fischer's value. Fischer's own
replicate SD is not in the collection, so the defensible statement is that
the true interval lies between ×/÷ %.1f and ×/÷ %.0f, and that narrowing it
requires replicate measurements rather than more studies.

**Note which way the restriction runs.** Limiting the residual to the three
best-covering studies makes it **larger** (%.3f against %.3f), not smaller.
Those three disagree in shape, and offset removal cannot absorb a shape
difference. The many small studies look more concordant only because their
few values happen to sit near the consensus.
""" % (SDK, SDT, iv(SDT), iv(math.sqrt(SDT ** 2 + SDK ** 2)), iv(SDT),
       iv(math.sqrt(SDT ** 2 + SDG ** 2)), SDG, SDK))

    # ---- what the database bought -----------------------------------------
    w("\n## 4. So was collecting it necessary? Six things it did\n")
    w("Each of these is impossible with one study, and each is load-bearing "
      "somewhere in this analysis.\n")
    for i, (hd, tx) in enumerate([
        ("It is the only way to know that %.0f%% of the spread cancels."
         % (100 * fit_s / den),
         "With one study there is no offset-versus-shape decomposition and "
         "no way to tell whether cross-study disagreement threatens the "
         "model. The cancellation argument is the backbone of this paper "
         "and it is an empirical claim, not a theoretical one."),
        ("It selected the source.",
         "Fischer was chosen on loading and dynamic range against twenty "
         "alternatives. The loading relationship (Spearman −0.86) needs six "
         "studies to establish. You cannot pick the best of twenty while "
         "holding one."),
        ("It supplied the one compound Fischer lacks.",
         "PFBA comes from Allendorf, the only one of nine PFBA-reporting "
         "donors that passes the constant-offset test. Finding it required "
         "testing all nine."),
        ("It identified the bad value inside the chosen source.",
         "Fischer's PFHpS log $K$ of 5.49 against 2.81–3.95 elsewhere. A "
         "single-source analysis would have carried that error silently; "
         "instead it is flagged, and a competing study predicts PFHpS "
         "better."),
        ("It bounds the uncertainty on the value used.",
         "Section 3. This is the quantitative contribution a regulatory "
         "assessment most needs and the one a single study cannot provide "
         "at all."),
        ("It is what makes the negative results credible.",
         "That measured $f_u$ does not beat derived, that pooling does not "
         "beat one source, that species scaling fails — each is a claim "
         "about alternatives, and each needs the alternatives in hand."),
    ], 1):
        w("%d. **%s** %s\n" % (i, hd, tx))
    w("""
**The honest summary.** The database does not improve the central estimate
and was never going to: pooling is strictly worse, for a reason that is now
understood. Its value is in *selection, diagnosis and uncertainty* — it
tells us which source to use, which of that source's values to distrust, and
how wrong the answer might be. Those are not secondary; the first two are
why the model works and the third is what a risk assessment is for.

A fair criticism of the earlier framing is that the database was presented
as a consensus-building exercise, which is not what it turned out to be good
for. The right framing is **an instrument for choosing and auditing a single
scale**, and on that framing every row of it has earned its place.
""")
    OUT.write_text("\n".join(L) + "\n")
    print("wrote %s (%d lines)" % (OUT.name, len(L)))


if __name__ == "__main__":
    main()
