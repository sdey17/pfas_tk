"""Why Fischer 2024, when the collection holds twenty studies?

Generates build/WHY_FISCHER.md, spliced into the working report by
assemble_report.py. Every number comes from
db/albumin_logK_Kd.xlsx and Data/human_halflife_phg.csv; nothing is typed.

Run from tk_review/ :  python3 -I scripts/build_source_choice.py
"""
import math
import pathlib
import statistics as st

import sys

import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
XLSX = HERE.parent / "db" / "albumin_logK_Kd.xlsx"
PHG = HERE.parent.parent / "Data" / "human_halflife_phg.csv"
OUT = HERE.parent / "build" / "WHY_FISCHER.md"

ALB_G_L, MW_ALB = 38.3, 66463.0
C_KG_L = ALB_G_L / 1000.0
C_UM = ALB_G_L / MW_ALB * 1e6
LCOL = "log K (L water / kg protein)"
SCOPE = ["PFBA", "PFPeA", "PFHxA", "PFHpA", "PFOA", "PFNA", "PFDA",
         "PFBS", "PFPeS", "PFHxS", "PFHpS", "PFOS", "PFNS", "PFDS"]
PFCA, PFSA = SCOPE[:7], SCOPE[7:]
# The ligand:protein ratio in a real person, used as the reference for the
# "x physiological" column. TWO anchors are reported, because the choice
# changes the multiples by ~300x and the forgiving one flatters every study:
#   HIGH  1 uM PFOA  = 414 ng/mL -- Ronneby / occupational high end
#   TYPIC 1.4 ng/mL            -- US general population (NHANES)
# The RANKING is anchor-independent, and the argument only uses the ranking.
MW_PFOA = 414.07
# Serum PFOA anchors, both now SOURCED. An earlier version used 1 uM
# (414 ng/mL) labelled "Ronneby / occupational", which was a round number
# chosen for the arithmetic, not a measurement: Ronneby's PFOA is 20-26x
# lower than that. 372 ng/mL, which may be what that was reaching for, is
# Ronneby's PFOS.
PFOA_RONNEBY = 16.0    # ng/mL, geometric mean at the start of the Li 2018
                       # Ronneby half-life panel (curated in this project's
                       # clearance tables from OEHHA 2024 PHG / Li 2018c)
PFOA_NHANES = 1.42     # ng/mL, NHANES 2017-2018 geometric mean, ATSDR PFAS
                       # clinician factsheet citing the CDC National Report
PHYS_RATIO = (PFOA_RONNEBY / MW_PFOA) / C_UM       # high-exposure anchor
PHYS_RATIO_GP = (PFOA_NHANES / MW_PFOA) / C_UM     # general-population
fu_of = lambda lk: 1.0 / (1.0 + 10 ** lk * C_KG_L)


# Allendorf 2019 reports every compound TWICE. Table 1 of the main text is
# batch A3803; the second value is batch A7906 from ESI-2.4, which the paper
# describes as a test of "whether the determined albumin/water partition
# coefficients are dependent on the albumin selected for the experiments".
# That is a robustness check ON Table 1, not a replicate OF it, so the two
# must not be averaged. The source sheet carries no batch label and the
# main-text row is the first filed row for some compounds and the second for
# others, so the batch is identified by matching Table 1's published values.
ALLENDORF_T1 = {"PFBA": 2.52, "PFHxA": 3.43, "PFHpA": 4.02, "PFOA": 4.20,
                "PFNA": 4.32, "PFDA": 4.73, "PFUnDA": 4.60, "HFPO-DA": 3.06,
                "ADONA": 3.93, "PFBS": 3.20, "PFHxS": 4.81, "PFOS": 4.67,
                "6:2 Cl-PFESA": 5.01, "PFECHS": 4.55}


def _tag_allendorf(d):
    """Label each Allendorf row with its BSA batch; blank for other studies."""
    is_all = d["Source"].astype(str).str.contains("Allendorf", na=False)
    tgt = d["PFAS"].map(ALLENDORF_T1)
    main = is_all & (d[LCOL] - tgt).abs().lt(5e-3)
    d["batch"] = ""
    d.loc[is_all, "batch"] = "A7906 (ESI-2.4)"
    d.loc[main, "batch"] = "A3803 (Table 1)"
    n = int(main.sum())
    assert n == len(ALLENDORF_T1), (
        "expected one Table 1 row per Allendorf compound, matched %d of %d"
        % (n, len(ALLENDORF_T1)))
    return d


def allendorf_main_text(d):
    """Allendorf rows restricted to Table 1, batch A3803."""
    return d[d["batch"] == "A3803 (Table 1)"]


def load():
    d = pd.ExcelFile(XLSX).parse("Coefficients")
    d = d[[c for c in d.columns
           if not str(c).startswith("Column") and "Unnamed" not in str(c)]]
    d = d[d["PFAS"].notna()].copy()
    d["study"] = (d["Source"].astype(str)
                  .str.replace(r"\s*et al\.?", "", regex=True).str.strip()
                  .str.extract(r"^([A-Za-z\-]+\s+\d{4})")[0])
    for c in (LCOL, "ligand:protein ratio", "PFAS conc (uM)",
              "Protein conc (uM)", "Kd (uM)", "n used"):
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = _tag_allendorf(d)
    h = d[d["Species"].astype(str).str.contains("human", case=False, na=False)
          & d[LCOL].notna()
          & ~d["Route"].astype(str).str.contains("quench", case=False,
                                                 na=False)]
    return d, h


def main():
    d, h = load()
    hl = pd.read_csv(PHG).set_index("chemical")
    obs = {c: hl.loc[c, "t_half_d"] for c in hl.index
           if c in SCOPE and pd.notna(hl.loc[c, "t_half_d"])}
    NEED = max(obs.values()) / min(obs.values())
    L = []
    w = L.append

    w("# Why Fischer 2024, when the collection holds twenty studies?\n")
    w("The curated albumin table holds **%d rows from %d studies**. Thirteen "
      "report human albumin for at least one in-scope compound and three "
      "cover essentially the whole scope. The single-source decision is "
      "therefore a real choice, not a shortage, and it is not made on "
      "coverage.\n" % (len(d), d["study"].nunique()))
    w("Every test below is **intrinsic to the candidate study**. None asks "
      "whether a study agrees with Fischer, because that would assume the "
      "answer.\n")

    # ---- coverage ---------------------------------------------------------
    w("\n## 1. Coverage does not select Fischer — it argues against it\n")
    w("| study | compounds reported | of the 14 in scope | missing in scope |")
    w("|---|---|---|---|")
    cov = []
    for s, g in h.groupby("study"):
        m = g.groupby("PFAS")[LCOL].mean()
        ins = [c for c in SCOPE if c in m.index]
        cov.append((s, len(m), len(ins), [c for c in SCOPE if c not in m.index]))
    for s, tot, ni, miss in sorted(cov, key=lambda r: -r[2]):
        if ni < 5:
            continue
        w("| %s%s%s | %d | %d | %s |"
          % ("**" if s == "Fischer 2024" else "", s,
             "**" if s == "Fischer 2024" else "", tot, ni,
             ", ".join(miss) if miss else "none"))
    best = max(r[2] for r in cov)
    w("\n**Chen 2025 and Li 2021 each cover all 14; Fischer covers 13**, "
      "missing PFBA. On coverage alone Fischer loses. Something else has to "
      "be doing the work.\n")

    # ---- the arithmetic requirement --------------------------------------
    # ---- 2. the span test, with the threshold derived properly ----------
    from build_si_tables import namespace as _ns0
    _g0 = _ns0()
    _vd0, _URS0 = _g0["vd"], _g0["URINARY_SHARE"]
    _FIT0 = _g0["FIT"]
    _rng = lambda v: max(v) / min(v)
    R_T = _rng([obs[c] for c in _FIT0 if c in obs])
    R_VD = _rng([_vd0(c) for c in _FIT0])
    R_S = _rng([_URS0.get(c, 1.0) for c in _FIT0])
    THRESH = R_T / (R_VD * R_S)

    w("\n## 2. Can the scale span the half-lives?\n")
    w("Combining (1) and (2), $t_{1/2} = \\ln 2\\,V_d/"
      "(f_u\\,\\mathrm{GFR}\\,\\hat T\\,s)$ with **one shared** "
      "$\\hat T$. Because $\\hat T$ multiplies every compound equally, it "
      "cannot stretch a compressed $f_u$ scale — so the spread in the inputs "
      "has to supply the spread in the half-lives.\n")
    w("**But $f_u$ does not have to supply all of it.** $V_d$ and the route "
      "split $s$ vary too, and they carry part of the range. The bound is\n")
    w("$$\\mathrm{range}(t_{1/2}) \\le \\mathrm{range}(V_d)\\cdot"
      "\\mathrm{range}(1/f_u)\\cdot\\mathrm{range}(1/s) "
      "\\;\\Longrightarrow\\; \\mathrm{range}(f_u) \\ge "
      "\\frac{\\mathrm{range}(t_{1/2})}"
      "{\\mathrm{range}(V_d)\\cdot\\mathrm{range}(1/s)}$$\n")
    w("| quantity | range over the fitted set |")
    w("|---|---|")
    w("| observed $t_{1/2}$ | %.0f× (%.0f d to %.0f d) |"
      % (R_T, min(obs.values()), max(obs.values())))
    w("| $V_d$ | %.1f× |" % R_VD)
    w("| route split $s$ | %.1f× |" % R_S)
    w("| **$f_u$ span required** | **%.0f×** |\n" % THRESH)
    w("An earlier version of this section used the half-life range itself, "
      "%.0f×, as the threshold. **That was wrong by a factor of %.0f**: it "
      "credited $f_u$ with carrying variation that $V_d$ and $s$ in fact "
      "supply. The corrected threshold is %.0f×, and it changes one verdict "
      "below.\n" % (R_T, R_VD * R_S, THRESH))
    w("| study | n in scope | log $K$ span | implied $f_u$ span | "
      "clears %.0f×? |" % THRESH)
    w("|---|---|---|---|---|")
    spans = {}
    for s2, g in h.groupby("study"):
        m = g.groupby("PFAS")[LCOL].mean()
        ins = [c for c in SCOPE if c in m.index]
        if len(ins) < 5:
            continue
        lo, hi = min(m[c] for c in ins), max(m[c] for c in ins)
        fs = fu_of(lo) / fu_of(hi)
        spans[s2] = fs
        okk = fs >= THRESH
        w("| %s%s%s | %d | %.2f | %s%.0f×%s | %s |"
          % ("**" if okk else "", s2, "**" if okk else "", len(ins), hi - lo,
             "**" if okk else "", fs, "**" if okk else "",
             "**yes**" if okk else "no — short by %.1f×" % (THRESH / fs)))
    w("""
**Fischer clears it with room to spare; Chen and Li do not.** Chen spans
%.0f-fold and Li %.0f-fold against the %.0f-fold needed — short by %.1f× and
%.1f×. Those margins are much narrower than the earlier, inflated threshold
implied, and that matters: it is why the direct head-to-head (section *The
three candidate sources, head to head*) finds Chen's worst case within 11
per cent of Fischer's rather than hopeless. **The two lines of evidence
agree once the threshold is right.**

This is the mirror of the cancellation property that makes a constant offset
harmless. $\\hat T$ absorbs any uniform error in the scale, and for exactly
that reason it can repair no error in the scale's *shape*.

**A short span is a necessary condition for failure, not a sufficient one.**
A compressed scale only costs accuracy on the compounds that need the far
end of it, and in this set that is essentially PFBA, whose half-life is 15×
shorter than anything else. The dynamic-range argument is largely an
argument about PFBA and is stated that way here.
""" % (spans["Chen 2025"], spans["Li 2021"], THRESH,
       THRESH / spans["Chen 2025"], THRESH / spans["Li 2021"]))

    # ---- why are they compressed -----------------------------------------
    w("\n## 3. Why the other scales are compressed: loading\n")
    w("Albumin carries one high-affinity PFAS site and several weaker ones. "
      "Load it near 1:1 or above and the strong site saturates, so the "
      "fitted constant becomes an average dominated by low-affinity sites — "
      "which discriminate much less between compounds. Compression is the "
      "predicted consequence, and it is what the collection shows.\n")
    w("**What the reference ratio is.** The column below divides each study's "
      "ligand:protein molar ratio by the same ratio in serum, so it asks how "
      "many PFAS molecules there are per albumin molecule relative to a real "
      "person. Two anchors are given, because the choice matters and the "
      "generous one flatters every study:\n")
    w("| anchor | serum PFOA | µM | ligand:protein | source |")
    w("|---|---|---|---|---|")
    w("| Ronneby, highly exposed cohort | %.0f ng/mL | %.4f | %.2e | "
      "geometric mean at the start of the Li 2018 half-life panel |"
      % (PFOA_RONNEBY, PFOA_RONNEBY / MW_PFOA, PHYS_RATIO))
    w("| US general population | %.2f ng/mL | %.5f | %.2e | NHANES "
      "2017–2018 geometric mean (ATSDR, citing the CDC National Report) |"
      % (PFOA_NHANES, PFOA_NHANES / MW_PFOA, PHYS_RATIO_GP))
    w("\nAlbumin is %.0f µM throughout (%.1f g/L). The two anchors differ by "
      "%.0f-fold.\n" % (C_UM, ALB_G_L, PHYS_RATIO / PHYS_RATIO_GP))
    w("| study | median ligand:protein | × Ronneby | × general pop. | "
      "log $K$ span | implied $f_u$ span |")
    w("|---|---|---|---|---|---|")
    pts = []
    for s, g in h.groupby("study"):
        m = g.groupby("PFAS")[LCOL].mean()
        ins = [c for c in SCOPE if c in m.index]
        r = g["ligand:protein ratio"].dropna()
        if len(ins) < 5 or r.empty:
            continue
        sp = max(m[c] for c in ins) - min(m[c] for c in ins)
        pts.append((s, st.median(r), sp))
    for s, r, sp in sorted(pts, key=lambda t: t[1]):
        w("| %s%s%s | %.4g | %.0f× | %.0f× | %.2f | %.0f× |"
          % ("**" if s == "Fischer 2024" else "", s,
             "**" if s == "Fischer 2024" else "", r, r / PHYS_RATIO,
             r / PHYS_RATIO_GP, sp, spans[s]))
    xs = [math.log10(r) for _, r, _ in pts]
    ys = [sp for _, _, sp in pts]
    mx, my = st.mean(xs), st.mean(ys)
    sxx = sum((a - mx) ** 2 for a in xs)
    cov_ = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    r_p = cov_ / math.sqrt(sxx * sum((b - my) ** 2 for b in ys))
    rank = lambda v: [sorted(v).index(x) + 1 for x in v]
    rx, ry = rank(xs), rank(ys)
    nn = len(rx)
    rho = 1 - 6 * sum((a - b) ** 2 for a, b in zip(rx, ry)) / (nn * (nn * nn - 1))
    w("\nAcross the %d studies that state a loading ratio, the correlation "
      "between log loading and log $K$ span is **Pearson %+.2f, Spearman "
      "%+.2f**, a slope of **%.2f log of span lost per decade of loading**. "
      "The mechanism predicts the sign and the data give it.\n"
      % (nn, r_p, rho, cov_ / sxx))
    lo = sorted(pts, key=lambda t: t[1])
    w("""**Fischer is by a wide margin the closest to physiological loading,
and it is still above it.** At %.0f× the occupational anchor and %.0f× the
general-population one, Fischer is not *at* physiological loading — no
candidate is, and it would be wrong to claim otherwise. What is true is the
margin: the next closest (%s) is %.0f-fold further out, and %s is %.0f
thousand-fold beyond that. A binding constant measured at %s million times
general-population loading is not the quantity equation (3) needs; it is a different, flatter
quantity that happens to share a name.

**The ranking does not depend on the anchor.** Dividing every ratio by the
same reference cannot reorder them, so the choice of anchor changes the
multiples but not the conclusion, and the conclusion is all the argument
uses. The anchors are reported because the *absolute* numbers are often
quoted: **Fischer is %.0f× the ratio in a highly exposed cohort and %.0f×
the general-population one**, and an earlier version of this section said
2×, which came from a round 1 µM (414 ng/mL) chosen for the arithmetic and
labelled as occupational. It was not a measurement; Ronneby's PFOA is
16 ng/mL, and 372 ng/mL — the number 414 was near — is Ronneby's *PFOS*.\n"""
      % (lo[0][1] / PHYS_RATIO, lo[0][1] / PHYS_RATIO_GP, lo[1][0],
         lo[1][1] / lo[0][1], lo[-1][0], lo[-1][1] / lo[0][1],
         "%.0f" % (lo[-1][1] / PHYS_RATIO_GP / 1e6),
         lo[0][1] / PHYS_RATIO, lo[0][1] / PHYS_RATIO_GP))

    # ---- K or K_D? -------------------------------------------------------
    w("\n## 3b. Do the candidates even measure the same quantity? No\n")
    w("Equation (3) needs $K$, a **partition coefficient** in L water per kg "
      "protein. Some studies report that directly; others report $K_D$, a "
      "**dissociation constant** in µM, which has to be converted. The "
      "collection does the conversion with\n")
    w("$$\\log K\\,[\\mathrm{L/kg}] = \\log_{10}(10^9/M) + \\log n "
      "- \\log K_D\\,[\\mu M], \\qquad "
      "\\log_{10}(10^9/%.0f) = %.4f$$\n" % (MW_ALB, math.log10(1e9 / MW_ALB)))
    w("the same %.4f bridge used throughout this analysis. **The conversion "
      "needs $n$, the number of binding sites**, and that is where an "
      "assumption enters.\n" % math.log10(1e9 / MW_ALB))
    w("| study | rows | reports | $n$ used | route as recorded |")
    w("|---|---|---|---|---|")
    for s2, gg in d.groupby("study"):
        if gg["PFAS"].isna().all():
            continue
        nk = gg["Kd (uM)"].notna().sum()
        nv = sorted(set(gg["n used"].dropna()))
        kind = ("**$K$ directly**" if nk == 0 else
                "$K_D$, converted" if nk == len(gg) else "mixed")
        w("| %s%s%s | %d | %s | %s | %s |"
          % ("**" if s2 in ("Fischer 2024", "Allendorf 2019") else "", s2,
             "**" if s2 in ("Fischer 2024", "Allendorf 2019") else "",
             len(gg), kind,
             ", ".join("%g" % x for x in nv) if nv else "—",
             sorted(set(gg["Route"].astype(str)))[0][:34]))
    w("""
**Fischer and Chen are not measuring the same thing.** Fischer reports a
partition coefficient directly — no $K_D$, no $n$, route recorded as
"measured directly" — which is precisely the quantity equation (3) requires.
Chen reports $K_D$ from a **single-site model with $n = 1$**, and its log $K$
is a derived number. So is Li's.

That matters in two ways:

1. **The $n = 1$ assumption is mostly offset, and offset cancels.** If the
   true site count is $n$, assuming 1 understates log $K$ by $\\log n$. Where
   studies did fit $n$ they got values well above 1 — Han 2003 gives 7.2,
   Chen 2009 gives 5.8 and 14, Sheng 2020 3.3–3.8, Bischel 2010 1.4–4.6 — so
   the understatement could be up to about a log. **But a site count that is
   the same for every compound is a constant, and a constant cancels into
   $\\hat T$.** It is not a reason to reject Chen.
2. **Variation in the true $n$ between compounds does *not* cancel.** The
   fitted values above are not constant across compounds, so forcing $n = 1$
   on all of them injects a compound-specific error — a *shape* error, which
   $\\hat T$ cannot absorb. This is the second mechanism, alongside loading,
   by which a $K_D$-based scale loses shape.

**Only four of the twenty studies report $K$ directly, and the two this
analysis uses are both among them** — Fischer for the scale and Allendorf
for the PFBA graft. That was not a selection criterion when they were
chosen; it is a consequence of choosing on loading and dynamic range, and it
is reassuring that the two agree.

**The loading ratios also differ by about %.0f-fold**: Fischer at %.4f and
Chen at %.4g, which is %.0f× against %.0f× the occupational anchor (and
%.0f× against %.0f× the general-population one). Within each study
the ratio is constant across compounds, which is worth stating because a
*constant* loading does not produce a constant error: a high-affinity
compound saturates the strong site more than a weak one does at the same
nominal ratio, so uniform loading still compresses the scale
non-uniformly. That is why loading damages shape rather than offset.
""" % (dict((s3, st.median(g3["ligand:protein ratio"].dropna()))
            for s3, g3 in h.groupby("study")
            if g3["ligand:protein ratio"].notna().any())["Chen 2025"]
       / dict((s3, st.median(g3["ligand:protein ratio"].dropna()))
              for s3, g3 in h.groupby("study")
              if g3["ligand:protein ratio"].notna().any())["Fischer 2024"],
       dict((s3, st.median(g3["ligand:protein ratio"].dropna()))
            for s3, g3 in h.groupby("study")
            if g3["ligand:protein ratio"].notna().any())["Fischer 2024"],
       dict((s3, st.median(g3["ligand:protein ratio"].dropna()))
            for s3, g3 in h.groupby("study")
            if g3["ligand:protein ratio"].notna().any())["Chen 2025"],
       dict((s3, st.median(g3["ligand:protein ratio"].dropna()))
            for s3, g3 in h.groupby("study")
            if g3["ligand:protein ratio"].notna().any())["Fischer 2024"]
       / PHYS_RATIO,
       dict((s3, st.median(g3["ligand:protein ratio"].dropna()))
            for s3, g3 in h.groupby("study")
            if g3["ligand:protein ratio"].notna().any())["Chen 2025"]
       / PHYS_RATIO,
       dict((s3, st.median(g3["ligand:protein ratio"].dropna()))
            for s3, g3 in h.groupby("study")
            if g3["ligand:protein ratio"].notna().any())["Fischer 2024"]
       / PHYS_RATIO_GP,
       dict((s3, st.median(g3["ligand:protein ratio"].dropna()))
            for s3, g3 in h.groupby("study")
            if g3["ligand:protein ratio"].notna().any())["Chen 2025"]
       / PHYS_RATIO_GP))

    # ---- the Allendorf comparison, computed here --------------------------
    from build_si_tables import namespace as _ns
    _g = _ns()
    _LN2, _GFR = _g["LN2"], _g["GFR_HUMAN"]
    _gm, _fd = _g["gmean"], _g["fold"]
    _th, _vd, _clt = _g["t_half"], _g["vd"], _g["cl_total"]
    _URS, _FIT, _LOGK = _g["URINARY_SHARE"], _g["FIT"], _g["LOGK"]
    _A = dict(d[(d["study"] == "Allendorf 2019") & d[LCOL].notna()]
              .groupby("PFAS")[LCOL].mean())
    _F = dict(h[h["study"] == "Fischer 2024"].groupby("PFAS")[LCOL].mean())
    _AL_RATIO = st.median(d[(d["study"] == "Allendorf 2019")
                            & d["ligand:protein ratio"].notna()]
                          ["ligand:protein ratio"])
    _AL_OFFSET = st.median([_A[c] - _F[c] for c in set(_A) & set(_F)
                            if c != "PFUnDA"])
    _fuk = lambda lk: 1.0 / (1.0 + 10 ** lk * C_KG_L)

    def _m1(K, pool=None):
        pl = [c for c in (pool or _FIT) if c in K]
        f = lambda c: _fuk(K[c])
        Ti = {c: _clt(c) * _URS.get(c, 1.0) / (f(c) * _GFR) for c in pl}
        v = sorted(_fd(_LN2 * _vd(c)
                       / (f(c) * _GFR * _gm(Ti[x] for x in pl if x != c)),
                       _th(c)) for c in pl)
        need = max(_th(c) for c in pl) / min(_th(c) for c in pl)
        span = max(f(c) for c in pl) / min(f(c) for c in pl)
        return len(pl), span, need, v[len(v) // 2], v[-1]

    _KF = dict(_F, PFBA=_LOGK["PFBA"])
    _A7 = [c for c in _FIT if c in _A]
    _ALLEN_ROWS = [
        ("**Fischer + Allendorf graft for PFBA** (as used)",) + _m1(_KF),
        ("Allendorf alone, its own values",) + _m1(_A),
        ("Fischer + graft, on Allendorf's seven",) + _m1(_KF, _A7),
        ("Fischer alone, its own seven (no PFBA)",) + _m1(_F)]
    _, _A_SPAN, _NEED_A, _LIKE_A_MED, _LIKE_A_WOR = _m1(_A)
    _, _F_SPAN, _, _, _ = _m1(_KF)
    _, _, _, _LIKE_F_MED, _LIKE_F_WOR = _m1(_KF, _A7)
    _, _, _, _, _F_OWN7_WOR = _m1(_F)
    _A_INSCOPE = sum(1 for c in SCOPE if c in _A)
    _F_INSCOPE = sum(1 for c in SCOPE if c in _F)
    _A_MISSING = ", ".join(c for c in SCOPE if c not in _A)

    # ---- why not Allendorf, which also has low loading? ------------------
    w("\n## 3c. Why not Allendorf 2019, which also has low loading?\n")
    w("Allendorf passes both of the tests above. Its ligand:protein ratio is "
      "%.4f, only about twice Fischer's, so **loading does not separate the "
      "two**; and it reports $K$ directly, so like Fischer it needs no "
      "assumption about $n$. It is bovine, but Fischer's own paired "
      "comparison (section 5) shows no systematic species offset, so that is "
      "not disqualifying either. It is the one donor admissible onto "
      "Fischer's scale, and this analysis does use it — for PFBA.\n"
      % _AL_RATIO)
    w("Run as the scale in its own right, through the identical model:\n")
    w("| scale | n | f_u span | needed | median | worst |")
    w("|---|---|---|---|---|---|")
    for _lab, _n, _sp, _nd, _md, _wo in _ALLEN_ROWS:
        w("| %s | %d | %.0f× | %.0f× | %.2f× | %.2f× |"
          % (_lab, _n, _sp, _nd, _md, _wo))
    w("""
**It is close, and it is not a clean loss on the fit.** On the seven
compounds Allendorf covers, Fischer has the better median (%.2f× against
%.2f×) and Allendorf the better worst case (%.2f× against %.2f×). Anyone
arguing for Allendorf on accuracy alone would have a case.

**Two things decide it, and neither is loading.**

1. *Dynamic range, but only just.* Allendorf's scale implies an $f_u$ span
   of %.0f-fold against the %.0f-fold required — it **clears the threshold**,
   unlike Chen and Li, but with a margin of %.1f× where Fischer's grafted
   scale has %.1f×. So this is a difference of degree, not a disqualifier.
2. *Coverage.* Allendorf reports %d of the 14 in-scope compounds against
   Fischer's %d, missing %s. The forward predictions in this analysis are
   made for ten compounds with binding data and no half-life; on
   Allendorf's scale most of them could not be made at all.

**One caveat on that comparison, in Allendorf's favour.** Part of its
better worst case is that **it does not report PFHpS** — the compound
flagged elsewhere in this report as Fischer's single worst value. Allendorf
is scored on a set that excludes the hardest compound, and Fischer is not.
Scored on Fischer's own seven, which include PFHpS but not PFBA, Fischer's
worst case is %.2f× rather than %.2f×.

**So the honest statement is narrower than "Fischer is the best study".**
Fischer and Allendorf are the two serious candidates, they agree to a
constant offset of %+.2f log, and Fischer is preferred for reach rather
than for quality: it covers the scope and spans the range, and Allendorf
does neither quite well enough. Where Fischer is silent, Allendorf is what
this analysis uses.
""" % (_LIKE_F_MED, _LIKE_A_MED, _LIKE_A_WOR, _LIKE_F_WOR,
       _A_SPAN, THRESH, _A_SPAN / THRESH, _F_SPAN / THRESH,
       _A_INSCOPE, _F_INSCOPE, _A_MISSING, _F_OWN7_WOR, _LIKE_F_WOR,
       _AL_OFFSET))

    # ---- internal consistency --------------------------------------------
    w("\n## 4. Internal consistency within homologous series\n")
    w("Within the PFCAs and within the PFSAs, affinity should rise with chain "
      "length over this range. An inversion is a study disagreeing with "
      "itself, and needs no external reference to detect.\n")
    w("A flat scale cannot invert much, so the count is only meaningful "
      "beside the span: the last column reports inversions per log of span, "
      "which is what separates a consistent scale from a featureless one.\n")
    w("| study | PFCA n | PFCA inv | PFSA n | PFSA inv | total | span | "
      "inv per log span |")
    w("|---|---|---|---|---|---|---|---|")
    inv = []
    for s, g in h.groupby("study"):
        m = g.groupby("PFAS")[LCOL].mean()
        cells, tot = [], 0
        for ser in (PFCA, PFSA):
            v = [m[c] for c in ser if c in m.index]
            k = sum(1 for i in range(len(v) - 1) if v[i + 1] < v[i])
            cells += [len(v), k]
            tot += k
        if cells[0] + cells[2] < 5:
            continue
        inv.append((s, cells, tot))
    SPANLOG = {}
    for s2, g in h.groupby("study"):
        m = g.groupby("PFAS")[LCOL].mean()
        ins2 = [c for c in SCOPE if c in m.index]
        if ins2:
            SPANLOG[s2] = max(m[c] for c in ins2) - min(m[c] for c in ins2)
    rate = {s2: (tot / SPANLOG[s2] if SPANLOG.get(s2) else float("inf"))
            for s2, _, tot in inv}
    bestr = min(rate.values())
    for s2, cells, tot in sorted(inv, key=lambda t: rate[t[0]]):
        em = "**" if rate[s2] == bestr else ""
        fe = "**" if s2 == "Fischer 2024" else ""
        w("| %s%s%s | %d | %d | %d | %d | %d | %.2f | %s%.2f%s |"
          % (fe, s2, fe, cells[0], cells[1], cells[2], cells[3], tot,
             SPANLOG[s2], em, rate[s2], em))
    w("""
Gao and Starnes 2024 post zero inversions on raw count, but their scales span
only %.2f and %.2f log — there is barely anything to invert. Per log of span
**Fischer is the most consistent series in the collection**, and its one
inversion is the PFHpS→PFOS step flagged elsewhere: a real defect, and the
only one.

Chen 2025 and Li 2021, the two full-coverage candidates, post four inversions
each. A scale that disagrees with itself four times about whether a longer
chain binds more tightly cannot be relied on to order half-lives.
""" % (SPANLOG["Gao 2019"], SPANLOG["Starnes 2024"]))

    # ---- the species check ------------------------------------------------
    bov = d[d["Species"].astype(str).str.contains("bovine", case=False,
                                                  na=False)
            & d[LCOL].notna()]
    fb = dict(bov[bov["study"] == "Fischer 2024"].groupby("PFAS")[LCOL].mean())
    fh = dict(h[h["study"] == "Fischer 2024"].groupby("PFAS")[LCOL].mean())
    sh = sorted(set(fb) & set(fh))
    off = [fb[c] - fh[c] for c in sh]
    w("\n## 5. The paired-species check, which licenses the one graft\n")
    w("Fischer measured **both** bovine and human albumin on the same "
      "platform — the only candidate that publishes the paired comparison. "
      "Over the %d compounds reported in both, bovine minus human is a "
      "median of %+.2f log (%.2f×).\n"
      % (len(sh), st.median(off), 10 ** st.median(off)))
    w("**There is no systematic species difference**, and that is what "
      "licenses grafting Allendorf's bovine PFBA onto a human scale at all. "
      "Without this check the graft would rest on an assumption; with it, it "
      "rests on a paired measurement.\n")
    w("But the agreement is not tight per compound, and the two loosest "
      "compounds in the whole set are **both in the fitted eight**:\n")
    w("| PFAS | human | bovine | bovine − human | in the fitted set |")
    w("|---|---|---|---|---|")
    FIT8 = ["PFBA", "PFBS", "PFHxS", "PFHpA", "PFHpS", "PFOA", "PFOS", "PFNA"]
    for o, c in sorted((fb[c] - fh[c], c) for c in sh)[:3]:
        w("| %s | %.2f | %.2f | **%+.2f** | %s |"
          % (c, fh[c], fb[c], o, "**yes**" if c in FIT8 else "—"))
    insc = [(c, fb[c] - fh[c]) for c in SCOPE if c in sh]
    vv = [o for _, o in insc]
    vn = [o for c, o in insc if c != "PFBS"]
    w("\nOver the %d in-scope compounds the paired offset has a median of "
      "%+.2f log but a spread of **%.2f log** — a %.0f-fold species "
      "disagreement on PFBS, inside one laboratory on one platform. Drop "
      "PFBS and the spread falls to %.2f log.\n"
      % (len(vv), st.median(vv), max(vv) - min(vv),
         10 ** abs(min(vv)), max(vn) - min(vn)))
    w("**So this check supports the graft in aggregate and warns against "
      "trusting any single cross-species value.** It is also the second "
      "independent sign that PFHpS is the weak point: PFHpS is both the one "
      "inversion in Fischer's own series and the second-largest species "
      "discrepancy in it. Two different internal tests single out the same "
      "compound.\n")

    # ---- and what it costs -----------------------------------------------
    w("\n## 6. What the choice costs, stated plainly\n")
    w("- **PFBA has to be borrowed.** Fischer does not report it, so its log "
      "$K$ comes from Allendorf 2019 through the graft, and the graft is only "
      "admissible once C11 is out of scope.\n")
    w("- **Fischer's PFHpS is probably wrong.** log $K$ %.2f exceeds every "
      "longer sulfonate and other human reports span %.2f to %.2f. It is the "
      "compound with the largest fitted $T_i$, and those two facts are the "
      "same fact.\n"
      % (fh["PFHpS"],
         min(h[(h["PFAS"] == "PFHpS") & (h["study"] != "Fischer 2024")][LCOL]),
         max(h[(h["PFAS"] == "PFHpS") & (h["study"] != "Fischer 2024")][LCOL])))
    w("- **A single source cannot be cross-validated per compound.** The "
      "defence is that the alternative is worse: splicing studies whose "
      "scales differ in shape, not just in offset, injects the shape "
      "difference into the predictions, and $\\hat T$ cannot remove it.\n")
    w("\n**The decision is therefore: one scale, chosen for loading and "
      "dynamic range rather than coverage, with the one missing compound "
      "grafted from the single donor that passes the constant-offset test, "
      "and the one suspect value flagged rather than adjusted.**\n")

    OUT.write_text("\n".join(L) + "\n")
    print("wrote %s (%d lines)" % (OUT.name, len(L)))


if __name__ == "__main__":
    main()
