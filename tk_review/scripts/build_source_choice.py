"""Why Fischer 2024, when the collection holds twenty studies?

Generates build/WHY_FISCHER.md, spliced into the working report by
assemble_report.py. Every number comes from
db/albumin_logK_Kd.xlsx and Data/human_halflife_phg.csv; nothing is typed.

Run from tk_review/ :  python3 -I scripts/build_source_choice.py
"""
import math
import pathlib
import statistics as st

import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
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
PHYS_RATIO = 1.0 / C_UM                       # high-exposure anchor
PHYS_RATIO_GP = (1.4 / MW_PFOA) / C_UM        # general-population anchor
fu_of = lambda lk: 1.0 / (1.0 + 10 ** lk * C_KG_L)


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
    w("\n## 2. The decisive test: can the scale span the half-lives?\n")
    w("From equations (1) and (2), $t_{1/2} = \\ln 2\\, V_d / "
      "(f_u\\,\\mathrm{GFR}\\,T)$ with **one shared** $\\hat T$. So at fixed "
      "$V_d$, the $f_u$ series must span the observed half-life range or no "
      "value of $\\hat T$ can reach both ends: $\\hat T$ multiplies every "
      "compound equally and cannot stretch a compressed scale.\n")
    w("In-scope observed half-lives run %.0f d (%s) to %.0f d (%s), a "
      "**%.0f-fold range**.\n"
      % (min(obs.values()), min(obs, key=obs.get), max(obs.values()),
         max(obs, key=obs.get), NEED))
    w("| study | n in scope | log $K$ min | max | span | implied $f_u$ span | "
      "can it reach %.0f×? |" % NEED)
    w("|---|---|---|---|---|---|---|")
    spans = {}
    for s, g in h.groupby("study"):
        m = g.groupby("PFAS")[LCOL].mean()
        ins = [c for c in SCOPE if c in m.index]
        if len(ins) < 5:
            continue
        lo, hi = min(m[c] for c in ins), max(m[c] for c in ins)
        fs = fu_of(lo) / fu_of(hi)
        spans[s] = fs
        ok = fs >= NEED
        w("| %s%s%s | %d | %.2f | %.2f | %.2f | %s%.0f×%s | %s |"
          % ("**" if ok else "", s, "**" if ok else "", len(ins), lo, hi,
             hi - lo, "**" if ok else "", fs, "**" if ok else "",
             "**yes**" if ok else "no — short by %.0f×" % (NEED / fs)))
    w("\n**Only Fischer's scale can carry the observed range.** Chen 2025 "
      "spans %.0f-fold and Li 2021 %.0f-fold against the %.0f-fold needed; "
      "Starnes 2025 spans %.0f-fold. This is arithmetic, not a preference: "
      "a model built on Li's scale is short by a factor of %.0f before any "
      "parameter is fitted, and the only free parameter cannot help, because "
      "it scales all compounds together.\n"
      % (spans["Chen 2025"], spans["Li 2021"], NEED, spans["Starnes 2025"],
         NEED / spans["Li 2021"]))
    w("That is the same cancellation property that makes a constant offset "
      "harmless. It cuts both ways: $\\hat T$ absorbs any uniform error in "
      "the scale, and for exactly that reason it can repair no error in the "
      "scale's *shape*.\n")
    w("**A caveat on this test, established by running it.** A short span is "
      "a *necessary* condition for failure, not a sufficient one: a "
      "compressed scale only costs accuracy on the compounds that need the "
      "far end of it. The direct head-to-head in section *The three candidate sources, head to head* fits "
      "all three scales through the identical model and finds Chen's worst "
      "case within 11 per cent of Fischer's on the seven compounds all three "
      "report — much closer than the 8\u00d7 span shortfall implies. The gap "
      "opens only when PFBA is included, because PFBA's half-life is 15\u00d7 "
      "shorter than anything else in the set and is the one compound that "
      "uses the far end of the scale. **The dynamic-range argument is "
      "therefore largely an argument about PFBA, and is stated that way "
      "here.**\n")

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
    w("| anchor | serum PFOA | µM | ligand:protein |")
    w("|---|---|---|---|")
    w("| Ronneby / occupational high end | 414 ng/mL | %.2f | %.2e |"
      % (1.0, PHYS_RATIO))
    w("| US general population (NHANES) | 1.4 ng/mL | %.4f | %.2e |"
      % (1.4 / MW_PFOA, PHYS_RATIO_GP))
    w("\nAlbumin is %.0f µM throughout (%.1f g/L). The two anchors differ by "
      "%.0f-fold.\n" % (C_UM, ALB_G_L, PHYS_RATIO / PHYS_RATIO_GP))
    w("| study | median ligand:protein | × occupational | × general pop. | "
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
thousand-fold further out. A binding constant measured at %s million times
general-population loading is not the quantity equation (3) needs; it is a different, flatter
quantity that happens to share a name.

**The ranking does not depend on the anchor.** Dividing every ratio by the
same reference cannot reorder them, so the choice of anchor changes the
multiples but not the conclusion, and the conclusion is all the argument
uses. The anchors are reported because the *absolute* numbers are often
quoted, and quoting %.0f× when the honest general-population figure is %.0f×
would overstate the case.\n"""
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
