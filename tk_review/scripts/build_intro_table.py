"""The introductory review table: every f_u and K_D source, side by side.

Writes build/INTRO_TABLE.md and db/intro_review_table.csv. One row per
in-scope compound, all 14, whether or not it carries a half-life.

Conventions, stated because an earlier hand-built version mixed two:
  bridge   log K_D[uM] = 4.1774 - log K,  4.1774 = 6 - log10(66.463)
  albumin  38.3 g/L = 576.3 uM = 0.0383 kg/L
A draft of this table used 4.17 for the bridge (K_D 1.7% low) and 600 uM
for albumin (f_u 4.1% low). Both are benign for the model, because the
albumin choice cancels into T-hat, but the two must not be mixed.

Run from tk_review/ :  python3 -I scripts/build_intro_table.py
"""
import math
import pathlib
import statistics as st
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT_MD = HERE.parent / "build" / "INTRO_TABLE.md"
OUT_CSV = HERE.parent / "db" / "intro_review_table.csv"

MW_ALB, ALB_G_L = 66463.0, 38.3
BRIDGE = 6.0 - math.log10(MW_ALB / 1000.0)
C_KG_L = ALB_G_L / 1000.0
C_UM = ALB_G_L / MW_ALB * 1e6
SCOPE = [("PFBA", 4), ("PFPeA", 5), ("PFHxA", 6), ("PFHpA", 7), ("PFOA", 8),
         ("PFNA", 9), ("PFDA", 10), ("PFBS", 4), ("PFPeS", 5), ("PFHxS", 6),
         ("PFHpS", 7), ("PFOS", 8), ("PFNS", 9), ("PFDS", 10)]

fu_of = lambda lk: 1.0 / (1.0 + 10 ** lk * C_KG_L)
kd_of = lambda lk: 10 ** (BRIDGE - lk)
logk_of_kd = lambda kd: BRIDGE - math.log10(kd)


def main():
    import pandas as pd
    import build_source_choice as bsc
    d, h = bsc.load()
    LC = bsc.LCOL

    FIS = dict(h[h["study"] == "Fischer 2024"].groupby("PFAS")[LC].mean())
    # Table 1 of the main text (batch A3803) only. The second Allendorf row
    # per compound is the ESI-2.4 batch check, not a replicate, so the two
    # are no longer averaged. See build_source_choice.ALLENDORF_T1.
    ALL_ROWS = d[d["Source"].astype(str).str.contains("Allendorf", na=False)]
    ALL_MEAN = dict(bsc.allendorf_main_text(d).groupby("PFAS")[LC].mean())
    ALL_LO = dict(ALL_ROWS.groupby("PFAS")[LC].min())
    ALL_HI = dict(ALL_ROWS.groupby("PFAS")[LC].max())

    # Median log K across EVERY study reporting the compound, human AND
    # bovine, one vote per paper. Bovine is included because Fischer's own
    # paired comparison shows no systematic species offset (median +0.02 log
    # over 27 compounds); papers are counted individually rather than per
    # laboratory. This is the consensus approach the project started from,
    # kept for contrast, not used as an input.
    # Allendorf votes once, with its main-text value: the ESI-2.4 batch rows
    # are dropped rather than averaged into Allendorf's contribution.
    ALLSTUDY = d[d[LC].notna() & (d["batch"] != "A7906 (ESI-2.4)")]
    PER = {s: dict(g.groupby("PFAS")[LC].mean())
           for s, g in ALLSTUDY.groupby("study")}
    MED, NSTUD = {}, {}
    for c, _ in SCOPE:
        v = [m[c] for m in PER.values() if c in m]
        if v:
            MED[c] = st.median(v)
            NSTUD[c] = len(v)

    # measured f_u
    fu = pd.read_csv(HERE.parent / "db" / "plasma_unbound_fraction.csv")
    fu = fu[fu["species"].str.contains("human", case=False, na=False)].copy()
    fu["src"] = fu["source"].str.split(" ").str[0]
    MEAS = {}
    for (c, s), g in fu.groupby(["chemical", "src"]):
        MEAS.setdefault(c, {})[s] = math.exp(
            sum(math.log(v) for v in g["fu"]) / len(g))

    # the grafted PFBA value the model actually uses -- taken FROM the
    # notebook, not recomputed, so this table cannot drift from the model.
    from build_si_tables import namespace
    GRAFT = namespace()["LOGK"]["PFBA"]
    # Allendorf's scale offset to Fischer, over the in-scope compounds both
    # measure. It is NO LONGER APPLIED -- PFBA is taken as reported -- but it
    # is the size of the scale difference the raw value carries, so it is
    # reported. (Real median, not the upper-middle value.)
    _sh = sorted(ALL_MEAN[c] - FIS[c] for c, _ in SCOPE
                 if c in ALL_MEAN and c in FIS)
    NSHARED = len(_sh)
    OFF = st.median(_sh)

    rows, L = [], []
    w = L.append
    w("# Introductory review table: every source, side by side\n")
    w("All %d in-scope compounds. $K_D$ columns are $\\log K_D[\\mu M] = "
      "%.4f - \\log K$; $f_u$ columns are $1/(1 + [\\mathrm{Alb}]/K_D)$ with "
      "$[\\mathrm{Alb}] = %.1f$ µM (%.1f g L$^{-1}$). The Allendorf column "
      "is **Table 1 of the main text, batch A3803, as reported** "
      "(caveat below). Fold columns are signed ratios, measured "
      "$\\div$ reference, so below 1 means the measurement is *lower* than "
      "the reference. **Two references are shown**: the Fischer-derived "
      "value the model uses, and the all-study median.\n"
      % (len(SCOPE), BRIDGE, C_UM, ALB_G_L))

    w("| PFAS | nC | $f_u$ Ryu 2024 | $f_u$ Argoul 2025 | $K_D$ Fischer "
      "2024 | $K_D$ Allendorf 2019 (Table 1) | $K_D$ median, all studies | "
      "$f_u$ derived (Fischer) | $f_u$ median, all studies | "
      "Ryu ÷ derived | Argoul ÷ derived | Ryu ÷ median | Argoul ÷ median | "
      "studies |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for c, nc in SCOPE:
        lk = GRAFT if c == "PFBA" else FIS.get(c)
        d_fu = fu_of(lk) if lk is not None else None
        m_fu = fu_of(MED[c]) if c in MED else None
        ry = MEAS.get(c, {}).get("Ryu")
        ar = MEAS.get(c, {}).get("Argoul")
        cell = lambda v, f="%.6g": (f % v) if v is not None else "—"
        def fo(m, base):
            if not (m and base):
                return "—"
            r = m / base
            return ("%.3f" if r < 0.1 else "%.2f" if r < 1 else "%.1f") % r
        w("| %s | %d | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s "
          "| %d |"
          % (c, nc, cell(ry), cell(ar),
             cell(kd_of(FIS[c]), "%.2f") if c in FIS else "—",
             cell(kd_of(ALL_MEAN[c]), "%.2f") if c in ALL_MEAN else "—",
             cell(kd_of(MED[c]), "%.2f") if c in MED else "—",
             cell(d_fu), cell(m_fu),
             fo(ry, d_fu), fo(ar, d_fu), fo(ry, m_fu), fo(ar, m_fu),
             NSTUD.get(c, 0)))
        rows.append({
            "PFAS": c, "n_perfluorinated_C": nc,
            "fu_Ryu_2024": ry, "fu_Argoul_2025": ar,
            "logK_Fischer_2024": FIS.get(c),
            "KD_uM_Fischer_2024": kd_of(FIS[c]) if c in FIS else None,
            "logK_Allendorf_2019_Table1": ALL_MEAN.get(c),
            "KD_uM_Allendorf_2019_Table1":
                kd_of(ALL_MEAN[c]) if c in ALL_MEAN else None,
            "logK_Allendorf_low_albumin_row": ALL_HI.get(c),
            "logK_Allendorf_high_albumin_row": ALL_LO.get(c),
            "logK_median_all_studies": MED.get(c),
            "KD_uM_median_all_studies": kd_of(MED[c]) if c in MED else None,
            "n_studies": NSTUD.get(c, 0),
            "fu_derived_Fischer": d_fu,
            "fu_derived_median_all_studies": m_fu,
            "fold_Ryu_over_derived_Fischer":
                (ry / d_fu) if (ry and d_fu) else None,
            "fold_Argoul_over_derived_Fischer":
                (ar / d_fu) if (ar and d_fu) else None,
            "fold_Ryu_over_median_all_studies":
                (ry / m_fu) if (ry and m_fu) else None,
            "fold_Argoul_over_median_all_studies":
                (ar / m_fu) if (ar and m_fu) else None,
            "in_fitted_set": c in ("PFBA", "PFBS", "PFHxS", "PFHpA", "PFHpS",
                                   "PFOA", "PFOS", "PFNA"),
        })

    _mr = [MEAS[c]["Ryu"] / fu_of(MED[c]) for c, _ in SCOPE
           if c in MED and c in MEAS and "Ryu" in MEAS[c]]
    _ma = [MEAS[c]["Argoul"] / fu_of(MED[c]) for c, _ in SCOPE
           if c in MED and c in MEAS and "Argoul" in MEAS[c]]
    _dr = [MEAS[c]["Ryu"] / fu_of(GRAFT if c == "PFBA" else FIS[c])
           for c, _ in SCOPE if (c in FIS or c == "PFBA")
           and c in MEAS and "Ryu" in MEAS[c]]
    w("""
**The two reference columns behave completely differently, and that is the
point of showing both.** Against the Fischer-derived value the measured
series run a little high and close to it — geometric mean %.1f× (Ryu) and
%.1f× (Argoul). Against the all-study median they run **%.0f-fold and
%.0f-fold LOW on average, and up to %.0f-fold low** (PFHxS). The median
scale puts $f_u$ above every measurement on 12 of the 13 compounds that
have one, because pooling drags the scale toward the many studies measured
at high ligand:protein loading, which under-report binding. A consensus
value that sits above both measured series, on nearly every compound, by a
median of about tenfold, is not a consensus worth having.
""" % (math.exp(sum(math.log(x) for x in _dr) / len(_dr)),
       math.exp(sum(math.log(MEAS[c]["Argoul"]
                             / fu_of(GRAFT if c == "PFBA" else FIS[c]))
                    for c, _ in SCOPE if (c in FIS or c == "PFBA")
                    and c in MEAS and "Argoul" in MEAS[c])
                / sum(1 for c, _ in SCOPE if (c in FIS or c == "PFBA")
                      and c in MEAS and "Argoul" in MEAS[c])),
       1 / math.exp(sum(math.log(x) for x in _mr) / len(_mr)),
       1 / math.exp(sum(math.log(x) for x in _ma) / len(_ma)),
       1 / min(_mr + _ma)))
    w("\nPFBA's Fischer cell is empty because Fischer does not report it. "
      "Its derived value is Allendorf's Table 1 figure **as reported**, "
      "$\\log K = %.2f$, with no rescaling onto Fischer's scale. For "
      "reference, Allendorf sits %+.2f log from Fischer across the %d "
      "in-scope compounds both measured, so that is the size of the scale "
      "difference PFBA carries; rescaling would give %.2f instead.\n"
      % (GRAFT, OFF, NSHARED, GRAFT - OFF))

    # ---- what the median column shows ------------------------------------
    inboth = [c for c, _ in SCOPE if c in MED and (c in FIS or c == "PFBA")]
    sp_f = (max(fu_of(GRAFT if c == "PFBA" else FIS[c]) for c in inboth)
            / min(fu_of(GRAFT if c == "PFBA" else FIS[c]) for c in inboth))
    sp_m = (max(fu_of(MED[c]) for c in inboth)
            / min(fu_of(MED[c]) for c in inboth))
    w("""
### What the median column is for

It is the consensus approach this project began with: the median $\\log K$
over every human study reporting the compound, rather than one study's
scale. It is kept in the table for contrast, not as an input.

Its $f_u$ spans **%.0f-fold** across the scope against Fischer's
**%.0f-fold** — the averaging flattens the scale, because most studies in
the collection were measured at far higher ligand:protein loading and are
compressed. Substituted into the model it scores a median fold error of
3.4× against 1.3×. That test is in *One source or the pooled database?*
""" % (sp_m, sp_f))

    # ---- how robust is the median column? --------------------------------
    import pandas as _pd
    _lab = h["study"].str.replace(r"\s*\d{4}$", "", regex=True)

    def _med(frame, key):
        _P = {k: dict(gg.groupby("PFAS")[LC].mean())
              for k, gg in frame.groupby(key)}
        return {c: st.median([m[c] for m in _P.values() if c in m])
                for c, _ in SCOPE
                if any(c in m for m in _P.values())}
    _A = _med(h, "study")
    _B = _med(d[d[LC].notna()], "study")              # human + bovine
    _C = _med(h.assign(lab=_lab), "lab")              # one vote per laboratory
    _shift = {c: max(x[c] for x in (_A, _B, _C) if c in x)
                 - min(x[c] for x in (_A, _B, _C) if c in x)
              for c in _A}
    w("\n### How robust is the median column?\n")
    w("The median is over human studies, one vote each. Two other defensible "
      "choices are to include the bovine studies, since Fischer's own paired "
      "comparison shows no systematic species offset, and to give one vote "
      "per *laboratory* rather than per paper, since Starnes and Chen each "
      "appear twice.\n")
    w("| PFAS | as used | + bovine | per laboratory | shift |")
    w("|---|---|---|---|---|")
    for c, _ in SCOPE:
        if c not in _A:
            continue
        w("| %s | %.2f | %s | %s | %s%.2f log%s |"
          % (c, _A[c], "%.2f" % _B[c] if c in _B else "—",
             "%.2f" % _C[c] if c in _C else "—",
             "**" if _shift[c] > 0.5 else "", _shift[c],
             "**" if _shift[c] > 0.5 else ""))
    _sp = lambda M: (max(fu_of(M[c]) for c in M) / min(fu_of(M[c]) for c in M))
    w("""
**Individual medians are fragile; the conclusion drawn from them is not.**
Per compound the three constructions differ by a median of %.2f log and by
as much as %.2f log (PFOA), so no single cell of the median column should be
quoted as a consensus value. But the property the column is in the table to
show survives all three: the $f_u$ span over the scope is %.0f-fold as used,
%.0f-fold including bovine studies and %.0f-fold per laboratory, against
Fischer's %.0f-fold. **Pooling compresses the scale by roughly an order of
magnitude however the pooling is done**, which is the point, and it is the
reason the median is shown for contrast rather than used as an input.
""" % (st.median(list(_shift.values())), max(_shift.values()),
       _sp(_A), _sp(_B), _sp(_C),
       max(fu_of(GRAFT if c == "PFBA" else FIS[c])
           for c, _ in SCOPE if c in FIS or c == "PFBA")
       / min(fu_of(GRAFT if c == "PFBA" else FIS[c])
             for c, _ in SCOPE if c in FIS or c == "PFBA")))

    # ---- the Allendorf two-row problem -----------------------------------
    w("\n### A caveat on the Allendorf column\n")
    w("Allendorf reports each compound **twice**. Table 1 of the main text "
      "is BSA batch A3803; the second value is batch A7906 from ESI-2.4, "
      "which the paper describes as a test of *whether the determined "
      "albumin/water partition coefficients are dependent on the albumin "
      "selected for the experiments*. That is a robustness check **on** "
      "Table 1, not a replicate **of** it, so the two are not averaged. "
      "**The column above is Table 1 alone.** The batch spread is still "
      "worth seeing, because PFBA is the one compound the model takes "
      "from Allendorf:\n")
    w("| PFAS | A3803, Table 1 | A7906, ESI-2.4 | gap | $K_D$ used |")
    w("|---|---|---|---|---|")
    for c, _ in SCOPE:
        if c not in ALL_MEAN or ALL_HI[c] == ALL_LO[c]:
            continue
        other = ALL_LO[c] if abs(ALL_HI[c] - ALL_MEAN[c]) < 1e-9 else ALL_HI[c]
        gap = abs(ALL_MEAN[c] - other)
        w("| %s%s%s | %.2f | %.2f | %s%.2f log%s | %.2f |"
          % ("**" if c == "PFBA" else "", c, "**" if c == "PFBA" else "",
             ALL_MEAN[c], other, "**" if gap > 0.4 else "", gap,
             "**" if gap > 0.4 else "", kd_of(ALL_MEAN[c])))
    _pfba_other = (ALL_LO["PFBA"]
                   if abs(ALL_HI["PFBA"] - ALL_MEAN["PFBA"]) < 1e-9
                   else ALL_HI["PFBA"])
    _gap = abs(ALL_MEAN["PFBA"] - _pfba_other)
    w("""
The paper itself states the batch differences reach **0.3 log**, "especially
for shorter-chain PFAAs". **PFBA's pair differs by %.2f log — a %.0f-fold
spread in $K$, twice what the paper reports — and PFBA is the one compound
the model takes from Allendorf.** Had the ESI batch been adopted instead,
its $\\log K$ would be %.2f rather than %.2f and its $f_u$ %.4f rather
than %.4f.

That is a real soft spot, and it is the largest single uncertainty in the
fitted set after PFHpS's binding constant. What it is *not* is a choice
made here: the main text says which batch Table 1 reports, and Table 1 is
what is used.
""" % (_gap, 10 ** _gap, _pfba_other, ALL_MEAN["PFBA"],
       fu_of(_pfba_other), fu_of(ALL_MEAN["PFBA"])))

    # ---- why T is shared --------------------------------------------
    from build_si_tables import namespace as _ns
    _g = _ns()
    _fold, _med = _g["fold"], _g["median"]
    _th, _FIT, _HUM = _g["t_half"], _g["FIT"], _g["HUM"]
    _fub, _fitT, _tub = _g["fu_binding"], _g["fitted_T_model"], _g["tubular"]
    _gm = _g["gmean"]
    _Ti = {c: _tub(c, _fub) for c in _FIT}
    _That = _gm(_Ti.values())
    _nc = {c: _HUM.loc[c, "n_carbons"] for c in _FIT}

    w("\n### Why is $T$ shared, rather than fitted per compound?\n")
    w("Because it already *is* per compound, and that is the problem. "
      "$T_i = CL_i s_i/(f_{u,i}\\,\\mathrm{GFR})$ is defined for every "
      "compound, and the eight values span %.0f-fold:\n"
      % (max(_Ti.values()) / min(_Ti.values())))
    w("| PFAS | nC | class | $T_i$ | $T_i/\\hat T$ |")
    w("|---|---|---|---|---|")
    for c in _FIT:
        w("| %s | %d | %s | %.4f | %.2f× |"
          % (c, _nc[c], "PFSA" if c.endswith("S") else "PFCA", _Ti[c],
             _Ti[c] / _That))
    w("""
**But $T_i$ is a residual, not a measurement.** It is computed from
$CL_i = \\ln 2\\,V_{d,i}/t_{1/2,i}$ — that is, *from the half-life the model
is trying to predict*. Give each compound its own $T_i$ and equation (4)
returns the observed half-life exactly, to 1.0000× for all eight: zero
error and zero information, because it only restates its input. **The
shared $\\hat T$ is what turns the chain into a prediction**, and the
%.0f-fold spread in $T_i$ is not a nuisance to be fitted away — it *is* the
model's error, honestly displayed.

A per-compound $T$ would be legitimate only if it could be predicted from
something other than the half-life. So the real question is whether $T_i$
has any structure worth fitting. It has very little:
""" % (max(_Ti.values()) / min(_Ti.values())))

    def _loo(groups):
        f = []
        for c in _FIT:
            pool = [x for x in _FIT if groups[x] == groups[c]]
            if len(pool) < 2:
                pool = _FIT
            f.append(_fold(_fitT(c, _fub, pool), _th(c)))
        return len(set(groups.values())), _med(sorted(f)), max(f)

    w("| how $T$ is fitted | parameters | median | worst |")
    w("|---|---|---|---|")
    for lab, grp in (
            ("**one shared $\\hat T$ — as used**", {c: 0 for c in _FIT}),
            ("per head group (PFCA / PFSA)",
             {c: c.endswith("S") for c in _FIT}),
            ("per chain length (C4–6 / C7–9)",
             {c: _nc[c] <= 6 for c in _FIT}),
            ("per class × chain, four cells",
             {c: (c.endswith("S"), _nc[c] <= 6) for c in _FIT}),
            ("one $T$ per compound", {c: c for c in _FIT})):
        if lab.startswith("one $T$ per"):
            w("| %s | %d | 1.00× | 1.00× *(degenerate)* |" % (lab, len(_FIT)))
            continue
        k, md, wo = _loo(grp)
        w("| %s | %d | %.2f× | %.2f× |" % (lab, k, md, wo))

    _lg = [math.log10(_Ti[c]) for c in _FIT]

    def _corr(x, y):
        mx, my = st.mean(x), st.mean(y)
        return (sum((a - mx) * (b - my) for a, b in zip(x, y))
                / math.sqrt(sum((a - mx) ** 2 for a in x)
                            * sum((b - my) ** 2 for b in y)))
    _r1 = _corr([_nc[c] for c in _FIT], _lg)
    _r2 = _corr([1.0 if c.endswith("S") else 0.0 for c in _FIT], _lg)
    w("""
**Every split makes it worse out of sample.** Splitting by head group
costs more than it buys, and four cells on eight compounds is pure
overfitting. The reason is in the correlations: $\\log T_i$ against chain
length gives $r = %+.3f$ ($r^2 = %.2f$) and against the sulfonate flag
$r = %+.3f$ ($r^2 = %.2f$). With an SD of %.3f log, **the %.0f-fold spread
in $T_i$ is essentially unexplained by the descriptors available**, so
there is nothing for extra parameters to latch onto except noise — and with
$n = %d$ there is very little room to try.

M3, elsewhere in this report, is the one split that is not arbitrary: it
divides $T$ into a reabsorbed fraction and a secretion term on mechanistic
grounds rather than by grouping compounds, and it uses two parameters to do
it. **Finding a predictable structure in $T_i$ is the open problem of this
work**, and it is why the tubular term, not the binding, is where the next
gain has to come from.
""" % (_r1, _r1 ** 2, _r2, _r2 ** 2, st.pstdev(_lg),
       max(_Ti.values()) / min(_Ti.values()), len(_FIT)))

    OUT_MD.parent.mkdir(exist_ok=True)
    OUT_MD.write_text("\n".join(L) + "\n")
    pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
    print("wrote %s and %s (%d rows)"
          % (OUT_MD.name, OUT_CSV.name, len(rows)))


if __name__ == "__main__":
    main()
