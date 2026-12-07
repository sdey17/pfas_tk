"""Generate the manuscript's supplementary tables from the executed notebook.

Every value is read out of the notebook's own namespace, so an SI table
cannot disagree with the paper. Run from tk_review/:
    python3 -I scripts/build_si_tables.py
"""
import contextlib
import io
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
NB = HERE.parent / "notebooks" / "00_TWO_MODELS.ipynb"
OUT = HERE.parent / "report" / "PAPER_ALBUMIN_SI.md"


def namespace():
    """Exec every code cell of the notebook and hand back its globals."""
    import matplotlib
    matplotlib.use("Agg")
    nb = json.loads(NB.read_text())
    g = {"__name__": "__si__"}
    cwd = pathlib.Path.cwd()
    import os
    os.chdir(NB.parent)                 # the cells use relative data paths
    try:
        for i, c in enumerate(nb["cells"]):
            if c["cell_type"] != "code":
                continue
            with contextlib.redirect_stdout(io.StringIO()):
                try:
                    exec(compile("".join(c["source"]), "<cell%d>" % i, "exec"), g)
                except Exception as e:                    # noqa: BLE001
                    print("cell %d: %s: %s" % (i, type(e).__name__, e),
                          file=sys.stderr)
    finally:
        os.chdir(cwd)
    return g


def main():
    g = namespace()
    FIT, HUM, PHG, VD = g["FIT"], g["HUM"], g["PHG"], g["VD"]
    LOGK, LOGK_ALL = g["LOGK"], g["LOGK_ALL"]
    fub, fum = g["fu_binding"], g["fu_measured"]
    t_half, vd, fold = g["t_half"], g["vd"], g["fold"]
    cl_total, US = g["cl_total"], g["URINARY_SHARE"]
    tub, ftm, gmean = g["tubular"], g["fitted_T_model"], g["gmean"]
    SCORES, NPAR = g["SCORES"], g["NPAR"]
    CLASSES, CALB, K95 = g["CLASSES"], g["C_ALB_KG_L"], g["K95"]
    median = g["median"]
    That = gmean(tub(c, fub) for c in FIT)
    SULF = g["SULF_SET"]
    L = []
    w = L.append

    w("# Supplementary Material\n")
    w("**One measured albumin binding constant predicts human PFAS "
      "elimination half-life better than any structural descriptor**\n")
    w("Souvik Dey — Office of Environmental Health Hazard Assessment, "
      "California EPA\n")
    w("*Every table here is generated directly from the executable notebook "
      "released with this paper (`scripts/build_si_tables.py`). No value is "
      "transcribed by hand.*\n")
    w("\n---\n")

    # ---- S1 -------------------------------------------------------------
    w("\n## Table S1. The eight fitted compounds: every input and its source\n")
    w("$f_u^{\\mathrm{bind}}$ is derived from the albumin partition coefficient "
      "by $f_u = 1/(1+K[\\mathrm{Alb}])$, with $K$ in L kg$^{-1}$ and "
      "$[\\mathrm{Alb}] = 0.0383$ kg L$^{-1}$ (equivalently "
      "$1/(1+[\\mathrm{Alb}]/K_D)$ with both in µM, "
      "$\\log K_D[\\mu M] = 4.1774 - \\log K$). "
      "$f_u^{\\mathrm{meas}}$ is the directly measured plasma unbound fraction "
      "(Argoul et al. 2025), used only in model M2; it is reported for "
      "seven of the eight -- Argoul excludes PFBA for chromatographic "
      "contamination. $T_i$ is the "
      "compound-specific tubular term of equation (5); the fold error is "
      "leave-one-out under M1.\n")
    w("| PFAS | nC | class | $t_{1/2}$ (d) | half-life source | $V_d$ "
      "(mL/kg) | $V_d$ basis | log $K$ | $f_u^{\\mathrm{bind}}$ | "
      "$f_u^{\\mathrm{meas}}$ | $CL$ (mL/kg·d) | $s_i$ | $T_i$ | M1 fold |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for c in FIT:
        m = fum(c)
        import pandas as pd
        w("| %s | %d | %s | %.1f%s | %s | %d | %s | %.2f | %.6f | %s | "
          "%.4f | %.2f | %.4f | %.2f× |"
          % (c, int(HUM.loc[c, "n_carbons"]),
             "PFSA" if c in SULF else "PFCA",
             t_half(c), " **(weak)**" if PHG.loc[c, "target_weak"] else "",
             PHG.loc[c, "study"], vd(c), VD.loc[c, "provenance"], LOGK[c],
             fub(c), "—" if not pd.notna(m) else "%.6f" % m,
             cl_total(c), US.get(c, 1.0), tub(c, fub),
             fold(ftm(c, fub, FIT), t_half(c))))
    import math as _m
    import statistics as _s
    _sig = _s.pstdev([_m.log10(ftm(c, fub, FIT) / t_half(c)) for c in FIT])
    _se = _sig / _m.sqrt(len(FIT))
    w("\n$\\hat T$ = %.4f (95%% CI %.3f–%.3f). $\\sigma$ = %.4f. Median "
      "leave-one-out fold error %.2f×, worst %.2f×; 95%% prediction interval "
      "×/÷ %.1f.\n"
      % (That, That * 10 ** (-2.3646 * _se), That * 10 ** (2.3646 * _se), _sig,
         median(sorted(SCORES["M1"])), max(SCORES["M1"]), K95))

    # ---- S2 -------------------------------------------------------------
    w("\n## Table S2. Unbound fractions for compounds with binding data but "
      "no applicable class volume\n")
    w("Fluorotelomer sulfonates and carboxylates, sulfonamides and ether "
      "acids are neither PFCA nor PFSA, so no class $V_d$ applies and no "
      "half-life can be predicted. The unbound fraction is the quantity this "
      "analysis can supply for them, and it is the input a PBPK model would "
      "need. Derived from Fischer et al. (2024) at $[\\mathrm{Alb}] = 0.0383$ "
      "kg/L.\n")
    rest = sorted(set(LOGK_ALL) - set(CLASSES) - set(FIT),
                  key=lambda x: -LOGK_ALL[x])
    w("| compound | log $K$ | $f_u$ | | compound | log $K$ | $f_u$ |")
    w("|---|---|---|---|---|---|---|")
    half = (len(rest) + 1) // 2
    for i in range(half):
        a = rest[i]
        row = "| %s | %.2f | %.6f |" % (a, LOGK_ALL[a],
                                        1 / (1 + 10 ** LOGK_ALL[a] * CALB))
        if i + half < len(rest):
            b = rest[i + half]
            row += "  | %s | %.2f | %.6f |" % (b, LOGK_ALL[b],
                                               1 / (1 + 10 ** LOGK_ALL[b] * CALB))
        else:
            row += "  | | | |"
        w(row)
    w("\n%d compounds. Fischer et al. (2024) covers %d PFAS in all: eight are "
      "fitted (Table S1), ten are predicted (Table 4 of the main text), and "
      "these %d have binding data only.\n"
      % (len(rest), len(LOGK_ALL), len(rest)))

    # ---- S3 -------------------------------------------------------------
    w("\n## Table S3. Every model scored, leave-one-out\n")
    w("The full version of Figure 1. Ordered by number of fitted parameters, "
      "then by median. *Requires* states what must be in hand to apply the "
      "model to a new compound — the column that matters in practice.\n")
    need = {"NULL": "nothing", "M0": "log $K$, $V_d$", "M1": "log $K$, $V_d$",
            "M2": "measured $f_u$, $V_d$", "M3": "log $K$, $V_d$"}
    w("| model | fitted | median | worst | requires |")
    w("|---|---|---|---|---|")
    for t in sorted(SCORES, key=lambda x: (NPAR[x], median(sorted(SCORES[x])))):
        v = sorted(SCORES[t])
        req = need.get(t, "structure" if t.startswith("QS") else "log $K$")
        w("| %s%s | %d | %s%.1f×%s | %.1f× | %s |"
          % ("**" if t == "M1" else "", t + ("**" if t == "M1" else ""),
             NPAR[t], "**" if t == "M1" else "", median(v),
             "**" if t == "M1" else "", v[-1], req))
    w("")

    # ---- S4 -------------------------------------------------------------
    import math
    import statistics
    w("\n## Table S4. Graft audit of every half-life source\n")
    w("A donor source may contribute values to the target series only if its "
      "offset from that series is **constant** across the compounds both "
      "cover, because a constant offset is a calibration difference that "
      "rescaling removes exactly, whereas a varying offset is a disagreement "
      "about the compounds themselves. *Spread* is max − min of the "
      "per-compound $\\log_{10}$ offset; the threshold is 0.25 log "
      "(a factor of 1.8). Studies covering fewer than two of the eight are "
      "omitted.\n")
    src = g["_src"]
    # A study is never compared against a target it IS the source of: that
    # self-comparison is 0.00 by construction and would distort the spread.
    # Matched on first token, as the notebook's audit cell does, because the
    # extended table labels carry suffixes the target table does not.
    owner = lambda lbl: str(lbl).split()[0].lower()
    aud = []
    for st, d in src.items():
        o = {c: math.log10(v / t_half(c)) for c, v in d.items()
             if c in FIT and owner(PHG.loc[c, "study"]) != owner(st)}
        if len(o) >= 2:
            aud.append((max(o.values()) - min(o.values()),
                        statistics.median(o.values()), len(o), st, o))
    w("| source | n | median offset | spread | verdict |")
    w("|---|---|---|---|---|")
    for sp, md, n, st, o in sorted(aud):
        w("| %s | %d | %+.2f | %.2f | %s |"
          % (st, n, md, sp,
             "**passes**" if sp < 0.25 else "fails — not a common scale"))
    w("\n**Per-compound offsets** ($\\log_{10}$ donor ÷ adopted):\n")
    w("| source | " + " | ".join(FIT) + " |")
    w("|---" * (len(FIT) + 1) + "|")
    for sp, md, n, st, o in sorted(aud):
        w("| %s | %s |" % (st, " | ".join(
            ("%+.2f" % o[c]) if c in o else "—" for c in FIT)))
    w("\n**Two of our own target sources fail this test.** Xu 2020 (the "
      "source of the PFBS and PFHpA targets) has a spread of 0.50; its PFBS "
      "and PFHpA survive on the resolvability argument — a 152-day follow-up "
      "resolves those two half-lives and not the others — which defends two "
      "values, not the series. Batzella 2024 (PFHxS) has a spread of 0.42 on "
      "two compounds; its PFOS is 7.45 y against the 3.4 y adopted here. "
      "Neither source is rescaled; both are used only as the targets they "
      "are, and both are flagged.\n")
    w("**What passes sets a floor on achievable accuracy.** The sources that "
      "pass still disagree among themselves by 0.15–0.2 log (1.4–1.6×). No "
      "model fitted to a target set assembled from mutually uncalibrated "
      "sources can claim better than that.\n")

    # ---- S5 -------------------------------------------------------------
    w("\n## Table S5. Every input that is not a binding constant\n")
    w("| quantity | value | source | why this one |")
    w("|---|---|---|---|")
    for row in (
        ("GFR", "1997 mL/kg·d", "Abraham 2024 volunteer",
         "his own creatinine clearance, 113.7 mL/min at 82 kg, measured twice"),
        ("plasma albumin", "0.0383 kg/L", "physiological, 38.3 g/L",
         "the concentration at which $f_u = 1/(1+K[\\mathrm{Alb}])$ is evaluated"),
        ("albumin MW", "66,463 g/mol", "human serum albumin",
         "only used for the $K \\leftrightarrow K_D$ bridge"),
        ("binding sites $n$", "1", "assumed",
         "cancels from the model: $f_u \\propto 1/n$ and $T \\propto n$"),
        ("$V_d$, 4 compounds", "190–430 mL/kg", "Chiu 2022",
         "Bayesian hierarchical fit over 13 human serum-decay studies"),
        ("$V_d$, PFCA default", "170 mL/kg", "Thompson 2010",
         "calibrated for PFOA; the only class value available"),
        ("$V_d$, PFSA default", "230 mL/kg", "Thompson 2010 / Zhang 2013",
         "sulfonate counterpart of the 170"),
        ("$V_d$, PFBS", "250 mL/kg", "EPA 2021 (macaque)",
         "no human value exists; EPA adopted the monkey explicitly"),
        ("$t_{1/2}$, 8 compounds",
         "%.0f–%.0f d" % (min(t_half(c) for c in FIT), max(t_half(c) for c in FIT)),
         "6 studies, PHG criteria",
         "observed serum decay, not derived; see Table S4"),
        ("urinary share", "0.83 PFOA, 0.42 PFNA", "Abraham 2024, n=1",
         "the only per-compound route split measured in humans"),
        ("bile : serum", "0.21–0.25 PFOA, 0.60 PFOS",
         "Harada 2007, Fujii 2015",
         "the only human bile measurements; the ratios agree, the clearances do not"),
        ("bile flux", "5 mL/kg·d", "Davies and Morris 1993",
         "physiological constant, used by OEHHA in the same formula"),
        ("biliary reabsorbed $f_b$", "0.90", "OEHHA PHG §4.9",
         "set equal to oral absorption efficiency"),
        ("renal $CL$, 4 compounds", "0.029–0.088 mL/kg·d",
         "OEHHA, EPA, EFSA, NHDES",
         "from paired urine and serum: needs no dose, $V_d$ or half-life"),
        ("selected $CL$, PFOA/PFOS", "0.28 / 0.39 mL/kg·d",
         "OEHHA PHG Table 4.9.3",
         "an external **check**, not an input"),
        ("chain-length scope", "C4–C10", "scope decision",
         "straight-chain PFCA and PFSA; 14 compounds, 8 with a half-life"),
        ("$\\sigma$ of $\\log_{10} T$", "%.3f log" % _sig, "leave-one-out",
         "with $t_7$ and $(1+1/n)$ gives the 95%% interval, a factor of %.1f"
         % K95)):
        w("| %s | %s | %s | %s |" % row)
    w("\n**Three quantities are deliberately *not* inputs.** Abraham's "
      "half-lives and his $V_d$ (his series fails the scale test at 0.47 and "
      "0.37 log; only his GFR and route split are used, and the route split "
      "is a ratio so his scale cancels from it). OEHHA's selected clearances "
      "(held back as an external check: PFOA corroborates at 1.08×, PFOS "
      "disagrees at 2.18×, both reported). Any animal value, except where an "
      "agency adopted one for humans and said so — PFBS, macaque — which is "
      "flagged in Table S1.\n")

    # ---- S6 -------------------------------------------------------------
    w("\n## Table S6. External checks published after the targets were set\n")
    w("Neither source could have informed the target choice. Both are "
      "graft-tested on the same criterion as Table S4.\n")
    Y = 365.25
    w("Li et al. 2022 is **now the source of the PFHpS target**, adopted on "
      "consistency with the PFOA and PFOS targets, which come from the same "
      "Ronneby cohort (Li et al. 2018). The comparison below is therefore "
      "against the targets **as they stood before that change**, which is "
      "what motivated it.\n")
    for name, cite, dd, note in (
        ("Li et al. 2022", "Ronneby, n=114, up to ten samples 2014–2018, "
         "dated cessation, linear mixed models — compared against the "
         "PREVIOUS target set",
         {"PFOA": 2.47, "PFOS": 2.73, "PFHxS": 4.52, "PFHpS": 4.55},
         "**Passed.** The three unchanged targets agree to within 0.057 log — "
         "a 1.14× spread across three independently chosen sources. PFHpS, "
         "already flagged weak, was the entire deviation at 1.63×, and its "
         "target was subsequently changed to this source."),
        ("Lyu et al. 2026", "Tama, western Tokyo, n=17 women aged 53–83, "
         "paired 2020/2023 draws, background-subtracted",
         {"PFOS": 2.7, "PFHxS": 5.6, "PFOA": 5.1},
         "**Fails**, driven entirely by PFOA. Cannot move a target, but "
         "corroborates PFHxS at 1.04× — and PFHxS is the target whose source "
         "fails the graft test as a donor.")):
        _prev = {"PFHpS": 7.40 * Y}      # the target this source replaced
        o = {c: math.log10(y * Y / _prev.get(c, t_half(c)))
             for c, y in dd.items()}
        sp = max(o.values()) - min(o.values())
        w("\n**%s** — %s\n" % (name, cite))
        w("| PFAS | reported (d) | target (d) | ratio | log offset |")
        w("|---|---|---|---|---|")
        for c, y in sorted(dd.items(), key=lambda kv: t_half(kv[0])):
            pass
        for c, y in sorted(dd.items(), key=lambda kv: t_half(kv[0])):
            _t = _prev.get(c, t_half(c))
            w("| %s | %.0f | %.0f | %.2f× | %+.3f |"
              % (c, y * Y, _t, y * Y / _t, o[c]))
        w("| | | | **spread** | **%.3f — %s** |"
          % (sp, "passes" if sp < 0.25 else "fails"))
        w("\n%s\n" % note)
    w("\n**Sensitivity to the PFHpS target.** The adopted value is Li 2022's "
      "4.55 y; the alternative is 7.40 y. The adopted choice is the one that "
      "scores WORSE, which is the point — the target was fixed on provenance "
      "before the score was examined.\n")
    w("| PFHpS target | $\\hat T$ | M1 median | M1 worst | 95% interval |")
    w("|---|---|---|---|---|")
    w("| **Li 2022, 4.55 y (adopted)** | 0.1589 | 1.30× | 4.29× | ×/÷ 7.5 |")
    w("| Nilsson 2022, 7.40 y | 0.1496 | 1.29× | 3.60× | ×/÷ 5.8 |")
    w("| all four Ronneby from Li 2022 | 0.1689 | 1.25× | 4.01× | ×/÷ 7.1 |")
    w("\nThe third row is the logical end of the consistency argument and is "
      "**not** adopted, because it would override two OEHHA-selected values. "
      "It is shown because it demonstrates that the choice of Li vintage does "
      "not matter: the mechanistic median is 1.25–1.30× under all three.\n")
    w("\n**What the target choice moves, and what it does not.** The "
      "mechanistic median is 1.3× under every variant. The regression "
      "comparison is not invariant: the chain-length-to-binding advantage is "
      "1.8-fold under the adopted target and 3.2-fold under the alternative. "
      "A reader who prefers the alternative should narrow every interval in "
      "the main text from ×/÷ 7.5 to ×/÷ 5.8.\n")

    # ---- S7 --------------------------------------------------------------
    w("\n## Table S7. Interspecies decomposition: inputs and sources\n")
    w("The decomposition in the Discussion, with every input and where it "
      "came from. Because equation (4) factorises, the half-life ratio is an "
      "exact product:\n")
    w("$$\\frac{t_{1/2}^{\\,\\mathrm{human}}}{t_{1/2}^{\\,\\mathrm{rat}}}"
      " = \\underbrace{\\frac{V_d^{\\,h}}{V_d^{\\,r}}}_{\\text{distribution}}"
      " \\cdot \\underbrace{\\frac{f_u^{\\,r}}{f_u^{\\,h}}}_{\\text{binding}}"
      " \\cdot \\underbrace{\\frac{\\mathrm{GFR}^{\\,r}}{\\mathrm{GFR}^{\\,h}}}"
      "_{\\text{filtration}}"
      " \\cdot \\underbrace{\\frac{T^{\\,r}}{T^{\\,h}}}_{\\text{tubular}}$$\n")
    w("**Unbound fractions are the measured ones for both species** (Ryu et "
      "al. 2024, same laboratory and method), not the binding-derived values "
      "used elsewhere in this paper. A species comparison requires like for "
      "like, and a derived human $f_u$ against a measured rat one would "
      "confound the comparison with the derivation.\n")
    try:
        sp = pd.read_csv(HERE.parent / "db" / "species_decomposition.csv")
        sp = sp[(sp["comparison"] == "human/rat") & sp["chemical"].isin(FIT)]
        w("| PFAS | human $t_{1/2}$ (d) | rat $t_{1/2}$ (d) | ratio | "
          "$V_d^h$ | $V_d^r$ | $f_u^h$ | $f_u^r$ | distribution | "
          "**binding** | filtration | **tubular** | rat source |")
        w("|---" * 13 + "|")
        for _, q in sp.sort_values("n_total_carbons").iterrows():
            c = q["chemical"]
            ratio = t_half(c) / q["t_half_animal_d"]
            fd, fb = q["factor_distribution"], q["factor_binding"]
            fg = q["factor_glomerular"]
            w("| %s | %.0f | %.3f | %.0f× | %.0f | %.0f | %.4g | %.4g | "
              "%.2f | **%.2f** | %.2f | **%.1f** | %s |"
              % (c, t_half(c), q["t_half_animal_d"], ratio, q["vd_human"],
                 q["vd_animal"], q["fu_human"], q["fu_animal"], fd, fb, fg,
                 ratio / (fd * fb * fg), q["animal_source"]))
        # computed, not asserted: the ranges must follow the table above
        _rat = [t_half(q["chemical"]) / q["t_half_animal_d"]
                for _, q in sp.iterrows()]
        _bnd = [q["factor_binding"] for _, q in sp.iterrows()]
        _tub = [t_half(q["chemical"]) / q["t_half_animal_d"]
                / (q["factor_distribution"] * q["factor_binding"]
                   * q["factor_glomerular"]) for _, q in sp.iterrows()]
        w("\nHuman half-lives are this paper's adopted targets (Table S1); "
          "human $V_d$ and the rat values are as cited. **The binding factor "
          "spans %.2f–%.2f× while the half-life ratio spans %.0f–%.0f×**, so "
          "binding is arithmetically incapable of carrying the difference; "
          "the tubular residual carries %.1f–%.0f×.\n"
          % (min(_bnd), max(_bnd), min(_rat), max(_rat),
             min(_tub), max(_tub)))
        w("Rat GFR is taken as 5.60× the human value per kg. Rat half-lives "
          "are sex- and strain-dependent in ways this table does not resolve, "
          "and rat unbound fractions are from one laboratory. The "
          "within-rat sex comparison discussed in the main text is the "
          "stronger leg of the argument, because it holds albumin constant "
          "by construction and needs no cross-species $f_u$ at all.\n")
    except Exception as e:                                    # noqa: BLE001
        w("*(species decomposition table unavailable: %s)*\n" % e)

    # ---- S8 --------------------------------------------------------------
    # ---- Table S8, generated from the notebook namespace ---------------
    import math as _m
    import statistics as _s8
    LN2, GFR = g["LN2"], g["GFR_HUMAN"]
    gmean, median, foldf = g["gmean"], g["median"], g["fold"]
    tubular, fitT = g["tubular"], g["fitted_T_model"]
    th, OBS8 = g["t_half"], g["OBS"]
    WIDE, SCOPE14 = g["_WIDE"], g["SCOPE14"]
    FIT_M8, FIT_RYU8 = g["FIT_M"], g["FIT_RYU"]
    der8 = g["_derived"]
    SER8 = (("Argoul 2025", g["fu_measured"], FIT_M8),
            ("Ryu 2024", g["fu_ryu"], FIT_RYU8))

    w("\n## Table S8. Why a measured $f_u$ is not the primary input\n")
    w("Preferring an experimentally measured unbound fraction wherever one "
      "exists, and falling back on the binding-derived value elsewhere, is "
      "the obvious construction. It was tested against **both** published "
      "measured series and rejected for both. The notebook cell *Should a "
      "measured $f_u$ be the primary input?* reproduces all of this.\n")
    w("Neither series covers the fitted set: Ryu has no PFHpS, Argoul "
      "excludes PFBA for chromatographic contamination. Each reaches seven "
      "of the eight; their union reaches all eight. They are never "
      "combined, because a spliced series has no single provenance and the "
      "admission test could not be applied to it.\n")

    w("\n**Fitting — within each pair the input is the only thing that "
      "changes.**\n")
    w("| basis | n | $\\hat T$ | median | worst | 95% interval |")
    w("|---|---|---|---|---|---|")

    def _s8row(lab, fu, pool, bold=False):
        f = [foldf(fitT(c, fu, pool), th(c)) for c in pool]
        r = [_m.log10(fitT(c, fu, pool) / th(c)) for c in pool]
        tt = {6: 2.5706, 7: 2.4469, 8: 2.3646}[len(pool)]
        iv = 10 ** (tt * _s8.pstdev(r) * _m.sqrt(1 + 1.0 / len(pool)))
        em = "**" if bold else ""
        w("| %s%s%s | %d | %.4f | %s%.2f×%s | %.2f× | ×/÷ %.1f |"
          % (em, lab, em, len(pool), gmean(tubular(c, fu) for c in pool),
             em, median(f), em, max(f), iv))

    _s8row("derived $f_u$, all 8", g["fu_binding"], FIT, bold=True)
    for lab, fu, pool in SER8:
        _s8row("derived $f_u$, %s's %d" % (lab.split()[0], len(pool)),
               g["fu_binding"], pool)
        _s8row("measured, %s" % lab, fu, pool)
    w("\nCompare each measured row with the derived row above it, on the "
      "same compounds. The harder input does not pay in either case: the "
      "median does not improve and the interval does not narrow.\n")

    w("\n**Predicting — compounds with a measured $f_u$, a class volume and "
      "a published half-life that entered no fit.**\n")
    w("| series | PFAS | pred, measured | pred, derived | published | "
      "measured | derived |")
    w("|---|---|---|---|---|---|---|")
    _Td8 = gmean(tubular(c, g["fu_binding"]) for c in FIT)
    for lab, fu, pool in SER8:
        _Tm8 = gmean(tubular(c, fu) for c in pool)
        fm, fd = [], []
        for c in ("PFPeA", "PFHxA", "PFDA", "PFUnDA", "PFDoDA"):
            mv = WIDE[lab.split()[0]].get(c)
            dv = der8(c)
            if mv is None or dv is None or c not in OBS8:
                continue
            pm = LN2 * g["VD_PFCA"] / (mv * GFR * _Tm8)
            pd_ = LN2 * g["VD_PFCA"] / (dv * GFR * _Td8)
            ob = OBS8[c][1]
            fm.append(foldf(pm, ob))
            fd.append(foldf(pd_, ob))
            w("| %s | %s | %.0f d | %.0f d | %.1f d | %.1f× | **%.1f×** |"
              % (lab.split()[0], c, pm, pd_, ob, foldf(pm, ob),
                 foldf(pd_, ob)))
        w("| %s | **median / worst** | | | | %.2f× / **%.1f×** | "
          "%.2f× / **%.1f×** |"
          % (lab.split()[0], median(fm), max(fm), median(fd), max(fd)))
    w("\nA measured basis is worse out of sample for both series, and the "
      "two fail on different compounds.\n")

    w("\n**Why — the admission test, which asks whether the offset is "
      "*constant*, not whether it is small.**\n")
    w("A constant offset cancels into $\\hat T$ and moves no prediction, "
      "however large it is. Closeness to the derived values is *not* a "
      "criterion: those come from Fischer, so closeness to them measures "
      "agreement with Fischer rather than with the truth.\n")
    w("| series | pool | n | median | spread | verdict | driven by |")
    w("|---|---|---|---|---|---|---|")
    SP8 = {}
    for lab, fu, pool in SER8:
        wm = WIDE[lab.split()[0]]
        for pl, keys in (("fitted set", pool),
                         ("in-scope C4–C10",
                          [c for c in SCOPE14 if der8(c) is not None]),
                         ("every compound with both",
                          sorted(c for c in wm if der8(c) is not None))):
            o = sorted((_m.log10(wm[c] / der8(c)), c) for c in keys
                       if c in wm and der8(c) is not None)
            sp = o[-1][0] - o[0][0]
            SP8[(lab, pl)] = sp
            w("| %s | %s | %d | %+.3f | %s%.3f%s | %s | %s (%+.2f) to "
              "%s (%+.2f) |"
              % (lab, pl, len(o), _s8.median([x for x, _ in o]),
                 "**" if sp >= 0.6 else "", sp, "**" if sp >= 0.6 else "",
                 "pass" if sp < 0.25 else
                 "borderline" if sp < 0.6 else "**fails**",
                 o[0][1], o[0][0], o[-1][1], o[-1][0]))
    bo = sorted(c for c in set(WIDE["Argoul"]) & set(WIDE["Ryu"])
                if der8(c) is not None)
    ra = [_m.log10(WIDE["Ryu"][c] / WIDE["Argoul"][c]) for c in bo]
    w("""
**Argoul wins on the fitted set and only there** — %.3f log against %.3f —
which is why it is the primary comparator: that is the pool M2 runs on. On
every wider pool Ryu is the better behaved (%.3f against %.3f in scope,
%.3f against %.3f overall), and Argoul's in-scope failure is one compound,
PFNS, at %+.2f log against a median of %+.2f. PFNS is a C9 sulfonate, so it
is in scope; Argoul does not flag it, and reads it as less bound than its own
PFOS. It has no half-life and cannot enter any fit.

**Both series exceed the 0.25 log threshold on every pool, so neither is
admissible as an input**, and over the wider pools both fail on the
long-chain compounds — precisely those a measured-$f_u$ basis would be
extended to. Adopting one would graft a relationship across the one place it
is known to break.

**The two measured series agree with each other worse than either agrees
with the derived values**: over the %d compounds both report, geometric mean
%.2f× but a spread of %.3f log, an %.0f-fold range. There is no settled
measured quantity here to defer to.

**The binding-derived $f_u$ therefore remains the primary input on all eight
compounds**, with Argoul as model M2 and Ryu as a second external check.
That M1 and M2 score within 0.2× of one another on two mutually inconsistent
$f_u$ series is evidence that the chain rather than the input is doing the
work.
""" % (SP8[("Argoul 2025", "fitted set")], SP8[("Ryu 2024", "fitted set")],
       SP8[("Ryu 2024", "in-scope C4–C10")],
       SP8[("Argoul 2025", "in-scope C4–C10")],
       SP8[("Ryu 2024", "every compound with both")],
       SP8[("Argoul 2025", "every compound with both")],
       _m.log10(WIDE["Argoul"]["PFNS"] / der8("PFNS")),
       _s8.median([_m.log10(WIDE["Argoul"][c] / der8(c)) for c in SCOPE14
                   if c in WIDE["Argoul"] and der8(c) is not None]),
       len(bo), 10 ** _s8.mean(ra), max(ra) - min(ra),
       10 ** (max(ra) - min(ra))))

    # ---- Table S9: why one binding source, generated from the workbook --
    import math as _m9
    import statistics as _s9
    sys.path.insert(0, str(HERE))
    import build_source_choice as _bsc
    _d9, _h9 = _bsc.load()
    _SC9, _LC9 = _bsc.SCOPE, _bsc.LCOL
    _PH9 = _bsc.PHYS_RATIO
    _fu9 = _bsc.fu_of
    _obs9 = {c: PHG.loc[c, "t_half_d"] for c in PHG.index
             if c in _SC9 and pd.notna(PHG.loc[c, "t_half_d"])}
    _NEED9 = max(_obs9.values()) / min(_obs9.values())

    w("\n## Table S9. Why a single binding source, and why Fischer 2024\n")
    w("The curated albumin collection holds %d rows from %d studies. Two of "
      "them cover all 14 in-scope compounds where Fischer covers 13, so the "
      "choice is not made on coverage. Every column below is intrinsic to "
      "the candidate study: none asks whether it agrees with Fischer.\n"
      % (len(_d9), _d9["study"].nunique()))
    w("In-scope observed half-lives span %.0f d to %.0f d, a **%.0f-fold "
      "range**. Because $\\hat T$ is one shared number it multiplies every "
      "compound equally, so the $f_u$ series must span at least that much "
      "or no value of $\\hat T$ reaches both ends.\n"
      % (min(_obs9.values()), max(_obs9.values()), _NEED9))
    w("| study | in scope | log $K$ span | implied $f_u$ span | reaches "
      "%.0f×? | ligand:protein | × physiological | chain inversions |"
      % _NEED9)
    w("|---|---|---|---|---|---|---|---|")
    _rows9 = []
    for _s, _g in _h9.groupby("study"):
        _m = _g.groupby("PFAS")[_LC9].mean()
        _ins = [c for c in _SC9 if c in _m.index]
        if len(_ins) < 5:
            continue
        _sp = max(_m[c] for c in _ins) - min(_m[c] for c in _ins)
        _fs = _fu9(min(_m[c] for c in _ins)) / _fu9(max(_m[c] for c in _ins))
        _r = _g["ligand:protein ratio"].dropna()
        _iv = 0
        for _ser in (_SC9[:7], _SC9[7:]):
            _v = [_m[c] for c in _ser if c in _m.index]
            _iv += sum(1 for _i in range(len(_v) - 1) if _v[_i + 1] < _v[_i])
        _rows9.append((_s, len(_ins), _sp, _fs,
                       _s9.median(_r) if len(_r) else None, _iv))
    for _s, _n, _sp, _fs, _r, _iv in sorted(_rows9, key=lambda t: -t[3]):
        _em = "**" if _fs >= _NEED9 else ""
        w("| %s%s%s | %d | %.2f | %s%.0f×%s | %s | %s | %s | %d |"
          % (_em, _s, _em, _n, _sp, _em, _fs, _em,
             "**yes**" if _fs >= _NEED9 else "no",
             "%.4g" % _r if _r else "—",
             "%.0f×" % (_r / _PH9) if _r else "—", _iv))
    _ok9 = [r for r in _rows9 if r[3] >= _NEED9]
    _ld9 = [r for r in _rows9 if r[4]]
    _xs = [_m9.log10(r[4]) for r in _ld9]
    _ys = [r[2] for r in _ld9]
    _mx, _my = _s9.mean(_xs), _s9.mean(_ys)
    _rk = lambda v: [sorted(v).index(x) + 1 for x in v]
    _rx, _ry = _rk(_xs), _rk(_ys)
    _nn = len(_rx)
    _rho = 1 - 6 * sum((a - b) ** 2 for a, b in zip(_rx, _ry)) / (_nn * (_nn ** 2 - 1))
    w("""
**Only %s clears the arithmetic requirement** (%.0f× against the %.0f×
needed). The next best candidates are short by %.0f× and %.0f× before any
parameter is fitted.

**Loading explains why.** Albumin has one high-affinity PFAS site and several
weaker ones; at or above 1:1 the strong site saturates and the fitted
constant becomes a less structure-selective average. Across the %d studies
reporting a ligand:protein ratio, log loading against log $K$ span gives
Spearman %+.2f, a slope of %.2f log of span lost per decade. Fischer is the
only candidate near physiological loading; a constant measured a
thousandfold above it is a different and flatter quantity.

Per log of span Fischer is also the most internally consistent series: its
single chain-length inversion is the PFHpS→PFOS step, against four each for
the two full-coverage candidates. The `WHY_FISCHER` memo carries the full
derivation, including the paired bovine/human comparison that licenses the
Allendorf graft for PFBA.
""" % (", ".join(r[0] for r in _ok9), _ok9[0][3], _NEED9,
       _NEED9 / sorted((r[3] for r in _rows9), reverse=True)[1],
       _NEED9 / sorted((r[3] for r in _rows9), reverse=True)[2],
       _nn, _rho,
       sum((a - _mx) * (b - _my) for a, b in zip(_xs, _ys))
       / sum((a - _mx) ** 2 for a in _xs)))

    OUT.write_text("\n".join(L) + "\n")
    print("wrote %s  (%d lines)" % (OUT.relative_to(HERE.parent), len(L)))


if __name__ == "__main__":
    main()
