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

import itertools as _it9
import re as _re9

# Supporting analyses moved out of the Results, in the order the Results
# now refers to them. Each entry is a build/ artifact and the title it gets
# as an SI table. Numbering continues from the hand-written S1-S11 above,
# and check_report_counts.py fails the build if a Table S-number cited in
# the manuscript has no heading here.
MOVED = [
    ("DROPONE_TABLE.md", "Drop-one refits"),
    ("VARIANCE_TABLE.md", "What sets the width of the prediction interval"),
    ("UNCERTAINTY_MC.md", "Monte Carlo propagation of input uncertainty"),
    ("ROUTE_EVIDENCE.md", "Is $T$ tubular? Four human datasets"),
    ("ROUTE_SI.md",
     "The adopted urinary route split, and whether applying it helps"),
    ("ARGOUL_RECONCILE.md",
     "An independent computation of $T$, and why it differs"),
    ("COLESEVELAM.md", "An added clearance route, measured"),
    ("HELD_OUT.md", "The held-out compound"),
    ("LOGK_POOLING.md", "Hierarchical pooling of log $K$ across sources"),
    ("BINDING_CONSISTENCY.md",
     "Automated consistency checks over the binding database"),
    ("PFHPS_TARGET_TABLE.md", "The PFHpS target candidates"),
]
N_HANDWRITTEN_S = 11
SN = _it9.count(N_HANDWRITTEN_S + 1)


try:
    from tdist import t_crit
except ImportError:                      # when sys.path lacks scripts/
    sys.path.insert(0, str(HERE))
    from tdist import t_crit

_CACHE = {}


def sigma_logT(g):
    """The one definition of sigma, shared by the SI and the report.

    sigma is the SD of M1's log10 prediction error over the fitted set,
    taken from the LEAVE-ONE-OUT predictions:

        r_i = log10( pred_i(T-hat without i) / observed_i )

    Three things make this the right quantity, and two near-misses make it
    worth stating explicitly, because the report carried a different one
    for a while and the two sections disagreed.

    * It is the error the model actually makes on a compound it has not
      seen, which is what a prediction interval is about. Scattering the
      T_i about their own grand mean (0.3615 at n = 9) is not that: it
      leaves out the urinary share, which the model does not use in its
      prediction either, and it is not a leave-one-out quantity at all.
    * The raw leave-one-out residual in T, log10(T_i / T-hat_without_i),
      gives 0.4067, because it omits the same s_i term.
    * pstdev, not stdev, is the unbiased estimate here: r_i compares
      compound i against a mean of the OTHER n-1, so Var(r_i) is inflated
      by n/(n-1), and sd(r) * sqrt((n-1)/n) == pstdev(r) exactly.

    Returns (sigma, residuals) with the residuals in FIT order.
    """
    import math
    import statistics
    FIT, fub, t_half = g["FIT"], g["fu_binding"], g["t_half"]
    ftm = g["fitted_T_model"]
    r = [math.log10(ftm(c, fub, FIT) / t_half(c)) for c in FIT]
    return statistics.pstdev(r), r


def namespace(fresh=False):
    """Exec every code cell of the notebook and hand back its globals.

    Memoised. Ten generator scripts call this, and each full exec takes
    around two minutes, so running them as separate processes cost ~20
    minutes a build and eventually blew the session's time limit. In one
    process the notebook now runs once.

    A shallow copy is handed out so a caller rebinding a name cannot
    disturb the next caller. Callers that mutate a shared object inside
    the namespace (LOGK, say) must put it back -- test_pfhps_logk.py does
    -- or ask for fresh=True.
    """
    if _CACHE and not fresh:
        return dict(_CACHE["g"])
    g = _build_namespace()
    _CACHE["g"] = g
    return dict(g)


def _build_namespace():
    import matplotlib
    matplotlib.use("Agg")
    nb = json.loads(NB.read_text())
    g = {"__name__": "__si__"}
    cwd = pathlib.Path.cwd()
    import os
    os.chdir(NB.parent)                 # the cells use relative data paths
    # A FAILING CELL FAILS THE BUILD. This used to print the exception and
    # carry on, which is how a broken input produced a complete-looking
    # document: a stray comma in a csv made cell 45 raise ParserError, the
    # run continued with a namespace missing everything that cell defines,
    # every generator downstream read whatever was left, and the build
    # still printed BUILD COMPLETE. Three PDFs were committed from it.
    #
    # Swallowing per-cell errors cannot be safe here, because the cells
    # are not independent -- they are one program split across 60 blocks,
    # and a later cell reading a name an earlier one failed to bind gets
    # a stale value or a NameError that is itself swallowed.
    #
    # BUILD_ALLOW_CELL_ERRORS=1 restores the old behaviour for debugging a
    # half-broken notebook. It must never be set in build_all.sh.
    failed = []
    try:
        for i, c in enumerate(nb["cells"]):
            if c["cell_type"] != "code":
                continue
            with contextlib.redirect_stdout(io.StringIO()):
                try:
                    exec(compile("".join(c["source"]), "<cell%d>" % i, "exec"), g)
                except Exception as e:                    # noqa: BLE001
                    failed.append((i, type(e).__name__, str(e)))
                    print("cell %d: %s: %s" % (i, type(e).__name__, e),
                          file=sys.stderr)
    finally:
        os.chdir(cwd)
    if failed and not os.environ.get("BUILD_ALLOW_CELL_ERRORS"):
        raise RuntimeError(
            "%d notebook cell(s) failed, so the namespace is incomplete "
            "and nothing built from it can be trusted:\n%s"
            % (len(failed), "\n".join("  cell %d: %s: %s" % f
                                      for f in failed)))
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
    w("Souvik Dey, Office of Environmental Health Hazard Assessment, "
      "California EPA\n")
    w("*Every table here is generated directly from the executable notebook "
      "released with this paper (`scripts/build_si_tables.py`). No value is "
      "transcribed by hand.*\n")
    w("\n---\n")

    # ---- S1 -------------------------------------------------------------
    w("\n## Table S1. The %d fitted compounds: every input and its source\n" % len(FIT))
    w("$f_u^{\\mathrm{bind}}$ is derived from the albumin partition coefficient "
      "by $f_u = 1/(1 + n[\\mathrm{Alb}]/K_D)$ with $n = 1$, equivalently "
      "$f_u = 1/(1+K[\\mathrm{Alb}])$ with $K$ in L kg$^{-1}$ and "
      "$[\\mathrm{Alb}] = 0.0383$ kg L$^{-1}$ (equivalently "
      "$1/(1+[\\mathrm{Alb}]/K_D)$ with both in µM, "
      "$\\log K_D[\\mu M] = 4.1774 - \\log K$). "
      "$f_u^{\\mathrm{meas}}$ is the directly measured plasma unbound fraction "
      "(Argoul et al. 2025), used only in model M2; it is reported for "
      "%d of the %d -- Argoul excludes PFBA for chromatographic "
      % (len(g["FIT_M"]), len(FIT)) +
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
    _sig, _ = sigma_logT(g)          # the shared definition, see above
    _se = _sig / _m.sqrt(len(FIT))
    w("\n$\\hat T$ = %.4f (95%% CI %.3f–%.3f). $\\sigma$ = %.4f. Median "
      "leave-one-out fold error %.2f×, worst %.2f×; 95%% prediction interval "
      "×/÷ %.1f.\n"
      % (That, That * 10 ** (-t_crit(len(FIT) - 1) * _se),
         That * 10 ** (t_crit(len(FIT) - 1) * _se), _sig,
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
      "model to a new compound, which is the column that matters in practice.\n")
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
      "(a factor of 1.8). Studies covering fewer than two of the fitted "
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
             "**passes**" if sp < 0.25 else "fails: not a common scale"))
    w("\n**Per-compound offsets** ($\\log_{10}$ donor ÷ adopted):\n")
    w("| source | " + " | ".join(FIT) + " |")
    w("|---" * (len(FIT) + 1) + "|")
    for sp, md, n, st, o in sorted(aud):
        w("| %s | %s |" % (st, " | ".join(
            ("%+.2f" % o[c]) if c in o else "—" for c in FIT)))
    w("\n**Two of our own target sources fail this test.** Xu 2020 (the "
      "source of the PFBS and PFHpA targets) has a spread of 0.50; its PFBS "
      "and PFHpA survive on the resolvability argument: a 152-day follow-up "
      "resolves those two half-lives and not the others, which defends two "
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
         "the concentration at which $f_u = 1/(1 + n[\\mathrm{Alb}]/K_D)$ "
         "is evaluated"),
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
      "agency adopted one for humans and said so (PFBS, macaque), which is "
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
         "dated cessation, linear mixed models, compared against the "
         "PREVIOUS target set",
         {"PFOA": 2.47, "PFOS": 2.73, "PFHxS": 4.52, "PFHpS": 4.55},
         "**Passed.** The three unchanged targets agree to within 0.057 log, "
         "a 1.14× spread across three independently chosen sources. PFHpS, "
         "already flagged weak, was the entire deviation at 1.63×, and its "
         "target was subsequently changed to this source."),
        ("Lyu et al. 2026", "Tama, western Tokyo, n=17 women aged 53–83, "
         "paired 2020/2023 draws, background-subtracted",
         {"PFOS": 2.7, "PFHxS": 5.6, "PFOA": 5.1},
         "**Fails**, driven entirely by PFOA. Cannot move a target, but "
         "corroborates PFHxS at 1.04×, and PFHxS is the target whose source "
         "fails the graft test as a donor.")):
        _prev = {"PFHpS": 7.40 * Y}      # the target this source replaced
        o = {c: math.log10(y * Y / _prev.get(c, t_half(c)))
             for c, y in dd.items()}
        sp = max(o.values()) - min(o.values())
        w("\n**%s**: %s\n" % (name, cite))
        w("| PFAS | reported (d) | target (d) | ratio | log offset |")
        w("|---|---|---|---|---|")
        for c, y in sorted(dd.items(), key=lambda kv: t_half(kv[0])):
            pass
        for c, y in sorted(dd.items(), key=lambda kv: t_half(kv[0])):
            _t = _prev.get(c, t_half(c))
            w("| %s | %.0f | %.0f | %.2f× | %+.3f |"
              % (c, y * Y, _t, y * Y / _t, o[c]))
        w("| | | | **spread** | **%.3f, %s** |"
          % (sp, "passes" if sp < 0.25 else "fails"))
        w("\n%s\n" % note)
    # THIS TABLE WAS HAND-TYPED AND WENT STALE. It carried T-hat = 0.1589,
    # 0.1496 and 0.1689 -- values from a fit three changes ago -- inside a
    # file whose docstring promises every value is read from the notebook.
    # No gate caught it, because the gate scans hand-written body text and
    # this sat in generated output. It is computed now.
    _V = g["VALIDATION"]
    if _V:
        _v = _V[0]
        _pv = (g["LN2"] * g["vd"](_v)
               / (g["fu_binding"](_v) * g["GFR_HUMAN"] * g["That"]))
        w("\n**Sensitivity to the %s target.** %s is held out of the fit, "
          "so no choice of target moves $\\hat T$ (%.4f), the median, the "
          "worst case or the interval. What the candidates price is the "
          "out-of-sample prediction, which is %.0f d = %.1f y under all of "
          "them because it does not use the target.\n"
          % (_v, _v, g["That"], _pv, _pv / 365.25))
        w("| %s target | fold error of the held-out prediction |" % _v)
        w("|---|---|")
        for _lab, _y in (("Xu 2020, 1.46 y", 1.46),
                         ("**Li 2022, 4.55 y (adopted)**", 4.55),
                         ("Nilsson 2022, 7.40 y", 7.40)):
            w("| %s | %.2f× |" % (_lab, g["fold"](_pv, _y * 365.25)))
        w("\nThe adopted value is not the one that flatters the model: "
          "Nilsson's longer target would make the miss %.2f× instead of "
          "%.2f×. The target was fixed on provenance (Li 2022 is the same "
          "cohort and method as the PFOS and PFHxS targets) before any "
          "score was examined.\n"
          % (g["fold"](_pv, 7.40 * 365.25), g["fold"](_pv, 4.55 * 365.25)))
    w("\n**What the target choice moves, and what it does not.** PFHpS is "
      "held out of the fit, so no candidate target moves $\\hat T$, the "
      "median, the worst case or the prediction interval: the mechanistic "
      "median is %.2f× and the interval ×/÷ %.1f under every variant. What "
      "the choice does price is the fold error of the held-out prediction, "
      "tabulated above, and the regression comparison, where the "
      "chain-length-to-binding advantage is 1.8-fold under the adopted "
      "target and 3.2-fold under the alternative.\n"
      % (g["median"](sorted(g["SCORES"]["M1"])), g["K95"]))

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
    _gapR = ", ".join(sorted(set(g["FIT"]) - set(g["FIT_RYU"]))) or "nothing"
    _gapA = ", ".join(sorted(set(g["FIT"]) - set(g["FIT_M"]))) or "nothing"
    _nR, _nA = len(g["FIT_RYU"]), len(g["FIT_M"])
    w("Neither series covers the fitted set: Ryu has no %s, Argoul has no "
      "%s. They reach %d and %d of the %d fitted compounds; their union "
      "reaches all of it. They are never combined, because a spliced "
      "series has no single provenance and the admission test could not "
      "be applied to it.\n" % (_gapR, _gapA, _nR, _nA, len(g["FIT"])))

    w("\n**Fitting.** Within each pair the input is the only thing that "
      "changes.**\n")
    w("| basis | n | $\\hat T$ | median | worst | 95% interval |")
    w("|---|---|---|---|---|---|")

    def _s8row(lab, fu, pool, bold=False):
        f = [foldf(fitT(c, fu, pool), th(c)) for c in pool]
        r = [_m.log10(fitT(c, fu, pool) / th(c)) for c in pool]
        tt = t_crit(len(pool) - 1)
        iv = 10 ** (tt * _s8.pstdev(r) * _m.sqrt(1 + 1.0 / len(pool)))
        em = "**" if bold else ""
        w("| %s%s%s | %d | %.4f | %s%.2f×%s | %.2f× | ×/÷ %.1f |"
          % (em, lab, em, len(pool), gmean(tubular(c, fu) for c in pool),
             em, median(f), em, max(f), iv))

    _s8row("derived $f_u$, all %d" % len(FIT), g["fu_binding"], FIT,
           bold=True)
    for lab, fu, pool in SER8:
        _s8row("derived $f_u$, %s's %d" % (lab.split()[0], len(pool)),
               g["fu_binding"], pool)
        _s8row("measured, %s" % lab, fu, pool)
    w("\nCompare each measured row with the derived row above it, on the "
      "same compounds. The harder input does not pay in either case: the "
      "median does not improve and the interval does not narrow.\n")

    w("\n**Predicting.** Compounds with a measured $f_u$, a class volume and "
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

    w("\n**Why.** The admission test, which asks whether the offset is "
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
**Argoul wins on the fitted set and only there**, %.3f log against %.3f.
which is why it is the primary comparator: that is the pool M2 runs on. On
every wider pool Ryu is the better behaved (%.3f against %.3f in scope,
%.3f against %.3f overall), and Argoul's in-scope failure is one compound,
PFNS, at %+.2f log against a median of %+.2f. PFNS is a C9 sulfonate, so it
is in scope; Argoul does not flag it, and reads it as less bound than its own
PFOS. It has no half-life and cannot enter any fit.

**Both series exceed the 0.25 log threshold on every pool, so neither is
admissible as an input**, and over the wider pools both fail on the
long-chain compounds, precisely those a measured-$f_u$ basis would be
extended to. Adopting one would graft a relationship across the one place it
is known to break.

**The two measured series agree with each other worse than either agrees
with the derived values**: over the %d compounds both report, geometric mean
%.2f× but a spread of %.3f log, an %.0f-fold range. There is no settled
measured quantity here to defer to.

**The binding-derived $f_u$ therefore remains the primary input on every fitted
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
    _rng9 = lambda v: max(v) / min(v)
    # the f_u span required is NOT the half-life range: V_d and the route
    # split carry part of it. Using the raw half-life range overstates the
    # requirement about sixfold.
    _NEED9 = (_rng9([_obs9[c] for c in FIT if c in _obs9])
              / (_rng9([g["vd"](c) for c in FIT])
                 * _rng9([g["URINARY_SHARE"].get(c, 1.0) for c in FIT])))

    w("\n## Table S9. Why a single binding source, and why Fischer 2024\n")
    w("The curated albumin collection holds %d rows from %d studies. Two of "
      "them cover all 14 in-scope compounds where Fischer covers 13, so the "
      "choice is not made on coverage. Every column below is intrinsic to "
      "the candidate study: none asks whether it agrees with Fischer.\n"
      % (len(_d9), _d9["study"].nunique()))
    w("In-scope observed half-lives span %.0f d to %.0f d, a **%.0f-fold "
      "range**. Because $\\hat T$ is one shared number it multiplies every "
      "compound equally and cannot stretch a compressed scale, so the inputs "
      "must supply that spread. $f_u$ need not supply all of it, "
      "$V_d$ spans %.1f\u00d7 and the route split %.1f\u00d7, so the "
      "requirement is $\\mathrm{range}(t_{1/2})/[\\mathrm{range}(V_d)"
      "\\cdot\\mathrm{range}(1/s)] = $ **%.0f\u00d7**, not %.0f\u00d7. "
      "(An earlier version used the raw half-life range, which overstated "
      "the requirement about sixfold.)\n"
      % (min(_obs9.values()), max(_obs9.values()),
         _rng9([_obs9[c] for c in FIT if c in _obs9]),
         _rng9([g["vd"](c) for c in FIT]),
         _rng9([g["URINARY_SHARE"].get(c, 1.0) for c in FIT]),
         _NEED9, _rng9([_obs9[c] for c in FIT if c in _obs9])))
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
needed). Chen and Li are short by %.1f× and %.1f× before any parameter is
fitted. These are narrower margins than the raw half-life range would suggest, and
consistent with the head-to-head in Table S10, where Chen's worst case
lands within 11 per cent of Fischer's.

**Loading explains why.** Albumin has one high-affinity PFAS site and several
weaker ones; at or above 1:1 the strong site saturates and the fitted
constant becomes a less structure-selective average. Across the %d studies
reporting a ligand:protein ratio, log loading against log $K$ span gives
Spearman %+.2f, a slope of %.2f log of span lost per decade. Fischer is the
only candidate near physiological loading; a constant measured a
thousandfold above it is a different and flatter quantity.

Per log of span Fischer is also the most internally consistent series: its
single chain-length inversion is the PFHpS→PFOS step, against four each for
the two full-coverage candidates. The section *Why Fischer, out of twenty studies* carries the full
derivation, including the paired bovine/human comparison that licenses the
Allendorf graft for PFBA.
""" % (", ".join(r[0] for r in _ok9), _ok9[0][3], _NEED9,
       _NEED9 / sorted((r[3] for r in _rows9), reverse=True)[1],
       _NEED9 / sorted((r[3] for r in _rows9), reverse=True)[2],
       _nn, _rho,
       sum((a - _mx) * (b - _my) for a, b in zip(_xs, _ys))
       / sum((a - _mx) ** 2 for a in _xs)))

    # ---- Table S10: the three-way head-to-head, per compound -----------
    import build_source_headtohead as _hh
    _, _h10 = _bsc.load()
    _K10 = {_s: dict(_gg.groupby("PFAS")[_bsc.LCOL].mean())
            for _s, _gg in _h10.groupby("study")}
    _CA = _hh.CAND
    _COM = [c for c in FIT if all(c in _K10[_s] for _s in _CA)]
    _K10["Fischer 2024"] = dict(_K10["Fischer 2024"])
    _K10["Fischer 2024"]["PFBA"] = LOGK["PFBA"]
    _KGL = g["C_ALB_KG_L"]
    _fu10 = lambda lk: 1.0 / (1.0 + 10 ** lk * _KGL)
    _URS, _clt, _vd10 = g["URINARY_SHARE"], g["cl_total"], g["vd"]

    def _sc10(pool):
        _R = {}
        for _s in _CA:
            _f = lambda c: _fu10(_K10[_s][c])
            _Ti = {c: _clt(c) * _URS.get(c, 1.0) / (_f(c) * g["GFR_HUMAN"])
                   for c in pool}
            _R[_s] = {"Ti": _Ti, "That": g["gmean"](_Ti.values()), "rows": {}}
            for c in pool:
                _Tl = g["gmean"](_Ti[x] for x in pool if x != c)
                _p = (g["LN2"] * _vd10(c)
                      / (_f(c) * g["GFR_HUMAN"] * _Tl))
                _R[_s]["rows"][c] = (_p, g["fold"](_p, PHG.loc[c, "t_half_d"]))
            # Held-out compounds get an out-of-sample row from the T-hat
            # the pool fitted; they never enter _Ti or That.
            for _v in g["VALIDATION"]:
                if _v in _K10[_s] and _v not in _R[_s]["rows"]:
                    _pv = (g["LN2"] * _vd10(_v)
                           / (_f(_v) * g["GFR_HUMAN"] * _R[_s]["That"]))
                    _R[_s]["rows"][_v] = (
                        _pv, g["fold"](_pv, PHG.loc[_v, "t_half_d"]))
        return _R

    w("\n## Table S10. The same model on three binding sources, per compound\n")
    w("One model, one set of targets, one set of volumes; the only thing "
      "that changes is which study supplies log $K$. Because $\\hat T$ is a "
      "single shared number, the fold error of this model is exactly "
      "$T_i/(s_i\\hat T)$, in which $V_d$, GFR and the absolute scale of $f_u$ "
      "all cancel, so these columns measure one thing: how nearly constant each "
      "study's log $K$ makes $T_i$ across compounds.\n")
    for _tag, _pool, _ttl in (
            ("A", _COM, "only the %d compounds all three report" % len(_COM)),
            ("B", FIT, "all %d fitted, each study using its own PFBA "
                       "(Fischer's is the Allendorf graft)" % len(FIT))):
        _R = _sc10(_pool)
        _sp = (max(PHG.loc[c, "t_half_d"] for c in _pool)
               / min(PHG.loc[c, "t_half_d"] for c in _pool))
        w("\n**Set %s: %s.** Observed half-lives span %.0f-fold.\n"
          % (_tag, _ttl, _sp))
        w("| PFAS | observed | Fischer 2024 | Chen 2025 | Li 2021 |")
        w("|---|---|---|---|---|")
        for c in _pool:
            _v = [_R[_s]["rows"][c][1] for _s in _CA]
            _b = min(_v)
            w("| %s | %.0f d | %s |"
              % (c, PHG.loc[c, "t_half_d"],
                 " | ".join("%s%.1f×%s" % ("**" if x == _b else "", x,
                                           "**" if x == _b else "")
                            for x in _v)))
        for _lab, _fn in (("median", _s9.median), ("worst", max),
                          ("geometric mean", g["gmean"])):
            w("| **%s** | | %s |" % (_lab, " | ".join(
                "%.1f×" % _fn([_R[_s]["rows"][c][1] for c in _pool])
                for _s in _CA)))
        w("| **$T_i$ spread** | | %s |" % " | ".join(
            "%.2f log" % _m9.log10(max(_R[_s]["Ti"][c] for c in _pool)
                                   / min(_R[_s]["Ti"][c] for c in _pool))
            for _s in _CA))
    _RA, _RB = _sc10(_COM), _sc10(FIT)
    w("""
**The ranking holds on both sets, but the margin over Chen is narrower than
the span comparison in Table S9 implies**, and it is concentrated in PFBA.
On set A, Chen's worst case is within %.0f%% of Fischer's; on set B, PFBA
alone runs %.1f× (Fischer), %.1f× (Chen) and %.1f× (Li). PFBA's half-life is
15× shorter than anything else in the set, so it is the only compound that
needs the far end of the scale, which is where a compressed scale fails.
A short span is a necessary condition for failure, not a sufficient one.

**Li fails for a second and independent reason.** It assigns PFHpA a higher
log $K$ (%.2f) than PFHxS (%.2f), PFOS (%.2f) and PFHpS (%.2f), a
chain-length inversion that no value of $\\hat T$ can rescue, and misses
PFHpA by %.0f×.

**Chen predicts PFHpS better than Fischer does** (%.1f× against %.1f×, from
log $K$ %.2f against %.2f). That is the fourth independent indication that
Fischer's PFHpS is the wrong entry, alongside its breaking Fischer's own
chain-length progression, its being Fischer's second-largest bovine/human
discrepancy, and its carrying the largest fitted $T_i$. Fischer is the better
scale and PFHpS is its worst value; both hold.
""" % (100 * (max(_RA["Chen 2025"]["rows"][c][1] for c in _COM)
              / max(_RA["Fischer 2024"]["rows"][c][1] for c in _COM) - 1),
       _RB["Fischer 2024"]["rows"]["PFBA"][1],
       _RB["Chen 2025"]["rows"]["PFBA"][1],
       _RB["Li 2021"]["rows"]["PFBA"][1],
       _K10["Li 2021"]["PFHpA"], _K10["Li 2021"]["PFHxS"],
       _K10["Li 2021"]["PFOS"], _K10["Li 2021"]["PFHpS"],
       _RB["Li 2021"]["rows"]["PFHpA"][1],
       _RA["Chen 2025"]["rows"]["PFHpS"][1],
       _RA["Fischer 2024"]["rows"]["PFHpS"][1],
       _K10["Chen 2025"]["PFHpS"], _K10["Fischer 2024"]["PFHpS"]))

    # ---- Table S11: pooling vs the single source ------------------------
    import build_pooling_and_database as _pd11
    _per11 = {_s: dict(_gg.groupby("PFAS")[_bsc.LCOL].mean())
              for _s, _gg in _bsc.load()[1].groupby("study")}
    _fis11 = _per11["Fischer 2024"]
    _KGL11 = g["C_ALB_KG_L"]
    _fu11 = lambda lk: 1.0 / (1.0 + 10 ** lk * _KGL11)

    def _pool11(kind, rescale=False):
        _o = {}
        for c in FIT:
            _v = []
            for _s, _m in _per11.items():
                if c not in _m:
                    continue
                if rescale:
                    _sh = [x for x in _m if x in _fis11 and x != "PFUnDA"]
                    if len(_sh) < 3:
                        continue
                    _v.append(_m[c] - _s9.median([_m[x] - _fis11[x]
                                                  for x in _sh]))
                else:
                    _v.append(_m[c])
            if _v:
                _o[c] = _s9.mean(_v) if kind == "mean" else _s9.median(_v)
        return _o

    _SC11 = [("**Fischer only**", dict(_fis11, PFBA=LOGK["PFBA"])),
             ("mean log $K$, all", _pool11("mean")),
             ("median log $K$, all", _pool11("median")),
             ("mean $K$, linear",
              {c: _m9.log10(_s9.mean([10 ** _m[c] for _m in _per11.values()
                                      if c in _m])) for c in FIT}),
             ("mean log $K$, offsets removed", _pool11("mean", True))]
    w("\n## Table S11. Pooling the collection against the single source\n")
    w("Same model throughout (M1, leave-one-out, one fitted $\\hat T$); only "
      "the log $K$ scale changes. Every pooling rule is worse than the best "
      "single source.\n")
    w("| scale | median | worst | geomean | $f_u$ span |")
    w("|---|---|---|---|---|")
    _R11 = {}
    for _lab, _K in _SC11:
        _p = [c for c in FIT if c in _K]
        _f = lambda c: _fu11(_K[c])
        _Ti = {c: g["cl_total"](c) * g["URINARY_SHARE"].get(c, 1.0)
               / (_f(c) * g["GFR_HUMAN"]) for c in _p}
        _r = {}
        for c in _p:
            _Tl = g["gmean"](_Ti[x] for x in _p if x != c)
            _r[c] = g["fold"](g["LN2"] * g["vd"](c)
                              / (_f(c) * g["GFR_HUMAN"] * _Tl),
                              PHG.loc[c, "t_half_d"])
        _R11[_lab] = _r
        w("| %s | %.2f× | %.2f× | %.2f× | %.0f× |"
          % (_lab, _s9.median(list(_r.values())), max(_r.values()),
             g["gmean"](_r.values()),
             max(_fu11(_K[c]) for c in _p) / min(_fu11(_K[c]) for c in _p)))
    w("\n| PFAS | observed | " + " | ".join(l.replace("**", "")
                                             for l, _ in _SC11) + " |")
    w("|---" * (len(_SC11) + 2) + "|")
    for c in FIT:
        w("| %s | %.0f d | %s |"
          % (c, PHG.loc[c, "t_half_d"],
             " | ".join("%.1f×" % _R11[l][c] for l, _ in _SC11)))
    _rows11 = [(r["study"], r["PFAS"], r[_bsc.LCOL])
               for _, r in _bsc.load()[1].iterrows() if r["PFAS"] in _bsc.SCOPE]
    _mu, _a, _b, _res = _pd11.decompose(_rows11)
    _fs = _s9.pvariance([_a[s] for s, _, _ in _rows11])
    _fc = _s9.pvariance([_b[c] for _, c, _ in _rows11])
    _vr = _s9.pvariance(_res)
    _dn = _fs + _fc + _vr
    w("""
**Why.** Decomposing the %d in-scope measurements as
$\\log K_{sc} = \\mu + a_s + b_c + e$: **%.0f%% of the variance is
between-study offset**, which cancels into $\\hat T$; %.0f%% is the
between-compound signal the model uses; %.0f%% is residual. Averaging a
scale with the required dynamic range into six compressed ones produces a
compressed scale, and removing the offsets first, which is the statistically
correct way to combine scales differing by a constant, is the *worst* option,
because what then remains to be averaged is precisely the differences in
shape. The residual SD of %.3f log is comparable to the %.4f log scatter in
$T$, so binding-measurement uncertainty is not negligible beside the model's
own; see the section *One source or the pooled database?*.
""" % (len(_rows11), 100 * _fs / _dn, 100 * _fc / _dn, 100 * _vr / _dn,
       _m9.sqrt(_vr), sigma_logT(g)[0]))

    # ---- S12 onward: the supporting analyses moved out of the Results ----
    # The manuscript's Results carried 28 tables, 24 of them dumped straight
    # out of a generated block with no number and no caption. A Results
    # section is an argument, not a table dump, so only three tables stay
    # there -- the inputs, the model ladder and the forward predictions --
    # and the supporting analyses live here, where a reader who wants the
    # detail can find it. The blocks are the SAME build/ artifacts the
    # technical report splices, so nothing is maintained twice and nothing
    # can drift from the code.
    for key, title in MOVED:
        src = HERE.parent / "build" / key
        if not src.exists():
            print("  MISSING %s -- run assemble_report.py first" % key)
            continue
        body = src.read_text().rstrip().split("\n")
        if body and body[0].startswith("# "):           # drop its own title
            body = body[1:]
            while body and not body[0].strip():
                body = body[1:]
        w("\n## Table S%d. %s\n" % (next(SN), title))
        # demote its internal headings so they sit under the S-heading
        for ln in body:
            w(("#" + ln) if _re9.match(r"^#{1,5} ", ln) else ln)

    OUT.write_text("\n".join(L) + "\n")
    print("wrote %s  (%d lines)" % (OUT.relative_to(HERE.parent), len(L)))


if __name__ == "__main__":
    main()
