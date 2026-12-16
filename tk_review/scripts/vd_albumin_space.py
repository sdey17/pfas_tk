"""Why Chiu's volumes are 3-6x Andersson's, and which to believe.

Chiu 2022 and Andersson 2025 agree on how fast PFOA leaves human serum
(k = 0.221 vs 0.230 /y, 4 percent apart) and disagree 5.8-fold on the
volume of distribution. This file asks why, rules out the explanation
everyone reaches for first, and offers a physiological anchor.

THE SPLIT THAT MAKES THE QUESTION TRACTABLE. k is a SHAPE parameter:
a serum time-series after exposure stops gives the decay slope with no
external information, and both studies have that. Vd and CL are SCALE
parameters: getting either means turning a concentration into a mass,
which no serum curve can do. That needs an external anchor, and the two
studies anchored at opposite ends of the body -- Chiu on estimated
INTAKE, Andersson on measured OUTPUT. So k inherits none of the anchor's
error and Vd inherits all of it. The gap is a mass-balance discrepancy,
not a disagreement about distribution.

WHAT THIS FILE RULES OUT. The first explanation offered is always that
the cohorts sat at different serum PFAS concentrations. Four tests say
no; section 2.

WHAT IT OFFERS INSTEAD. PFOA and PFOS are >99.9 percent albumin-bound,
so a near-totally albumin-bound solute should occupy roughly the space
albumin occupies. That space is computable from physiology alone and
owes nothing to any PFAS study. Andersson and Abraham bracket it; Chiu
sits 3 to 4 times outside it.

Writes build/VD_ALBUMIN_SPACE.md.

Run from tk_review/ :  python3 -I scripts/vd_albumin_space.py
"""
import math
import pathlib
import statistics
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
BUILD = HERE.parent / "build"

# --- physiology, none of it from a PFAS study ------------------------
ALB_G_L = 40.0          # serum albumin, g/L, healthy adult
ALB_MW = 66500.0        # g/mol
TOTAL_ALB_G = 300.0     # total exchangeable albumin pool, 70 kg adult
BW = 70.0               # kg
PLASMA_ML_KG = 45.0     # plasma volume
ECF_ML_KG = 200.0       # extracellular fluid

MW = {"PFBA": 214.04, "PFBS": 300.10, "PFPeS": 350.11, "PFHxS": 400.11,
      "PFHpA": 364.06, "PFOA": 414.07, "PFOS": 500.13, "PFNA": 464.08,
      "PFHpS": 450.12}

# --- the two studies, as each reports itself -------------------------
# Chiu 2022 EHP 130:127001 reports Vd (L/kg) and T-half (y); CL is the
# derived one. k = ln2/T-half.
CHIU = {"PFOA": (430, 3.14), "PFOS": (320, 3.36),
        "PFNA": (190, 2.35), "PFHxS": (290, 8.30)}
# Andersson 2025 Environ Res 285:122487 reports measured route
# clearances (mL/d/kg) and a measured k (/y); Vd is the derived one.
ANDERSSON = {"PFOA": (0.034, 0.017, 0.23, 74, 10),
             "PFOS": (0.011, 0.048, 0.22, 93, 100)}  # +median serum ng/mL
# Abraham 2024 Environ Int 193:109047 Table 3/4: the only DIRECT human
# Vd, absorbed dose / back-extrapolated C0. n=1.
ABRAHAM_VD = {"PFBA": 132, "PFBS": 137, "PFHxS": 125, "PFHpA": 128,
              "PFOA": 121, "PFOS": 152, "PFNA": 124}
ABRAHAM_FULL = {"PFBA": 132, "PFPeA": 110, "PFHxA": 119, "PFHpA": 128,
                "PFOA": 121, "PFNA": 124, "PFDA": 184, "PFUnDA": 241,
                "PFDoDA": 354, "PFBS": 137, "PFHxS": 125, "PFOS": 152}
NC_FULL = {"PFBA": 4, "PFPeA": 5, "PFHxA": 6, "PFHpA": 7, "PFOA": 8,
           "PFNA": 9, "PFDA": 10, "PFUnDA": 11, "PFDoDA": 12,
           "PFBS": 4, "PFHxS": 6, "PFOS": 8}

LN2 = math.log(2)
Y = 365.25


def albumin_space_ml_kg():
    """Volume a solute confined to the exchangeable albumin pool occupies."""
    g_per_kg = TOTAL_ALB_G / BW
    return g_per_kg / ALB_G_L * 1000.0


def main():
    L = []
    w = L.append
    v_alb = albumin_space_ml_kg()
    alb_uM = ALB_G_L / ALB_MW * 1e6

    w("# The volume gap: why it is not serum concentration, "
      "and what the albumin pool says\n")
    w("\nChiu 2022 and Andersson 2025 agree on how fast PFOA leaves "
      "human serum and disagree almost six-fold on the volume of "
      "distribution. This file takes that apart.\n")

    # ---- 1. shape against scale ---------------------------------------
    w("\n## 1. Why $k$ can agree while $V_d$ cannot\n")
    w("| quantity | kind | what identifies it | external anchor needed |")
    w("|---|---|---|---|")
    w("| $k$ | shape | the slope of serum against time | **none** |")
    w("| $V_d$, $CL$ | scale | turning a concentration into a mass "
      "| **yes** |")
    w("\nBoth studies observe serum falling, so both get $k$, and they "
      "agree. Neither can get a mass from a concentration without "
      "something external, and they chose opposite externals:\n")
    w("| study | anchor | direction | $V_d$ is then |")
    w("|---|---|---|---|")
    w("| Chiu 2022 | estimated **intake** | mass in | how big a volume "
      "makes the observed serum follow from that intake |")
    w("| Andersson 2025 | measured **output** | mass out | how big a "
      "volume is losing that much at this serum level |")
    w("| Abraham 2024 | administered **dose** | mass in, weighed | "
      "dose / back-extrapolated $C_0$: measured outright |")
    w("\n$k$ inherits none of the anchor's error and $V_d$ inherits all "
      "of it. **The disagreement is a mass-balance discrepancy between "
      "an estimated input and a measured output, not a disagreement "
      "about distribution.**\n")

    rows = []
    for c, (clr, clf, kA, vdA, _ser) in ANDERSSON.items():
        vdC, thC = CHIU[c]
        kC = LN2 / thC
        clC, clA = vdC * kC, (clr + clf) * Y
        rows.append((c, vdC, vdA, vdC / vdA, kC, kA, kC / kA,
                     clC, clA, clC / clA))
    w("| | $V_d$ Chiu | $V_d$ Ands | ratio | $k$ Chiu | $k$ Ands | "
      "ratio | $CL$ Chiu | $CL$ Ands | ratio |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        w("| %s | %.0f | %.0f | %.1fx | %.3f | %.3f | **%.2fx** | "
          "%.0f | %.1f | **%.1fx** |" % r)
    w("\n$V_d$ mL/kg, $k$ /year, $CL$ mL/kg-year. Chiu reports $V_d$ "
      "and $t_{1/2}$ (so $k$ is theirs, $CL$ derived); Andersson "
      "reports route clearances and $k$ (so $CL$ is theirs, $V_d$ "
      "derived).\n")

    REPORTED_NG_D = {"PFOA": (26, 15), "PFOS": (91, 364)}  # urine, faeces
    for c, (clr, clf, kA, vdA, ser) in ANDERSSON.items():
        vdC, thC = CHIU[c]
        need = vdC * LN2 / thC / Y * BW * ser
        found = sum(REPORTED_NG_D[c])
        w("- **%s.** At %g ng/mL serum in a %g kg adult, Chiu's "
          "parameters require **%.0f ng/day** to leave the body; "
          "Andersson collected **%.0f ng/day**. %.0f%% unaccounted."
          % (c, ser, BW, need, found, 100 * (1 - found / need)))

    # ---- 2. the serum-concentration explanation, ruled out -------------
    w("\n## 2. It is not the serum PFAS concentration\n")
    w("\nThe cohorts did sit at different serum levels, so the first "
      "explanation offered is always that $V_d$ is concentration-"
      "dependent. Four tests, and all four say no.\n")

    w("\n### 2a. Albumin is three orders of magnitude from saturation\n")
    w("\n$V_d$ could depend on concentration if the binding that holds "
      "PFAS in plasma saturated. Serum albumin is %.0f &micro;M. "
      "Against that:\n" % alb_uM)
    w("| cohort | PFAS | serum ng/mL | &micro;M | share of albumin |")
    w("|---|---|---|---|---|")
    for coh, c, ser in [
            ("NHANES general population", "PFOA", 4),
            ("Ronneby 2016 (Andersson)", "PFOA", 10),
            ("Ronneby 2016 (Andersson)", "PFOS", 100),
            ("Little Hocking (a Chiu site), high end", "PFOA", 400),
            ("Gao 2015 occupational, the highest measured", "PFOS", 1386)]:
        uM = ser / MW[c]
        w("| %s | %s | %d | %.4f | %.3f%% |"
          % (coh, c, ser, uM, 100 * uM / alb_uM))
    w("\nEven the most contaminated occupational cohort ever measured "
      "occupies under half a percent of the albumin pool. "
      "$f_u = 1/(1 + 10^{\\log K}C_{alb})$ is linear across this whole "
      "range, so $V_d$ cannot move with concentration through binding.\n")

    w("\n### 2b. If it were concentration, $k$ would have moved first\n")
    w("\nAny saturable mechanism -- binding, tubular reabsorption, a "
      "transporter -- acts on clearance, and clearance over volume is "
      "$k$. Across cohorts spanning 4 to 1386 ng/mL, $k$ is 0.221 "
      "against 0.230 /y. Flat. A mechanism that leaves $k$ untouched "
      "while moving $V_d$ six-fold is not a kinetic mechanism.\n")

    w("\n### 2c. The disequilibrium story points the wrong way\n")
    w("\nAndersson sampled three years after exposure ceased; Chiu's "
      "cohorts were sampled during or shortly after exposure. If a "
      "slowly-equilibrating tissue depot made the body deviate from "
      "one compartment, then late in washout serum would have fallen "
      "while the depot still held, so body burden over serum -- which "
      "is $V_d$ -- would read HIGH for Andersson and LOW for Chiu. "
      "The observed gap is the other way round.\n")

    w("\n### 2d. The matrix difference is far too small\n")
    w("\nBoth studies report serum; Abraham reports plasma. Serum and "
      "plasma PFAS differ by about 10 percent, whole blood by about "
      "half. None of that is a factor of six.\n")

    w("\nDirection matters too: for PFOA, Chiu's cohorts ran at HIGHER "
      "serum than Ronneby's 10 ng/mL (Little Hocking in the hundreds). "
      "Saturable reabsorption would give those people faster clearance "
      "for real physiological reasons -- and a shorter half-life. "
      "Chiu's PFOA half-life is 3.14 y against Ronneby's 2.7 to 3.0 y. "
      "No such signal.\n")

    # ---- 3. the albumin space ------------------------------------------
    w("\n## 3. What volume should a >99.9% albumin-bound solute have?\n")
    w("\nThis is computable from physiology alone and owes nothing to "
      "any PFAS measurement.\n")
    w("| quantity | value |")
    w("|---|---|")
    w("| total exchangeable albumin, %g kg adult | %g g |" % (BW, TOTAL_ALB_G))
    w("| per kg | %.2f g/kg |" % (TOTAL_ALB_G / BW))
    w("| serum albumin | %g g/L |" % ALB_G_L)
    w("| **albumin distribution volume** | **%.0f mL/kg** |" % v_alb)
    w("| plasma volume alone | %g mL/kg |" % PLASMA_ML_KG)
    w("| extracellular fluid | %g mL/kg |" % ECF_ML_KG)
    w("\nA solute that is >99.9 percent albumin-bound and binds nothing "
      "else should occupy about **%.0f mL/kg**. Binding to anything "
      "beyond albumin -- hepatic L-FABP is the obvious candidate -- "
      "pushes it above that; nothing pushes it below plasma volume.\n"
      % v_alb)

    # ---- 4. every volume against the anchor -----------------------------
    w("\n## 4. Every human volume against the albumin space\n")
    w("| study | basis | PFOA | x alb | PFOS | x alb |")
    w("|---|---|---|---|---|---|")
    for s, (a, b, basis) in {
            "Andersson 2025": (74, 93, "derived from measured output"),
            "Abraham 2024": (121, 152, "MEASURED, dose / $C_0$"),
            "Chiu 2022": (430, 320, "fitted against an assumed intake"),
    }.items():
        w("| %s | %s | %d | %.1fx | %d | %.1fx |"
          % (s, basis, a, a / v_alb, b, b / v_alb))
    w("\n**Andersson and Abraham bracket the albumin space; Chiu sits "
      "3 to 4 times outside it.** For Chiu's volume to be right, about "
      "three-quarters of the body burden must sit where albumin does "
      "not go. That is not impossible -- human autopsy liver "
      "concentrations do exceed serum -- but it is a substantial "
      "physiological claim, and a one-compartment model has no tissue "
      "compartment in which to make it. The volume there is whatever "
      "number reconciles the assumed intake with the observed serum.\n")

    w("\nAbraham at 1.1 to 1.4 times the albumin space is what albumin "
      "plus modest hepatic binding looks like. That is the "
      "physiologically coherent answer, and it is also the only "
      "directly measured one.\n")

    # ---- 5. is the volume nearly constant across the series? ------------
    w("\n## 5. The anchor's own consequence: $V_d$ should barely vary\n")
    w("\nThe albumin pool is the same pool whatever is bound to it, so "
      "if albumin sets the volume, $V_d$ should be close to constant "
      "across the series and the compound-to-compound variation in the "
      "adopted set should be largely artefact. Abraham measured that "
      "directly.\n")
    w("| | $n_C$ | Abraham measured | x albumin space |")
    w("|---|---|---|---|")
    for c in sorted(ABRAHAM_FULL, key=lambda x: (NC_FULL[x], x)):
        w("| %s | %d | %d | %.1fx |"
          % (c, NC_FULL[c], ABRAHAM_FULL[c], ABRAHAM_FULL[c] / v_alb))
    inset = [ABRAHAM_VD[c] for c in ABRAHAM_VD]
    short = [v for c, v in ABRAHAM_FULL.items() if NC_FULL[c] <= 9]
    longc = [v for c, v in ABRAHAM_FULL.items() if NC_FULL[c] >= 10]
    w("\n- Across the seven compounds this model fits that Abraham "
      "dosed, his volumes span **%d to %d mL/kg, a factor of %.2f**."
      % (min(inset), max(inset), max(inset) / min(inset)))
    w("- Across his whole C4-C9 range: %d to %d, a factor of %.2f. "
      "Flat." % (min(short), max(short), max(short) / min(short)))
    w("- C10 and above: %d to %d. The rise begins past C9, which is "
      "where binding beyond albumin would be expected."
      % (min(longc), max(longc)))
    w("\nThe adopted set spans 170 to 430 mL/kg over the same C4-C9 "
      "range, a factor of 2.5, against Abraham's measured 1.26. **Most "
      "of the compound-to-compound variation in the adopted volumes is "
      "not in the measurement.**\n")

    # ---- 6. score the three shapes --------------------------------------
    try:
        from build_si_tables import namespace
        g = namespace()
        GFR, FIT, gmean = g["GFR_HUMAN"], list(g["FIT"]), g["gmean"]
        fu, vd0, t_half = g["fu_binding"], g["vd"], g["t_half"]
        US = dict(g["URINARY_SHARE"])

        def score(vdf):
            T = {c: (LN2 * vdf(c) / t_half(c)) * US.get(c, 1.0)
                 / (fu(c) * GFR) for c in FIT}
            That = gmean(list(T.values()))
            folds = {}
            for c in FIT:
                Tl = gmean([T[k] for k in FIT if k != c])
                pred = LN2 * vdf(c) / (fu(c) * GFR * Tl)
                folds[c] = max(pred / t_half(c), t_half(c) / pred)
            return (That, statistics.median(folds.values()),
                    max(folds.values()), max(folds, key=folds.get))

        kscale = gmean([ABRAHAM_VD[c] / vd0(c) for c in ABRAHAM_VD])

        def vd_abr(c):
            return float(ABRAHAM_VD.get(c, vd0(c) * kscale))

        w("\n## 6. What each volume shape does to the model\n")
        w("| volumes | spread | $\\hat T$ | reabsorption | median | "
          "worst |")
        w("|---|---|---|---|---|---|")
        for lab, f, spread in (
                ("as adopted", vd0, "2.5x (170-430)"),
                ("flat, albumin space %.0f" % v_alb,
                 lambda c: v_alb, "1.0x, by construction"),
                ("Abraham measured, gaps at his scale", vd_abr,
                 "1.3x (121-152)")):
            That, med, wst, who = score(f)
            w("| %s | %s | %.4f | %.1f%% | %.2fx | %.2fx (%s) |"
              % (lab, spread, That, 100 * (1 - That), med, wst, who))
        w("\n**This is where the albumin anchor runs into the fit, "
          "and the tension should not be smoothed over.** A uniform "
          "RESCALING of every volume cancels exactly between the "
          "prediction and $\\hat T$, and costs nothing. Going FLAT is "
          "not a rescaling: it discards the compound-to-compound "
          "ratios, and the model gets worse on both ends -- median "
          "1.29x to 1.39x, worst 4.55x to 6.88x. Abraham's measured "
          "set, which is nearly flat, lands in the same place.\n")
        w("\nSo the adopted spread of 170 to 430 mL/kg is carrying "
          "something the fit uses, even though Abraham's measurements "
          "say that spread is not in the volumes. Two readings, and "
          "this report cannot yet choose between them:\n")
        w("1. **The spread is absorbing error from elsewhere in the "
          "chain** -- most likely the binding constants, since $V_d$ "
          "and $f_u$ enter the prediction as a ratio and a "
          "compensating error in either is invisible to the fit. On "
          "this reading the adopted volumes are partly a fudge factor "
          "and flattening them exposes a binding problem rather than "
          "creating a volume problem.")
        w("2. **Abraham's flatness is wrong** -- n = 1, and his "
          "long-chain volumes rest on extrapolated half-lives.")
        w("\nWhat is NOT in doubt either way: the overall SCALE of the "
          "adopted volumes is too high, and because scale cancels, "
          "correcting it changes the reabsorption fraction (87.8 "
          "percent to 93-95 percent) and almost nothing else.\n")
    except Exception as exc:                      # pragma: no cover
        w("\n## 6. Model scoring unavailable: %s\n" % exc)

    # ---- 7. what would have to be true ----------------------------------
    w("\n## 7. What would have to be true\n")
    w("- **For Chiu.** Either the reconstructed historical water "
      "concentrations are high, or the 20 percent relative-source-"
      "contribution split misattributes background serum to water, or "
      "roughly three-quarters of the body burden sits outside the "
      "albumin pool. Their drinking-water intake is NOT the obvious "
      "culprit: `DWI_BW` is fixed at 12.33 mL/kg-day (0.86 L/day at "
      "%g kg) from a national consumption survey, well below the 2 "
      "L/day regulatory default. $V_d$ scales linearly with that fixed "
      "value, so it is the right lever to check -- but the value "
      "chosen is not inflated." % BW)
    w("- **For Andersson.** Spot rather than 24-h collections (the "
      "authors flag the downward bias), 57 of 147 faecal PFOA samples "
      "below a 10.8 ng/g limit, and routes nobody collected: sweat, "
      "desquamation, menstrual blood, hair, breast milk. Stacked at "
      "their generous ends these reach perhaps 2x, not 6x.")
    w("- **For Abraham.** n = 1, a 67-year-old man, and only about a "
      "quarter of a PFOA half-life observed inside the 450-day window, "
      "so the 5.5 y is extrapolated. Too long a half-life gives too "
      "LOW a clearance; even at 3 y his clearance would be 28 "
      "mL/kg-year, still well under Chiu's 95.")
    w("\n**The reading this file supports.** Chiu's volume is an "
      "internal parameter of a model built to predict serum from "
      "drinking water, and at that job the model is validated "
      "out-of-sample. It is not an independent measurement of a "
      "physiological volume, and it should not be lifted out and used "
      "as one -- which is what EPA, and this project, have done. The "
      "two estimates anchored on measured or administered mass agree "
      "with each other and with the albumin pool. The likeliest true "
      "value is **75 to 150 mL/kg**, and the adopted 430 is probably "
      "3 to 4 times high.\n")
    w("\nBecause a uniform volume rescaling cancels, that costs the "
      "fit almost nothing. What it changes is the number the fit is "
      "read for: the reabsorption fraction.\n")

    BUILD.mkdir(exist_ok=True)
    (BUILD / "VD_ALBUMIN_SPACE.md").write_text("\n".join(L) + "\n")
    print("wrote build/VD_ALBUMIN_SPACE.md")


if __name__ == "__main__":
    main()
