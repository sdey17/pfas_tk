"""Four independent human route-split datasets, and what each one costs.

The model's s_i (the urinary share of total clearance) is measured for
three compounds and assumed to be 1 for five. This file asks what the
human literature actually says about those five, using datasets that
were not consulted when s_i was set.

The four:

  Fujii 2015    bile from biliary-drainage patients and urine from
                healthy volunteers, C7 to C14 PFCAs. The only human
                study that measures the biliary leg directly.
  Zhang 2013    paired serum and urine, 86 people, renal clearance for
                C6 to C11 plus isomers.
  Gao 2015      paired serum and urine, 36 occupational workers at a
                Chinese fluorochemical plant, same equation as Zhang.
  Andersson     matched serum, urine and faeces, 147 Ronneby subjects.
                Already adopted for PFOA and PFOS; carried here as the
                comparator the other three are scored against.

A renal clearance alone does not give a route split. It gives one of
the two numbers; the share needs a total. So for Zhang and Gao the
share below is CL_renal divided by the total clearance THIS report
adopts, and it inherits every objection to that total. Only Andersson
measures both legs in the same people. Fujii measured bile rather than
faeces, and Abraham detected only one route per compound, so for Abraham
the complementary share is a residual rather than a measurement.

Writes build/ROUTE_INDEPENDENT.md.

Run from tk_review/ :  python3 -I scripts/route_split_independent.py
"""
import itertools
import math
import pathlib
import statistics
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
BUILD = HERE.parent / "build"

# ---------------------------------------------------------------------
# Fujii Y, Niisoe T, Harada KH, Uemoto S, Ogura Y, Takenaka K, Koizumi A.
# J Occup Health 2015;57:1-12. doi:10.1539/joh.14-0136-OA
# Table 2, mL/day/kg, body weight taken as 50 kg by the authors.
# cl_bile is MEASURED (bile from drainage patients, N=5).
# cl_urine is MEASURED (24 h urine, N=10).
# cl_faecal is DERIVED as cl_bile * (1 - R) with R = 0.98 assumed.
# ---------------------------------------------------------------------
FUJII = {
    #            urine   bile    faecal(derived)  total(derived)
    "PFHpA":  (0.674,  None,   None,   0.674),
    "PFOA":   (0.044,  2.62,   0.052,  0.096),
    "PFNA":   (0.038,  1.20,   0.024,  0.062),
    "PFDA":   (0.015,  2.51,   0.050,  0.066),
    "PFUnDA": (0.005,  3.02,   0.060,  0.065),
    "PFDoDA": (0.005,  3.27,   0.065,  0.070),
    "PFTrDA": (0.006,  3.57,   0.071,  0.077),
    "PFTeDA": (None,  11.22,   0.224,  0.224),
}
FUJII_R = 0.98          # the assumed enterohepatic reabsorption fraction
FUJII_VD = 200.0        # mL/kg, the volume it was calibrated against
FUJII_THALF = 3.8 * 365.25   # days, Olsen 2007 PFOA

# ---------------------------------------------------------------------
# Zhang Y, Beesoon S, Zhu L, Martin JW. Environ Sci Technol
# 2013;47:10619-27. doi:10.1021/es401905e
# Table 2, renal clearance mL/day/kg, male and older-female group
# (the group with no menstrual route). (mean, geometric mean, n)
# ---------------------------------------------------------------------
ZHANG = {
    "PFHxS": (0.027, 0.018, 64),
    "PFOS":  (0.037, 0.024, 66),
    "PFHpA": (0.610, 0.390, 31),
    "PFNA":  (0.150, 0.100, 50),
    "PFOA":  (0.770, 0.270, 66),
}

# ---------------------------------------------------------------------
# Gao Y, Fu J, Cao H, Wang Y, Zhang A, Liang Y, Wang T, Zhao C, Jiang G.
# Environ Sci Technol 2015;49:6953-62. doi:10.1021/acs.est.5b00778
# Table 2, renal clearance mL/day/kg, sum over isomers, 36 workers.
# Same estimating equation as Zhang (paired serum and spot urine).
# (geometric mean, median, n valid)
# ---------------------------------------------------------------------
GAO = {
    "PFHxS": (0.05, 0.04, 57),
    "PFOS":  (0.01, 0.01, 61),
    "PFOA":  (0.10, 0.08, 61),
}

# Serum PFOS the three cohorts sat at, ng/mL. Gao's is sum-of-isomers
# geometric mean read off their Table 1. Andersson's is the published
# median. Zhang's is NOT taken from their paper: it is the order of
# magnitude a Canadian blood-bank cohort of that period sits at, and it
# is carried here only to order the three cohorts, never in arithmetic.
SERUM = {"Zhang 2013": ("general population", None, "order 10"),
         "Gao 2015": ("occupational", 1386.0, "1386"),
         "Andersson 2025": ("contaminated water", 100.0, "100")}


# ---------------------------------------------------------------------
# Gao 2015 Table 2, renal clearance BY ISOMER, mL/day/kg, geometric mean.
# This is the within-compound test: chain length, head group, molecular
# weight and cohort are all held fixed, and only the branch position
# moves. Gao also docked each isomer against HSA (Table S11) and found
# the linear isomer the stronger binder in every case.
# ---------------------------------------------------------------------
GAO_ISOMER = {
    "PFOS": {"n-": 0.01, "1m-": 0.11, "(3+5)m-": 0.02, "4m-": 0.03,
             "iso-": 0.04, "m2-": 0.10},
    "PFOA": {"n-": 0.09, "3m-": 0.07, "4m-": 1.19, "5m-": 0.38,
             "iso-": 0.19},
    "PFHxS": {"n-": 0.04, "br-": 0.18},
}


def fmt(x, n=3):
    return "n.d." if x is None else f"{x:.{n}f}"


def main():
    from build_si_tables import namespace
    g = namespace()
    LN2, GFR = g["LN2"], g["GFR_HUMAN"]
    vd, fu, t_half, FIT = g["vd"], g["fu_binding"], g["t_half"], g["FIT"]
    gmean, US = g["gmean"], dict(g["URINARY_SHARE"])

    def cl_tot(c):
        return LN2 * vd(c) / t_half(c)

    T = {c: cl_tot(c) * US.get(c, 1.0) / (fu(c) * GFR) for c in FIT}
    That = gmean(T.values())

    L = []
    w = L.append
    w("# Independent human evidence on the urinary share\n")
    w("\nThe model takes the urinary share s_i as measured for three "
      "compounds and as 1 for the other five. This file scores that "
      "choice against three human datasets that had no part in setting "
      "it.\n")

    # ---- 0. the complete human faecal inventory ------------------------
    # Compiled from a systematic PubMed sweep of
    # Fluorocarbons[MeSH] AND Feces[MeSH] AND Humans[MeSH] (25 hits,
    # 2026-12-15) plus the project's own reading. Only the first two
    # rows yield a faecal CLEARANCE; the rest measure the matrix
    # without converting it to a clearance, or measure bile instead.
    w("\n## 0. Every human study that measured the faecal leg\n")
    w("| study | people | faecal matrix | what it yields | compounds |")
    w("|---|---|---|---|---|")
    for row in [
        ("Abraham 2024", "1", "faeces, 450 d",
         "faecal clearance, one route per compound",
         "PFOA, PFNA, PFDA, PFUnDA, PFDoDA"),
        ("Andersson 2025 (Environ Res)", "90-147", "faeces, spot",
         "faecal AND urinary ng/day in the same people",
         "PFOA, L-/br-PFOS"),
        ("Andersson 2025 (Environ Int)", "10", "faeces, spot",
         "treated/control ratios only, no clearance",
         "PFHxS, PFOS, PFOA"),
        ("Beesoon 2012", "7 (one family)", "stool",
         "qualitative: urine was the primary route, no clearance",
         "PFHxS, PFOS, PFOA"),
        ("Fujii 2015", "10", "BILE, not faeces",
         "faecal clearance = bile x (1 - R), R assumed",
         "C7-C14"),
        ("Harada 2007", "4 (gallstone surgery)", "BILE, not faeces",
         "bile concentration only",
         "PFOA, PFOS"),
    ]:
        w("| %s | %s | %s | %s | %s |" % row)
    w("\nTwo studies, and only two, put a number on a human faecal "
      "clearance: Abraham and Andersson. Olsen 2009 (PFBS) and "
      "Chang 2008 (PFBA) are sometimes read as a third and a fourth, "
      "but both state that faeces were analysed in rats and mice only, "
      "not in their human subjects.\n")
    w("\nNeither of the two measures both legs of the same compound. "
      "Abraham detected urine but not faeces for PFBA, PFBS and PFHpA, "
      "and faeces but not urine for PFOA and PFNA, so one side of every "
      "Abraham share is a residual. Andersson measured both legs as "
      "ng/day, but reaches only PFOA and PFOS. The two also disagree "
      "outright on PFOS: Andersson finds 80% of elimination is faecal, "
      "and Abraham detected no faecal PFOS at all.\n")

    # ---- 1. what the model currently assumes ---------------------------
    w("\n## 1. The five assumed shares\n")
    w("| compound | s_i in the model | basis |")
    w("|---|---|---|")
    for c in FIT:
        s = US.get(c, 1.0)
        # PFNA's 0.421 is Abraham's, NOT Andersson's: Andersson reaches
        # only PFOA and PFOS. Label by source, never by "is it 1".
        SRC = {"PFOA": "measured both legs (Andersson 2025, n=90)",
               "PFOS": "measured both legs (Andersson 2025, n=147)",
               "PFNA": "faecal leg only (Abraham 2024, n=1); "
                       "urine not quantifiable, so this is a residual"}
        basis = SRC.get(c, "ASSUMED, no faecal route")
        w(f"| {c} | {s:.3f} | {basis} |")
    w("\nT-hat is %.4f on these shares, so the fit says %.0f percent of the "
      "filtered load is reabsorbed. Every assumed s_i that is really "
      "below 1 moves T-hat down and makes that number larger."
      % (That, 100.0 * (1.0 - That)))

    # ---- 2. Fujii, the only measured biliary leg -----------------------
    w("\n## 2. Fujii 2015: the only human study that measures bile\n")
    w("\nBile was collected from five patients on biliary drainage and "
      "urine from ten healthy volunteers. Both clearances are measured. "
      "The faecal clearance is not: it is the biliary clearance times "
      "one minus an assumed enterohepatic reabsorption fraction R.\n")
    w("\n| compound | CL urine | CL bile | bile/urine | CL faecal* | "
      "share s = u/(u+f) |")
    w("|---|---|---|---|---|---|")
    for c, (u, b, f, tot) in FUJII.items():
        ratio = f"{b / u:.0f}x" if (u and b) else "-"
        s = f"{u / tot:.3f}" if (u and tot) else ("0.000" if b else "-")
        w(f"| {c} | {fmt(u)} | {fmt(b, 2)} | {ratio} | {fmt(f)} | {s} |")
    w("\n*derived, not measured. mL/day/kg at 50 kg body weight.")

    w("\n### Where R came from\n")
    cl_needed = LN2 * FUJII_VD / FUJII_THALF
    cl_u8 = FUJII[c_ := "PFOA"][0]
    cl_f8 = cl_needed - cl_u8
    r_back = 1 - cl_f8 / FUJII[c_][1]
    w("\nFujii fixed R by requiring that PFOA's total clearance reproduce "
      "Olsen's %.1f year half-life at a volume of %.0f mL/kg:\n"
      % (FUJII_THALF / 365.25, FUJII_VD))
    w("\n- clearance that half-life and volume demand: "
      "ln2 x %.0f / %.0f = %.3f mL/day/kg" % (FUJII_VD, FUJII_THALF,
                                              cl_needed))
    w("- measured urinary clearance: %.3f, so the gut must carry %.3f"
      % (cl_u8, cl_f8))
    w("- measured biliary clearance: %.2f, so R = 1 - %.3f/%.2f = %.3f"
      % (FUJII[c_][1], cl_f8, FUJII[c_][1], r_back))
    w("\nThat recovers the published 0.98. R is then applied unchanged to "
      "C7 through C14. So Fujii's PFOA share is not independent evidence "
      "about PFOA: it is Olsen's half-life, a volume borrowed from mice, "
      "and a measured urinary clearance, with the route split as the "
      "residual. The assumed constant in that study is R, and its whole "
      "justification is the half-life. This is the identifiability "
      "problem in its purest form, in a paper that does not name it.")

    w("\n### What survives without R\n")
    w("\nThe measured ratio does survive, and it is large. Bile carries "
      "%.0f to %.0f times what urine carries for C8 through C13, rising "
      "with chain length. Nothing in the model disputes that; the "
      "question the data cannot settle is how much of the bile comes "
      "back. At R = 0.98 the gut carries more than half of PFOA's "
      "elimination. At R = 0.998 it carries a tenth. No human "
      "measurement distinguishes the two."
      % (min(b / u for _, (u, b, f, t) in FUJII.items() if u and b),
         max(b / u for _, (u, b, f, t) in FUJII.items() if u and b)))

    # ---- 3. the three cohorts side by side -----------------------------
    w("\n## 3. Renal clearance in three cohorts, and the implied share\n")
    w("\nZhang and Gao measure renal clearance only. Dividing by the "
      "total clearance this report adopts gives a share, but that share "
      "carries the report's half-life and volume with it. Read the "
      "columns as a consistency check, not as a measurement.\n")
    w("\n| compound | our CL total | Zhang GM | s | Gao GM | s | "
      "Fujii urine | s | model s_i |")
    w("|---|---|---|---|---|---|---|---|---|")
    order = ["PFHxS", "PFOS", "PFHpA", "PFOA", "PFNA"]
    for c in order:
        ct = cl_tot(c) if c in FIT else None
        z = ZHANG.get(c)
        gg = GAO.get(c)
        fj = FUJII.get(c)
        if ct is None:
            continue
        zs = f"{z[1] / ct:.2f}" if z else "-"
        gs = f"{gg[0] / ct:.2f}" if gg else "-"
        fs = f"{fj[0] / ct:.2f}" if (fj and fj[0]) else "-"
        w("| %s | %.3f | %s | %s | %s | %s | %s | %s | %.3f |"
          % (c, ct,
             fmt(z[1]) if z else "-", zs,
             fmt(gg[0]) if gg else "-", gs,
             fmt(fj[0]) if fj else "-", fs,
             US.get(c, 1.0)))
    w("\nmL/day/kg throughout. Shares above 1 mean the cohort's renal "
      "clearance already exceeds the total this report adopts, which is "
      "a disagreement about the half-life, not about the route.")

    # ---- 4. the saturation read ----------------------------------------
    w("\n## 4. The three cohorts are ordered by serum level\n")
    w("| cohort | exposure | serum PFOS, ng/mL | CL renal PFOS, mL/day/kg |")
    w("|---|---|---|---|")
    w("| Gao 2015 | %s | %s | %.3f (GM) |"
      % (SERUM["Gao 2015"][0], SERUM["Gao 2015"][2], GAO["PFOS"][0]))
    w("| Andersson 2025 | %s | %s | both legs measured |"
      % (SERUM["Andersson 2025"][0], SERUM["Andersson 2025"][2]))
    w("| Zhang 2013 | %s | %s | %.3f (GM) |"
      % (SERUM["Zhang 2013"][0], SERUM["Zhang 2013"][2], ZHANG["PFOS"][1]))
    fold_cl = ZHANG["PFOS"][1] / GAO["PFOS"][0]
    w("\nThe occupational cohort, two orders of magnitude higher in "
      "serum, has a renal clearance %.1f times lower than the "
      "general-population cohort. That is the direction saturable "
      "secretion predicts, and the exposure contrast is far wider than "
      "the threefold span across Batzella's four quartiles that M5 was "
      "fitted to. It is also confounded by everything else that differs "
      "between a Chinese fluorochemical plant and a Canadian blood "
      "bank, including the analytical method and the urine-collection "
      "protocol, so it is a lead and not a result. Zhang's serum level "
      "is not quoted from their paper and is used here only to order "
      "the rows." % fold_cl)

    # ---- 5. how the share enters, and what any of them cost ----------
    w("\n## 5. The share enters through one scalar, and it hurts\n")
    w("\nThe model fits $\\hat T$ as the geometric mean of "
      "$T_i = CL_i s_i/(f_{u,i}\\,GFR)$ but predicts "
      "$\\ln 2\\,V_d/(f_u\\,GFR\\,\\hat T)$, with no $s$ in it, "
      "because a new compound's share is not known. Two consequences "
      "follow algebraically.\n")
    base = gmean([cl_tot(c) / (fu(c) * GFR) for c in FIT])
    gs = gmean([US.get(c, 1.0) for c in FIT])
    w("\nFirst, $\\hat T$ factorises exactly: it is the geometric mean "
      "of $CL_i/(f_{u,i}GFR)$ times the geometric mean of the shares. "
      "Here %.5f x %.4f = %.5f, which is $\\hat T$ to every digit. So "
      "the whole route-split literature reaches the model through one "
      "scalar, gmean(s) = %.3f."
      % (base, gs, base * gs, gs))
    w("\nSecond, because that scalar multiplies $\\hat T$ and nothing "
      "else, it cannot change which compounds the model gets right "
      "relative to each other. It can only slide every prediction the "
      "same way. A share set that lowers gmean(s) pushes $\\hat T$ "
      "below the cluster the predictions are compared against, and "
      "every fold error grows.\n")

    def score(shares):
        T2 = {c: cl_tot(c) * shares.get(c, 1.0) / (fu(c) * GFR)
              for c in FIT}
        Tt = gmean(T2.values())
        # as built: predict total clearance, compare against observed
        A = [math.exp(abs(math.log(cl_tot(c) / (fu(c) * GFR * Tt))))
             for c in FIT]
        # the internally consistent alternative: predict the renal leg
        # and compare against the observed renal leg
        B = [math.exp(abs(math.log(T2[c] / Tt))) for c in FIT]
        return (Tt, gmean([shares.get(c, 1.0) for c in FIT]),
                statistics.median(A), max(A),
                statistics.median(B), max(B))

    fuj = dict(US)
    for c in FIT:
        f = FUJII.get(c)
        if f and f[0] and f[3]:
            fuj[c] = f[0] / f[3]
    zh = dict(US)
    for c in FIT:
        if c in ZHANG:
            zh[c] = min(ZHANG[c][1] / cl_tot(c), 1.0)

    w("| share set | gmean(s) | T-hat | median | worst | median* | worst* |")
    w("|---|---|---|---|---|---|---|")
    for name, sh in (("no split at all (s=1)", {}),
                     ("adopted (Andersson, Abraham)", US),
                     ("adopted + Fujii where measured", fuj),
                     ("Zhang's renal clearances", zh)):
        t, gsx, ma, wa, mb, wb = score(sh)
        w("| %s | %.3f | %.4f | %.2fx | %.2fx | %.2fx | %.2fx |"
          % (name, gsx, t, ma, wa, mb, wb))
    w("\nUnstarred columns predict total clearance and compare against "
      "the observed total, which is what the report does. Starred "
      "columns predict the renal leg and compare against the observed "
      "renal leg, which is the internally consistent alternative. Both "
      "readings agree: every measured route split fits worse than "
      "assuming no split at all.")

    w("\n### Why a better measurement makes a worse fit\n")
    meas = [(c, US[c]) for c in FIT if c in US and US[c] != 1.0]
    xs = [math.log10(fu(c)) for c, _ in meas]
    ys = [math.log10(sv) for _, sv in meas]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    cov = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    var = sum((a - mx) ** 2 for a in xs)
    slope = cov / var
    r = cov / math.sqrt(var * sum((b - my) ** 2 for b in ys))
    w("\nThe three measured shares track the unbound fraction, and "
      "steeply: r = %.2f between log $s$ and log $f_u$, with a slope of "
      "%.1f. The model forms $CL\\,s/f_u$. If $s$ scaled as $f_u$ the "
      "two would cancel; at a slope near %.0f, multiplying $s$ in adds "
      "roughly two more copies of the binding signal rather than "
      "removing one, so $T_i$ spreads further apart instead of closing "
      "up. Three points cannot fix that slope, but the sign is not in "
      "doubt, and Fujii's seven-compound series carries the same trend "
      "against chain length." % (r, slope, slope))
    w("\nThat is the honest reading: the route split is not a nuisance "
      "the model has failed to correct for. It is a second measurement "
      "of the same chain-length dependence the binding term already "
      "carries, and the model is better off using one of them than "
      "both.")

    # ---- 5b. the within-compound isomer test ---------------------------
    w("\n## 5b. Gao's isomers: the one test with no chain-length "
      "confound\n")
    w("\nEverything above compares compounds, so binding and chain "
      "length move together and nothing separates them. Gao measured "
      "renal clearance separately for the linear and branched isomers "
      "of each compound. Those share a formula, a molecular weight, a "
      "head group and a cohort; only the branch position differs. "
      "Gao's own docking against human serum albumin found the linear "
      "isomer the stronger binder in every case.\n")
    w("\n| compound | linear CL | branched CL (range) | branched/linear |")
    w("|---|---|---|---|")
    for c, iso in GAO_ISOMER.items():
        lin = iso["n-"]
        br = [v for k, v in iso.items() if k != "n-"]
        w("| %s | %.2f | %.2f to %.2f | %.1f to %.1fx |"
          % (c, lin, min(br), max(br), min(br) / lin, max(br) / lin))
    _fast = sum(1 for iso in GAO_ISOMER.values()
                for k, v in iso.items() if k != "n-" and v > iso["n-"])
    _tot = sum(len(iso) - 1 for iso in GAO_ISOMER.values())
    _slow = [(c, k) for c, iso in GAO_ISOMER.items()
             for k, v in iso.items() if k != "n-" and v <= iso["n-"]]
    w("\nmL/day/kg, geometric means. %d of the %d branched isomers "
      "clear faster than their linear parent; the exception%s %s, at "
      "%.2f against %.2f, within the spread Gao report. So the isomer "
      "that binds albumin less tightly is, with one near-tie, the one "
      "the kidney clears faster. That is the model's mechanism tested "
      "inside a single compound, where chain length cannot be doing "
      "the work."
      % (_fast, _tot, "" if len(_slow) == 1 else "s",
         ", ".join(k + c for c, k in _slow),
         GAO_ISOMER[_slow[0][0]][_slow[0][1]],
         GAO_ISOMER[_slow[0][0]]["n-"]))
    w("\nIt is support, not a quantitative check. Gao report no "
      "isomer-resolved $f_u$ and no isomer-resolved half-life, so the "
      "chain cannot be closed: a docking score is a rank, not a "
      "binding constant, and without $t_{1/2}$ there is no $T_i$ to "
      "compare against $\\hat T$. Measuring $K$ and $t_{1/2}$ for "
      "linear and branched PFOS in the same people is the cleanest "
      "experiment this model has available, and nobody has done it.")

    w("\n## 6. What this does and does not settle\n")
    w("\n- The biliary leg is real and large. Fujii measured it.")
    w("- Nobody has measured the enterohepatic reabsorption fraction in "
      "a human. Fujii's 0.98 is back-calculated from a half-life, so a "
      "route split taken from that paper cannot then be used to explain "
      "a half-life without going in a circle.")
    w("- For the five compounds the model assumes s_i = 1, the only "
      "direct human evidence is Abraham's undetectable faecal "
      "concentrations for C4 to C7 and Fujii's bile below the detection "
      "limit for C7. Both are null results, not measurements of zero.")
    w("- PFHxS is the weakest assumption in the set. It is a C6 "
      "sulfonate, it binds about as tightly as PFOS, and Zhang's and "
      "Gao's renal clearances put its share well under 1. No human study "
      "has measured its faecal elimination except Andersson's "
      "cholestyramine arm, which perturbs the route rather than "
      "observing it.")

    # ---- 7. is the share noise, or is the model's structure wrong? ----
    w("\n## 7. Too few and too noisy, tested three ways\n")
    w("\nSection 5 showed every measured share set fits worse than no "
      "split at all. Two readings: the shares are right and the model "
      "fits $\\hat T$ with $s$ in but predicts with $s$ out, or the "
      "shares are too few and too uncertain to earn their place. Three "
      "tests, all pointing the same way.\n")

    # 7a. how well is any one share actually known?
    w("\n### 7a. A share is known to a factor of three\n")
    w("\nEvery independent estimate of the same compound's urinary "
      "share. Rows marked 'our CL' divide a measured renal clearance "
      "by the total this report adopts, so they inherit its half-life; "
      "they are shown because they bound the spread, not because they "
      "are independent of us.\n")
    est = {
        "PFOA": [("Andersson 2025, both legs", 0.634),
                 ("Fujii 2015, own total", FUJII["PFOA"][0] / FUJII["PFOA"][3]),
                 ("Zhang 2013 / our CL", ZHANG["PFOA"][1] / cl_tot("PFOA")),
                 ("Gao 2015 / our CL", GAO["PFOA"][0] / cl_tot("PFOA"))],
        "PFOS": [("Andersson 2025, both legs", 0.200),
                 ("Zhang 2013 / our CL", ZHANG["PFOS"][1] / cl_tot("PFOS")),
                 ("Gao 2015 / our CL", GAO["PFOS"][0] / cl_tot("PFOS"))],
        "PFNA": [("Abraham 2024, residual", 0.421),
                 ("Fujii 2015, own total", FUJII["PFNA"][0] / FUJII["PFNA"][3]),
                 ("Zhang 2013 / our CL", ZHANG["PFNA"][1] / cl_tot("PFNA"))],
        "PFHxS": [("the model's assumption", 1.0),
                  ("Zhang 2013 / our CL", ZHANG["PFHxS"][1] / cl_tot("PFHxS")),
                  ("Gao 2015 / our CL", GAO["PFHxS"][0] / cl_tot("PFHxS"))],
        "PFHpA": [("the model's assumption", 1.0),
                  ("Zhang 2013 / our CL", ZHANG["PFHpA"][1] / cl_tot("PFHpA")),
                  ("Fujii 2015 / our CL", FUJII["PFHpA"][0] / cl_tot("PFHpA"))],
    }
    w("| compound | estimates | range | spread |")
    w("|---|---|---|---|")
    spreads = []
    for c, rows in est.items():
        vs = [v for _, v in rows]
        spreads.append(max(vs) / min(vs))
        w("| %s | %s | %.2f to %.2f | %.1fx |"
          % (c, "; ".join("%.2f (%s)" % (v, k) for k, v in rows),
             min(vs), max(vs), max(vs) / min(vs)))
    _med0 = statistics.median(
        [math.exp(abs(math.log(cl_tot(c) / (fu(c) * GFR * That))))
         for c in FIT])
    w("\nNo compound's share is pinned to better than a factor of "
      "%.1f, and the worst runs to %.1f. The model's own median error "
      "is %.2f-fold. An input known to three-fold cannot be used to "
      "repair a %.2f-fold discrepancy: the correction is coarser than "
      "the thing it corrects. That is the whole argument, and it does "
      "not depend on any of the mechanism below."
      % (min(spreads), max(spreads), _med0, _med0))

    # 7b. the colinearity claim does not survive its own sample size
    w("\n### 7b. The colinearity in section 5 is not significant\n")
    meas = [(c, US[c]) for c in FIT if c in US and US[c] != 1.0]
    xs = [math.log10(fu(c)) for c, _ in meas]
    ys = [math.log10(sv) for _, sv in meas]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    cov = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    r = cov / math.sqrt(sum((a - mx) ** 2 for a in xs)
                        * sum((b - my) ** 2 for b in ys))
    nn = len(meas)
    tstat = r * math.sqrt((nn - 2) / (1 - r * r))
    pval = 1 - (2 / math.pi) * math.atan(tstat)      # two-tailed, 1 df
    w("\nSection 5 explained the degradation by a steep correlation "
      "between log $s$ and log $f_u$. At n = %d that correlation is "
      "r = %.2f, t = %.2f on 1 degree of freedom, two-tailed p = %.2f. "
      "It is not significant, and it should not be leaned on. The "
      "simpler reading in 7a needs no mechanism at all."
      % (nn, r, tstat, pval))

    # 7c. permutation test
    w("\n### 7c. Permuting the shares across compounds\n")
    vals = [v for _, v in meas]

    def renal_score(shares):
        T2 = {c: cl_tot(c) * shares.get(c, 1.0) / (fu(c) * GFR)
              for c in FIT}
        Tt = gmean(T2.values())
        B = [math.exp(abs(math.log(T2[c] / Tt))) for c in FIT]
        return statistics.median(B)

    perms = [renal_score(dict(zip(trio, vals)))
             for trio in itertools.permutations(FIT, len(vals))]
    real = renal_score(US)
    better = sum(1 for v in perms if v < real)
    w("\nIf the shares carried compound-specific signal, putting them "
      "on the right compounds should beat putting them on the wrong "
      "ones. Under the report's own total-clearance reading the "
      "question cannot even be asked: all %d assignments give an "
      "identical fit, because only gmean(s) enters. Under the "
      "renal-only reading the real assignment scores %.2f-fold against "
      "a permuted range of %.2f to %.2f, and %.0f percent of random "
      "assignments do better. The real one ranks %d of %d."
      % (len(perms), real, min(perms), max(perms),
         100 * better / len(perms), better + 1, len(perms)))
    w("\nRanking below chance is not evidence of an anti-signal; at "
      "the precision of 7a it is what a coin looks like.")

    # 7d. what dropping the split costs and buys
    w("\n### 7d. What dropping the split would do\n")
    from tdist import t_crit as _tc

    def headline(shares):
        """Leave-one-out, matching build_model_ladder.py exactly, so the
        numbers here are comparable with the paper's M1 row."""
        T2 = {c: cl_tot(c) * shares.get(c, 1.0) / (fu(c) * GFR)
              for c in FIT}
        Tt = gmean(T2.values())
        fo, res = {}, []
        for c in FIT:
            Tl = gmean([T2[d] for d in FIT if d != c])
            pred = LN2 * vd(c) / (fu(c) * GFR * Tl)
            fo[c] = max(pred / t_half(c), t_half(c) / pred)
            res.append(math.log10(pred / t_half(c)))
        sig = statistics.pstdev(res)
        k95 = 10 ** (_tc(len(FIT) - 1) * sig
                     * math.sqrt(1 + 1 / len(FIT)))
        v = "PFHpS"
        pv = LN2 * vd(v) / (fu(v) * GFR * Tt)
        return (Tt, sig, k95, statistics.median(sorted(fo.values())),
                max(fo.values()), max(pv / t_half(v), t_half(v) / pv), fo)

    w("| | T-hat | sigma | K95 | median | worst | held-out PFHpS |")
    w("|---|---|---|---|---|---|---|")
    for name, sh in (("as built, shares in the fit", US),
                     ("shares dropped, s = 1", {})):
        t, sg, k, md, wo, vv, _ = headline(sh)
        w("| %s | %.4f | %.4f | x/div %.2f | %.2fx | %.2fx | %.2fx |"
          % (name, t, sg, k, md, wo, vv))
    _fa, _fb = headline(US)[6], headline({})[6]
    w("\nLeave-one-out throughout, so these are directly comparable "
      "with the paper's M1 row. Every headline improves, and the one "
      "that matters most is the last: PFHpS is not in the fit at all, "
      "and dropping the split takes its error from %.2f to %.2f-fold. "
      "A change that helps a held-out compound is not curve-fitting."
      % (headline(US)[5], headline({})[5]))
    w("\nPer compound it is not uniform, and the losers should be on "
      "the record:\n")
    w("| compound | shares in | s = 1 | |")
    w("|---|---|---|---|")
    for c in FIT:
        arrow = "better" if _fb[c] < _fa[c] else "worse"
        w("| %s | %.2fx | %.2fx | %s |" % (c, _fa[c], _fb[c], arrow))
    w("\n%d of %d improve. PFHpA, the worst compound either way, comes "
      "down from %.2f to %.2f-fold; PFNA goes the other way, from %.2f "
      "to %.2f. The gain is real but it is not every compound, and it "
      "is smaller on the median (%.2f to %.2f) than the full-fit "
      "numbers in section 5 suggested."
      % (sum(1 for c in FIT if _fb[c] < _fa[c]), len(FIT),
         _fa["PFHpA"], _fb["PFHpA"], _fa["PFNA"], _fb["PFNA"],
         headline(US)[3], headline({})[3]))
    w("\nThe cost is interpretive, and it is a cost worth paying. With "
      "the shares in, $\\hat T$ = %.4f was read as %.0f percent "
      "tubular reabsorption. With them out, $\\hat T$ = %.4f says "
      "only that %.0f percent of the filtered load does not reach "
      "urine, and leaves it unresolved how much of that is "
      "reabsorption and how much is the gut. That is a weaker claim "
      "and a truer one: nothing in the human literature separates the "
      "two, and section 2 showed the one paper that appears to "
      "separate them got its split from a half-life."
      % (headline(US)[0], 100 * (1 - headline(US)[0]),
         headline({})[0], 100 * (1 - headline({})[0])))

    BUILD.mkdir(exist_ok=True)
    (BUILD / "ROUTE_INDEPENDENT.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
