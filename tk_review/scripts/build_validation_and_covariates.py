"""Four blocks that the four 2024-2026 papers made writable.

    HELD_OUT.md            PFHpS predicted out of sample, and it misses
    OAT4_COVARIATE.md      the transporter covariate, and why it fails
    COLESEVELAM.md         an added clearance route, as the lactation
                           scenario is, but measured in people
    EXPOSURE_DEPENDENCE.md the target itself depends on exposure level

Run from tk_review/ :  python3 -I scripts/build_validation_and_covariates.py
"""
import csv
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
BUILD = HERE.parent / "build"
DB = HERE.parent / "db"

# The three published PFHpS half-lives, from the weak-target note.
PFHPS_TARGETS = [("Xu 2020", 1.46, "152 d follow-up spans 0.29 of a "
                  "half-life; rejected as under-powered"),
                 ("Li 2022 Ronneby", 4.55, "ADOPTED; n=114, same cohort "
                  "and method as the PFOS and PFHxS targets"),
                 ("Nilsson 2022a", 7.40, "adequate follow-up, used in an "
                  "earlier version")]

# Louisse 2023 Table 1: OAT4 transporter efficiency, uL/min/mg protein.
LOUISSE = {"PFHpA": 75, "PFOA": 96, "PFNA": 147, "PFDA": 154,
           "PFHxS": 79, "PFOS": 46}
# Yang 2010 vs Louisse 2023 on OAT4 + PFOA.
YANG = (310.3, 37.4)       # Km uM, Vmax nmol/min/mg, pH 7.4
LOU_PFOA = (47.0, 4.5)

# Control-arm 12-week serum change, per cent (Andersson 2025 Fig. 5);
# the figure is not tabulated in the paper, so it stays here.
CONTROL_SER = {"PFHxS": -6, "PFOS": -2, "PFOA": 8}


def _coles():
    """Andersson 2025 (Environ Int 204:109794), read from db not retyped.

    Returns {compound: (half-life on treatment, lo, hi, faecal ratio,
    per cent serum change at 12 weeks)}. The dict used to be a literal
    here while the same numbers also shipped as a csv -- the duplication
    that db/argoul2026_reabsorption.csv had and that this file is now
    the last place carrying.
    """
    g = {}
    for r in csv.DictReader(open(DB / "andersson2025_intervention.csv")):
        c, e = r["compound"], r["endpoint"]
        d = g.setdefault(c, {})
        if e.startswith("half-life under"):
            d["hl"] = (float(r["value"]), float(r["ci_lo"]),
                       float(r["ci_hi"]) if r["ci_hi"] else None)
        elif e.startswith("fecal excretion ratio"):
            d["fe"] = float(r["value"])
        elif e.startswith("serum change"):
            d["ser"] = float(r["value"])
    return {c: (d["hl"][0], d["hl"][1], d["hl"][2], d["fe"], d["ser"])
            for c, d in g.items() if {"hl", "fe", "ser"} <= set(d)}


def _batz(stratum):
    return [(r["group"], float(r["t_half_y"]), r["ci_lo"], r["ci_hi"])
            for r in csv.DictReader(open(DB / "batzella2024_stratified.csv"))
            if r["stratum"] == stratum and r["t_half_y"]]


def _pearson(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    sy = math.sqrt(sum((y - my) ** 2 for y in ys))
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / (sx * sy)


def main():
    from build_si_tables import namespace
    g = namespace()
    FIT, VALIDATION = g["FIT"], g["VALIDATION"]
    LN2, GFR = g["LN2"], g["GFR_HUMAN"]
    t_half, fu_binding, vd = g["t_half"], g["fu_binding"], g["vd"]
    fold, median, LOGK = g["fold"], g["median"], g["LOGK"]
    fitted_T_model, That = g["fitted_T_model"], g["That"]
    COLES = _coles()
    BUILD.mkdir(exist_ok=True)

    # ---------------- 1. the held-out compound -------------------------
    c = VALIDATION[0]
    pred = fitted_T_model(c, fu_binding, FIT)
    obs = t_half(c)
    L = ["# The held-out compound\n",
         "%s is not in the fitted set. $\\hat T$ is estimated on the "
         "other %d compounds and %s is predicted having never been seen, "
         "which is the only genuine out-of-sample test this work "
         "contains.\n" % (c, len(FIT), c),
         "**It misses, by %.2f×.**\n" % fold(pred, obs),
         "| | half-life |", "|---|---|",
         "| predicted from $\\hat T = %.4f$ | %.0f d = **%.1f y** |"
         % (That, pred, pred / 365.25),
         "| observed (Li 2022 Ronneby) | %.0f d = **%.2f y** |"
         % (obs, obs / 365.25),
         "",
         "That is worse than any compound inside the fit, and reporting "
         "it is the point of holding one out. Two things are worth "
         "separating before reading it as a verdict on the model.\n",
         "**First, the target is the weakest in the set.** The published "
         "half-lives for %s span %.1f-fold:\n"
         % (c, max(t for _, t, _ in PFHPS_TARGETS)
            / min(t for _, t, _ in PFHPS_TARGETS)),
         "| study | $t_{1/2}$ (y) | fold error against it | note |",
         "|---|---|---|---|"]
    for nm, y, note in PFHPS_TARGETS:
        L.append("| %s | %.2f | %.2f× | %s |"
                 % (nm, y, fold(pred, y * 365.25), note))
    L += ["",
          "Against the longest published value the miss is %.2f×, "
          "against the shortest %.2f×. A compound whose literature "
          "disagrees this much cannot discriminate between a model that "
          "works and one that does not — which is exactly why it was the "
          "right one to give up from the fit, and exactly why its miss "
          "is weak evidence.\n"
          % (fold(pred, max(t for _, t, _ in PFHPS_TARGETS) * 365.25),
             fold(pred, min(t for _, t, _ in PFHPS_TARGETS) * 365.25)),
          "**Second, the error is in the binding constant, not the "
          "kidney.** The prediction is long because %s's $\\log K$ of "
          "%.2f is the highest in the set, giving $f_u = %s$, and the "
          "chain is inversely proportional to $f_u$. To land on the "
          "adopted target the model would need $\\log K = %.2f$, "
          "%.2f log units lower.\n"
          % (c, LOGK[c], _sci(fu_binding(c)),
             _needed_logk(g, c, obs), LOGK[c] - _needed_logk(g, c, obs)),
          "That value is itself the anomaly this analysis flags "
          "separately: Fischer's %s sits *above* its own PFOS, and a C7 "
          "sulfonate binding more tightly than a C8 is the wrong way "
          "round for every other pair in the series. The held-out test "
          "does not discover a new problem; it prices one already on "
          "the record, and puts the price at %.2f×.\n"
          % (c, fold(pred, obs)),
          "> **What to conclude.** The model's one out-of-sample "
          "prediction is wrong by %.2f×, against an in-fit median of "
          "%.2f×. Read honestly, that says the %.0f%% prediction "
          "interval quoted elsewhere is the right order of claim and "
          "the point estimate should not be trusted to better than a "
          "factor of a few — which is what the interval already says.\n"
          % (fold(pred, obs),
             median(sorted(fold(fitted_T_model(x, fu_binding, FIT),
                                t_half(x)) for x in FIT)), 95)]
    (BUILD / "HELD_OUT.md").write_text("\n".join(L) + "\n")

    # ---------------- 2. the OAT4 covariate ----------------------------
    cov = [x for x in FIT if x in LOUISSE]
    T = g["T"]
    lt = [math.log10(T[x]) for x in cov]
    le = [math.log10(LOUISSE[x]) for x in cov]
    nC = [g["HUM"].loc[x, "n_carbons"] for x in cov]
    eff_y = YANG[1] * 1e-9 / (YANG[0] * 1e-6) * 1e6
    eff_l = LOU_PFOA[1] * 1e-9 / (LOU_PFOA[0] * 1e-6) * 1e6
    M = ["# The transporter covariate, and why it cannot work yet\n",
         "OAT4 is the apical carrier that takes PFAS back out of the "
         "pre-urine. If anything should predict $T_i$ it is this, so it "
         "was tested properly rather than asserted.\n",
         "| | |", "|---|---|",
         "| compounds with OAT4 kinetics | %d of %d fitted |"
         % (len(cov), len(FIT)),
         "| transporter efficiency span | %.1f-fold |"
         % (max(LOUISSE[x] for x in cov) / min(LOUISSE[x] for x in cov)),
         "| $T_i$ span over the same compounds | %.1f-fold |"
         % (max(T[x] for x in cov) / min(T[x] for x in cov)),
         "| $r(\\log T_i, \\log V_{max}/K_m)$ | %+.3f |" % _pearson(lt, le),
         "| $r(\\log T_i$, chain length$)$ | %+.3f |" % _pearson(lt, nC),
         "",
         "**The descriptor is too flat for the target.** Efficiency "
         "moves %.1f-fold across compounds whose $T_i$ moves %.1f-fold, "
         "so even a perfect correlation could not reproduce the spread. "
         "The correlation is not close to perfect either: at %+.3f it is "
         "weaker than plain chain length (%+.3f) on the same five "
         "compounds, so the transporter measurement adds nothing over a "
         "number you can read off the formula.\n"
         % (max(LOUISSE[x] for x in cov) / min(LOUISSE[x] for x in cov),
            max(T[x] for x in cov) / min(T[x] for x in cov),
            _pearson(lt, le), _pearson(lt, nC)),
         "**Louisse reaches the same conclusion from his own data.** "
         "Comparing the published human half-lives against his OAT4 "
         "efficiencies, he writes that the comparison \"indicated that "
         "no direct correlation between these two parameters exists\". "
         "This is not our finding contradicting the source; it is the "
         "source's finding, reproduced.\n",
         "### The inputs disagree between laboratories, but less than "
         "they appear to\n",
         "Two groups measured OAT4 with PFOA and disagree sharply on "
         "the constants:\n",
         "| | $K_m$ (µM) | $V_{max}$ (nmol/min/mg) | $V_{max}/K_m$ "
         "(µL/min/mg) |", "|---|---|---|---|",
         "| Yang 2010, pH 7.4 | %.1f | %.1f | %.0f |"
         % (YANG[0], YANG[1], eff_y),
         "| Louisse 2023 | %.1f | %.1f | %.0f |"
         % (LOU_PFOA[0], LOU_PFOA[1], eff_l),
         "| ratio | %.1f× | %.1f× | **%.2f×** |"
         % (YANG[0] / LOU_PFOA[0], YANG[1] / LOU_PFOA[1], eff_y / eff_l),
         "",
         "$K_m$ differs %.1f-fold and $V_{max}$ %.1f-fold, but the two "
         "errors cancel and the efficiencies agree to %.2f-fold. That "
         "matters because **efficiency is the only parameter that acts "
         "in vivo**: serum PFOA at 10 ng/mL is %.4f µM against a $K_m$ "
         "of %.0f–%.0f µM, so $[S]/K_m \\approx 10^{-4}$ and transport "
         "is first-order throughout. $v = (V_{max}/K_m)[S]$ to within a "
         "tenth of a per cent, and $K_m$ alone carries no information.\n"
         % (YANG[0] / LOU_PFOA[0], YANG[1] / LOU_PFOA[1], eff_y / eff_l,
            10.0 / 414.07, LOU_PFOA[0], YANG[0]),
         "So the covariate fails on dynamic range and coverage, not on "
         "measurement quality. The three fitted compounds with no OAT4 "
         "kinetics at all are %s, and they are the short chains, where "
         "$T_i$ is highest — %s carries the second-largest $T_i$ in the "
         "set. A carrier dataset that stops before the compounds the "
         "carrier is least likely to handle cannot settle whether the "
         "carrier sets $T$.\n"
         % (", ".join(sorted(set(FIT) - set(cov),
                             key=lambda x: -T[x])),
            max(set(FIT) - set(cov), key=lambda x: T[x]))]
    (BUILD / "OAT4_COVARIATE.md").write_text("\n".join(M) + "\n")

    # ---------------- 3. colesevelam ----------------------------------
    C = ["# An added clearance route, measured: bile-acid sequestrant\n",
         "Adding a route to the chain and asking what happens to the "
         "half-life is an ordinary scenario calculation — it is how "
         "lactational transfer is usually handled. Andersson 2025 ran "
         "that experiment in people instead of calculating it: "
         "colesevelam binds bile acids in the gut and blocks the "
         "reabsorption of what the liver excretes, which adds a "
         "clearance route and nothing else.\n",
         "| | $t_{1/2}$ on treatment (y) | faecal excretion | serum at "
         "12 weeks |", "|---|---|---|---|"]
    for k in ("PFOS", "PFHxS", "PFOA"):
        hl, lo, hi, fe, ser = COLES[k]
        ci = "%.2f–%.2f" % (lo, hi) if hi else "%.2f–n.e." % lo
        C.append("| %s | %.2f (%s) | %.1f× | %+d%% |" % (k, hl, ci, fe, ser))
    C += ["",
          "*Ratios against the control arm of the same crossover; $n$ = "
          "12, of whom 10 completed each arm.*\n",
          "**PFOS responds most.** Its half-life falls from the roughly "
          "%.1f y this report adopts to **%.2f y**, about %.0f-fold, and "
          "its serum fell %d%% in twelve weeks against %d%% in controls. "
          "PFOA barely moves.\n"
          % (t_half("PFOS") / 365.25, COLES["PFOS"][0],
             (t_half("PFOS") / 365.25) / COLES["PFOS"][0],
             abs(COLES["PFOS"][4]), abs(CONTROL_SER["PFOS"])),
          "That ordering is the point, and it matches the route split "
          "independently: PFOS is the compound this report now carries "
          "as %.0f%% faecal, and it is the compound a gut-directed drug "
          "moves most. A treatment that acts only in the lumen could not "
          "shorten a half-life that was set in the kidney.\n"
          % (100 * (1 - g["URINARY_SHARE"].get("PFOS", 1.0))),
          "**What it does and does not license.** It is a direct human "
          "demonstration that the enterohepatic route is large and "
          "interruptible for PFOS, which supports the bounded hypothesis "
          "about $T$ rather than the tubular reading. It is not a "
          "treatment recommendation: $n$ = 12, the drug has its own "
          "effects, and nothing here speaks to benefit or harm.\n"]
    (BUILD / "COLESEVELAM.md").write_text("\n".join(C) + "\n")

    # ---------------- 4. exposure dependence ---------------------------
    q = _batz("exposure_quartile")
    E = ["# The target itself depends on the exposure level\n",
         "Every half-life in the fitted set is a single number standing "
         "for a cohort. Batzella 2024 shows that number moves with the "
         "cohort's burden: PFOA half-life rises monotonically across "
         "quartiles of baseline serum in the same %s-person study.\n"
         % "5,769",
         "| baseline PFOA (ng/mL) | $t_{1/2}$ (y) |", "|---|---|"]
    for nm, y, lo, hi in q:
        E.append("| %s | %.2f (%s, %s) |" % (nm, y, lo, hi))
    E += ["",
          "That is a **%.2f-fold** span, within one cohort, one "
          "laboratory and one analysis.\n"
          % (max(y for _, y, _, _ in q) / min(y for _, y, _, _ in q)),
          "Two readings, and the report cannot choose between them on "
          "this evidence. Saturable reabsorption would do it: at higher "
          "burden a greater share of the filtered load escapes the "
          "carrier, which should *shorten* the half-life, so the "
          "observed direction is the wrong way round for simple "
          "saturation and would need the carrier to be on the secretory "
          "side instead. Regression to the mean and differential "
          "exposure cessation would also do it, and are not "
          "distinguishable here.\n",
          "**What it costs this work.** The adopted targets are pooled "
          "across cohorts at different exposure levels, so a %.2f-fold "
          "exposure effect is folded into them silently. It is smaller "
          "than the model's own %.1f-fold prediction interval, so it "
          "does not change any conclusion — but it is a floor on how "
          "well any model of this kind can do, and it is a reason the "
          "fold errors should not be read to two significant figures.\n"
          % (max(y for _, y, _, _ in q) / min(y for _, y, _, _ in q),
             10 ** (1.96 * __import__("statistics").pstdev(
                 [math.log10(fitted_T_model(x, fu_binding, FIT) / t_half(x))
                  for x in FIT])))]
    (BUILD / "EXPOSURE_DEPENDENCE.md").write_text("\n".join(E) + "\n")

    for f in ("HELD_OUT.md", "OAT4_COVARIATE.md", "COLESEVELAM.md",
              "EXPOSURE_DEPENDENCE.md"):
        print("wrote build/%s" % f)


def _sci(x):
    """LaTeX scientific notation, so 8.45e-05 does not reach the page."""
    e = math.floor(math.log10(abs(x)))
    return "%.2f \\times 10^{%d}" % (x / 10 ** e, e)


def _needed_logk(g, c, target_d):
    """log K that would make the chain land on the observed half-life."""
    LN2, GFR = g["LN2"], g["GFR_HUMAN"]
    vd, That = g["vd"], g["That"]
    C_ALB = g["C_ALB_KG_L"]
    fu_needed = LN2 * vd(c) / (target_d * GFR * That)
    return math.log10((1.0 / fu_needed - 1.0) / C_ALB)


if __name__ == "__main__":
    main()
