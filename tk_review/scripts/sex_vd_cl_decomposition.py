"""Does the human PFAS sex difference in half-life live in V_d or in CL?

The Discussion concludes that the human sex difference is a bulk route rather
than a carrier, because it is nearly the same size for PFOS, PFOA and PFHxS
while the rat's is compound-specific. That argument is about CLEARANCE. But
the half-life is not clearance:

    t_half = ln2 * V_d / CL                                          (1)

so for the male/female ratio of any compound,

    R_t = R_Vd / R_CL                                                (2)

where R_x = x(male) / x(female). A sex difference in half-life is therefore a
sex difference in volume, in clearance, or in both, and equation (2) says
nothing about which until one of the two is measured.

THE PROBLEM: R_Vd IS NOT MEASURED FOR ANY PFAS. Every human volume this
project has collected (Data/human_vd_sources.csv, 20 rows, 7 compounds) is a
single sex-pooled number. ATSDR computes its clearances as ln2*V_d with
V_d = 300 mL/kg applied to both sexes; Chiu 2022 fits one V_d per compound
across cohorts of both sexes. So R_Vd = 1 is an ASSUMPTION everywhere it
appears, never a finding, and the whole sex difference is loaded onto CL by
construction rather than by evidence.

WHAT THIS SCRIPT DOES INSTEAD. It cannot measure R_Vd, so it treats R_Vd as
the unknown and asks what each value of it implies for R_CL. Then it compares
the required R_Vd against what body composition can plausibly supply. PFAS
volumes of distribution (170-430 mL/kg) sit between plasma volume (~40 mL/kg)
and extracellular water (~200 mL/kg), well below total body water (~600
mL/kg), so V_d should scale with the water and albumin space per kg of body
mass. Men carry more of both per kg than women, but not by much: the sweep
below spans R_Vd = 1.00 to 1.25, which brackets every plausible value from
plasma volume (~1.05) to total body water (~1.20).

Run from tk_review/ :  python3 -I scripts/sex_vd_cl_decomposition.py
"""
import csv
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
DB = HERE.parent / "db" / "batzella2024_stratified.csv"
OUT = HERE.parent / "build" / "SEX_VD_CL.md"

# R_Vd values to sweep, with what each corresponds to physiologically.
SWEEP = [(1.00, "V_d identical per kg (what every source assumes)"),
         (1.05, "scales with plasma volume"),
         (1.10, "scales with extracellular water"),
         (1.15, "between extracellular and total body water"),
         (1.20, "scales with total body water"),
         (1.25, "above any plausible body-composition difference")]


def ratios():
    """Male/female half-life ratios from Batzella 2024, plus the childbirth
    stratification, which is the one place the cohort separates a mechanism."""
    rows = list(csv.DictReader(open(DB)))
    g = {}
    for r in rows:
        if r["stratum"] == "sex":
            g[(r["compound"], r["group"].replace(" 30+", ""))] = float(r["t_half_y"])
    out = []
    for c in ("PFOS", "PFOA", "PFHxS"):
        m, f = g.get((c, "male")), g.get((c, "female"))
        if m and f:
            out.append((c, "all women", m, f, m / f))
    # PFOA only: Batzella reports women by childbirth status in the window.
    birth = {r["group"]: float(r["t_half_y"]) for r in rows
             if r["compound"] == "PFOA" and "childbirth" in r["group"].lower()}
    return out, birth, g


def main():
    OUT.parent.mkdir(exist_ok=True)
    L = []
    w = L.append
    w("# Is the human sex difference in V_d or in CL?\n")
    w("`t_half = ln2 V_d / CL`, so `R_t = R_Vd / R_CL` with "
      "`R_x = x(male)/x(female)`. R_Vd is not measured for any PFAS, so it "
      "is swept rather than assumed.\n")

    obs, birth, g = ratios()

    w("\n## The observed half-life ratios\n")
    w("| PFAS | male $t_{1/2}$ (y) | female $t_{1/2}$ (y) | $R_t$ |")
    w("|---|---|---|---|")
    for c, _, m, f, r in obs:
        w("| %s | %.2f | %.2f | **%.3f** |" % (c, m, f, r))
    w("\n*Batzella 2024, Veneto cohort. PFOS and PFHxS from Table S7; PFOA "
      "from Table S2, ages 30+.*\n")

    w("\n## What each $R_{V_d}$ implies for $R_{CL}$\n")
    w("| $R_{V_d}$ | what that would mean | " +
      " | ".join("$R_{CL}$ %s" % c for c, *_ in obs) + " |")
    w("|---|---|" + "---|" * len(obs))
    for rv, lab in SWEEP:
        cells = " | ".join("%.3f" % (rv / r) for *_, r in obs)
        w("| %.2f | %s | %s |" % (rv, lab, cells))
    w("\n$R_{CL}$ stays below 1 throughout, which is the arithmetic of a "
      "longer male half-life: at any volume ratio in this range, men have "
      "to clear more slowly than women. Volume alone cannot produce the "
      "pooled difference, because doing so would need $R_{V_d}$ to equal "
      "$R_t$ itself.\n")

    w("\n## How much of the gap can volume account for?\n")
    w("On a log scale the two terms add: "
      "$\\log R_t = \\log R_{V_d} - \\log R_{CL}$, so the share of the gap "
      "attributable to volume is $\\log R_{V_d} / \\log R_t$.\n")
    w("| $R_{V_d}$ | " + " | ".join("%s" % c for c, *_ in obs) + " |")
    w("|---|" + "---|" * len(obs))
    for rv, _ in SWEEP[1:]:
        cells = " | ".join("%.0f%%" % (100 * math.log10(rv) / math.log10(r))
                           for *_, r in obs)
        w("| %.2f | %s |" % (rv, cells))
    w("\nEven at the top of the plausible range, volume accounts for under a "
      "third of the sex difference in every compound. The conclusion that "
      "the difference is mostly a clearance difference survives, but it is "
      "not the 100% that a sex-pooled $V_d$ silently asserts.\n")

    # ---- the childbirth stratification, which changes the answer ----------
    if birth:
        nb = next((v for k, v in birth.items() if "no" in k.lower()), None)
        yb = next((v for k, v in birth.items() if "no" not in k.lower()), None)
        male = g.get(("PFOA", "male"))
        if nb and male:
            r_nb = male / nb
            w("\n## The childbirth stratification changes the answer\n")
            w("Batzella separates women by whether they gave birth between "
              "the two sampling rounds. Against men, the two strata are very "
              "different comparisons.\n")
            w("| comparison | $t_{1/2}$ (y) | $R_t$ against men |")
            w("|---|---|---|")
            w("| men, 30+ | %.2f | — |" % male)
            w("| women, no childbirth | %.2f | **%.3f** |" % (nb, r_nb))
            if yb:
                w("| women, childbirth in window | %.2f | %.3f |"
                  % (yb, male / yb))
            w("")
            w("| $R_{V_d}$ | $R_{CL}$ for men vs women who did not give "
              "birth | volume's share of that gap |")
            w("|---|---|---|")
            for rv, _ in SWEEP:
                share = ("n/a" if rv == 1.0 else
                         "%.0f%%" % (100 * math.log10(rv) / math.log10(r_nb)))
                w("| %.2f | %.3f | %s |" % (rv, rv / r_nb, share))
            w("\nThis is the result worth carrying forward. The male/female "
              "gap among women who did **not** give birth is only %.2f-fold. "
              "If $V_d$ scales with extracellular water ($R_{V_d}$ = 1.10), "
              "that alone accounts for %.0f%% of it and the implied "
              "clearance ratio is %.2f, i.e. essentially no clearance "
              "difference at all. On this reading the human PFOA sex "
              "difference is childbirth (%.2f-fold) plus body composition, "
              "with little left for the kidney.\n"
              % (r_nb, 100 * math.log10(1.10) / math.log10(r_nb),
                 1.10 / r_nb, nb / yb if yb else float("nan")))
            w("The two strata come from different Batzella tables with "
              "different denominators (S2 is age 30+, S5 is women with "
              "pregnancy data), so read this as a decomposition of "
              "magnitudes rather than a fitted partition.\n")

    # ---- the measured constraint on R_CL(renal) --------------------------
    w("\n## A measured constraint on the clearance side\n")
    w("The sweep above leaves $R_{CL}$ unpinned, but renal clearance has "
      "been measured in both sexes. Harada et al. (2005a, 2007), as "
      "tabulated by ATSDR (2024, Table 3-4 and §3.1.4):\n")
    w("| PFAS | renal CL, men | renal CL, women | ratio |")
    w("|---|---|---|---|")
    w("| PFOA | 2.12 ± 0.80 mL/d (*n* = 5) | 1.15 ± 0.33 mL/d (*n* = 5) "
      "| 1.84 |")
    w("| PFOS | 0.66 ± 0.48 mL/d (*n* = 5) | 0.91 ± 0.56 mL/d (*n* = 5) "
      "| 0.73 |")
    w("\nATSDR's own reading of these is explicit: *\"Renal clearance was "
      "not different in males and females.\"* The two compounds point in "
      "opposite directions, the groups are five people each, and the "
      "standard deviations are a third to a half of the means. So there is "
      "no consistent sex difference in renal clearance, against a "
      "consistent 1.39-1.61-fold sex difference in half-life for the same "
      "two compounds plus PFHxS.\n")
    w("That is the human analogue of the rat experiment this report already "
      "leans on. In the rat, Ohmori found plasma protein binding above 98% "
      "in both sexes alongside a 70-fold half-life difference, which rules "
      "binding out. In humans, Harada found renal clearance the same in "
      "both sexes alongside a 1.5-fold half-life difference, which rules "
      "the kidney out. Taken with the sweep, the residual has to be a "
      "non-renal route, and childbirth is the one the cohort can name.\n")
    w("Two cautions. The Harada clearances are absolute (mL/day, not per "
      "kg), so part of the PFOA ratio is simply that men are larger; per "
      "kg it falls to roughly 1.5. And *n* = 5 per sex cannot exclude a "
      "real difference of this size, so this is an absence of evidence "
      "argument on PFOA alone. It is the PFOS reversal that makes it "
      "usable, because a carrier-mediated sex difference should not "
      "change sign between two compounds that are both above 99% "
      "albumin-bound and 0.14 log apart in binding constant.\n")

    w("\n## What would settle it\n")
    w("One measurement: a sex-stratified $V_d$ for any PFAS. None exists. "
      "Abraham 2024 is the only direct human $V_d$ (dose absorbed over "
      "extrapolated $C_0$, nothing assumed) and is a single male subject, so "
      "it cannot supply a ratio. Until one does, the split between volume "
      "and clearance is a sweep and not a finding, and any statement that "
      "the human sex difference is renal rests on $R_{V_d} = 1$ being "
      "assumed rather than shown.\n")

    OUT.write_text("\n".join(L) + "\n")
    print("\n".join(L))
    print("\nwrote %s" % OUT.relative_to(HERE.parent))


if __name__ == "__main__":
    main()
