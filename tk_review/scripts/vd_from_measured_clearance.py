"""Two ways to get a volume of distribution that nobody has tried here.

Of the three terms in t_half = ln2 * Vd / CL, this project measures one.
Half-lives are measured; volumes are a class default for 5 of 9
compounds; clearance is then ln2*Vd/t_half, which is not a measurement
of anything. The identity does not care which two you supply, so a
measured clearance and a measured half-life give a measured volume:

    Vd = CL * t_half / ln2

Two independent routes to a CL that needs no volume:

  A. RENAL CLEARANCE, where the renal route is the whole route.
     For C4 to C7 Abraham found urinary clearance quantifiable and
     faecal undetectable, so CL_total is approximately CL_renal and
     the identity closes on two measurements. Zhang 2013, Gao 2015 and
     Fujii 2015 supply the same quantity in larger cohorts.

  B. INTAKE OVER STEADY-STATE SERUM. CL = intake / C_ss needs neither
     a volume nor a half-life. New Jersey already does this for PFOS
     and does not adopt the result.

Writes build/VD_FROM_CL.md.

Run from tk_review/ :  python3 -I scripts/vd_from_measured_clearance.py
"""
import csv
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
BUILD = HERE.parent / "build"
DB = HERE.parent / "db"

# --- A. measured renal clearances, mL/day/kg --------------------------
# Abraham 2024: n=1, 67 y male, 82 kg. "measured" means urine was
# quantifiable; a bound_* basis means it was not and the figure is a
# bound on total, which is NOT a renal measurement and is excluded.
# Zhang 2013 Table 2 and Gao 2015 Table 2 are geometric means over
# paired serum and urine. Fujii 2015 Table 2 is a 24 h collection.
RENAL = {
    "PFBA":  [("Abraham 2024, n=1", 17.561)],
    "PFBS":  [("Abraham 2024, n=1", 1.1766)],
    "PFHpA": [("Abraham 2024, n=1", 0.4039),
              ("Zhang 2013, n=31", 0.39),
              ("Fujii 2015, n=10", 0.674)],
    "PFHxS": [("Zhang 2013, n=64", 0.018),
              ("Gao 2015, n=57", 0.05)],
    "PFOA":  [("Zhang 2013, n=66", 0.270),
              ("Gao 2015, n=61", 0.10)],
    "PFOS":  [("Zhang 2013, n=66", 0.024),
              ("Gao 2015, n=61", 0.01)],
    "PFNA":  [("Zhang 2013, n=50", 0.100)],
}
# Where the renal route is the whole route, so Vd = CL_renal*t/ln2 is
# legitimate. Abraham found faecal undetectable for C4-C7 and
# quantifiable from C8 up; for the C8+ rows the same arithmetic gives a
# LOWER BOUND on Vd, because CL_renal understates CL_total.
RENAL_IS_TOTAL = {"PFBA", "PFBS", "PFHpA", "PFHxS"}

# --- B. intake over steady-state serum --------------------------------
# CL = intake / C_ss. Needs no volume and no half-life.
# (label, intake ng/day/kg, serum ng/mL, source)
INTAKE = [
    ("PFOS", 160.0 / 70.0, 20.6,
     "Egeghy & Lorber 2011 total intake, NHANES 2000-2008 adult GM serum"
     " (the New Jersey row, adopted=no)"),
    ("PFOS", 105.0, 1386.0,
     "Gao 2015 occupational EDI and serum GM, same 36 workers"),
    ("PFOA", 57.5, 371.0,
     "Gao 2015 occupational EDI and serum GM, same 36 workers"),
    ("PFHxS", 32.5, 863.0,
     "Gao 2015 occupational EDI and serum GM, same 36 workers"),
]


def main():
    from build_si_tables import namespace
    g = namespace()
    LN2 = g["LN2"]
    vd, t_half = g["vd"], g["t_half"]
    VD = None
    try:
        import pandas as pd
        VD = pd.read_csv(HERE.parent.parent / "Data"
                         / "human_vd_adopted.csv").set_index("chemical")
    except Exception:
        pass

    def basis(c):
        if VD is None or c not in VD.index:
            return "?"
        return str(VD.loc[c, "provenance"]).split(".")[0]

    L = []
    w = L.append
    w("# A measured volume, from a measured clearance\n")
    w("\n$t_{1/2} = \\ln 2\\,V_d/CL$ does not care which two terms you "
      "supply. This project supplies the half-life and assumes the "
      "volume. Supply a clearance instead and the volume becomes a "
      "result: $V_d = CL\\,t_{1/2}/\\ln 2$.\n")

    # ---- A ------------------------------------------------------------
    w("\n## A. From renal clearance, where the renal route is the whole "
      "route\n")
    w("\nAbraham 2024 found urinary clearance quantifiable for C4 to C7 "
      "and faecal undetectable, so for those compounds $CL_{total} "
      "\\approx CL_{renal}$ and both terms are measured. For C8 and "
      "above the faecal route is real, so the same arithmetic gives a "
      "lower bound on $V_d$ rather than an estimate; those rows are "
      "marked.\n")
    w("\n| compound | source of $CL_{renal}$ | $CL$ mL/d/kg | $t_{1/2}$ d "
      "| $V_d$ implied | adopted $V_d$ | ratio |")
    w("|---|---|---|---|---|---|---|")
    summary = {}
    for c, rows in RENAL.items():
        try:
            th = t_half(c)
            adopted = vd(c)
        except Exception:
            continue
        got = []
        for src, cl in rows:
            v = cl * th / LN2
            got.append(v)
            tag = "" if c in RENAL_IS_TOTAL else " (lower bound)"
            w("| %s%s | %s | %.4g | %.0f | **%.0f** | %.0f | %.2f |"
              % (c, tag, src, cl, th, v, adopted, v / adopted))
        summary[c] = got
    w("\nmL/kg throughout. The adopted column is what the model uses "
      "today.")

    w("\n### What this says\n")
    short = [c for c in RENAL_IS_TOTAL if c in summary]
    for c in sorted(short, key=lambda x: vd(x)):
        vs = summary[c]
        w("- **%s** (adopted %.0f mL/kg, %s): measured clearance implies "
          "%s mL/kg%s."
          % (c, vd(c), basis(c),
             " to ".join("%.0f" % x for x in
                         (min(vs), max(vs)) if True) if len(vs) > 1
             else "%.0f" % vs[0],
             ", a %.1f-fold span across sources" % (max(vs) / min(vs))
             if len(vs) > 1 else ""))
    w("\nThese are not new measurements. They are the two measurements "
      "that already exist, combined through the identity instead of one "
      "measurement combined with a class default.")

    # ---- B ------------------------------------------------------------
    w("\n## B. From intake over steady-state serum\n")
    w("\n$CL = $ intake $/\\,C_{ss}$ uses neither a volume nor a "
      "half-life, so it is the only route here that is independent of "
      "both. It assumes steady state, which holds for a population at a "
      "stable exposure and fails after a step change.\n")
    w("\n| compound | intake ng/d/kg | serum ng/mL | $CL$ mL/d/kg | "
      "$V_d$ implied | adopted | ratio | source |")
    w("|---|---|---|---|---|---|---|---|")
    for c, intake, css, src in INTAKE:
        # (ng/day/kg) / (ng/mL) = mL/day/kg already; no scaling.
        cl = intake / css
        v = cl * t_half(c) / LN2
        w("| %s | %.3g | %.0f | %.4g | **%.0f** | %.0f | %.2f | %s |"
          % (c, intake, css, cl, v, vd(c), v / vd(c), src))
    w("\nThe New Jersey PFOS row is already in "
      "`db/all_agency_clearance.csv` with `adopted=no`.")

    # ---- C. do the independent routes agree? ---------------------------
    w("\n## C. Every independent route lands below the adopted volume\n")
    w("\nFor the four compounds with more than one independent "
      "estimate, against the adopted value:\n")
    # (compound, [(label, Vd mL/kg)])
    OTHER = {
        "PFOA": [("Abraham 2024, n=1 measured", 121),
                 ("Andersson 2025, two measured legs, n=36", 74)],
        "PFOS": [("Abraham 2024, n=1 measured", 152),
                 ("Andersson 2025, two measured legs, n=40", 93)],
        "PFHxS": [("Abraham 2024, n=1 measured", 125)],
        "PFNA": [("Abraham 2024, n=1 measured", 124)],
    }
    w("| compound | adopted (basis) | independent estimates, mL/kg | "
      "range vs adopted |")
    w("|---|---|---|---|")
    for c in ("PFOA", "PFOS", "PFHxS", "PFNA", "PFBA", "PFBS", "PFHpA"):
        est = []
        for lab, v in OTHER.get(c, []):
            est.append((lab, float(v)))
        for lab, cl in RENAL.get(c, []):
            tag = "" if c in RENAL_IS_TOTAL else ", lower bound"
            est.append(("renal " + lab.split(",")[0] + tag,
                        cl * t_half(c) / LN2))
        for cc, intake, css, src in INTAKE:
            if cc == c:
                est.append(("intake/C_ss " + src.split()[0],
                            (intake / css) * t_half(c) / LN2))
        if len(est) < 2:
            continue
        vs = [v for _, v in est]
        w("| %s | %.0f (%s) | %s | %.2f to %.2f |"
          % (c, vd(c), basis(c),
             "; ".join("%.0f %s" % (v, lab) for lab, v in est),
             min(vs) / vd(c), max(vs) / vd(c)))
    w("\nEvery independent estimate of every compound is **below** the "
      "value the model adopts, and for the four Chiu-fitted volumes the "
      "shortfall is systematic rather than scattered. That is a "
      "disagreement about the volume, not noise around it.")
    w("\nIt also points one way. A volume that is too high makes the "
      "derived clearance too high, which makes $T_i$ too high, which "
      "makes $\\hat T$ too high and the inferred reabsorption too "
      "small. The 89 percent reabsorption this analysis reports is "
      "therefore a floor if these estimates are right.")

    # ---- the catch -----------------------------------------------------
    w("\n## What would have to be true\n")
    w("\n- **A needs the renal route to be the whole route.** Abraham's "
      "undetectable faecal concentrations for C4 to C7 are a null "
      "result at a detection limit, not a measurement of zero. If a "
      "short chain has a faecal route at 20 percent, its $V_d$ here is "
      "20 percent low.")
    w("- **A needs the clearance and the half-life to come from "
      "comparable people.** Abraham is one 67-year-old man; Zhang is 86 "
      "Canadians; the half-lives are Ronneby and occupational cohorts. "
      "Mixing them is the same objection this project raises against "
      "mixing binding sources.")
    w("- **B needs steady state.** Gao's workers were sampled during "
      "active occupational exposure, which is closer to steady state "
      "than Ronneby after cessation, but their intake estimate carries "
      "the dust and air modelling with it.")
    w("- **Neither fixes PFPeS or PFHpS**, the two compounds on a bare "
      "class default, because neither has a measured clearance of any "
      "kind. Those two stay assumed whatever happens here.")

    BUILD.mkdir(exist_ok=True)
    (BUILD / "VD_FROM_CL.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
