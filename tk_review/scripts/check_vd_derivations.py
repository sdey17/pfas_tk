"""Re-derive every number in the Vd matrix from its inputs.

The matrix carries two kinds of value: published ones, copied from a
paper, and derived ones, computed here as Vd = CL * t_half / ln2. This
file recomputes the derived ones from the clearances and half-lives
they rest on, so the matrix cannot drift away from its arithmetic, and
prints both pairings of half-life so the choice stays visible.

Run from tk_review/ :  python3 -I scripts/check_vd_derivations.py
"""
import csv
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

# (compound, clearance source, CL mL/day/kg). Renal clearances.
RENAL = [("PFBA", "Abraham 2024", 17.561),
         ("PFBS", "Abraham 2024", 1.1766),
         ("PFHpA", "Abraham 2024", 0.4039),
         ("PFHpA", "Zhang 2013", 0.39),
         ("PFHpA", "Fujii 2015", 0.674),
         ("PFHxS", "Zhang 2013", 0.018),
         ("PFHxS", "Gao 2015", 0.05)]
# (compound, source, intake ng/day/kg, steady-state serum ng/mL)
#
# BOTH INTAKE FIGURES WERE CHECKED AT SOURCE.
#
# Egeghy & Lorber 2011, J Expo Sci Environ Epidemiol 21:150-68,
# doi:10.1038/jes.2009.73. Abstract: "Total PFOS intakes (medians
# summed over all pathways) were estimated as: 160 and 2200 ng/day for
# adults ... under typical and contaminated scenarios". 160 is the
# typical-scenario adult value and IS a total, forward-modelled from
# exposure pathways, so it is independent of serum and of any volume.
# The same paper also back-calculates intake from NHANES serum with a
# one-compartment PK model (1.6-24.2 ng/kg-bw/day); that figure would
# be circular here and is NOT the one used. The 70 kg and the 20.6
# ng/mL serum are NJDEP's pairing, not Egeghy's.
#
# Gao et al. 2015, Environ Sci Technol 49:6953-62,
# doi:10.1021/acs.est.5b00778, p.6959: "The average daily intakes of
# SumPFOS, SumPFOA, and SumPFHxS for occupational workers via these
# four direct routes were 105, 57.5, and 32.5 ng d-1 kg-1". Units and
# values exact. But "these four direct routes" are indoor dust, TSP,
# diet and drinking water, so this is NOT a total intake: any other
# pathway makes it a lower bound, which makes CL and hence Vd a lower
# bound too. Serum geometric means 1386, 371, 863 ng/mL are from the
# same paper's abstract and Table 1.
#
# STEADY STATE IS VIOLATED IN BOTH, which is the method's one
# requirement. US PFOS serum fell steeply across NHANES 2000-2008
# after the 3M phase-out, and Gao's own Figure 2a shows worker SumPFOS
# rising 2008-2011 and falling 2011-2012. Under a decline, elimination
# exceeds intake and intake/C_ss understates CL and so understates Vd.
# These rows are a bound and an order of magnitude, not an estimate.
INTAKE = [("PFOS", "Egeghy & Lorber 2011", 160.0 / 70.0, 20.6),
          ("PFOS", "Gao 2015", 105.0, 1386.0),
          ("PFOA", "Gao 2015", 57.5, 371.0),
          ("PFHxS", "Gao 2015", 32.5, 863.0)]


def main():
    from build_si_tables import namespace
    g = namespace()
    LN2, t_half = g["LN2"], g["t_half"]
    own = {}
    for r in csv.DictReader(open(HERE.parent.parent / "Data"
                                 / "human_tk.csv")):
        if r["t_half_d"]:
            own[r["chemical"]] = float(r["t_half_d"])

    print("Vd = CL * t_half / ln2, mL/kg. 'own' is the clearance "
          "source's own half-life\nwhere the same paper reports one "
          "(Abraham only); 'adopted' is the model target.\n")
    hdr = "%-7s %-22s %10s %9s %9s" % ("cmpd", "CL source", "CL",
                                       "Vd adopted", "Vd own")
    print(hdr + "\n" + "-" * len(hdr))
    for c, src, cl in RENAL:
        va = cl * t_half(c) / LN2
        vo = cl * own[c] / LN2 if src.startswith("Abraham") else None
        print("%-7s %-22s %10.4f %9.0f %9s"
              % (c, src + " renal", cl, va,
                 "%.0f" % vo if vo else "-"))
    for c, src, ik, css in INTAKE:
        cl = ik / css
        va = cl * t_half(c) / LN2
        print("%-7s %-22s %10.5f %9.0f %9s"
              % (c, src + " intake", cl, va, "-"))
    print("\nThe matrix uses 'Vd own' for the Abraham rows and "
          "'Vd adopted' for the rest.")


if __name__ == "__main__":
    main()
