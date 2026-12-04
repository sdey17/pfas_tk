"""Which of Vd, CL and t-half can you actually MEASURE in a human?

Run:  python3 scripts/identifiability_demo.py

The one-compartment model has three quantities tied by one equation,
    t_half = ln2 * Vd / CL,
so two degrees of freedom. Whether you can pin a quantity down depends
entirely on WHICH OBSERVATIONS you have. This script simulates a person
whose true values we know, then asks what each kind of study recovers.
"""
import math

LN2 = math.log(2.0)

# ---- ground truth for one hypothetical person -----------------------------
TRUE_VD   = 300.0      # mL/kg
TRUE_CL   = 0.30       # mL/kg/day   (CL_renal; assume renal is the only route)
TRUE_K    = TRUE_CL / TRUE_VD
TRUE_THALF = LN2 / TRUE_K
DOSE      = 1000.0     # ng/kg absorbed -- known ONLY in a dosing study

def serum(t):
    """Serum concentration, ng/mL, at day t."""
    return (DOSE / TRUE_VD) * math.exp(-TRUE_K * t)

print("TRUE VALUES   Vd = %.0f mL/kg   CL = %.3f mL/kg/d   t_half = %.0f d\n"
      % (TRUE_VD, TRUE_CL, TRUE_THALF))

# ---- STUDY A: serial serum only, dose UNKNOWN (a cohort study) ------------
# This is Li 2018c, Xu 2020, Batzella 2024 -- you follow people's serum down.
t1, t2 = 100.0, 500.0
c1, c2 = serum(t1), serum(t2)
k_hat = -(math.log(c2) - math.log(c1)) / (t2 - t1)

print("STUDY A -- serial serum, dose unknown (an ordinary cohort study)")
print("  observed: C(%.0f d) = %.3f ng/mL, C(%.0f d) = %.3f ng/mL" % (t1, c1, t2, c2))
print("  recovers k = %.6f /d  ->  t_half = %.0f d   EXACT" % (k_hat, LN2 / k_hat))
print("  but k = CL/Vd is a RATIO. Every pair below fits the same data:")
for v in (100.0, 300.0, 900.0):
    print("      Vd = %3.0f  with  CL = %.3f   -> identical serum curve" % (v, k_hat * v))
print("  => t_half IDENTIFIED.  Vd and CL each UNIDENTIFIABLE.\n")

# ---- STUDY B: add paired urine, dose still UNKNOWN ------------------------
# This is Zhang 2013 -- 24 h urine plus a serum sample, no dose needed.
URINE_PER_DAY = TRUE_CL * serum(t1)        # ng/kg/day appearing in urine
cl_hat = URINE_PER_DAY / serum(t1)

print("STUDY B -- serial serum PLUS paired 24 h urine, dose still unknown")
print("  observed: %.4f ng/kg/d in urine against serum %.3f ng/mL"
      % (URINE_PER_DAY, serum(t1)))
print("  recovers CL = urine_rate / C_serum = %.3f mL/kg/d   EXACT" % cl_hat)
print("  and NOW Vd falls out of the other two:")
print("      Vd = CL * t_half / ln2 = %.0f mL/kg   EXACT" % (cl_hat * (LN2/k_hat) / LN2))
print("  => all three IDENTIFIED, and no dose was ever needed.\n")

# ---- STUDY C: known dose (Abraham's self-experiment) ----------------------
print("STUDY C -- known absorbed dose, back-extrapolate to C_0")
c0_hat = serum(0.0)
print("  Vd = Dose / C_0 = %.0f / %.3f = %.0f mL/kg   EXACT" % (DOSE, c0_hat, DOSE / c0_hat))
print("  => the only route to Vd that does NOT require urine. Needs a dose.\n")

# ---- what you CANNOT do ---------------------------------------------------
print("WHAT NO STUDY CAN DO")
print("  Serum decay alone, with no dose and no urine, can never give Vd.")
print("  Doubling Vd and doubling CL leaves every serum sample unchanged.")
print("  A 'measured' human Vd therefore always means one of:")
print("     (1) a known dose was administered   -> essentially never in humans")
print("     (2) urine was collected             -> gives CL, then Vd is derived")
print("     (3) intake was ASSUMED, and Vd was tuned until serum matched")
print("     (4) the value was taken from an animal")
print("  Items (3) and (4) are not measurements. They are calibrations.")
