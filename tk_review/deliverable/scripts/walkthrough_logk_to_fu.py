"""Step by step: albumin log K  ->  unbound fraction f_u.

Run from tk_review/ :     python3 -I scripts/walkthrough_logk_to_fu.py
Nothing here is imported by the model; it recomputes the first step of the
chain from the raw CSV so the arithmetic can be checked by hand.
"""
import math
import pathlib

import pandas as pd

DATA = pathlib.Path(__file__).resolve().parent.parent.parent / "Data"

# ---------------------------------------------------------------- constants
ALB_G_L = 38.3          # g albumin per L plasma
ALB_MW = 66463.0        # g/mol, human serum albumin
C_ALB_KG_L = ALB_G_L / 1000.0                 # 0.0383 kg/L   <- used with K
C_ALB_M = ALB_G_L / ALB_MW                    # 5.7626e-4 M
C_ALB_UM = C_ALB_M * 1e6                      # 576.26 uM     <- used with Kd
BRIDGE = 6.0 - math.log10(ALB_MW / 1000.0)    # 4.1774

FIT = ["PFBA", "PFBS", "PFHxS", "PFHpA", "PFHpS", "PFOA", "PFOS", "PFNA"]

line = lambda t: print("\n" + t + "\n" + "-" * len(t))

# ------------------------------------------------------------------ STEP 0
line("STEP 0.  What kind of number is log K?")
print("""Fischer's K is a PROTEIN-WATER PARTITION COEFFICIENT, not an
association constant and not a dissociation constant:

    K = (mol PFAS per kg albumin) / (mol PFAS per L water)   ->  units L/kg

That unit is the whole story. K is per KILOGRAM of albumin, so the
concentration it must be paired with is also per kilogram:

    [albumin] = %.4g kg/L        NOT %.1f uM, NOT %.4g M

Pairing an L/kg partition coefficient with a molar concentration is the
single most common way to get a wrong f_u. Step 5 shows what each wrong
pairing returns: 63-fold out for M, 15,000-fold for uM.""" % (
    C_ALB_KG_L, C_ALB_UM, C_ALB_M))

# ------------------------------------------------------------------ STEP 1
line("STEP 1.  Load the table the model actually reads")
c = pd.read_csv(DATA / "albumin_logk_loading.csv")
print("rows in file                      %4d" % len(c))
c = c[c["logK"].notna()]
print("after dropping rows with no logK  %4d" % len(c))
c = c[~c["route"].str.contains("quench", case=False, na=False)]
print("after dropping 'quench' routes    %4d   <- easy to miss" % len(c))


def series(study, species):
    """Mean logK per compound. The mean matters: some compounds appear twice."""
    sub = c[(c["study"] == study) & (c["species"] == species)]
    return sub.groupby("chemical")["logK"].mean().to_dict()


FISCHER_H = series("Fischer 2024", "human")
ALLENDORF = series("Allendorf 2019", "bovine")
print("\nFischer 2024 human  %d compounds" % len(FISCHER_H))
print("Allendorf 2019 bov. %d compounds" % len(ALLENDORF))

# ------------------------------------------------------------------ STEP 2
line("STEP 2.  PFBA is not in Fischer. Rescale Allendorf onto Fischer.")
both_all = sorted(set(ALLENDORF) & set(FISCHER_H))
print("Allendorf and Fischer share %d compounds:" % len(both_all))
for x in both_all:
    print("   %-8s Allendorf %5.2f  Fischer %5.2f  offset %+5.2f   %s"
          % (x, ALLENDORF[x], FISCHER_H[x], ALLENDORF[x] - FISCHER_H[x],
             "IN the fitted set" if x in FIT else "not fitted"))


def median_upper(v):
    """The model takes d[len(d)//2], i.e. the UPPER middle for even n.
    With n=6 that is the 4th of six, not the mean of the 3rd and 4th."""
    d = sorted(v)
    return d[len(d) // 2]


print("""
*** THIS IS WHERE MOST HAND CALCULATIONS DIVERGE ***
The model does NOT use all %d shared compounds. It restricts the offset to
compounds that are in the FITTED SET -- the eight with a half-life target --
because that is where the rescaled value will be used. Both subsets below.""" % len(both_all))

for label, subset in (("all shared compounds", both_all),
                      ("fitted set only  <- what the model uses",
                       [x for x in both_all if x in FIT])):
    offs = sorted(ALLENDORF[x] - FISCHER_H[x] for x in subset)
    m = median_upper(offs)
    spread = offs[-1] - offs[0]
    print("\n   %s   n=%d" % (label, len(offs)))
    print("      median %+.2f   range %+.2f to %+.2f   spread %.2f  -> %s"
          % (m, offs[0], offs[-1], spread,
             "CONSTANT, correctable" if spread < 0.6 else "a SLOPE, NOT correctable"))
    print("      PFBA  %.2f %+.2f = %.2f" % (ALLENDORF["PFBA"], -m,
                                             ALLENDORF["PFBA"] - m))

med = median_upper([ALLENDORF[x] - FISCHER_H[x] for x in both_all if x in FIT])
print("""
Two things to notice, and the second is a real limitation:
  1. the two subsets give -0.11 and -0.12, so PFBA lands at 2.32 or 2.33.
     The published value is 2.33. A 0.01 log difference is 2 percent in K.
  2. on ALL shared compounds the spread is 0.65, which FAILS the model's own
     0.6 threshold; on the fitted six it is 0.46, which passes. Allendorf is
     admissible because of where the offset is evaluated. That is defensible
     -- you calibrate where you use it -- but it is a judgement, not a fact,
     and it is worth knowing when checking this step.""")

LOGK = dict(FISCHER_H)
LOGK["PFBA"] = ALLENDORF["PFBA"] - med

# ------------------------------------------------------------------ STEP 3
line("STEP 3.  Two routes to f_u. They must agree.")
k = LOGK["PFOA"]
print("Worked example, PFOA, log K = %.2f\n" % k)
print("ROUTE A -- partition form, the one the model uses")
print("   K        = 10^%.2f                    = %12.1f  L/kg" % (k, 10 ** k))
print("   K*[Alb]  = %.1f * %.4f              = %12.1f  (dimensionless)"
      % (10 ** k, C_ALB_KG_L, 10 ** k * C_ALB_KG_L))
print("   f_u      = 1 / (1 + %.1f)           = %12.6f" % (
    10 ** k * C_ALB_KG_L, 1 / (1 + 10 ** k * C_ALB_KG_L)))
kd = 10 ** (BRIDGE - k)
print("\nROUTE B -- molar K_D form, every quantity in uM")
print("   log Kd   = %.4f - %.2f                = %12.4f" % (BRIDGE, k, BRIDGE - k))
print("   Kd       = 10^%.4f                    = %12.4f  uM" % (BRIDGE - k, kd))
print("   [Alb]    = %.1f g/L / %.0f g/mol       = %12.2f  uM"
      % (ALB_G_L, ALB_MW, C_ALB_UM))
print("   f_u      = 1 / (1 + %.2f/%.4f)      = %12.6f"
      % (C_ALB_UM, kd, 1 / (1 + C_ALB_UM / kd)))
print("\n   agree to %.1e" % abs(1 / (1 + 10 ** k * C_ALB_KG_L)
                                 - 1 / (1 + C_ALB_UM / kd)))

# ------------------------------------------------------------------ STEP 4
line("STEP 4.  All eight compounds")
print("%-8s %7s %10s %12s %14s" % ("PFAS", "log K", "Kd (uM)", "K*[Alb]", "f_u"))
for ch in FIT:
    lk = LOGK[ch]
    print("%-8s %7.2f %10.4f %12.2f %14.6f"
          % (ch, lk, 10 ** (BRIDGE - lk), 10 ** lk * C_ALB_KG_L,
             1 / (1 + 10 ** lk * C_ALB_KG_L)))

# ------------------------------------------------------------------ STEP 5
line("STEP 5.  The four ways to get it wrong, with what each returns")
print("Still using PFOA, log K = %.2f. Correct answer: %.6f\n"
      % (k, 1 / (1 + 10 ** k * C_ALB_KG_L)))
for label, val in (
        ("molar [Alb] with the partition K  (1/(1+10^K * 5.76e-4))",
         1 / (1 + 10 ** k * C_ALB_M)),
        ("uM [Alb] with the partition K     (1/(1+10^K * 576))",
         1 / (1 + 10 ** k * C_ALB_UM)),
        ("Kd in M against [Alb] in uM       (1/(1+576/4.98e-7))",
         1 / (1 + C_ALB_UM / (kd * 1e-6))),
        ("Fischer BOVINE instead of human", None),
        ("Allendorf PFBA NOT rescaled       (2.21 instead of 2.33)", None)):
    if val is not None:
        print("   %-56s %12.6f  (%.0fx off)"
              % (label, val, max(val, 1 / (1 + 10 ** k * C_ALB_KG_L))
                 / min(val, 1 / (1 + 10 ** k * C_ALB_KG_L))))
raw = ALLENDORF["PFBA"]
print("   %-56s %12.6f  (%.2fx off)"
      % ("Allendorf PFBA NOT rescaled (log K 2.21, not 2.33)",
         1 / (1 + 10 ** raw * C_ALB_KG_L),
         (1 / (1 + 10 ** raw * C_ALB_KG_L)) / (1 / (1 + 10 ** LOGK["PFBA"] * C_ALB_KG_L))))
print("\nNote the last one is only 1.3x -- a quiet error, not an obvious one.")
