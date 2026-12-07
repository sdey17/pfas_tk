"""Equation (3): its derivation from mass action, and the current f_u table.

Writes build/FU_TABLE.md, spliced into the working report's section
*The two unbound fractions* by assemble_report.py. The table is read out of
the notebook namespace so it cannot go stale.

Run from tk_review/ :  python3 -I scripts/build_fu_table.py
"""
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT = HERE.parent / "build" / "FU_TABLE.md"
MW_ALB, ALB_G_L = 66463.0, 38.3
AL = chr(92) + "mathrm{Alb}"          # \mathrm{Alb}
UM = chr(0x00B5) + "M"          # a literal micro sign


def main():
    from build_si_tables import namespace
    import pandas as pd
    g = namespace()
    FIT = g["FIT"]
    fub, fum, fur = g["fu_binding"], g["fu_measured"], g["fu_ryu"]
    fold = g["fold"]
    KGL = ALB_G_L / 1000.0
    BRIDGE = math.log10(1e9 / MW_ALB)
    P_UM = KGL * 1e9 / MW_ALB
    b = chr(92)                        # a single backslash

    L = []
    w = L.append
    w("# The two unbound fractions\n")
    w("### Where equation (3) comes from\n")
    w("Start from mass action, not from a partition coefficient. For albumin "
      "$P$ binding ligand $L$,\n")
    w("$$P + L " + b + "rightleftharpoons PL, " + b + "qquad "
      "K_D = " + b + "frac{[P][L]}{[PL]} " + b + ";" + b + "Rightarrow" + b
      + "; [PL] = " + b + "frac{[P][L]}{K_D}$$\n")
    w("The unbound fraction is unbound over total, so dividing through by "
      "$[L]$,\n")
    w("$$f_u = " + b + "frac{[L]}{[L] + [PL]} = " + b
      + "frac{[L]}{[L] + [P][L]/K_D} = " + b
      + "frac{1}{1 + [P]/K_D} " + b + "tag{3a}$$\n")
    w("That is the molar form, and it is the one most readers reconstruct "
      "first. Equation (3) is the **same equation in different units**. Both "
      "are $1/(1 + " + b + "text{bound}/" + b + "text{unbound})$; they "
      "differ only in how that ratio is written:\n")
    w("| form | bound/unbound | units of the constant |")
    w("|---|---|---|")
    w("| molar, site-based | $[P]/K_D$ | $K_D$ in " + UM + " |")
    w("| phase, partition | $K" + b + "," + "[" + AL + "]$ "
      "| $K$ in L kg" + chr(0x207B) + chr(0x00B9) + " |")
    w("\nSo (3) holds exactly when $K" + b + "," + "[" + AL + "] = "
      "[P]/K_D$. The key step is that $[" + AL + "]$ and $[P]$ are the "
      "*same albumin*, written per kilogram and per mole:\n")
    w("$$[" + AL + "] = %.1f" % ALB_G_L + b + " " + b + "text{g/L} = %.4f"
      % KGL + b + " " + b + "text{kg/L}, " + b + "qquad [P] = [" + AL + "] "
      + b + "cdot " + b + "frac{10^9}{M} = %.4f " % KGL + b + "times %.1f = "
      "%.1f" % (1e9 / MW_ALB, P_UM) + b + " " + UM + "$$\n")
    w("Substituting and cancelling the albumin concentration:\n")
    w("$$K" + b + "," + "[" + AL + "] = " + b + "frac{[P]}{K_D} = " + b
      + "frac{[" + AL + "]" + b + ",(10^9/M)}{K_D} " + b + ";" + b
      + "Longrightarrow" + b + "; K = " + b + "frac{10^9/M}{K_D}$$\n")
    w("$$" + b + "boxed{" + b + "; " + b + "log_{10} K = " + b
      + "log_{10}" + b + "!" + b + "left(" + b + "frac{10^9}{M}" + b
      + "right) - " + b + "log_{10} K_D = %.4f - " % BRIDGE + b
      + "log_{10} K_D" + b + ";}$$\n")
    w("**The albumin concentration cancels out of the bridge entirely — "
      "%.4f is nothing but the molar mass of albumin**, since $"
      % BRIDGE + b + "log_{10}(10^9/%.0f) = 6 - " % MW_ALB + b
      + "log_{10}(%.3f) = %.4f$. That is why the choice of 38.3 against "
      "40 g/L moves $f_u$ but never moves the conversion between $K$ and "
      "$K_D$.\n" % (MW_ALB / 1000, 6 - math.log10(MW_ALB / 1000)))
    w("With $n$ sites per albumin rather than one, $[PL] = n[P][L]/K_D$ and "
      "the bridge gains a term:\n")
    w("$$" + b + "log_{10} K = %.4f + " % BRIDGE + b + "log_{10} n - " + b
      + "log_{10} K_D$$\n")
    w("which is exactly the conversion the curated collection applies to "
      "every study reporting $K_D$ — and the reason the $n = 1$ assumption "
      "in those studies matters (see *Why Fischer, out of twenty "
      "studies*).\n")
    w("**One assumption is hidden in the step from mass action.** The $[P]$ "
      "in $K_D = [P][L]/[PL]$ is *free* protein, and we substituted *total* "
      "albumin. That is valid only when $[L] " + b + "ll [P]$ — low "
      "ligand:protein loading. In Fischer's assay the ratio is 0.004, so "
      "free albumin is 99.6% of total and the substitution is safe; at "
      "Chen's ratio of 2 it is not. **The loading argument that selects the "
      "binding source is also what licenses equation (3) in the first "
      "place.**\n")
    w("\n### The two $f_u$ series, as used\n")
    w("| PFAS | $f_u$ binding | $f_u$ Argoul (M2) | $f_u$ Ryu | fold Argoul "
      "| fold Ryu | log $K$ from |")
    w("|---|---|---|---|---|---|---|")
    for c in FIT:
        a = fub(c)
        ga, r = fum(c), fur(c)
        cel = lambda v: ("%.6f" % v) if pd.notna(v) else chr(0x2014)
        ff = lambda v: ("%.1f" % fold(a, v)) if pd.notna(v) else chr(0x2014)
        w("| %s | %.6f | %s | %s | %s | %s | %s |"
          % (c, a, cel(ga), cel(r), ff(ga), ff(r),
             "**Allendorf**" if c == "PFBA" else "Fischer"))
    sp = max(map(fub, FIT)) / min(map(fub, FIT))
    both = [c for c in FIT if pd.notna(fum(c)) and pd.notna(fur(c))]
    w("\nBinding-derived spread **%.0f-fold** across the fitted set. Neither "
      "measured series covers all eight — Argoul lacks PFBA, Ryu lacks "
      "PFHpS — and on the %d compounds both reach they disagree with each "
      "other by up to %.1f" % (sp, len(both),
                               max(fold(fum(c), fur(c)) for c in both))
      + chr(0x00D7) + ", so neither is ground truth.\n")
    w("**Equation (3) itself was never at fault.** In the three studies "
      "reporting a constant, an unbound fraction *and* an albumin "
      "concentration together, it closes to **1.17" + chr(0x00D7)
      + "** (Alesio 2022), **1.45" + chr(0x00D7) + "** (Allendorf 2019) and "
      "**1.22" + chr(0x00D7) + "** (Bischel 2011). Every failure traced to "
      "how constants were aggregated, not to the equation.\n")
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text("\n".join(L) + "\n")
    print("wrote %s (%d lines)" % (OUT.name, len(L)))


if __name__ == "__main__":
    main()
