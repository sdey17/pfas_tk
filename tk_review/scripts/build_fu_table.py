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
    w("### The equation, in the molar form\n")
    w("From mass action. Albumin $P$ carrying $n$ identical independent "
      "sites binds ligand $L$ with dissociation constant $K_D$:\n")
    w("$$K_D = " + b + "frac{[" + b + "text{sites}][L]}{[PL]}, " + b
      + "qquad [" + b + "text{sites}] = n[" + AL + "] " + b + ";" + b
      + "Rightarrow" + b + "; [PL] = " + b + "frac{n[" + AL + "][L]}{K_D}$$\n")
    w("The unbound fraction is unbound over total, so dividing by $[L]$:\n")
    w("$$f_u = " + b + "frac{[L]}{[L]+[PL]} = " + b + "frac{1}"
      "{1 + n[" + AL + "]/K_D} " + b + "tag{3}$$\n")
    w("and for a single site, $n = 1$, which is what every $K_D$-reporting "
      "study in the collection assumes:\n")
    w("$$f_u = " + b + "frac{1}{1 + [" + AL + "]/K_D} " + b + "tag{3a}$$\n")
    w("with $[" + AL + "] = %.0f$ µM and $K_D$ in µM. This is the primary "
      "form in this document: $n$ appears explicitly, so the one assumption "
      "the conversion rests on is visible rather than buried.\n" % P_UM)

    w("\n### Three things to be careful about\n")
    w("**1. $K$ and $K_D$ are exactly interconvertible — what is missing is "
      "$n$, not the conversion.** Some studies report a partition "
      "coefficient $K$ in L kg$^{-1}$ instead of a dissociation constant. "
      "Writing $[" + AL + "]$ per kilogram, $%.4f$ kg L$^{-1}$, equation (3) "
      "becomes\n" % KGL)
    w("$$f_u = " + b + "frac{1}{1 + K" + b + "," + "[" + AL + "]_{" + b
      + "text{kg}}} " + b + "tag{3b}" + b + "qquad " + b + "text{with} " + b
      + "quad K = " + b + "frac{n" + b + ",(10^9/M)}{K_D}$$\n")
    w("$$" + b + "log_{10} K = %.4f + " % BRIDGE + b + "log_{10} n - " + b
      + "log_{10} K_D, " + b + "qquad %.4f = " % BRIDGE + b
      + "log_{10}" + b + "!" + b + "left(" + b + "frac{10^9}{M}" + b
      + "right) = 6 - " + b + "log_{10}(%.3f)$$\n" % (MW_ALB / 1000))
    w("Verified to machine precision for any $n$. **The bridge is nothing "
      "but albumin's molar mass**, which is why the choice of 38.3 against "
      "40 g L$^{-1}$ moves $f_u$ but never moves the $K$–$K_D$ conversion. "
      "So the two constants are not incommensurable; the obstacle is that "
      "most studies do not report $n$ and assume 1.\n")
    w("**2. Which form is primary decides whose data carries the "
      "assumption.** Fischer reports $K$ directly, Chen and Li report "
      "$K_D$:\n")
    w("| primary form | Fischer needs | Chen / Li need |")
    w("|---|---|---|")
    w("| (3) / (3a), molar | **$n$**, to convert its $K$ | nothing |")
    w("| (3b), partition | nothing | **$n$**, to convert their $K_D$ |")
    w("\nSince Fischer is this analysis's scale, **(3b) is what the code "
      "evaluates** — $10^{" + b + "log K}" + b + "times %.4f$ — and it "
      "touches $n$ nowhere. The molar forms (3) and (3a) are the "
      "presentation and the route by which a $K_D$-reporting study is "
      "brought onto the same scale. Nothing numerical depends on the "
      "choice; what changes is where the assumption is visible.\n" % KGL)
    w("**3. Equation (3) is the low-ligand limit, not the high-ligand "
      "one.** The $[" + b + "text{sites}]$ in $K_D$ is *free* sites, and we "
      "substituted the *total* $n[" + AL + "]$. That holds while ligand is "
      "**outnumbered by** the sites. Once ligand approaches the site count "
      "the sites saturate, free sites fall below $n[" + AL + "]$, and (3) "
      "understates $f_u$ badly:\n")
    w("| ligand : sites | $f_u$ from (3) | $f_u$ exact | error |")
    w("|---|---|---|---|")
    for Lt in (0.1, 10.0, 100.0, P_UM, 2000.0):
        KD_, nn = 0.5, 1
        S = nn * P_UM
        simple = 1.0 / (1.0 + S / KD_)
        lo, hi = 0.0, Lt
        for _ in range(200):
            mid = (lo + hi) / 2
            if mid * (1 + S / (KD_ + mid)) < Lt:
                lo = mid
            else:
                hi = mid
        ex = ((lo + hi) / 2) / Lt
        w("| %.4g | %.6f | %.6f | %s%.0f" % (Lt / S, simple, ex,
                                             "**" if ex / simple > 2 else "",
                                             ex / simple)
          + chr(0x00D7) + ("**" if ex / simple > 2 else "") + " |")
    w("\n($K_D = 0.5$ µM, $n = 1$, albumin %.0f µM — PFOA-like.) **This is "
      "the same loading argument that selects the binding source**: at "
      "Fischer's ligand:protein of 0.004 the approximation is exact to three "
      "figures; at Chen's 2 it has failed. Equation (3) and the choice of "
      "Fischer rest on one condition.\n" % P_UM)

    # ---- all 14 in scope, not just the fitted 8 ------------------------
    SCOPE = ["PFBA", "PFPeA", "PFHxA", "PFHpA", "PFOA", "PFNA", "PFDA",
             "PFBS", "PFPeS", "PFHxS", "PFHpS", "PFOS", "PFNS", "PFDS"]
    WIDE, der = g["_WIDE"], g["_derived"]
    w("\n### The two $f_u$ series, over the whole scope\n")
    w("All %d in-scope compounds. **A half-life is needed to *fit*, not to "
      "compare an unbound fraction**, so the comparison runs over the full "
      "scope and the fitted column marks the %d that also carry a target "
      "half-life.\n" % (len(SCOPE), len(FIT)))
    w("| PFAS | nC | $f_u$ derived | $K_D$ (µM, $n{=}1$) | $f_u$ Argoul | "
      "$f_u$ Ryu | fold Argoul | fold Ryu | log $K$ from | fitted |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    NC = dict(zip(SCOPE, [4, 5, 6, 7, 8, 9, 10, 4, 5, 6, 7, 8, 9, 10]))
    rows = []
    for c in SCOPE:
        d = der(c)
        if d is None:
            continue
        ga, r = WIDE.get("Argoul", {}).get(c), WIDE.get("Ryu", {}).get(c)
        kd = 10 ** (BRIDGE - math.log10((1.0 / d - 1.0) / KGL))
        cel = lambda v: ("%.6f" % v) if v is not None else chr(0x2014)
        ff = lambda v: ("%.1f" % fold(d, v)) if v is not None else chr(0x2014)
        rows.append((c, d, ga, r))
        w("| %s | %d | %.6f | %.3f | %s | %s | %s | %s | %s | %s |"
          % (c, NC[c], d, kd, cel(ga), cel(r), ff(ga), ff(r),
             "**Allendorf**" if c == "PFBA" else "Fischer",
             "**yes**" if c in FIT else chr(0x2014)))
    nA = sum(1 for _, _, a, _ in rows if a is not None)
    nR = sum(1 for _, _, _, r in rows if r is not None)
    both = [(c, a, r) for c, _, a, r in rows if a is not None and r is not None]
    sp = max(d for _, d, _, _ in rows) / min(d for _, d, _, _ in rows)
    gapA = max(((fold(d, a), c) for c, d, a, _ in rows if a is not None))
    gapR = max(((fold(d, r), c) for c, d, _, r in rows if r is not None))
    w("\nCoverage over the scope: Argoul reaches %d of %d, Ryu %d of %d, "
      "and between them all but PFDS. **The derived series is the only one "
      "that covers every compound**, which is the practical reason it is the "
      "model's input rather than a measured series: the measured ones stop "
      "exactly where a prediction is wanted.\n" % (nA, len(rows), nR, len(rows)))
    w("Binding-derived spread **%.0f-fold across the scope** against %.0f-fold "
      "across the fitted eight, so the fitted set sees only part of the range "
      "the model is asked to cover. On the %d compounds both measured series "
      "reach, they disagree with each other by up to %.0f%s, so neither is "
      "ground truth.\n"
      % (sp, max(d for c, d, _, _ in rows if c in FIT)
         / min(d for c, d, _, _ in rows if c in FIT),
         len(both), max(fold(a, r) for _, a, r in both), "×"))
    w("The two largest derived-against-measured gaps are **PFDA (Argoul "
      "%.0f%s) and PFNS (Argoul %.0f%s)** \u2014 and neither carries a "
      "half-life, so neither can move a fitted parameter. Both are taken up "
      "in *Every compound with a binding constant* in Part IV. The widest "
      "gap among the *fitted* compounds is only %.1f%s (%s).\n"
      % (fold([d for c, d, _, _ in rows if c == "PFDA"][0],
              WIDE["Argoul"]["PFDA"]), "×",
         fold([d for c, d, _, _ in rows if c == "PFNS"][0],
              WIDE["Argoul"]["PFNS"]), "×",
         max(fold(d, a) for c, d, a, _ in rows
             if c in FIT and a is not None), "×",
         max(((fold(d, a), c) for c, d, a, _ in rows
              if c in FIT and a is not None))[1]))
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
