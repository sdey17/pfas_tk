"""What each of the thirteen models actually is, as an equation.

Writes build/MODEL_DEFS.md, spliced into the working report by
assemble_report.py. Added because the report named M0-M3 and QS1-QK4
throughout and scored them in every table without ever stating what any of
them is. The naming section said what the PREFIXES mean; it did not define
a single model.

The equations here are transcribed from the notebook cells that implement
them, and the scores are read out of the notebook's own SCORES namespace,
so the definitions and the numbers cannot disagree.

Run from tk_review/ :  python3 -I scripts/build_model_defs.py
"""
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT = HERE.parent / "build" / "MODEL_DEFS.md"
B = chr(92)


def main():
    from build_si_tables import namespace
    g = namespace()
    SCORES = g.get("SCORES", {})
    median, FIT = g["median"], g["FIT"]
    That = g["gmean"](g["tubular"](c, g["fu_binding"]) for c in FIT)

    L = []
    w = L.append
    w("# What each model is\n")
    w("Thirteen models and a null are scored throughout this report. This "
      "section states what every one of them *is*. All are scored the same "
      "way: leave-one-out over the eight fitted compounds, reporting the "
      "fold error $\\max(\\mathrm{pred}/\\mathrm{obs},\\ "
      "\\mathrm{obs}/\\mathrm{pred})$.\n")

    # ---- the mechanistic chain -------------------------------------------
    w("\n## The mechanistic family, M0–M3\n")
    w("All four are the same three-line chain. Only the treatment of $T$, "
      "and the source of $f_u$, change.\n")
    w("$$t_{1/2} = " + B + "frac{" + B + "ln 2 " + B + "cdot V_d}{CL}"
      + B + "tag{1}" + B + "qquad CL_R = f_u " + B + "cdot " + B
      + "mathrm{GFR} " + B + "cdot T " + B + "tag{2}" + B + "qquad "
      "f_u = " + B + "frac{1}{1 + n[" + B + "mathrm{Alb}]/K_D}" + B
      + "tag{3}$$\n")
    w("Combining them gives the form every mechanistic model evaluates:\n")
    w("$$t_{1/2} = " + B + "frac{" + B + "ln 2 " + B + "cdot V_d}"
      "{f_u " + B + "cdot " + B + "mathrm{GFR} " + B + "cdot T}"
      + B + "tag{4}$$\n")
    w("with GFR = 1997 mL/d/kg throughout. $T$ is the **tubular term**: the "
      "share of the filtered load that actually leaves in urine. $T < 1$ is "
      "net reabsorption, $T > 1$ net secretion. It is a *residual* — "
      "whatever equation (4) needs to reproduce the observation — and the "
      "four models differ in how much freedom it is given.\n")
    w("| model | what $T$ is | $f_u$ from | fitted parameters |")
    w("|---|---|---|---|")
    w("| **M0** | **$T = 1$**, fixed. Every filtered molecule is assumed to "
      "leave; no reabsorption at all | binding, eq (3) | **0** |")
    w("| **M1** | **$T = \\hat T$**, one number shared by all compounds, "
      "fitted as the geometric mean of the per-compound $T_i$ | binding, "
      "eq (3) | **1** |")
    w("| **M2** | $T = \\hat T$, exactly as M1 | **measured** $f_u$ "
      "(Argoul 2025) | **1** |")
    w("| **M3** | $T$ split into a reabsorbed fraction and a secretion "
      "term, $T = (1-FR)\\,(1+S)$, both fitted | binding, eq (3) | **2** |")
    w("\nThe per-compound tubular term, from which $\\hat T$ is formed, is\n")
    w("$$T_i = " + B + "frac{CL_i " + B + "cdot s_i}{f_{u,i} " + B
      + "cdot " + B + "mathrm{GFR}}, " + B + "qquad " + B + "hat T = "
      + B + "left(" + B + "prod_i T_i" + B + "right)^{1/n} = %.4f$$\n"
      % That)
    w("where $s_i$ is the urinary share of total clearance. **M0 is the "
      "only column that tests the chain as pure physics**, with nothing "
      "fitted; M1 is the model the paper leads with; M2 asks whether a "
      "measured unbound fraction does better than a derived one; M3 asks "
      "whether splitting the kidney term in two earns its second "
      "parameter.\n")

    # ---- the regressions --------------------------------------------------
    w("\n## The regression family, QS and QK\n")
    w("None of these contains any mechanism. Each is an ordinary "
      "least-squares fit on $\\log_{10} t_{1/2}$, refitted at every "
      "leave-one-out fold. They differ only in what goes on the right-hand "
      "side.\n")
    w("Writing $n_C$ for the number of perfluorinated carbons, $G$ for a "
      "head-group indicator (1 for a sulfonate, 0 for a carboxylate) and "
      "$\\log K$ for the measured albumin partition coefficient:\n")
    w("| model | equation | parameters | needs a measurement? |")
    w("|---|---|---|---|")
    for nm, eq, npar, need in (
        ("NULL", "$\\log_{10} t_{1/2} = a$ — one number for every compound",
         "0", "no"),
        ("**QS1**", "$\\log_{10} t_{1/2} = a + b\\,n_C$", "2", "**no**"),
        ("**QS2**", "$\\log_{10} t_{1/2} = a + b\\,n_C + c\\,G$", "3",
         "**no**"),
        ("**QS3**", "two steps: $\\log K = a + b\\,n_C$, then "
         "$\\log_{10} t_{1/2} = c + d\\,\\widehat{\\log K}$", "3", "**no**"),
        ("**QS4**", "two steps: $\\log K = a + b\\,n_C + c\\,G$, then "
         "$\\log_{10} t_{1/2} = d + e\\,\\widehat{\\log K}$", "4", "**no**"),
        ("**QK1**", "$\\log_{10} t_{1/2} = a + b\\,\\log K$", "2",
         "yes — $\\log K$"),
        ("**QK2**", "$\\log_{10} t_{1/2} = a + b\\,\\log K + c\\,G$", "3",
         "yes — $\\log K$"),
        ("**QK3**", "$\\log_{10} t_{1/2} = a + b\\,\\log K + c\\,n_C$", "3",
         "yes — $\\log K$"),
        ("**QK4**",
         "$\\log_{10} t_{1/2} = a + b\\,\\log K + c\\,n_C + d\\,G$", "4",
         "yes — $\\log K$")):
        w("| %s | %s | %s | %s |" % (nm, eq, npar, need))
    w("""
**That last column is the point of the QS/QK split.** A QS model runs on a
structure alone, so it can screen a PFAS nobody has measured. A QK model
needs a measured $\\log K$ for the compound in question, so it cannot. QS3
and QS4 are the bridge: they *predict* $\\log K$ from structure and then
use it, which is what a screening-level application of this work would
actually do.

The mechanistic models sit in between on this axis: M0, M1 and M3 need a
$\\log K$ **and** a volume of distribution, and M2 needs a measured $f_u$
and a volume.
""")

    # ---- the scoreboard ---------------------------------------------------
    if SCORES:
        w("\n## How they score\n")
        w("Median and worst-case leave-one-out fold error, lowest median "
          "first.\n")
        w("| model | parameters | median | worst |")
        w("|---|---|---|---|")
        NP = {"NULL": 0, "M0": 0, "M1": 1, "M2": 1, "M3": 2,
              "QS1": 2, "QS2": 3, "QS3": 3, "QS4": 4,
              "QK1": 2, "QK2": 3, "QK3": 3, "QK4": 4}
        rows = sorted(((median(sorted(v)), max(v), k)
                       for k, v in SCORES.items() if v),
                      key=lambda t: t[0])
        for md, wo, k in rows:
            em = "**" if k == "M1" else ""
            w("| %s%s%s | %s | %s%.1f×%s | %.1f× |"
              % (em, k, em, NP.get(k, "—"), em, md, em, wo))
        w("\n**The ordering is the argument.** The best model fits one "
          "parameter; nothing with two or more beats it. At $n = 8$, "
          "parameters cost more than they return.\n")

    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text("\n".join(L) + "\n")
    print("wrote %s (%d lines)" % (OUT.name, len(L)))


if __name__ == "__main__":
    main()
