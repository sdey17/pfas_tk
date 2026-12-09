"""What the fitted term is made of: reabsorption, the route budget, lactation.

Generates the four mechanism checks that ask what physiology sits inside
$\\hat T$, from the namespace rather than from transcription. This section
used to be hand-typed into the report from the notebook's printed output,
and it drifted: it carried $\\hat T = 0.1589$ after the fitted set grew to
nine compounds, and it carried a PFBA milk:plasma ratio that is no longer
admitted. Nothing here is typed.

The four checks, in the order they constrain the parameter:

  1. Reabsorbed fraction straight from measured renal clearance. Nothing
     fitted, so it is a check on the fit rather than part of it.
  2. Does the measured route budget close against observed clearance?
  3. Lactation as a route that is absent from every target cohort.
  4. Can maternal transfer supply an independent f_u? It cannot, and the
     negative result is the useful part.

Writes build/MECHANISM_ROUTES.md, spliced into the working report.
Run from tk_review/ :  python3 -I scripts/build_mechanism_routes.py
"""
import collections
import csv
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT = HERE.parent / "build" / "MECHANISM_ROUTES.md"
COEF = HERE.parent / "db" / "materno_fetal_coefficients.csv"
RCL = HERE.parent.parent / "Data" / "human_renal_cl.csv"

V_MILK_L_D = 0.8
BW_KG = 70.0

# Biliary route, as the notebook builds it: bile flux x bile:serum ratio x
# the fraction not reabsorbed from the gut. n = 4 patients (Harada 2007b).
BILE_FLUX_ML_KG_D = 5.0
GUT_REABSORBED = 0.90
BILE_SERUM = {"PFOA": 0.23, "PFOS": 0.60}


def gm(v):
    v = list(v)
    return math.exp(sum(math.log(x) for x in v) / len(v))


def pearson(a, b):
    ma, mb = sum(a) / len(a), sum(b) / len(b)
    sa = math.sqrt(sum((x - ma) ** 2 for x in a))
    sb = math.sqrt(sum((y - mb) ** 2 for y in b))
    return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / (sa * sb)


def load_ratios():
    """Admitted human R_CM and R_BM, the refused rows, and chain lengths.

    Chain length comes from this file's own n_total_carbons column rather
    than from the human TK table, which does not cover PFPeA or PFHxA --
    both of which have a cord:maternal ratio.
    """
    cm, bm, refused, nc = (collections.defaultdict(list),
                           collections.defaultdict(list), [], {})
    for r in csv.DictReader(open(COEF)):
        if not r["value"]:
            continue
        if r["admitted"] != "yes":
            if (r["species"] == "human"
                    and not r["chemical"].startswith("range")):
                refused.append((r["coefficient"], r["chemical"],
                                float(r["value"]), r["source"],
                                r["not_admitted_short"]))
            continue
        nc[r["chemical"]] = float(r["n_total_carbons"])
        (cm if r["coefficient"] == "R_CM" else bm)[r["chemical"]].append(
            (float(r["value"]), r["source"]))
    return dict(cm), dict(bm), refused, nc


def main():
    from build_si_tables import namespace
    g = namespace()
    FIT, LOGK, HUM = g["FIT"], g["LOGK"], g["HUM"]
    fu_binding, vd, t_half = g["fu_binding"], g["vd"], g["t_half"]
    tubular, gmean = g["tubular"], g["gmean"]
    GFR, LN2 = g["GFR_HUMAN"], g["LN2"]

    CM, BM, REFUSED, NC = load_ratios()
    CMg = {c: gm(x[0] for x in v) for c, v in CM.items()}
    BMg = {c: gm(x[0] for x in v) for c, v in BM.items()}
    That = gmean(tubular(c, fu_binding) for c in FIT)
    CL_MILK = V_MILK_L_D * 1000.0 / BW_KG

    MEAS = {r["chemical"]: (float(r["cl_renal_mL_kg_day"]), r["study"])
            for r in csv.DictReader(open(RCL))}

    L = []
    w = L.append
    w("# What the fitted term is made of\n")
    w("$\\hat T$ lumps tubular reabsorption with enterohepatic recycling "
      "and is *fitted*, not measured. Four handles on it are available "
      "that do not go through the fit, and they constrain it in an "
      "informative direction.\n")

    # ---- 1. reabsorbed fraction, nothing fitted --------------------------
    w("## 1. Reabsorption computed directly — nothing fitted\n")
    w("$$FR = 1 - \\frac{CL_{\\mathrm{renal}}(\\text{measured})}"
      "{f_u \\cdot \\mathrm{GFR}}\\tag{7}$$\n")
    w("| PFAS | $f_u$ | filtered load | $CL_{renal}$ measured | **$FR$** | "
      "source of $CL_{renal}$ |")
    w("|---|---|---|---|---|---|")
    frs = {}
    for c in sorted(MEAS):
        if c not in FIT:
            continue
        clm, src = MEAS[c]
        filt = fu_binding(c) * GFR
        frs[c] = 1 - clm / filt
        w("| %s | %.6f | %.3f | %.3f | **%.1f%%** | %s |"
          % (c, fu_binding(c), filt, clm, 100 * frs[c], src))
    w("")
    w("**Fitted $\\hat T = %.4f$ implies %.1f%% reabsorbed. Measured renal "
      "clearance says %.0f–%.0f%%.** The fit *understates* reabsorption, "
      "and the reason is structural rather than a discrepancy to split: "
      "$T_i$ was built from **total** clearance with the urinary share set "
      "to 1 for every compound lacking route data. The biliary data below "
      "shows that is badly wrong for the long chains, so $T_i$ credited "
      "the tubule with clearance that had left through the gut.\n"
      % (That, 100 * (1 - That), 100 * min(frs.values()),
         100 * max(frs.values())))

    # ---- 2. does the budget close? ---------------------------------------
    w("## 2. The clearance budget does not close\n")
    w("| PFAS | $CL_{renal}$ | $CL_{faecal}$ | sum | $CL$ observed | "
      "sum / obs |")
    w("|---|---|---|---|---|---|")
    closure = {}
    for c in sorted(BILE_SERUM):
        clr = MEAS[c][0]
        clf = (1 - GUT_REABSORBED) * BILE_SERUM[c] * BILE_FLUX_ML_KG_D
        obs = LN2 * vd(c) / t_half(c)
        closure[c] = (clr + clf) / obs
        w("| %s | %.3f | %.3f | %.3f | %.3f | **%.2f×** |"
          % (c, clr, clf, clr + clf, obs, closure[c]))
    w("")
    lo = min(closure, key=closure.get)
    hi = max(closure, key=closure.get)
    w("%s's measured routes explain %.0f%% of its observed clearance; "
      "%s's *over*-explain by %.1f×. **The gap runs in opposite "
      "directions**, so it is not one missing route — it is the "
      "uncertainty in the inputs themselves (bile $n=4$, renal a "
      "geometric mean over six studies, $V_d$ from a different population "
      "again).\n"
      % (lo, 100 * closure[lo], hi, closure[hi]))

    # ---- 3. lactation ----------------------------------------------------
    w("## 3. Lactation as a route\n")
    w("$CL_{\\mathrm{lactation}} = $ milk volume $\\times R_{BM}$. At "
      "%.1f L/d and %.0f kg that is %.1f mL/kg·d of milk.\n"
      % (V_MILK_L_D, BW_KG, CL_MILK))
    hv = [c for c in FIT if c in BMg]
    w("| PFAS | $R_{BM}$ | sources | $CL_{lactation}$ | $CL_{total}$ | "
      "ratio |")
    w("|---|---|---|---|---|---|")
    rat = {}
    for c in sorted(hv, key=lambda x: -BMg[x]):
        cll, obs = CL_MILK * BMg[c], LN2 * vd(c) / t_half(c)
        rat[c] = cll / obs
        w("| %s | %.4f | %s | %.2f | %.3f | **%.1f×** |"
          % (c, BMg[c], ", ".join(x[1].split()[0] for x in BM[c]),
             cll, obs, rat[c]))
    w("")
    w("Lactation adds %s to total clearance. %s It is absent from every "
      "target in this set — all mixed or occupational cohorts — so it is "
      "not a correction to apply here; **it is a reason these half-lives "
      "do not transfer to lactating women**.\n"
      % (", ".join("%.1f× for %s" % (rat[c], c)
                   for c in sorted(rat, key=lambda x: -rat[x])),
         "Every one of them is a doubling or more."
         if min(rat.values()) >= 1 else
         "The route is not uniformly large."))
    if REFUSED:
        w("%d reported human ratio%s not used, each with its reason "
          "recorded in `db/materno_fetal_coefficients.csv` rather than "
          "applied silently: %s. The %s case is argued in full in the "
          "maternal-transfer section below.\n"
          % (len(REFUSED), " is" if len(REFUSED) == 1 else "s are",
             "; ".join("%s %s = %.3g (%s, %s)"
                       % (co, ch, v, s.split()[0], why)
                       for co, ch, v, s, why in REFUSED),
             REFUSED[0][1]))

    # ---- 4. can maternal transfer give f_u? ------------------------------
    w("## 4. Can maternal transfer give an independent $f_u$? No.\n")
    w("The hope was that milk and cord ratios measure the free pool and so "
      "pin down $f_u$ without using any half-life — which would separate "
      "binding error from real reabsorption. Two tests say otherwise.\n")
    # K[Alb] is dimensionless: log K is L per kg albumin, C_ALB_KG_L is
    # kg albumin per L plasma. The equilibrium argument needs K[Alb] >> 1.
    KA = {c: 10 ** LOGK[c] * g["C_ALB_KG_L"] for c in CMg if c in LOGK}
    span = max(CMg.values()) / min(CMg.values())
    # How much variation in R_CM the equilibrium model can produce across
    # the observed range of K[Alb], for a plausible cord:maternal albumin
    # ratio. R = (1 + rho*a)/(1 + a); the spread is the max/min over a.
    _RHO_LO, _RHO_HI = 0.8, 1.3
    _as = sorted(KA.values())
    _sprd = []
    for _rho in (_RHO_LO, 1.0, _RHO_HI):
        _rs = [(1 + _rho * a) / (1 + a) for a in _as]
        _sprd.append(max(_rs) / min(_rs))
    above = [c for c in CMg if CMg[c] > 0.9]
    w("**Equilibrium partitioning fails.** Two albumin compartments give "
      "$R_{CM} = (1+K A_f)/(1+K A_m)$, which tends to the constant "
      "$A_f/A_m$ once $K A \\gg 1$. Over these compounds "
      "$K[\\mathrm{Alb}]$ runs %.0f (%s) to %.0f (%s), and the useful "
      "point is how little room that leaves: writing $a = K A_m$ and "
      "$\\rho = A_f/A_m$, the model gives $R_{CM} = (1+\\rho a)/(1+a)$, "
      "so across the whole observed range of $a$ it can vary by at most "
      "**%.0f%%** for any $\\rho$ between %.1f and %.1f — and the cord "
      "and maternal albumin concentrations at term are within tens of "
      "percent of each other, so $\\rho$ is in that interval whichever "
      "way it points. The model therefore predicts a near-**constant** "
      "ratio. The observed values span **%.1f-fold** (%s %.2f to %s "
      "%.2f), and %d of them exceed 0.9, which the model cannot reach at "
      "all when $A_f < A_m$.\n"
      % (min(KA.values()), min(KA, key=KA.get),
         max(KA.values()), max(KA, key=KA.get),
         100 * (max(_sprd) - 1), _RHO_LO, _RHO_HI,
         span, min(CMg, key=CMg.get), min(CMg.values()),
         max(CMg, key=CMg.get), max(CMg.values()), len(above)))
    rbf = [BMg[c] / fu_binding(c) for c in BMg if c in LOGK]
    if rbf:
        w("Milk is further out still: $R_{BM}/f_u$ runs **%.0f× to %.0f×**, "
          "so the milk ratio is nowhere near the free fraction either.\n"
          % (min(rbf), max(rbf)))
    w("**And binding is no better than chain length here:**\n")
    w("| | vs $\\log K$ | vs chain length |")
    w("|---|---|---|")
    for lab, d in (("cord : maternal", CMg), ("milk : plasma", BMg)):
        cs = [c for c in d if c in LOGK and c in NC]
        if len(cs) < 3:
            w("| %s ($n=%d$) | too few to correlate | too few to "
              "correlate |" % (lab, len(cs)))
            continue
        y = [math.log10(d[c]) for c in cs]
        w("| %s ($n=%d$) | $r = %+.2f$ | $r = %+.2f$ |"
          % (lab, len(cs), pearson(y, [LOGK[c] for c in cs]),
             pearson(y, [NC[c] for c in cs])))
    w("")
    w("That is the **opposite** of the half-life result, where binding "
      "beat chain length. Maternal transfer is transporter-mediated — "
      "OATs and OATPs in placental and mammary tissue — not a partition, "
      "so it cannot serve as a binding assay.\n")
    w("> **What this changes.** The reabsorbed fraction is **%.0f–%.0f%%**, "
      "not the %.0f%% the fit implies, and $\\hat T$ is confirmed as a "
      "lumped parameter that is mostly *not* tubular for the long chains. "
      "What it does not change is any prediction: the correction is shared "
      "across compounds and cancels into $\\hat T$, exactly as $V_d$ and "
      "the route split did before it.\n"
      % (100 * min(frs.values()), 100 * max(frs.values()),
         100 * (1 - That)))

    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text("\n".join(L) + "\n")
    print("wrote %s  (%d lines)" % (OUT, len(L)))


if __name__ == "__main__":
    main()
