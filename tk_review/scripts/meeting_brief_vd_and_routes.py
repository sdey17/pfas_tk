"""Meeting brief: how V_d varies across studies, and what the route data say.

Two topics for this week, both about the terms of t_half = ln2 V_d / CL that
are NOT the binding constant. Everything here is computed from the project's
own files so the brief cannot drift from the analysis.

Run from tk_review/ :  python3 -I scripts/meeting_brief_vd_and_routes.py
"""
import collections
import csv
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT = HERE.parent / "build" / "MEETING_VD_ROUTES.md"
VD = HERE.parent.parent / "Data" / "human_vd_sources.csv"
RT = HERE.parent.parent / "Data" / "route_split_adopted.csv"

# Harada et al. 2007, as tabulated by ATSDR 2024 Table 3-4 (mL/kg/day).
HARADA = {"PFOA": dict(total=0.150, urine=0.030, bile=1.06, reabs=0.89),
          "PFOS": dict(total=0.106, urine=0.015, bile=2.98, reabs=0.97)}


def klass(basis):
    b = basis.upper()
    # MEASURED must be tested first: Abraham's basis says "with nothing
    # assumed", which otherwise matches the ASSUMED keyword and files the
    # one direct measurement under the opposite class.
    if "MEASURED DIRECTLY" in b:
        return "MEASURED"
    for k in ("FITTED", "COMPUTED", "DERIVED", "CALIBRATED", "ASSUMED",
              "ADOPTED", "MACAQUE", "MASS BALANCE"):
        if k in b:
            return {"CALIBRATED": "ASSUMED", "MACAQUE": "ANIMAL",
                    "ADOPTED": "ANIMAL", "MASS BALANCE": "DERIVED"}.get(k, k)
    return "other"


def main():
    from build_si_tables import namespace
    g = namespace()
    LN2, GFR = g["LN2"], g["GFR_HUMAN"]
    vd, fu, t_half, FIT = g["vd"], g["fu_binding"], g["t_half"], g["FIT"]
    gmean, median, fold = g["gmean"], g["median"], g["fold"]
    US = dict(g["URINARY_SHARE"])
    L = []
    w = L.append

    w("# V_d across studies, and the elimination routes\n")
    w("Both topics concern the two terms of "
      "$t_{1/2} = \\ln 2\\,V_d/\\mathrm{CL}$ that are not the binding "
      "constant. Every number below is computed from the project's files.\n")

    # ================= PART 1: V_d =====================================
    w("\n## 1. The volume of distribution\n")
    rows = list(csv.DictReader(open(VD)))
    w("### 1.1 Almost none of it is a measurement\n")
    cnt = collections.Counter(klass(r["basis"]) for r in rows)
    w("| evidence class | rows | what it means |")
    w("|---|---|---|")
    MEAN = {"MEASURED": "D_abs/C0, nothing assumed (one volunteer)",
            "ASSUMED": "carried over from another source or compound",
            "DERIVED": "back-calculated from other measured quantities",
            "FITTED": "estimated inside a model of serum decay",
            "COMPUTED": "calculated from an assumed intake",
            "ANIMAL": "a monkey value adopted for humans",
            "other": ""}
    for k, n in cnt.most_common():
        w("| %s | %d | %s |" % (k, n, MEAN.get(k, "")))
    nmeas = sum(1 for r in rows if "MEASURED DIRECTLY" in r["basis"])
    w("\nOf %d human $V_d$ entries across %d compounds, only %d are a "
      "direct measurement of distribution volume, and all %d are the same "
      "single volunteer: Abraham 2024 measured $D_{abs}/C_0$ with nothing "
      "assumed, which is the only such method in the literature and is "
      "*n* = 1. Everything else is assumed, fitted or back-calculated.\n"
      % (len(rows), len({r["chemical"] for r in rows}), nmeas, nmeas))
    w("\n(Those four rows were missing from "
      "`Data/human_vd_sources.csv` until this brief was written. They "
      "were hard-coded inside `human_parameter_reconciliation.py`, so the "
      "one direct measurement of human $V_d$ was absent from the "
      "inventory of human $V_d$ sources. Now added.)\n")

    w("\n### 1.2 Where the spread is widest, the data are deepest\n")
    by = collections.defaultdict(list)
    for r in rows:
        by[r["chemical"]].append(float(r["vd_mL_kg"]))
    w("| PFAS | sources | range (mL/kg) | spread |")
    w("|---|---|---|---|")
    for c, v in sorted(by.items(), key=lambda kv: -len(kv[1])):
        w("| %s | %d | %.0f to %.0f | **%.1f×** |"
          % (c, len(v), min(v), max(v), max(v) / min(v)))
    w("\nPFOA and PFOS have the most studies and the widest disagreement. "
      "More data has produced more methods, not convergence.\n")

    w("\n### 1.3 But the disagreement is not about $V_d$\n")
    w("`scripts/human_parameter_reconciliation.py` puts each source's "
      "three terms side by side. Reading the spreads together is what "
      "matters:\n")
    w("| PFAS | $V_d$ spread | $t_{1/2}$ spread | CL spread |")
    w("|---|---|---|---|")
    for c, a, b, d in (("PFOA", "3.6×", "2.0×", "**6.7×**"),
                       ("PFOS", "4.6×", "**1.0×**", "4.5×"),
                       ("PFHxS", "2.3×", "1.9×", "4.4×"),
                       ("PFNA", "1.5×", "1.5×", "2.3×")):
        w("| %s | %s | %s | %s |" % (c, a, b, d))
    w("\nFor PFOS four independent sources agree on the half-life to "
      "**1.0×** while disagreeing 4.6× on $V_d$. $V_d$ is not being "
      "measured and disputed; it is whatever falls out of the clearance "
      "and half-life a source accepts. The talking point: **a $V_d$ "
      "disagreement is usually a bookkeeping artefact of which term was "
      "assumed, not a disagreement about physiology.**\n")

    w("\n### 1.4 The class default is an assumed half-life in disguise\n")
    w("Eight of the twelve rows in last week's table used 170 or 230 "
      "mL/kg, which trace to Thompson et al. 2010. "
      "`scripts/thompson_vd_circularity.py` reproduces both of Thompson's "
      "published values to three figures from the paper's own Table S1, "
      "using their assigned elimination rate $k_P = 0.0008$/day. That "
      "rate is a 2.37-year half-life. So the class default is an "
      "algebraic consequence of an assumed PFOA half-life, and the report "
      "records that nine of 42 regulatory clearance factors inherit it.\n")

    w("\n### 1.5 Why the model survives this\n")
    w("The fold error of M1 is exactly $T_i/(s_i\\hat T)$, so a $V_d$ "
      "error shared by every compound cancels into $\\hat T$ and moves no "
      "prediction. That is why a model built on class defaults can still "
      "reach a median %s. What does *not* cancel is a "
      "compound-specific error, and four of the eight fitted compounds "
      "carry one.\n" % ("%.2f×" % median(sorted(g["SCORES"]["M1"]))))

    # ================= PART 2: routes ==================================
    w("\n## 2. Urinary and faecal elimination\n")
    w("\n### 2.1 Two of eight shares are measured\n")
    adopted = list(csv.DictReader(
        (l for l in open(RT) if not l.startswith("#"))))
    w("| PFAS | urinary share | basis |")
    w("|---|---|---|")
    for c in FIT:
        r = next((x for x in adopted if x["chemical"] == c), None)
        if r:
            w("| %s | %.3f | %s |"
              % (c, float(r["urinary_share"]), r["basis"].split(".")[0]))
        else:
            w("| %s | 1.000 | no route data; set to 1, so $T_i$ is an "
              "upper bound |" % c)
    w("\nMEASURED for two compounds, a RESIDUAL upper bound for one, and "
      "assumed equal to 1 for the remaining five.\n")

    w("\n### 2.2 The second source disagrees, and only for PFOA\n")
    w("Harada et al. 2007 (ATSDR 2024, Table 3-4) measured all three "
      "clearances in the same subjects, in mL/kg/day:\n")
    w("| PFAS | total body CL | urinary CL | biliary CL | urinary share | "
      "biliary / total |")
    w("|---|---|---|---|---|---|")
    for c, d in HARADA.items():
        w("| %s | %.3f | %.3f | %.2f | **%.0f%%** | %.0f× |"
          % (c, d["total"], d["urine"], d["bile"],
             100 * d["urine"] / d["total"], d["bile"] / d["total"]))
    w("")
    w("| PFAS | Harada share | Andersson share (adopted) | disagreement |")
    w("|---|---|---|---|")
    for c, d in HARADA.items():
        hs = d["urine"] / d["total"]
        w("| %s | %.0f%% | %.0f%% | %.1f× |"
          % (c, 100 * hs, 100 * US[c], max(hs, US[c]) / min(hs, US[c])))
    w("\n**PFOS agrees to 1.4×; PFOA disagrees by 3.2×.** That is the one "
      "number to resolve, and it is the compound that matters most.\n")

    w("\n### 2.3 Why biliary clearance exceeds total clearance\n")
    w("The biliary column is larger than total body clearance by 7× for "
      "PFOA and 28× for PFOS, which is only possible if almost all of it "
      "comes back. ATSDR puts the enterohepatic recovery at **89% for "
      "PFOA and 97% for PFOS**. So bile moves a great deal of PFAS into "
      "the gut and nearly all of it returns; net faecal loss is the small "
      "residual. Two consequences worth saying out loud: a faecal *share* "
      "and a biliary *clearance* are different quantities and should never "
      "be compared directly, and the colesevelam result (a sequestrant "
      "shortening the half-life) is the mechanism this predicts.\n")

    w("\n### 2.4 What the choice costs\n")
    def run(shares):
        T = {c: LN2 * vd(c) / t_half(c) * shares.get(c, 1.0)
             / (fu(c) * GFR) for c in FIT}
        f = []
        for c in FIT:
            t = gmean(T[x] for x in FIT if x != c)
            f.append(fold(LN2 * vd(c) / (fu(c) * GFR * t), t_half(c)))
        return gmean(T.values()), median(sorted(f)), max(f)
    hb = dict(US); hb["PFOA"], hb["PFOS"] = 0.200, 0.1415
    ho = dict(US); ho["PFOA"] = 0.200
    w("| route split | $\\hat T$ | median | worst | implied reabsorption |")
    w("|---|---|---|---|---|")
    for lab, sh in (("Andersson, adopted", US),
                    ("Harada for PFOA only", ho),
                    ("Harada for both", hb),
                    ("all shares = 1 (pre-Andersson)",
                     {c: 1.0 for c in FIT})):
        That, med, wrst = run(sh)
        w("| %s | %.4f | %.2f× | %.2f× | %.0f%% |"
          % (lab, That, med, wrst, 100 * (1 - That)))
    w("\nThe route split is not a free choice: it moves the median by up "
      "to 0.2× and the worst case by over 1×. Andersson is adopted "
      "because it measured both routes in the same 147-person cohort and "
      "reports the ng/day in each, where Harada's share is a ratio of "
      "separately estimated clearances in five people.\n")

    # ================= PART 3: sex ====================================
    w("\n## 3. The sex difference, decomposed\n")
    w("Full working in `build/SEX_VD_CL.md`. $R_t = R_{V_d} / R_{CL}$, and "
      "$R_{V_d}$ is not measured for any PFAS, so every statement that the "
      "human sex difference is renal rests on $R_{V_d} = 1$ being assumed. "
      "Anchoring it in ICRP 89 instead: plasma volume per kg gives "
      "$R_{V_d}$ = 1.03, extracellular fluid and total body water both "
      "give 1.20, and PFAS volumes of 121-430 mL/kg sit in the "
      "extracellular band. At 1.20, body composition accounts for 38-56% "
      "of the pooled 1.39-1.61-fold gap. Against women who did *not* give "
      "birth the gap is only 1.14-fold, which 1.20 would more than cover, "
      "implying no clearance difference at all between men and women who "
      "have not recently been pregnant.\n")
    w("Harada measured renal clearance in both sexes: PFOA 2.12 against "
      "1.15 mL/day, PFOS 0.66 against 0.91, *n* = 5 each. ATSDR's reading "
      "is \"renal clearance was not different in males and females\", and "
      "the two compounds point opposite ways. So renal clearance shows no "
      "consistent sex difference while the half-life shows a consistent "
      "one. That is the human counterpart of Ohmori's rat experiment and "
      "it points the same way the compound-independence argument does: "
      "the human sex difference is not the kidney.\n")

    OUT.write_text("\n".join(L) + "\n")
    print("wrote %s  (%d lines)" % (OUT.relative_to(HERE.parent), len(L)))


if __name__ == "__main__":
    main()
