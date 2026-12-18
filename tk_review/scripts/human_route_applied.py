"""Does applying the measured route split help the HUMAN model?

Both rodents now say no. Applying measured urinary shares makes the rat
fit worse (2.07x -> 4.11x male) and the mouse worse (3.30x -> 8.44x
female), because renal clearance falls faster with chain length than
binding does while total clearance tracks binding closely
(build/RODENT_ROUTE_SPLIT.md, build/MOUSE_ROUTE_APPLIED.md).

The human model does apply a measured split: Andersson 2025's PFOA and
PFOS shares are adopted in Data/route_split_adopted.csv, with three
Abraham residual bounds beside them. If s should not be applied in either
rodent, that adoption needs testing rather than assuming.

This runs the same test on the human fit: s as adopted against s = 1,
one input changed, everything else held.

Reads deliverable/Data/{human_vd_adopted, human_halflife_phg,
route_split_adopted, albumin_logk_loading}.csv.
"""

import csv
import math
import pathlib
import statistics

HERE = pathlib.Path(__file__).resolve().parent

def _data_dir():
    """The authoritative Data/ directory.

    There are two copies of these CSVs in the checkout: Data/ at the repo
    root, and tk_review/deliverable/Data/. They are identical except for
    route_split_adopted.csv and human_vd_sources.csv, where the
    deliverable/ copy has DRIFTED -- it still carries Abraham's PFNA
    residual s = 0.4211, which the model explicitly declined to adopt (the
    root copy records PFNA/PFDA/PFDoDA as 1.0000 with the reasoning). The
    notebook's datafile() resolves to the root copy, so that is the one the
    fitted model actually uses, and the one this script must use. Nothing
    in the build writes deliverable/Data/, so it is a stale export.
    """
    root = pathlib.Path(__file__).resolve().parent.parent.parent / "Data"
    if (root / "route_split_adopted.csv").is_file():
        return root
    return pathlib.Path(__file__).resolve().parent.parent / "deliverable" / "Data"


DATA = _data_dir()
OUT = HERE.parent / "build" / "HUMAN_ROUTE_APPLIED.md"

LN2 = math.log(2.0)
GFR_HUMAN = 1996.68
C_ALB_KG_L = 0.0383

NC = {"PFBA": 3, "PFPeA": 4, "PFHxA": 5, "PFHpA": 6, "PFOA": 7, "PFNA": 8,
      "PFDA": 9, "PFUnDA": 10, "PFDoDA": 11,
      "PFBS": 4, "PFPeS": 5, "PFHxS": 6, "PFHpS": 7, "PFOS": 8, "PFNS": 9}


def gmean(xs):
    xs = list(xs)
    return math.exp(statistics.fmean(math.log(x) for x in xs))


def rd(p):
    return list(csv.DictReader((DATA / p).open()))


def slope(xs, ys):
    mx, my = statistics.fmean(xs), statistics.fmean(ys)
    return (sum((x - mx) * (y - my) for x, y in zip(xs, ys))
            / sum((x - mx) ** 2 for x in xs))


# ------------------------------------------------------------------ load
VD = {r["chemical"]: float(r["vd_mL_kg"]) for r in rd("human_vd_adopted.csv")}
PHG = {r["chemical"]: r for r in rd("human_halflife_phg.csv")}
T12 = {c: float(r["t_half_d"]) for c, r in PHG.items()}
HELD = {c for c, r in PHG.items() if r["held_out"] == "True"}
S_ADOPT, S_BASIS = {}, {}
for r in rd("route_split_adopted.csv"):
    S_ADOPT[r["chemical"]] = float(r["urinary_share"])
    S_BASIS[r["chemical"]] = r["basis"]
_LK = rd("albumin_logk_loading.csv")
LOGK = {r["chemical"]: float(r["logK"]) for r in _LK
        if r["study"] == "Fischer 2024" and r["species"] == "human"
        and r["logK"] and "quench" not in r["route"].lower()}
# PFBA is not in Fischer's table. The model grafts it from Allendorf 2019,
# bovine, main-text batch A3803, AS REPORTED with no offset applied; see
# scripts/build_two_model_notebook.py. Without this the fitted set is 7, not
# 8, and T-hat does not reproduce.
for r in _LK:
    if (r["study"] == "Allendorf 2019" and r["species"] == "bovine"
            and r["batch"].startswith("A3803") and r["chemical"] == "PFBA"
            and r["logK"]):
        LOGK.setdefault("PFBA", float(r["logK"]))
assert abs(LOGK["PFBA"] - 2.52) < 1e-9, LOGK.get("PFBA")
FU = {c: 1.0 / (1.0 + 10 ** k * C_ALB_KG_L) for c, k in LOGK.items()}

FIT = sorted([c for c in T12 if c in LOGK and c in VD and c not in HELD],
             key=lambda x: (NC.get(x, 99), x))


# ----------------------------------------------------------------- chain
# Two scoring conventions, and the difference between them turns out to be
# the whole story.
#
#   T_c           = ln2 * Vd_c * s_c / (t_half_c * f_u,c * GFR)
#   pred_model_c  = ln2 * Vd_c       / (f_u,c * GFR * T-hat_-c)   <- no s
#   pred_cons_c   = ln2 * Vd_c * s_c / (f_u,c * GFR * T-hat_-c)   <- s kept
#
# The model computes T WITH s (via cl_renal) but predicts the half-life
# WITHOUT it. So its fold is
#
#   fold_model_c = (T_c / s_c) / T-hat_-c
#
# and because T_c is itself proportional to s_c, the s_c cancels out of
# each compound's own numerator entirely. The route split then survives
# only inside the shared constant T-hat, where it is close to a common
# factor. That is why applying it looks harmless in the human model --
# the model applies s and then undoes it.
#
# The rodent models score on clearance, where the fold IS T_c / T-hat_-c,
# so nothing cancels. Comparing the human result to theirs therefore
# requires the consistent convention, not the model's own.


def tvals(use_s):
    return {c: LN2 * VD[c] * (S_ADOPT.get(c, 1.0) if use_s else 1.0)
            / (T12[c] * FU[c] * GFR_HUMAN) for c in FIT}


def summarise(use_s, omit_s_in_pred):
    T = tvals(use_s)
    rows = {}
    for c in FIT:
        tl = gmean([T[o] for o in FIT if o != c])
        sp = 1.0 if omit_s_in_pred else (S_ADOPT.get(c, 1.0) if use_s else 1.0)
        pred = LN2 * VD[c] * sp / (FU[c] * GFR_HUMAN * tl)
        rows[c] = max(pred / T12[c], T12[c] / pred)
    ts = [T[c] for c in FIT]
    w = max(rows, key=lambda c: rows[c])
    return {"T": T, "That": gmean(ts), "median": statistics.median(list(rows.values())),
            "worst": rows[w], "worst_c": w, "spread": max(ts) / min(ts),
            "rows": rows}


# model's own convention
M1 = summarise(False, True)          # s = 1 everywhere
MS = summarise(True, True)           # s as adopted  -> the published 1.29x
# consistent convention, the one the rodents use
C1 = summarise(False, False)
CS_ = summarise(True, False)

L = []
A = L.append
A("# Does the measured route split help the human model?")
A("")
A("<!-- generated by scripts/human_route_applied.py -- do not edit by hand -->")
A("")
A("Both rodents say no. Applying measured urinary shares makes the rat fit")
A("worse and the mouse fit worse, because renal clearance falls faster with")
A("chain length than binding does while **total** clearance tracks binding")
A("closely. The human model does apply a measured split, so the same test")
A("belongs here.")
A("")

# -------------------------------------------------------------- the input
A("## 1. What is actually adopted")
A("")
A("| PFAS | nC | in the fit? | adopted s | basis |")
A("|---|---:|---|---:|---|")
for c in sorted(set(FIT) | set(S_ADOPT), key=lambda x: (NC.get(x, 99), x)):
    inf = "yes" if c in FIT else ("held out" if c in HELD else "**no**")
    sv = f"{S_ADOPT[c]:.4f}" if c in S_ADOPT else "1 (assumed)"
    bs = S_BASIS.get(c, "--")
    bs = ("**measured**" if bs.startswith("MEASURED")
          else "residual bound" if "RESIDUAL" in bs else bs)
    A(f"| {c} | {NC.get(c, '--')} | {inf} | {sv} | {bs} |")
A("")
_in_fit = [c for c in FIT if c in S_ADOPT]
_meas = [c for c in _in_fit if S_BASIS[c].startswith("MEASURED")]
A(f"**The test is thin, and that is the first finding.** Of the {len(FIT)} fitted")
A(f"compounds only {len(_in_fit)} carry a non-unit s ({', '.join(_in_fit)}), and only")
A(f"{len(_meas)} of those are measured ({', '.join(_meas)}); PFNA's is a residual upper")
A("bound from a single subject. The other adopted values -- PFDA, PFDoDA --")
A("are not in the fitted set at all, so they move nothing here.")
A("")
A("So where the rodent test changed s for most of the set, the human test")
A("changes it for three compounds out of eight. Whatever it shows is a")
A("weaker signal than the rodent result, and the comparison has to be read")
A("with that in mind.")
A("")

# --------------------------------------------------------------- the fit
A("## 2. A scoring asymmetry that has to come first")
A("")
A("The human model computes T **with** the route split, through")
A("`cl_renal = cl_total * urinary_share`, and then predicts the half-life")
A("**without** it:")
A("")
A("```")
A("T_c          = ln2 * Vd * s   / (t_half * f_u * GFR)      <- s applied")
A("pred_c       = ln2 * Vd       / (f_u * GFR * T-hat_-c)    <- s dropped")
A("```")
A("")
A("So the fold it reports is `(T_c / s_c) / T-hat_-c`, and since `T_c` is")
A("itself proportional to `s_c`, **the split cancels out of each compound's")
A("own prediction.** It survives only inside the shared constant `T-hat`,")
A("where it acts as something close to a common factor and therefore moves")
A("almost nothing.")
A("")
A("That is not a rounding detail. It is the difference between the human")
A("result and the rodent ones, because the rodent models score on")
A("clearance, where the fold is `T_c / T-hat_-c` and nothing cancels.")
A("")
A("## 3. Both conventions, both settings of s")
A("")
A("| convention | s = 1 | s = adopted |")
A("|---|---:|---:|")
A(f"| the model's own (prediction omits s) | {M1['median']:.2f}x | "
  f"**{MS['median']:.2f}x** |")
A(f"| consistent (s in T and in the prediction) | {C1['median']:.2f}x | "
  f"{CS_['median']:.2f}x |")
A("")
A(f"T-hat is {M1['That']:.4f} on s = 1 and {MS['That']:.4f} on the adopted split, "
  f"in both")
A("conventions -- T-hat does not depend on how the prediction is written.")
A(f"The published human figure is **{MS['median']:.2f}x**, the top-right cell, and this")
A("script reproduces it exactly, which is the check that the replication is")
A("faithful before anything is concluded from it.")
A("")
A("**Read the table by rows.** Under the model's own convention the route")
A(f"split appears to HELP: {M1['median']:.2f}x -> {MS['median']:.2f}x. Under a consistent "
  f"convention it")
A(f"HURTS: {C1['median']:.2f}x -> {CS_['median']:.2f}x. Same data, same fit, same T-hat; "
  f"the only")
A("difference is whether `s` is dropped from the prediction after being")
A("used to build T.")
A("")
A("The two columns agree exactly at s = 1, as they must -- with no split")
A("there is nothing to drop.")
A("")
A("### Where the cancellation shows itself")
A("")
A("| PFAS | nC | s | T_c | fold, model convention | fold, consistent |")
A("|---|---:|---:|---:|---:|---:|")
for c in FIT:
    A(f"| {c} | {NC.get(c, '--')} | {S_ADOPT.get(c, 1.0):.4f} | "
      f"{MS['T'][c]:.4f} | {MS['rows'][c]:.2f}x | {CS_['rows'][c]:.2f}x |")
A("")
A("PFOS is the clearest case. Applying `s = 0.20` drives its T down to")
A(f"{MS['T']['PFOS']:.4f}, far below T-hat of {MS['That']:.4f} -- on the consistent "
  f"convention that is a")
A(f"{CS_['rows']['PFOS']:.1f}-fold miss. Dropping s from the prediction multiplies the")
A("predicted half-life back up by 1/0.20, which lands it beside T-hat again")
A(f"and reports {MS['rows']['PFOS']:.2f}x. **The adoption of Andersson's split and its")
A("removal from the prediction cancel, compound by compound.**")
A("")

# --------------------------------------------------------------- verdict
A("## 4. Three species, one direction, once they are scored alike")
A("")
A("| species | compounds with measured s | n | median, s = 1 | median, measured s | direction |")
A("|---|---:|---:|---:|---:|---|")
A(f"| **human** | {len(_in_fit)} ({len(_meas)} measured) | {len(FIT)} | "
  f"{C1['median']:.2f}x | {CS_['median']:.2f}x | **worse** |")
A("| rat, male | 5 | 9 | 2.07x | 4.11x | worse |")
A("| rat, female | 4 | 9 | 1.21x | 2.92x | worse |")
A("| mouse, male | 7 | 11 | 4.67x | 7.94x | worse |")
A("| mouse, female | 7 | 11 | 3.30x | 8.44x | worse |")
A("")
A("Scored the same way, **every species gets worse when the measured route")
A("split is applied.** The human row looked like the exception only because")
A("it was scored differently from the other two.")
A("")
A("The human row is still the weakest evidence in the table -- three")
A("compounds out of eight carry a split and only two of those are measured")
A("-- but it no longer points the other way.")
A("")
A("## 5. What this means for the adoption")
A("")
A("Two things, and they should not be conflated.")
A("")
A("**On the scoring.** The human model's headline accuracy is close to")
A("independent of its route split, and that should be stated rather than")
A("left implicit. It is not wrong to predict a half-life from volume and")
A("binding alone -- but then the reported fold is not evidence that")
A("adopting Andersson improved anything, and the paper should not imply")
A("otherwise. The consistent figure is worth reporting beside it.")
A("")
A("**On the split itself.** Applying measured route splits degrades the fit")
A("in all three species once scored alike. The two candidate readings are")
A("unchanged from the mouse analysis:")
A("")
A("1. **The free fraction governs TOTAL clearance.** Albumin limits")
A("   delivery to any clearing organ, so splitting off the renal part is")
A("   the error. On this reading `s` should not be applied anywhere, and")
A("   the chain is right about binding while being wrong about which organ.")
A("2. **The faecal leg is not elimination.** Enterohepatic recycling")
A("   returns a compound to plasma, so faecal recovery overstates a route")
A("   that is partly a loop. On this reading `s` is the right idea measured")
A("   wrongly.")
A("")
A("Nothing here separates them, and that is the honest state of it.")
A("")
A("**Recommendation: keep the adopted split and change the justification.**")
A("Keep it because dropping a measured value in favour of an assumption, on")
A("the strength of two compounds, would be the worse error -- and because")
A("under the model's own scoring it changes almost nothing anyway. Change")
A("the justification because \"it was measured\" is no longer sufficient: a")
A("measured input that degrades the fit in three species needs an argument,")
A("and the paper should say that the degradation exists, that its cause is")
A("unresolved, and that the split is retained for consistency with the")
A("measurement rather than because it improves prediction.")
A("")
A("## 6. A data hazard found while doing this")
A("")
A("The checkout holds **two copies** of these inputs: `Data/` at the repo")
A("root and `tk_review/deliverable/Data/`. They are identical except for")
A("`route_split_adopted.csv` and `human_vd_sources.csv`, and on the first")
A("of those they disagree on a model input: the deliverable copy still")
A("carries Abraham's PFNA residual `s = 0.4211`, which the model")
A("explicitly declined to adopt. The root copy records PFNA, PFDA and")
A("PFDoDA as `1.0000` with the reasoning -- Abraham quantified PFNA's")
A("faecal leg in one subject but not its urine, so the residual is an n = 1")
A("value, and every adopted share was kept to a single multi-participant")
A("source.")
A("")
A("The notebook's `datafile()` searches and resolves to the root copy, so")
A("the fitted model is correct. Nothing in the build writes")
A("`deliverable/Data/`, so it is a stale export. This script and")
A("`three_species_synthesis.py` now resolve the root copy deliberately;")
A("before that fix the three-species route factor used 0.4211 for PFNA and")
A("was wrong. **The reliable symptom is T-hat: the human fit reproduces")
A(f"{MS['That']:.4f} only with the authoritative file.**")
A("")

OUT.write_text("\n".join(L) + "\n")
print(f"wrote {OUT}")
print(f"data dir: {DATA}")
print(f"fitted set n={len(FIT)}: {', '.join(FIT)}")
print(f"  adopted s on: {_in_fit}  (measured: {_meas})")
print(f"  T-hat   s=1 {M1['That']:.4f}   s=adopted {MS['That']:.4f}"
      f"   (published model: 0.1220)")
print(f"  median  model convention : {M1['median']:.2f}x -> {MS['median']:.2f}x"
      f"   (published model: 1.29x)")
print(f"  median  consistent      : {C1['median']:.2f}x -> {CS_['median']:.2f}x")
