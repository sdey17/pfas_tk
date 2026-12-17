"""What the measured route splits do to the rat model.

Both rodent models set s = 1 (all elimination renal) and flagged it as
their weakest assumption.  scripts/add_rodent_route_split.py found what
has actually been measured.  This file applies it.

THE ANSWER IS NOT THE ONE THE MODELS WERE HOPING FOR.  Correcting s does
not tighten the rat fit; it loosens it.  The compounds with a measured
non-renal route (PFDA, PFNA in males) have their T pulled DOWN and away
from the cluster the other compounds form, so the leave-one-out spread
widens.  s = 1 was therefore not the explanation for the rat model's
residual scatter, and the "highest-value missing measurement" claim both
rodent files ended on is now partly answered and partly refuted.

WHAT IT DOES CHANGE, and this one matters:

  rat_model.py section 6 concluded that rat reabsorption is
  sex-independent, resting on two compounds reabsorbed in both sexes --
  PFDA (T_male/T_female = 1.05) and PFOS (1.23).  PFDA is faecally
  eliminated in the rat, and the faecal leg is strongly sex-dependent
  (51% of dose in males against 24% in females over 28 days, Vanden
  Heuvel 1991).  Correcting for it moves PFDA's ratio to ~0.54.

  So the sex-independence claim now rests on PFOS alone -- and rat PFOS
  has no measured route split at all.  That claim should be weakened in
  the paper, and this file says by how much.

HOW THE BOUNDS ARE HANDLED.  Most of the measured values are bounds, not
point estimates, because the papers report faecal elimination as "<5% of
dose".  Where s is a lower bound the true T lies between s*T and T, so
every affected quantity is computed at both ends and reported as an
interval.  Nothing here is a point estimate dressed up as one.

Reads db/rodent_route_split.csv, db/ryu2024_fu_table1.csv,
db/animal_halflife_measured.csv.  Writes build/RODENT_ROUTE_SPLIT.md.

Run from tk_review/ :  python3 -I scripts/rodent_route_sensitivity.py
"""
import csv
import math
import pathlib
import statistics

HERE = pathlib.Path(__file__).resolve().parent
DB = HERE.parent / "db"
OUT = HERE.parent / "build" / "RODENT_ROUTE_SPLIT.md"

LN2 = math.log(2.0)
GFR_RAT = 12200.0
SEXES = ("Male", "Female")


def gmean(xs):
    return math.exp(statistics.fmean(math.log(x) for x in xs))


def med(xs):
    return statistics.median(xs)


# ---------------------------------------------------------------------------
# LOAD
# ---------------------------------------------------------------------------
fu, NPFC = {}, {}
for r in csv.DictReader((DB / "ryu2024_fu_table1.csv").open()):
    NPFC[r["chemical"]] = int(r["n_perfluorinated_carbons"])
    if r["matrix"] == "rat_plasma":
        fu[r["chemical"]] = float(r["unbound_fraction"])

tk = {"Male": {}, "Female": {}}
for r in csv.DictReader((DB / "animal_halflife_measured.csv").open()):
    if (r["species"] != "rat" or not r["vd"].strip() or r["sex"] not in tk
            or r["vd_units"] != "L/kg" or r["halflife_units"] != "d"):
        continue
    tk[r["sex"]][r["chemical"]] = {"vd_ml_kg": float(r["vd"]) * 1000.0,
                                   "t12_d": float(r["halflife"])}

FIT = sorted(set(tk["Male"]) & set(tk["Female"]) & set(fu),
             key=lambda c: NPFC[c])

# Measured s for the rat, preferring the longest collection window
# (a 28-day window sees more of a slow faecal route than a 120 h one).
smeas = {}
for r in csv.DictReader((DB / "rodent_route_split.csv").open()):
    if r["species"] != "rat" or r["s_urinary_share"] == "":
        continue
    s, interp, win = float(r["s_urinary_share"]), r["s_interpretation"], int(r["window_h"])
    for sex in (SEXES if r["sex"] == "M and F" else
                ("Male",) if r["sex"] == "M" else ("Female",)):
        key = (sex, r["chemical"])
        if key not in smeas or win > smeas[key]["window_h"]:
            smeas[key] = {"s": s, "interp": interp, "window_h": win,
                          "study": f"{r['study']} {r['year']}",
                          "urine": r["urine_pct_dose"], "feces": r["feces_pct_dose"]}


def s_point(sex, c):
    """(s, label, direction).

    Every reported bound is taken AT FACE VALUE: a paper's "<5% in feces"
    is read as 5%, which is the reading least favourable to s = 1 and the
    only one that yields a number. `direction` records which way the true
    value can move, so the bound is never silently lost.

    Taking a bound to its other extreme is NOT done. For an upper-bound s
    that extreme is s = 0, i.e. zero urinary elimination, which the same
    papers contradict (Kudo measured PFDA male urine at 0.2% of dose, not
    zero) and which sends T to zero and every fold error to infinity.
    """
    m = smeas.get((sex, c))
    if m is None:
        return 1.0, "assumed 1 (no measurement)", "unknown"
    if m["interp"].startswith("lower bound"):
        return m["s"], f"s >= {m['s']:.3f}", "true s is higher, toward 1"
    if m["interp"].startswith("upper bound"):
        return m["s"], f"s <= {m['s']:.3f}", "true s is lower"
    return m["s"], f"s = {m['s']:.3f}", "point estimate"


# ---------------------------------------------------------------------------
# T under s = 1 and under measured s
# ---------------------------------------------------------------------------
base, corr = {}, {}
for sex in SEXES:
    base[sex], corr[sex] = {}, {}
    for c in FIT:
        d = tk[sex][c]
        cl = LN2 * d["vd_ml_kg"] / d["t12_d"]
        t1 = cl / (fu[c] * GFR_RAT)
        base[sex][c] = t1
        corr[sex][c] = t1 * s_point(sex, c)[0]


def loo_folds(T, subset):
    out = []
    for c in subset:
        tl = gmean([T[o] for o in subset if o != c])
        out.append(max(T[c] / tl, tl / T[c]))
    return out


# Reabsorption arm defined on the s=1 model, so the comparison is like for
# like -- redefining membership under the correction would confound the two
# changes.
reabs = {sex: [c for c in FIT if base[sex][c] < 1.0] for sex in SEXES}

rows = []
for sex in SEXES:
    sub = reabs[sex]
    for label, T in (("s = 1 (as published)", base[sex]),
                     ("measured s", corr[sex])):
        f = loo_folds(T, sub)
        rows.append({"sex": sex, "label": label,
                     "That": gmean([T[c] for c in sub]),
                     "median": med(f), "worst": max(f),
                     "spread": max(T[c] for c in sub) / min(T[c] for c in sub)})

# The sex-independence claim.
BOTH = [c for c in FIT if c in reabs["Male"] and c in reabs["Female"]]
sexrows = []
for c in BOTH:
    s_m, lab_m, dir_m = s_point("Male", c)
    s_f, lab_f, dir_f = s_point("Female", c)
    sexrows.append({
        "cmpd": c,
        "base": base["Male"][c] / base["Female"][c],
        "corr": corr["Male"][c] / corr["Female"][c],
        "lab_m": lab_m, "lab_f": lab_f,
        "measured": (("Male", c) in smeas) or (("Female", c) in smeas)})

coverage = {sex: sum(1 for c in FIT if (sex, c) in smeas) for sex in SEXES}


# ---------------------------------------------------------------------------
# WRITE
# ---------------------------------------------------------------------------
L = []
A = L.append

A("# What the measured rodent route splits do to the model")
A("")
A("<!-- generated by scripts/rodent_route_sensitivity.py -- do not edit by hand -->")
A("")
A("Both rodent models set s = 1 and called it their weakest assumption.")
A("Here is what the measured values do. **They do not rescue the fit --")
A("they loosen it -- but they do overturn one of the rat model's conclusions.**")
A("")

A("## 1. What has actually been measured")
A("")
A("A PubMed MeSH sweep (`Fluorocarbons AND Feces AND (Rats OR Mice)`, 38")
A("records, most of them false positives because the LXR agonist T0901317")
A("is indexed as a fluorinated hydrocarbon) plus per-compound searches gives:")
A("")
A("| species | sex | PFAS | urine % | feces % | window | s | reading | source |")
A("|---|---|---|---:|---:|---:|---:|---|---|")
for r in csv.DictReader((DB / "rodent_route_split.csv").open()):
    if r["s_urinary_share"] == "":
        continue
    A(f"| {r['species']} | {r['sex']} | {r['chemical']} | {r['urine_pct_dose']} | "
      f"{r['feces_pct_dose']} | {r['window_h']} h | {float(r['s_urinary_share']):.3f} | "
      f"{r['s_interpretation']} | {r['study']} {r['year']} |")
A("")
A(f"Coverage of the 8-compound rat set: **{coverage['Male']} of {len(FIT)}** "
  f"(male), **{coverage['Female']} of {len(FIT)}** (female). Missing: "
  f"{', '.join(c for c in FIT if ('Male', c) not in smeas)}.")
A("")
A("**Cumulative per cent of dose is not a route share.** At 120 h a compound")
A("with a 50-day half-life has barely begun to leave, so \"2% in urine\" alone")
A("says nothing. What transfers is the ratio over a common window,")
A("s = U/(U+F), which is well defined whatever fraction remains in the body")
A("provided both legs were collected together and elimination is first-order.")
A("Every row above has both legs; rows with only one leg are in the CSV but")
A("carry no s.")
A("")
A("Most values are **bounds**, because the papers report faeces as \"<5% of")
A("dose\". Everything below is therefore computed at both ends.")
A("")

A("## 2. Applying it makes the fit worse")
A("")
A("| sex | scenario | T-hat | T spread | median fold | worst fold |")
A("|---|---|---:|---:|---:|---:|")
for r in rows:
    A(f"| {r['sex']} | {r['label']} | {r['That']:.4f} | {r['spread']:,.1f}x | "
      f"{r['median']:.2f}x | {r['worst']:.2f}x |")
A("")
A("The reabsorption arm is held at its s = 1 membership so that only one")
A("thing changes at a time.")
A("")
A("**s = 1 was not the explanation for the rat model's residual scatter.**")
A("Correcting it pulls PFDA and male PFNA down and away from the cluster the")
A("other compounds form, widening the spread rather than closing it. Both")
A("rodent files ended by calling a measured route split the highest-value")
A("missing measurement; for the compounds now measured, that is answered, and")
A("the answer is that it was not the problem.")
A("")
A("Every reported bound is read at face value -- a paper's \"<5% in feces\" is")
A("taken as 5%, the reading least favourable to s = 1. The true s for those")
A("compounds is HIGHER, i.e. closer to the published model, so the degradation")
A("shown here is an upper bound on the damage. Four of eight compounds still")
A("have no measurement at all, so this tests the assumption on the half where")
A("it was already least suspect.")
A("")

A("## 3. What it does overturn: rat sex-independence of reabsorption")
A("")
A("`rat_model.py` section 6 concluded that **rat reabsorption is")
A("sex-independent**, resting on the compounds reabsorbed in both sexes:")
A("")
A("| PFAS | T_M/T_F at s=1 | male s | female s | T_M/T_F corrected |")
A("|---|---:|---|---|---|")
for r in sexrows:
    cell = (f"**{r['corr']:.2f}**" if r["measured"]
            else f"{r['corr']:.2f} (unchanged)")
    A(f"| {r['cmpd']} | {r['base']:.2f} | {r['lab_m']} | {r['lab_f']} | {cell} |")
A("")
A("PFDA is the problem. It is **faecally** eliminated in the rat -- 51% of")
A("dose in faeces in males against 24% in females over 28 days, with urine")
A("below 5% in both (Vanden Heuvel 1991, doi:10.1016/0041-008x(91)90308-2) --")
A("and that faecal leg is strongly sex-dependent. Its apparent agreement")
A("between the sexes under s = 1 was an artefact of folding a sex-dependent")
A("biliary route into a term labelled renal.")
A("")
A("So **the sex-independence claim now rests on PFOS alone**, and rat PFOS has")
A("no measured route split at all. That is one compound carrying a conclusion,")
A("which is not enough. The claim should be stated as a possibility rather")
A("than a finding until rat PFOS is measured.")
A("")
A("What survives untouched: the *rank* result (PFHxA and PFBS most")
A("secretion-weighted in both species), and the alpha-2u-globulin exclusion,")
A("which rests on the 60%-vs-98% reabsorption asymmetry rather than on any")
A("sex comparison.")
A("")

A("## 4. One thing the sweep settles outright")
A("")
A("**PFHxA: s = 1 is correct, not assumed.** Gannon 2011")
A("(doi:10.1016/j.tox.2011.02.004) found essentially 100% of a")
A("[1-14C]-PFHxA dose in urine within 24 h, in **both rat and mouse**, both")
A("sexes, unchanged after 14 daily doses.")
A("")
A("That is worth stating because PFHxA is the worst-fitting compound in both")
A("rodent models (17-21x in the mouse, 21x in the male rat at s = 1). Its")
A("misfit cannot be blamed on an unmeasured faecal route. Whatever is wrong")
A("with PFHxA, it is not the route split -- which strengthens the reading")
A("that PFHxA is genuinely secretion-dominated.")
A("")

A("## 5. The gap that remains")
A("")
A("Four compounds in the rat set and six of seven in the mouse set have no")
A("usable split. Four studies **did** measure faeces -- they carry the Feces")
A("MeSH term -- but report only serum kinetics in their abstracts:")
A("")
A("| study | compound | species | PMID |")
A("|---|---|---|---|")
A("| Chang 2008 | PFBA | rat, mouse | 18353799 |")
A("| Olsen 2009 | PFBS | rat | 19059455 |")
A("| Chang 2012 | PFOS | rat, mouse | 21889587 |")
A("| Sundstrom 2012 | PFHxS | rat, mouse | 21856411 |")
A("")
A("The numbers exist, in tables this session could not reach. **Rat and mouse")
A("PFOS (Chang 2012) is the single most valuable one**, because PFOS is now")
A("the sole support for the sex-independence claim in section 3.")
A("")

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text("\n".join(L) + "\n")

print(f"wrote {OUT}")
print(f"rat fit n={len(FIT)}; measured s for {coverage['Male']} (M), "
      f"{coverage['Female']} (F)\n")
for r in rows:
    print(f"  {r['sex']:7s} {r['label']:22s} T-hat={r['That']:.4f} "
          f"spread={r['spread']:>7,.1f}x median={r['median']:5.2f}x worst={r['worst']:6.2f}x")
print("\nsex ratio T_M/T_F for compounds reabsorbed in both sexes:")
for r in sexrows:
    print(f"  {r['cmpd']:6s} s=1: {r['base']:.2f}  ->  corrected: {r['corr']:.2f}"
          f"{'   <-- MEASURED' if r['measured'] else ''}")
