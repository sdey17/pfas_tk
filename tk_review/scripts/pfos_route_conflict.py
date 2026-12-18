"""The PFOS route conflict: five lines of evidence, one outlier.

The rat model adopted s = 0.71 for PFOS from Chang 2012 -- urine-dominated
elimination. The 2026 sweep then produced a mouse value of s ~ 0.18 from
Modaresi, faeces-dominated, which disagrees twelve-fold in the ratio.

This file lays the evidence out and finds that **Chang is the outlier
against four other lines, including one this project already adopted for
its own human model.** It does not resolve the conflict, because it cannot
be resolved from secondary sources, and it says what would.

THE OBSERVATION THAT SHARPENS IT: the disagreement is not between studies.
It is INSIDE Chang. The same paper's oral arm is faeces-dominated and its
intravenous arm is urine-dominated, on the same compound in the same
species. Whatever is going on is about route or collection window, not
about who did the experiment.

WHAT DOES NOT DEPEND ON THE ANSWER: s enters T multiplicatively and is
sex-common in every scenario, so T_male/T_female for PFOS is 1.23
whichever value is right. The rat model's sex-independence claim -- which
rests on PFOS alone -- is robust to this conflict. What is not robust is
the absolute T, which moves 4.2-fold.

Writes build/PFOS_ROUTE_CONFLICT.md.

Run from tk_review/ :  python3 -I scripts/pfos_route_conflict.py
"""
import csv
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
DB = HERE.parent / "db"
OUT = HERE.parent / "build" / "PFOS_ROUTE_CONFLICT.md"

LN2 = math.log(2.0)
GFR_RAT = 12200.0

# (label, species, route, window, faeces, urine, source, note)
LINES = [
    ("Andersson 2025", "human", "observational", "steady state",
     364.0, 91.0,
     "n = 147, measured both legs; ADOPTED by this project for its human "
     "model (Data/route_split_adopted.csv, s = 0.2000)",
     "The only line here that this project already relies on."),
    ("cited by Modaresi", "human", "--", "--", 3.65, 1.0,
     "literature value quoted in Modaresi 2025", "Agrees with Andersson."),
    ("Modaresi 2025", "mouse", "oral", "65 d", 4.5, 1.0,
     "PMID 40828089, open access",
     "Reported as 'PFOS levels in feces were 4-5 times higher than in "
     "urine'. See the caveat in section 3."),
    ("Argoul 2026", "mouse", "i.v. + oral", "119 d", 53.7, 46.3,
     "PMID 42162713, Tables 1/2/4 via db/primary_2026/argoul2026_mouse_tk.csv",
     "A CLEARANCE PARTITION from a fitted compartmental model, not a dose "
     "recovery, so it needs no recovery correction. Disagrees with "
     "Modaresi's mouse value by 2.5x in s, within the same species."),
    ("cited by Modaresi", "rat", "--", "--", 5.0, 1.0,
     "literature value quoted in Modaresi 2025",
     "A RAT value disagreeing with Chang's rat value."),
    ("Chang 2012 ORAL arm", "rat", "oral", "48 h", 3.24, 2.52,
     "PMID 21889587 via NJ DWQI 2018",
     "Chang's own oral arm is faeces-dominated, like everyone else."),
    ("Chang 2012 IV arm", "rat", "**i.v.**", "89 d", 12.6, 30.2,
     "PMID 21889587 via NJ DWQI 2018; ADOPTED by the rat model as s = 0.71",
     "THE OUTLIER. Only 43% of the dose was recovered over 89 d."),
]

# Candidate explanations and what each predicts.
HYPOTHESES = [
    ("Route: i.v. bypasses the gut",
     "An intravenous dose must be secreted into bile before it can appear "
     "in faeces; an oral dose is already there.",
     "WEAKENED BUT NOT DEAD, AND THE ARITHMETIC IS WORTH DOING. Chang's "
     "own whole-body recovery after oral dosing is 99% and Juhasz 2025 "
     "puts rat PFOS oral bioavailability at 102.9 +/- 15.6%, so at most "
     "~1% of an oral dose passes unabsorbed. That sounds negligible until "
     "it is compared with how little is excreted at all: Chang's oral arm "
     "recovered 3.24% of dose in faeces over 48 h, so an unabsorbed 1% "
     "could be roughly A THIRD of that faecal signal. For a 48 h window "
     "the route artefact is therefore real and large. It cannot explain "
     "Modaresi, though: unabsorbed dose leaves in the first days, whereas "
     "their faeces:urine ratio persists across 65 days."),
    ("Collection window: the routes have different time courses",
     "Biliary excretion clears the recently absorbed dose fast; renal "
     "elimination of a slowly equilibrating body burden runs for months. "
     "A 48 h window would then see faeces, an 89 d window urine.",
     "FITS CHANG, FAILS MODARESI. It explains Chang's internal 48 h versus "
     "89 d reversal exactly, but Modaresi collected for 65 d and still saw "
     "faecal dominance. Testable: Chang's time-resolved cumulative curves "
     "would show the crossover if this is right."),
    ("Analyte: radiolabel versus parent compound",
     "Chang used a radiolabelled dose and counted total radioactivity; "
     "Modaresi quantified parent PFOS by LC-MS/MS.",
     "PLAUSIBLE BUT UNQUANTIFIED. Technical PFOS is ~70% linear / 30% "
     "branched, and branched isomers are eliminated faster and more "
     "renally. A radiolabel counts both; an LC-MS method may report the "
     "linear isomer. That could bias the radiolabel toward urine."),
    ("Mass balance: only 43% of Chang's i.v. dose was recovered",
     "The split is computed over the 43% that was found, not the dose.",
     "A REAL WEAKNESS. If the missing 57% is disproportionately faecal -- "
     "incomplete collection, or adsorption to cage surfaces -- the ratio "
     "is biased toward urine. Nothing in the secondary extraction says "
     "where the missing mass went."),
    ("Coprophagy",
     "Rodents re-ingest faeces, and PFOS is ~99% orally bioavailable, so "
     "faecal PFOS that is eaten goes straight back into the body and can "
     "leave later in urine.",
     "CANNOT EXPLAIN THE PATTERN. It would bias ALL rodent studies toward "
     "urine, yet mouse and the cited rat value are as faecal as the human "
     "one. It would only explain Chang if that study's housing permitted "
     "more coprophagy than Modaresi's, which is not knowable from here."),
    ("Transcription: this is a secondary extraction",
     "Chang 2012 is paywalled; the numbers come from the NJ DWQI 2018 "
     "support document's reading of it.",
     "UNEXCLUDED, AND THE CHEAPEST TO CHECK. This project has never read "
     "Chang's tables. Every other line here traces to a primary source or "
     "an open-access paper."),
]


def s_of(f, u):
    return u / (u + f)


rows = []
for lab, sp, route, win, f, u, src, note in LINES:
    rows.append({"lab": lab, "sp": sp, "route": route, "win": win,
                 "ratio": f / u, "s": s_of(f, u), "src": src, "note": note})

# Impact on the rat model.
fu = {r["chemical"]: float(r["unbound_fraction"])
      for r in csv.DictReader((DB / "ryu2024_fu_table1.csv").open())
      if r["matrix"] == "rat_plasma"}
tk = {}
for r in csv.DictReader((DB / "animal_halflife_measured.csv").open()):
    if (r["species"] == "rat" and r["vd"].strip() and r["vd_units"] == "L/kg"
            and r["sex"] in ("Male", "Female")):
        tk[(r["sex"], r["chemical"])] = (float(r["vd"]) * 1000,
                                         float(r["halflife"]))

SCEN = [("s = 1 (rat model as published)", 1.0),
        ("s = 0.706 (Chang i.v.)", 0.7056),
        ("s = 0.167 (the lowest line)", 1.0 / 6.0)]
impact = {}
for sex in ("Male", "Female"):
    vd, t12 = tk[(sex, "PFOS")]
    cl = LN2 * vd / t12
    impact[sex] = [(lab, cl * s / (fu["PFOS"] * GFR_RAT)) for lab, s in SCEN]
swing = impact["Male"][1][1] / impact["Male"][2][1]
sexratio = impact["Male"][0][1] / impact["Female"][0][1]


L = []
A = L.append

A("# The PFOS route conflict")
A("")
A("<!-- generated by scripts/pfos_route_conflict.py -- do not edit by hand -->")
A("")
A("The rat model adopted **s = 0.71** for PFOS from Chang 2012. The 2026")
A("sweep produced a mouse value of **s ~ 0.18** from Modaresi. These differ")
A("twelve-fold in the faeces:urine ratio, and PFOS is the compound carrying")
A("the rat model's sex-independence claim, so the disagreement matters.")
A("")

A("## 1. Five lines of evidence, and Chang is the odd one out")
A("")
A("| source | species | route | window | faeces:urine | s |")
A("|---|---|---|---|---:|---:|")
for r in rows:
    bold = "**" if "IV arm" in r["lab"] else ""
    A(f"| {bold}{r['lab']}{bold} | {r['sp']} | {r['route']} | {r['win']} | "
      f"{bold}{r['ratio']:.2f}{bold} | {bold}{r['s']:.3f}{bold} |")
A("")
A("Four lines put PFOS elimination at roughly **four parts faeces to one")
A("part urine** (s = 0.17-0.22), across two species and both an")
A("observational human cohort and a controlled rodent study. One line -- the")
A("one the rat model adopted -- puts it the other way round.")
A("")
A("**The first row is the one that should give most pause.** Andersson 2025")
A("measured both legs in 147 people and this project already adopted it:")
A("`Data/route_split_adopted.csv` carries PFOS at s = 0.2000 for the human")
A("model. So the project is already committed, in humans, to the")
A("faeces-dominated value it rejected in rats.")
A("")

A("## 2. The conflict is inside Chang, not between studies")
A("")
A("The sharpest observation is that Chang 2012 contains both answers:")
A("")
A("| Chang 2012 arm | route | window | faeces | urine | ratio | s |")
A("|---|---|---|---:|---:|---:|---:|")
A("| oral | oral | 48 h | 3.24% | 2.52% | 1.29 | 0.44 |")
A("| intravenous | i.v. | 89 d | 12.6% | 30.2% | 0.42 | **0.71** |")
A("")
A("Same compound, same species, same laboratory, opposite conclusions.")
A("Whatever drives this is **route or collection window**, not between-study")
A("variation, and that narrows the candidates considerably.")
A("")

A("## 3. A caveat on the Modaresi number too")
A("")
A("Modaresi report that *\"PFOS levels in feces were 4-5 times higher than")
A("in urine\"*, and their Figure 3 is titled \"PFOS **concentrations** in")
A("urine and feces over time\". A concentration ratio is not a mass ratio:")
A("converting one to the other needs daily faecal mass and daily urine")
A("volume, which the paper does not report.")
A("")
A("In the mouse those two happen to be of similar magnitude (roughly 1-2 g")
A("faeces and 1-1.5 mL urine per day), so the conversion would not move the")
A("ratio by much, and the authors themselves compare their value directly to")
A("literature *elimination* ratios. But the quantity is not strictly the one")
A("Chang reports, and `db/rodent_route_split.csv` now records that.")
A("")
A("### Argoul 2026 splits the mouse line in two")
A("")
A("Argoul 2026 measured mouse PFOS by a clearance partition over 119 days")
A("and puts s at 0.463, against Modaresi's 0.182. Both are mice. The")
A("disagreement is 2.5-fold in s and it is now INSIDE one species, so it")
A("cannot be explained by the rat/mouse difference that was doing some of")
A("the work above.")
A("")
A("Argoul's is the better-founded number on method: a partition estimated")
A("inside a model fitted to plasma, urine and faeces over 119 days, rather")
A("than a ratio of concentrations at one time. Modaresi's is a ratio read")
A("off the statement that faecal levels were 4-5 times urinary. But Argoul")
A("is female Swiss and Modaresi male C57BL/6J, and PFOS is the compound")
A("where the rat sex ratio is most contested, so sex is not excluded as")
A("the cause.")
A("")
A("What this changes: the picture of \"everyone except Chang\" no longer")
A("holds. Sort the seven lines by s and they are bimodal, not one cluster")
A("plus an outlier:")
A("")
A("| group | lines | s |")
A("|---|---|---|")
A("| low | cited-by-Modaresi rat, Modaresi mouse, Andersson human, "
  "cited-by-Modaresi human | 0.167 - 0.215 |")
A("| high | Chang rat ORAL, Argoul mouse, Chang rat i.v. | 0.438 - 0.706 |")
A("")
A("**The grouping does not track species.** Mice appear in both groups")
A("(Modaresi 0.182, Argoul 0.463) and rats appear in both (cited 0.167,")
A("Chang 0.438 and 0.706). Nor does it track route: Chang's oral arm sits")
A("in the high group with his i.v. arm.")
A("")
A("And Chang's oral arm (0.438) and Argoul's mouse (0.463) agree to within")
A("6%. **Chang's i.v. arm is 1.5x from Argoul, not 4x from everyone.** The")
A("outlier framing was an artefact of which lines were available; what")
A("remains is a genuine 3-fold disagreement with two modes and no clean")
A("explanatory variable.")
A("")

A("## 4. Candidate explanations, and what each predicts")
A("")
for name, mech, verdict in HYPOTHESES:
    A(f"**{name}.** {mech}")
    A("")
    A(f"> {verdict}")
    A("")

A("## 5. What it does to the rat model")
A("")
A("| scenario | T (male) | T (female) |")
A("|---|---:|---:|")
for i, (lab, _) in enumerate(SCEN):
    A(f"| {lab} | {impact['Male'][i][1]:.4f} | {impact['Female'][i][1]:.4f} |")
A("")
A(f"Chang against the lowest line moves PFOS's tubular term by")
A(f"**{swing:.1f}-fold**. That is large enough to change where PFOS sits")
A("relative to the other compounds in the fit.")
A("")
A("**But the sex ratio is untouched.** s enters T multiplicatively and is")
A("sex-common in every scenario, so T_male/T_female for PFOS stays at")
f'{sexratio:.2f} whichever value is right. The rat model\'s claim that'
A(f"{sexratio:.2f} whichever value is right. **The rat model's claim that")
A("reabsorption is sex-independent -- which now rests on PFOS alone -- is")
A("robust to this entire conflict.** What is not robust is the absolute")
A("tubular term.")
A("")

A("## 6. What would settle it, in order of cost")
A("")
A("1. **Read Chang 2012's tables.** This project has never seen them; the")
A("   numbers come from the NJ DWQI 2018 support document. Every other line")
A("   here traces to a primary or open-access source. A transcription or")
A("   sub-study error has not been excluded and is the cheapest thing to")
A("   rule out.")
A("2. **Look for Chang's time-resolved cumulative excretion curves.** The")
A("   window hypothesis in section 4 predicts a crossover from faecal to")
A("   urinary dominance somewhere between 48 h and 89 d. If the curves show")
A("   it, the conflict dissolves into a statement about which window the")
A("   question is being asked over -- and for a steady-state model the long")
A("   window is the right one, which would vindicate Chang.")
A("3. **Check isomer specificity.** If Chang's radiolabel captured branched")
A("   PFOS that Modaresi's LC-MS method reported separately, and branched")
A("   isomers are more renally cleared, that is a quantifiable bias. This")
A("   repository already holds branched/linear PFOS data from Benskin 2009")
A("   and De Silva 2009.")
A("")
A("## 7. What to do meanwhile")
A("")
A("Carry both. `db/rodent_route_split.csv` holds Chang's rat value and")
A("Modaresi's mouse value with the conflict recorded on both rows, and")
A("`scripts/rodent_route_sensitivity.py` reports the model under each.")
A("Adopting either would be picking a side on evidence that does not yet")
A("support one, and the conclusion that actually depends on PFOS -- the sex")
A("comparison -- does not need the question answered.")
A("")

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text("\n".join(L) + "\n")

print(f"wrote {OUT}")
print()
print(f"{len(LINES)} LINES:")
for r in rows:
    flag = "  <-- OUTLIER" if "IV arm" in r["lab"] else ""
    print(f"  {r['lab']:22s} {r['sp']:6s} {r['route']:12s} "
          f"faeces:urine {r['ratio']:6.2f}  s={r['s']:.3f}{flag}")
print()
print("RAT MODEL IMPACT (PFOS T):")
for i, (lab, _) in enumerate(SCEN):
    print(f"  {lab:34s} M {impact['Male'][i][1]:.4f}   F {impact['Female'][i][1]:.4f}")
print(f"\n  swing Chang vs the lowest line: {swing:.1f}x")
print(f"  sex ratio T_M/T_F: {sexratio:.2f} in ALL scenarios -- claim is robust")
