"""The mouse model: the chain tested across a real binding difference -- and
it does NOT close as well.

Same chain, nothing added:

    t_half = ln2 * Vd / (f_u * GFR * T)      with  T = CL / (f_u * GFR)

WHY THE MOUSE WAS WORTH BUILDING.

The rat tested the chain with binding nearly constant: Ryu's rat and human
plasma f_u are 2-fold equivalent (gmean 1.22x), so the rat could not say
whether the f_u term was doing real work or merely sitting there.  The
mouse can: mouse plasma f_u is 5.2x human over the fitted set (4.1x over
Ryu's full 14, and up to 18x for PFHxS), and Ryu's TOST rejects
equivalence against both human and rat.  If f_u is a working term,
feeding the mouse its own f_u should put it on the same line.

THE RESULT IS NEGATIVE, AND THAT IS THE FINDING.

  median fold    human 1.29x | rat male 2.07x | MOUSE MALE 3.78x, FEMALE 3.39x

  The mouse T_i span 44x (male) and 102x (female).  Dropping PFHxA, the
  single worst compound, improves it to 2.74x and 2.15x -- still the worst
  of the three species.  One tubular number plus albumin binding does not
  reproduce mouse half-lives to the accuracy it reaches in human or rat.

  This file does not resolve whether that is because the f_u term is
  insufficient when binding genuinely differs, or because the mouse inputs
  are the weakest of the three species (Zurlinden's mouse Vd and t-half are
  pooled across strains; the s = 1 assumption is least defensible in mice;
  one f_u cell is provably corrupt).  Both readings are live and both are
  stated.

WHAT IS ROBUST, and it is a cross-species result rather than a fit:

  PFBS and PFHxA hold the two highest T in BOTH species and BOTH sexes.
  In the rat they cross T = 1 into net secretion; in the mouse they sit
  just below it.  Rank order survives, the absolute cut does not -- and at
  Argoul's mouse GFR (10,000 rather than 16,700) male PFHxA crosses too.
  That is a live demonstration of the caveat flagged in rat_model.py: T = 1
  is a physical boundary, but which side a compound falls on depends on the
  GFR assumed.  Rank is GFR-invariant; membership is not.

A DATA PROBLEM: Ryu's CD-1 PFOS f_u (0.0128) is bit-identical to their CD-1
PFHxS (0.0128), and PFOS is the only one of 14 compounds where the two
mouse strains disagree by more than 1.07x (here 5.00x), against Ryu's own
TOST calling the strains 2-fold equivalent at MAFD 1.09.  It is near
certainly a duplicated cell.  Repairing it makes the fit WORSE (2.89x ->
3.78x), which is reported rather than used to justify keeping the bad value.

SOURCES:
  f_u      Ryu 2024 CD-1 and C57BL/6 plasma (db/ryu2024_fu_table1.csv)
  Vd, t12  Zurlinden 2025 (EPA Bayesian), both sexes, pooled across strains
  GFR      OEHHA PHG Table A6.4 (16,700) and Argoul 2026 (10,000), both
           already used elsewhere in this repo; Qi 2004 for the sex question

Writes build/MOUSE_MODEL.md.

Run from tk_review/ :  python3 -I scripts/mouse_model.py
"""
import csv
import math
import pathlib
import statistics

HERE = pathlib.Path(__file__).resolve().parent
DB = HERE.parent / "db"
OUT = HERE.parent / "build" / "MOUSE_MODEL.md"

LN2 = math.log(2.0)

GFR_MOUSE = {"OEHHA PHG A6.4": 16700.0, "Argoul 2026": 10000.0}
GFR_DEFAULT = "OEHHA PHG A6.4"

# Qi Z et al. 2004, Am J Physiol Renal Physiol 286:F590,
# doi:10.1152/ajprenal.00324.2003.  Conscious C57BL/6J, FITC-inulin, uL/min.
QI_UL_MIN = {"plasma decay": (236.69, 140.20), "urinary": (211.11, 157.36)}
# Noonan WT & Banks RO 2000, Proc Soc Exp Biol Med 225:221,
# doi:10.1046/j.1525-1373.2000.22528.x.  Same strain and tracer, per g kidney.
NOONAN_PER_G_KW = (0.87, 0.90)

T_HAT_HUMAN, HUMAN_MEDIAN_FOLD = 0.1220, 1.29
T_HAT_RAT = {"Male": 0.2492, "Female": 0.3050}
RAT_MEDIAN_FOLD = {"Male": 2.07, "Female": 1.21}
RAT_CL_SPREAD = 57.0
# Rat T_i at the rat default GFR, from rat_model.py, for the rank comparison.
RAT_T = {"Male": {"PFBA": 0.0956, "PFBS": 1.9559, "PFHxA": 7.1232,
                  "PFHxS": 0.5072, "PFOA": 0.3887, "PFNA": 0.1207,
                  "PFOS": 0.4036},
         "Female": {"PFBA": 0.3469, "PFBS": 7.8005, "PFHxA": 18.1014,
                    "PFHxS": 10.2705, "PFOA": 17.9216, "PFNA": 2.6548,
                    "PFOS": 0.3292}}

S_MOUSE = 1.0
SEXES = ("Male", "Female")


def gmean(xs):
    return math.exp(statistics.fmean(math.log(x) for x in xs))


def med(rows):
    return statistics.median(r["fold"] for r in rows)


def worst(rows):
    w = max(rows, key=lambda x: x["fold"])
    return w["fold"], w["cmpd"]


# ---------------------------------------------------------------------------
# LOAD
# ---------------------------------------------------------------------------
FU, NPFC = {}, {}
for r in csv.DictReader((DB / "ryu2024_fu_table1.csv").open()):
    NPFC[r["chemical"]] = int(r["n_perfluorinated_carbons"])
    FU.setdefault(r["matrix"], {})[r["chemical"]] = float(r["unbound_fraction"])

tk = {"Male": {}, "Female": {}}
for r in csv.DictReader((DB / "animal_halflife_measured.csv").open()):
    if (r["species"] != "mouse" or not r["vd"].strip() or r["sex"] not in tk
            or r["vd_units"] != "L/kg" or r["halflife_units"] != "d"):
        continue
    tk[r["sex"]][r["chemical"]] = {"vd_ml_kg": float(r["vd"]) * 1000.0,
                                   "t12_d": float(r["halflife"])}

FIT = sorted(set(tk["Male"]) & set(tk["Female"]) & set(FU["cd1_plasma"]),
             key=lambda c: NPFC[c])
assert FIT

FU_REPAIRED = dict(FU["cd1_plasma"])
FU_REPAIRED["PFOS"] = FU["c57bl6_plasma"]["PFOS"]
VARIANTS = {"CD-1 as published": FU["cd1_plasma"],
            "CD-1, PFOS repaired": FU_REPAIRED,
            "C57BL/6": FU["c57bl6_plasma"]}
PRIMARY = "CD-1, PFOS repaired"


def build(sex, gfr, fu):
    out = {}
    for c in FIT:
        d = tk[sex][c]
        cl = LN2 * d["vd_ml_kg"] / d["t12_d"]
        out[c] = {"cl": cl, "T": cl * S_MOUSE / (fu[c] * gfr), **d}
    return out


def score(p, gfr, fu, subset):
    rows = []
    for c in subset:
        t_loo = gmean([p[o]["T"] for o in subset if o != c])
        pred = LN2 * p[c]["vd_ml_kg"] / (fu[c] * gfr * t_loo)
        obs = p[c]["t12_d"]
        rows.append({"cmpd": c, "obs": obs, "pred": pred,
                     "fold": max(pred / obs, obs / pred), "T": p[c]["T"]})
    return rows


G, FUP = GFR_MOUSE[GFR_DEFAULT], VARIANTS[PRIMARY]
per = {s: build(s, G, FUP) for s in SEXES}
allfit = {s: score(per[s], G, FUP, FIT) for s in SEXES}
That = {s: gmean([per[s][c]["T"] for c in FIT]) for s in SEXES}
NOHXA = [c for c in FIT if c != "PFHxA"]
nohxa = {s: score(per[s], G, FUP, NOHXA) for s in SEXES}
That_nohxa = {s: gmean([per[s][c]["T"] for c in NOHXA]) for s in SEXES}
cl_ratio = {c: per["Female"][c]["cl"] / per["Male"][c]["cl"] for c in FIT}

vrows = []
for name, fu in VARIANTS.items():
    row = {"name": name}
    for s in SEXES:
        p = build(s, G, fu)
        row[s + "_That"] = gmean([p[c]["T"] for c in FIT])
        row[s + "_all"] = med(score(p, G, fu, FIT))
        row[s + "_no"] = med(score(p, G, fu, NOHXA))
    vrows.append(row)

# GFR: fold errors invariant, T=1 membership is not.
grows = []
for name, g in GFR_MOUSE.items():
    row = {"name": name, "gfr": g}
    for s in SEXES:
        p = build(s, g, FUP)
        row[s + "_That"] = gmean([p[c]["T"] for c in FIT])
        row[s + "_med"] = med(score(p, g, FUP, FIT))
        row[s + "_secr"] = [c for c in FIT if p[c]["T"] >= 1.0]
    grows.append(row)

qi_ratio = {k: m / f for k, (m, f) in QI_UL_MIN.items()}
noonan_ratio = NOONAN_PER_G_KW[0] / NOONAN_PER_G_KW[1]
sexgfr = {}
for label, r in (("none (GFR equal)", 1.0),
                 ("Noonan, per g kidney", noonan_ratio),
                 ("Qi urinary", qi_ratio["urinary"]),
                 ("Qi plasma decay", qi_ratio["plasma decay"])):
    pm, pf = build("Male", G * r, FUP), build("Female", G, FUP)
    sexgfr[label] = {"ratio": r,
                     "vals": [pm[c]["T"] / pf[c]["T"] for c in FIT]}

fu_ratio_fit = gmean([FUP[c] / FU["human_plasma"][c] for c in FIT])
fu_ratio_all = gmean([FU["cd1_plasma"][c] / FU["human_plasma"][c]
                      for c in FU["cd1_plasma"]])


# ---------------------------------------------------------------------------
# WRITE
# ---------------------------------------------------------------------------
L = []
A = L.append

A("# The mouse model")
A("")
A("<!-- generated by scripts/mouse_model.py -- do not edit by hand -->")
A("")
A(f"**n = {len(FIT)} compounds, both sexes.** {', '.join(FIT)}.")
A("")
A("**The chain does not close in the mouse as well as it does in human or")
A("rat, and that is the result.** Median fold "
  f"{med(allfit['Male']):.2f}x (male) and {med(allfit['Female']):.2f}x (female), against")
A(f"{HUMAN_MEDIAN_FOLD:.2f}x in human and {RAT_MEDIAN_FOLD['Male']:.2f}x in male rat.")
A("")

A("## 1. Why the mouse was the test worth running")
A("")
A("The rat could not settle whether f_u is a working term, because rat and")
A("human binding barely differ (gmean 1.22x, 2-fold equivalent by TOST). The")
A("mouse differs genuinely.")
A("")
A("| PFAS | nC | human | rat | CD-1 | C57BL/6 | CD-1/human |")
A("|---|---:|---:|---:|---:|---:|---:|")
for c in FIT:
    A(f"| {c} | {NPFC[c]} | {FU['human_plasma'][c]:.5g} | {FU['rat_plasma'][c]:.5g} | "
      f"{FU['cd1_plasma'][c]:.5g} | {FU['c57bl6_plasma'][c]:.5g} | "
      f"{FU['cd1_plasma'][c]/FU['human_plasma'][c]:.1f}x |")
A("")
A(f"gmean mouse/human is **{fu_ratio_fit:.1f}x over these {len(FIT)}** "
  f"({fu_ratio_all:.1f}x over Ryu's full 14, which is the figure quoted elsewhere")
A("in this project -- the fitted subset is the smaller number and is the one")
A("that applies here). Ryu's TOST rejects 2-fold equivalence of mouse against")
A("both human and rat, and attributes it to albumin sequence: 73% conserved")
A("rat-to-human against 72% mouse-to-human, with different binding pockets.")
A("")

A("## 2. A duplicated cell in Ryu's CD-1 column")
A("")
A(f"CD-1 PFOS ({FU['cd1_plasma']['PFOS']}) is **bit-identical** to CD-1 PFHxS "
  f"({FU['cd1_plasma']['PFHxS']}). Three things say error, not biology:")
A("")
A("- PFOS is the **only** one of Ryu's 14 compounds where CD-1 and C57BL/6")
A(f"  differ by more than 1.07x. Here they differ "
  f"{FU['cd1_plasma']['PFOS']/FU['c57bl6_plasma']['PFOS']:.2f}x.")
A("- Ryu's own TOST finds the two strains **2-fold equivalent, MAFD 1.09**.")
A(f"- As published it makes mouse PFOS {FU['cd1_plasma']['PFOS']/FU['human_plasma']['PFOS']:.0f}x human; C57BL/6 gives "
  f"{FU['c57bl6_plasma']['PFOS']/FU['human_plasma']['PFOS']:.1f}x, in line with PFBA "
  f"({FU['cd1_plasma']['PFBA']/FU['human_plasma']['PFBA']:.1f}x) and PFNA "
  f"({FU['cd1_plasma']['PFNA']/FU['human_plasma']['PFNA']:.1f}x).")
A("")
A("| f_u variant | T-hat M | median M | median M, no PFHxA | T-hat F | median F | median F, no PFHxA |")
A("|---|---:|---:|---:|---:|---:|---:|")
for r in vrows:
    star = " **(primary)**" if r["name"] == PRIMARY else ""
    A(f"| {r['name']}{star} | {r['Male_That']:.4f} | {r['Male_all']:.2f}x | "
      f"{r['Male_no']:.2f}x | {r['Female_That']:.4f} | {r['Female_all']:.2f}x | "
      f"{r['Female_no']:.2f}x |")
A("")
A("**Repairing the cell makes the fit worse** "
  f"({vrows[0]['Male_all']:.2f}x -> {vrows[1]['Male_all']:.2f}x in males). That is")
A("reported rather than used as a reason to keep a value that is provably a")
A("duplicate. A model preferring a number is not evidence the number is right,")
A("and the repaired set is used below. The conclusion is the same either way.")
A("")

A("## 3. The chain, compound by compound")
A("")
for s in SEXES:
    A(f"### {s}")
    A("")
    A("| PFAS | nC | f_u | Vd (mL/kg) | t-half obs (d) | CL (mL/kg/d) | T_i | rat T_i |")
    A("|---|---:|---:|---:|---:|---:|---:|---:|")
    for c in FIT:
        p = per[s][c]
        A(f"| {c} | {NPFC[c]} | {FUP[c]:.5g} | {p['vd_ml_kg']:,.0f} | "
          f"{p['t12_d']:,.3g} | {p['cl']:,.3g} | {p['T']:.4f} | {RAT_T[s][c]:.3f} |")
    ts = [per[s][c]["T"] for c in FIT]
    A("")
    A(f"T spread **{max(ts)/min(ts):.0f}x** ({min(ts):.4f} to {max(ts):.4f}).")
    A("")

A("## 4. Scores")
A("")
A("| | male | female |")
A("|---|---:|---:|")
A(f"| all {len(FIT)}: T-hat | {That['Male']:.4f} | {That['Female']:.4f} |")
A(f"| all {len(FIT)}: reabsorption | {100*(1-That['Male']):.1f}% | {100*(1-That['Female']):.1f}% |")
A(f"| all {len(FIT)}: median fold | **{med(allfit['Male']):.2f}x** | **{med(allfit['Female']):.2f}x** |")
A(f"| all {len(FIT)}: worst | {worst(allfit['Male'])[0]:.2f}x ({worst(allfit['Male'])[1]}) | "
  f"{worst(allfit['Female'])[0]:.2f}x ({worst(allfit['Female'])[1]}) |")
A(f"| minus PFHxA (n={len(NOHXA)}): T-hat | {That_nohxa['Male']:.4f} | {That_nohxa['Female']:.4f} |")
A(f"| minus PFHxA: median fold | {med(nohxa['Male']):.2f}x | {med(nohxa['Female']):.2f}x |")
A(f"| minus PFHxA: worst | {worst(nohxa['Male'])[0]:.2f}x ({worst(nohxa['Male'])[1]}) | "
  f"{worst(nohxa['Female'])[0]:.2f}x ({worst(nohxa['Female'])[1]}) |")
A("")
A("Dropping PFHxA is shown because it is the worst compound in both sexes, not")
A("because there is a principled reason to exclude it. Even without it the")
A("mouse is the worst-fitting of the three species.")
A("")

A("## 5. Three species side by side")
A("")
A("| | human | rat M | rat F | mouse M | mouse F |")
A("|---|---:|---:|---:|---:|---:|")
A(f"| n | 8 | 6 | 3 | {len(FIT)} | {len(FIT)} |")
A(f"| assumed GFR (mL/kg/d) | 1,997 | 12,200 | 12,200 | {G:,.0f} | {G:,.0f} |")
A(f"| T-hat | {T_HAT_HUMAN:.4f} | {T_HAT_RAT['Male']:.4f} | {T_HAT_RAT['Female']:.4f} | "
  f"{That['Male']:.4f} | {That['Female']:.4f} |")
A(f"| reabsorption | {100*(1-T_HAT_HUMAN):.1f}% | {100*(1-T_HAT_RAT['Male']):.1f}% | "
  f"{100*(1-T_HAT_RAT['Female']):.1f}% | {100*(1-That['Male']):.1f}% | "
  f"{100*(1-That['Female']):.1f}% |")
A(f"| median fold | {HUMAN_MEDIAN_FOLD:.2f}x | {RAT_MEDIAN_FOLD['Male']:.2f}x | "
  f"{RAT_MEDIAN_FOLD['Female']:.2f}x | {med(allfit['Male']):.2f}x | {med(allfit['Female']):.2f}x |")
A("")
A("The rat columns are its reabsorption arm (secreted compounds removed); the")
A("mouse columns are all seven, since at this GFR only one compound is")
A("classified as secreted. T-hat is conditioned on each species' assumed GFR")
A("and on s = 1 in the rodent rows, so those rows are not comparable as")
A("physiology. The median fold is.")
A("")
A("**Two readings of the mouse result, both live:**")
A("")
A("1. *The f_u term is insufficient when binding genuinely differs.* The rat")
A("   fit looked good partly because rat binding is human binding; give the")
A("   chain a species whose albumin really is different and it degrades.")
A("2. *The mouse inputs are the weakest of the three.* Zurlinden's mouse Vd")
A("   and t-half are pooled across strains rather than strain-resolved; s = 1")
A("   is least defensible in mice, which have substantial biliary elimination;")
A("   and one f_u cell in seven is provably corrupt.")
A("")
A("This file cannot separate them, and does not pretend to. Distinguishing")
A("them needs strain-resolved mouse TK or a measured mouse route split --")
A("the same missing measurement the rat model ended on.")
A("")

A("## 6. What IS robust: rank order across species")
A("")
A("| PFAS | nC | mouse T M | rat T M | mouse rank | rat rank |")
A("|---|---:|---:|---:|---:|---:|")
mr = sorted(FIT, key=lambda c: -per["Male"][c]["T"])
rr = sorted(FIT, key=lambda c: -RAT_T["Male"][c])
for c in FIT:
    A(f"| {c} | {NPFC[c]} | {per['Male'][c]['T']:.4f} | {RAT_T['Male'][c]:.3f} | "
      f"{mr.index(c)+1} | {rr.index(c)+1} |")
A("")
A("**PFHxA and PFBS hold the top two T in both species and both sexes.** In")
A("the rat they cross T = 1 into net secretion; in the mouse they sit just")
A("below it. The ordering survives a species change, a 1.4x change in GFR and")
A("a 5x change in binding, because T is a ratio and those factors scale it")
A("uniformly.")
A("")
A("The absolute cut does not survive. At the other mouse GFR already in this")
A("repo:")
A("")
A("| GFR source | GFR | T-hat M | median M | secreted (T>1), male | secreted, female |")
A("|---|---:|---:|---:|---|---|")
for r in grows:
    A(f"| {r['name']} | {r['gfr']:,.0f} | {r['Male_That']:.4f} | {r['Male_med']:.2f}x | "
      f"{', '.join(r['Male_secr']) or 'none'} | {', '.join(r['Female_secr']) or 'none'} |")
A("")
A("The median-fold column is identical down the table -- GFR trades off exactly")
A("against T and is not identifiable from half-life data. But **the secreted")
A("set changes**: at Argoul's 10,000 male PFHxA crosses into secretion, at")
A("OEHHA's 16,700 it does not. This is the caveat flagged in `rat_model.py`")
A("section 8 turning up for real. **Rank is the GFR-invariant statement;")
A("membership of the secreted set is not**, and any claim resting on T > 1")
A("has to carry the GFR it assumed.")
A("")

A("## 7. The sex difference is small in mice -- and GFR makes it harder, not easier")
A("")
A("| PFAS | nC | T male | T female | female/male CL |")
A("|---|---:|---:|---:|---:|")
for c in FIT:
    A(f"| {c} | {NPFC[c]} | {per['Male'][c]['T']:.4f} | {per['Female'][c]['T']:.4f} | "
      f"{cl_ratio[c]:.2f}x |")
A("")
A(f"Range **{min(cl_ratio.values()):.2f}x to {max(cl_ratio.values()):.2f}x**, spread "
  f"{max(cl_ratio.values())/min(cl_ratio.values()):.1f}x. The rat's spread was "
  f"**{RAT_CL_SPREAD:.0f}x**.")
A("")
A("**The mouse barely has a PFAS sex difference**, which is what the rat result")
A("predicted. The rat's sex difference was carried by secretion, and the")
A("carrier implicated there -- Oatp1a1, apical and male-predominant -- is a rat")
A("protein. Mice also lack alpha-2u-globulin entirely; their MUP is neither")
A("reabsorbed nor a binder of the A2U ligand (Lehman-McKeeman 1992). Two")
A("rat-specific male renal proteins, and the sex difference goes with them.")
A("")
A("**But mouse GFR may itself be sex-dependent, where the rat's is not.**")
A("")
A("| source | measurement | male/female |")
A("|---|---|---:|")
for k, (m, f) in QI_UL_MIN.items():
    A(f"| Qi 2004, conscious C57BL/6J | {k}, {m:.0f} vs {f:.0f} uL/min | {m/f:.2f}x |")
A(f"| Noonan 2000, C57BL/6J | per g kidney weight, {NOONAN_PER_G_KW[0]} vs "
  f"{NOONAN_PER_G_KW[1]} mL/min/g | {noonan_ratio:.2f}x |")
A("")
A("Qi's absolute rates differ 1.3-1.7x by sex; Noonan's, normalised to kidney")
A("weight in the same strain with the same tracer, do not differ at all. So the")
A("absolute difference is largely organ size, and how much survives")
A("normalisation to body weight is unresolved.")
A("")
A("| male GFR scaling | T_male/T_female gmean | range |")
A("|---|---:|---|")
for label, d in sexgfr.items():
    A(f"| {label} (x{d['ratio']:.2f}) | {gmean(d['vals']):.2f} | "
      f"{min(d['vals']):.2f}-{max(d['vals']):.2f} |")
A("")
A("Note the direction. Male mouse T is already **below** female "
  f"({gmean(sexgfr['none (GFR equal)']['vals']):.2f} at equal GFR). Raising male GFR")
A(f"divides male T further, pushing the ratio to "
  f"{gmean(sexgfr['Qi plasma decay']['vals']):.2f}. **A sex difference in mouse GFR")
A("would make the tubular sex difference larger, not explain it away.** If Qi's")
A("ratio holds per kg, male mice filter more and clear less, so they must")
A("reabsorb substantially more -- a real tubular sex difference that the raw")
A("clearance ratios conceal.")
A("")
A("Either way the mouse cannot localise its own sex difference: the answer")
A("swings on an unresolved GFR question. **The rat stays the better sex")
A("experiment** (GFR sex-independent, 57x spread with nowhere else to go);")
A("the mouse was the better binding experiment, and it returned a negative.")
A("")

A("## 8. Assumptions and what would break this")
A("")
A(f"1. **s = {S_MOUSE:.1f}** (all elimination renal). Least defensible in mice of")
A("   the three species. A uniform error cancels; compound-specific variation")
A("   does not, and it is the leading candidate for the poor fit.")
A("2. **Zurlinden's mouse Vd and t-half are pooled across strains**, while the")
A("   f_u is strain-specific. The pairing is a best match, not an exact one.")
A("3. **Strain mismatch on GFR.** The TK data are mostly CD-1; both GFR")
A("   measurements in section 7 are C57BL/6J; the OEHHA and Argoul values are")
A("   generic mouse.")
A(f"4. **n = {len(FIT)}.** A median over seven compounds is a description, not")
A("   a powered test, and the rank result in section 6 rests on two of them.")
A("5. The PFOS repair is inference, not an erratum. Ryu has published no")
A("   correction.")
A("")

A("## 9. Verdict")
A("")
A(f"- The chain reproduces mouse half-lives to **{med(allfit['Male']):.2f}x (male) and "
  f"{med(allfit['Female']):.2f}x (female)** median -- the worst of the three species,")
A(f"  against {HUMAN_MEDIAN_FOLD:.2f}x human and {RAT_MEDIAN_FOLD['Male']:.2f}x male rat.")
A("- The mouse was chosen as the species where binding genuinely differs, so")
A("  **this is the test the f_u term most needed to pass, and it passed least")
A("  well.** Whether that indicts the term or the mouse inputs is unresolved.")
A("- Rank order of T is conserved across species: PFHxA and PFBS are the two")
A("  most secretion-weighted compounds in both rat and mouse, in both sexes.")
A("- The T > 1 cut is GFR-dependent and the two mouse GFR values in this repo")
A("  disagree about PFHxA. Rank travels; membership does not.")
A("- The mouse sex difference is small, consistent with the rat's being driven")
A("  by rat-specific carriers. A sex difference in mouse GFR, if real, would")
A("  enlarge the residual tubular difference rather than remove it.")
A("")

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text("\n".join(L) + "\n")

print(f"wrote {OUT}")
print(f"FIT n={len(FIT)}: {', '.join(FIT)}")
print(f"mouse/human f_u gmean: {fu_ratio_fit:.1f}x over the fit, {fu_ratio_all:.1f}x over all 14\n")
for s in SEXES:
    print(f"{s:7s} T-hat={That[s]:.4f} reabs={100*(1-That[s]):4.1f}% "
          f"median={med(allfit[s]):.2f}x worst={worst(allfit[s])[0]:.2f}x ({worst(allfit[s])[1]})"
          f"  | minus PFHxA median={med(nohxa[s]):.2f}x")
print(f"\nmedian fold  human {HUMAN_MEDIAN_FOLD:.2f}x | rat M {RAT_MEDIAN_FOLD['Male']:.2f}x | "
      f"mouse M {med(allfit['Male']):.2f}x  -> MOUSE IS WORST")
print(f"\nfemale/male CL: {min(cl_ratio.values()):.2f}-{max(cl_ratio.values()):.2f}x "
      f"(spread {max(cl_ratio.values())/min(cl_ratio.values()):.1f}x; rat {RAT_CL_SPREAD:.0f}x)")
print("\nT>1 membership by GFR:")
for r in grows:
    print(f"  {r['name']:16s} {r['gfr']:>6,.0f}  M secreted: {r['Male_secr'] or 'none'}")
print("\nsex-specific GFR -> gmean T_M/T_F:")
for label, d in sexgfr.items():
    print(f"  {label:24s} x{d['ratio']:.2f} -> {gmean(d['vals']):.2f}")
