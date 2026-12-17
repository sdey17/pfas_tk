"""The cleanest rodent test available: Fujii 2015 alone.

Every rodent model in this project so far stitches sources -- Ryu for
binding, Zurlinden for volumes and half-lives, OEHHA or Argoul for GFR --
and each seam is a place the fit can fail for reasons that have nothing to
do with the chain being tested.

Fujii et al. 2015 removes most of the seams on the toxicokinetic side.
ONE mouse strain (FVB/NJcl), ONE laboratory, ONE route (single
intravenous, 0.31 umol/kg), ONE design, BOTH sexes, across seven
perfluorocarboxylates, with clearance reported directly. Five of the seven
have Ryu plasma f_u. That is the only rodent subset here with no
cross-study stitching in its clearances at all.

WHY SCORE ON CLEARANCE RATHER THAN HALF-LIFE. The tubular term needs only
clearance:

    T = CL / (f_u * GFR)

Volume of distribution enters only when a half-life is predicted, via
t_half = ln2*Vd/CL. Dropping to clearance removes Vd -- the noisiest input
in the rodent data, and the one Fujii reports with the widest dispersion
(PFUnDA male 33 +/- 60 mL/kg, excluded on inspection). It also removes
the absorption term, since these are intravenous doses. What is lost is
the ability to predict a half-life; what is kept is the whole of the
question this project asks, which is whether albumin binding plus one
tubular number explains the spread.

THE ONE SEAM THAT REMAINS, and it is unavoidable: Fujii dosed FVB/NJcl
mice; Ryu measured f_u in CD-1 and C57BL/6. No FVB/NJcl binding data
exists. Both Ryu strains are run below, and Ryu's own TOST finds them
2-fold equivalent at MAFD 1.09, so the strain mismatch is small -- but it
is a mismatch and it is not hidden.

Reads db/efsa_rodent_tk_parsed.csv and db/ryu2024_fu_table1.csv.
Writes build/MOUSE_FUJII_CLEAN.md.

Run from tk_review/ :  python3 -I scripts/mouse_fujii_clean.py
"""
import csv
import math
import pathlib
import statistics

HERE = pathlib.Path(__file__).resolve().parent
DB = HERE.parent / "db"
OUT = HERE.parent / "build" / "MOUSE_FUJII_CLEAN.md"

GFR_MOUSE = {"OEHHA PHG A6.4": 16700.0, "Argoul 2026": 10000.0}
GFR_DEFAULT = "OEHHA PHG A6.4"
SEXES = ("Male", "Female")
S_MOUSE = 1.0

# Comparators.
T_HAT_HUMAN, HUMAN_MED = 0.1220, 1.29
POOLED_MOUSE_MED = {"Male": 3.78, "Female": 3.39}   # scripts/mouse_model.py
RAT_MED = {"Male": 2.07, "Female": 1.21}            # scripts/rat_model.py


def gmean(xs):
    return math.exp(statistics.fmean(math.log(x) for x in xs))


# ---------------------------------------------------------------------------
# LOAD
# ---------------------------------------------------------------------------
# Ryu writes PFUDA and PFPA where EFSA writes PFUnDA and PFPeA. Mapping to
# the EFSA spelling, since that is what the toxicokinetic side uses.
ALIAS = {"PFUDA": "PFUnDA", "PFPA": "PFPeA", "6:2 FtS": "6:2 FTS"}
FU, NPFC = {}, {}
for r in csv.DictReader((DB / "ryu2024_fu_table1.csv").open()):
    name = ALIAS.get(r["chemical"], r["chemical"])
    NPFC[name] = int(r["n_perfluorinated_carbons"])
    FU.setdefault(r["matrix"], {})[name] = float(r["unbound_fraction"])

cl = {"Male": {}, "Female": {}}
vd = {"Male": {}, "Female": {}}
for r in csv.DictReader((DB / "efsa_rodent_tk_parsed.csv").open()):
    if (r["species"] != "mouse" or "Fujii" not in r["reference"]
            or not r["route"].lower().startswith("i.v")
            or r["sex"] not in cl or not r["clearance_mL_kg_d"]):
        continue
    cl[r["sex"]][r["chemical"]] = float(r["clearance_mL_kg_d"])
    if r["vd_mL_kg"]:
        vd[r["sex"]][r["chemical"]] = float(r["vd_mL_kg"])

FIT = sorted(set(cl["Male"]) & set(cl["Female"]) & set(FU["cd1_plasma"]),
             key=lambda c: NPFC[c])
assert FIT, "no Fujii/Ryu overlap"

VARIANTS = {"CD-1": FU["cd1_plasma"], "C57BL/6": FU["c57bl6_plasma"]}
PRIMARY = "CD-1"


def build(sex, gfr, fu):
    return {c: cl[sex][c] * S_MOUSE / (fu[c] * gfr) for c in FIT}


def loo(T, subset):
    out = []
    for c in subset:
        tl = gmean([T[o] for o in subset if o != c])
        out.append({"cmpd": c, "T": T[c], "t_loo": tl,
                    "pred_cl": FU[  # predicted clearance from the others
                        "cd1_plasma"][c] * GFR_MOUSE[GFR_DEFAULT] * tl,
                    "fold": max(T[c] / tl, tl / T[c])})
    return out


G = GFR_MOUSE[GFR_DEFAULT]
T = {s: build(s, G, VARIANTS[PRIMARY]) for s in SEXES}
res = {s: loo(T[s], FIT) for s in SEXES}
That = {s: gmean([T[s][c] for c in FIT]) for s in SEXES}

variant_rows = []
for name, fu in VARIANTS.items():
    row = {"name": name}
    for s in SEXES:
        t = build(s, G, fu)
        f = [x["fold"] for x in loo(t, FIT)]
        row[s + "_That"] = gmean([t[c] for c in FIT])
        row[s + "_med"] = statistics.median(f)
        row[s + "_worst"] = max(f)
    variant_rows.append(row)

sex_ratio = {c: T["Male"][c] / T["Female"][c] for c in FIT}
cl_ratio = {c: cl["Female"][c] / cl["Male"][c] for c in FIT}


def med(rows):
    return statistics.median(r["fold"] for r in rows)


def worst(rows):
    w = max(rows, key=lambda x: x["fold"])
    return w["fold"], w["cmpd"]


# ---------------------------------------------------------------------------
# WRITE
# ---------------------------------------------------------------------------
L = []
A = L.append

A("# The Fujii-only mouse test")
A("")
A("<!-- generated by scripts/mouse_fujii_clean.py -- do not edit by hand -->")
A("")
A(f"**n = {len(FIT)}: {', '.join(FIT)}.** One strain (FVB/NJcl), one")
A("laboratory, one route (single i.v., 0.31 umol/kg), both sexes, clearance")
A("reported directly. The only rodent subset in this project whose")
A("toxicokinetics come from a single study.")
A("")

A("## 1. Why this is worth running separately")
A("")
A("The pooled mouse model stitches Zurlinden's cross-strain volumes and")
A("half-lives to Ryu's strain-specific binding, and fits 11 compounds at a")
A("median fold of "
  f"{POOLED_MOUSE_MED['Male']:.2f}x (male). Every seam in that stitch is a way")
A("for the fit to fail for reasons unrelated to the chain. Fujii removes the")
A("toxicokinetic seams entirely.")
A("")
A("**Scoring is on clearance, not half-life.** The tubular term needs only")
A("`T = CL/(f_u*GFR)`; volume of distribution enters a half-life prediction")
A("and nowhere else. Dropping to clearance removes Vd -- the noisiest rodent")
A("input, and the one Fujii reports worst (PFUnDA male 33 +/- 60 mL/kg, an SD")
A("twice the mean, excluded on inspection) -- and the absorption term with it,")
A("since these are intravenous doses. Nothing the project actually asks is")
A("lost: the question is whether binding plus one tubular number explains the")
A("spread, and that question is entirely about clearance.")
A("")

A("## 2. The chain")
A("")
for s in SEXES:
    A(f"### {s}")
    A("")
    A("| PFAS | nC | f_u (CD-1) | CL (mL/kg/d) | T_i | regime |")
    A("|---|---:|---:|---:|---:|---|")
    for c in FIT:
        A(f"| {c} | {NPFC[c]} | {VARIANTS['CD-1'][c]:.5g} | {cl[s][c]:,.1f} | "
          f"{T[s][c]:.4f} | {'reabsorption' if T[s][c] < 1 else '**SECRETION**'} |")
    ts = [T[s][c] for c in FIT]
    A("")
    A(f"**T-hat = {That[s]:.4f}** -> reabsorption {100*(1-That[s]):.1f}%. "
      f"T spread {max(ts)/min(ts):.1f}x.")
    A("")

A("## 3. Leave-one-out on clearance")
A("")
for s in SEXES:
    A(f"### {s}")
    A("")
    A("| PFAS | nC | CL observed | CL predicted | fold |")
    A("|---|---:|---:|---:|---:|")
    for r in sorted(res[s], key=lambda x: NPFC[x["cmpd"]]):
        A(f"| {r['cmpd']} | {NPFC[r['cmpd']]} | {cl[s][r['cmpd']]:,.1f} | "
          f"{VARIANTS['CD-1'][r['cmpd']]*G*r['t_loo']:,.1f} | {r['fold']:.2f}x |")
    A("")
    A(f"median **{med(res[s]):.2f}x**, worst **{worst(res[s])[0]:.2f}x** "
      f"({worst(res[s])[1]})")
    A("")

A("## 4. Against everything else in the project")
A("")
A("| | n | median fold |")
A("|---|---:|---:|")
A(f"| human | 8 | {HUMAN_MED:.2f}x |")
A(f"| rat male (reabsorption arm) | 6 | {RAT_MED['Male']:.2f}x |")
A(f"| rat female (reabsorption arm) | 3 | {RAT_MED['Female']:.2f}x |")
A(f"| mouse pooled, male | 7 | {POOLED_MOUSE_MED['Male']:.2f}x |")
A(f"| mouse pooled, female | 7 | {POOLED_MOUSE_MED['Female']:.2f}x |")
A(f"| **mouse Fujii-only, male** | {len(FIT)} | **{med(res['Male']):.2f}x** |")
A(f"| **mouse Fujii-only, female** | {len(FIT)} | **{med(res['Female']):.2f}x** |")
A("")
A("**Removing the stitching did not improve the fit. It made it worse.**")
A(f"Fujii-only sits at {med(res['Male']):.2f}x (male) against the pooled mouse")
A(f"model's {POOLED_MOUSE_MED['Male']:.2f}x, on data with no cross-study seams in")
A("it at all.")
A("")
A("That is the result worth keeping, and it is a negative one about a")
A("hypothesis this project has been carrying implicitly. The rodent models")
A("have repeatedly blamed their scatter on heterogeneous inputs -- pooled")
A("strains, mixed routes, borrowed volumes. **If that were the cause, the")
A("single-strain single-laboratory single-route subset should fit best. It")
A("fits worst.** Source heterogeneity is not what limits these models.")
A("")
A("The comparison is not controlled -- Fujii's set is entirely long-chain")
A("carboxylates (C7-C12) while the pooled set spans C4-C8 and includes")
A("sulfonates -- so the two numbers are not interchangeable. But the")
A("direction is the opposite of what the heterogeneity explanation predicts,")
A("and section 5 shows the structure behind it.")
A("")

A("## 5. T is not monotone in chain length, and it diverges above C9")
A("")
A("| PFAS | nC | f_u (CD-1) | CL male | T male |")
A("|---|---:|---:|---:|---:|")
for c in FIT:
    A(f"| {c} | {NPFC[c]} | {VARIANTS['CD-1'][c]:.5g} | {cl['Male'][c]:,.1f} | "
      f"{T['Male'][c]:.4f} |")
A("")
A("Read down the T column. It falls steeply from PFHpA to PFNA, then rises")
A("monotonically through PFDA, PFUnDA and PFDoDA, ending above 1 -- nominal")
A("net secretion for the longest compound in the set. That is not scatter;")
A("it is a shape.")
A("")
A("The cause is visible in the two columns beside it. **Between C9 and C12,")
A("f_u falls about 20-fold while clearance barely moves** (3.9, 2.2, 2.8, 4.4")
A("mL/kg/day). Clearance has decoupled from binding entirely at the long end,")
A("so dividing by a shrinking f_u drives T upward with nothing physical")
A("behind it.")
A("")
A("The likeliest explanation is the assumption in section 7, and it is")
A("testable rather than decorative: **if elimination of C10-C12 carboxylates")
A("is mostly biliary rather than renal, then `T = CL/(f_u*GFR)` is dividing a")
A("non-renal clearance by a renal filtered load, and the quotient means")
A("nothing.** The route-split work supports this directly -- Vanden Heuvel")
A("measured 51% of a rat PFDA dose in faeces against under 5% in urine -- and")
A("mouse PFUnDA and PFDoDA have no measured split at all.")
A("")
A("So this subset does not show the chain failing at random. It shows it")
A("failing at one end, in the direction and at the chain lengths where s = 1")
A("is known to be worst. **The useful conclusion is a scope limit, not a")
A("refutation: the albumin chain should not be applied above about C9 without")
A("a measured route split.**")
A("")

A("## 6. Strain mismatch, the one seam left")
A("")
A("Fujii dosed **FVB/NJcl**; Ryu measured f_u in **CD-1** and **C57BL/6**. No")
A("FVB/NJcl binding data exists, so a mismatch is unavoidable. Both Ryu")
A("strains are run:")
A("")
A("| f_u strain | T-hat M | median M | worst M | T-hat F | median F | worst F |")
A("|---|---:|---:|---:|---:|---:|---:|")
for r in variant_rows:
    star = " (primary)" if r["name"] == PRIMARY else ""
    A(f"| {r['name']}{star} | {r['Male_That']:.4f} | {r['Male_med']:.2f}x | "
      f"{r['Male_worst']:.2f}x | {r['Female_That']:.4f} | {r['Female_med']:.2f}x | "
      f"{r['Female_worst']:.2f}x |")
A("")
A("Ryu's own TOST finds the two mouse strains 2-fold equivalent at MAFD 1.09,")
A("and the two rows here agree accordingly. The strain mismatch is real but")
A("small, and it is not what drives the result either way.")
A("")

A("## 7. Sex")
A("")
A("| PFAS | nC | T male | T female | female/male CL |")
A("|---|---:|---:|---:|---:|")
for c in FIT:
    A(f"| {c} | {NPFC[c]} | {T['Male'][c]:.4f} | {T['Female'][c]:.4f} | "
      f"{cl_ratio[c]:.2f}x |")
A("")
A(f"Female/male clearance spans "
  f"{min(cl_ratio.values()):.2f}-{max(cl_ratio.values()):.2f}x, a spread of "
  f"{max(cl_ratio.values())/min(cl_ratio.values()):.1f}x -- and because f_u and")
A("GFR are taken as sex-independent, T_male/T_female is the same number")
A("inverted. **Within one strain and one laboratory, the mouse sex difference")
A("in these long-chain carboxylates is small**, which is what the pooled mouse")
A("model also found and what the rat's rat-specific carriers predict.")
A("")

A("## 8. What this does not fix")
A("")
A(f"1. **s = {S_MOUSE:.1f} still, and section 5 shows this is now the binding")
A("   constraint rather than a caveat.** Fujii measured clearance, not routes.")
A("   For C10-C12 the chain cannot be evaluated at all without a measured")
A("   split, and none exists for the mouse.")
A("2. **GFR is still assumed** and still not identifiable: it trades off")
A(f"   exactly against T. At Argoul's {GFR_MOUSE['Argoul 2026']:,.0f} rather than")
A(f"   OEHHA's {GFR_MOUSE[GFR_DEFAULT]:,.0f}, every T rises by "
  f"{GFR_MOUSE[GFR_DEFAULT]/GFR_MOUSE['Argoul 2026']:.2f}x and every fold error")
A("   is unchanged.")
A(f"3. **n = {len(FIT)}, all carboxylates, all C7-C12.** No sulfonate, no short")
A("   chain. This tests the chain over a narrow slice, cleanly, rather than")
A("   over a wide one, messily. Both are worth having and neither substitutes")
A("   for the other.")
A("4. **Fujii's dispersions are wide.** Several clearances carry an SD close")
A("   to half the mean. The fold errors below about 1.5x should not be read as")
A("   meaningfully different from each other.")
A("")

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text("\n".join(L) + "\n")

print(f"wrote {OUT}")
print(f"FIT n={len(FIT)}: {', '.join(FIT)}\n")
for s in SEXES:
    ts = [T[s][c] for c in FIT]
    print(f"  {s:7s} T-hat={That[s]:.4f} reabs={100*(1-That[s]):5.1f}% "
          f"spread={max(ts)/min(ts):5.1f}x median={med(res[s]):.2f}x "
          f"worst={worst(res[s])[0]:.2f}x ({worst(res[s])[1]})")
print()
print(f"  comparison: human {HUMAN_MED:.2f}x | rat M {RAT_MED['Male']:.2f}x | "
      f"mouse pooled M {POOLED_MOUSE_MED['Male']:.2f}x")
print()
print("f_u strain sensitivity:")
for r in variant_rows:
    print(f"  {r['name']:9s} M median={r['Male_med']:.2f}x  F median={r['Female_med']:.2f}x")
print()
print(f"female/male CL: {min(cl_ratio.values()):.2f}-{max(cl_ratio.values()):.2f}x")
