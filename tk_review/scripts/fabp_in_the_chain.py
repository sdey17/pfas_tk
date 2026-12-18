"""Should the chain carry an L-FABP term beside albumin?

A fair question, and the standing one in this field. L-FABP is up to 5% of
liver cytosolic protein, binds PFAS at Kd 38-879 uM -- comparable to
albumin on a per-site basis -- and in vitro and docking work has made it
the leading candidate for the hepatic accumulation albumin does not
explain. This repository holds 180+ L-FABP binding rows across human, rat
and mouse. The ingredients for a two-protein model are present.

THE ANSWER IS NO, for three independent reasons, and they fail in
increasing order of how hard they are to argue with.

  1. WRONG COMPARTMENT. The f_u in this chain is the PLASMA free fraction
     -- the quantity that sets what the glomerulus can filter. L-FABP is
     cytosolic. Modaresi put it plainly: albumin "is secreted and
     extracellular, and spatially segregated from the cytosolic FABPs".
     Adding a cytosolic protein to a plasma free-fraction term is a
     category error, not a refinement.

  2. IN VIVO NULL. Modaresi 2025 deleted L-FABP and I-FABP, globally and
     tissue-specifically, and measured PFOS over 65 days at three doses.
     Half-life, volume of distribution, clearance, tissue distribution and
     excretion were all unchanged. Section 2 below puts a number on how
     unchanged.

  3. DOUBLE COUNTING, which is the one that actually settles it. Wherever
     FABP could act, the model ALREADY uses a measured quantity that
     contains it. Rodent f_u is Ryu's whole-plasma measurement, so any
     plasma protein's contribution is inside it. Vd is measured, not
     modelled, so hepatic sequestration -- FABP's one physically coherent
     role -- is inside that. **There is no slot for an FABP term that is
     not already filled by a measurement.** This is the same argument that
     disposed of alpha-2u-globulin, and it generalises: a chain built on
     measured f_u and measured Vd cannot be improved by naming the
     proteins inside them.

THE ONE PLACE THE QUESTION IS LIVE. The HUMAN model does not use a
measured f_u. It computes one from albumin alone:

    fu_binding(chem) = 1 / (1 + 10**logK * 0.0383)

That is an albumin-only, computed quantity, so a second protein could in
principle be added to it. But the right repair is to use a measured
whole-plasma f_u, which Ryu provides for humans, rather than to add a
second modelled term -- and the second term would be a cytosolic protein
that is not in plasma to begin with.

Writes build/FABP_IN_THE_CHAIN.md.

Run from tk_review/ :  python3 -I scripts/fabp_in_the_chain.py
"""
import csv
import math
import pathlib
import statistics

HERE = pathlib.Path(__file__).resolve().parent
DB = HERE.parent / "db"
OUT = HERE.parent / "build" / "FABP_IN_THE_CHAIN.md"

# Modaresi 2025 Table 1, as extracted in db/knockout_and_massbalance.csv.
# dose -> {genotype: (t12, Vd, CL)}
MOD = {
    5.0: {"wild-type (L-FABP fl/fl)": (36, 571, 11.1),
          "L-FABP liv-/-": (35, 457, 9.2),
          "L-FABP int-/-": (43, 489, 8.0)},
    0.5: {"wild-type": (47, 740, 11.3),
          "L-FABP-/-": (50, 545, 7.9),
          "I-FABP-/-": (49, 769, 11.4)},
    0.1: {"wild-type": (75, 662, 8.8),
          "L-FABP-/-": (72, 560, 5.7),
          "I-FABP-/-": (84, 802, 7.6)},
}
PARAM = ("t1/2", "Vd/F", "CL/F")


def wt_key(d):
    return next(k for k in MOD[d] if k.startswith("wild-type"))


# ---------------------------------------------------------------------------
# 1. How big is the genotype effect, against the dose effect?
# ---------------------------------------------------------------------------
geno_folds = {p: [] for p in PARAM}
rows_geno = []
for dose in sorted(MOD, reverse=True):
    wt = MOD[dose][wt_key(dose)]
    for geno, vals in MOD[dose].items():
        if geno == wt_key(dose):
            continue
        fold = [max(v / w, w / v) for v, w in zip(vals, wt)]
        for p, f in zip(PARAM, fold):
            geno_folds[p].append(f)
        rows_geno.append((dose, geno, fold))

# Dose effect: wild-type only, extreme vs extreme.
wt_hi = MOD[5.0][wt_key(5.0)]
wt_lo = MOD[0.1][wt_key(0.1)]
dose_fold = [max(a / b, b / a) for a, b in zip(wt_lo, wt_hi)]

max_geno = {p: max(v) for p, v in geno_folds.items()}
med_geno = {p: statistics.median(v) for p, v in geno_folds.items()}


# ---------------------------------------------------------------------------
# 2. What binding data exists, and what it would cost to use it
# ---------------------------------------------------------------------------
fabp_rows, fabp_species = 0, {}
for r in csv.DictReader((DB / "protein_binding.csv").open()):
    if "fabp" in r["protein"].lower():
        fabp_rows += 1
        fabp_species[r["protein_species"]] = fabp_species.get(
            r["protein_species"], 0) + 1


# ---------------------------------------------------------------------------
# WRITE
# ---------------------------------------------------------------------------
L = []
A = L.append

A("# Should the chain carry an L-FABP term beside albumin?")
A("")
A("<!-- generated by scripts/fabp_in_the_chain.py -- do not edit by hand -->")
A("")
A("**Short answer: no, and the reason is not that FABP binding is weak.**")
A("It is that every place FABP could act is already occupied by a measured")
A("quantity.")
A("")

A("## 1. Why it is a fair question")
A("")
A("L-FABP is a serious candidate, not a straw man:")
A("")
A("- it is **up to 5% of total liver cytosolic protein** (Modaresi 2025)")
A("- it binds PFAS at **Kd 38-879 uM**, which Modaresi describe as "
  "\"comparably strong\" to albumin")
A("- PFOS shows the strongest association of the PFAS tested")
A(f"- this repository already holds **{fabp_rows} FABP binding rows** across "
  f"{', '.join(f'{k} ({v})' for k, v in sorted(fabp_species.items()) if k)[:120]}")
A("- Han 2021 (doi:10.1021/acs.est.1c00509) reports **interspecies "
  "variation** in L-FABP/PFOS binding, which is exactly the kind of thing "
  "that could explain a species difference albumin cannot")
A("")
A("So the ingredients for a two-protein model are present, and the "
  "motivation is real.")
A("")

A("## 2. The in vivo test says no, and says it loudly")
A("")
A("Modaresi et al. 2025 (doi:10.1021/acs.chemrestox.5c00199) deleted L-FABP")
A("and I-FABP -- globally and tissue-specifically -- and followed PFOS for")
A("65 days at three doses. Fold difference against the matched wild-type:")
A("")
A("| dose (mg/kg) | genotype | t1/2 | Vd/F | CL/F |")
A("|---|---|---:|---:|---:|")
for dose, geno, fold in rows_geno:
    A(f"| {dose} | {geno} | {fold[0]:.2f}x | {fold[1]:.2f}x | {fold[2]:.2f}x |")
A("")
A("Median genotype effect: " + ", ".join(
    f"**{med_geno[p]:.2f}x** ({p})" for p in PARAM) + ".")
A("Largest anywhere: " + ", ".join(
    f"{max_geno[p]:.2f}x ({p})" for p in PARAM) + ".")
A("")
A("**Now compare that to simply changing the dose.** Wild-type mice, "
  "0.1 mg/kg against 5 mg/kg:")
A("")
A("| | t1/2 | Vd/F | CL/F |")
A("|---|---:|---:|---:|")
A(f"| 5 mg/kg (wild-type) | {wt_hi[0]} d | {wt_hi[1]} mL/kg | {wt_hi[2]} mL/kg/d |")
A(f"| 0.1 mg/kg (wild-type) | {wt_lo[0]} d | {wt_lo[1]} mL/kg | {wt_lo[2]} mL/kg/d |")
A(f"| **fold** | **{dose_fold[0]:.2f}x** | {dose_fold[1]:.2f}x | {dose_fold[2]:.2f}x |")
A("")
A(f"**Deleting the protein moves the half-life {med_geno['t1/2']:.2f}x. "
  f"Changing the dose moves it {dose_fold[0]:.2f}x.** The intervention that "
  "removes the candidate mechanism entirely does less to the half-life than "
  "an experimental choice nobody considers mechanistic.")
A("")
A("Being precise about the other two columns: the genotype folds for Vd/F "
  f"({med_geno['Vd/F']:.2f}x) and CL/F ({med_geno['CL/F']:.2f}x) are NOT "
  f"smaller than the corresponding dose folds ({dose_fold[1]:.2f}x and "
  f"{dose_fold[2]:.2f}x) -- the clean contrast holds for half-life only. "
  "But both sit inside the reported dispersions (CL/F wild-type is "
  "11.1 +/- 2.7 against L-FABP-/- 7.9 +/- 1.9 at 0.5 mg/kg), and Modaresi's "
  "two-way ANOVA with Tukey correction finds no significant difference at "
  "any dose for any parameter. These folds are noise, not a small effect, "
  "and the honest statement is a null rather than a bound.")
A("")

A("## 3. Wrong compartment")
A("")
A("The $f_u$ in this chain is the **plasma** free fraction -- the quantity")
A("that sets what the glomerulus can filter. L-FABP is **cytosolic**.")
A("Modaresi put it plainly, and it is worth quoting because it is the whole")
A("objection in one sentence:")
A("")
A("> *\"because albumin is secreted and extracellular, and spatially")
A("> segregated from the cytosolic FABPs\"*")
A("")
A("Adding a cytosolic protein to a plasma free-fraction term is a category")
A("error rather than a refinement. The two proteins are not competing for")
A("the same ligand pool in the same compartment.")
A("")

A("## 4. The argument that actually settles it: double counting")
A("")
A("Grant everything -- that FABP binds PFAS tightly, varies between species,")
A("and sequesters PFAS in liver. Ask where in the chain that effect would")
A("enter.")
A("")
A("| term | what FABP would do | what the model already uses |")
A("|---|---|---|")
A("| $f_u$ (rodent) | add plasma binding | **Ryu's measured whole-plasma "
  "$f_u$** -- every plasma protein's contribution is already inside it |")
A("| $V_d$ | hepatic sequestration raises the volume | **measured $V_d$** -- "
  "Zurlinden, Fujii, Ohmori. Sequestration is already inside it |")
A("| $T$ | nothing; FABP is not a tubular process | fitted |")
A("")
A("**There is no slot for an FABP term that is not already filled by a")
A("measurement.** Adding one would not refine the chain, it would count the")
A("same physical effect twice.")
A("")
A("This is the same argument that disposed of alpha-2u-globulin")
A("(`build/A2U_GLOBULIN.md`), and it generalises: **a chain built on a")
A("measured free fraction and a measured volume cannot be improved by naming")
A("the proteins inside them.** It can only be improved by better")
A("measurements of those two quantities, or by a better treatment of the one")
A("term that is fitted rather than measured.")
A("")

A("## 5. The one place the question is live")
A("")
A("The **human** model does not use a measured $f_u$. It computes one from")
A("albumin alone (`scripts/build_two_model_notebook.py`):")
A("")
A("```python")
A("def fu_binding(chem):")
A("    return 1.0 / (1.0 + 10 ** LOGK[chem] * C_ALB_KG_L)   # 0.0383 kg/L")
A("```")
A("")
A("That is albumin-only and modelled, so a second protein term could in")
A("principle be added. Two reasons not to make it FABP:")
A("")
A("1. **The repair is a measurement, not a second model term.** Ryu reports")
A("   measured human whole-plasma $f_u$ for all 14 compounds. Swapping the")
A("   computed value for the measured one fixes the same problem without")
A("   adding a parameter, and this report already runs that comparison.")
A("2. **FABP still is not in plasma.** Section 3 applies to the human model")
A("   exactly as it does to the rodent ones.")
A("")

A("## 6. Parameter economy, for completeness")
A("")
A("The chain has **one** free parameter, $\\hat T$, fitted on 8-11 compounds.")
A("An FABP term would add a dissociation constant and a concentration per")
A("species and per tissue, all of them to be taken from in vitro work whose")
A("in vivo relevance section 2 refutes. The fit would improve because any")
A("model improves when given parameters; it would not mean anything.")
A("")

A("## 7. What the two knockouts establish together")
A("")
A("| | intervention | t1/2 / Vd / CL | distribution |")
A("|---|---|---|---|")
A("| Modaresi 2025 | delete L-FABP and I-FABP | **unchanged** | unchanged |")
A("| Kaye 2025 | delete albumin | not reported | **plasma down, liver up** |")
A("")
A("Delete the intracellular binder and nothing moves. Delete the plasma")
A("binder and the plasma reservoir collapses while tissue load rises. That")
A("is a dissociation, not two correlations, and it is the strongest")
A("available evidence that the plasma protein is the one governing")
A("retention.")
A("")
A("**Use albumin. Do not add FABP.** Not because FABP does nothing, but")
A("because whatever it does is already inside the measured volume of")
A("distribution, and because in vivo it does not appear to do much.")
A("")

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text("\n".join(L) + "\n")

print(f"wrote {OUT}")
print()
print("GENOTYPE EFFECT (FABP knockout vs wild-type), median fold:")
for p in PARAM:
    print(f"  {p:6s} {med_geno[p]:.2f}x   (largest anywhere {max_geno[p]:.2f}x)")
print()
print("DOSE EFFECT (wild-type, 0.1 vs 5 mg/kg), fold:")
for p, f in zip(PARAM, dose_fold):
    print(f"  {p:6s} {f:.2f}x")
print()
print(f"=> deleting the protein moves t1/2 {med_geno['t1/2']:.2f}x;")
print(f"   changing the dose moves it {dose_fold[0]:.2f}x.")
print()
print(f"FABP binding rows already in db/protein_binding.csv: {fabp_rows}")
print("VERDICT: albumin only. No slot for FABP that a measurement does not fill.")
