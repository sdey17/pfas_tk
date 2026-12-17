"""Does rat alpha-2u-globulin break the albumin model before we build it?

THE WORRY, and it is a reasonable one. Every term in this project's chain

    t_half = ln2 * Vd / (f_u * GFR * T)

assumes ONE protein matters: albumin. Rats break that assumption in a way
humans do not. Adult male rats synthesise alpha-2u-globulin (A2U), pour it
into the blood, filter it freely at the glomerulus, and excrete roughly
half of the filtered load -- it is the single largest protein in male rat
urine. A2U binds small hydrophobic anions. PFOA is a small hydrophobic
anion. And A2U is MALE-SPECIFIC, which is exactly the axis a sex-stratified
rat model is built on. If PFOA rides on A2U, a sex-split rat model would be
measuring A2U, not albumin, and would not transfer to humans at all, since
humans have no A2U.

Han et al. 2004 (Drug Chem Toxicol 27:341, doi:10.1081/dct-200039725)
measured the binding directly. This file re-does their arithmetic with the
project's own f_u data, and pushes it further than they did.

THE ANSWER IS NO, and for a better reason than Han gave. Han argued the
binding is too weak. That argument is only as good as their Kd, and their
Kd is ~200x weaker than modern equilibrium dialysis gives for the SAME
ligand on rat albumin, so it cannot carry the conclusion on its own.

The structural argument does carry it. A2U is an EXCRETED protein. Rats
reabsorb ~60% of the filtered A2U load; they reabsorb ~98% of filtered
PFOA. So PFOA that binds A2U in the tubular lumen moves from a 98%-return
pathway onto a 60%-return pathway. A2U is an escape hatch, not a trap.
Binding to it makes male rats clear PFOA FASTER -- by 1.1x if Han's Kd is
right, by 11x if the recalibrated Kd is right. Male rats clear PFOA ~100x
SLOWER than females.

The sign is wrong across the whole 220-fold Kd uncertainty. No value of
the one unknown parameter rescues the mechanism, so the mechanism is dead
without having to settle the parameter. The sex difference stays where
Kobayashi and Kudo put it: OAT2/OAT3.

Writes build/A2U_GLOBULIN.md.

Run from tk_review/ :  python3 -I scripts/a2u_globulin_check.py
"""
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT = HERE.parent / "build" / "A2U_GLOBULIN.md"

# ---------------------------------------------------------------------------
# MEASURED INPUTS.  Every number here is from a named source.  Nothing in
# this file is tuned; the whole point is that the conclusion survives the
# full spread of the uncertain ones.
# ---------------------------------------------------------------------------

# Han et al. 2004, Drug Chem Toxicol 27:341.  Fluorescence competitive
# binding (DAUDA displacement), 25 C, PBS pH 7.4.
KD_A2UL_HAN = 1500.0    # uM.  "IC50 of PFOA ~1.5 mM, yielding a Kd of
                        # approximately 1.5 mM" (p.353)
KD_A2UK_HAN = 2000.0    # uM.  "IC50 of PFOA is greater than 2 mM" (p.353)
                        # -> a LOWER bound on Kd; the true value is weaker.
MW_A2UL = 18700.0       # Da (p.343)

# Han et al. 2003, Chem Res Toxicol 16:775 -- same lab, same technique,
# cited inside the 2004 paper (p.356) as the albumin comparator.
KD_RSA_HAN = 300.0      # uM ("Kd ~ 0.3 x 10-3 M")

# Nagahori et al. 2001, quoted by Han 2004 p.356.
A2UL_SERUM_HAN = 2.7    # uM ("~50 ug/mL ... or 2.7 uM")
ALB_PLASMA_HAN = 600.0  # uM ("plasma concentration of serum albumin ~600 uM")

# Lehman-McKeeman & Caudill 1992, Toxicol Appl Pharmacol 112:214,
# doi:10.1016/0041-008x(92)90190-4.  Measured, not assumed.
A2U_EXCRETED_MG_D = 12.24   # mg/day, male F344 rat
A2U_FRAC_REABSORBED = 0.60  # "rats reabsorbed about 60% of the total
                            # filtered load of alpha 2u-globulin"
MUP_EXCRETED_MG_D = 14.88   # mg/day, male B6C3F1 mouse (mouse urinary
                            # protein -- a different protein)
MUP_FRAC_REABSORBED = 0.0   # "MUP was not reabsorbed by the mouse kidney"

# Lehman-McKeeman & Caudill 1994, Fundam Appl Toxicol 23:562,
# doi:10.1006/faat.1994.1141.
A2U_MG_PER_KG_D = 48.0      # mg/kg/day in adult male rats (11.9 mg/day)

# Ryu et al. 2024, Toxics 12:253, doi:10.3390/toxics12040253.
# Presaturation equilibrium dialysis, pooled plasma.
FU_PFOA_RAT_PLASMA = 0.00298
ALB_RAT_G_DL = 3.0
MW_ALBUMIN = 66500.0

# Physiology carried as RANGES because they are the soft numbers.
URINE_ML_KG_D = (40.0, 80.0)   # adult rat daily urine output
PT_CONCENTRATION = 3.0          # TF/P for a non-reabsorbed solute by the
                                # end of the proximal tubule (~2/3 of
                                # filtered water reabsorbed).  This is where
                                # A2U endocytosis happens.
R_PASSIVE_MALE = 0.98           # baseline fractional PFOA reabsorption in
                                # male rat, from this project's own chain

# Observed sex difference in rat PFOA half-life (Han 2004 p.342, citing
# Butenhoff 2002 / Ohmori 2003 / Vanden Heuvel 1991):
# male 5.6-15 d, female 1-2 h.
T_MALE_D = (5.6, 15.0)
T_FEMALE_H = (1.0, 2.0)


def fmt(x, n=3):
    return f"{x:,.{n}f}"


# ---------------------------------------------------------------------------
# 1.  Calibrate the Kd scale.  Han's absolute numbers cannot be used as-is.
# ---------------------------------------------------------------------------
alb_rat_uM = (ALB_RAT_G_DL * 10.0) / MW_ALBUMIN * 1e6
bound_over_free_ryu = (1.0 - FU_PFOA_RAT_PLASMA) / FU_PFOA_RAT_PLASMA
kd_rsa_ryu = alb_rat_uM / bound_over_free_ryu
kd_discrepancy = KD_RSA_HAN / kd_rsa_ryu

# What transfers between the two scales is Han's INTERNAL ratio: A2U binds
# PFOA this many times more weakly than rat albumin does, in one lab, one
# method, one day.
a2u_over_alb_affinity = KD_A2UL_HAN / KD_RSA_HAN
kd_a2u_recal = kd_rsa_ryu * a2u_over_alb_affinity


# ---------------------------------------------------------------------------
# 2.  Compartment concentrations of A2U.
# ---------------------------------------------------------------------------
# (a) plasma -- two independent estimates, kept apart rather than averaged.
a2u_plasma_nagahori = A2UL_SERUM_HAN
# back-calculated from the measured excretion and reabsorption:
#   filtered = excreted / (1 - reabsorbed);  [plasma] = filtered / GFR
GFR_RAT_ML_KG_D = (7920.0, 14400.0)   # db/gfr_sensitivity.csv, full span
filtered_mg_kg_d = A2U_MG_PER_KG_D / (1.0 - A2U_FRAC_REABSORBED)
a2u_plasma_backcalc = tuple(
    filtered_mg_kg_d / (g / 1000.0) / MW_A2UL * 1e3 for g in GFR_RAT_ML_KG_D
)   # mg/kg/d / (L/kg/d) = mg/L ; /MW *1e3 -> uM

# (b) final urine, from the measured daily excretion
a2u_urine_uM = tuple(
    A2U_MG_PER_KG_D / (v / 1000.0) / MW_A2UL * 1e3 for v in URINE_ML_KG_D
)

# (c) proximal tubule lumen -- the only compartment that matters, because
# that is where A2U is endocytosed.  Starts at the plasma value (A2U is
# freely filtered) and concentrates with water reabsorption.
a2u_pt_low = min(a2u_plasma_backcalc) * PT_CONCENTRATION
a2u_pt_high = a2u_plasma_nagahori * PT_CONCENTRATION


# ---------------------------------------------------------------------------
# 3.  THE SIGN TEST.  Does A2U retain PFOA or flush it?
# ---------------------------------------------------------------------------
def net_reabsorption(a2u_uM, kd_uM, r_protein=A2U_FRAC_REABSORBED,
                     r_passive=R_PASSIVE_MALE):
    """Fraction of filtered PFOA returned to blood when a fraction of it
    travels bound to a protein that is itself only partly reabsorbed."""
    f_bound = a2u_uM / (a2u_uM + kd_uM)
    return f_bound, f_bound * r_protein + (1.0 - f_bound) * r_passive


scenarios = []
for kd_label, kd in (("Han 2004 as published", KD_A2UL_HAN),
                     ("recalibrated to Ryu's dialysis", kd_a2u_recal)):
    for conc_label, a2u in (("PT start", a2u_pt_low / PT_CONCENTRATION),
                            ("PT end", a2u_pt_high)):
        fb, rnet = net_reabsorption(a2u, kd)
        cl_ratio = (1.0 - rnet) / (1.0 - R_PASSIVE_MALE)
        scenarios.append((kd_label, kd, conc_label, a2u, fb, rnet, cl_ratio))

cl_ratios = [s[6] for s in scenarios]
sex_fold_low = (min(T_MALE_D) * 24.0) / max(T_FEMALE_H)
sex_fold_high = (max(T_MALE_D) * 24.0) / min(T_FEMALE_H)


# ---------------------------------------------------------------------------
# 4.  Does A2U perturb PLASMA f_u, the number the model actually consumes?
# ---------------------------------------------------------------------------
bf_alb = alb_rat_uM / kd_rsa_ryu
bf_a2u = a2u_plasma_nagahori / kd_a2u_recal       # the generous case
a2u_share_of_binding = bf_a2u / (bf_alb + bf_a2u)
fu_without = 1.0 / (1.0 + bf_alb)
fu_with = 1.0 / (1.0 + bf_alb + bf_a2u)


# ---------------------------------------------------------------------------
# WRITE
# ---------------------------------------------------------------------------
L = []
A = L.append

A("# Does alpha-2u-globulin break the rat model?")
A("")
A("<!-- generated by scripts/a2u_globulin_check.py -- do not edit by hand -->")
A("")
A("**Short answer: no, and the reason is structural rather than numerical.**")
A("A2U is a protein the rat kidney throws away. PFOA bound to it gets thrown")
A("away too. Binding to A2U speeds male rats up; male rats are slow.")
A("")

A("## 1. Why the question had to be asked")
A("")
A("Adult male rats make alpha-2u-globulin in the liver, secrete it into blood,")
A("filter it freely, and excrete it -- it is the largest single protein in male")
A("rat urine. Females make essentially none. Three properties make it a threat")
A("to a sex-stratified rat model built on albumin:")
A("")
A("1. It binds small hydrophobic anions, which is what PFAS are.")
A("2. It is male-specific, which is the axis the model splits on.")
A("3. Humans do not have it, so anything it explains would not transfer.")
A("")
A("Han et al. 2004 measured PFOA binding to both forms of it. Their abstract")
A("concludes the binding \"cannot adequately explain the sex-dependent")
A("elimination of PFOA in rats.\" That conclusion is right. The argument they")
A("give for it is not strong enough to lean on, so this file rebuilds it.")
A("")

A("## 2. What Han measured")
A("")
A("| quantity | value | source |")
A("|---|---:|---|")
A(f"| Kd, PFOA to liver-form A2U (A2U-L) | {fmt(KD_A2UL_HAN,0)} uM | Han 2004 p.353 |")
A(f"| Kd, PFOA to kidney-form A2U (A2U-K) | >{fmt(KD_A2UK_HAN,0)} uM | Han 2004 p.353, IC50 only |")
A(f"| Kd, PFOA to rat serum albumin | {fmt(KD_RSA_HAN,0)} uM | Han 2003, quoted at p.356 |")
A(f"| A2U-L in serum | {fmt(A2UL_SERUM_HAN,1)} uM | Nagahori 2001, quoted at p.356 |")
A(f"| albumin in plasma | {fmt(ALB_PLASMA_HAN,0)} uM | Han 2004 p.356 |")
A("")
A("Han's own argument is the first two lines against the last two: A2U is")
A(f"{fmt(ALB_PLASMA_HAN/A2UL_SERUM_HAN,0)}x rarer than albumin and binds")
A(f"{fmt(a2u_over_alb_affinity,0)}x more weakly, so in blood it is invisible.")
A("That part is unarguable and is confirmed in section 5 below.")
A("")
A("But Han then extended it to the kidney with an explicit assumption (p.356):")
A("")
A("> *\"If we assume A2U-L concentration in kidney is approximately the same as")
A("> it is in blood (i.e., without being considerably concentrated after")
A("> filtration) ... the fraction of A2U-L-bound PFOA would be only a minute")
A("> fraction.\"*")
A("")
A("That assumption is false. Tubular fluid IS concentrated after filtration --")
A("that is what the nephron does -- and A2U is not reabsorbed with the water.")
A("Han's kidney conclusion therefore rests on the one premise that does not")
A("hold. Sections 3 and 4 redo it without that premise.")
A("")

A("## 3. The Kd scale needs recalibrating before it can be used")
A("")
A("Han's absolute dissociation constants cannot be carried into a modern")
A("calculation unchanged. Their own albumin number gives the check:")
A("")
A(f"- Han 2003, PFOA to rat albumin: Kd = {fmt(KD_RSA_HAN,0)} uM")
A(f"- Ryu 2024 equilibrium dialysis, rat plasma f_u(PFOA) = {FU_PFOA_RAT_PLASMA}")
A(f"  with albumin at {ALB_RAT_G_DL} g/dL = {fmt(alb_rat_uM,0)} uM")
A(f"  implies Kd = {fmt(kd_rsa_ryu,2)} uM")
A("")
A(f"**Han's scale is {fmt(kd_discrepancy,0)}x weaker than equilibrium dialysis**")
A("for the same ligand and the same protein. Fluorescence displacement at 25 C")
A("against a probe that itself binds at ~50 uM cannot resolve affinities far")
A("below the probe's own Kd, so this is the expected direction of error.")
A("")
A("What survives the recalibration is Han's **internal ratio**, measured in one")
A(f"lab by one method: A2U binds PFOA {fmt(a2u_over_alb_affinity,0)}x more")
A("weakly than rat albumin does. Applying that ratio to the dialysis-anchored")
A("albumin value:")
A("")
A(f"    Kd(A2U, recalibrated) = {fmt(kd_rsa_ryu,2)} uM x {fmt(a2u_over_alb_affinity,0)}"
  f" = {fmt(kd_a2u_recal,1)} uM")
A("")
A(f"So the honest range for the one parameter that matters spans")
A(f"**{fmt(kd_a2u_recal,1)} to {fmt(KD_A2UL_HAN,0)} uM, a factor of"
  f" {fmt(KD_A2UL_HAN/kd_a2u_recal,0)}**. Everything below is computed at both")
A("ends, because the conclusion has to hold at both ends to be worth anything.")
A("")

A("## 4. How much A2U is in each compartment")
A("")
A("Han assumed the kidney sees blood concentrations. It does not.")
A("")
A("| compartment | [A2U] | how |")
A("|---|---:|---|")
A(f"| plasma (Nagahori, direct) | {fmt(a2u_plasma_nagahori,2)} uM | measured |")
A(f"| plasma (back-calculated) | {fmt(min(a2u_plasma_backcalc),2)}-{fmt(max(a2u_plasma_backcalc),2)} uM | excretion / (1-reabs) / GFR |")
A(f"| proximal tubule lumen | {fmt(a2u_pt_low,2)}-{fmt(a2u_pt_high,2)} uM | plasma x {fmt(PT_CONCENTRATION,0)} (water reabsorption) |")
A(f"| final urine | {fmt(min(a2u_urine_uM),0)}-{fmt(max(a2u_urine_uM),0)} uM | {fmt(A2U_MG_PER_KG_D,0)} mg/kg/d / urine volume |")
A("")
A(f"The two plasma estimates disagree by ~{fmt(a2u_plasma_nagahori/min(a2u_plasma_backcalc),0)}x")
A("(different strains, different decades, and a GFR that is itself uncertain")
A("over 1.8x). Both are carried.")
A("")
A("**The proximal tubule is the compartment that decides this**, not the urine.")
A("A2U is retrieved from the filtrate by receptor-mediated endocytosis in the")
A("proximal tubule, which is upstream of where urine is concentrated. The")
A(f"{fmt(min(a2u_urine_uM),0)}-{fmt(max(a2u_urine_uM),0)} uM in final urine is")
A("reached only after the reabsorption step has already happened, so it cannot")
A("drive reabsorption. Any analysis that uses the urine number overstates the")
A(f"effect by ~{fmt(max(a2u_urine_uM)/a2u_pt_high,0)}x.")
A("")

A("## 5. In plasma, A2U is invisible -- and already measured anyway")
A("")
A("At the generous end of both ranges (highest plasma A2U, tightest Kd):")
A("")
A(f"- albumin contributes bound/free = {fmt(bf_alb,1)}")
A(f"- A2U contributes bound/free = {fmt(bf_a2u,3)}")
A(f"- **A2U's share of total plasma binding = {fmt(100*a2u_share_of_binding,2)}%**")
A(f"- f_u moves from {fu_without:.6f} to {fu_with:.6f}")
A("")
A("That is a change in the fourth significant figure of a quantity the model")
A("knows to maybe one. Han reached the same conclusion and was right.")
A("")
A("There is also a second, independent reason this cannot matter: **Ryu measured")
A("f_u in whole rat plasma**, not in purified albumin. Whatever A2U does to the")
A("free fraction is already inside the number the model consumes. There is")
A("nothing to correct even in principle.")
A("")

A("## 6. The sign test -- the argument that actually settles it")
A("")
A("The kidney question is different from the plasma question, and this is where")
A("Han stopped short. The relevant fact is not how tightly A2U binds. It is")
A("**what happens to A2U next.**")
A("")
A(f"- Rats reabsorb **{fmt(100*A2U_FRAC_REABSORBED,0)}%** of the filtered A2U load.")
A("  (Lehman-McKeeman & Caudill 1992, measured.)")
A(f"- Rats reabsorb **{fmt(100*R_PASSIVE_MALE,0)}%** of filtered PFOA.")
A("  (This project's own chain, male rat.)")
A("")
A("So A2U returns a *smaller* fraction of its cargo than the PFOA pathway")
A("returns on its own. Binding PFOA to A2U moves it off a 98%-return pathway")
A("onto a 60%-return pathway:")
A("")
A("    R_net = f_bound x 0.60 + (1 - f_bound) x 0.98")
A("")
A("Since 0.60 < 0.98, R_net falls as f_bound rises, for every value of f_bound.")
A("**A2U binding can only increase clearance.** It is an escape hatch, not a")
A("trap, and no choice of Kd changes that, because Kd appears only in f_bound.")
A("")
A("| Kd basis | Kd (uM) | where | [A2U] (uM) | f_bound | R_net | clearance vs no A2U |")
A("|---|---:|---|---:|---:|---:|---:|")
for kd_label, kd, conc_label, a2u, fb, rnet, clr in scenarios:
    A(f"| {kd_label} | {fmt(kd,1)} | {conc_label} | {fmt(a2u,2)} | "
      f"{fmt(fb,4)} | {fmt(rnet,4)} | **{fmt(clr,2)}x faster** |")
A("")
A(f"Across the full {fmt(KD_A2UL_HAN/kd_a2u_recal,0)}-fold Kd uncertainty and")
A(f"both concentration estimates, A2U makes male rats clear PFOA")
A(f"**{fmt(min(cl_ratios),2)}x to {fmt(max(cl_ratios),2)}x FASTER**.")
A("")
A("Measured, male rats clear PFOA")
A(f"**{fmt(sex_fold_low,0)}-{fmt(sex_fold_high,0)}x SLOWER** than females")
A(f"(male t-half {T_MALE_D[0]}-{T_MALE_D[1]} d; female {T_FEMALE_H[0]}-{T_FEMALE_H[1]} h).")
A("")
A("The male-specific protein points the wrong way, by between one and three")
A("orders of magnitude, at every parameter value. A mechanism whose sign is")
A("wrong does not need its magnitude pinned down.")
A("")
A("For A2U to *retain* PFOA, A2U reabsorption would have to exceed PFOA")
A(f"reabsorption -- more than {fmt(100*R_PASSIVE_MALE,0)}% rather than")
A(f"{fmt(100*A2U_FRAC_REABSORBED,0)}%. It is not close, and the gap is measured")
A("in both cases rather than assumed.")
A("")

A("## 7. What this licenses in the rat model")
A("")
A("| model term | A2U correction | why |")
A("|---|---|---|")
A("| f_u | **none** | Ryu measured whole plasma; A2U is inside it, and is "
  f"{fmt(100*a2u_share_of_binding,2)}% of binding anyway |")
A("| GFR | **none** | A2U is freely filtered; it does not restrain PFAS filtration |")
A("| T (tubular term) | **none, but see caveat** | fitted per sex, so any A2U effect is absorbed |")
A("| sex split | **keep** | the sex difference is OAT2/OAT3, not A2U |")
A("")
A("The sex-stratified design is in fact the right test. T is fitted separately")
A("for males and females, so whatever the tubule does -- transporters, passive")
A("back-diffusion, protein-mediated endocytosis -- lands in T. The model does")
A("not have to resolve the mechanism. It only has to be true that T is")
A("*consistent across compounds* within a sex.")
A("")

A("## 8. What would break this")
A("")
A("Three things, honestly:")
A("")
A("1. **Han measured PFOA only.** There is no chain-length series for A2U.")
A("   The sign argument in section 6 is chain-length-independent (it turns on")
A("   0.60 < 0.98, not on Kd), so this does not threaten the conclusion. It")
A("   does mean that if A2U binding varied steeply across PFAS, it would add")
A("   compound-to-compound scatter to male T that is absent in female T. A")
A(f"   systematically wider male T spread would be the symptom.")
A("2. **A2U-K was never pinned down.** Han reports only IC50 > 2 mM, a bound,")
A("   not a value. A2U-K is intracellular, so it would act on tissue")
A("   partitioning (Vd) rather than on clearance -- a different term from the")
A("   one tested here, and one this file does not address.")
A("3. **The 0.98 passive reabsorption figure is the model's own.** If male rat")
A(f"   reabsorption were actually below {fmt(100*A2U_FRAC_REABSORBED,0)}%, the")
A("   sign would flip. That would require male rats to clear PFOA faster than")
A("   they do by a large margin, so it is not a live possibility, but the")
A("   argument does depend on it and is stated here rather than buried.")
A("")

A("## 9. The mouse is free of this entirely")
A("")
A("Mice do not synthesise alpha-2u-globulin. They make mouse urinary protein")
A("(MUP), a relative in the same lipocalin superfamily, at a similar daily mass")
A(f"({fmt(MUP_EXCRETED_MG_D,1)} mg/day vs {fmt(A2U_EXCRETED_MG_D,1)} mg/day for")
A("rat A2U) -- but with two differences that matter here:")
A("")
A(f"- **MUP is not reabsorbed at all** ({fmt(100*MUP_FRAC_REABSORBED,0)}% vs")
A(f"  {fmt(100*A2U_FRAC_REABSORBED,0)}% for A2U). Lehman-McKeeman & Caudill 1992,")
A("  measured. So in mouse the escape-hatch effect of section 6 would be at its")
A("  theoretical maximum rather than partial.")
A("- **MUP does not bind the A2U ligand.** Under identical conditions, A2U bound")
A("  d-limonene-1,2-oxide at Kd 0.4 uM and MUP did not bind it at all. Sequence")
A("  similarity in this family does not imply shared binding.")
A("")
A("MUP binding to PFAS has never been measured, so this is an absence of")
A("evidence, not evidence of absence. But the mouse carries no male-specific")
A("reabsorbed carrier protein, which is one confound fewer than the rat.")
A("")

A("## 10. Verdict")
A("")
A("Build the rat model on albumin, sex-stratified, with no A2U term.")
A("")
A("The reason is not that A2U binding is weak -- the published Kd is not")
A("reliable enough to support that claim, and recalibrating it makes the")
A("binding ~200x tighter. The reason is that A2U is excreted. Rats keep 60% of")
A("it and 98% of their PFOA, so loading PFOA onto A2U can only flush it out")
A("faster. Male rats are slower, not faster, so whatever makes them slow, it is")
A("not the male-specific protein.")
A("")
A("Han reached the right verdict from a premise that does not hold")
A("(\"the kidney sees blood concentrations\") and a measurement that is off by")
A(f"~{fmt(kd_discrepancy,0)}x. The verdict survives both corrections, which is")
A("worth knowing, because the premise and the measurement are what a reviewer")
A("would attack.")
A("")

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text("\n".join(L) + "\n")
print(f"wrote {OUT}")
print()
print(f"Kd(RSA) Han        : {fmt(KD_RSA_HAN,1)} uM")
print(f"Kd(RSA) Ryu-implied: {fmt(kd_rsa_ryu,2)} uM   ({fmt(kd_discrepancy,0)}x discrepancy)")
print(f"Kd(A2U) recalibr.  : {fmt(kd_a2u_recal,1)} uM")
print()
print(f"A2U share of plasma binding : {fmt(100*a2u_share_of_binding,3)} %")
print()
print("SIGN TEST -- clearance relative to no A2U:")
for kd_label, kd, conc_label, a2u, fb, rnet, clr in scenarios:
    print(f"  {kd_label:32s} {conc_label:9s} f_bound={fmt(fb,4)}  -> {fmt(clr,2)}x FASTER")
print()
print(f"observed male/female slowdown: {fmt(sex_fold_low,0)}-{fmt(sex_fold_high,0)}x SLOWER")
print("=> sign is wrong at every parameter value. A2U is not the mechanism.")
