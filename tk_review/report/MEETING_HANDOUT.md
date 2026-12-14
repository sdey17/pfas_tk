# Handout — Vd, routes, three new models, next steps

Fuller working behind `MEETING_BRIEF.md`, in the same order, with the
talking points and caveats spelled out. Every number is in the repo and
regenerable, and the script behind each section is named at its end.

---

## 1. Where the volume of distribution actually comes from

**Headline:** A Vd disagreement is almost never a disagreement about Vd.

Of 24 human Vd entries across 7 compounds:

| evidence class | rows |
|---|---|
| ASSUMED (carried over from another source or compound) | 7 |
| DERIVED (back-calculated from other measured quantities) | 5 |
| FITTED (estimated inside a model of serum decay) | 4 |
| MEASURED (D_abs/C0, nothing assumed) | 4 — all one volunteer |
| COMPUTED (from an assumed intake) | 2 |
| ANIMAL (monkey value adopted for humans) | 2 |

| PFAS | sources | range (mL/kg) | spread |
|---|---|---|---|
| PFOA | 7 | 67–430 | **6.4×** |
| PFOS | 7 | 93–693 | **7.5×** |

**The key table** — read the three spreads together:

| PFAS | Vd spread | t½ spread | CL spread |
|---|---|---|---|
| PFOA | 3.6× | 2.0× | **6.7×** |
| PFOS | 4.6× | **1.0×** | 4.5× |
| PFHxS | 2.3× | 1.9× | 4.4× |

For PFOS, four independent sources agree on the half-life to **1.0×** while
disagreeing 4.6× on Vd. Vd is whatever falls out of the clearance and
half-life a source accepts.

**Talking points**

- Eight of the twelve rows in last week's table used a 170 or 230 mL/kg class
  default. Thompson 2010 did not measure it: the script reproduces both of
  their published values to three figures from their own Table S1 using their
  assigned k = 0.0008/day, which is a 2.37-year half-life. Nine of 42
  regulatory clearance factors inherit it.

- Abraham 2024 is the only direct measurement of human Vd and is n = 1. Its
  four values were missing from our own inventory file until this week; they
  were hard-coded inside the reconciliation script.

- Why the model survives it: M1's fold error is exactly T_i/(s_i·T̂), so a Vd
  error shared by all compounds cancels into T̂. A compound-specific error
  does not, and four of the eight fitted compounds carry one.

*scripts/human_parameter_reconciliation.py, thompson_vd_circularity.py,
meeting_brief_vd_and_routes.py*

---

## 2. Urinary vs faecal: the split should come out of the fit

**Headline (revised since the last version of this handout):** four human
datasets now bear on the split, none pins a share to better than three-fold,
the split reaches the model through a single scalar, and the fit is better
without it. Full working in `build/ROUTE_INDEPENDENT.md`.

| PFAS | urinary share | basis |
|---|---|---|
| PFOA | 0.634 | MEASURED (Andersson 2025, 147 Ronneby residents) |
| PFOS | 0.200 | MEASURED (Andersson 2025) |
| PFNA | 0.421 | RESIDUAL upper bound (Abraham 2024, n = 1) |
| PFBA, PFBS, PFPeS, PFHxS, PFHpA | 1.000 | no route data; T_i is an upper bound |

**Harada 2007 measured all three clearances in the same subjects** (mL/kg/day,
via ATSDR 2024 Table 3-4):

| PFAS | total CL | urinary CL | biliary CL | urinary share | Andersson | disagree |
|---|---|---|---|---|---|---|
| PFOA | 0.150 | 0.030 | 1.06 | **20%** | 63% | **3.2×** |
| PFOS | 0.106 | 0.015 | 2.98 | **14%** | 20% | 1.4× |

**Talking points**

- PFOS agrees to 1.4×. The conflict is one compound, not the method.
- Biliary clearance exceeds *total body* clearance by 7× (PFOA) and 28×
  (PFOS). That is only possible because 89% and 97% of biliary secretion is
  reabsorbed enterohepatically. A faecal *share* and a biliary *clearance*
  are different quantities and must never be compared directly — and this is
  the mechanism the colesevelam result tests.

- It is not a free choice: swapping Harada's PFOA share moves the fit from
  1.46×/5.15× to 1.58×/6.07×. Andersson was preferred because it measured
  both routes in one cohort as ng/day, where Harada's share is a ratio of
  separately estimated clearances in five people.

**What changed.** Three further datasets — Fujii 2015 (the only human study
that measures the biliary leg, C7–C14), Zhang 2013 and Gao 2015 — put the
spread on a single compound's urinary share at 2.3× to 5.7×:

| PFAS | estimates | spread |
|---|---|---|
| PFOA | 0.63 Andersson, 0.46 Fujii, 0.89 Zhang, 0.33 Gao | 2.7× |
| PFOS | 0.20 Andersson, 0.13 Zhang, 0.06 Gao | 3.6× |
| PFNA | 0.42 Abraham, 0.61 Fujii, 0.98 Zhang | 2.3× |
| PFHxS | **1.00 assumed**, 0.18 Zhang, 0.49 Gao | 5.7× |
| PFHpA | **1.00 assumed**, 0.21 Zhang, 0.36 Fujii | 4.9× |

Fujii's own faecal clearances are not measured: they are bile × (1 − *R*)
with *R* = 0.98 back-calculated from Olsen's PFOA half-life, so that paper's
split cannot be used to explain a half-life.

Two results follow. **(i)** $\hat T$ factorises exactly as
gmean(CL/f_u·GFR) × gmean(s) = 0.15792 × 0.6933 = 0.10949, so the whole
route-split literature enters through one scalar and cannot change which
compounds the model gets right; all 336 assignments of the three measured
shares give an identical fit. **(ii)** Dropping the split improves every
headline (leave-one-out): $\hat T$ 0.1095 → 0.1579, K95 ×/÷ 5.43 → 4.99,
median 1.46× → 1.36×, worst 5.15× → 3.39×, and the held-out PFHpS 5.19× →
3.60×. Per compound it is 4 better and 4 worse, so the gain is aggregate.

The cost: $\hat T$ stops meaning 89% tubular reabsorption and starts meaning
84% of the filtered load not reaching urine, tubule versus gut unresolved.
**Carried as a sensitivity for now; model change after this meeting.**

*scripts/meeting_brief_vd_and_routes.py, scripts/route_split_independent.py*

---

## 3. The sex difference is not the kidney

**Headline:** t½ = ln2·Vd/CL, so R_t = R_Vd / R_CL. R_Vd has never been
measured for any PFAS.

Every human Vd is sex-pooled. ATSDR computes clearances with Vd = 300 mL/kg
for both sexes; Chiu fits one Vd per compound across mixed cohorts. So
R_Vd = 1 is an **assumption**, and it loads the whole sex difference onto
clearance by construction.

Anchoring R_Vd in ICRP 89 instead (Tables 2.8, 2.9, 2.10, 2.12, §4.3.2):

| space | male | female | R_Vd |
|---|---|---|---|
| plasma volume | 41.1 | 40.0 mL/kg | 1.027 |
| blood volume | 72.6 | 65.0 | 1.117 |
| extracellular fluid / total body water | 246.6 / 548.0 | 205.3 / 456.2 | **1.201** |

PFAS volumes (121–430 mL/kg) sit in the extracellular band, so 1.20 is the
defensible anchor. Observed R_t: PFOS 1.390, PFOA 1.487, PFHxS 1.614.

| | volume's share of the gap at R_Vd = 1.20 |
|---|---|
| PFOS | 56% |
| PFOA | 46% |
| PFHxS | 38% |

And against women who did **not** give birth the gap is only **1.142×**, which
1.20 would more than cover — implied R_CL = 1.05, i.e. no clearance
difference at all.

**The independent check:** Harada measured renal clearance in both sexes.

| PFAS | men | women | ratio |
|---|---|---|---|
| PFOA | 2.12 ± 0.80 mL/d | 1.15 ± 0.33 | 1.84 |
| PFOS | 0.66 ± 0.48 | 0.91 ± 0.56 | **0.73** |

ATSDR's own reading: *"renal clearance was not different in males and
females."* The two compounds point opposite ways.

**Talking points**

- This is the human counterpart of Ohmori's rat experiment. There: binding
  identical, half-life 70× apart → not binding. Here: renal clearance the
  same, half-life 1.5× apart → not the kidney.

- So the human sex difference reads as childbirth (1.43×) plus lean mass
  (54.8 vs 37.5 kg), with little left for the tubule.

- Caveat to say before someone else does: the 1.20 rests on ICRP reference
  values plus the assumption that a 95%-albumin-bound anion distributes with
  extracellular fluid. n = 5 per sex also cannot exclude a real difference.
  What survives regardless: a 1.14× half-life gap cannot be assigned to
  clearance without measuring Vd, and no sex-stratified Vd exists.

*scripts/sex_vd_cl_decomposition.py*

---

## 4. Three new models, all three fail

**Headline:** The ladder peaks at two parameters, so these test mechanisms
rather than adding regressors. Reference: M1 = 1.46× median on one parameter.

**M4 — net transporter balance.** OAT4 alone failed (r = −0.095), but OAT4 is
only the reabsorptive leg. Balance = (OAT1 + OAT3) / OAT4:

| PFAS | secretory | reabsorptive | balance | studies O1/O3/O4 | T_i/T̂ |
|---|---|---|---|---|---|
| PFHpA | 30.1 | 75 | 0.401 | 1/1/1 | 4.19× |
| PFHxS | 7.5 | 79.3 | 0.095 | 0/1/1 | 1.05× |
| PFNA | 23.8 | 147 | 0.162 | 0/1/1 | 0.23× |
| PFOA | 32.3 | 95.7 | 0.338 | 3/2/1 | 1.01× |
| PFOS | 53.5 | 45.8 | 1.17 | 1/0/1 | 0.26× |

| descriptor | r with log T_i |
|---|---|
| secretion/reabsorption balance | **−0.127** |
| chain length, same compounds | **−0.648** |

A cleaner negative than before: OAT4 could be dismissed on dynamic range
(3.2× against a 17.9× span in T_i). The balance moves **12.4×**, the same
order as T_i, so range is no longer the excuse and the signal is still absent.

**M5 — saturable tubule.** Saturable *reabsorption* has the wrong sign;
saturable *secretion* fits Batzella's four exposure quartiles (1.92 → 2.85 y).

| | |
|---|---|
| fitted Km, total serum | 644 ng/mL = 1.55 µM |
| fitted Km, **unbound** | **0.0013 µM** |
| measured Km, human OAT1 for PFOA | **50–100 µM** |

Four to five orders of magnitude tighter than any measured renal carrier.
**M5 fits and should still be rejected.**

**M6 — pooled log K.** 1.46× → **3.55×**. Confirms the pooling analysis;
earns a place only as a declared sensitivity model.

**Talking point / caveat:** only PFHpA and PFOA have both secretory
transporters. For the other three the secretory leg is one transporter, so
the balance compares a two-transporter sum against a one-transporter value —
a weakness independent of everything else. (A summing bug in last week's
version inflated PFOA from 0.338 to 0.883; fixed, conclusion unchanged.)

*scripts/build_models_m4_m6.py*

---

## 5. Why M4 could not have worked, and what would fix it

**Headline:** Every transporter clearance we have is a half-reaction.

The obvious objection first: OAT assays carry no albumin, and albumin
amplifies uptake of highly bound anions. Tested it.

- **The effect is asymmetric.** OAT1/OAT3 are basolateral and face plasma at
  40 g/L albumin. OAT4/URAT1 are apical and face filtrate at ~17 mg/L —
  2400× lower. So the apical assays are right and the basolateral ones are not.

- **It scales with binding.** Tan 2024, unbound held constant:
  log R = a + b·log f_u gives b = −0.81 for OAT1 (R² = 0.90) and −0.57 for
  OAT3 (R² = 0.79). Extrapolated, PFOA gets ~300× on OAT1.

- **It does not rescue M4**: r −0.127 → −0.120. And it is not circular — the
  corrected balance correlates with log(1/f_u) at only −0.084.

- **But it creates a contradiction.** Corrected, every compound is net
  *secretory* by 11–451×, while the fitted T̂ = 0.1095 requires net
  *reabsorption* of 89%. Both cannot be true.

**The resolution is in our own database's step labels:**

| direction | step 1 | step 2 | measured for PFAS? |
|---|---|---|---|
| secretion | OAT1, OAT3 (basolateral uptake) | P-gp, BCRP, MRP2 (apical efflux) | vesicles only, unscalable |
| reabsorption | OAT4, URAT1 (apical uptake) | OSTα/β (basolateral efflux) | substrate calls only, direction disputed |

Uptake into the cell is not secretion — without apical efflux the compound
returns to blood.

**The hole.** **MRP4/ABCC4 has never been tested with any PFAS.** It is the
principal apical organic-anion pump of the human proximal tubule, ~5× above
MRP2, and the pump that carries tenofovir and adefovir. It appears nowhere in
Niu's 2023 state-of-the-science review — not as tested, not even as a
candidate. Niu 2026 does give P-gp and BCRP kinetics, but with no REF or RAF
they cannot be scaled to kidney and so cannot enter a balance.

**What would settle it**

1. MRP4 vesicle kinetics for the eight fitted compounds, with a relative
   activity factor so it scales.

2. Net transcellular flux in a polarised proximal-tubule monolayer, 4%
   albumin basolateral only — which returns a net clearance rather than a
   half-reaction, i.e. T itself.

**Close on this:** T stays a fitted residual because that is what the
transporter literature currently permits, not because we declined to
decompose it.

*scripts/albumin_facilitated_uptake.py, apical_efflux_gap.py*

---

## 6. Next steps

**Headline:** The transporter route is blocked by data, not by modelling. Three
things are still actionable, and one decision is the group's.

**Blocked, and not by us**

| what | why | who could unblock it |
|---|---|---|
| Decomposing T into secretion and reabsorption | every clearance is a half-reaction; MRP4 untested with any PFAS | a lab with vesicle capacity + a selective probe for the RAF |
| Net secretory or reabsorptive clearance | no transcellular flux measurement in a polarised tubule monolayer for any PFAS | same |
| Splitting the sex difference cleanly | no sex-stratified Vd exists for any PFAS | a cohort with paired dose and C0, or a PBPK reanalysis |

Worth saying plainly: three mechanistic extensions failed this week, and none
of them failed because the model was wrong. Adding a fourth is not the move.

**Actionable without new experiments — in priority order**

1. ~~**Resolve the PFOA route split.**~~ **Answered: it cannot be resolved,
   and it need not be.** Four human datasets disagree 2.7-fold on PFOA's
   share and 5.7-fold on PFHxS's, against a model whose own median error is
   1.46×. The split enters through a single scalar and the fit is better
   without it. Action: take it out of the model after this meeting and
   report it as a sensitivity on the interpretation of $\hat T$. See
   section 2.

2. **Fill the CL column for all twelve compounds and extend the three-way
   audit.** `human_parameter_reconciliation.py` currently covers four. CL
   follows from ln2·Vd/t½ for any row that has the other two, and where a
   source's three terms do not close, that identifies which one it assumed.
   This is the project's own thesis made into a table, and it is a week of
   work on data already in hand.

3. **Address the susceptible-population Vd gap.** Every Vd is a healthy
   adult; PHGs protect infants. Vd tracks body water, ~75% of mass at birth
   against ~60% in adults, so the dose–serum conversion for an infant is not
   the adult one. Currently the manuscript only states that the predictions
   carry no information about susceptible subpopulations. This is the
   question an OEHHA reviewer asks first.

**The decision for the group**

T stays a fitted residual, and the case for publishing on that basis is now
documented rather than assumed: the completing step of renal handling has
never been measured for any PFAS, so no model built from current transporter
data can do better. The alternative is to wait on measurements nobody has
scheduled.

Either way, two edits follow from this week. The Discussion currently says the
human sex difference "has to be a bulk route … accounting for almost all of
the 1.49× gap"; that is defensible pooled but overstated once childbirth is
separated, and body composition should be named as a second term. And the
transporter paragraph should say that *T* is unresolved because the data are
half-reactions, not merely that OAT4 correlated poorly.

*scripts/apical_efflux_gap.py, human_parameter_reconciliation.py,
sex_vd_cl_decomposition.py*

