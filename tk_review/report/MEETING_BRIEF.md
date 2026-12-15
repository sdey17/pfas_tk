# Vd, elimination routes, and three new models

Souvik Dey · OEHHA · prepared for this week's meeting

Seven findings. Every number is regenerable from the named script; the
fuller working, with caveats and sources, is in `MEETING_HANDOUT.md`.

**The headline, if there is only time for one thing:** the urinary/faecal
route split reaches the model through a single scalar, no compound's share
is known to better than three-fold, and taking the split out of the fit
improves every headline including the held-out compound. Section 3.

## 1. Almost no human volume of distribution is a measurement

Of 24 human Vd entries across 7 compounds: 7 assumed or carried over, 5
back-calculated, 4 fitted inside a serum-decay model, 2 computed from an
assumed intake, 2 monkey values adopted for humans, and 4 measured directly
— all four being the same single volunteer (Abraham 2024, *n* = 1). PFOA
spans 6.4-fold across sources, PFOS 7.5-fold.

Eight of the twelve rows in last week's table use a 170 or 230 mL/kg class
default traceable to Thompson 2010, which did not measure Vd: the script
reproduces both published values to three figures from Thompson's own
Table S1 using their assigned *k* = 0.0008/day, a 2.37-year half-life. Nine
of 42 regulatory clearance factors inherit it.

**This reaches the validation compound, and the paper did not say so.** PFHpS
is the model's only out-of-sample test, and its Vd is the same Thompson PFSA
class default of 230 mL/kg given to PFPeS. Because PFHpS is held out it sits
in neither Table 2 nor the provenance list, so the assumption entered the
validation result unstated. The prediction is linear in $V_d$, so the held-out
miss is whatever that choice makes it:

| Vd source | mL/kg | validation miss |
|---|---|---|
| Andersson 2025 PFOS, 10th pct | 48 | **1.08×** |
| Andersson 2025 PFOS, median | 93 | 2.10× |
| Abraham 2024 PFHxS | 125 | 2.82× |
| **Thompson class default** | **230** | **5.19×** ← reported |
| Chiu 2022 PFOS | 320 | 7.23× |
| OEHHA 2024 PFOS | 693 | 15.6× |

A volume of 44 mL/kg would make it exact. The paper spends a paragraph
debating which half-life to adopt — worth 5.19× against 3.19× — while the
volume, unmeasured for this compound, swings it fourteen-fold. The reported
5.19× is unchanged: revising a volume after seeing the score is the
circularity we reject elsewhere. But across the whole set, **5 of the 9
volumes are a class default or a monkey, not a human measurement.**

**And clearance is never measured at all.** Total-body CL is $\ln 2\,V_d/t_{1/2}$
everywhere — in our table and in Abraham's, identical to twelve decimal
places. No paper reports a measured total clearance for any PFAS. The one
exception runs the identity backwards: Andersson 2025 measured both excretion
legs as ng/day and *derived* Vd as CL/k, which is why their volumes (74–93
mL/kg) sit far below everyone else's. So for most compounds only **one** of
the three terms is measured — the half-life.

*`subst_values.py` (live keys), `build_paper_tables.py`*

## 2. The disagreement is not about Vd

| PFAS | Vd spread | $t_{1/2}$ spread | CL spread |
|---|---|---|---|
| PFOA | 3.6× | 2.0× | **6.7×** |
| PFOS | 4.6× | **1.0×** | 4.5× |
| PFHxS | 2.3× | 1.9× | 4.4× |

For PFOS four independent sources agree on the half-life to 1.0-fold while
disagreeing 4.6-fold on Vd. Vd is whatever falls out of the clearance and
half-life a source accepts, so a Vd disagreement is usually bookkeeping
about which term was assumed rather than a dispute about physiology.

*`human_parameter_reconciliation.py`, `thompson_vd_circularity.py`*

## 3. The route split: four human datasets, and it should come out of the fit

**Three new human datasets.** Fujii 2015 (*J Occup Health* 57:1–12) is the
only human study that measures the biliary leg — bile from five drainage
patients, urine from ten volunteers, C7–C14. Zhang 2013 and Gao 2015 add
paired serum/urine renal clearances in 86 Canadians and 36 Chinese plant
workers.

**Fujii's split is circular, and the circle is our own thesis.** Its faecal
clearances are not measured: they are bile × (1 − *R*) with *R* = 0.98
assumed, and *R* is back-calculated from Olsen's 3.8-year PFOA half-life at
a mouse-derived 200 mL/kg — the half-life demands CL 0.100, measured urinary
is 0.044, so the gut must carry 0.056 against a measured biliary 2.62, giving
*R* = 0.979. Then applied unchanged to C7–C14. **A route split from Fujii
cannot be used to explain a half-life.** What survives is the measured ratio:
bile carries 32–654× what urine carries, rising with chain length — which is
possible only because ~98% is reabsorbed enterohepatically, and is why a
biliary clearance and a faecal share are not interchangeable.

**The share reaches the model through exactly one number.** $\hat T$
factorises as $\mathrm{gmean}(CL/f_u\mathrm{GFR}) \times \mathrm{gmean}(s)$
— 0.15792 × 0.6933 = 0.10949, to every digit. The prediction carries no $s$,
so the split can only slide every prediction the same way; it cannot change
which compounds the model gets right. **All 336 ways of assigning the three
measured shares to compounds give an identical fit.**

**And no share is known well enough to use.** Every independent estimate:

| PFAS | estimates | spread |
|---|---|---|
| PFOA | 0.63 Andersson, 0.46 Fujii, 0.89 Zhang, 0.33 Gao | 2.7× |
| PFOS | 0.20 Andersson, 0.13 Zhang, 0.06 Gao | 3.6× |
| PFNA | 0.42 Abraham, 0.61 Fujii, 0.98 Zhang | 2.3× |
| PFHxS | **1.00 assumed**, 0.18 Zhang, 0.49 Gao | 5.7× |
| PFHpA | **1.00 assumed**, 0.21 Zhang, 0.36 Fujii | 4.9× |

The model's median error is 1.46×. **An input known to three-fold cannot
repair a 1.46-fold discrepancy.** The two shares we assume to be 1 are the
two the data most clearly contradicts.

**What dropping it would do** (leave-one-out, directly comparable with the
paper's M1 row):

| | $\hat T$ | K95 | median | worst | **held-out PFHpS** |
|---|---|---|---|---|---|
| as built | 0.1095 | ×/÷ 5.43 | 1.46× | 5.15× | 5.19× |
| $s = 1$ | 0.1579 | ×/÷ 4.99 | 1.36× | 3.39× | **3.60×** |

Every headline improves, including the compound the fit never saw. Per
compound it is **4 better, 4 worse** — PFBA, PFBS, PFHpA and PFOA gain;
PFPeS, PFHxS, PFOS and PFNA lose slightly. The gain is aggregate, not
universal. The cost is interpretive and worth paying: $\hat T$ stops meaning
"89% tubular reabsorption" and starts meaning "84% of the filtered load does
not reach urine, tubule versus gut unresolved." Weaker, and true.

*Carried as a documented sensitivity for now; model change after this
meeting.*

*`route_split_independent.py`*

## 4. PFOS isomers: the one test with no chain-length confound — and it closes

Every comparison above is across compounds, where binding and chain length
move together. PFOS isomers hold formula, molecular weight, head group and
cohort fixed; only the branch position moves. And the renal leg closes with
no half-life and no volume: $CL_{renal} = f_u\,GFR\,T$, so at fixed $T$,
$CL_{br}/CL_{lin} = f_{u,br}/f_{u,lin}$. Both sides are measured.

**Binding — two sources, three orders of magnitude apart:**

| source | conditions | $K_{lin}/K_{br}$ |
|---|---|---|
| Beesoon & Martin 2015 | ultrafiltration, HSA, **pH 6.4 water, 2–10% methanol** | 1,000–5,000× |
| Li et al. 2021 | equilibrium dialysis, HSA, **PBS pH 7.4**, 108 h | **1.64×** |

Beesoon's linear PFOS $K_d$ of 8 × 10⁻⁸ M is +2.48 log units from the log
$K$ = 4.62 this report adopts — a factor of 300, and far outside the rest of
the binding database. Li's linear isomer is +0.12.

**Clearance — two cohorts:**

| cohort | branched/linear, PFOS | n per isomer |
|---|---|---|
| Zhang 2013, male + older female | **1.21×** | 53–66 |
| Zhang 2013, young female | **1.11×** | 13–20 |
| Gao 2015, occupational | 4.31× | 12–52 |

**The clearance referees the binding.** Against Zhang's pooled 1.16×, Li
predicts 1.64× (a factor of 1.42 out); Beesoon predicts 998–4,948× (wrong by
~10³). pH 7.4 buffered dialysis agrees with human clearance; unbuffered pH
6.4 water does not. This is an independent check on a binding source, on a
pair where chain length cannot be doing the work.

Two caveats, both mine from last week: **1m-PFOS runs the *other* way in
Zhang** (0.39× and 0.35×, on 53 and 13 pairs) where Gao put it at 11× on
four pairs — so "nine of ten branched isomers clear faster" was Gao-only and
rests partly on n = 4. And the test assumes $T$ is equal across isomers; if
branching changes OAT affinity too, part of the ratio belongs to $T$.

Still missing: an isomer-resolved **half-life**. Zhang's own isomer
half-lives assume $CL_{total} = CL_{renal}$, so using them reintroduces the
circularity. **Measuring $K$ and $t_{1/2}$ for linear versus branched PFOS
in the same people remains the cleanest experiment available, and nobody has
done it.**

*`isomer_binding_closure.py`*

## 5. The sex difference is not the kidney

$t_{1/2} = \ln 2\,V_d/\mathrm{CL}$, so $R_t = R_{V_d}/R_{CL}$ — and $R_{V_d}$
has never been measured for any PFAS. Every human Vd is sex-pooled; ATSDR
computes clearances with 300 mL/kg for both sexes. So $R_{V_d} = 1$ is an
assumption that loads the whole difference onto clearance by construction.

ICRP 89 gives the bracket: plasma volume per kg 1.03, extracellular fluid
and total body water both 1.20. PFAS volumes (121–430 mL/kg) sit in the
extracellular band, so 1.20 is the defensible anchor. At 1.20, body
composition accounts for 38–56% of the observed 1.39–1.61-fold gap, and more
than covers the 1.14-fold gap against women who did not give birth.

Independently, Harada measured renal clearance in both sexes: PFOA 2.12
against 1.15 mL/d, PFOS 0.66 against **0.91** — opposite signs, *n* = 5 each,
and ATSDR reads them as not different. This is the human counterpart of
Ohmori's rat experiment: there, binding identical and half-life 70× apart
ruled out binding; here, renal clearance the same and half-life 1.5× apart
rules out the kidney.

*`sex_vd_cl_decomposition.py`*

## 6. Three new models, all three fail

| model | result |
|---|---|
| **M4** secretion/reabsorption balance | *r* = −0.13 against **−0.65** for chain length |
| **M5** saturable tubule | fits, but implies $K_m$ four to five orders of magnitude too tight |
| **M6** pooled log *K* | 1.46× → **3.55×** |

M1 reaches 1.46× on one fitted parameter and the ladder already peaks at
two, so these tested mechanisms rather than adding regressors. None failed
because the model was wrong.

*`build_models_m4_m6.py`*

## 7. Why M4 could not have worked

Correcting the OAT assays for albumin-facilitated uptake does not rescue it
(*r* −0.13 → −0.12) but does expose the real problem: corrected, every
compound becomes net *secretory* by 11–451×, while the fitted
$\hat T = 0.11$ requires net *reabsorption* of 89%.

Both cannot be true, and the database's own step labels say why. OAT1 and
OAT3 are "renal secretion (step 1 of 2)"; OAT4 is "renal reabsorption (step
1 of 2)". Uptake into the cell is not secretion — without apical efflux the
compound returns to blood. Every clearance M4 used is half a reaction, and
the half that is measured is the one less likely to be rate-limiting.

**MRP4/ABCC4, the principal apical organic-anion pump of the human proximal
tubule, has never been tested with any PFAS.** It appears nowhere in Niu's
2023 state-of-the-science review, not even among the untested candidates.

*`albumin_facilitated_uptake.py`, `apical_efflux_gap.py`*

## Next steps

Blocked, and not by us: decomposing $T$ needs MRP4 vesicle kinetics with a
relative activity factor, or net transcellular flux in a polarised
proximal-tubule monolayer. Neither exists for any PFAS, and no
sex-stratified Vd exists either.

Actionable without new experiments, in priority order:

1. ~~Resolve the PFOA route split.~~ **Answered, and the answer is that it
   cannot be resolved and need not be.** Four datasets disagree 2.7-fold on
   PFOA, the split enters through one scalar, and the fit is better without
   it. Take it out of the model after this meeting and report it as a
   sensitivity on the interpretation of $\hat T$ instead.
2. Fill the CL column for all twelve compounds and extend the three-way
   audit from the four it covers. CL follows from $\ln 2\,V_d/t_{1/2}$
   wherever two terms exist, and where a source's three do not close, that
   identifies which one it assumed.
3. Close the infant Vd gap. Every Vd is a healthy adult; PHGs protect
   infants; Vd tracks body water, ~75% of mass at birth against ~60% in
   adults.

Two decisions for the group:

- **Publish with $T$ as a fitted residual**, now that the reason is
  documented rather than assumed, or wait on measurements nobody has
  scheduled.
- **Take the route split out of the fit.** It improves $\hat T$, K95, the
  median, the worst case and the held-out compound, and it replaces a
  claim about tubular reabsorption with a weaker claim that the data
  actually supports. The cost is that we stop using Andersson's
  measurement, which we deliberately adopted three weeks ago.
