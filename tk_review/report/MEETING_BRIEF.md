# Vd, elimination routes, and three new models

Souvik Dey · OEHHA · prepared for this week's meeting

Seven findings. Every number is regenerable from the named script; the
fuller working, with caveats and sources, is in `MEETING_HANDOUT.md`.

### What to present, in order

| # | say this | section |
|---|---|---|
| 1 | **Almost no human Vd is a measurement.** 5 of our 9 are a class default or a monkey — including PFHpS, the compound we validate on. Only one directly measured human volume exists in the whole literature, and it is one 67-year-old man. | 1, appendix |
| 2 | **Total-body clearance is never measured either.** It is $\ln 2\,V_d/t_{1/2}$ in every table, ours and everyone's. For most compounds only *one* of the three terms is measured — the half-life. | 1 |
| 3 | **Two unused routes give a measured Vd.** Renal CL × $t_{1/2}$ for the short chains, and intake ÷ $C_{ss}$, which needs neither a volume nor a half-life. Every independent estimate lands below what we adopt. | 4 |
| 4 | **But the fit cannot see it.** The median is 1.20–1.57× across seven volume sources. Recommendation: keep the adopted set, report the invariance as a result, and make reabsorption a bound (≥89%, 92–98%). | 4 |
| 5 | **The route split should come out of the model.** It enters through one scalar, no share is known better than three-fold, and removing it improves every headline including the held-out compound. | 3 |
| 6 | **Three new models, all fail**, and M4 failed for a findable reason: every transporter clearance we have is half a reaction, and MRP4 has never been tested with any PFAS. | 6, 7 |

**If there is time for one thing:** item 4 — the headline is robust to the
volume, the mechanism's interpretation is not.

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

## 2. Across published sources, the disagreement is not about Vd

| PFAS | Vd spread | $t_{1/2}$ spread | CL spread |
|---|---|---|---|
| PFOA | 3.6× | 2.0× | **6.7×** |
| PFOS | 4.6× | **1.0×** | 4.5× |
| PFHxS | 2.3× | 1.9× | 4.4× |

For PFOS four independent sources agree on the half-life to 1.0-fold while
disagreeing 4.6-fold on Vd. Vd is whatever falls out of the clearance and
half-life a source accepts, so a Vd disagreement is usually bookkeeping
about which term was assumed rather than a dispute about physiology.

That holds *between published sources*. It does not mean our adopted volumes
are right — section 4 does the bookkeeping from the other end and finds they
are systematically too high.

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

## 4. A measured volume, from a measured clearance

$t_{1/2} = \ln 2\,V_d/CL$ does not care which two terms you supply. We supply
the half-life and *assume* the volume. Supply a clearance instead and the
volume becomes a result. Two routes to a clearance that needs no volume:

**A. Renal clearance, where the renal route is the whole route.** Abraham found
urinary clearance quantifiable for C4–C7 and faecal undetectable, so
$CL_{total} \approx CL_{renal}$ and both terms are measured:

| compound | $CL_{renal}$ source | $V_d$ implied | adopted | ratio |
|---|---|---|---|---|
| PFBA | Abraham, n=1 | 76 | 170 | 0.45 |
| PFBS | Abraham, n=1 | 74 | 250 | 0.30 |
| PFHpA | Abraham / Zhang / Fujii | 35–60 | 170 | 0.21–0.36 |
| PFHxS | Zhang / Gao | 51–142 | 290 | 0.18–0.49 |

**B. Intake ÷ steady-state serum.** Needs neither a volume nor a half-life —
the only route independent of both. New Jersey already does this for PFOS and
marks it `adopted=no`; our arithmetic reproduces their 0.11 mL/d/kg exactly.

| compound | intake | serum | $CL$ | $V_d$ implied | adopted |
|---|---|---|---|---|---|
| PFOS | 2.29 ng/d/kg (Egeghy & Lorber) | 20.6 ng/mL (NHANES) | 0.111 | 199 | 320 |
| PFOS | 105 (Gao workers) | 1386 | 0.076 | 136 | 320 |
| PFOA | 57.5 (Gao workers) | 371 | 0.155 | 221 | 430 |
| PFHxS | 32.5 (Gao workers) | 863 | 0.038 | 107 | 290 |

**C. Every independent route lands below the adopted volume.**

| compound | adopted | independent estimates | range vs adopted |
|---|---|---|---|
| PFOA | 430 | 74, 121, 142, 221, 384 | 0.17–0.89 |
| PFOS | 320 | 18, 43, 93, 136, 152, 199 | 0.06–0.62 |
| PFHxS | 290 | 51, 107, 125, 142 | 0.18–0.49 |
| PFNA | 190 | 124, 185 | 0.65–0.98 |
| PFHpA | 170 | 35, 36, 60 | 0.21–0.36 |

Not one independent estimate exceeds the adopted value. For the Chiu-fitted
volumes the shortfall is systematic, not scattered — a disagreement about the
volume, not noise around it.

**It points one way.** Too high a volume makes the derived clearance too high,
so $T_i$ too high, so $\hat T$ too high and the inferred reabsorption too
small. **The 89% reabsorption we report is a floor if these estimates hold.**

**On Andersson's volumes specifically:** we do not adopt them and no reason is
recorded. The only criticism in our files is that Andersson *mis-cites*
Thompson (writing 230 for PFOA and 170 for PFOS, which is the wrong way
round). That is a flaw in their literature comparison, not in their own
derived values, which come from two measured excretion legs and a measured
decay rate. This looks like an oversight rather than a decision.

Caveats: Abraham's undetectable faecal is a null result at a detection limit,
not a measurement of zero; clearance and half-life come from different
cohorts; intake/$C_{ss}$ assumes steady state. And **neither route fixes PFPeS
or PFHpS** — neither has a measured clearance of any kind, so those two stay
assumed.

### All seven volume sets, scored the same way

**First, what the fit can see.** The M1 fold error is proportional to
$V_{d,i}/\mathrm{gmean}(V_d)$ — so a volume set that is uniformly wrong is
*invisible*. Halving every volume halves $\hat T$ (0.1095 → 0.0547) and leaves
the median and worst case bit-identical. **Only the shape across compounds
moves a score; the scale moves only $\hat T$ and the reabsorption reading.**

| volume set | covers | gmean | $\hat T$ | reabs. | median | worst | K95 | held-out |
|---|---|---|---|---|---|---|---|---|
| **adopted** | 8/8 | 244 | 0.1095 | 89% | 1.46× | 5.15× | 5.43 | 5.19× |
| Abraham 2024 (n=1) | 7/8 | 140 | 0.0630 | 94% | 1.67× | 7.00× | 8.66 | 9.02× |
| Andersson 2025 | 2/8 | 168 | 0.0753 | 92% | 2.26× | 7.90× | 13.50 | 7.55× |
| renal CL × $t_{1/2}$ | 4/8 | 137 | 0.0613 | 94% | 2.06× | 3.11× | 4.93 | 9.28× |
| intake / $C_{ss}$ | 3/8 | 182 | 0.0818 | 92% | 1.75× | 7.18× | 9.09 | 6.95× |
| flat 170 mL/kg | 8/8 | 170 | 0.0763 | 92% | **1.28×** | 7.78× | 8.31 | 5.51× |
| composite, best per compound | 7/8 | 92 | 0.0411 | 96% | 1.38× | 3.64× | 5.52 | 13.83× |

**Three things to take from it.**

1. **Giving every compound the same 170 mL/kg beats the adopted set in the
   median** (1.28× vs 1.46×), though it is worse in the tail. Not a proposal
   to flatten — evidence that the *shape* of the adopted volumes carries
   little compound-specific information.
2. **A partial set is penalised by its own gaps, and the penalty is an
   artefact.** Gaps are filled from the adopted set, so once the rest shrinks
   the untouched compounds become outliers against their own geometric mean.
   That is why the renal set's worst case is PFOA — a compound it doesn't
   cover — and why every alternative scores badly on the held-out PFHpS,
   which keeps Thompson's 230 while everything around it falls. **Read the
   median; the worst and held-out columns of the partial sets are
   uninformative.**
3. **Every measured set pushes reabsorption up**, 89% → 92–96%, purely
   because they are smaller. That is the one thing scale changes, and no
   score in the table tests it.

### The fair comparison, and what to go with

Filling a gap with the *adopted* volume drags a partial set's untouched
compounds up to the adopted scale. Fill instead at the set's own scale
(adopted × $k$, where $k$ is that set's geometric mean ratio to adopted over
the compounds it covers). Now only shape differs — the only thing the fit
sees:

| volume set | $k$ | $\hat T$ | reabsorption | median | worst | K95 | held-out |
|---|---|---|---|---|---|---|---|
| **adopted** | 1.000 | 0.1095 | **89.1%** | 1.46× | 5.15× | 5.43 | 5.19× |
| Abraham 2024 | 0.532 | 0.0582 | 94.2% | 1.33× | 7.66× | 8.38 | 5.19× |
| Andersson 2025 | 0.224 | 0.0245 | 97.6% | 1.39× | 5.15× | 5.36 | 5.19× |
| renal CL × $t_{1/2}$ | 0.313 | 0.0343 | 96.6% | 1.42× | 4.19× | 5.64 | 5.19× |
| intake / $C_{ss}$ | 0.460 | 0.0504 | 95.0% | 1.57× | 5.15× | 5.69 | 5.19× |
| flat 170 | 0.696 | 0.0763 | 92.4% | 1.28× | 7.78× | 8.31 | 5.51× |
| composite | 0.327 | 0.0358 | 96.4% | 1.20× | 4.00× | 4.39 | 5.19× |

**The median spans 1.20–1.57× across seven volume sources.** $\hat T$ spans
4.5-fold. The headline is insensitive to the volume; the mechanism's
interpretation is not.

### Recommendation: keep the adopted set, change how it is reported

**Keep it.** Four reasons: the fit is demonstrably insensitive, so switching
buys nothing measurable; Chiu 2022 is a proper hierarchical fit over 13
studies and the class defaults are what agencies actually use, so it is the
set a risk assessor recognises; it is the *conservative* choice, giving the
smallest reabsorption of any candidate; and switching churns a built, gated
manuscript for no gain.

**But change three things.**

1. **Promote the invariance to a result.** "The median fold error is 1.20–1.57×
   across seven independent volume sources" is a far stronger sentence than
   any single volume choice, and it pre-empts the obvious attack that 5 of 9
   volumes are a class default. The paper has a Vd sensitivity but not this.
2. **Make the reabsorption claim a bound.** Not "89%" but **"at least 89%, and
   92–98% under every independently measured volume set."** The adopted set
   gives the *lowest* reabsorption of any candidate, so 89% is a floor.
3. **Keep the §1 disclosure** that 5 of 9 are class defaults and PFHpS — the
   validation compound — is one of them.

**Do not** adopt the composite (its scale is an accident of which compounds
happen to have measurements), any partial set, or the flat 170.

*`vd_from_measured_clearance.py`, `vd_set_comparison.py`*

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
2. **Re-derive the volumes from measured clearance (section 4).** This is
   now the highest-value item: it replaces a class default with two
   measurements for four compounds, and it moves $\hat T$ and the
   reabsorption estimate. Decide whether to adopt, and whether to adopt
   Andersson's volumes while we are there.
3. Fill the CL column for all twelve compounds and extend the three-way
   audit from the four it covers. CL follows from $\ln 2\,V_d/t_{1/2}$
   wherever two terms exist, and where a source's three do not close, that
   identifies which one it assumed.
4. **Ask Campbell or Clewell for the Convertino volume.** The only dosed
   human PFAS study (49 patients, oral APFO 50–1200 mg weekly, serial plasma
   PFOA) fits $V$ in a two-compartment model and never reports it, deferring
   to "Campbell et al., in preparation" — which never appeared. A dosed study
   is the only design that gives $V_d$ without assuming it. One email.
5. Close the infant Vd gap. Every Vd is a healthy adult; PHGs protect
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

---

## Appendix. Every human $V_d$, by source


mL/kg. Twenty-four published entries plus the two routes this review derives. **Bold** is the value the model adopts.


| source | humans | how the $V_d$ was obtained | PFBA | PFBS | PFPeS | PFHxS | PFHpA | PFOA | PFOS | PFNA | PFHpS |
|---|:-:|---|---|---|---|---|---|---|---|---|---|
| Abraham 2024 | 1 | absorbed dose / C0, measured | — | — | — | 125 | — | 121 | 152 | 124 | — |
| Andersson 2025 | 36-40 | CL(urine + faeces) / k | — | — | — | — | — | 74 | 93 | — | — |
| Abraham 2024 (renal CL x own t-half) | 1 | CL_renal x own t-half / ln2 | 106 | 86 | — | — | 89 | — | — | — | — |
| Zhang 2013 (renal CL x adopted t-half) | 31-64 | CL_renal x adopted t-half / ln2 | — | — | — | 51 | 35 | — | — | — | — |
| Gao 2015 (renal CL x adopted t-half) | 57 | CL_renal x adopted t-half / ln2 | — | — | — | 142 | — | — | — | — | — |
| Fujii 2015 (renal CL x adopted t-half) | 10 | CL_renal x adopted t-half / ln2 | — | — | — | — | 60 | — | — | — | — |
| Gao 2015 (intake / C_ss) | 36 | (intake / C_ss) x t-half / ln2 | — | — | — | 107 | — | 221 | 136 | — | — |
| Egeghy & Lorber 2011 (intake / C_ss) | NHANES survey | (intake / C_ss) x t-half / ln2 | — | — | — | — | — | — | 199 | — | — |
| Gasiorowski 2022 | 285 | mass removed / fall in serum | — | — | — | 179 | — | 67 | 190 | — | — |
| Chiu 2022 | 9 community sites | fitted, one-compartment, Thompson priors | — | — | — | **290** | — | **430** | **320** | **190** | — |
| OEHHA 2024 | cohort-level | computed from an assumed intake | — | — | — | — | — | 225 | 693 | — | — |
| Thompson 2010 | 2 US communities | class default, carried from the PFOA calibration | **170** | — | **230** | — | **170** | — | — | — | **230** |
| Thompson 2010 via Zhang 2013 | 2 US communities | class default, carried to PFHpA | — | — | — | — | **170** | — | — | — | — |
| US EPA 2016/2024 | none | inherited: Thompson's PFOA 170, PFOS 230 | — | — | — | — | — | 170 | 230 | — | — |
| ATSDR 2021 | monkeys | monkey value adopted for humans | — | — | — | 287 | — | 200 | 200 | 200 | — |
| EPA IRIS 2022 | monkeys | monkey value adopted for humans | 485 | — | — | — | — | — | — | — | — |
| EPA 2021 | macaques | macaque value adopted for humans | — | **250** | — | — | — | — | — | — | — |

**How to read it.** Rows run from the most direct evidence to the least. The top row is the only volume measured in a dosed human. The next 8 are *derived*: two human measurements combined through $t_{1/2} = \ln 2\,V_d/CL$, which is a result rather than an assumption. Chiu 2022 is fitted inside a one-compartment model of community drinking-water exposure, so the volume is whatever made the curve fit. OEHHA and Thompson compute a volume using an assumed intake or an assumed elimination rate, and Thompson's is then carried to other compounds as a class default. US EPA inherits a number from another agency. The bottom three are monkey or macaque values adopted for humans.

The humans column is the number of people behind the number. Gasiorowski randomised 285 firefighters, 95 to each arm. Chiu pooled nine community drinking-water sites, a mix of individual-level and summary-level serum data. Thompson calibrated against two US drinking-water communities and does not state their size in the abstract or the accessible text.

**Which half-life the clearance is paired with matters, and the derived rows say which.** Abraham measured clearance and half-life in the same subject, so his rows use his own: PFBA 106, PFBS 86, PFHpA 89 mL/kg. Pairing the same clearances with the model's adopted targets instead gives 76, 74 and 36, because the adopted PFHpA half-life is 62 d against Abraham's 152 d. The other derived rows have no same-paper half-life available and so use the adopted one, which mixes cohorts: Zhang's and Gao's own half-lives assume $CL_{total} = CL_{renal}$ with a borrowed volume and cannot be used without reintroducing the circularity.

**The two intake figures were checked at source and are exact, but the route is weaker than the others.** Egeghy & Lorber's 160 ng/day is the typical-scenario adult total, forward-modelled over all pathways, so it is independent of serum and of any volume; the same paper's back-calculated intake would be circular and is not used. Gao's 105, 57.5 and 32.5 ng/day/kg are exact but cover "these four direct routes" only, which makes them a lower bound on intake and so a lower bound on the volume. And steady state, the method's one requirement, fails in both: US serum PFOS fell steeply across NHANES 2000-2008 after the 3M phase-out, and Gao's own Figure 2a shows worker PFOS rising to 2011 then falling. Under a decline the method understates clearance and so understates the volume. Treat these two rows as a bound, not an estimate.

It is not a quality score. Abraham's single subject is a more direct measurement than Chiu's nine pooled sites, because Abraham measured a dose and Chiu fitted a curve, and a large *n* behind an assumed or inherited value says nothing about the volume. Three specifics are worth more than the counts:

- **Thompson's PFOS 230 was never calibrated to any sulfonate data.** Thompson calibrated 170 for PFOA against two US communities and then obtained PFOS "based on adjustment of the PFOA value". PFPeS and PFHpS inherit that 230, so the volume used for all three sulfonates in this analysis descends from one PFOA calibration.
- **Chiu's priors were Thompson's numbers**, 170 for PFOA and 230 for PFOS, with PFNA assumed equal to PFOA and PFHxS taken from rodent and monkey data plus an assumption that PFHxS matches PFOS. The Chiu row is therefore not independent of the Thompson row in origin. Chiu's own sensitivity analysis shifted those priors by 20 percent either way and reported nearly identical posteriors, so the posteriors are data-driven; the lineage still belongs on the record.
- **Chiu report their own volumes as high.** Their posteriors are "shifted to larger values as compared with the prior distributions" and "tended to be slightly higher than previously published estimates", which is the same direction every independent estimate in this review points.

### Half-lives, by source


The other term in $t_{1/2} = \ln 2\,V_d/CL$, laid out the same way, in years. Studies covering at least two of the model compounds, plus every study supplying an adopted target. **Bold** marks the adopted value. Intervention arms are excluded throughout, because a treated half-life is not a natural one.


| study | where | people | PFBA | PFBS | PFPeS | PFHxS | PFHpA | PFOA | PFOS | PFNA | PFHpS |
|---|---|:-:|---|---|---|---|---|---|---|---|---|
| Xu 2020 Arvidsjaur airport | Sweden | 17 | — | **0.12** | **0.63** | 2.84/2.86 | **0.17** | 1.48/1.77 | 0.73/0.83/0.92/1.04/1.09/1.27/1.69/2.91 | — | 1.35/1.46 |
| Abraham 2024 controlled oral dose | Germany | 1 | 0.0114 | 0.139 | — | 4.47 | 0.416 | 5.51 | 3.32 | 3.57 | — |
| Zhang 2013 | China | 86 | — | — | — | 7.1/25 | 0.82/1 | 2.1/2.6 | 5.8/18 | — | — |
| Nilsson 2022a Australian firefighters | Australia | 130 | — | — | — | 6/7.8 | — | 2/5 | 6.5 | — | 7.4 |
| Batzella 2024 Veneto | Italy | 213-5860 | — | — | — | **5.39** | — | 1.64/1.78/1.92/2.04/2.36/2.54/2.71/2.83/2.85 | 7.45 | — | — |
| Lyu 2026 Tokyo Tama | Japan | 5-17 | — | — | — | 5.4/5.6/5.7/6.1 | — | 5.1/6.7/8/8.7 | 2.7/3.8/3.9/4 | — | — |
| Rosato 2024 meta-analysis | Europe 53.8%, USA 30.8%, Australia 15.4% | 13 studies | — | — | — | 5.31 | — | 2.73 | 4.7 | — | — |
| Olsen 2007 retired 3M workers | USA | 26 | — | — | — | 8.5 | — | 3.8 | 5.4 | — | — |
| Li 2018 Ronneby | Sweden | 106 | — | — | — | — | — | **2.7** | — | — | — |
| Chang 2008 PFBA workers | USA | 9 | **0.0082** | — | — | — | — | — | — | — | — |
| Yu 2021 New Jersey PFNA | USA (New Jersey) | 68 | — | — | — | — | — | — | — | **3.52** | — |

Years. Several values in one cell are several estimates in one study, usually by sex or sub-cohort.

**PFOS, PFHpS have no bold cell**: the study the adopted target comes from is not in `human_halflife_extended.csv` for those compounds, so the target cannot be traced to a row here. Worth closing, since these are adopted targets.

### The populations


Who each of those studies followed, and how they were exposed. A half-life is a property of a cohort as much as of a compound, and these cohorts are not alike.


| study | country | people | setting | who | exposure |
|---|---|:-:|---|---|---|
| Xu 2020 Arvidsjaur airport | Sweden | 17 | occupational drinking water | employees of Arvidsjaur regional airport; both (35% female); median 50 y (range 24-62) | airport drinking water contaminated by firefighting foam at the fire drill area; clean bottled water supplied from 31 Au |
| Abraham 2024 controlled oral dose | Germany | 1 | controlled oral administration | single healthy male volunteer (self-experiment by the study's own physician); male; 67 y, 82 kg | single oral dose of a mixture of 15 predominantly 13C-labelled PFAS, taken with the volunteer's background PFAS sum belo |
| Zhang 2013 | China | 86 | general population background exposure | general population, paired serum and urine; both, analysed as 'young females' vs 'all males and older females'; two strata: menstruating young females | background dietary and environmental exposure only - no cessation and no contaminated source |
| Nilsson 2022a Australian firefighters | Australia | 130 | occupational | current and former employees of an Australian firefighting services corporation; both (3% female); not reported | AFFF used from the 1980s until 2010, then replaced with fluorine-free foam; firefighters continued to work at PFAS-conta |
| Batzella 2024 Veneto | Italy | 213-5860 | community water | Veneto 'Red Area' residents in the regional health surveillance plan; both (49% male); 14-52 y (median 28) | groundwater contaminated by the Miteni plant (active from the late 1960s); GAC filtration from Aug 2013 |
| Lyu 2026 Tokyo Tama | Japan | 5-17 | community water | long-term residents of the Tama region, western Tokyo; female (all); 53-83 y (mean 70.2, SD 9.5); all amenorrhoeic | groundwater contaminated via a sewage plant handling wastewater from Yokota Air Force Base; contaminated wells withdrawn |
| Rosato 2024 meta-analysis | Europe 53.8%, USA 30.8%, Australia 15.4% | 13 studies | review | systematic review and random-effects meta-analysis; mixed; workers predominantly male; mixed; no study analysed children or adolescents separately | drinking water in all five general-population studies; occupational in all eight worker studies |
| Olsen 2007 retired 3M workers | USA | 26 | occupational | retired fluorochemical production workers, 3M Minnesota; both (7.7% female); mean 61 y (range 55-75) | fluorochemical manufacture; exposure ceased at retirement |
| Li 2018 Ronneby | Sweden | 106 | community water | Ronneby residents supplied by the Brantafors waterworks; both (53% female); 4-84 y (means given per stratum: 7.9 children, 38.1 women, 55.3 men) | firefighting foam used at the adjacent military airfield F17; clean water supplied from Dec 2013 |
| Chang 2008 PFBA workers | USA | 9 | occupational | fluorochemical workers removed from the workplace for more than 7 days; both; adult workers | PFBA occupational exposure; workers removed from the workplace for >7 days |
| Yu 2021 New Jersey PFNA | USA (New Jersey) | 68 | community water | residents of New Jersey communities whose public water systems or private wells had elevated PFNA; both (Rosato: 69.2% female); 20-74 y (Rosato: mean  | PFNA in public water systems and private wells; drinking-water interventions carried out 2014-2016 |

The people column is the range of *n* across that study's rows, which differ because a study often reports a total and then splits it by sex or sub-cohort.

### Per compound


| compound | adopted $V_d$ | basis of $V_d$ | other $V_d$ estimates | $V_d$ spread | adopted $t_{1/2}$ | $t_{1/2}$ source | $t_{1/2}$ spread |
|---|---|---|---|---|---|---|---|
| PFBA | **170** | class default | 106 Abraham renal, 485 EPA | 4.6-fold | 3 d | Chang 2008, PFBA workers | 1.4-fold over 2 sources |
| PFBS | **250** | animal | 86 Abraham renal | n/a, one comparator | 44 d | Xu 2020, Arvidsjaur airport | 2.0-fold over 3 sources |
| PFPeS | **230** | class default | none | — | 230 d | Xu 2020, Arvidsjaur airport | one source only |
| PFHxS | **290** | fitted | 51 Zhang renal, 107 Gao intake, 125 Abraham, 142 Gao renal, 179 Gasiorowski, 287 ATSDR | 5.6-fold | 1969 d | Batzella 2024, Veneto | 8.8-fold over 14 sources (2 intervention arms excluded) |
| PFHpA | **170** | class default | 35 Zhang renal, 60 Fujii renal, 89 Abraham renal | 2.5-fold | 62 d | Xu 2020, Arvidsjaur airport | 5.9-fold over 5 sources |
| PFOA | **430** | fitted | 67 Gasiorowski, 74 Andersson, 121 Abraham, 170 US, 200 ATSDR, 221 Gao intake, 225 OEHHA | 3.4-fold | 986 d | Li 2017e / Li 2018c, Ronneby | 5.9-fold over 38 sources |
| PFOS | **320** | fitted | 93 Andersson, 136 Gao intake, 152 Abraham, 190 Gasiorowski, 199 Egeghy intake, 200 ATSDR, 230 US, 693 OEHHA | 7.5-fold | 1242 d | Li 2018c, Ronneby | 24.7-fold over 23 sources (4 intervention arms excluded) |
| PFNA | **190** | fitted | 124 Abraham, 200 ATSDR | 1.6-fold | 1286 d | Yu 2021, New Jersey | 2 sources agreeing to 1.02-fold |
| PFHpS | **230** | class default | none | — | 1662 d | Li 2022, Ronneby | 5.5-fold over 3 sources |

### Other PFAS with human data, outside the model set


None of these is in the model, because the model needs a binding constant and a half-life for the same compound. They are listed so the gap is visible: most have a half-life and no volume at all, which is PFPeS's problem again.


| compound | human $V_d$ | human $t_{1/2}$, y | source of $t_{1/2}$ |
|---|---|---|---|
| 6:2 Cl-PFESA (F-53B) | **none** | 15.3, 280 | Shi 2016 Cl-PFESA |
| 6:2 FTS | **none** | 0.0113 | Abraham 2024 controlled oral dose |
| DONA | **none** | 0.095 | Abraham 2024 controlled oral dose |
| HFPO-DA (GenX) | **none** | 0.0078, 0.0092 | Abraham 2024 controlled oral dose; Chemours occupational GenX data |
| PFDA | 184 (Abraham 2024) | 2.36 | Abraham 2024 controlled oral dose |
| PFDoDA | 354 (Abraham 2024) | 0.808 | Abraham 2024 controlled oral dose |
| PFHxA | **none** | 0.004, 0.0876, 1.63 | Abraham 2024 controlled oral dose; Russell 2013 ski wax technicians; Xu 2020 Arvidsjaur airport |
| PFPeA | **none** | 0.0014 | Abraham 2024 controlled oral dose |
| PFUnDA | **none** | 1.6 | Abraham 2024 controlled oral dose |
| cC6O4 (perfluoro-dioxolane PFOA replacement) | **none** | 0.504 | Fustinoni 2023 cC6O4 workers |

8 of these 10 have no human volume of any kind. Abraham is the only source of one, and only for the compounds he dosed.

### What the table says


1. **A directly measured volume exists for only 4 of the 9 compounds.** All four are the same 67-year-old man (Abraham 2024). There is no second directly measured human volume for any PFAS.
2. **Of the 7 compounds that have any alternative at all, the adopted value is the highest for 4** (PFBS, PFHxS, PFHpA, PFOA) **and above the geometric mean of the alternatives for 6** (PFBS, PFHxS, PFHpA, PFOA, PFOS, PFNA). Where the model had a choice it took the larger volume, which gives the larger derived clearance and so the smaller inferred reabsorption. The exception is PFBA, where the gmean is pulled above the adopted value by a monkey number (EPA IRIS 2022, 485 mL/kg for PFBA). PFPeS and PFHpS are excluded, having no alternative to be highest of.
3. **PFPeS and PFHpS have exactly one entry each**, both the Thompson PFSA class default of 230 mL/kg, and PFHpS is the compound held out to validate the model.
