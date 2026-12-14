# Vd, elimination routes, and three new models

Souvik Dey · OEHHA · prepared for this week's meeting

Six findings. Every number is regenerable from the named script; the fuller
working, with caveats and sources, is in `MEETING_HANDOUT.md`.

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

## 3. Two of eight route splits are measured

| PFAS | Harada 2007 | Andersson 2025 | |
|---|---|---|---|
| PFOA | 20% urinary | 63% urinary | **3.2× apart** |
| PFOS | 14% urinary | 20% urinary | 1.4× apart |

PFOS agrees; the conflict is one compound, not the method. Biliary clearance
exceeds *total body* clearance by 7-fold for PFOA and 28-fold for PFOS,
which is only possible because 89% and 97% of biliary secretion is
reabsorbed enterohepatically — so a faecal *share* and a biliary *clearance*
are different quantities. Substituting Harada's PFOA share moves the fit
from 1.46×/5.15× to 1.58×/6.07×, so the choice is not free.

*`meeting_brief_vd_and_routes.py`*

## 4. The sex difference is not the kidney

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

## 5. Three new models, all three fail

| model | result |
|---|---|
| **M4** secretion/reabsorption balance | *r* = −0.13 against **−0.65** for chain length |
| **M5** saturable tubule | fits, but implies $K_m$ four to five orders of magnitude too tight |
| **M6** pooled log *K* | 1.46× → **3.55×** |

M1 reaches 1.46× on one fitted parameter and the ladder already peaks at
two, so these tested mechanisms rather than adding regressors. None failed
because the model was wrong.

*`build_models_m4_m6.py`*

## 6. Why M4 could not have worked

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

1. Resolve the PFOA route split. One compound, both papers published, and it
   moves the fit.
2. Fill the CL column for all twelve compounds and extend the three-way
   audit from the four it covers. CL follows from $\ln 2\,V_d/t_{1/2}$
   wherever two terms exist, and where a source's three do not close, that
   identifies which one it assumed.
3. Close the infant Vd gap. Every Vd is a healthy adult; PHGs protect
   infants; Vd tracks body water, ~75% of mass at birth against ~60% in
   adults.

The decision for the group: publish with $T$ as a fitted residual, now that
the reason is documented rather than assumed, or wait on measurements nobody
has scheduled.
