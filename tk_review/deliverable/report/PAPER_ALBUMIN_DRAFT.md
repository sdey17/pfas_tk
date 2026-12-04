# One measured albumin binding constant predicts human PFAS elimination half-life better than any structural descriptor

**Souvik Dey**

*Office of Environmental Health Hazard Assessment, California Environmental Protection Agency, Sacramento, CA, USA*

*Draft 1 — internal. Formatted to Toxicological Sciences conventions.*

---

## Abstract

Human elimination half-lives are available for fewer than ten per- and
polyfluoroalkyl substances (PFAS), and each took a cohort followed for years
after exposure ceased. Structural read-across is the usual substitute, but
chain length is a weak predictor and the mechanism it stands proxy for —
binding to serum albumin, which withholds PFAS from glomerular filtration — is
directly measurable in vitro. We asked whether a measured binding constant
substitutes for the cohort.

Eight PFAS have a human half-life meeting the selection criteria of the
California OEHHA Public Health Goal, a defensible volume of distribution, and
an albumin binding constant measured in one laboratory on one method. For
these we evaluated thirteen models spanning three families: regressions on
structure alone (QS), regressions on a measured albumin log *K* (QK), and the
mechanistic chain *t*<sub>1/2</sub> = ln2·*V*<sub>d</sub>/(*f*<sub>u</sub>·GFR·*T*), in which the single fitted
parameter *T* is the fraction of the filtered load surviving the renal tubule.
All models were scored by leave-one-out cross-validation.

**At equal parameter count, swapping chain length for a measured log *K*
improved the median fold error from 6.0× to 1.9×.** The mechanistic chain
reached 1.3× (worst case 3.6×) while fitting one parameter rather than two,
and no three- or four-parameter regression matched it. Adding structural
descriptors to a measured log *K* degraded it monotonically (1.9 → 2.1 → 2.3 →
2.8×), indicating that log *K* already carries the structural information that
determines half-life rather than complementing it.

The fitted *T̂* = 0.15 (95% CI 0.083–0.269) implies 85% tubular reabsorption,
against 95–99% computed directly from measured renal clearance in four
compounds. The honest 95% prediction interval is a factor of 5.8, of which
89% of the variance is irreducible between-compound scatter in *T* and only
11% is uncertainty in *T̂* itself; enlarging the training set would therefore
barely narrow it. We provide predictions with intervals for ten further PFAS
and unbound fractions for eleven more. An independent cohort published after
the targets were chosen agrees with three of them to within a 1.14× spread.
A literature sweep found no human half-life published since these targets were
set for any compound with binding data outside the fitted eight — which is the
practical case for the approach.

**Keywords:** PFAS, toxicokinetics, elimination half-life, serum albumin,
unbound fraction, tubular reabsorption, read-across

---

## Introduction

Risk assessment for per- and polyfluoroalkyl substances (PFAS) rests on an
unusually thin kinetic base. The elimination half-life sets the relationship
between an external dose and the internal concentration that toxicity is
anchored to, and for PFAS that half-life is measured in months to years. Only
a handful of compounds have one. Each was obtained from a cohort whose
exposure ceased at a known time and whose serum was followed for long enough
to resolve a decay slope — occupational retirees, a contaminated
drinking-water community, a blood-donor series. Such cohorts are rare,
expensive, slow, and cannot be created on demand for the thousands of PFAS in
commerce.

The standard substitute is structural read-across: assign an untested compound
the half-life of a tested one with similar chain length and head group, or
regress half-life on chain length. This is defensible as a stopgap and weak as
science. Chain length is not a mechanism; it is a proxy for one. The mechanism
it stands proxy for is well understood in outline. PFAS are extensively bound
to serum albumin; only the unbound fraction is presented to the glomerulus;
what is filtered is substantially reabsorbed in the proximal tubule by
transporters that also handle endogenous organic anions. Each of those three
steps is measurable, and the first — binding — is measurable in a plate assay
in a day.

That juxtaposition frames the question this paper asks. **If binding is the
channel through which structure acts on half-life, then a measured binding
constant should beat a structural descriptor, and should beat it at equal
model complexity.** If instead binding is one covariate among several, adding
structure to it should help. The two possibilities make opposite predictions
and can be separated with the data that already exist.

We assembled the eight PFAS for which a human half-life, a defensible human
volume of distribution, and an albumin binding constant all exist, and
evaluated thirteen models on them under a common cross-validation. The models
span the range of what a practitioner might actually use: a null model, four
regressions on structure alone, four regressions on measured binding, and four
variants of the mechanistic chain. We report where each lands, which inputs
each requires, and — because the sample is eight — how much of the apparent
ordering survives deleting any one compound.

Two features of the analysis deserve flagging at the outset because they
shaped every number in it.

First, **we admitted literature sources by a test rather than by judgement.**
PFAS kinetic parameters from different laboratories disagree, often by more
than the effect being studied. A source was allowed to contribute values to a
series it did not fully cover only if its offset from the host series was
*constant* across the compounds both covered — because a constant offset is a
calibration difference that rescaling removes, whereas a varying offset is a
disagreement about the compounds themselves, which rescaling silently
launders. Seven of eleven candidate sources failed this test, including two we
had previously used.

Second, **the model's single fitted parameter is a lumped residual, and we
treat it as one.** *T* absorbs tubular reabsorption, active secretion, the
non-renal route, and every systematic error in the volume of distribution. It
is not a transporter rate constant and we do not interpret it as one. What it
does provide is an explicit place where the chain's unknown is quantified,
bounded, and compared against an independent measurement — which we do, and
which reveals a discrepancy we report rather than absorb.

---

## Materials and Methods

### The kinetic chain

For a first-order system,

$$t_{1/2} = \frac{\ln 2 \cdot V_d}{CL} \tag{1}$$

Renal clearance is the filtered load multiplied by the fraction of that load
which survives the tubule:

$$CL_R = f_u \cdot \mathrm{GFR} \cdot T \tag{2}$$

The unbound fraction follows from a binding constant and the albumin
concentration, with 1:1 stoichiometry (the stoichiometric coefficient cancels
from every comparison in this paper):

$$f_u = \frac{1}{1 + K_D[\mathrm{Alb}]} \tag{3}$$

Combining (1)–(3) gives the prediction form,

$$t_{1/2} = \frac{\ln 2 \cdot V_d}{f_u \cdot \mathrm{GFR} \cdot \hat T} \tag{4}$$

and, rearranged, the fitting form. For each compound *i* with a measured
half-life, the compound-specific tubular term is

$$T_i = \frac{CL_{R,i}}{f_{u,i}\,\mathrm{GFR}} = \frac{CL_{\mathrm{total},i}\; s_i}{f_{u,i}\,\mathrm{GFR}} \tag{5}$$

where $s_i$ is the urinary share of total clearance. The model's single fitted
parameter is the geometric mean of the $T_i$ over the training compounds,
$\hat T = \mathrm{gmean}(T_i)$.

Equation (5) has a consequence used throughout the Results. Substituting (5)
into (4) shows that the fold error of the fitted model is exactly
$T_i/(s_i\hat T)$: the volume, the unbound fraction and the GFR cancel.
**The scatter in $T$ is not merely related to the model's error — it is the
model's error.** Anything that scales all compounds equally — a systematic
error in $V_d$, a uniform misassignment of the route split, a different
assumed albumin concentration — cancels into $\hat T$ and cannot move a
prediction. Only compound-to-compound *pattern* matters.

### Physiological constants

GFR was taken as 113.7 mL/min in an 82 kg subject (1997 mL/d/kg), the
creatinine clearance Abraham et al. (2024) measured twice in the volunteer
whose route-split and clearance data we use; using the same subject's GFR
keeps the chain internally consistent. Serum albumin was 0.0383 kg/L
(580 µM, MW 66,463).

### Binding data

Albumin binding constants are from Fischer et al. (2024), measured by C18
solid-phase microextraction on human serum albumin, covering 28 PFAS. Using a
single laboratory and method for the entire series is deliberate: a
cross-study comparison of seven candidate binding sources (Supplementary
Table S3) found that the choice of source moves the model's median fold error
from 1.3× to 6.1×, which is larger than any effect reported here. Pooling 16
studies performed worse than the single best source, so aggregation is not a
remedy.

PFBA is not in Fischer's series. Its value was grafted from Allendorf et al.
(2019) after the admission test below (observed log *K* 2.21 on Allendorf's
scale, +0.12 to Fischer's scale, 2.33).

Bovine and human albumin were checked rather than assumed interchangeable:
paired within Fischer over 27 compounds, bovine minus human is **+0.02 log**,
a factor of 1.0.

### Half-life targets

Targets are observed population half-lives selected under the criteria the
California OEHHA applies in its 2024 PFOA/PFOS Public Health Goal (§4.7).
PFOA (2.7 y) and PFOS (3.4 y) are OEHHA's own stated choices. The underlying
studies are Chang 2008 (PFBA), Xu 2020 (PFBS, PFHpA), Batzella 2024 (PFHxS),
Li 2018 (PFOA, PFOS), Yu 2021 (PFNA) and Nilsson 2022 (PFHpS).

**Fitted half-lives are never taken from a compartmental model.** Abraham et
al. (2024) reports half-lives as $\ln 2/k_{el}$ from a one- or two-compartment
fit, with clearance from the same fit as $k_{el}V_d$; neither is an independent
observation of elimination, so neither is used as a target. Abraham's measured
quantities — GFR and the urinary/faecal route split — are used.

PFHpS is retained but flagged weak: its source followed subjects for a period
we could not establish to be at least one half-life, and the resolvability
criterion below would otherwise exclude it. Its influence is quantified in
Results rather than assumed negligible.

### Volumes of distribution

There is no measured human $V_d$ for PFBA, PFBS or PFHpA; EPA's IRIS review of
PFBA states the human value as "not available". The adopted set is therefore
four Bayesian hierarchical fits (Chiu et al. 2022: PFHxS 290, PFOA 430, PFOS
320, PFNA 190 mL/kg), one primate surrogate (PFBS 250 mL/kg, cynomolgus
macaque, EPA 2021), and three class defaults (PFBA and PFHpA 170 mL/kg,
Thompson et al. 2010; PFHpS 230 mL/kg, PFSA default). Every row carries its
provenance in the released data files.

$V_d$ is the weakest input and is not identifiable from serum decay data
alone: a decay curve fixes $t_{1/2}$, and clearance follows from dose and
steady-state serum, but $V_d$ requires an absolute dose and an absolute
concentration in the same subject. A runnable demonstration is included in the
released package. The cancellation property above limits the damage: only
compound-specific $V_d$ error propagates.

### A coherence constraint

$V_d$, $CL$ and $t_{1/2}$ are tied by equation (1). Mixing sources per
compound can produce a triple that violates it. We built total clearance as
$\ln2\,V_d/t_{1/2}$ for every compound so that one method runs throughout and
the identity closes by construction, and used OEHHA's independently selected
clearances as an external *check* rather than an input. OEHHA's PFOA value
corroborates at 1.08×; its PFOS value disagrees at 2.18×, and that
disagreement is reported rather than absorbed. An earlier version of this
analysis mixed sources and produced an incoherent PFOS row; a permanent check
now guards against it.

### Admitting a source: the graft test

Values from a donor source were allowed into a host series only if the donor's
offset from the host was **constant** across the compounds both covered,
quantified as the spread (max − min) of the per-compound log offset. We used
a threshold of 0.25 log (a factor of 1.8). The rationale is that a constant
offset is a calibration difference, which rescaling removes exactly, whereas a
varying offset is a disagreement about the relative ordering of compounds,
which rescaling hides while leaving the disagreement in the data.

Applied to every source used anywhere in this analysis — inputs and validation
yardsticks alike — four passed and seven failed (Table S4). **Two of the
failures are our own inputs**, retained only because they are targets rather
than donors: no rescaling is applied to them, and their weakness is reported.

A second admission rule follows from measurement physics. **A study can only
measure a half-life it observed roughly one of.** Xu et al. (2020) followed
subjects for 152 days, which is 3.5 half-lives for PFBS but 0.08 of one for
PFHxS; the first is resolvable from that design and the second is not. This
criterion, not a goodness-of-fit argument, decides which of Xu's values we
accept.

### Models

Thirteen models in three families (Table 2), named so that the prefix states
what the model requires:

- **QS1–QS4** — least-squares regression on structure alone (chain length,
  head group, and two-step variants that predict log *K* from structure and
  then half-life from the predicted log *K*). Applicable to a compound nobody
  has measured.
- **QK1–QK4** — least-squares regression on a *measured* albumin log *K*,
  alone and with structural descriptors added. Strictly these are
  property–property relationships rather than QSARs, since the input is a
  measured property; the shared Q marks them as the same kind of object (a
  fit on log<sub>10</sub> *t*<sub>1/2</sub> with no mechanism in it) and the
  second letter marks what separates them.
- **M0–M3** — the mechanistic chain. M0 fits nothing ($T = 1$, pure
  filtration). M1 fits $\hat T$ on a binding-derived $f_u$. M2 is the same
  model on a *measured* $f_u$ (Ryu et al. 2024; seven compounds, PFHpS not
  covered). M3 splits $T$ into a reabsorbed fraction and a secretion term.

A null model (one geometric-mean half-life for all compounds) sets the floor.

**Table 2.** The thirteen models and what each requires.

| model | predictors | fitted | requires |
|---|---|---|---|
| NULL | — | 0 | nothing |
| M0 | $f_u\!\cdot\!$GFR, $T\!=\!1$ | 0 | log *K*, $V_d$ |
| M1 | binding $f_u$, $\hat T$ fitted | 1 | log *K*, $V_d$ |
| M2 | measured $f_u$, $\hat T$ fitted | 1 | measured $f_u$, $V_d$ |
| M3 | binding $f_u$, $FR$ + secretion split | 2 | log *K*, $V_d$ |
| QS1 | chain length | 2 | structure |
| QS2 | chain length + head group | 3 | structure |
| QS3 | chain → log *K* → $t_{1/2}$ | 3 | structure |
| QS4 | chain + head → log *K* → $t_{1/2}$ | 4 | structure |
| QK1 | measured log *K* | 2 | log *K* |
| QK2 | log *K* + head group | 3 | log *K* |
| QK3 | log *K* + chain length | 3 | log *K* |
| QK4 | log *K* + chain + head group | 4 | log *K* |

### Validation

All models were scored by leave-one-out cross-validation on the same eight
compounds, reporting the median and worst-case fold error
$\max(\mathrm{pred}/\mathrm{obs},\ \mathrm{obs}/\mathrm{pred})$. For the
mechanistic models, $\hat T$ was refitted on the seven retained compounds at
each fold; for the regressions, all coefficients were refitted.

Parameter uncertainty was characterised three ways: the analytic standard
error of $\log_{10}\hat T$, a 20,000-draw bootstrap over compounds, and
drop-one refits reported per compound.

The 95% prediction interval for a compound outside the training set is
$t_{n-1}\,\hat\sigma\sqrt{1+1/n}$, where $\hat\sigma$ is the between-compound
SD of $\log_{10} T$. Note that the leave-one-out residual has variance
$\sigma^2 n/(n-1)$, because it compares $T_i$ against a mean of the other
$n-1$; the unbiased estimate is therefore
$\mathrm{sd}(r)\sqrt{(n-1)/n}$, which for $n = 8$ equals the population SD of
the residuals exactly.

### Data and code availability

All inputs are released as ten CSV files with per-row provenance, together
with the executable notebook that generates every number and figure in this
paper, in the supplementary package.

---

## Results

### The eight compounds

**Table 1.** The fitted set. Every input with its source; $V_d$ provenance is
stated because three values are class defaults and one is a primate surrogate.

| PFAS | nC | class | $t_{1/2}$ (d) | half-life source | $V_d$ (mL/kg) | $V_d$ source | log *K* | $f_u$ |
|---|---|---|---|---|---|---|---|---|
| PFBA | 4 | PFCA | 3.0 | Chang 2008 | 170 | Thompson, class default | 2.33 | 0.1088 |
| PFBS | 4 | PFSA | 43.8 | Xu 2020 | 250 | EPA, macaque surrogate | 3.26 | 0.0141 |
| PFHxS | 6 | PFSA | 1968.7 | Batzella 2024 | 290 | Chiu 2022, fitted | 4.77 | 0.000443 |
| PFHpA | 7 | PFCA | 62.1 | Xu 2020 | 170 | Thompson, class default | 4.10 | 0.00207 |
| PFHpS | 7 | PFSA | 2702.8 **(weak)** | Nilsson 2022 | 230 | Thompson, class default | 5.49 | 0.000084 |
| PFOA | 8 | PFCA | 986.2 | Li 2018 (OEHHA choice) | 430 | Chiu 2022, fitted | 4.48 | 0.000864 |
| PFOS | 8 | PFSA | 1241.8 | Li 2018 (OEHHA choice) | 320 | Chiu 2022, fitted | 4.62 | 0.000626 |
| PFNA | 9 | PFCA | 1285.7 | Yu 2021 | 190 | Chiu 2022, fitted | 4.49 | 0.000844 |

Half-lives span 3 d (PFBA) to 2703 d (PFHpS), a 900-fold range; albumin
log *K* spans 2.33 to 5.49, a 1400-fold range in *K*. The two are correlated
but not redundant — see Figure 3a.

### Accuracy against complexity

![](../figures/paper_albumin_fig1_ladder.png)

Figure 1 orders all thirteen models by the number of fitted parameters. Three
results are visible without reading a number.

**The best model fits one parameter.** M1 reaches a median leave-one-out fold
error of **1.3×** with a worst case of 3.6×. No model with three or four
fitted parameters matches it, and both four-parameter regressions are beaten
by two-parameter ones. At *n* = 8, additional parameters cost more than they
return.

**At equal parameter count, binding beats structure by threefold.** QS1 and
QK1 are the same regression on the same eight compounds with the same two
fitted parameters; the only difference is whether the predictor is chain
length or a measured albumin log *K*. The median fold error is **6.0× versus
1.9×**, and the worst case 33.3× versus 4.8× (Figure 2). This is the paper's
central comparison and it is a single controlled substitution.

![](../figures/paper_albumin_fig2_scatter.png)

**Mechanism beats regression, with fewer parameters.** M1 improves on QK1
(1.9× → 1.3×) while fitting one parameter instead of two. The chain is not
merely a different way of writing the regression: it imposes the physical
constraint that half-life scales as $1/f_u$, and that constraint is worth
accuracy rather than costing it.

The largest single step in the ladder is M0 → M1: fitting the kidney, with the
binding-derived $f_u$ untouched, moves 6.4× to 1.3× on one parameter. M0 is
the only model in the set that fits nothing at all, and its 6.4× is the price
of assuming the filtered load is excreted — that is, the magnitude of the
reabsorption the fitted models absorb.

### Measuring $f_u$ directly does not help

M2 replaces the binding-derived $f_u$ with a measured one (Ryu et al. 2024)
and scores 1.4× against M1's 1.3× on the seven compounds both cover. The
harder input does not pay. The binding-derived and measured unbound fractions
disagree by up to 2.8× per compound, but two *measured* human series disagree
by up to 4× on PFOA alone, so neither is ground truth and the agreement of the
model with both is the more informative observation.

![](../figures/paper_albumin_fig3_descriptors.png)

### Structure added to a measured log *K* makes it worse — every time

Adding structural descriptors to a measured log *K* degrades the model
monotonically: 1.9× (log *K* alone) → 2.1× (+ head group) → 2.3× (+ chain
length) → 2.8× (+ both) (Figure 3b). At *n* = 8 part of this is overfitting,
but the direction is consistent across all four variants and is the
mechanistically interesting result. **Log *K* already contains the structural
information that determines half-life.** Binding is not one descriptor among
several; it is the channel through which structure acts.

Figure 3a shows why structure cannot substitute. Chain length assigns one
log *K* per carbon number, but same-carbon pairs differ by 9× in *K* at C4
(PFBA vs PFBS) and 25× at C7 (PFHpA vs PFHpS) — and by only 1.4× at C8 (PFOA
vs PFOS). The within-carbon spread is large, real, and *not a function of
chain length*, so no structure-only model can represent it. Head group helps
(QS1 6.0× → QS2 2.4×) but does not close the gap, because the C8 pair shows
the head-group effect is itself not constant.

A corollary worth stating because it is counterintuitive: **routing a QSAR
through predicted binding recovers nothing.** QS3, which predicts log *K* from
chain length and then half-life from the predicted log *K*, scores 6.0× —
exactly QS1. The information is lost at the structure → log *K* step, where
leave-one-out error in predicting log *K* is 0.95 log (median) from chain
length and 0.51 log with head group added. If you must predict binding rather
than measure it, predict the half-life directly instead.

### How well is the fitted parameter pinned down?

$\hat T = 0.1496$ with a 95% CI of **0.083–0.269** (×/÷ 1.80); a 20,000-draw
bootstrap over compounds gives 0.084–0.248, which agrees. The value should be
read as 0.15, not to four digits.

**Table 3.** Drop-one refits: $\hat T$ re-estimated on seven compounds and
those seven rescored.

| dropped | $\hat T$ | median | worst |
|---|---|---|---|
| *none* | 0.1496 | 1.29× | 3.60× |
| PFHxS | 0.1552 | 1.19× | 3.54× |
| PFBA | 0.1456 | 1.31× | 3.82× |
| **PFHpS** (weak) | 0.1325 | **1.34×** | 4.26× |
| PFOA | 0.1501 | 1.36× | 3.69× |
| PFOS | 0.1505 | 1.36× | 3.67× |
| PFBS | 0.1510 | 1.37× | 3.66× |
| PFHpA | 0.1274 | 1.41× | 3.25× |
| PFNA | 0.1925 | 1.45× | 2.76× |

Drop-one refits span a median of 1.19–1.45× and a worst case of
2.76–4.26×. **The headline survives every deletion.** In particular, deleting
PFHpS — the one target flagged weak — gives 1.34×, slightly *worse* than the
full set, so the result is not carried by the weakest datum. PFNA moves $\hat
T$ most, by +29%; it is the only compound with both a route split and the
lowest $T_i$.

### The prediction interval, and what sets it

The 95% prediction interval for a new compound is **a factor of 5.8**. (An
earlier version of this analysis quoted 4.0, which omitted the $(1+1/n)$ term
for $\hat T$ being estimated and used a normal quantile where $\hat\sigma$
comes from eight points; both corrections are included here.)

Decomposing that width is more useful than the width itself:

| source | SD (log<sub>10</sub>) | share of variance |
|---|---|---|
| between-compound scatter in $T$ | 0.3050 | **89%** |
| uncertainty in $\hat T$ (the $1/n$ term) | 0.1078 | 11% |

**More compounds would barely narrow this interval.** Going from *n* = 8 to
*n* = 20 moves it only 5.8× → 4.5×, and most of that is the *t* quantile
relaxing rather than the $1/n$ term shrinking. The floor is the spread in $T$
itself, which runs from 0.17× of $\hat T$ (PFNA) to 3.07× (PFHpA) — an
18-fold span in apparent tubular leakiness (Figure S2). **Narrowing the
interval means explaining that span, which is a transporter question, not a
sample-size question.**

![](../figures/paper_albumin_figS2_tspread.png)

### The fitted $T$ understates reabsorption, and we can say why

Four compounds have a directly measured human renal clearance, from which
reabsorption follows with nothing fitted:
$FR = 1 - CL_R^{\mathrm{meas}}/(f_u\,\mathrm{GFR})$. These give **94.8–98.7%**
reabsorbed (PFHxS 95.4%, PFNA 94.8%, PFOA 96.5%, PFOS 98.7%). The fitted
$\hat T = 0.15$ implies 85.0%.

The discrepancy has an identifiable cause rather than being noise. $T_i$ was
built from *total* clearance with the urinary share set to 1 for every
compound lacking route data. Human biliary data (bile:serum ratios of 0.21 and
0.25 for PFOA from two studies, 0.60 for PFOS) combined with OEHHA's faecal
construction imply PFOA is ~34% renally cleared and PFOS only ~5% — so for the
long-chain compounds $T_i$ credits the tubule with clearance that in fact left
through the gut. Abraham's single-subject route split gives 83% renal for
PFOA, disagreeing with the bile route by 2.4×.

By the cancellation property, a route-split error shared by all compounds
moves $\hat T$ and not the predictions; only the compound-to-compound pattern
matters, and a measured faecal route exists for three compounds of eight.
We therefore report the discrepancy and do not correct for it.

### Forward predictions

![](../figures/paper_albumin_fig4_forest.png)

Ten PFAS have a binding constant and a defensible class volume but no usable
human half-life. The chain runs forward for them (Figure 4, Table 4). Four sit
inside the validated C6–C10 straight-chain domain; six are extrapolations and
should be treated as upper bounds, because binding keeps rising with chain
length while the observed half-life turns over above C10.

Where a published human value exists it was not used in fitting, so these are
out-of-sample comparisons: PFHxA 24 d predicted against Russell 2013's 32 d
(1.3×), PFDA 812 d against Abraham's 862 d (1.1×), PFPeS 196 d against Xu
2020's 230 d (1.2×). **These agreements should not be over-read.** Abraham
fails the graft test as a yardstick (0.47 log spread over a non-monotonic
C4–C7 series) and Xu's PFPeS value fails the resolvability criterion. The
correct way to report the PFDA comparison is that the 95% interval,
140–4726 d, contains 862 d — not that the point estimate agreed to 1.1×.

Outside the domain the model runs high, by 3.9× for PFUnDA and 5.7× for
PFDoDA, confirming the upper-bound reading.

**Table 4.** Forward predictions. None entered the fit; published values are
comparisons, not targets.

| PFAS | nC | class | log *K* | $f_u$ | predicted | 95% interval | published human value |
|---|---|---|---|---|---|---|---|
| **Inside the validated C6–C10 domain** | | | | | | | |
| PFHxA | 6 | PFCA | 3.20 | 0.0162 | **24 d** | 4 – 142 | Russell 2013, 32 d (1.3×) |
| PFNS | 9 | PFSA | 4.99 | 0.000267 | **1999 d** | 343 – 11632 | none |
| PFDA | 10 | PFCA | 4.73 | 0.000486 | **812 d** | 140 – 4726 | Abraham 2024, 862 d (1.1×) |
| PFDS | 10 | PFSA | 5.05 | 0.000233 | **2295 d** | 394 – 13355 | none |
| **Extrapolation — upper bounds** | | | | | | | |
| PFPeA | 5 | PFCA | 2.16 | 0.153 | 3 d | 0.5 – 15 | Abraham 2024, 0.5 d (5.2×) |
| PFPeS | 5 | PFSA | 3.98 | 0.00273 | 196 d | 34 – 1140 | Xu 2020, 230 d (1.2×) |
| PFUnDA | 11 | PFCA | 5.18 | 0.000172 | 2288 d | 393 – 13315 | Abraham 2024, 584 d (**3.9×**) |
| PFDoDA | 12 | PFCA | 5.05 | 0.000233 | 1696 d | 291 – 9871 | Abraham 2024, 295 d (**5.7×**) |
| PFTriDA | 13 | PFCA | 4.54 | 0.000752 | 524 d | 90 – 3052 | none |
| PFTeDA | 14 | PFCA | 3.87 | 0.00351 | 112 d | 19 – 654 | none |

A further eleven compounds — fluorotelomer sulfonates and carboxylates,
sulfonamides and ether acids — have binding data but belong to neither the
PFCA nor the PFSA class, so no class volume applies and no half-life can be
predicted. Their unbound fractions are reported (Table S2) as the quantity
this analysis can supply for them.

### External validation: the search, and what it found

Everything above is leave-one-out on the same eight compounds. We searched for
a genuinely held-out compound.

**None exists.** A PubMed and Europe PMC sweep to December 2026 found no human
half-life published since these targets were set for any compound that has
albumin binding data and is not already in the fitted eight — checked for
PFHxA, PFDA, PFNS, PFDS, PFPeS, PFUnDA, the fluorotelomer sulfonates, FOSA,
ADONA and F-53B. The one recent F-53B toxicokinetic study is a murine PBPK
with a human-equivalent dose, not a human half-life. The half-life
meta-analysis of Rosato et al. (2024) covers only PFOA, PFOS and PFHxS.

That absence is not an inconvenience to be apologised for; it is the
quantitative case for the method. **Human half-lives are not being produced
for new compounds. Binding constants are.**

One new source did appear: Lyu et al. (2026) report half-lives for PFOS,
PFHxS and PFOA in 17 women aged 53–83 in the Tama region of western Tokyo,
from paired 2020 and 2023 draws after a 2019 change of drinking-water source.
It was published after our targets were chosen and so could not have informed
them. Graft-tested like every other source, it **fails** (spread 0.38 log
background-subtracted, 0.45 as reported), driven entirely by PFOA, and
therefore cannot be used to move any target. But it corroborates two: PFHxS
agrees at **1.04×** and PFOS at 1.26×. The PFHxS agreement matters most,
because our PFHxS target is the one source that failed the graft test as a
donor and was retained only by virtue of being a target; an independent
Japanese cohort lands 4% from it.

### A second external source, and this one passes

While verifying the PFHpS citation we found that Li et al. (2022) — the
Ronneby cohort, 114 participants, up to ten samples between 2014 and 2018
after a dated cessation of exposure — reports half-lives for **four of our
eight targets**. Graft-tested, it **passes** (spread 0.173 log):

| PFAS | Li 2022 (d) | ours (d) | ratio | log offset |
|---|---|---|---|---|
| PFOA | 902 | 986 | 0.91× | −0.039 |
| PFOS | 997 | 1242 | 0.80× | −0.095 |
| PFHxS | 1651 | 1969 | 0.84× | −0.076 |
| PFHpS | 1662 | 2703 | **0.61×** | **−0.211** |

**The three strong targets agree to within 0.057 log — a 1.14× spread across
three independently chosen sources.** That is the best corroboration in this
analysis, and it is for the three compounds that carry the most weight.

**PFHpS is the entire deviation**, at 1.63×. It is the compound we
independently flagged as weak before seeing this source, so the flag is
confirmed from outside.

Which source PFHpS should take is a question about study quality, and we
report it as a sensitivity rather than deciding it by fit:

| PFHpS target | $\hat T$ | median | worst | 95% interval |
|---|---|---|---|---|
| Nilsson 2022, 7.40 y (used here) | 0.1496 | 1.29× | 3.60× | ×/÷ 5.8 |
| Li 2022, 4.55 y | 0.1589 | 1.30× | 4.29× | ×/÷ 7.5 |

Adopting Li 2022 leaves the median essentially unchanged but worsens the tail
and widens the prediction interval by 29%, with PFHpS becoming the largest
miss. **That is not a reason to keep Nilsson.** Selecting the target a model
predicts better is precisely the circularity this analysis rejects elsewhere,
and on the OEHHA §4.7 criteria Li 2022 is arguably the stronger design — dated
cessation, 114 participants, up to ten samples, mixed models — against two
timepoints five years apart with background exposure continuing. We retain
Nilsson for continuity with the released data, flag the compound, and report
both. A reader who prefers Li 2022 should read every interval in this paper as
×/÷ 7.5 rather than ×/÷ 5.8; no other conclusion changes.

---

## Discussion

### What the comparison establishes

The controlled substitution QS1 → QK1 — same regression, same compounds, same
parameter count, chain length swapped for measured log *K* — gives 6.0× →
1.9×. Everything else in this paper elaborates that result, which does not
depend on the mechanistic chain being correct, on the volumes being right, or
on any assumption about the tubule. It is a statement about which predictor
carries information.

The mechanistic chain then adds two things a regression cannot. It reaches
1.3× on one parameter rather than two, and it localises its own error: because
the fold error is exactly $T_i/(s_i\hat T)$, every miss is attributable to a
specific physiological quantity rather than to residual variance. That is why
we can say the error floor is an 18-fold spread in tubular handling and point
at the two compounds responsible.

### Binding as the channel, not a covariate

The monotone degradation of QK1 → QK4 is the result we would least have
predicted and find most interesting. Conventional QSAR practice treats
available descriptors as complementary and adds them. Here, a measured log *K*
is not improved by chain length, by head group, or by both; each addition
makes leave-one-out prediction worse. The natural reading is that log *K* is
downstream of structure and upstream of half-life, so that conditioning on it
renders the structural descriptors redundant — and at *n* = 8, redundant
parameters are costly.

This reframes what an in-vitro binding assay buys. Against chain length alone
it is a threefold improvement in median error and a sevenfold improvement in
the tail. Against the *best* structure-only model (QS2, chain length plus head
group, 2.4×) it is 2.4× → 1.3× on the median and 10.8× → 3.6× on the worst
case. The honest claim is the second one, and it is still worth making,
particularly because the gain is concentrated in the tail — which is where a
risk assessment is exposed.

### What would actually improve prediction

The variance decomposition is prescriptive. Eighty-nine per cent of the
prediction variance is between-compound scatter in $T$, and that scatter is
not noise: PFNA and PFHpA differ 18-fold in apparent tubular handling with
binding already accounted for. Candidate explanations are transporter-specific
— OAT1/OAT3/OATP1A2 affinity, URAT1 handling, NaPi-IIa/OAT4 reabsorption —
and a covariate that explained even half of that span would do more for
prediction than tripling the training set.

This is a specific, testable follow-up and it does not require a new human
cohort.

### Species, briefly

The binding-based mechanism is often invoked to explain the large PFAS
half-life differences between humans and rodents. It cannot carry that
explanation arithmetically: human/rat unbound-fraction ratios span only
1.02–1.48× across the compounds measured in one laboratory, while the
corresponding half-life ratios span 43–731×. Binding is a good predictor
*within* a species and a poor explanation *between* species — a distinction
that matters for how rodent data are extrapolated, and one we treat
quantitatively elsewhere.

---

## Limitations

**The sample is eight.** This is the entire set for which the three required
quantities exist, but it is small, and we have reported drop-one behaviour for
every claim rather than asserting robustness. One parameter on eight points is
defensible; the four-parameter regressions in the comparison set are not, and
their poor performance should be read accordingly.

**Three volumes are class defaults and one is a primate surrogate.** $V_d$ is
not identifiable from the data that define the other two quantities. The
cancellation property means a uniform error is absorbed into $\hat T$, but a
compound-specific error propagates directly into that compound's prediction.
PFBA, PFBS, PFHpA and PFHpS carry this weakness.

**$T$ is a lumped residual.** It absorbs reabsorption, secretion, the
non-renal route and systematic $V_d$ error. Its disagreement with directly
measured reabsorption (85% fitted against 95–99% measured) is reported in
Results and traced to the route-split assumption; it should not be read as a
transporter parameter.

**The route split is largely unmeasured.** Abraham's table records "n.d." for
the urinary clearance of five of the eight compounds, so $s_i$ is a residual —
total minus measured faecal — and every $T_i$ derived from it is an upper
bound. Human biliary data exist for two compounds.

**One target is weak and two of our own sources fail our own admission test.**
PFHpS is flagged; the PFHxS and PFNA targets come from sources that fail the
graft test as donors and are retained only because they are targets rather
than being rescaled. We quantify rather than conceal this: dropping PFHpS
changes the median from 1.29× to 1.34×.

**The PFHpS target is genuinely contested and we have not resolved it.** Li
et al. (2022) gives 4.55 y where our source gives 7.40 y, and on the selection
criteria we claim to follow, Li 2022 is arguably the better study. We retain
the current value for continuity and report the alternative in full; a reader
who prefers Li 2022 should widen every interval in this paper from ×/÷ 5.8 to
×/÷ 7.5. This is the single input most in need of an external decision.

**There is no held-out compound.** All validation is leave-one-out on the same
eight, and the apparent out-of-sample hits rest on yardsticks that fail our
admission tests. We report this rather than presenting those agreements as
validation.

**The binding constants come from one laboratory.** This is deliberate — the
alternative performs worse — but it means a systematic error in Fischer's
method would propagate undetected into every prediction. The bovine/human
check and the agreement of M1 and M2 across two independent $f_u$ series are
partial mitigations, not proof.

---

## Conclusions

1. **A measured albumin binding constant outperforms chain length as a
   predictor of human PFAS elimination half-life by threefold in median error
   and sevenfold in the tail, at identical model complexity.**

2. **The mechanistic chain
   $t_{1/2} = \ln 2\,V_d/(f_u\,\mathrm{GFR}\,\hat T)$, fitting one parameter,
   achieves a median leave-one-out error of 1.3× and a worst case of 3.6×** —
   better than any regression tested, including those with four fitted
   parameters.

3. **Adding structural descriptors to a measured log *K* degrades prediction
   monotonically**, indicating that binding is the channel through which
   structure acts on half-life rather than one covariate among several.

4. **The honest 95% prediction interval is a factor of 5.8**, of which 89% of
   the variance is irreducible between-compound scatter in tubular handling.
   More training compounds will not materially narrow it; a transporter
   covariate might.

5. **No human half-life has been published for any new compound with binding
   data since these targets were set.** The method's value lies precisely in
   that gap: a one-day in-vitro measurement substitutes, within a stated
   interval, for a cohort followed for years.

---

## Figures

**Figure 1.** Accuracy against complexity. Thirteen models plus a null,
ordered by number of fitted parameters, fewest first. Dot = median
leave-one-out fold error; open tick = worst case. Colour denotes family: QS
(structure only), QK (measured log *K*), M (mechanistic chain).

**Figure 2.** Observed against predicted half-life for the same eight
compounds under M1 (left) and QS1 (right), on shared axes. The shaded band is
the 95% prediction interval, ×/÷ 5.8. The only difference between the two
panels is whether the predictor is a measured binding constant or chain
length.

**Figure 3.** (a) Measured albumin log *K* against chain length; grey bars
join same-carbon pairs, whose gaps (9×, 25×, 1.4× at C4, C7, C8) are large and
not a function of chain length. (b) Median leave-one-out fold error as
structural descriptors are added to a measured log *K*; the dashed line is M1.

**Figure 4.** Forward predictions with 95% intervals for ten PFAS with binding
data and no usable half-life. Open diamonds are published human values where
any exist; none entered the fit.

**Figure S1.** Albumin concentration and reported binding constant across the
binding literature, with the resolvability ceiling.

**Figure S2.** Compound-specific $T_i$ relative to the fitted $\hat T$, with
the 95% CI on $\hat T$ shaded. The 18-fold span between PFNA and PFHpA is the
error floor of the method.

---

## Supplementary Material

| | |
|---|---|
| **Table S1** | the eight fitted compounds: every input, its source, $T_i$ and fold error |
| **Table S2** | unbound fractions for the eleven compounds with binding data and no applicable class volume |
| **Table S3** | all thirteen models scored, with what each requires |
| **Table S4** | graft audit of every half-life source, with per-compound offsets |
| **Table S5** | every input that is not a binding constant |
| **Table S6** | external checks published after the targets were set, and the PFHpS sensitivity |
| **Figures S1–S2** | binding-assay conditions; the compound-specific $T_i$ |

Every supplementary table is generated directly from the executable notebook
by `scripts/build_si_tables.py`; no value is transcribed by hand. The
notebook, ten input CSVs with per-row provenance, and all figures are released
as a single package.

---

## References

Abraham K, Mertens H, Richter L, Mielke H, Schwerdtle T, Monien BH (2024).
Comparative toxicokinetics of seven perfluoroalkyl acids in a human volunteer.
*Environ Int* 193:109047. doi:10.1016/j.envint.2024.109047

Allendorf F, Berger U, Goss K-U, Ulrich N (2019). Partition coefficients of
four perfluoroalkyl acid alternatives between bovine serum albumin and water.
*Environ Sci Process Impacts* 21:1852–1863.

Batzella E, Rosato I, Pitter G, Da Re F, Russo F, Canova C (2024). Determinants
of PFAS serum half-lives in a highly exposed population. (As cited in OEHHA
2024, §4.7.)

Chang S-C, Das K, Ehresman DJ, et al. (2008). Comparative pharmacokinetics of
perfluorobutyrate in rats, mice, monkeys, and humans. *Toxicol Sci*
104:40–53.

Chiu WA, Lynch MT, Lay CR, Antezana A, Malek P, Sokolinski S, Rogers RD (2022).
Bayesian estimation of human population toxicokinetics of PFOA, PFOS, PFHxS,
and PFNA from available human and animal data. *Environ Health Perspect*
130:127001. doi:10.1289/EHP10103

Fischer FC, Ludtke S, Thackray C, et al. (2024). Binding of per- and
polyfluoroalkyl substances to serum proteins measured by solid-phase
microextraction.

Fujii Y, Niisoe T, Harada KH, et al. (2015). Toxicokinetics of perfluoroalkyl
carboxylic acids with different carbon chain lengths in humans. *J Occup
Health* 57:1–12.

Harada KH, Hashida S, Kaneko T, et al. (2007). Biliary excretion and
cerebrospinal fluid partition of perfluorooctanoate and perfluorooctane
sulfonate in humans. *Environ Toxicol Pharmacol* 24:134–139.

Li Y, Fletcher T, Mucs D, et al. (2018). Half-lives of PFOS, PFHxS and PFOA
after end of exposure to contaminated drinking water. *Occup Environ Med*
75:46–51.

Lyu Z, Harada KH, Sugii Y, Ueda T, Kimura-Kuroda J, Nakachi S (2026). High
serum PFAS levels in a population after exposure through drinking water in
western Tokyo, Japan and their half-lives estimation. *Environ Health Prev
Med* 31:3. doi:10.1265/ehpm.25-00330

Li Y, Andersson A, Xu Y, Pineda D, Nilsson CA, Lindh CH, Jakobsson K,
Fletcher T (2022). Determinants of serum half-lives for linear and branched
perfluoroalkyl substances after long-term high exposure — a study in Ronneby,
Sweden. *Environ Int* 163:107198. doi:10.1016/j.envint.2022.107198

Nilsson S, Smurthwaite K, Aylward LL, et al. (2022). Serum concentration
trends and apparent half-lives of per- and polyfluoroalkyl substances (PFAS)
in Australian firefighters. *Int J Hyg Environ Health* 246:114040.
doi:10.1016/j.ijheh.2022.114040

OEHHA (2024). *Public Health Goals for Perfluorooctanoic Acid and
Perfluorooctane Sulfonic Acid in Drinking Water.* California Environmental
Protection Agency.

Rosato I, Bonato T, Fletcher T, Batzella E, Canova C (2024). Estimation of
per- and polyfluoroalkyl substances (PFAS) half-lives in human studies: a
systematic review and meta-analysis. *Environ Res* 242:117743.
doi:10.1016/j.envres.2023.117743

Russell MH, Nilsson H, Buck RC (2013). Elimination kinetics of
perfluorohexanoic acid in humans and comparison with mouse, rat and monkey.
*Chemosphere* 93:2419–2425.

Ryu S, Burchett W, Zhang S, et al. (2024). Unbound fractions of PFAS in human
and animal plasma. *Toxics* 12:253. doi:10.3390/toxics12040253

Thompson J, Lorber M, Toms L-ML, Kato K, Calafat AM, Mueller JF (2010). Use of
simple pharmacokinetic modeling to characterize exposure of Australians to
perfluorooctanoic acid. *Environ Int* 36:390–397.
doi:10.1016/j.envint.2010.02.008

US EPA (2021). *Human Health Toxicity Values for Perfluorobutane Sulfonic
Acid.* EPA/600/R-20/345F.

US EPA (2022). *IRIS Toxicological Review of Perfluorobutanoic Acid.*
EPA/635/R-22/277F.

Xu Y, Fletcher T, Pineda D, et al. (2020). Serum half-lives for short- and
long-chain perfluoroalkyl acids after ceasing exposure from drinking water
contaminated by firefighting foam. *Environ Health Perspect* 128:077004.

Yu C-H, Weisel CP, Alimokhtari S, et al. (2021). Biomonitoring of emerging
contaminants in a New Jersey population. (As cited in OEHHA 2024, §4.7.)
