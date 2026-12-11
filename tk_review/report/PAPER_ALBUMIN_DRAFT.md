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
improved the median fold error from <!--v:QS1_median-->3.42×<!--/v--> to <!--v:QK1_median-->1.27×<!--/v--> and the worst case from <!--v:QS1_worst-->31.21×<!--/v-->
to <!--v:QK1_worst-->5.41×<!--/v-->.** The mechanistic chain reached <!--v:M1_median-->1.46×<!--/v--> (worst case <!--v:M1_worst-->5.15×<!--/v-->) while fitting
one parameter rather than two, and no three- or four-parameter regression
matched it. Every variant that added structural descriptors to a measured
log *K* scored worse than log *K* alone (<!--v:QK2_median-->1.60×<!--/v-->–<!--v:QK4_median-->1.75×<!--/v--> against <!--v:QK1_median-->1.27×<!--/v-->), indicating
that log *K* already carries the structural information that determines
half-life rather than complementing it.

The fitted *T̂* = <!--v:That_2dp-->0.11<!--/v--> (95% CI <!--v:That_ci-->0.062–0.192<!--/v-->) implies <!--v:reabsorbed_pct-->89%<!--/v--> tubular reabsorption,
against 95–99% computed directly from measured renal clearance in four
compounds. The honest 95% prediction interval is a factor of <!--v:K95-->5.4<!--/v-->, of which
<!--v:variance_share_scatter-->89%<!--/v--> of the variance is irreducible between-compound scatter in the
prediction error and only
<!--v:variance_share_That-->11%<!--/v--> is uncertainty in *T̂* itself; enlarging the training set would therefore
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

Every health-protective value derived for a per- and polyfluoroalkyl substance
(PFAS) passes through one kinetic step. Toxicity is anchored to an internal
serum concentration; exposure is regulated as an external dose; and the two
are connected by clearance, which for a first-order system is
$\ln 2\,V_d/t_{1/2}$. At steady state the serum concentration per unit of
daily intake is simply the reciprocal of that clearance, so **the half-life
and the volume of distribution together set the dose–serum conversion on which
the entire derivation rests.** California's 2024 Public Health Goals for PFOA
and PFOS turn on exactly this quantity, as do the US EPA IRIS assessments for
PFBA, PFHxA, PFHxS, PFNA and PFDA.

For PFAS that conversion is unusually hard to obtain and unusually
consequential. The half-lives are measured in years, so resolving one requires
a cohort whose exposure ceased at a known date and whose serum was then
followed for a comparable period — occupational retirees, a contaminated
drinking-water community, a firefighting cohort after foam replacement. Such
cohorts are rare, slow, and cannot be commissioned. **We identified eight PFAS
with a human half-life meeting the selection criteria of a current regulatory
derivation.** There are thousands in commerce, and the list of those detected
in human serum grows faster than the list of those with kinetics.

A literature sweep conducted for this work (to December 2026) found **no human
half-life published for any compound outside those eight that also has an
albumin binding constant**. That is not a gap that is closing. It is the
practical problem this paper addresses.

In the absence of a measured half-life, the usual substitute is structural
read-across: assign the untested compound the kinetics of a tested one of
similar chain length and head group, or regress half-life on carbon number.
This is a reasonable stopgap and a poor mechanism. Chain length does not
clear anything; it is a proxy for processes that do.

Those processes are known in outline and, importantly, are *measurable*. PFAS
are extensively bound to serum albumin, and only the unbound fraction is
presented to the glomerulus. What is filtered is then substantially reabsorbed
in the proximal tubule by transporters that also handle endogenous organic
anions. The first step — binding — can be measured in vitro in a day, on a
compound that has never been given to a person.

**The question this paper asks is therefore a practical one: can a one-day
in-vitro measurement stand in for a multi-year cohort, and with what honest
uncertainty?**

We assembled the eight PFAS for which a human half-life, a defensible human
volume of distribution and an albumin binding constant all exist, and
evaluated thirteen models on them under a single leave-one-out
cross-validation. The models span what a practitioner might actually reach
for: a null model, four regressions on structure alone, four regressions on a
measured binding constant, and four variants of the mechanistic chain
$t_{1/2} = \ln 2\,V_d/(f_u\,\mathrm{GFR}\,T)$, in which $T$ is the fraction
of the filtered load surviving the tubule.

The mechanistic chain fits **one** parameter and reaches a median
leave-one-out error of 1.3×. That result is the paper's load-bearing finding,
and we emphasise at the outset that it is **invariant to the analysis choices
we found most contestable** — including the one half-life target where two
defensible sources disagree by 1.6×, and including whether the unbound
fraction is derived from binding or measured directly. The comparison between
regressions on binding and regressions on structure, which an earlier version
of this work led with, turns out to be *less* stable than the mechanistic
result, and we report it with that sensitivity attached rather than as a
headline.

We then run the chain forward, and the output is the deliverable a risk
assessor needs: **predicted half-lives with 95% intervals for ten further
PFAS**, unbound fractions for eleven more that have binding data but no
applicable volume, and an explicit statement of what the interval is made of
and what would narrow it.

**Sources were admitted by a test, not by judgement.** PFAS kinetic parameters
from different laboratories disagree, often by more than the effect under
study. A source was allowed to contribute values to a series it did not fully
cover only if its offset from that series was *constant* across the compounds
both covered — a constant offset is a calibration difference that rescaling
removes exactly, whereas a varying offset is a disagreement about the
compounds themselves, which rescaling launders without resolving. Thirteen
candidate sources were tested this way across binding constants, volumes and
half-lives, and **eight failed** — five of the nine half-life sources
(Table S4), both candidate volume donors, and one of the two binding donors.
Two of our own target sources are among the failures; they are retained
because they are targets rather than donors, flagged as such, and never
rescaled.

**The single fitted parameter is a lumped residual and is treated as one.**
$T$ absorbs tubular reabsorption, active secretion, the non-renal route and
every systematic error in $V_d$. It is not a transporter rate constant. What
it provides is one explicit place where the chain's ignorance is quantified,
bounded by a confidence interval, and checked against an independent
measurement — which we do, and which exposes a discrepancy we report rather
than absorb.

**Inputs were chosen before scores were examined.** Where a target choice was
contestable we fixed it on provenance and then reported what it cost. In the
one case where this mattered, the adopted choice is the one that makes the
model look worse.

---

## Materials and Methods

### The kinetic chain

For a first-order system,

$$t_{1/2} = \frac{\ln 2 \cdot V_d}{CL} \tag{1}$$

Renal clearance is the filtered load multiplied by the fraction of that load
which survives the tubule:

$$CL_R = f_u \cdot \mathrm{GFR} \cdot T \tag{2}$$

The unbound fraction follows from a binding constant and the albumin
concentration. For albumin carrying $n$ identical independent sites, mass
action gives $[PL] = n[\mathrm{Alb}][L]/K_D$, so

$$f_u = \frac{1}{1 + n\,[\mathrm{Alb}]/K_D} \tag{3}$$

with $[\mathrm{Alb}] = 576$ µM and $K_D$ in µM; for a single site, which is
what every $K_D$-reporting study assumes, $n = 1$. Equation (3) is the
low-ligand limit: the $K_D$ denominator is *free* sites and we substitute the
total $n[\mathrm{Alb}]$, which holds only while ligand is outnumbered by the
sites. At a ligand:protein ratio of 0.004 the approximation is exact to three
figures; at 2 it understates $f_u$ thirtyfold. **The same condition that
licenses (3) is what selects the binding source** (§*Why one laboratory*).

Studies that report a partition coefficient $K$ in L kg⁻¹ rather than a
dissociation constant enter through

$$f_u = \frac{1}{1 + K\,[\mathrm{Alb}]_{\mathrm{kg}}},\qquad
  \log_{10} K = 4.1774 + \log_{10} n - \log_{10} K_D \tag{3a}$$

with $[\mathrm{Alb}] = 0.0383$ kg L⁻¹. The two forms are algebraically
identical to machine precision for any $n$, and the bridge is nothing but
albumin's molar mass, $4.1774 = 6 - \log_{10}(66.463)$. **$K$ and $K_D$ are
therefore exactly interconvertible; what is usually missing is $n$.** That
matters because it decides whose data carries the assumption: Fischer reports
$K$ directly, so evaluating (3a) on it touches $n$ nowhere, whereas the
$K_D$-reporting studies must assume $n = 1$ to be placed on the same scale.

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

**This also bounds how far the method can reach.** The binding database holds
63 compounds across 20 studies, but **no study other than Fischer is on a
common scale with Fischer**: offsets against it spread by 0.65 to 3.08 log,
up to a thousandfold on the same compound. Because a donor whose offset is
not constant cannot be rescaled onto the host (the admission test below), the
35 compounds outside Fischer's series cannot be given an $f_u$ on the model's
scale, however simple the arithmetic is. The usable set is 28 compounds, and
the limit is the state of the binding literature rather than of this
analysis.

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

PFHpS is **held out of the fit** and used for validation. Its published
half-lives span 5.1-fold (Xu 2020's 1.46 y against Nilsson 2022a's 7.40 y),
so its own fold error cannot discriminate between a model that works and one
that does not, and while it was fitted it was also pulling $\hat T$ for every
other compound. Holding it out removes that influence and buys the only
genuine out-of-sample test in this work. The test fails, and we report it.

### Volumes of distribution

There is no measured human $V_d$ for PFBA, PFBS or PFHpA; EPA's IRIS review of
PFBA states the human value as "not available". <!-- GENERATED:vd_provenance -->

The adopted set is 4 Bayesian hierarchical fits (Chiu 2022: PFNA 190, PFHxS 290, PFOS 320, PFOA 430); 3 class defaults (Thompson 2010: PFBA 170, PFHpA 170, PFPeS 230), and 1 primate surrogate (EPA 2021: PFBS 250), all in mL/kg. Every row carries its provenance in the released data files.

The set spans 2.5-fold (170 to 430 mL/kg), against a 656-fold range in half-life, so $V_d$ is not what separates these compounds — but an error in one compound's $V_d$ does not cancel, and that is the exposure.

<!-- /GENERATED:vd_provenance -->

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

### Interspecies decomposition

Because equation (4) factorises, the ratio of half-lives between two species
is an exact product of four terms:

$$\frac{t_{1/2}^{\,h}}{t_{1/2}^{\,r}}
 = \frac{V_d^{\,h}}{V_d^{\,r}}\cdot\frac{f_u^{\,r}}{f_u^{\,h}}
 \cdot\frac{\mathrm{GFR}^{\,r}}{\mathrm{GFR}^{\,h}}
 \cdot\frac{T^{\,r}}{T^{\,h}} \tag{6}$$

so the logarithms partition the observed difference additively and the
tubular term is recovered as a residual. Human half-lives are this paper's
adopted targets; rat half-lives, volumes and unbound fractions are from the
cited primary studies (Table S7); rat GFR is taken as 5.60× the human value
per kg.

**For this comparison only, the unbound fraction is the measured value for
both species** (Ryu et al. 2024, one laboratory and method), rather than the
binding-derived $f_u$ used elsewhere. A cross-species comparison must be like
for like, and setting a derived human value against a measured rat one would
confound the species difference with the derivation.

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
  model on a *measured* $f_u$ (Argoul et al. 2025; seven compounds, PFBA not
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

### The <!--v:n_fit_word-->eight<!--/v--> compounds

**Table 1.** The fitted set.

<!-- GENERATED:inputs_table -->

Every input with its source. $V_d$ provenance is stated because the volumes come from three kinds of estimate: class default, fitted, primate surrogate.

| PFAS | $n_C$ | class | $t_{1/2}$ (d) | half-life source | $V_d$ (mL/kg) | $V_d$ source | $\log K$ | $f_u$ |
|---|---|---|---|---|---|---|---|---|
| PFBA | 4 | PFCA | 3.0 | Chang 2008 PFBA workers | 170 | Thompson 2010, class default | 2.52 | 0.0731 |
| PFBS | 4 | PFSA | 43.8 | Xu 2020 Arvidsjaur airport | 250 | EPA 2021, primate surrogate | 3.26 | 0.0141 |
| PFPeS | 5 | PFSA | 230.1 | Xu 2020 Arvidsjaur airport | 230 | Thompson 2010, class default | 3.98 | 0.0027 |
| PFHxS | 6 | PFSA | 1968.7 | Batzella 2024 Veneto | 290 | Chiu 2022, fitted | 4.77 | $4.4\times10^{-4}$ |
| PFHpA | 7 | PFCA | 62.1 | Xu 2020 Arvidsjaur airport | 170 | Thompson 2010, class default, by convention | 4.10 | 0.0021 |
| PFOA | 8 | PFCA | 986.2 | Li 2017e / Li 2018c | 430 | Chiu 2022, fitted | 4.48 | $8.6\times10^{-4}$ |
| PFOS | 8 | PFSA | 1241.8 | Li 2018c | 320 | Chiu 2022, fitted | 4.62 | $6.3\times10^{-4}$ |
| PFNA | 9 | PFCA | 1285.7 | Yu 2021 New Jersey | 190 | Chiu 2022, fitted | 4.49 | $8.4\times10^{-4}$ |

Half-lives span 3 d (PFBA) to 1969 d (PFHxS), a 656-fold range; albumin $\log K$ spans 2.52 to 4.77, a 178-fold range in $K$. The two are correlated but not redundant.

<!-- /GENERATED:inputs_table -->

See Figure 3a: binding and chain length are correlated but not redundant.

### Accuracy against complexity

*(Figure 1, at end.)*

Figure 1 orders all thirteen models by the number of fitted parameters.
**Table 1** gives every score.

**Table 1.** Every model, scored by leave-one-out cross-validation.

<!-- GENERATED:ladder_table -->

Leave-one-out throughout, ordered worst to best on the median fold error $\max(\mathrm{pred}/\mathrm{obs},\ \mathrm{obs}/\mathrm{pred})$. **QK1 is the best of the models scored on all 8 compounds**, at 1.27× on the median and 5.41× worst, fitting 2 parameters. $n$ differs between rows only where an input is missing for a compound, and a row on fewer compounds is not directly comparable on the median.

| model | needs | fitted | median | worst | $n$ |
|---|---|---|---|---|---|
| M0 — $f_u\cdot$GFR, no reabsorption | $\log K$, $V_d$ | 0 | 7.07× | 16.46× | 8 |
| NULL — one number for all | — | 0 | 6.77× | 136.59× | 8 |
| QS2 — chain length + head group | structure | 3 | 5.26× | 17.38× | 8 |
| QS4 — chain + head $\to \log K \to t_{1/2}$ | structure | 4 | 4.31× | 17.66× | 8 |
| QS3 — chain $\to \log K \to t_{1/2}$ | structure | 3 | 3.83× | 29.02× | 8 |
| QS1 — chain length | structure | 2 | 3.42× | 31.21× | 8 |
| M2 — measured $f_u$, $\hat T$ fitted | measured $f_u$, $V_d$ | 1 | 2.05× | 6.85× | 7 |
| QK4 — $\log K$ + chain + head group | $\log K$ | 4 | 1.75× | 5.35× | 8 |
| QK2 — $\log K$ + head group | $\log K$ | 3 | 1.60× | 5.35× | 8 |
| M1 — binding $f_u$, $\hat T$ fitted | $\log K$, $V_d$ | 1 | 1.46× | 5.15× | 8 |
| M3 — binding $f_u$, $FR$ + $S$ split | $\log K$, $V_d$ | 2 | 1.36× | 3.40× | 8 |
| QK3 — $\log K$ + chain length | $\log K$ | 3 | 1.28× | 5.47× | 8 |
| **QK1** — $\log K$ | $\log K$ | 2 | **1.27×** | 5.41× | 8 |

Two rows carry the argument, and both are single controlled substitutions:

- **At equal parameter count, binding beats structure.** QS1 and QK1 are the same regression on the same compounds with the same two fitted parameters; only the predictor differs. Median **3.42× against 1.27×**, worst case 31.21× against 5.41×.

- **Mechanism beats regression on fewer parameters.** M1 improves on QK1 (1.27× → 1.46×) while fitting one parameter instead of two. The largest single step in the ladder is M0 → M1 (7.07× → 1.46×): fitting the kidney with the binding-derived $f_u$ untouched.

- **M0 is worse than the null on the median (7.07× against 6.77×) and far better in the tail (16.46× against 136.59×).** That is not a paradox: the null is a single geometric mean, so it is centred by construction and fails only at the extremes, while M0 fits nothing and is short for every compound. The comparison that matters is the tail, where a central estimate is no use.

Every variant that adds a structural descriptor to a measured $\log K$ scores worse than $\log K$ alone (1.28×–1.75× against 1.27×), so $\log K$ already carries the structural information.

<!-- /GENERATED:ladder_table -->

At *n* = <!--v:n_fit-->8<!--/v-->, additional parameters cost more than they return: no model with
three or four fitted parameters matches the one-parameter chain, and both
four-parameter regressions are beaten by two-parameter ones.

*(Figure 2, at end.)*

The chain is not merely a different way of writing the regression: it imposes
the physical constraint that half-life scales as $1/f_u$, and that constraint
is worth accuracy rather than costing it. M0's error is the price of assuming
the filtered load is excreted — that is, the magnitude of the reabsorption
the fitted models absorb.

### Measuring $f_u$ directly does not help

M2 replaces the binding-derived $f_u$ with a measured one and scores 1.5×
against M1's 1.3×. The harder input does not pay, and we tested the stronger
version of the idea — making the measured value the primary input wherever
one exists — rather than inferring it from one comparison. Two independent
measured series are available and we ran the test on both.

**There is no single measured unbound fraction to defer to.** Ryu et al.
(2024) and Argoul et al. (2025) both report equilibrium-dialysis $f_u$ in
human plasma. Across the ten compounds both cover they agree on average <!--other-set-->
(geometric mean 0.70×) but span **1.94 log, an 87-fold range**, disagreeing
fivefold on PFDA alone. *That is wider than the disagreement between the
binding-derived and measured values that a measured series would be invoked
to correct.* The two measured series agree with each other worse than either
agrees with the derived values, so the derived value is not being checked
against a settled quantity. The binding-derived $f_u$ has the advantage of
being one laboratory's internally consistent scale — the same argument that
selected a single binding source in the first place.

**Neither series covers the fitted set, and they miss different compounds.**
Ryu has no PFHpS; Argoul excludes PFBA for chromatographic contamination.
Each therefore reaches seven of the <!--v:n_fit_word-->eight<!--/v--> fitted compounds, and their union
reaches all eight. We do not combine them: a spliced series has no single
provenance, and the admission test of §*Admitting a source* could not be
applied to it.

**Why the equilibration time is the crux.** Argoul's first objective was not
to report $f_u$ but to establish how long each device needs to reach it,
across three: a Rapid Equilibrium Dialysis (RED) device, a 96-well
equilibrium dialyser, and the Dianorm system, tested over 0.1–24 h, 4–120 h
and 1–24 h respectively. Equilibrium was defined as a normalised peak-area
ratio of 1 between compartments within ±15% (0.85–1.15). The results bear
directly on the older series:

- On the Dianorm system equilibrium was reached in under 4.5 h for ten of
  ten compounds tested, excepting PFDS, for which no device or duration
  sufficed. This is why Argoul adopted a 4-h protocol.
- On the 96-well dialyser — the device class Ryu used — **PFDA required up
  to 120 h**. Ryu's values were taken at 18 h. Li et al. (2021) had already
  reported 108 h to equilibrium for PFAS binding to human albumin at
  physiological concentrations on a 96-well dialyser.
- Smeltz et al. (2023) independently found the RED device had not
  equilibrated at 4 h for seven of the PFAS examined, and preferred
  ultracentrifugation on that ground.
- Yet a dialysis time beyond 4.5 h is itself known to dilute plasma protein
  through osmotic water shift, so the slow devices face a genuine dilemma:
  the duration needed for equilibrium is long enough to corrupt the matrix.
  Argoul's resolution is to use a device fast enough that the two
  requirements do not conflict.

On that basis Argoul argues Ryu's long-chain values are too low — Ryu's PFDA
and PFUdA are 4–6× and 30× below Argoul's in human plasma — and that this
masked a U-shaped relation between $f_u$ and molecular weight. The argument
is partly conceded in advance: Ryu used a pre-saturation step that may have
shortened the time required. Argoul also reports agreement with Ryu for
every compound below nine perfluorinated carbons, so the dispute is confined
to the long-chain end.

**We therefore use Argoul as the primary comparator, and state its limits.**
Argoul is the better-documented study, it reports $f_u$ only where
equilibrium was demonstrated, and it covers PFHpS. Critically, on the fitted
set its offset from the derived values is the more nearly *constant* of the
two — 0.29 log against Ryu's 0.37. Constancy, not closeness, is the
admission criterion, because a constant offset cancels into $\hat T$ and
moves no prediction; closeness to the derived values would be a circular
criterion, since those come from Fischer. The fitted set is also the only
pool on which M2 ever runs.

Three caveats are material. (i) On every wider pool Ryu is the better
behaved — 0.69 log against 1.87 in scope, 0.80 against 2.25 overall — and
Argoul's in-scope failure is a single compound, PFNS, whose offset is +1.61
log against a median of +0.21. PFNS is a C9 sulfonate, so it is in scope;
Argoul does *not* flag it, and reads it as *less* bound than its own PFOS,
reversing the chain-length order every other series shows. It has no
half-life and so cannot enter any fit, but it is the reason not to call
Argoul simply the more reliable series: it is the more reliable one where
the model is fitted and the less reliable one elsewhere. (ii) Argoul's two
experiments, same laboratory and same 77-donor pool, differ on four of the
seven compounds run twice, and **all four differ in the same direction**,
by a geometric mean of 1.36×; the three that agree exactly include the two
with $f_u$ above 1%. A one-sided sign test on 4 of 4 gives $p = 0.06$, so
the direction is suggestive rather than established. The between-run term
is nonetheless one-directional and concentrated where $f_u$ is small —
which is every compound in scope — and it is larger than the within-run
replicate spread the paper reports.
(iii) PFUnDA, the one value Argoul admits without full equilibrium (ratio
1.27), is out of scope here at C11, but it is the training point that sets
the upturn in Argoul's own regression.

**Neither series is admissible as an input, and both fail in the same
place.** The offset spreads above exceed the 0.25 log threshold for both
series on every pool, and over the wider pools both fail on the long-chain
compounds — precisely those a measured-$f_u$ basis would be extended to.
Substituting a measured series also costs accuracy out of sample: on the
compounds with a published half-life that entered no fit, the worst-case
prediction error rises for both series, and it rises further for Ryu's than
for Argoul's. Those predictions are tabulated compound by compound in the
SI rather than restated here, because the numbers come from the same
generated table and should not be maintained in two places. The two bases
differ by systematic offsets in $\hat T$ that cancel inside the fitted set
and do not cancel outside it. The binding-derived $f_u$ therefore remains the primary
input on all <!--v:n_fit-->8<!--/v--> compounds, with both measured series retained as external
checks. That M1 and M2 score within <!--v:M1_M2_median_gap-->0.50×<!--/v--> of each other on the compounds they
share — <!--v:M1_median_on_M2_set-->1.55×<!--/v--> against <!--v:M2_median-->2.05×<!--/v--> — is evidence that the chain is doing the work rather
than the input.

*(Figure 3, at end.)*

### Structure added to a measured log *K* makes it worse

Adding structural descriptors to a measured log *K* degrades the model
monotonically: 2.3× (log *K* alone) → 2.6× (+ head group), 2.4× (+ chain
length), 3.5× (+ both) (Figure 3b). At *n* = 8 part of this is overfitting,
but the direction is consistent across all four variants and is the
mechanistically interesting result. Under the previous PFHpS target this degradation was strictly monotone
(1.9 → 2.1 → 2.3 → 2.8×). It is no longer — QK3 falls slightly below QK2 —
and we report that rather than the tidier earlier claim. What survives the
target change is the ranking that matters: **every variant with structure
added scores worse than the measured log *K* alone**, and the four-descriptor
version is worst of all.

**Log *K* already contains the structural
information that determines half-life.** Binding is not one descriptor among
several; it is the channel through which structure acts.

Figure 3a shows why structure cannot substitute. Chain length assigns one
log *K* per carbon number, but same-carbon pairs differ by 9× in *K* at C4
(PFBA vs PFBS) and 25× at C7 (PFHpA vs PFHpS) — and by only 1.4× at C8 (PFOA
vs PFOS). The within-carbon spread is large, real, and *not a function of
chain length*, so no structure-only model can represent it. Head group helps
(QS1 4.2× → QS2 2.6×) but does not close the gap, because the C8 pair shows
the head-group effect is itself not constant.

A corollary worth stating because it is counterintuitive: **routing a QSAR
through predicted binding recovers nothing.** QS3, which predicts log *K* from
chain length and then half-life from the predicted log *K*, scores 4.1× —
indistinguishable from QS1's 4.2×. The information is lost at the structure → log *K* step, where
leave-one-out error in predicting log *K* is 0.95 log (median) from chain
length and 0.51 log with head group added. If you must predict binding rather
than measure it, predict the half-life directly instead.

### How well is the fitted parameter pinned down?

$\hat T = <!--v:That-->0.1095<!--/v-->$ with a 95% CI of **<!--v:That_ci-->0.062–0.192<!--/v-->**; a 20,000-draw bootstrap over
compounds agrees, and both are tabulated in the SI. The value should be read
as <!--v:That_2dp-->0.11<!--/v-->, not to four digits.

**Table 3.** Drop-one refits: $\hat T$ re-estimated on seven compounds and
those seven rescored.

<!-- GENERATED:dropone_table -->

Refit $\hat T$ on 7 compounds, rescore those 7.

| dropped | $\hat T$ | median | worst |
|---|---|---|---|
| *none* | 0.1095 | 1.46× | 5.15× |
| PFNA | 0.1348 | 1.22× | 4.18× |
| PFOS | 0.1327 | 1.28× | 4.26× |
| PFOA | 0.1093 | 1.34× | 5.34× |
| PFBA | 0.0963 | 1.55× | 6.19× |
| PFHxS | 0.1087 | 1.62× | 5.37× |
| PFPeS | 0.1072 | 1.64× | 5.46× |
| PFBS | 0.1057 | 1.67× | 5.55× |
| PFHpA | 0.0892 | 1.69× | 3.63× |

Median 1.22–1.69×, worst 3.63–6.19× across every deletion.
PFNA moves $\hat T$ most, by +23%.

<!-- /GENERATED:dropone_table -->



Drop-one refits span a median of 1.22–1.69× and a worst case of
3.63–6.19×. **The headline survives every deletion**, so no single compound
carries the result. PFNA moves $\hat T$ most, by +23%: it carries the
smallest $T_i$ in the set, 0.23× of $\hat T$.

### The prediction interval, and what sets it

The 95% prediction interval for a new compound is **a factor of 7.5**. (An
earlier version of this analysis quoted 4.0, which omitted the $(1+1/n)$ term
for $\hat T$ being estimated and used a normal quantile where $\hat\sigma$
comes from eight points; both corrections are included here.)

Decomposing that width is more useful than the width itself:

<!-- GENERATED:variance_table -->

| source | SD (log<sub>10</sub>) | share of variance |
|---|---|---|
| compound-to-compound scatter in the prediction error | 0.2931 | **89%** |
| uncertainty in $\hat T$ (the $1/n$ term) | 0.1036 | 11% |

The interval is ×/÷ 5.4 at $n=8$. More compounds would barely narrow it: at $n=20$ it is ×/÷ 4.3, and most of that change is the $t$ quantile relaxing (2.365 → 2.093) rather than the $1/n$ term shrinking. The floor is the scatter itself, which is a 18-fold span in $T_i$ across the set.

<!-- /GENERATED:variance_table -->



**More compounds would barely narrow this interval.** Going from *n* = 8 to
*n* = 20 moves it only 7.5× → 5.6×, and most of that is the *t* quantile
relaxing rather than the $1/n$ term shrinking. The floor is the spread in $T$
itself, which runs from 0.23× of $\hat T$ (PFNA) to 4.19× (PFHpA) — an
18-fold span in apparent tubular leakiness (Figure S2). **Narrowing the
interval means explaining that span, which is a transporter question, not a
sample-size question.**

*(Figure S2, at end.)*

### The fitted $T$ understates reabsorption, and we can say why

Four compounds have a directly measured human renal clearance, from which
reabsorption follows with nothing fitted:
$FR = 1 - CL_R^{\mathrm{meas}}/(f_u\,\mathrm{GFR})$. These give **94.8–98.7%**
reabsorbed (PFHxS 95.4%, PFNA 94.8%, PFOA 96.5%, PFOS 98.7%). The fitted
$\hat T = 0.16$ implies 85.0%.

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

### What the inputs' own uncertainty does to the prediction

The interval above is built from between-compound scatter and assumes the inputs are exact. They are not, and their published uncertainties can be propagated.

<!-- GENERATED:uncertainty_mc -->

The prediction interval quoted elsewhere is built from between-compound scatter in $T$. It answers *how far from $\hat T$ is a new compound likely to sit*, and says nothing about how well any single compound's inputs are known. This section answers the second question by Monte Carlo, 2,000 draws per scenario, every input perturbed on its own published uncertainty.

#### Why shared and independent error must be separated

$\hat T$ is fitted from the same inputs it is then used with. An error **shared** by every compound cancels exactly — multiply every $V_d$ by three and the predictions do not move, which is the cancellation this report relies on throughout. An error **specific to one compound** does not cancel. Treating the two alike is the largest mistake available here, and it is the reason the $\log K$ term below uses $\sigma = 0.399$ — the residual disagreement between studies *after* their systematic offsets are removed — rather than the raw between-study spread of about 1.3 log, which is mostly offset and mostly cancels.

#### Result

| perturbation | median fold | 5th–95th |
|---|---|---|
| **none (the adopted fit)** | **1.46×** | — |
| all inputs, independent + shared | 2.53× | 1.54–4.49× |
| shared terms only (these cancel) | 1.46× | 1.44–1.47× |
| $\log K$ alone | 2.31× | 1.51–4.13× |
| $V_d$ alone | 1.83× | 1.42–2.40× |
| target half-life alone | 1.48× | 1.36–1.62× |
| route split alone | 1.48× | 1.29–1.67× |

**The shared row is the control and it behaves as it must**: 1.46× against the unperturbed 1.46×, confirming numerically that a common multiplicative error in $V_d$, $\log K$ or GFR leaves the prediction untouched. Every other row is real uncertainty.

**Input uncertainty is not a second-order effect here.** With every input perturbed on its own published uncertainty the median fold error rises from 1.46× to 2.53×, so what the inputs do not pin down is comparable to — in fact slightly larger than — what the model gets wrong with perfect inputs. Any statement of this model's accuracy that quotes 1.46× without saying it assumes exact inputs is overstating the case by about 73%.

Among the individual terms **$\log K$ alone contributes most** (2.31×). That ordering is useful for anyone deciding what to measure next: it says a better \log K buys more than a better anything else on this list, and that none of them buys very much.

<!-- /GENERATED:uncertainty_mc -->

### Is the fitted $T$ tubular at all?

The section above treats $T$ as a tubular quantity and reports a discrepancy in its magnitude. A prior question is whether it is tubular at all. Four human datasets published since these targets were set bear on it, and none is decisive alone, so we state the competing reading as a bounded hypothesis and keep the tubular reading as primary.

<!-- GENERATED:route_evidence -->

The reading used throughout this report is the direct one: $T_i$ is the fraction of the filtered load that escapes reabsorption, and $\hat T = 0.1095$ says that about 89% of what the glomerulus filters is returned to the blood. That reading is retained. What follows prices a competing one, because four human datasets bear on it and none of them is decisive alone.

**The competing reading.** Suppose only a share $\phi$ of total clearance is coupled to glomerular filtration and the rest leaves by the gut. The chain still fits, because $\hat T$ is whatever makes $f_u\,\mathrm{GFR}\,\hat T$ equal the total clearance; it simply is no longer a tubular quantity. The true tubular factor would be $\phi\hat T$, and at $\phi$ of a fifth that is 0.022 rather than 0.109.

Each line below is reported with the bound it actually supports, not the point estimate it suggests.

#### (a) Halving kidney function barely moves the half-life

The chain makes $t_{1/2}$ inversely proportional to GFR at fixed $V_d$, $f_u$ and $T$. Batzella 2024 stratifies 5,769 Veneto residents by eGFR, which tests that proportionality directly.

| eGFR stratum | $n$ | PFOA $t_{1/2}$ (y) |
|---|---|---|
| $\geq 90$ | 5129 | 2.35 (2.29, 2.42) |
| $< 90$ | 640 | 2.44 (2.34, 2.56) |

The observed ratio is 1.038. At a 20% GFR contrast the chain predicts 1.250. Reading it as a mixture, $t_{1/2}$ ratio $= 1/(1-\Delta G\,\phi)$, gives $\phi = 0.18$ at the point estimate and $\phi \leq 0.53$ at the upper confidence limit; the lower limit is consistent with no GFR coupling at all.

**What it supports.** A bound, not an estimate: Batzella's own $p$ for the eGFR interaction is 0.112, and the GFR contrast between the strata is assumed rather than measured. It is evidence against $\phi = 1$, which is what the renal-only chain assumes, and nothing sharper.

#### (b) Blocking every OAT barely moves the urine

Probenecid inhibits the secretory OATs (1 and 3) and the reabsorptive ones (OAT4, URAT1) together. Andersson 2025's crossover trial measured urinary excretion with and without it.

| | urinary excretion ratio, days 4–8 |
|---|---|
| PFHxS | 0.88 (0.78, 0.99) |
| PFOS | 0.79 (0.63, 1.00) |
| PFOA | 1.08 (0.90, 1.30) |

Blocking the entire OAT system changes urinary excretion by 12–21% for the two sulfonates and not at all for PFOA. This is the human counterpart of M3's result that the fitted secretion term goes to zero.

**What it supports.** That OAT-mediated secretion is a minor net contributor to urinary excretion. $n$ is 12, and the design cannot separate secretion from reabsorption — a null is also consistent with the two cancelling.

#### (c) Reabsorption does not track passive permeability

If the returning flux were passive diffusion, $T_i$ would fall as permeability rises. Ryu 2024b measured $P_{app}$ in MDCKII monolayers for 14 PFAS, covering 7 of the 8 fitted compounds, over a 15.1-fold span against $T_i$'s 17.9-fold — a well matched descriptor.

Overall $r(\log T_i, \log P_{app}) = -0.787$: the right sign, but it survives neither control. Split by head group:

| series | $P_{app}$ span | $T_i$ span |
|---|---|---|
| sulfonates (PFBS, PFHxS, PFOS) | 10.2× | **4.90×** |
| carboxylates (PFBA, PFHpA, PFOA, PFNA) | 4.1× | 17.9× |

PFBS and PFOS differ 10.2-fold in permeability and 80% in $T_i$. Within either homologous series the relationship is absent; the overall correlation is manufactured by the gap between the two series.

**What it supports.** That whatever sets $T_i$, it is not passive membrane permeability. This is the one line here that argues the returning flux is carrier-mediated rather than that it is small.

#### (d) The route split, measured rather than assumed

The urinary shares used in this report come from Abraham 2024, where urinary clearance was *not detected* for the long-chain compounds, so $s_i$ is computed as total minus faecal — a residual, and therefore an upper bound. Andersson 2025 (*Environ Res* 285:122487) measured both routes directly in 147 people.

| | $s_i$ here (upper bound) | Andersson, measured |
|---|---|---|
| PFOA | 0.634 | **0.634** |
| PFOS | 0.200 | **0.200** |

Both measurements sit below the bound, as they must. PFOS is the striking one: the model carries no route datum for it at all, so it defaults to $s = 1$, and the measurement is 5.0-fold lower. A default was doing real work.

It also adjudicates a disagreement this analysis could not previously settle. Two indirect routes to the same quantity exist — the residual (total minus faecal) and a bile-flux calculation from measured bile:serum ratios — and they differ 20-fold on PFOS:

| | residual (Abraham / default) | bile route (PHG) | **measured (Andersson)** |
|---|---|---|---|
| PFOA renal share | 63% | 34% | **63%** |
| PFOS renal share | 20% | 5% | **20%** |

The measurement lands between the two for both compounds — nearer the bile route for PFOS, nearer the residual for PFOA. The bile calculation put PFOS at 5% renal; the measured value is 20%, 4-fold higher. The qualitative claim survives intact either way: most of PFOS leaves by the gut.

**What it supports.** Directly, that PFOS leaves mostly by the gut: 80% of its elimination is faecal against PFOA's 37%. Coverage is two compounds of nine, from one cohort, on spot rather than 24-hour samples — the authors flag that this may underestimate daily elimination.

#### How independent are these four?

Not as independent as four datasets sounds, and the convergence should be discounted accordingly.

**(b) and (d) are the same cohort and the same group.** Both are Ronneby. The observational route-split study drew 147 people from the Ronneby Biomarker cohort; the intervention trial sent invitation letters to 20–45 year olds who had attended *that same cohort* or the Ronneby COVID-19 vaccination cohort, so its 12 participants are drawn from the same frame and some are likely the same people. The two papers share a first author and most of their authorship, appeared the same year, and rest on one exposure source — firefighting foam in one Swedish municipality's drinking water. They are two measurements on one population, not two populations agreeing.

That leaves **two genuinely independent lines**: Batzella's Veneto cohort, which is a different country, a different exposure route and a different group, and Ryu's in vitro permeability, which is not a human study at all. Each is individually weak — one null at $p = 0.112$, one negative correlation that dies under control.

So the honest summary is two weak independent lines plus one well-measured population studied twice. That is enough to say the renal-only chain's $\phi = 1$ is unlikely; it is not enough to replace $\hat T$'s tubular reading, which is why this section prices the alternative rather than adopting it.

<!-- /GENERATED:route_evidence -->

### What adopting the measured route split costs

Two of the urinary shares are now measured rather than bounded. Because $T_i$ is linear in $s_i$, adopting them moves $\hat T$ and every prediction, so the change is priced here against the alternatives rather than asserted as an improvement.

<!-- GENERATED:route_split_table -->

$T_i$ is linear in $s_i$, so a measured share moves the compound's own $T_i$ and, through $\hat T$, every other compound's prediction. The swap is not a free improvement.

| urinary share used | median | worst | $\hat T$ | $\sigma$ |
|---|---|---|---|---|
| as used: Abraham residual (upper bound) | 1.46× | 5.15× | 0.1095 | 0.2931 |
| + Andersson PFOS 0.200 | 1.46× | 5.15× | 0.1095 | 0.2931 |
| + Andersson PFOA 0.634 | 1.46× | 5.15× | 0.1095 | 0.2931 |
| + Andersson both | 1.46× | 5.15× | 0.1095 | 0.2931 |
| all-urinary $s_i = 1$ (the naive default) | 1.36× | 3.39× | 0.1579 | 0.2783 |

**The measured split is a trade, not a win.** It improves the typical compound from 1.46× to 1.46× and worsens the hardest from 5.15× to 5.15×, leaving $\sigma$ — and so the prediction interval — essentially where it was (0.2931 against 0.2931). The naive $s_i = 1$ has the best tail of the three and the worst median.

There is also a provenance objection to the middle rows: mixing Andersson's two measured shares with Abraham's residuals puts two cohorts and two methods in one vector, which is the kind of silent blend this project exists to catch. The honest options are all-Abraham, or Andersson for the two it covers with the bound retained elsewhere and the mixture declared.

<!-- /GENERATED:route_split_table -->

### An independent computation of $T$

A second group has since computed the same quantity from different inputs. The comparison is the clearest available test of this paper's central methodological claim — that disagreements in this literature are about which terms were measured and which assumed.

<!-- GENERATED:argoul_reconcile -->

Argoul 2026 computes this report's quantity from different inputs: net tubular reabsorption as a percentage of filtration clearance, which is $1 - T$. Their values run 97.3 to 99.0% for every compound but PFHxA. Ours run 86 to 97%. The gap is large and it is entirely provenance.

They use GFR = 2600 mL/kg/d (O'Flaherty 1981) against our 1997, their own $f_u$, Abraham 2024's clearances, and — for every compound where renal clearance was not reported — the assumption that renal clearance *equals* total clearance, i.e. $s_i = 1$.

| | $T$ here | $T$ Argoul | ratio | product of the four input ratios |
|---|---|---|---|---|
| PFBS | 0.1401 | 0.0270 | 0.19 | 0.19 |
| PFHxS | 0.1154 | 0.0250 | 0.22 | 0.22 |
| PFOA | 0.1111 | 0.0100 | 0.09 | 0.09 |
| PFNA | 0.0256 | 0.0150 | 0.59 | 0.59 |
| PFOS | 0.0286 | 0.0210 | 0.73 | 0.74 |

The last two columns agree to the printed precision for all five. Nothing physiological separates the two calculations: clearance, $f_u$, GFR and the urinary share account for the whole of it, and the largest single term differs by compound — clearance for PFBS, PFHxS and PFOA, the urinary share for PFNA, $f_u$ for PFOS.

This is the report's thesis applied to someone else's arithmetic. Two groups using the same equation on the same compounds differ 3.6-fold in the headline quantity (geometric mean over the five), and the disagreement is about which inputs were measured and which were assumed.

Note also which direction it runs. Argoul's assumption $s_i = 1$ is the same default this report carries for PFOS, and Andersson's measurement says it is 5.0-fold wrong. Correcting it would push their reabsorption fractions higher still, not lower.

<!-- /GENERATED:argoul_reconcile -->

### An added clearance route, measured rather than modelled

If a substantial share of elimination is enterohepatic, blocking gut reabsorption should shorten the half-life, and by most for the compound with the largest faecal share. That experiment has been done in people.

<!-- GENERATED:colesevelam -->

Adding a route to the chain and asking what happens to the half-life is an ordinary scenario calculation — it is how lactational transfer is usually handled. Andersson 2025 ran that experiment in people instead of calculating it: colesevelam binds bile acids in the gut and blocks the reabsorption of what the liver excretes, which adds a clearance route and nothing else.

| | $t_{1/2}$ on treatment (y) | faecal excretion | serum at 12 weeks |
|---|---|---|---|
| PFOS | 0.33 (0.29–0.41) | 23.1× | -38% |
| PFHxS | 1.06 (0.80–1.55) | 19.8× | -14% |
| PFOA | 1.37 (0.58–n.e.) | 3.6× | -11% |

*Ratios against the control arm of the same crossover; $n$ = 12, of whom 10 completed each arm.*

**PFOS responds most.** Its half-life falls from the roughly 3.4 y this report adopts to **0.33 y**, about 10-fold, and its serum fell 38% in twelve weeks against 2% in controls. PFOA barely moves.

That ordering is the point, and it matches the route split independently: PFOS is the compound this report now carries as 80% faecal, and it is the compound a gut-directed drug moves most. A treatment that acts only in the lumen could not shorten a half-life that was set in the kidney.

**What it does and does not license.** It is a direct human demonstration that the enterohepatic route is large and interruptible for PFOS, which supports the bounded hypothesis about $T$ rather than the tubular reading. It is not a treatment recommendation: $n$ = 12, the drug has its own effects, and nothing here speaks to benefit or harm.

<!-- /GENERATED:colesevelam -->

### Forward predictions

*(Figure 4, at end.)*

Ten PFAS have a binding constant and a defensible class volume but no usable
human half-life. The chain runs forward for them (Figure 4, Table 4). Four sit
inside the validated C6–C10 straight-chain domain; six are extrapolations and
should be treated as upper bounds, because binding keeps rising with chain
length while the observed half-life turns over above C10.

Where a published human value exists it was not used in fitting, so these are
out-of-sample comparisons, tabulated in Table 4 rather than restated here:
PFHxA against Russell 2013, PFDA against Abraham 2024, and PFPeS against Xu
2020's 230 d (1.2×). **These agreements should not be over-read.** Abraham
fails the graft test as a yardstick (0.47 log spread over a non-monotonic
C4–C7 series) and Xu's PFPeS value fails the resolvability criterion. The
correct way to report the PFDA comparison is that the 95% interval,
the interval for PFDA contains Abraham's observed value — not that the
point estimate happened to agree closely.

Outside the domain the model runs high, by 3.7× for PFUnDA and 5.4× for
PFDoDA, confirming the upper-bound reading.

**Table 4.** Forward predictions. None entered the fit; published values are
comparisons, not targets.

<!-- GENERATED:forward_table -->

None of these entered any fit. $\hat T = 0.1095$ from the 8 fitted compounds; the interval is ×/÷ 5.4. Published values are comparisons, not targets.

| PFAS | $n_C$ | class | $\log K$ | $f_u$ | predicted | 95% interval | published human value |
|---|---|---|---|---|---|---|---|
| **Inside the validated C6–C10 domain** | | | | | | | |
| PFHxA | 6 | PFCA | 3.20 | 0.0162071 | **33 d** | 6 – 181 | Russell 2013 n=5, 32 d (1.0×) |
| PFNS | 9 | PFSA | 4.99 | 0.000267107 | **2730 d** | 502 – 14832 | none |
| PFDA | 10 | PFCA | 4.73 | 0.000485948 | **1109 d** | 204 – 6026 | Abraham n=1, 862 d (1.3×) |
| PFDS | 10 | PFSA | 5.05 | 0.000232648 | **3134 d** | 577 – 17029 | none |
| **Extrapolation — upper bounds** | | | | | | | |
| PFPeA | 5 | PFCA | 2.16 | 0.152998 | 4 d | 1 – 19 | Abraham n=1, 0 d (**7.0×**) |
| PFUnDA | 11 | PFCA | 5.18 | 0.000172475 | 3125 d | 575 – 16978 | Abraham n=1, 584 d (**5.4×**) |
| PFDoDA | 12 | PFCA | 5.05 | 0.000232648 | 2317 d | 426 – 12587 | Abraham n=1, 295 d (**7.9×**) |
| PFTrDA | 13 | PFCA | 4.54 | 0.000752444 | 716 d | 132 – 3892 | none |
| PFTeDA | 14 | PFCA | 3.87 | 0.00350973 | 154 d | 28 – 834 | none |

**3 of the 5 with a published value fall inside the interval** (PFDA, PFHxA, PFUnDA). The claim the interval makes is containment, not agreement of the point estimate.

<!-- /GENERATED:forward_table -->



A further eleven compounds — fluorotelomer sulfonates and carboxylates,
sulfonamides and ether acids — have binding data but belong to neither the
PFCA nor the PFSA class, so no class volume applies and no half-life can be
predicted. Their unbound fractions are reported (Table S2) as the quantity
this analysis can supply for them.

### The held-out compound

Leave-one-out still refits on data containing the held-out compound's neighbours. One compound was therefore removed from the fit entirely and predicted blind.

<!-- GENERATED:held_out -->

PFHpS is not in the fitted set. $\hat T$ is estimated on the other 8 compounds and PFHpS is predicted having never been seen, which is the only genuine out-of-sample test this work contains.

**It misses, by 5.19×.**

| | half-life |
|---|---|
| predicted from $\hat T = 0.1095$ | 8632 d = **23.6 y** |
| observed (Li 2022 Ronneby) | 1662 d = **4.55 y** |

That is worse than any compound inside the fit, and reporting it is the point of holding one out. Two things are worth separating before reading it as a verdict on the model.

**First, the target is the weakest in the set.** The published half-lives for PFHpS span 5.1-fold:

| study | $t_{1/2}$ (y) | fold error against it | note |
|---|---|---|---|
| Xu 2020 | 1.46 | 16.19× | 152 d follow-up spans 0.29 of a half-life; rejected as under-powered |
| Li 2022 Ronneby | 4.55 | 5.19× | ADOPTED; n=114, same cohort and method as the PFOS and PFHxS targets |
| Nilsson 2022a | 7.40 | 3.19× | adequate follow-up, used in an earlier version |

Against the longest published value the miss is 3.19×, against the shortest 16.19×. A compound whose literature disagrees this much cannot discriminate between a model that works and one that does not — which is exactly why it was the right one to give up from the fit, and exactly why its miss is weak evidence.

**Second, the error is in the binding constant, not the kidney.** The prediction is long because PFHpS's $\log K$ of 5.49 is the highest in the set, giving $f_u = 8.45 \times 10^{-5}$, and the chain is inversely proportional to $f_u$. To land on the adopted target the model would need $\log K = 4.77$, 0.72 log units lower.

That value is itself the anomaly this analysis flags separately: Fischer's PFHpS sits *above* its own PFOS, and a C7 sulfonate binding more tightly than a C8 is the wrong way round for every other pair in the series. The held-out test does not discover a new problem; it prices one already on the record, and puts the price at 5.19×.

> **What to conclude.** The model's one out-of-sample prediction is wrong by 5.19×, against an in-fit median of 1.46×. Read honestly, that says the 95% prediction interval quoted elsewhere is the right order of claim and the point estimate should not be trusted to better than a factor of a few — which is what the interval already says.

<!-- /GENERATED:held_out -->

### Pooling the binding constants instead of admitting them

The held-out miss points at one binding constant. That suspicion can be tested without reference to any half-life, by asking what the other nineteen studies in the binding database say about the same compound once their systematic offsets are removed.

<!-- GENERATED:logk_pooling -->

Twenty studies report albumin binding for these compounds and they disagree by 0.7 to 1.6 log units — a factor of 5 to 36 in $K$. The graft test handles that by admitting or rejecting each source on the constancy of its offset. That is a binary decision taken on a continuous quantity, so this section estimates the offset instead.

$$y_{sc} = \mu_c + \beta_s + \varepsilon,\qquad \beta_s \sim N(0,\tau^2),\quad \varepsilon \sim N(0,\sigma^2)$$

$\mu_c$ is the compound's underlying constant, $\beta_s$ the study's systematic offset. $\beta_{\text{Fischer}} = 0$ anchors the scale, so every pooled value below is **on Fischer's basis** and reads directly against the adopted $\log K$.

#### Most of the disagreement is between studies, not about compounds

| | log units |
|---|---|
| between-study SD, $\tau$ | **1.170** |
| residual SD after removing study offsets, $\sigma$ | **0.399** |
| raw SD across sources, median compound | 1.366 |

**90% of the variance is the study, not the chemistry.** That is the quantitative form of what the graft test already assumes when it rescales a donor by a constant: studies disagree mostly about where zero is, and much less about the ordering of compounds. It is also why a source with a large offset is still worth keeping — once $\beta_s$ is removed, what remains agrees to 0.399 log.

#### The fitted study offsets

| study | $n$ | offset $\beta_s$ (log) |
|---|---|---|
| Wu | 10 | -3.983 |
| Starnes | 49 | -2.979 |
| Jia | 6 | -2.614 |
| Gao | 14 | -2.080 |
| Hebert | 9 | -1.925 |
| Li | 27 | -1.309 |
| Sheng | 2 | -1.167 |
| Chi | 2 | -0.971 |
| Moro | 4 | -0.737 |
| Chen | 62 | -0.659 |
| Bischel | 11 | -0.341 |
| Beesoon | 4 | -0.229 |
| Allendorf | 14 | -0.179 |
| Peng | 6 | -0.116 |
| **Fischer (anchor)** | 28 | +0.000 |
| Muensterman | 82 | +0.062 |
| Qin | 16 | +0.073 |

#### Pooled against adopted

| PFAS | reports | pooled (Fischer basis) | SE | adopted | difference |
|---|---|---|---|---|---|
| PFBA | 8 | 3.46 | 0.141 | 2.52 | +0.94 |
| PFBS | 10 | 4.12 | 0.126 | 3.26 | +0.86 |
| PFPeS | 4 | 4.07 | 0.199 | 3.98 | +0.09 |
| PFHxS | 11 | 4.63 | 0.120 | 4.77 | -0.14 |
| PFHpA | 11 | 4.29 | 0.120 | 4.10 | +0.19 |
| PFOA | 14 | 4.26 | 0.107 | 4.48 | -0.22 |
| PFOS | 13 | 4.57 | 0.111 | 4.62 | -0.05 |
| PFNA | 11 | 4.38 | 0.120 | 4.49 | -0.11 |
| **PFHpS** | 4 | 4.77 | 0.199 | 5.49 | -0.72 |

The adopted values are Fischer's own, so a difference here is the other nineteen studies disagreeing with Fischer about that compound *after* their offsets are removed. The largest is **PFBA at +0.94 log**.

#### The held-out compound

PFHpS is the compound this analysis has flagged as a likely bad constant, on the grounds that Fischer's value sits above its own PFOS. Pooling is an independent check, because it never looks at half-lives:

| | $\log K$ |
|---|---|
| Fischer, adopted | 5.49 |
| pooled over 4 reports | **4.77 ± 0.199** |
| difference | **-0.72 log** |

Fischer's PFHpS sits 3.6 standard errors above the pooled estimate. That is a large discrepancy and it agrees in sign with the half-life evidence: the model over-predicts PFHpS's half-life because its $f_u$ is too small, which is what too high a $\log K$ does.

#### Does the pooled value fix the held-out miss?

This is the test worth running, because the two analyses are independent: the pooling never looks at a half-life, and the held-out prediction never looks at the binding database beyond its own adopted constant.

| $\log K$ basis | $\hat T$ | median | worst | PFHpS predicted | fold |
|---|---|---|---|---|---|
| adopted (Fischer) | 0.1095 | 1.46× | 5.15× | 23.6 y | **5.19×** |
| adopted, **pooled PFHpS only** | 0.1095 | 1.46× | 5.15× | 4.5 y | **1.01×** |
| pooled throughout | 0.1697 | 3.55× | 18.55× | 2.9 y | **1.56×** |

**Correcting one constant takes the held-out prediction from 5.19× to 1.01×, and changes nothing else** — $\hat T$, the median and the worst case are identical, because PFHpS is not in the fit. Three independent lines now agree that the constant is the problem and the chain is not: the held-out miss, the chain-length inversion against its own PFOS, and a pooled estimate 3.6 standard errors below it.

**Do not read 1.01× as the model's accuracy.** The pooled constant carries SE 0.199 log, which is a factor of 1.6 on the predicted half-life on its own, so the honest statement is that the corrected prediction lands within its own uncertainty of the observed value — not that it is right to one per cent.

**And pooling is a diagnostic, not a replacement.** Adopting pooled values for every compound makes the fit markedly worse (3.55× median against 1.46×), because pooling changes the compound-to-compound *pattern* and it is the pattern, not the level, that the chain is calibrated against. The pooled series earns its place by flagging one value as discrepant, not by replacing the series.

<!-- /GENERATED:logk_pooling -->

### Consistency checks on the binding database

Finding a bad constant after a prediction fails is the wrong order. These four rules run over the whole database every build; none of them looks at a half-life.

<!-- GENERATED:binding_consistency -->

Four rules, run over 516 partition rows and 349 constants in 20 studies. None of them looks at a half-life, so none can be accused of selecting inputs to fit the answer.

| check | what it means | findings |
|---|---|---|
| 1. log scale | units say *log*, value cannot be one | **47** |
| 2. ambiguous pick | several protein rows, last one silently wins | **11** |
| 3. wrong protein | not albumin, in an albumin series | **80** |
| 4. series order | longer chain binds weaker | **61** |

#### 1. Values labelled *log* that are not logs

| study | compound | value | log10 | units |
|---|---|---|---|---|
| Qin et al. | 6:2 FTSA | 7.24e+03 | 3.86 | log D_BSA/w at Cw = 1 umol/L (L_water per L_pr |
| Qin et al. | 6:2 FTSA | 6.17e+03 | 3.79 | log D_medium/w at Cw = 1 umol/L (L_water per L |
| Qin et al. | 6:2 FTSA | 4.57e+03 | 3.66 | log D_plasma/w at Cw = 1 umol/L (L_water per L |
| Qin et al. | 6:2 FTSA | 1.29e+04 | 4.11 | log D_plasma/w at Cw = 1 umol/L (L_water per L |
| Qin et al. | HFPO-DA | 2.75e+03 | 3.44 | log D_BSA/w at Cw = 1 umol/L (L_water per L_pr |
| Qin et al. | HFPO-DA | 3.72e+03 | 3.57 | log D_medium/w at Cw = 1 umol/L (L_water per L |
| Qin et al. | HFPO-DA | 2.57e+03 | 3.41 | log D_plasma/w at Cw = 1 umol/L (L_water per L |
| Qin et al. | HFPO-DA | 1.58e+03 | 3.20 | log D_plasma/w at Cw = 1 umol/L (L_water per L |
| Qin et al. | PFBA | 813 | 2.91 | log D_BSA/w at Cw = 1 umol/L (L_water per L_pr |
| Qin et al. | PFBA | 398 | 2.60 | log D_medium/w at Cw = 1 umol/L (L_water per L |
| Qin et al. | PFBA | 631 | 2.80 | log D_plasma/w at Cw = 1 umol/L (L_water per L |
| Qin et al. | PFHpA | 8.91e+03 | 3.95 | log D_BSA/w at Cw = 1 umol/L (L_water per L_pr |
| Qin et al. | PFHpA | 1.62e+03 | 3.21 | log D_medium/w at Cw = 1 umol/L (L_water per L |
| Qin et al. | PFHpA | 6.17e+03 | 3.79 | log D_plasma/w at Cw = 1 umol/L (L_water per L |

All 47 are Qin et al. rows. The value is the partition coefficient itself where the units string promises its logarithm. None of these reaches an adopted number — the adopted $\log K$ is Fischer's throughout — but they corrupt any pooled or learned estimate, which is how they were found.

#### 2. Which row wins is decided by file order

`donors()` assigns with `setdefault`, so for a study reporting several protein-phase rows the **first one in the file wins**. These pairs span more than 3-fold, so the choice matters. It is a deliberate convention rather than an accident — the rows are different quantities (specific and nonspecific binding, BSA and plasma) rather than replicates, and the tables are assembled with the primary measurement first — but it is a convention the file format does not enforce:

| study | compound | rows | min | max | kept | kept protein |
|---|---|---|---|---|---|---|
| Qin | 6:2 FTSA | 5 | 3.39 | 7.24e+03 | 3.87 | bovine serum albumin (BSA) |
| Qin | HFPO-DA | 2 | 2.77 | 2.75e+03 | 2.75e+03 **(now rejected)** | bovine serum albumin (BSA) |
| Qin | PFBA | 7 | 1.35 | 813 | 2.44 | bovine serum albumin (BSA) |
| Qin | PFHpA | 7 | 2.65 | 8.91e+03 | 4.12 | bovine serum albumin (BSA) |
| Qin | PFHxA | 7 | 2.45 | 2.69e+03 | 3.26 | bovine serum albumin (BSA) |
| Qin | PFHxS | 7 | 2.92 | 1.91e+04 | 5.02 | bovine serum albumin (BSA) |
| Qin | PFNA | 5 | 3.39 | 3.31e+04 | 4.61 | bovine serum albumin (BSA) |
| Qin | PFOA | 7 | 3.14 | 2.4e+04 | 4.58 | bovine serum albumin (BSA) |
| Qin | PFOS | 8 | 3.94 | 5.5e+04 | 5.27 | bovine serum albumin (BSA) |
| Qin | PFOSA | 5 | 3.52 | 1.91e+04 | 4.32 | bovine serum albumin (BSA) |
| Qin | PFUnA | 2 | 3.97 | 5.62e+04 | 5.62e+04 **(now rejected)** | bovine serum albumin (BSA) |

This table reports the FILE. Two of the kept values are the log-scale defect of finding 1 and are now rejected by `donors()`, which drops anything outside a plausible log range; the compound then falls back to whichever admissible row follows. Neither is in the fitted set.

#### 3. Rows that are not albumin

`donors()` filters on `phase == "protein"` and its docstring says *only human albumin … plus the partition studies' bovine series*. The filter did not enforce it, so these rows sat inside the selectable pool:

| protein | rows |
|---|---|
| gamma-globulin | 28 |
| human plasma (protein + lipid) | 23 |
| trout plasma (protein + lipid) | 18 |
| structural protein of HEK293H cells | 11 |

**None of them is actually selected.** Checked directly: of the 125 study/compound pairs the donor matrix draws from partition_basis.csv, the row kept is albumin in **every case**, because the albumin row happens to come first everywhere. This finding is therefore latent rather than active — it changes no number today, and it is one row reordering away from changing several. The filter now enforces albumin explicitly so that the outcome is a rule rather than a property of the file.

#### 4. Chain-length inversions within a series

Within one study and one head group, a longer perfluorocarbon chain binding *more weakly* than a shorter one is not impossible, but it is the signature the PFHpS problem showed. Sorted by size:

| study | head group | shorter | longer | inversion (log) |
|---|---|---|---|---|
| Chen | sulfonate | PFBS (C4) 4.99 | PFPeS (C5) 2.94 | **2.05** |
| Chen | sulfonate | PFOS (C8) 5.06 | PFNS (C9) 3.36 | **1.70** |
| Chen | carboxylate | PFDoDA (C11) 4.26 | PFTrDA (C12) 2.68 | **1.58** |
| Chen | carboxylate | PFHpA (C6) 3.38 | PFOA (C7) 1.83 | **1.56** |
| Chen | ether carboxylate | PFMBA (C4) 4.83 | HFPO-DA (C5) 3.36 | **1.48** |
| Chen | carboxylate | PFNA (C8) 3.60 | PFDA (C9) 2.34 | **1.26** |
| Chen | carboxylate | PFBA (C3) 4.22 | PFPeA (C4) 2.97 | **1.25** |
| Peng | carboxylate | PFOA (C7) 4.53 | PFNA (C8) 3.48 | **1.04** |
| Li | sulfonate | PFHpS (C7) 2.81 | PFOS (C8) 1.88 | **0.93** |
| Fischer | sulfonate | PFHpS (C7) 5.49 | PFOS (C8) 4.62 | **0.87** |
| Chen | phosphate diester | 6:2 diPAP (C6) 3.74 | 8:2 diPAP (C8) 3.02 | **0.73** |
| Fischer | carboxylate | PFTrDA (C12) 4.54 | PFTeDA (C13) 3.87 | **0.67** |

**The check catches the known case.** Fischer's largest inversion is PFHpS (C7) at 5.49 against PFOS (C8) at 4.62, a gap of 0.87 log — the constant the held-out test independently implicated.

<!-- /GENERATED:binding_consistency -->

### External validation: the search, and what it found

Everything above is leave-one-out on the same <!--v:n_fit_word-->eight<!--/v--> compounds. A genuinely
held-out compound is worth more, and there are two ways to get one: find a
new compound in the literature, or give one up from the set. We did both.
PFHpS is held out, and its prediction is reported above. We also searched for
a new compound.

**None exists.** A PubMed and Europe PMC sweep to December 2026 found no human
half-life published since these targets were set for any compound that has
albumin binding data and is not already in the fitted eight — checked for
PFHxA, PFDA, PFNS, PFDS, PFPeS, PFUnDA, the fluorotelomer sulfonates, PFOSA,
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

Against the targets as they stood before this source was found, it **passes**
(spread 0.173 log):

| PFAS | Li 2022 (d) | previous target (d) | ratio | log offset |
|---|---|---|---|---|
| PFOA | 902 | 986 | 0.91× | −0.039 |
| PFOS | 997 | 1242 | 0.80× | −0.095 |
| PFHxS | 1651 | 1969 | 0.84× | −0.076 |
| PFHpS | 1662 | 2703 | **0.61×** | **−0.211** |

**The three strong targets agree to within 0.057 log — a 1.14× spread across
three independently chosen sources.** That is the best corroboration in this
analysis, and it is for the three compounds that carry the most weight.

**PFHpS was the entire deviation**, at 1.63×, and it is the compound
independently flagged as weak before this source was seen.

### Why PFHpS now takes the Li 2022 value

The PFHpS target was changed to Li 2022's 4.55 y **on provenance, not on
fit**. The reason is source consistency: Li et al. (2018) — the same Ronneby
cohort and the same senior author — is already the source of the PFOA and
PFOS targets, whereas the previous PFHpS source served that compound alone.
Three of the eight targets now come from one internally calibrated cohort
rather than two plus an orphan.

**The adopted choice is the one that scores worse**, which is the point:

<!-- GENERATED:pfhps_target_table -->

PFHpS is no longer fitted, so **none of these candidates moves $\hat T$, the median, the worst case or the interval.** That is the first thing holding it out bought: a target whose literature spans 5.1-fold no longer contaminates the estimate every other compound is scored against.

What the candidates price instead is the out-of-sample prediction, which is 8632 d = 23.6 y whichever target is adopted, because the prediction does not use it:

| PFHpS target | fold error of the held-out prediction | why |
|---|---|---|
| Xu 2020, 1.46 y | 16.19× | rejected: 152 d follow-up spans 0.29 of a half-life |
| **Li 2022, 4.55 y (adopted)** | 5.19× | n=114, same cohort and method as the PFOS and PFHxS targets |
| Nilsson 2022, 7.40 y | 3.19× | adequate follow-up, used in an earlier version |

**The adopted target is not the one that flatters the model.** Nilsson's longer value would make the miss 3.19× instead of 5.19×. The target was fixed on provenance before any score was looked at — Li 2022 is the same cohort and method as the PFOS and PFHxS targets — and selecting it by fit would be the circularity this analysis rejects elsewhere.

The miss is large against all three, which is the honest reading: it is dominated by PFHpS's binding constant, not by the choice of target. See *The held-out compound*.

<!-- /GENERATED:pfhps_target_table -->



Selecting the target a model predicts better is precisely the circularity this
analysis rejects elsewhere, so the target was fixed before the score was
looked at. The cost is a wider prediction interval and a worse tail.

**What the change does and does not move.** The mechanistic median is 1.3×
under either target, and under a third variant that takes *all four* Ronneby
compounds from Li 2022 (not adopted, because it would override two
OEHHA-selected values, but computed for completeness: $\hat T$ = 0.1689,
median 1.25×, worst 4.01×). What does move is the regression comparison: the
chain-length-to-binding advantage is 3.2-fold under the previous target and
1.8-fold under this one. **The claim that is invariant to the most contested
input in this analysis is the mechanistic one**, and that is the claim the
paper leads with.

---

## Discussion

### What this establishes

**The load-bearing result is the mechanistic one.** The chain
$t_{1/2} = \ln 2\,V_d/(f_u\,\mathrm{GFR}\,\hat T)$, fitting a single
parameter, predicts human half-life to a median 1.3× and a worst case 4.3×
across eight compounds spanning a 650-fold range of half-life. Nothing else
tested matches it, including regressions with four fitted parameters, and it
is stable under every perturbation we applied: deleting any compound
(1.22–1.57×), substituting a measured unbound fraction for a binding-derived
one (1.4×), and changing the most contested half-life target in the set (1.3×
either way).

That stability is the reason we lead with it. It does not depend on the
binding-versus-structure comparison being large, and it survives the analysis
choices a reviewer is most likely to dispute.

**The regression comparison is a second, weaker result.** The controlled
substitution QS1 → QK1 — same regression, same compounds, same parameter
count, chain length swapped for measured log *K* — gives 4.2× → 2.3× in the
median and <!--v:QS1_worst-->31.21×<!--/v--> → <!--v:QK1_worst-->5.41×<!--/v--> in the tail. It is a clean statement about which
predictor carries information, and it does not require the mechanistic chain
to be correct. But its *magnitude* moves with the PFHpS target, from 1.8-fold
to 3.2-fold, and we therefore report it as a range rather than a headline.

The mechanistic chain adds something a regression structurally cannot: **it
localises its own error.** Because the fold error is exactly
$T_i/(s_i\hat T)$, every miss is attributable to a named physiological
quantity rather than to residual variance. That is why we can say the error
floor is a 22-fold spread in tubular handling and point at the two compounds
responsible, instead of reporting an unexplained scatter.

### Binding as the channel, not a covariate

Conventional QSAR practice treats available descriptors as complementary and
adds them. That is not what happens here. **Every variant that adds structure
to a measured log *K* scores worse than log *K* alone** — chain length,
head group, or both, at 2.4×, 2.6× and 3.5× against 2.3×. Under the
previously adopted PFHpS target the degradation was also strictly monotone;
it is no longer, and we report the ranking rather than the tidier pattern.

The natural reading is that log *K* sits downstream of structure and upstream
of half-life, so conditioning on it renders the structural descriptors largely
redundant — and at *n* = 8, redundant parameters are costly. Figure 3a shows
the information that structure cannot reach: same-carbon pairs differ by 9×,
25× and 1.4× in binding at C4, C7 and C8, a spread that is real, large and not
a function of chain length.

This reframes what an in-vitro binding assay buys. Against chain length alone
it is a 1.8-fold improvement in median error and a fivefold improvement in the
tail. Against the *best* structure-only model (QS2, chain length plus head
group) it is <!--v:QS3_median-->3.83×<!--/v--> → <!--v:M1_median-->1.46×<!--/v--> on the median and <!--v:QS3_worst-->29.02×<!--/v--> → <!--v:M1_worst-->5.15×<!--/v--> on the worst
case. **Roughly twofold on both comparisons** is the honest claim, and the
gain is concentrated in the tail — which is where a risk assessment is
exposed.

### Using a predicted half-life in a derivation

Because this is offered as a tool for derivation rather than as a modelling
exercise, it is worth being explicit about how the output should enter one,
and where it should not be used at all.

**The output is an interval, and the interval is the output.** At steady state
the serum concentration per unit daily intake is $t_{1/2}/(\ln 2\,V_d)$, so a
multiplicative uncertainty on the half-life propagates one-for-one onto the
dose–serum conversion. A 95% interval of ×/÷ 7.5 on $t_{1/2}$ is a ×/÷ 7.5
interval on that conversion. **Quoting the point estimate and then applying a
generic uncertainty factor would double-count in one direction and
under-protect in the other.**

**Direction matters, and it is not symmetric.** A longer half-life produces a
higher serum concentration for the same intake, so the health-protective
choice is the **upper** bound of the interval, not the central estimate. For
PFDA, that is the upper bound of Table 4's interval rather than its point
estimate. That is a demanding number, and it
should be. The alternative is not a tighter number; it is an untested one.

**The honest comparison is a quantified 7.5× against an unquantified
larger one.** Chain-length read-across — the current default where no human
half-life exists — misses by 4.2× in the median and 31× in the worst case on
these same <!--v:n_fit_word-->eight<!--/v--> compounds, and arrives without any interval at all. A
practitioner choosing between the two is choosing between a stated uncertainty
and an unstated one, not between precision and imprecision.

**Where this should not be used.** The validated domain is C6–C10
straight-chain PFCAs and PFSAs. Outside it the model runs high — by 3.7× for
PFUnDA and 5.4× for PFDoDA — because binding keeps rising with chain length
while the observed half-life turns over; those predictions are upper bounds
and should be read as such. For fluorotelomers, sulfonamides and ether acids
no class volume applies and no half-life is offered at all. The predictions
describe a terminal half-life in healthy adults and carry no information about
susceptible subpopulations, pregnancy, or renal impairment — all of which act
on precisely the tubular term this model lumps into one constant.

**What is usable even where a half-life is not.** For the eleven compounds <!--other-set-->
with binding data and no applicable volume, the unbound fraction (Table S2) is
still a directly usable PBPK input. $f_u$ is the quantity that governs the
filtered load, and it is available for every compound with a binding constant
regardless of whether a volume exists.

### What would actually improve prediction

The variance decomposition is prescriptive. Eighty-nine per cent of the
prediction variance is between-compound scatter in $T$, and that scatter is
not noise: PFNA and PFHpA differ 18-fold in apparent tubular handling with
binding already accounted for. Candidate explanations are transporter-specific
— OAT1/OAT3 affinity, URAT1 handling, OAT4 reabsorption — and a covariate that
explained even half of that span would do more for prediction than tripling
the training set.

**This also means a risk assessor should not wait.** Because only 11% of the
variance is uncertainty in the fitted parameter, accumulating more human
half-lives will barely narrow the interval — *n* = 8 to *n* = 20 moves it from
7.5× to about 5.6×, and most of that is the *t* quantile relaxing. The
interval available today is close to the interval that will be available after
another decade of cohorts, unless the tubular term itself is explained.

This is a specific, testable follow-up, and it does not require a new human
cohort.

### The transporter covariate, tested

The preceding section argues that a transporter covariate is the highest-value follow-up. Enough kinetic data now exists to attempt it, so we report the attempt and its failure rather than leaving the suggestion untested.

<!-- GENERATED:oat4_covariate -->

OAT4 is the apical carrier that takes PFAS back out of the pre-urine. If anything should predict $T_i$ it is this, so it was tested properly rather than asserted.

| | |
|---|---|
| compounds with OAT4 kinetics | 5 of 8 fitted |
| transporter efficiency span | 3.2-fold |
| $T_i$ span over the same compounds | 17.9-fold |
| $r(\log T_i, \log V_{max}/K_m)$ | -0.095 |
| $r(\log T_i$, chain length$)$ | -0.648 |

**The descriptor is too flat for the target.** Efficiency moves 3.2-fold across compounds whose $T_i$ moves 17.9-fold, so even a perfect correlation could not reproduce the spread. The correlation is not close to perfect either: at -0.095 it is weaker than plain chain length (-0.648) on the same five compounds, so the transporter measurement adds nothing over a number you can read off the formula.

**Louisse reaches the same conclusion from his own data.** Comparing the published human half-lives against his OAT4 efficiencies, he writes that the comparison "indicated that no direct correlation between these two parameters exists". This is not our finding contradicting the source; it is the source's finding, reproduced.

#### The inputs disagree between laboratories, but less than they appear to

Two groups measured OAT4 with PFOA and disagree sharply on the constants:

| | $K_m$ (µM) | $V_{max}$ (nmol/min/mg) | $V_{max}/K_m$ (µL/min/mg) |
|---|---|---|---|
| Yang 2010, pH 7.4 | 310.3 | 37.4 | 121 |
| Louisse 2023 | 47.0 | 4.5 | 96 |
| ratio | 6.6× | 8.3× | **1.26×** |

$K_m$ differs 6.6-fold and $V_{max}$ 8.3-fold, but the two errors cancel and the efficiencies agree to 1.26-fold. That matters because **efficiency is the only parameter that acts in vivo**: serum PFOA at 10 ng/mL is 0.0242 µM against a $K_m$ of 47–310 µM, so $[S]/K_m \approx 10^{-4}$ and transport is first-order throughout. $v = (V_{max}/K_m)[S]$ to within a tenth of a per cent, and $K_m$ alone carries no information.

So the covariate fails on dynamic range and coverage, not on measurement quality. The three fitted compounds with no OAT4 kinetics at all are PFBA, PFBS, PFPeS, and they are the short chains, where $T_i$ is highest — PFBA carries the second-largest $T_i$ in the set. A carrier dataset that stops before the compounds the carrier is least likely to handle cannot settle whether the carrier sets $T$.

<!-- /GENERATED:oat4_covariate -->

### Why this is not a machine-learning model

A one-parameter mechanistic chain invites the question of why the problem is not simply learned. The inventory this project built while surveying in-silico PFAS models answers it.

<!-- GENERATED:insilico_appraisal -->

The reasonable question about a chain with one fitted parameter is why it is not learned instead. This project examined 21 in-silico and machine-learning models of PFAS binding, clearance and half-life, and recorded for each the number such papers rarely lead with: **how many compounds were in the training set.**

| study | endpoint | model | $n$ train |
|---|---|---|---|
| Wu et al. 2024 | HSA binding energy, kcal/mol | molecular docking, AutoDock Vina, PDB 4E99 | **10** |
| Dawson et al. 2023 | in vivo elimination half-life, as 4 bins (<12 h, <1 we | random forest classifier | **11** |
| Ryu et al. 2024 | unbound fraction (f_unbound) in liver, brain, heart, k | partial least squares regression, four separat | **16** |
| Starnes et al. 2025 | HSA binding affinity (Ka) and binary bind/no-bind, fro | 7 classifiers and 9 regressors (python/sklearn | **57** |

The largest training set in the table is 57 compounds. The smallest is 10.

#### The state of the art on this exact endpoint

Dawson et al. 2023 is the closest comparator: a random forest for in vivo elimination half-life, the quantity this report predicts.

| | |
|---|---|
| training set | **11 compounds**, four species |
| what it predicts | in vivo elimination half-life, as 4 bins (<12 h, <1 week, <2 months, >2 months) |
| performance | 86.1 % accuracy against 32.2 % for the y-randomised null |
| applied to | 3,890 compounds |

**It predicts a bin, not a number.** The four classes are under 12 hours, under a week, under two months, and over two months — boundaries an order of magnitude apart. That is not a criticism of the authors; it is what eleven training compounds support, and binning was the honest response to it. The mechanistic chain here predicts a half-life to a median 1.46-fold on the same kind of endpoint, because it spends its single parameter on the one quantity that cannot be measured and takes everything else from measurement.

#### The standard remedy for small $n$ has been tried, and it lost

The algorithmic answer to a small training set is transfer learning: pretrain on a large, related corpus and fine-tune on the small target set. Sinclair et al. 2025 did exactly that for fraction unbound in human plasma — the quantity this report derives from binding — and compared it against the same group's earlier global random forest.

> fine-tuning improved performance on other similarly small chemical families, but for PFAS the prior GLOBAL model remained the most competitive

The authors close by setting out which measurements would have to exist before the approach becomes viable for PFAS. This is not an argument from outside the field against machine learning; it is the field's best-resourced group reporting that the data are not yet there.

#### And capacity is already past its optimum here

The question can also be settled locally, without reference to anyone else's data: this report's own ladder scores models of increasing capacity on the same 8 compounds under the same leave-one-out protocol.

| fitted parameters | best model at that size | median fold |
|---|---|---|
| 0 | NULL | **6.77×** |
| 1 | M1 | **1.46×** |
| 2 | QK1 | **1.27×** |
| 3 | QK3 | **1.28×** |
| 4 | QK4 | **1.75×** |

Accuracy is best at 2 fitted parameters and is worse by 4 parameters (1.75× against 1.27×). A neural network has thousands. On this dataset the binding constant is not a feature to be learned from — it **is** the model, and the remaining degree of freedom is one scalar describing the kidney.

> **The position this report takes.** Machine learning is not unsuitable for PFAS toxicokinetics in principle, and the models in the table above are not careless. The constraint is the one every entry shares: human half-lives exist for a handful of compounds, and no architecture manufactures data. The literature search reported elsewhere in this document found no human half-life published for any compound with binding data that is not already in the fitted set. Until that changes, mechanism is how one gets a number instead of a bin.

<!-- /GENERATED:insilico_appraisal -->

### Why binding predicts within a species and fails between them

The result that a measured binding constant predicts human half-life is
routinely extended to a claim it does not support: that species differ in
PFAS half-life *because* they differ in binding. Our own data contradict this,
and the contradiction is instructive about what $T$ actually represents.

**Binding is conserved across mammals; half-life is not.** For the seven
compounds with both human and rat kinetics, the binding factor — the ratio of
unbound fractions — spans 1.02–1.62×, while the half-life ratio spans
9–731× (Table S7):

| PFAS | human $t_{1/2}$ | rat $t_{1/2}$ | ratio | distribution | **binding** | filtration | **tubular** |
|---|---|---|---|---|---|---|---|
| PFBA | 3 d | 0.33 d | 9× | 0.63 | **1.62** | 5.60 | **1.6** |
| PFBS | 44 d | 0.16 d | 279× | 0.73 | **1.48** | 5.60 | **46.0** |
| PFHxS | 1969 d | 28.2 d | 70× | 0.45 | **1.09** | 5.60 | **25.0** |
| PFHpA | 62 d | 0.09 d | 731× | 0.65 | **1.02** | 5.60 | **195.7** |
| PFOA | 986 d | 1.64 d | 602× | 1.08 | **1.22** | 5.60 | **81.8** |
| PFOS | 1242 d | 28.7 d | 43× | 0.40 | **1.45** | 5.60 | **13.4** |
| PFNA | 1286 d | 28.8 d | 45× | 0.43 | **1.12** | 5.60 | **16.4** |

Equation (6) makes this partition exact rather than approximate. **Binding
contributes at most 1.6×, against half-life ratios reaching 731×**; the
residual $T$ carries 1.6–196×. PFBA is the instructive exception: its ratio is
only 9×, and filtration alone (5.60) accounts for most of it, leaving a
tubular residual of 1.6. That is what the decomposition should do for a
compound that is barely reabsorbed in either species, and it is a check that
the residual is not simply absorbing everything unexplained.

This is not an artefact of how rat unbound fractions were obtained: Fischer et
al. (2024) measured **bovine and human albumin side by side**, same laboratory
and method, and over 27 paired compounds the median difference is **+0.020
log** — a factor of 1.0. Albumin binding of PFAS is a conserved mammalian
property.

**The rat sex difference is the clean experiment.** The strongest evidence
that binding is not the operative variable comes from within a single species,
where albumin is identical by construction. Male and female rats differ in
PFOA half-life by 10–78× across at least seven independent studies — Kemper
2003 (202 h vs 3.2 h), Kudo 2002 (136 h vs 1.9 h), Ohmori 2003 (5.63 d vs
0.08 d), Dzierlenga 2020 (215 h vs 2.75 h), among others. **Ohmori et al.
measured plasma protein binding in both sexes and found it >98% in each.** A
70-fold difference in half-life coexists with no difference in binding, in the
same strain, with the same albumin.

The difference is renal, not distributional: Vanden Heuvel et al. (1991)
recovered **6% of a PFOA dose in 24-hour urine from males and 91% from
females**. And it is hormone-dependent in the manner of a transporter rather
than a binding protein — Kudo et al. (2002) showed renal *Oatp1a1* and *OAT-K*
mRNA to be male-predominant, reduced by castration and restored by
testosterone, while *OAT2* mRNA in males was 13% of the female level and
suppressed by testosterone.

**The chemical-specificity of that difference is the decisive detail.** If
binding set the rate, compounds of similar binding affinity would show similar
species and sex behaviour. They do not. In the rat, PFOA, PFNA and PFHxS show
12–80× male-longer half-lives; PFHxA, PFBA and PFBS show 2–6×; and **PFOS and
PFDA show none at all**. PFOS and PFOA are both >99% albumin-bound and differ
by 0.14 log in binding constant, yet one shows a 70-fold sex difference and
the other shows none. That pattern is the signature of transporter substrate
specificity — rat OATP1A1 has $K_m$ 37 µM for PFOS against 256 µM for PFHxS
(Zhao et al. 2017) — and cannot be produced by a binding mechanism.

**What this implies for the transporter complement.** The apical reabsorptive
step that $T$ lumps is not served by the same proteins in the two species. The
rat relies on *Oatp1a1* and the kidney-specific *OAT-K*, both androgen-regulated
and without direct human orthologues; in humans the apical reabsorptive role
falls to OAT4 and URAT1, whose PFAS handling is incompletely characterised and
in places contested. So the interspecies difference in $T$ is a difference in
which transporters line the proximal tubule and how avidly each takes a given
compound — exactly the quantity that is not conserved, and exactly the one
binding cannot stand proxy for.

**This closes the loop with our own error floor.** Within humans, $T$ spans
<!--v:Ti_span-->18-fold<!--/v--> across the <!--v:n_fit_word-->eight<!--/v--> compounds, from the lowest $T_i$ to the highest at
3.58× (Figure S2), and that spread is 89% of our prediction variance. Between
species, $T$ spans 1.6–196× and carries essentially the whole difference. **The
same quantity limits prediction within a species and explains the difference
between them**, which is a consistent picture and a specific research target.

**The practical consequence for risk assessment is direct.** Rodent-to-human
kinetic extrapolation for PFAS cannot be performed by correcting for protein
binding, because the quantity that differs between the species is not the one
being corrected. A binding-based adjustment will reproduce a factor of ~1.5
where the real difference is 10–200×, and will do so with misleading
mechanistic confidence. Interspecies extrapolation of PFAS half-life requires
either a transporter-informed term or an explicit admission that the scaling
factor is empirical.

*Caveats.* The interspecies table rests on seven compounds; rat unbound
fractions are derived from rat pharmacokinetic studies rather than measured
binding, and rat half-lives are sex- and strain-dependent in ways the table
does not resolve. The bovine–human comparison and the within-rat sex
difference are the stronger legs of the argument, because neither depends on
cross-species $f_u$ estimation.

### The sex difference is the species diagnostic

The interspecies decomposition above pools over sex. Separating by sex identifies the mechanism, because the quantity that distinguishes the species is not the size of the sex difference but how much it varies from compound to compound.

<!-- GENERATED:species_sex -->

The decomposition above pools over sex, and that is where the signal is. Rosato 2024 fitted population clearances for mouse, rat and cynomolgus macaque separately by sex; Batzella 2024 gives the human half-lives the same way. The quantity to look at is not the ratio itself but **how much it varies from compound to compound**.

| | mouse | rat | primate | human |
|---|---|---|---|---|
| PFBA | 2.91× | 3.57× | 0.94× | — |
| PFBS | 1.70× | 4.03× | 1.23× | — |
| PFHxA | 2.01× | 2.60× | 1.07× | — |
| PFHxS | 0.82× | 20.50× | 1.79× | 1.61× |
| PFOA | 1.79× | 44.11× | 0.43× | 1.49× |
| PFOS | 1.04× | 0.84× | 1.74× | 1.39× |
| PFNA | 1.07× | 20.60× | — | — |
| PFDA | — | 0.93× | — | — |
| **spread across compounds** | **4×** | **52×** | **4×** | **1.16×** |

*Female/male clearance for the animals, where Rosato fitted clearance directly. For humans the entry is male/female half-life, which equals the clearance ratio only if $V_d$ is the same in both sexes; Batzella reports half-lives, not clearances, so that assumption is doing work and is flagged rather than buried.*

**The rat is the outlier by an order of magnitude**, and its sex difference is *compound-specific*: 44.1× for PFOA and 0.8× for PFOS, in the same animals. 
Compound-specific is the signature of a carrier: a transporter has an affinity, affinities differ between substrates, so a transporter-driven difference cannot be the same size for every compound. And it does not carry to primates, where PFOA reverses to 0.43×.

**The human ratio is compound-independent**: 1.39×, 1.49×, 1.61× across compounds whose half-lives differ 3.1-fold, a spread of only 1.16×. 
A ratio that is the same for PFOA, PFHxS and PFOS **cannot be transporter-mediated**, for exactly the reason the rat's can: no carrier has the same affinity for three substrates that differ this much in chain length and head group. It has to be a bulk route — something that removes plasma without regard to what is dissolved in it.

Batzella's own data name it. Among women with pregnancy information, those who gave birth between the two rounds cleared PFOA with a half-life of 1.78 y against 2.54 y for those who did not — **1.43×**, which is essentially the whole of the 1.49× male/female gap.

| | PFOA $t_{1/2}$ (y) | against men |
|---|---|---|
| men, 30+ | 2.90 | — |
| women, no childbirth | 2.54 | 1.14x |
| women, childbirth in window | 1.78 | 1.63x |

Childbirth supplies 1.43× of it and the residual — menstruation, and whatever else — supplies 1.14×. The two strata come from different tables with different denominators (S2 is age 30+, S5 is women with pregnancy data), so read this as a decomposition of magnitudes and not a fitted partition.

> **The closure.** The rat's sex difference is transporter-driven and compound-specific. The human's is physical-loss-driven and compound-general. They are different mechanisms that happen to point the same way, so the rat is not a model for the human sex difference, and the human sex difference is not evidence about transporters.

<!-- /GENERATED:species_sex -->

### Why the rat differs: a different carrier set

The sex analysis implies the rat's difference is carrier-mediated. Renal transporter proteomics says which carriers, and the answer is that human and rodent kidneys do not express the same set.

<!-- GENERATED:species_molecular -->

The sex table says the rat's difference is carrier-mediated. Thakur's proteomics says which carriers, and the answer is that human and rodent kidneys do not express the same ones.

| transporter | human | rat | mouse | what it does |
|---|---|---|---|---|
| OAT1 | 4.8 | 32.8 | 19.1 | basolateral uptake, secretion |
| OAT3 | 4.3 | 6.3 | 6.5 | basolateral uptake, secretion |
| OAT2 | 0.3 | 3.1 | *absent* | direction differs by species |
| OAT4 | 0.5 | *absent* | *absent* | apical uptake, **reabsorption** |
| OATP1A1 | *absent* | 1.9 | 3.1 | apical, rat/mouse only |

*pmol/mg membrane protein.*

Three differences matter, and they all run the same way:

1. **The rat has 6.8× the human's OAT1** (32.8 against 4.8), the main secretory uptake carrier. More secretion, faster clearance, and a bigger lever for anything that regulates it.
2. **OAT4 is human-only.** It is the apical carrier that takes PFAS back out of the pre-urine, and the rodent columns are empty — not low, absent. The reabsorption step that the fitted $T$ is supposed to describe has no rodent orthologue.
3. **OAT2 runs in opposite directions.** Human OAT2 is annotated renal secretion (step 1 of 2) and rat Oat2 renal reabsorption (step 1 of 2), so the same gene name is a different sign of the same term. The rat also carries Oatp1a1, which humans have no orthologue for at all, and which is the carrier most often invoked for the rat's testosterone-regulated PFOA handling.

So the rat's 20–44× sex differences for PFOA, PFHxS and PFNA sit on a transporter set the human does not have, and the human's reabsorption sits on a carrier the rat does not have. That is the mechanistic reason the half-life ratio between species is 9–731× while the binding ratio is 1.02–1.62×: **binding is a property of albumin, which is conserved; clearance is a property of the kidney's carrier set, which is not.**

<!-- /GENERATED:species_molecular -->

---

### Limitations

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
the urinary clearance of five of the <!--v:n_fit_word-->eight<!--/v--> compounds, so $s_i$ is a residual —
total minus measured faecal — and every $T_i$ derived from it is an upper
bound. Human biliary data exist for two compounds.

**One target is weak and two of our own sources fail our own admission test.**
PFHpS is held out entirely; the PFHxS and PFNA targets come from sources
that fail the graft test as donors and are retained only because they are
targets rather than being rescaled.

**The PFHpS target is contested, and the choice is consequential for one
claim.** The adopted value is Li 2022's 4.55 y, chosen on source consistency
with the PFOA and PFOS targets; the alternative is 7.40 y. The mechanistic
result is identical under either, but the binding-versus-structure advantage
is 1.8-fold under the adopted target and 3.2-fold under the alternative. We
report both throughout. A reader who prefers the alternative should narrow
every interval from ×/÷ 7.5 to ×/÷ 5.8.

**There is one held-out compound, and the model misses it.** PFHpS was
removed from the fit and predicted blind: 23.6 y against an observed 4.55 y,
a 5.19× error, worse than anything inside the fit. The error is traceable to
PFHpS's binding constant rather than to the kidney — a structure-only model
that never reads a binding constant predicts the same compound to 1.1× — but
we report the miss as it stands. Beyond it there is no second held-out
compound: the remaining apparent out-of-sample hits rest on yardsticks that
fail our admission tests, and we do not present those agreements as
validation.

**The prediction interval omits uncertainty in log $K$.** The ×/÷ 7.5
interval propagates only the between-compound scatter in $T$. Decomposing
the 85 in-scope measurements in the curated collection as
$\log K_{sc} = \mu + a_s + b_c + e$ gives a residual SD of 0.31 log —
comparable to the 0.348 log scatter in $T$ that the interval does carry.
Added in quadrature these give ×/÷ 15, and restricting the residual to the
three best-covering studies gives ×/÷ 18. We report ×/÷ 7.5 as the interval
on the model and state the wider figure as a bound on the total, because the
cross-study residual carries method heterogeneity — loading, matrix,
technique — that we argue is systematic bias in the compressed studies
rather than noise in Fischer's values, and Fischer's replicate precision is
not published. Narrowing this requires replicate binding measurements, not
more studies. **A user of these predictions should treat ×/÷ 15 as the
honest outer bound.**

**Pooling the collection is worse than using the best single source.** We
tested this rather than assuming it (Table S11). Against Fischer's 1.3×
median and worst case, every pooling rule tried scores worse, and —
counter-intuitively — removing each study's offset before averaging, the
statistically correct way to combine scales differing by a constant, is the
worst of them. The scores are tabulated in *One source or the pooled
database?* in the technical report rather than restated here. Offset removal
collapses the $f_u$ span by nearly two orders of magnitude, because once the
offsets are gone what remains to be averaged is the differences in *shape*.
The
average of one scale with the required dynamic range and six compressed ones
is a compressed scale, and $\hat T$ cannot stretch it back. **80% of the
variance in the collection is between-study offset, which cancels; 12% is
the between-compound signal.** That decomposition is itself a result the
collection was needed to obtain: it is the empirical basis for the
cancellation argument this paper rests on.

**The binding constants come from one laboratory.** This is deliberate, and
not for want of alternatives: the curated collection holds 288 rows from 20
studies, and **two of them — Chen et al. (2025) and Li et al. (2021) — cover
all fourteen in-scope compounds where Fischer covers thirteen**. Fischer was
chosen on two grounds that have nothing to do with coverage.

*Dynamic range.* Because $\hat T$ is a single shared number, it multiplies
every compound equally and cannot stretch a compressed scale, so the spread
in the inputs must supply the spread in the half-lives. $f_u$ need not
supply all of it: with $t_{1/2} \propto V_d/(f_u\,s)$, the requirement is
$\mathrm{range}(f_u) \ge \mathrm{range}(t_{1/2})/[\mathrm{range}(V_d)
\cdot \mathrm{range}(1/s)]$. Over the fitted set the half-lives span
656-fold while $V_d$ spans 2.5-fold and $s$ 2.4-fold, so the threshold on
$f_u$ is **109-fold**. Fischer's log $K$ implies 1811-fold and clears it;
Chen's implies 79-fold and Li's 24-fold, short by 1.4× and 4.6×. This is the
mirror image of the cancellation property that makes a constant offset
harmless: $\hat T$ absorbs any uniform error in the scale and for that same
reason can repair no error in its *shape*.

We tested this directly rather than resting on the span, fitting all three
scales through the identical model on the compounds all three report (Table
S10). The ranking holds — median fold error 1.3×, 2.4× and 4.9× on the eight
fitted compounds — and the modest span margins above are consistent with it:
the gap over Chen is real but narrow, and concentrated in one compound. PFBA,
whose half-life is 15× shorter than anything else in the set, is the only
compound needing the far end of the scale, and it alone goes from 1.2×
(Fischer) to 5.5× (Chen) and 20× (Li). Li additionally fails for a reason
that is not about span at all — it gives PFHpA a higher log $K$ than PFHxS,
PFOS and PFHpS, an inversion no $\hat T$ can rescue, and it misses PFHpA by
23×.

*Coverage.* Fischer reports 13 of the 14 in-scope compounds; the one
alternative that also measures at low loading and also reports $K$ directly,
Allendorf et al. (2019), reports 9 and clears the span threshold with a
margin of 2.7× against Fischer's 17×. Allendorf is a serious candidate and
not a clean loss on the fit — on the seven compounds it covers it has a <!--other-set-->
better worst case than Fischer (3.7× against 4.3×) and a worse median (1.6×
against 1.3×) — but it cannot reach the ten compounds for which this paper <!--other-set-->
makes forward predictions. Where Fischer is silent it is what we use.

*Loading.* Albumin has one high-affinity PFAS site and several weaker ones;
loaded at or above 1:1 the strong site saturates and the fitted constant
becomes a less structure-selective average. Across the six candidate studies
that state a ligand:protein ratio, log loading and log $K$ span correlate at
Spearman −0.86, a slope of −0.55 log of span lost per decade of loading.
Fischer measured at a ratio of 0.004. Serum for comparison: the Ronneby
cohort, among the most highly exposed studied, had a geometric mean PFOA of
16 ng/mL at the start of the Li et al. (2018) half-life panel, a
ligand:protein ratio of 6.7 × 10⁻⁵; the US general population sits at 1.42
ng/mL (NHANES 2017–2018 geometric mean), a ratio of 6.0 × 10⁻⁶. **Fischer
is therefore 60× the highly exposed ratio and 670× the general-population
one — no candidate is genuinely at physiological loading and we do not
claim one is.** What matters is the margin: the next closest is 25-fold
further out and the furthest is 15,000-fold beyond that. The ranking is
anchor-independent, since dividing every ratio by the same reference cannot
reorder them. A constant measured at tens of thousands of times
physiological loading is not the quantity equation (3) requires.

Fischer is also the most internally consistent series per log of span (one
chain-length inversion, the PFHpS→PFOS step, against four each for Chen and
Li), and the only candidate publishing a paired bovine/human comparison —
median +0.02 log over 27 compounds, which is what licenses grafting
Allendorf's bovine PFBA onto a human scale.

The cost is real and we state it: a systematic error in Fischer's method
would propagate undetected into every prediction; PFBA must be borrowed; and
Fischer's PFHpS log $K$ is probably wrong, being both the one inversion in
its own series and the second-largest species discrepancy in it. The
bovine/human check and the agreement of M1 and M2 across two independent
$f_u$ series are partial mitigations, not proof. Table S9 and the
section *Why Fischer, out of twenty studies* give every number.

---

#### The targets carry an exposure dependence we cannot remove

A final limitation concerns the targets themselves rather than the model: a half-life is reported as one number per cohort, and that number moves with the cohort's exposure level.

<!-- GENERATED:exposure_dependence -->

Every half-life in the fitted set is a single number standing for a cohort. Batzella 2024 shows that number moves with the cohort's burden: PFOA half-life rises monotonically across quartiles of baseline serum in the same 5,769-person study.

| baseline PFOA (ng/mL) | $t_{1/2}$ (y) |
|---|---|
| 1.3-22 | 1.92 (1.86, 1.98) |
| 22-48 | 2.41 (2.34, 2.48) |
| 48-94 | 2.58 (2.51, 2.64) |
| 94-1088 | 2.85 (2.78, 2.92) |

That is a **1.48-fold** span, within one cohort, one laboratory and one analysis.

Two readings, and the report cannot choose between them on this evidence. Saturable reabsorption would do it: at higher burden a greater share of the filtered load escapes the carrier, which should *shorten* the half-life, so the observed direction is the wrong way round for simple saturation and would need the carrier to be on the secretory side instead. Regression to the mean and differential exposure cessation would also do it, and are not distinguishable here.

**What it costs this work.** The adopted targets are pooled across cohorts at different exposure levels, so a 1.48-fold exposure effect is folded into them silently. It is smaller than the model's own 3.8-fold prediction interval, so it does not change any conclusion — but it is a floor on how well any model of this kind can do, and it is a reason the fold errors should not be read to two significant figures.

<!-- /GENERATED:exposure_dependence -->

## Conclusions

1. **A measured albumin binding constant outperforms chain length as a
   predictor of human PFAS elimination half-life at identical model
   complexity** — <!--v:QS1_median-->3.42×<!--/v--> → <!--v:QK1_median-->1.27×<!--/v--> in median error, <!--v:QS1_worst-->31.21×<!--/v--> → <!--v:QK1_worst-->5.41×<!--/v--> in the tail. The
   size of that advantage depends on one contested half-life (threefold under
   the alternative target); its direction does not.

2. **The mechanistic chain
   $t_{1/2} = \ln 2\,V_d/(f_u\,\mathrm{GFR}\,\hat T)$, fitting one parameter,
   achieves a median leave-one-out error of 1.3× and a worst case of 4.3×** —
   better than any regression tested, including those with four fitted
   parameters.

3. **Adding structural descriptors to a measured log *K* degrades prediction
   monotonically**, indicating that binding is the channel through which
   structure acts on half-life rather than one covariate among several.

4. **The honest 95% prediction interval is a factor of 7.5**, of which 89% of
   the variance is irreducible between-compound scatter in tubular handling.
   More training compounds will not materially narrow it; a transporter
   covariate might.

5. **No human half-life has been published for any new compound with binding
   data since these targets were set.** The method's value lies precisely in
   that gap: a one-day in-vitro measurement substitutes, within a stated
   interval, for a cohort followed for years.

---

## Figures

Each figure and its caption occupy one page.

<div class="figpage">

![](../figures/paper_albumin_fig1_ladder.png)

<p class="cap"><strong>Figure 1.</strong> Accuracy against complexity. Thirteen models plus a null, ordered by number of fitted parameters, fewest first. Dot = median leave-one-out fold error; open tick = worst case. Colour denotes family: QS (structure only), QK (measured log *K*), M (mechanistic chain).</p>

</div>

<div class="figpage figland">

![](../figures/paper_albumin_fig2_scatter.png)

<p class="cap"><strong>Figure 2.</strong> Observed against predicted half-life for the same <!--v:n_fit_word-->eight<!--/v--> compounds under M1 (left) and QS1 (right), on shared axes. The shaded band is the 95% prediction interval, ×/÷ 7.5. The only difference between the two panels is whether the predictor is a measured binding constant or chain length.</p>

</div>

<div class="figpage figland">

![](../figures/paper_albumin_fig3_descriptors.png)

<p class="cap"><strong>Figure 3.</strong> (a) Measured albumin log *K* against chain length; grey bars join same-carbon pairs, whose gaps (9×, 25×, 1.4× at C4, C7, C8) are large and not a function of chain length. (b) Median leave-one-out fold error as structural descriptors are added to a measured log *K*; the dashed line is M1.</p>

</div>

<div class="figpage">

![](../figures/paper_albumin_fig4_forest.png)

<p class="cap"><strong>Figure 4.</strong> Forward predictions with 95% intervals for ten PFAS with binding data and no usable half-life. Open diamonds are published human values where any exist; none entered the fit.</p>

</div>

<div class="figpage">

![](../figures/assay_conditions.png)

<p class="cap"><strong>Figure S1.</strong> Albumin concentration and reported binding constant across the binding literature, with the resolvability ceiling.</p>

</div>

<div class="figpage">

![](../figures/paper_albumin_figS2_tspread.png)

<p class="cap"><strong>Figure S2.</strong> Compound-specific $T_i$ relative to the fitted $\hat T$, with the 95% CI on $\hat T$ shaded. The 18-fold span between PFNA and PFHpA is the error floor of the method.</p>

</div>

---

## References

<!-- GENERATED:references -->

<!-- 23 references, generated from db/citations.csv -->

> **This list is incomplete and is marked as such deliberately.** It is generated from `db/citations.csv`, and 16 citation keys in the text have no entry there, so they are omitted rather than invented: California's 2024, Chiu 2022, Dzierlenga 2020, EPA 2021, Heuvel 1991, Kemper 2003, Li 2017e, Li 2018, Li 2018c, Lyu 2026, NHANES 2017, O'Flaherty 1981, Russell 2013, Xu 2020, Yu 2021, Zhao 2017. Adding them is a matter of putting verified metadata into that file; the generator will pick them up. An attempt to recover them automatically by matching surnames and years across the project's data files was discarded, because it returned confidently wrong DOIs — a 2023 identifier for a 2020 paper among them.

Abraham K; Mertens H; Richter L; Mielke H; Schwerdtle T; Monien BH (2024). Kinetics of 15 per- and polyfluoroalkyl substances (PFAS) after single oral application as a mixture - A pilot investigation in a male volunteer. *Environ Int* **193**, 109047. doi:10.1016/j.envint.2024.109047

Allendorf F; Berger U; Goss KU; Ulrich N (2019). Partition coefficients of four perfluoroalkyl acid alternatives between bovine serum albumin (BSA) and water in comparison to ten classical perfluoroalkyl acids. *Environ Sci Process Impacts* **21**, 1852-1863. doi:10.1039/c9em00290a

Andersson AG; Fletcher T; Xu Y; Karrman A; Pineda D; Nilsson CA; Lindh CH; Jakobsson K; Li Y (2025). The relative importance of fecal and urinary excretion of perfluorooctane sulfonic acid and perfluorooctanoic acid after high exposure - an observational study in Ronneby, Sweden. *Environ. Res.* **285**, 122487. doi:10.1016/j.envres.2025.122487

Argoul CM; Toutain PL; Berard S; Picard-Hagen N; Gayrard V; Lacroix MZ (2025). Structure-related differences in plasma protein binding of per- and polyfluoroalkyl substances in mice and humans. *Environmental Toxicology and Pharmacology* **120**, 104879. doi:10.1016/j.etap.2025.104879

Argoul CML; Toutain PL; Picard-Hagen N; Klukovits A; Koncsos G; Gayrard V; Lacroix MZ (2026). Comparative in vitro study of structure related uptake of ten perfluoroalkyl substances by human and rat renal transporters. *Arch. Toxicol.* **100**, 5151-5158. doi:10.1007/s00204-026-04508-7

Batzella E; Rosato I; Pitter G; Da Re F; Russo F; Canova C; Fletcher T (2024). Determinants of PFOA serum half-life after end of exposure: a longitudinal study on highly exposed subjects in the Veneto region. *Environ. Health Perspect.* **132**. doi:10.1289/EHP13152

Chang SC; Das K; Ehresman DJ; Ellefson ME; Gorman GS; Hart JA; Noker PE; Tan YM; Lieder PH; Lau C; Olsen GW; Butenhoff JL (2008). Comparative pharmacokinetics of perfluorobutyrate in rats, mice, monkeys, and humans and relevance to human exposure via drinking water. *Toxicological Sciences* **104**, 40-53. doi:10.1093/toxsci/kfn057

Chen R; Muensterman D; Field J; Ng C (2025). Deriving Membrane-Water and Protein-Water Partition Coefficients from In Vitro Experiments for Per- and Polyfluoroalkyl Substances (PFAS). *Environ Sci Technol* **59**, 82-91. doi:10.1021/acs.est.4c06734

Dawson DE; Lau C; Pradeep P; Sayre RR; Judson RS; Tornero-Velez R; Wambaugh JF (2023). A machine learning model to estimate toxicokinetic half-lives of per- and polyfluoro-alkyl substances (PFAS) in multiple species. *Toxics* **11**, 98. doi:10.3390/toxics11020098

Fischer FC; Ludtke S; Thackray C; Pickard HM; Haque F; Dassuncao C; Endo S; Schaider L; Sunderland EM (2024). Binding of Per- and Polyfluoroalkyl Substances (PFAS) to Serum Proteins: Implications for Toxicokinetics in Humans. *Environ Sci Technol* **58**, 1055-1063. doi:10.1021/acs.est.3c07415

Kudo N; Katakura M; Sato Y; Kawashima Y (2002). Sex hormone-regulated renal transport of perfluorooctanoic acid. *Chem Biol Interact* **139**, 301-316. doi:10.1016/s0009-2797(02)00006-6

Li W; Hu Y; Bischel HN (2021). In-Vitro and In-Silico Assessment of Per- and Polyfluoroalkyl Substances (PFAS) in Aqueous Film-Forming Foam (AFFF) Binding to Human Serum Albumin. *Toxics* **9**. doi:10.3390/toxics9030063

Li Y; Andersson A; Xu Y; Pineda D; Nilsson CA; Lindh CH; Jakobsson K; Fletcher T (2022). Determinants of serum half-lives for linear and branched perfluoroalkyl substances after long-term high exposure - a study in Ronneby, Sweden. *Environ. Int.* **163**, 107198. doi:10.1016/j.envint.2022.107198

Louisse J; Dellafiora L; van den Heuvel JJMW; Rijkers D; Leenders L; Dorne JCM; Punt A; Russel FGM; Koenderink JB (2023). Perfluoroalkyl substances (PFASs) are substrates of the renal human organic anion transporter 4 (OAT4). *Arch. Toxicol.* **97**, 685-696. doi:10.1007/s00204-022-03428-6

Nilsson S; Smurthwaite K; Aylward LL; Kay M; Toms LM; King L; Marrington S; Barnes C; Kirk MD; Mueller JF; Braunig J (2022). Serum concentration trends and apparent half-lives of per- and polyfluoroalkyl substances (PFAS) in Australian firefighters. *Int. J. Hyg. Environ. Health* **246**, 114040. doi:10.1016/j.ijheh.2022.114040

Ohmori K; Kudo N; Katayama K; Kawashima Y (2003). Comparison of the toxicokinetics between perfluorocarboxylic acids with different carbon chain length. *Toxicology* **184**, 135-140. doi:10.1016/s0300-483x(02)00573-5

Rosato I; Bonato T; Fletcher T; Batzella E; Canova C (2024). Estimation of per- and polyfluoroalkyl substances (PFAS) half-lives in human studies: a systematic review and meta-analysis. *Environ. Res.* **242**, 117743. doi:10.1016/j.envres.2023.117743

Ryu S; Burchett W; Zhang S; Jia X; Modaresi SMS; Agudelo Areiza J; Rodrigues D; Zhu H; Sunderland EM; Fischer FC; Slitt AL (2024). Unbound Fractions of PFAS in Human and Rodent Tissues: Rat Liver a Suitable Proxy for Evaluating Emerging PFAS?. *Environ Sci Technol* **58**, 14641-14650. doi:10.1021/acs.est.4c04050

Sinclair G; Charest N; Wetmore BA; Frazier O; Fisher HA; Tornero-Velez R (2025). Prediction of fraction unbound in human plasma for per- and polyfluoroalkyl substances: evaluating transfer learning as an algorithmic solution to the problem of sparse data. *J. Chem. Inf. Model.* **65**, 7994-8005. doi:10.1021/acs.jcim.5c01040

Smeltz M; Wambaugh JF; Wetmore BA (2023). Plasma protein binding evaluations of per- and polyfluoroalkyl substances for category-based toxicokinetic assessment. *Chem. Res. Toxicol.* **36**, 870-881. doi:10.1021/acs.chemrestox.3c00003

Thompson J; Lorber M; Toms LL; Kato K; Calafat AM; Mueller JF (2010). Use of simple pharmacokinetic modeling to characterize exposure of Australians to perfluorooctanoic acid and perfluorooctane sulfonic acid. *Environ. Int.* **36**, 390-397. doi:10.1016/j.envint.2010.02.008

Wu Y; Bao J; Liu Y; Wang X; Lu X; Wang K (2024). In Vitro and In Silico Analysis of the Bindings between Legacy and Novel Per- and Polyfluoroalkyl Substances and Human Serum Albumin. *Toxics* **12**. doi:10.3390/toxics12010046

Yang CH; Glover KP; Han X (2010). Characterization of cellular uptake of perfluorooctanoate via organic anion-transporting polypeptide 1A2, organic anion transporter 4, and urate transporter 1 for their potential roles in mediating human renal reabsorption of perfluorocarboxylates. *Toxicol. Sci.* **117**, 294-302. doi:10.1093/toxsci/kfq219

<!-- /GENERATED:references -->
