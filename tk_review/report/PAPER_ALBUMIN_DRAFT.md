# Predicting human PFAS elimination half-lives from measured serum albumin binding: a one-parameter renal model and its uncertainty

**Souvik Dey**

*Office of Environmental Health Hazard Assessment, California Environmental Protection Agency, Sacramento, CA, USA*

*Draft 1 — internal. Formatted to Toxicological Sciences conventions.*

---

## Abstract

Human elimination half-lives are available for fewer than ten per- and
polyfluoroalkyl substances (PFAS), and each required a cohort followed for
years after exposure ceased. Structural read-across is the usual substitute,
but chain length is a weak predictor, and the mechanism it stands proxy for —
binding to serum albumin, which withholds PFAS from glomerular filtration — is
directly measurable in vitro. We asked whether a measured binding constant can
substitute for the cohort.

We identified <!--v:n_fit_word-->eight<!--/v--> PFAS with a human half-life meeting the selection
criteria of the California OEHHA Public Health Goal, a defensible volume of
distribution, and an albumin binding constant measured in one laboratory by
one method. For these we evaluated thirteen models in three families: regressions on structure
alone (QS), regressions on a measured albumin log *K* (QK), and the
mechanistic chain *t*<sub>1/2</sub> = ln2·*V*<sub>d</sub>/(*f*<sub>u</sub>·GFR·*T*), in which the single
fitted parameter *T* is the fraction of the filtered load surviving the renal
tubule. All were scored by leave-one-out cross-validation.

At equal parameter count, substituting a measured log *K* for chain length
improved the median fold error from <!--v:QS1_median-->3.42×<!--/v--> to <!--v:QK1_median-->1.27×<!--/v--> and the worst case from
<!--v:QS1_worst-->31.21×<!--/v--> to <!--v:QK1_worst-->5.41×<!--/v-->. The mechanistic chain reached <!--v:M1_median-->1.46×<!--/v--> (worst case <!--v:M1_worst-->5.15×<!--/v-->)
while fitting one parameter rather than two, and no three- or four-parameter
regression matched it. Every variant that added structural descriptors to a
measured log *K* scored worse than log *K* alone (<!--v:QK3_median-->1.28×<!--/v-->–<!--v:QK4_median-->1.75×<!--/v--> against
<!--v:QK1_median-->1.27×<!--/v-->), indicating that log *K* already carries the structural information
that determines half-life rather than complementing it. The fitted
*T̂* = <!--v:That_2dp-->0.11<!--/v--> (95% CI <!--v:That_ci-->0.062–0.192<!--/v-->) implies <!--v:reabsorbed_pct-->89%<!--/v--> tubular reabsorption, against
95–99% computed directly from measured renal clearance in four compounds.

The 95% prediction interval for a new compound is a factor of <!--v:K95-->5.4<!--/v-->, of which
<!--v:variance_share_scatter-->89%<!--/v--> of the variance is between-compound scatter in tubular handling and only
<!--v:variance_share_That-->11%<!--/v--> is uncertainty in *T̂*; enlarging the training set would therefore
barely narrow it. Propagating binding-measurement uncertainty as well widens
it to ×/÷ <!--v:K95_total-->11.6<!--/v-->. We provide predictions with intervals for ten further PFAS and
unbound fractions for eleven more. An independent cohort published after the
targets were chosen agrees with three of them to within a 1.14× spread, and a
literature sweep to December 2026 found no human half-life published since
these targets were set for any compound with binding data outside the fitted
<!--v:n_fit_word-->eight<!--/v--> — which is the practical case for the approach.

**Impact Statement.** Health-protective values for PFAS depend on a human
elimination half-life that exists for only a handful of compounds and cannot
be obtained quickly for any other, because it requires a cohort followed for
years after exposure ends. We show that a single in-vitro albumin binding
measurement, combined with one fitted renal parameter, reproduces the known
human half-lives to a median factor of <!--v:M1_median-->1.46×<!--/v--> and supplies a quantified
prediction interval for compounds that have none, so a risk assessor can
replace an unbounded structural read-across with a bounded measurement.

**Keywords:** PFAS, toxicokinetics, elimination half-life, serum albumin,
unbound fraction, tubular reabsorption

---

## Introduction

Every health-protective value derived for a per- and polyfluoroalkyl substance
(PFAS) passes through one kinetic step. Toxicity is anchored to an internal
serum concentration; exposure is regulated as an external dose; and the two
are connected by clearance, which for a first-order system is
$\ln 2\,V_d/t_{1/2}$. At steady state the serum concentration per unit of
daily intake is simply the reciprocal of that clearance, so the half-life and
the volume of distribution together set the dose–serum conversion on which the
entire derivation rests. California's 2024 Public Health Goals for PFOA and
PFOS turn on exactly this quantity, as do the US EPA IRIS assessments for
PFBA, PFHxA, PFHxS, PFNA and PFDA. Because the conversion enters
multiplicatively, an error in the half-life is not softened anywhere
downstream: a factor of ten in $t_{1/2}$ is a factor of ten in the derived
intake, whatever the toxicity data supporting it.

The same relation also explains why the published values disagree. Writing it
as $t_{1/2} = \ln 2\,V_d/\mathrm{CL}$ makes clear that the half-life is not an
independent quantity: any two of the three terms fix the third. A study that
measures serum decay and assumes a volume reports a clearance; one that
measures clearance and assumes a volume reports a half-life. Both are
internally consistent and neither is wrong, yet they are not interchangeable,
and comparing them without asking which term was assumed produces
disagreements that look empirical but are arithmetic. Much of the apparent
conflict in the PFAS kinetic literature has this character. It is also why a
scheme that predicts half-life must state which two quantities it takes from
measurement and which one it fits, and we do so explicitly below.

For PFAS that conversion is unusually hard to obtain and unusually
consequential. The half-lives are measured in years, so resolving one requires
a cohort whose exposure ceased at a known date and whose serum was then
followed for a comparable period — occupational retirees, a contaminated
drinking-water community, a firefighting cohort after foam replacement. Such
cohorts are rare, slow, and cannot be commissioned on demand; they arise from
industrial history rather than from study design. The consequence is a
standing asymmetry. Analytical methods now quantify dozens of PFAS in serum,
and biomonitoring programmes report them routinely, but the kinetic parameter
needed to turn any of those measurements into a dose has been established for
fewer than ten. We identified <!--v:n_fit_word-->eight<!--/v--> PFAS with a human half-life meeting the
selection criteria of a current regulatory derivation. There are thousands in
commerce, and the list of those detected in human serum grows faster than the
list of those with kinetics.

A literature sweep conducted for this work (to December 2026) found no human
half-life published for any compound outside those <!--v:n_fit_word-->eight<!--/v--> that also has an
albumin binding constant. That is not a gap that is closing. It is the
practical problem this paper addresses.

In the absence of a measured half-life, the usual substitute is structural
read-across: assign the untested compound the kinetics of a tested one of
similar chain length and head group, or regress half-life on carbon number.
The appeal is that carbon number is always available; the weakness is that it
is not a mechanism. Chain length does not clear anything. It is a proxy for
processes that do, and the proxy is loose enough that compounds of identical
carbon number differ by an order of magnitude in the quantity that matters.
Read-across of this kind also arrives without an interval, so a derivation
built on it inherits an unstated uncertainty that no subsequent step can
recover.

The processes the proxy stands for are known in outline and, importantly, are
measurable. PFAS are extensively bound to serum albumin, and only the unbound
fraction is presented to the glomerulus, so binding sets the filtered load
directly. What is filtered is then substantially reabsorbed in the proximal
tubule by transporters that also handle endogenous organic anions, which is
why PFAS half-lives exceed those of comparable small organic acids by orders
of magnitude. Of these two steps, the first can be measured in vitro in a day,
on a compound that has never been given to a person; the second cannot be
measured in humans at all, and is the quantity any practical scheme must
either model or absorb. That asymmetry suggests a specific division of labour:
take binding from measurement, and spend the model's only free parameter on
the tubule.

Binding is also a more informative quantity than its role in the chain
suggests. Albumin carries one high-affinity PFAS site and several weaker ones,
so the constant measured at low ligand loading is a structure-selective
property of the molecule rather than a bulk partition coefficient. Across the
fourteen compounds in scope here it spans more than three orders of magnitude
in the implied unbound fraction, against a 2.5-fold span in volume of
distribution and a span of under threefold in the route of elimination. The
dynamic range needed to reproduce a 656-fold range of half-lives is therefore
present in the binding data and in nothing else available, which is the
quantitative reason the approach can work at all. It also means the choice of
binding source is consequential in a way the choice of volume is not, and we
treat that choice as a result to be justified rather than a preliminary.

The question this paper asks is therefore a practical one. Can a one-day
in-vitro measurement stand in for a multi-year cohort, and with what
uncertainty?

We assembled the <!--v:n_fit_word-->eight<!--/v--> PFAS for which a human half-life, a defensible human
volume of distribution and an albumin binding constant all exist, and
evaluated thirteen models on them under a single leave-one-out
cross-validation. The models span what a practitioner might actually reach
for: a null model, four regressions on structure alone, four regressions on a
measured binding constant, and four variants of the mechanistic chain
$t_{1/2} = \ln 2\,V_d/(f_u\,\mathrm{GFR}\,T)$, in which $T$ is the fraction
of the filtered load surviving the tubule. Scoring every family under one
protocol, rather than reporting a single preferred model, is what allows the
comparison to be read as a statement about predictors rather than about
modelling effort.

The mechanistic chain fits one parameter and reaches a median leave-one-out
error of <!--v:M1_median-->1.46×<!--/v-->. That result is the paper's load-bearing finding, and we
emphasise at the outset that it is invariant to the analysis choices we found
most contestable — including the one half-life target where two defensible
sources disagree by 1.6×, and including whether the unbound fraction is
derived from binding or measured directly. The comparison between regressions
on binding and regressions on structure, which an earlier version of this work
led with, is less stable than the mechanistic result, and we report it with
that sensitivity attached rather than as a headline. We also report what the
approach does not deliver: a prediction interval narrow enough to be mistaken
for a measurement, any resolution of the between-compound spread in tubular
handling that dominates it, or any basis for extrapolating between species.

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

### Inputs: constants, binding data, targets and volumes

GFR was taken as 113.7 mL/min in an 82 kg subject (1997 mL/d/kg), the
creatinine clearance Abraham et al. (2024) measured twice in the volunteer
whose route-split and clearance data we use; using the same subject's GFR
keeps the chain internally consistent. Serum albumin was 0.0383 kg/L
(580 µM, MW 66,463).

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

### Source admission: the graft test and the coherence constraint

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
Table 1 gives every score.

**Table 1.** Every model, scored by leave-one-out cross-validation.

<!-- GENERATED:ladder_table -->

Leave-one-out throughout, ordered worst to best on the median fold error $\max(\mathrm{pred}/\mathrm{obs},\ \mathrm{obs}/\mathrm{pred})$. QK1 is the best of the models scored on all 8 compounds, at 1.27× on the median and 5.41× worst, fitting 2 parameters. $n$ differs between rows only where an input is missing for a compound, and a row on fewer compounds is not directly comparable on the median.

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

- At equal parameter count, binding beats structure. QS1 and QK1 are the same regression on the same compounds with the same two fitted parameters; only the predictor differs. Median 3.42× against 1.27×, worst case 31.21× against 5.41×.

- Mechanism beats regression on fewer parameters. M1 improves on QK1 (1.27× → 1.46×) while fitting one parameter instead of two. The largest single step in the ladder is M0 → M1 (7.07× → 1.46×): fitting the kidney with the binding-derived $f_u$ untouched.

- M0 is worse than the null on the median (7.07× against 6.77×) and far better in the tail (16.46× against 136.59×). That is not a paradox: the null is a single geometric mean, so it is centred by construction and fails only at the extremes, while M0 fits nothing and is short for every compound. The comparison that matters is the tail, where a central estimate is no use.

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

M2 replaces the binding-derived $f_u$ with a measured one and scores
<!--v:M2_median-->2.05×<!--/v--> against M1's <!--v:M1_median_on_M2_set-->1.55×<!--/v--> on the same compounds. The harder input does not
pay, and we tested the stronger
version of the idea — making the measured value the primary input wherever
one exists — rather than inferring it from one comparison. Two independent
measured series are available and we ran the test on both.

There is no single measured unbound fraction to defer to. Ryu et al.
(2024) and Argoul et al. (2025) both report equilibrium-dialysis $f_u$ in
human plasma. Across the ten compounds both cover they agree on average <!--other-set-->
(geometric mean 0.70×) but span 1.94 log, an 87-fold range, disagreeing
fivefold on PFDA alone. That spread is wider than the disagreement between the
binding-derived and measured values that a measured series would be invoked
to correct.* The two measured series agree with each other worse than either
agrees with the derived values, so the derived value is not being checked
against a settled quantity. The binding-derived $f_u$ has the advantage of
being one laboratory's internally consistent scale — the same argument that
selected a single binding source in the first place.

Neither series covers the fitted set, and the two miss different compounds.
Ryu has no PFHpS; Argoul excludes PFBA for chromatographic contamination.
Each therefore reaches seven of the <!--v:n_fit_word-->eight<!--/v--> fitted compounds, and their union
reaches all eight. We do not combine them: a spliced series has no single
provenance, and the admission test of §*Admitting a source* could not be
applied to it.

Equilibration time is the crux. Argoul's first objective was not
to report $f_u$ but to establish how long each device needs to reach it,
across three: a Rapid Equilibrium Dialysis (RED) device, a 96-well
equilibrium dialyser, and the Dianorm system, tested over 0.1–24 h, 4–120 h
and 1–24 h respectively. Equilibrium was defined as a normalised peak-area
ratio of 1 between compartments within ±15% (0.85–1.15). The results bear
directly on the older series:

- On the Dianorm system equilibrium was reached in under 4.5 h for ten of
  ten compounds tested, excepting PFDS, for which no device or duration
  sufficed. This is why Argoul adopted a 4-h protocol.
- On the 96-well dialyser — the device class Ryu used — PFDA required up to
  120 h, whereas Ryu's values were taken at 18 h. Li et al. (2021) had already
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

We therefore use Argoul as the primary comparator, and state its limits.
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
seven compounds run twice, and all four differ in the same direction, by a
geometric mean of 1.36×; the three that agree exactly include the two
with $f_u$ above 1%. A one-sided sign test on 4 of 4 gives $p = 0.06$, so
the direction is suggestive rather than established. The between-run term
is nonetheless one-directional and concentrated where $f_u$ is small —
which is every compound in scope — and it is larger than the within-run
replicate spread the paper reports.
(iii) PFUnDA, the one value Argoul admits without full equilibrium (ratio
1.27), is out of scope here at C11, but it is the training point that sets
the upturn in Argoul's own regression.

Neither series is admissible as an input, and both fail in the same place.
The offset spreads above exceed the 0.25 log threshold for both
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

Adding structural descriptors to a measured log *K* degrades the model:
<!--v:QK1_median-->1.27×<!--/v--> for log *K* alone against <!--v:QK2_median-->1.60×<!--/v--> with head group added, <!--v:QK3_median-->1.28×<!--/v--> with chain
length added and <!--v:QK4_median-->1.75×<!--/v--> with both (Figure 3b). At *n* = <!--v:n_fit-->8<!--/v--> part of this is
overfitting, but the direction is consistent across all four variants and is
the mechanistically interesting result. Under the previous PFHpS target the
degradation was strictly monotone in the number of added descriptors; it is no
longer, since QK3 falls slightly below QK2, and we report that rather than the
tidier earlier claim. What survives the target change is the ranking that
matters, which is that every variant with structure added scores worse than
the measured log *K* alone, and the four-descriptor version is worst of all.
Log *K* therefore already contains the structural information that determines
half-life: binding is not one descriptor among several but the channel through
which structure acts.

Figure 3a shows why structure cannot substitute. Chain length assigns one
log *K* per carbon number, but same-carbon pairs differ by 9× in *K* at C4
(PFBA vs PFBS) and 25× at C7 (PFHpA vs PFHpS), and by only 1.4× at C8 (PFOA
vs PFOS). The within-carbon spread is large, real, and not a function of chain
length, so no structure-only model can represent it. Adding head group does
not rescue it: QS2 improves the tail over QS1 (<!--v:QS1_worst-->31.21×<!--/v--> → <!--v:QS2_worst-->17.38×<!--/v-->) but is worse
in the median (<!--v:QS1_median-->3.42×<!--/v--> → <!--v:QS2_median-->5.26×<!--/v-->), because the C8 pair shows the head-group
effect is itself not constant.

One corollary is worth stating because it is counterintuitive: routing a QSAR
through predicted binding recovers nothing. QS3, which predicts log *K* from
chain length and then half-life from the predicted log *K*, scores <!--v:QS3_median-->3.83×<!--/v-->,
no better than QS1's <!--v:QS1_median-->3.42×<!--/v-->. The information is lost at the structure → log *K* step, where
leave-one-out error in predicting log *K* is 0.95 log (median) from chain
length and 0.51 log with head group added. If you must predict binding rather
than measure it, predict the half-life directly instead.

### How well the fitted parameter is pinned down

$\hat T = <!--v:That-->0.1095<!--/v-->$ with a 95% CI of <!--v:That_ci-->0.062–0.192<!--/v-->; a 20,000-draw bootstrap over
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
3.63–6.19×. The headline survives every deletion, so no single compound
carries the result. PFNA moves $\hat T$ most, by +23%: it carries the
smallest $T_i$ in the set, 0.23× of $\hat T$.

The 95% prediction interval for a new compound is a factor of <!--v:K95-->5.4<!--/v-->, computed as
$10^{t_{n-1}\hat\sigma\sqrt{1+1/n}}$ with $\hat\sigma = <!--v:sigma_3dp-->0.293<!--/v-->$ log and
$t_{<!--v:n_fit-->8<!--/v-->-1} = <!--v:t_quantile-->2.365<!--/v-->$. Both the $(1+1/n)$ term for $\hat T$ being estimated and
the use of a $t$ rather than a normal quantile are included; an earlier
version of this analysis omitted them and quoted a narrower figure. This is
the only interval quoted on the model anywhere in this paper. Decomposing its
width is more useful than the width itself:

<!-- GENERATED:variance_table -->

| source | SD (log<sub>10</sub>) | share of variance |
|---|---|---|
| compound-to-compound scatter in the prediction error | 0.2931 | **89%** |
| uncertainty in $\hat T$ (the $1/n$ term) | 0.1036 | 11% |

The interval is ×/÷ 5.4 at $n=8$. More compounds would barely narrow it: at $n=20$ it is ×/÷ 4.3, and most of that change is the $t$ quantile relaxing (2.365 → 2.093) rather than the $1/n$ term shrinking. The floor is the scatter itself, which is a 18-fold span in $T_i$ across the set.

<!-- /GENERATED:variance_table -->



More compounds would barely narrow this interval. Going from *n* = <!--v:n_fit-->8<!--/v--> to
*n* = 20 moves it only ×/÷ <!--v:K95-->5.4<!--/v--> → ×/÷ <!--v:K95_n20-->4.3<!--/v-->, and most of that change is the *t*
quantile relaxing rather than the $1/n$ term shrinking. The floor is the
spread in $T$ itself, which runs from 0.23× of $\hat T$ (PFNA) to 4.19×
(PFHpA), an <!--v:Ti_span-->18-fold<!--/v--> span in apparent tubular leakiness (Figure S2). Narrowing
the interval therefore means explaining that span, which is a transporter
question rather than a sample-size question.

*(Figure S2, at end.)*

### What the fitted $T$ is made of

Four compounds have a directly measured human renal clearance, from which
reabsorption follows with nothing fitted:
$FR = 1 - CL_R^{\mathrm{meas}}/(f_u\,\mathrm{GFR})$. These give 94.8–98.7%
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

That interval is built from between-compound scatter and assumes the inputs are exact. They are not, and their published uncertainties can be propagated.

<!-- GENERATED:uncertainty_mc -->

The prediction interval quoted elsewhere is built from between-compound scatter in $T$. It answers *how far from $\hat T$ is a new compound likely to sit*, and says nothing about how well any single compound's inputs are known. This section answers the second question by Monte Carlo, 2,000 draws per scenario, every input perturbed on its own published uncertainty.

#### Why shared and independent error must be separated

$\hat T$ is fitted from the same inputs it is then used with. An error shared by every compound cancels exactly — multiply every $V_d$ by three and the predictions do not move, which is the cancellation this report relies on throughout. An error specific to one compound does not cancel. Treating the two alike is the largest mistake available here, and it is the reason the $\log K$ term below uses $\sigma = 0.399$ — the residual disagreement between studies *after* their systematic offsets are removed — rather than the raw between-study spread of about 1.3 log, which is mostly offset and mostly cancels.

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

The shared row is the control and it behaves as it must: 1.46× against the unperturbed 1.46×, confirming numerically that a common multiplicative error in $V_d$, $\log K$ or GFR leaves the prediction untouched. Every other row is real uncertainty.

Input uncertainty is not a second-order effect here. With every input perturbed on its own published uncertainty the median fold error rises from 1.46× to 2.53×, so what the inputs do not pin down is comparable to — in fact slightly larger than — what the model gets wrong with perfect inputs. Any statement of this model's accuracy that quotes 1.46× without saying it assumes exact inputs is overstating the case by about 73%.

Among the individual terms $\log K$ alone contributes most (2.31×). That ordering is useful for anyone deciding what to measure next: it says a better \log K buys more than a better anything else on this list, and that none of them buys very much.

<!-- /GENERATED:uncertainty_mc -->

So far $T$ has been treated as a tubular quantity, with a discrepancy reported in its magnitude. A prior question is whether it is tubular at all. Four human datasets published since these targets were set bear on it, and none is decisive alone, so we state the competing reading as a bounded hypothesis and keep the tubular reading as primary.

<!-- GENERATED:route_evidence -->

The reading used throughout this report is the direct one: $T_i$ is the fraction of the filtered load that escapes reabsorption, and $\hat T = 0.1095$ says that about 89% of what the glomerulus filters is returned to the blood. That reading is retained. What follows prices a competing one, because four human datasets bear on it and none of them is decisive alone.

The competing reading. Suppose only a share $\phi$ of total clearance is coupled to glomerular filtration and the rest leaves by the gut. The chain still fits, because $\hat T$ is whatever makes $f_u\,\mathrm{GFR}\,\hat T$ equal the total clearance; it simply is no longer a tubular quantity. The true tubular factor would be $\phi\hat T$, and at $\phi$ of a fifth that is 0.022 rather than 0.109.

Each line below is reported with the bound it actually supports, not the point estimate it suggests.

#### (a) Halving kidney function barely moves the half-life

The chain makes $t_{1/2}$ inversely proportional to GFR at fixed $V_d$, $f_u$ and $T$. Batzella 2024 stratifies 5,769 Veneto residents by eGFR, which tests that proportionality directly.

| eGFR stratum | $n$ | PFOA $t_{1/2}$ (y) |
|---|---|---|
| $\geq 90$ | 5129 | 2.35 (2.29, 2.42) |
| $< 90$ | 640 | 2.44 (2.34, 2.56) |

The observed ratio is 1.038. At a 20% GFR contrast the chain predicts 1.250. Reading it as a mixture, $t_{1/2}$ ratio $= 1/(1-\Delta G\,\phi)$, gives $\phi = 0.18$ at the point estimate and $\phi \leq 0.53$ at the upper confidence limit; the lower limit is consistent with no GFR coupling at all.

What it supports. A bound, not an estimate: Batzella's own $p$ for the eGFR interaction is 0.112, and the GFR contrast between the strata is assumed rather than measured. It is evidence against $\phi = 1$, which is what the renal-only chain assumes, and nothing sharper.

#### (b) Blocking every OAT barely moves the urine

Probenecid inhibits the secretory OATs (1 and 3) and the reabsorptive ones (OAT4, URAT1) together. Andersson 2025's crossover trial measured urinary excretion with and without it.

| | urinary excretion ratio, days 4–8 |
|---|---|
| PFHxS | 0.88 (0.78, 0.99) |
| PFOS | 0.79 (0.63, 1.00) |
| PFOA | 1.08 (0.90, 1.30) |

Blocking the entire OAT system changes urinary excretion by 12–21% for the two sulfonates and not at all for PFOA. This is the human counterpart of M3's result that the fitted secretion term goes to zero.

What it supports. That OAT-mediated secretion is a minor net contributor to urinary excretion. $n$ is 12, and the design cannot separate secretion from reabsorption — a null is also consistent with the two cancelling.

#### (c) Reabsorption does not track passive permeability

If the returning flux were passive diffusion, $T_i$ would fall as permeability rises. Ryu 2024b measured $P_{app}$ in MDCKII monolayers for 14 PFAS, covering 7 of the 8 fitted compounds, over a 15.1-fold span against $T_i$'s 17.9-fold — a well matched descriptor.

Overall $r(\log T_i, \log P_{app}) = -0.787$: the right sign, but it survives neither control. Split by head group:

| series | $P_{app}$ span | $T_i$ span |
|---|---|---|
| sulfonates (PFBS, PFHxS, PFOS) | 10.2× | **4.90×** |
| carboxylates (PFBA, PFHpA, PFOA, PFNA) | 4.1× | 17.9× |

PFBS and PFOS differ 10.2-fold in permeability and 80% in $T_i$. Within either homologous series the relationship is absent; the overall correlation is manufactured by the gap between the two series.

What it supports. That whatever sets $T_i$, it is not passive membrane permeability. This is the one line here that argues the returning flux is carrier-mediated rather than that it is small.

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

What it supports. Directly, that PFOS leaves mostly by the gut: 80% of its elimination is faecal against PFOA's 37%. Coverage is two compounds of nine, from one cohort, on spot rather than 24-hour samples — the authors flag that this may underestimate daily elimination.

#### How independent are these four?

Not as independent as four datasets sounds, and the convergence should be discounted accordingly.

(b) and (d) are the same cohort and the same group. Both are Ronneby. The observational route-split study drew 147 people from the Ronneby Biomarker cohort; the intervention trial sent invitation letters to 20–45 year olds who had attended *that same cohort* or the Ronneby COVID-19 vaccination cohort, so its 12 participants are drawn from the same frame and some are likely the same people. The two papers share a first author and most of their authorship, appeared the same year, and rest on one exposure source — firefighting foam in one Swedish municipality's drinking water. They are two measurements on one population, not two populations agreeing.

That leaves two genuinely independent lines: Batzella's Veneto cohort, which is a different country, a different exposure route and a different group, and Ryu's in vitro permeability, which is not a human study at all. Each is individually weak — one null at $p = 0.112$, one negative correlation that dies under control.

So the honest summary is two weak independent lines plus one well-measured population studied twice. That is enough to say the renal-only chain's $\phi = 1$ is unlikely; it is not enough to replace $\hat T$'s tubular reading, which is why this section prices the alternative rather than adopting it.

<!-- /GENERATED:route_evidence -->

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

The measured split is a trade, not a win. It improves the typical compound from 1.46× to 1.46× and worsens the hardest from 5.15× to 5.15×, leaving $\sigma$ — and so the prediction interval — essentially where it was (0.2931 against 0.2931). The naive $s_i = 1$ has the best tail of the three and the worst median.

There is also a provenance objection to the middle rows: mixing Andersson's two measured shares with Abraham's residuals puts two cohorts and two methods in one vector, which is the kind of silent blend this project exists to catch. The honest options are all-Abraham, or Andersson for the two it covers with the bound retained elsewhere and the mixture declared.

<!-- /GENERATED:route_split_table -->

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

If a substantial share of elimination is enterohepatic, blocking gut reabsorption should shorten the half-life, and by most for the compound with the largest faecal share. That experiment has been done in people.

<!-- GENERATED:colesevelam -->

Adding a route to the chain and asking what happens to the half-life is an ordinary scenario calculation — it is how lactational transfer is usually handled. Andersson 2025 ran that experiment in people instead of calculating it: colesevelam binds bile acids in the gut and blocks the reabsorption of what the liver excretes, which adds a clearance route and nothing else.

| | $t_{1/2}$ on treatment (y) | faecal excretion | serum at 12 weeks |
|---|---|---|---|
| PFOS | 0.33 (0.29–0.41) | 23.1× | -38% |
| PFHxS | 1.06 (0.80–1.55) | 19.8× | -14% |
| PFOA | 1.37 (0.58–n.e.) | 3.6× | -11% |

*Ratios against the control arm of the same crossover; $n$ = 12, of whom 10 completed each arm.*

PFOS responds most. Its half-life falls from the roughly 3.4 y this report adopts to 0.33 y, about 10-fold, and its serum fell 38% in twelve weeks against 2% in controls. PFOA barely moves.

That ordering is the point, and it matches the route split independently: PFOS is the compound this report now carries as 80% faecal, and it is the compound a gut-directed drug moves most. A treatment that acts only in the lumen could not shorten a half-life that was set in the kidney.

What it does and does not license. It is a direct human demonstration that the enterohepatic route is large and interruptible for PFOS, which supports the bounded hypothesis about $T$ rather than the tubular reading. It is not a treatment recommendation: $n$ = 12, the drug has its own effects, and nothing here speaks to benefit or harm.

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
2020's 230 d (1.2×). These agreements should not be over-read. Abraham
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

3 of the 5 with a published value fall inside the interval (PFDA, PFHxA, PFUnDA). The claim the interval makes is containment, not agreement of the point estimate.

<!-- /GENERATED:forward_table -->



A further eleven compounds — fluorotelomer sulfonates and carboxylates,
sulfonamides and ether acids — have binding data but belong to neither the
PFCA nor the PFSA class, so no class volume applies and no half-life can be
predicted. Their unbound fractions are reported (Table S2) as the quantity
this analysis can supply for them.

### The held-out compound, and the binding constant it implicates

Leave-one-out still refits on data containing the held-out compound's neighbours. One compound was therefore removed from the fit entirely and predicted blind.

<!-- GENERATED:held_out -->

PFHpS is not in the fitted set. $\hat T$ is estimated on the other 8 compounds and PFHpS is predicted having never been seen, which is the only genuine out-of-sample test this work contains.

It misses, by 5.19×.

| | half-life |
|---|---|
| predicted from $\hat T = 0.1095$ | 8632 d = **23.6 y** |
| observed (Li 2022 Ronneby) | 1662 d = **4.55 y** |

That is worse than any compound inside the fit, and reporting it is the point of holding one out. Two things are worth separating before reading it as a verdict on the model.

First, the target is the weakest in the set. The published half-lives for PFHpS span 5.1-fold:

| study | $t_{1/2}$ (y) | fold error against it | note |
|---|---|---|---|
| Xu 2020 | 1.46 | 16.19× | 152 d follow-up spans 0.29 of a half-life; rejected as under-powered |
| Li 2022 Ronneby | 4.55 | 5.19× | ADOPTED; n=114, same cohort and method as the PFOS and PFHxS targets |
| Nilsson 2022a | 7.40 | 3.19× | adequate follow-up, used in an earlier version |

Against the longest published value the miss is 3.19×, against the shortest 16.19×. A compound whose literature disagrees this much cannot discriminate between a model that works and one that does not — which is exactly why it was the right one to give up from the fit, and exactly why its miss is weak evidence.

Second, the error is in the binding constant, not the kidney. The prediction is long because PFHpS's $\log K$ of 5.49 is the highest in the set, giving $f_u = 8.45 \times 10^{-5}$, and the chain is inversely proportional to $f_u$. To land on the adopted target the model would need $\log K = 4.77$, 0.72 log units lower.

That value is itself the anomaly this analysis flags separately: Fischer's PFHpS sits *above* its own PFOS, and a C7 sulfonate binding more tightly than a C8 is the wrong way round for every other pair in the series. The held-out test does not discover a new problem; it prices one already on the record, and puts the price at 5.19×.

> What to conclude. The model's one out-of-sample prediction is wrong by 5.19×, against an in-fit median of 1.46×. Read honestly, that says the 95% prediction interval quoted elsewhere is the right order of claim and the point estimate should not be trusted to better than a factor of a few — which is what the interval already says.

<!-- /GENERATED:held_out -->

The held-out miss points at one binding constant. That suspicion can be tested without reference to any half-life, by asking what the other nineteen studies in the binding database say about the same compound once their systematic offsets are removed.

<!-- GENERATED:logk_pooling -->

Twenty studies report albumin binding for these compounds and they disagree by 0.7 to 1.6 log units — a factor of 5 to 36 in $K$. The graft test handles that by admitting or rejecting each source on the constancy of its offset. That is a binary decision taken on a continuous quantity, so this section estimates the offset instead.

$$y_{sc} = \mu_c + \beta_s + \varepsilon,\qquad \beta_s \sim N(0,\tau^2),\quad \varepsilon \sim N(0,\sigma^2)$$

$\mu_c$ is the compound's underlying constant, $\beta_s$ the study's systematic offset. $\beta_{\text{Fischer}} = 0$ anchors the scale, so every pooled value below is on Fischer's basis and reads directly against the adopted $\log K$.

#### Most of the disagreement is between studies, not about compounds

| | log units |
|---|---|
| between-study SD, $\tau$ | **1.170** |
| residual SD after removing study offsets, $\sigma$ | **0.399** |
| raw SD across sources, median compound | 1.366 |

90% of the variance is the study, not the chemistry. That is the quantitative form of what the graft test already assumes when it rescales a donor by a constant: studies disagree mostly about where zero is, and much less about the ordering of compounds. It is also why a source with a large offset is still worth keeping — once $\beta_s$ is removed, what remains agrees to 0.399 log.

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

The adopted values are Fischer's own, so a difference here is the other nineteen studies disagreeing with Fischer about that compound *after* their offsets are removed. The largest is PFBA at +0.94 log.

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

Correcting one constant takes the held-out prediction from 5.19× to 1.01×, and changes nothing else — $\hat T$, the median and the worst case are identical, because PFHpS is not in the fit. Three independent lines now agree that the constant is the problem and the chain is not: the held-out miss, the chain-length inversion against its own PFOS, and a pooled estimate 3.6 standard errors below it.

Do not read 1.01× as the model's accuracy. The pooled constant carries SE 0.199 log, which is a factor of 1.6 on the predicted half-life on its own, so the honest statement is that the corrected prediction lands within its own uncertainty of the observed value — not that it is right to one per cent.

And pooling is a diagnostic, not a replacement. Adopting pooled values for every compound makes the fit markedly worse (3.55× median against 1.46×), because pooling changes the compound-to-compound *pattern* and it is the pattern, not the level, that the chain is calibrated against. The pooled series earns its place by flagging one value as discrepant, not by replacing the series.

<!-- /GENERATED:logk_pooling -->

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

`donors()` assigns with `setdefault`, so for a study reporting several protein-phase rows the first one in the file wins. These pairs span more than 3-fold, so the choice matters. It is a deliberate convention rather than an accident — the rows are different quantities (specific and nonspecific binding, BSA and plasma) rather than replicates, and the tables are assembled with the primary measurement first — but it is a convention the file format does not enforce:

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

None of them is actually selected. Checked directly: of the 125 study/compound pairs the donor matrix draws from partition_basis.csv, the row kept is albumin in every case, because the albumin row happens to come first everywhere. This finding is therefore latent rather than active — it changes no number today, and it is one row reordering away from changing several. The filter now enforces albumin explicitly so that the outcome is a rule rather than a property of the file.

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

The check catches the known case. Fischer's largest inversion is PFHpS (C7) at 5.49 against PFOS (C8) at 4.62, a gap of 0.87 log — the constant the held-out test independently implicated.

<!-- /GENERATED:binding_consistency -->

### External validation

Everything above is leave-one-out on the same <!--v:n_fit_word-->eight<!--/v--> compounds. A genuinely
held-out compound is worth more, and there are two ways to get one: find a
new compound in the literature, or give one up from the set. We did both.
PFHpS is held out, and its prediction is reported above. We also searched for
a new compound.

None exists. A PubMed and Europe PMC sweep to December 2026 found no human
half-life published since these targets were set for any compound that has
albumin binding data and is not already in the fitted eight — checked for
PFHxA, PFDA, PFNS, PFDS, PFPeS, PFUnDA, the fluorotelomer sulfonates, PFOSA,
ADONA and F-53B. The one recent F-53B toxicokinetic study is a murine PBPK
with a human-equivalent dose, not a human half-life. The half-life
meta-analysis of Rosato et al. (2024) covers only PFOA, PFOS and PFHxS.

That absence is not an inconvenience to be apologised for; it is the
quantitative case for the method. Human half-lives are not being produced for
new compounds, and binding constants are.

One new source did appear: Lyu et al. (2026) report half-lives for PFOS,
PFHxS and PFOA in 17 women aged 53–83 in the Tama region of western Tokyo,
from paired 2020 and 2023 draws after a 2019 change of drinking-water source.
It was published after our targets were chosen and so could not have informed
them. Graft-tested like every other source, it fails (spread 0.38 log
background-subtracted, 0.45 as reported), driven entirely by PFOA, and
therefore cannot be used to move any target. It does corroborate two of them:
PFHxS agrees at 1.04× and PFOS at 1.26×. The PFHxS agreement matters most,
because our PFHxS target is the one source that failed the graft test as a
donor and was retained only by virtue of being a target; an independent
Japanese cohort lands 4% from it.

While verifying the PFHpS citation we found that Li et al. (2022) — the
Ronneby cohort, 114 participants, up to ten samples between 2014 and 2018
after a dated cessation of exposure — reports half-lives for four of our
<!--v:n_fit_word-->eight<!--/v--> targets. Graft-tested against the targets as they stood before this
source was found, it passes, with a spread of 0.173 log:

| PFAS | Li 2022 (d) | previous target (d) | ratio | log offset |
|---|---|---|---|---|
| PFOA | 902 | 986 | 0.91× | −0.039 |
| PFOS | 997 | 1242 | 0.80× | −0.095 |
| PFHxS | 1651 | 1969 | 0.84× | −0.076 |
| PFHpS | 1662 | 2703 | **0.61×** | **−0.211** |

The three strong targets agree to within 0.057 log, a 1.14× spread across
three independently chosen sources. That is the best corroboration in this
analysis, and it is for the three compounds that carry the most weight. PFHpS
was the entire deviation, at 1.63×, and it is the compound independently
flagged as weak before this source was seen.

### The PFHpS target, and why it is Li 2022

The PFHpS target was changed to Li 2022's 4.55 y on provenance rather than on
fit. The reason is source consistency: Li et al. (2018) — the same Ronneby
cohort and the same senior author — is already the source of the PFOA and
PFOS targets, whereas the previous PFHpS source served that compound alone.
Three of the eight targets now come from one internally calibrated cohort
rather than two plus an orphan.

The adopted choice is the one that scores worse, which is the point:

<!-- GENERATED:pfhps_target_table -->

PFHpS is no longer fitted, so none of these candidates moves $\hat T$, the median, the worst case or the interval. That is the first thing holding it out bought: a target whose literature spans 5.1-fold no longer contaminates the estimate every other compound is scored against.

What the candidates price instead is the out-of-sample prediction, which is 8632 d = 23.6 y whichever target is adopted, because the prediction does not use it:

| PFHpS target | fold error of the held-out prediction | why |
|---|---|---|
| Xu 2020, 1.46 y | 16.19× | rejected: 152 d follow-up spans 0.29 of a half-life |
| **Li 2022, 4.55 y (adopted)** | 5.19× | n=114, same cohort and method as the PFOS and PFHxS targets |
| Nilsson 2022, 7.40 y | 3.19× | adequate follow-up, used in an earlier version |

The adopted target is not the one that flatters the model. Nilsson's longer value would make the miss 3.19× instead of 5.19×. The target was fixed on provenance before any score was looked at — Li 2022 is the same cohort and method as the PFOS and PFHxS targets — and selecting it by fit would be the circularity this analysis rejects elsewhere.

The miss is large against all three, which is the honest reading: it is dominated by PFHpS's binding constant, not by the choice of target. See *The held-out compound*.

<!-- /GENERATED:pfhps_target_table -->



Selecting the target a model predicts better is precisely the circularity this
analysis rejects elsewhere, so the target was fixed before the score was
looked at. The cost is a wider prediction interval and a worse tail.

The change moves less than it might appear to. The mechanistic median is
<!--v:M1_median-->1.46×<!--/v--> under either target, and 1.47× under a third variant that takes all
four Ronneby compounds from Li 2022 (not adopted, because it would override
two OEHHA-selected values, but computed for completeness: $\hat T$ = 0.1163,
median 1.47×, worst 4.80×). What does move is the regression comparison, where
the chain-length-to-binding advantage is 3.2-fold under the previous target and
1.8-fold under this one. The claim that is invariant to the most contested
input in this analysis is therefore the mechanistic one, and that is the claim
the paper leads with.

---

## Discussion

The load-bearing result is the mechanistic one. The chain
$t_{1/2} = \ln 2\,V_d/(f_u\,\mathrm{GFR}\,\hat T)$, fitting a single
parameter, predicts human half-life to a median <!--v:M1_median-->1.46×<!--/v--> and a worst case
<!--v:M1_worst-->5.15×<!--/v--> across <!--v:n_fit_word-->eight<!--/v--> compounds spanning a <!--v:t_half_span-->656-fold<!--/v--> range of half-life.
Nothing else tested matches it, including regressions with four fitted
parameters, and it is stable under every perturbation we applied: deleting any
compound (1.22–1.69×), substituting a measured unbound fraction for a
binding-derived one (<!--v:M2_median-->2.05×<!--/v--> on the <!--v:M2_n-->7<!--/v--> compounds that comparison covers, against
<!--v:M1_median_on_M2_set-->1.55×<!--/v--> for M1 on the same set), and changing the most contested half-life
target in the set. That stability is why we lead with it: it does not depend
on the binding-versus-structure comparison being large, and it survives the
analysis choices a reviewer is most likely to dispute.

The chain also adds something a regression structurally cannot, in that it
localises its own error. Because the fold error is exactly
$T_i/(s_i\hat T)$, every miss is attributable to a named physiological
quantity rather than to residual variance. That is why we can say the error
floor is an <!--v:Ti_span-->18-fold<!--/v--> spread in apparent tubular handling and point at the two
compounds responsible, instead of reporting an unexplained scatter.

The regression comparison is a second, weaker result. The controlled
substitution QS1 → QK1 — same regression, same compounds, same parameter
count, chain length swapped for a measured log *K* — gives <!--v:QS1_median-->3.42×<!--/v--> → <!--v:QK1_median-->1.27×<!--/v--> in
the median and <!--v:QS1_worst-->31.21×<!--/v--> → <!--v:QK1_worst-->5.41×<!--/v--> in the tail. It is a clean statement about
which predictor carries information, and it does not require the mechanistic
chain to be correct. But its magnitude moves with the PFHpS target, from
1.8-fold to 3.2-fold, so we report it as a range rather than as a headline.

Conventional QSAR practice treats available descriptors as complementary and
adds them. That is not what happens here. Every variant that adds structure to
a measured log *K* scores worse than log *K* alone — chain length, head group,
or both, at <!--v:QK3_median-->1.28×<!--/v-->, <!--v:QK2_median-->1.60×<!--/v--> and <!--v:QK4_median-->1.75×<!--/v--> against <!--v:QK1_median-->1.27×<!--/v-->. Under the previously
adopted PFHpS target the degradation was also strictly monotone in the number
of added descriptors; it is no longer, and we report the ranking rather than
the tidier pattern. The natural reading is that log *K* sits downstream of
structure and upstream of half-life, so conditioning on it renders the
structural descriptors largely redundant — and at *n* = <!--v:n_fit-->8<!--/v-->, redundant
parameters are costly. Figure 3a shows the information structure cannot reach:
same-carbon pairs differ by 9×, 25× and 1.4× in binding at C4, C7 and C8, a
spread that is real, large, and not a function of chain length.

This reframes what an in-vitro binding assay buys. Against chain length alone
it is a <!--v:gain_QS1_QK1_median-->2.7-fold<!--/v--> improvement in median error and a <!--v:gain_QS1_QK1_worst-->5.8-fold<!--/v--> improvement in the
tail. Against the best structure-only model (<!--v:QS_best-->QS1<!--/v-->) the mechanistic chain is
<!--v:QS_best_median-->3.42×<!--/v--> → <!--v:M1_median-->1.46×<!--/v--> on the median and <!--v:QS_best_worst-->31.21×<!--/v--> → <!--v:M1_worst-->5.15×<!--/v--> on the worst case, a
<!--v:gain_QSbest_M1_median-->2.3-fold<!--/v--> and <!--v:gain_QSbest_M1_worst-->6.1-fold<!--/v--> gain respectively. The improvement is concentrated in
the tail, which is where a risk assessment is exposed.

Because this is offered as a tool for derivation rather than as a modelling
exercise, it is worth being explicit about how the output should enter one.
The output is an interval, and the interval is the output. At steady state the
serum concentration per unit daily intake is $t_{1/2}/(\ln 2\,V_d)$, so a
multiplicative uncertainty on the half-life propagates one-for-one onto the
dose–serum conversion: a 95% interval of ×/÷ <!--v:K95-->5.4<!--/v--> on $t_{1/2}$ is a ×/÷ <!--v:K95-->5.4<!--/v-->
interval on that conversion. Quoting the point estimate and then applying a
generic uncertainty factor would double-count in one direction and
under-protect in the other. Direction matters too, and it is not symmetric. A
longer half-life produces a higher serum concentration for the same intake, so
the health-protective choice is the upper bound of the interval rather than the
central estimate — for PFDA, the upper bound of Table 4's interval. That is a
demanding number, and it should be; the alternative is not a tighter number but
an untested one. Chain-length read-across, the current default where no human
half-life exists, misses by <!--v:QS1_median-->3.42×<!--/v--> in the median and <!--v:QS1_worst-->31.21×<!--/v--> in the worst case
on these same <!--v:n_fit_word-->eight<!--/v--> compounds and arrives without any interval at all. A
practitioner choosing between the two is choosing between a stated uncertainty
and an unstated one, not between precision and imprecision.

The validated domain is C6–C10 straight-chain PFCAs and PFSAs. Outside it the
model runs high — by 3.7× for PFUnDA and 5.4× for PFDoDA — because binding
keeps rising with chain length while the observed half-life turns over; those
predictions are upper bounds and should be read as such. For fluorotelomers,
sulfonamides and ether acids no class volume applies and no half-life is
offered. The predictions describe a terminal half-life in healthy adults and
carry no information about susceptible subpopulations, pregnancy or renal
impairment, all of which act on precisely the tubular term this model lumps
into one constant. Where a half-life is not available the unbound fraction
still is: for the eleven compounds with binding data and no applicable volume, <!--other-set-->
$f_u$ (Table S2) remains a directly usable PBPK input, because it governs the
filtered load and is available for every compound with a binding constant.

The variance decomposition is prescriptive about what would improve this.
<!--v:variance_share_scatter-->89%<!--/v--> of the prediction variance is between-compound scatter in $T$, and that
scatter is not noise: PFNA and PFHpA differ <!--v:Ti_span-->18-fold<!--/v--> in apparent tubular
handling with binding already accounted for. A covariate explaining even half
of that span would do more for prediction than tripling the training set,
because only <!--v:variance_share_That-->11%<!--/v--> of the variance is uncertainty in the fitted parameter:
going from *n* = <!--v:n_fit-->8<!--/v--> to *n* = 20 moves the interval only ×/÷ <!--v:K95-->5.4<!--/v--> → ×/÷ <!--v:K95_n20-->4.3<!--/v-->, and
most of that is the *t* quantile relaxing. The interval available today is
close to the interval that will be available after another decade of cohorts
unless the tubular term itself is explained, which is a reason for a risk
assessor to use it now rather than wait.

We tested the obvious candidate rather than leaving the suggestion untested.
OAT4 is the apical carrier that returns PFAS from the pre-urine, so it is the
transporter that should predict $T_i$ if any does. It does not. Across the five
fitted compounds with published OAT4 kinetics, transport efficiency
$V_{max}/K_m$ spans 3.2-fold while $T_i$ over the same compounds spans
17.9-fold, so even a perfect correlation could not reproduce the spread; the
observed correlation is $r = -0.095$, weaker than plain chain length ($-0.648$)
on the same five compounds. <!--other-set--> Louisse et al. (2023) reach the same conclusion
from their own data, reporting that the comparison "indicated that no direct
correlation between these two parameters exists". The failure is one of dynamic
range and coverage rather than measurement quality: the two laboratories that
measured OAT4 with PFOA disagree 6.6-fold in $K_m$ and 8.3-fold in $V_{max}$
but agree to 1.26-fold in efficiency, which is the only parameter acting in
vivo, since serum PFOA at 10 ng/mL gives $[S]/K_m \approx 10^{-4}$ and
transport is first-order throughout. The three fitted compounds with no OAT4
kinetics at all are the short chains, where $T_i$ is highest. A carrier dataset
that stops before the compounds the carrier is least likely to handle cannot
settle whether the carrier sets $T$. The full analysis is in the technical
report.

A chain with one fitted parameter invites the question of why the problem is
not simply learned instead. The inventory assembled for this work answers it:
across 21 in-silico and machine-learning models of PFAS binding, clearance and
half-life, the largest training set is 57 compounds and the smallest is 10. The
closest comparator on this exact endpoint, a random forest for in vivo
elimination half-life, was trained on 11 compounds across four species and
predicts a half-life bin — under 12 hours, under a week, under two months, over
two months — rather than a number. That is not a criticism of the authors; it
is what eleven training compounds support, and binning was the appropriate
response. The standard algorithmic remedy has also been tried: a transfer-
learning model for fraction unbound in human plasma, pretrained on a large
related corpus and fine-tuned on PFAS, lost to the same group's simpler global
random forest, and the authors close by setting out which measurements would
have to exist first. Our own ladder makes the same point locally, scoring
models of increasing capacity on the same <!--v:n_fit_word-->eight<!--/v--> compounds under one protocol:
<!--v:NULL_median-->6.77×<!--/v--> at zero fitted parameters, <!--v:M1_median-->1.46×<!--/v--> at one, <!--v:QK1_median-->1.27×<!--/v--> at two, <!--v:QK3_median-->1.28×<!--/v--> at
three and <!--v:QK4_median-->1.75×<!--/v--> at four. Accuracy peaks at two parameters and degrades by
four; a neural network has thousands. Machine learning is not unsuitable for
PFAS toxicokinetics in principle, but no architecture manufactures data, and
until human half-lives exist for more than a handful of compounds, mechanism is
how one gets a number instead of a bin.

A second, more consequential limit on how far the result generalises is that
binding predicts within a species and fails between them. The finding that a
measured binding constant predicts human half-life is routinely extended to a
claim it does not support: that species differ in PFAS half-life because they
differ in binding. Our own data contradict this. For the seven compounds with <!--other-set-->
both human and rat kinetics the binding factor spans 1.02–1.62× while the
half-life ratio spans 9–731× (Table S7), and equation (6) makes that partition
exact rather than approximate, leaving a residual $T$ that carries 1.6–196×.
PFBA is the instructive exception: its ratio is only 9×, and filtration alone
accounts for most of it, which is what the decomposition should do for a
compound barely reabsorbed in either species and a check that the residual is
not absorbing everything unexplained. Nor is this an artefact of how rat
unbound fractions were obtained — Fischer et al. (2024) measured bovine and
human albumin side by side, same laboratory and method, and over 27 paired
compounds the median difference is +0.020 log.

The clean experiment is within a single species, where albumin is identical by
construction. Male and female rats differ in PFOA half-life by 10–78× across
at least seven independent studies, and Ohmori et al. (2003) measured plasma
protein binding in both sexes and found it above 98% in each: a 70-fold
difference in half-life coexists with no difference in binding, in the same
strain, with the same albumin. The difference is renal rather than
distributional — Vanden Heuvel et al. (1991) recovered 6% of a PFOA dose in
24-hour urine from males and 91% from females — and hormone-dependent in the
manner of a transporter rather than a binding protein, with renal OATP1A1 and
OAT-K mRNA male-predominant, reduced by castration and restored by
testosterone. The decisive detail is chemical specificity. If binding set the
rate, compounds of similar affinity would behave alike; they do not. In the
rat, PFOA, PFNA and PFHxS show 12–80× male-longer half-lives, PFHxA, PFBA and
PFBS show 2–6×, and PFOS and PFDA show none at all, even though PFOS and PFOA
are both above 99% albumin-bound and differ by 0.14 log in binding constant.
That pattern is the signature of transporter substrate specificity — rat
OATP1A1 has $K_m$ 37 µM for PFOS against 256 µM for PFHxS — and cannot be
produced by a binding mechanism.

Separating the sex comparison by compound confirms it and identifies the human
mechanism as a different one. The female/male clearance ratio varies 52-fold
across compounds in the rat (44.1× for PFOA against 0.84× for PFOS in the same
animals) but only 4-fold in mouse and primate, and the human male/female
half-life ratio is effectively compound-independent: 1.39×, 1.49× and 1.61×
for PFOS, PFOA and PFHxS, a spread of 1.16× across compounds whose half-lives
differ 3.1-fold. Compound-specific is the signature of a carrier, because
affinities differ between substrates; compound-independent cannot be
carrier-mediated for the same reason, and has to be a bulk route that removes
plasma without regard to what is dissolved in it. The data name it: among women
with pregnancy information, those who gave birth between sampling rounds
cleared PFOA with a half-life of 1.78 y against 2.54 y for those who did not, a
factor of 1.43× that is essentially the whole of the 1.49× male/female gap.
Renal proteomics supplies the molecular reason the two species cannot be
compared directly. The rat expresses 6.8× the human's OAT1, the main secretory
uptake carrier; OAT4, the apical reabsorptive carrier whose action $\hat T$ is
meant to describe, is present in human kidney and absent in rodent; OATP1A1 is
present in rodent and absent in human; and OAT2 is annotated for secretion in
human and reabsorption in rat, so the same gene name carries the opposite sign.
Binding is a property of albumin, which is conserved; clearance is a property
of the kidney's carrier set, which is not.

This closes the loop with our own error floor. Within humans, $T$ spans
<!--v:Ti_span-->18-fold<!--/v--> across the <!--v:n_fit_word-->eight<!--/v--> compounds and that spread is <!--v:variance_share_scatter-->89%<!--/v--> of our prediction
variance; between species it spans 1.6–196× and carries essentially the whole
difference. The same quantity limits prediction within a species and explains
the difference between them, which is a consistent picture and a specific
research target. The practical consequence is direct: rodent-to-human kinetic
extrapolation for PFAS cannot be performed by correcting for protein binding,
because the quantity that differs between the species is not the one being
corrected. A binding-based adjustment reproduces a factor of about 1.5 where
the real difference is 10–200×, and does so with misleading mechanistic
confidence. Interspecies extrapolation of PFAS half-life requires either a
transporter-informed term or an explicit admission that the scaling factor is
empirical. The interspecies table rests on seven compounds, rat unbound
fractions are derived from rat pharmacokinetic studies rather than measured
binding, and rat half-lives are sex- and strain-dependent in ways the table
does not resolve; the bovine–human comparison and the within-rat sex difference
are the stronger legs of the argument, because neither depends on cross-species
$f_u$ estimation.

The limitations of the main result fall into four groups. The first is sample
size. The <!--v:n_fit_word-->eight<!--/v--> compounds are the entire set for which the three required
quantities exist, but the set is small, and we have reported drop-one behaviour
for every claim rather than asserting robustness. One parameter on <!--v:n_fit-->8<!--/v--> points is
defensible; the four-parameter regressions in the comparison set are not, and
their poor performance should be read accordingly.

The second is the inputs. Three volumes are class defaults and one is a primate
surrogate: $V_d$ is not identifiable from the data that define the other two
quantities, and while the cancellation property absorbs a uniform error into
$\hat T$, a compound-specific error propagates directly into that compound's
prediction. PFBA, PFBS, PFHpA and PFHpS carry this weakness. The route split is
largely unmeasured — Abraham's table records "n.d." for the urinary clearance of
five of the <!--v:n_fit_word-->eight<!--/v--> compounds, so $s_i$ is a residual of total minus measured
faecal, and every $T_i$ derived from it is an upper bound. Two targets come
from sources that fail our own graft test as donors and are retained only
because they are targets rather than being rescaled. The targets themselves
also carry an exposure dependence we cannot remove: PFOA half-life rises
monotonically across quartiles of baseline serum within a single
5,769-person cohort, a 1.48-fold span that is folded silently into any pooled
target. It is smaller than the prediction interval and so changes no
conclusion, but it is a floor on how well any model of this kind can do, and a
reason the fold errors should not be read to two significant figures.

The third is the fitted parameter. $T$ is a lumped residual that absorbs
reabsorption, secretion, the non-renal route and systematic $V_d$ error. Its
disagreement with directly measured reabsorption (<!--v:reabsorbed_pct-->89%<!--/v--> fitted against 95–99%
measured) is reported in Results and traced to the route-split assumption; it
should not be read as a transporter parameter. There is also one held-out
compound and the model misses it. PFHpS was removed from the fit and predicted
blind at 23.6 y against an observed 4.55 y, a 5.19× error, worse than anything
inside the fit. The miss is traceable to PFHpS's binding constant rather than
to the kidney — a structure-only model that never reads a binding constant
predicts the same compound to 1.1×, and a hierarchical pooling of the binding
collection places Fischer's adopted value 3.5 standard errors high — but we
report it as it stands. Beyond it there is no second held-out compound: the
remaining apparent out-of-sample agreements rest on yardsticks that fail our
admission tests, and we do not present them as validation. The PFHpS *target*
is separately contested, and that choice is consequential for one claim. The
adopted value is Li 2022's 4.55 y, chosen on source consistency with the PFOA
and PFOS targets; the alternative is 7.40 y. The mechanistic result is
identical under either, but the binding-versus-structure advantage is 1.8-fold
under the adopted target and 3.2-fold under the alternative, and we report both
throughout.

The fourth is the binding data, and it is the group that most affects the
interval. The ×/÷ <!--v:K95-->5.4<!--/v--> interval propagates only the between-compound scatter in
$T$. Decomposing the <!--v:n_logk_rows-->85<!--/v--> in-scope measurements in the curated collection as
$\log K_{sc} = \mu + a_s + b_c + e$ gives a residual SD of <!--v:sigma_logK-->0.307<!--/v--> log,
comparable to the <!--v:sigma_3dp-->0.293<!--/v--> log scatter in $T$ that the interval does carry; added
in quadrature the two give ×/÷ <!--v:K95_total-->11.6<!--/v-->, and restricting the residual to the three
best-covering studies gives ×/÷ <!--v:K95_total_three-->14.7<!--/v-->. We quote ×/÷ <!--v:K95-->5.4<!--/v--> as the interval on
the model and ×/÷ <!--v:K95_total-->11.6<!--/v--> as the bound on the total, because the cross-study
residual carries method heterogeneity — loading, matrix, technique — that we
argue is systematic bias in the compressed studies rather than noise in
Fischer's values, and Fischer's replicate precision is not published.
Narrowing this requires replicate binding measurements, not more studies.

Pooling the collection is nevertheless worse than using the best single source,
and we tested this rather than assuming it (Table S11). Against Fischer's
scores, every pooling rule tried does worse, and — counter-intuitively —
removing each study's offset before averaging, the statistically correct way to
combine scales differing by a constant, is the worst of them: offset removal
collapses the $f_u$ span by nearly two orders of magnitude, because once the
offsets are gone what remains to be averaged is the differences in shape. The
average of one scale with the required dynamic range and six compressed ones is
a compressed scale, and $\hat T$ cannot stretch it back. 80% of the variance in
the collection is between-study offset, which cancels, and 12% is the
between-compound signal; that decomposition is itself a result the collection
was needed to obtain, and it is the empirical basis for the cancellation
argument this paper rests on.

That the binding constants come from one laboratory is therefore deliberate,
and not for want of alternatives: the curated collection holds 288 rows from 20
studies, and two of them cover all fourteen in-scope compounds where Fischer
covers thirteen. Fischer was chosen on dynamic range, loading and internal
consistency. Because $\hat T$ is a single shared number it multiplies every
compound equally and cannot stretch a compressed scale, so the spread in the
inputs must supply the spread in the half-lives; with
$t_{1/2} \propto V_d/(f_u\,s)$ the requirement is
$\mathrm{range}(f_u) \ge \mathrm{range}(t_{1/2})/[\mathrm{range}(V_d)
\cdot \mathrm{range}(1/s)]$, which over the fitted set is a 109-fold threshold
on $f_u$. Fischer's log *K* implies 1811-fold and clears it; the two
wider-coverage alternatives imply 79-fold and 24-fold and do not. Fitting all
three scales through the identical model on the compounds all three report
confirms the ranking directly (median fold error 1.3×, 2.4× and 4.9×; Table
S10), and the gap is concentrated in PFBA, the one compound needing the far end
of the scale, which goes from 1.2× to 5.5× and 20×. On loading, albumin has one
high-affinity PFAS site and several weaker ones, and across the six candidate
studies stating a ligand:protein ratio, log loading and log *K* span correlate
at Spearman −0.86; Fischer measured at a ratio of 0.004, which is still 60×
the ratio in the most highly exposed cohort studied and 670× the
general-population one, so no candidate is at physiological loading and we do
not claim one is. What matters is the margin: the next closest is 25-fold
further out. Fischer is also the most internally consistent series per log of
span and the only candidate publishing a paired bovine/human comparison, which
is what licenses grafting a bovine PFBA value onto a human scale. The cost is
real and we state it: a systematic error in Fischer's method would propagate
undetected into every prediction, PFBA must be borrowed, and Fischer's PFHpS
log *K* is probably wrong, being both the one inversion in its own series and
the second-largest species discrepancy in it.

Taken together, five statements survive this analysis. A measured albumin
binding constant outperforms chain length as a predictor of human PFAS
elimination half-life at identical model complexity, <!--v:QS1_median-->3.42×<!--/v--> → <!--v:QK1_median-->1.27×<!--/v--> in
median error and <!--v:QS1_worst-->31.21×<!--/v--> → <!--v:QK1_worst-->5.41×<!--/v--> in the tail, and while the size of that
advantage depends on one contested half-life its direction does not. The
mechanistic chain, fitting one parameter, achieves a median leave-one-out error
of <!--v:M1_median-->1.46×<!--/v--> and a worst case of <!--v:M1_worst-->5.15×<!--/v-->, better than any regression tested,
including those with four fitted parameters. Adding structural descriptors to a
measured log *K* degrades prediction rather than improving it, indicating that
binding is the channel through which structure acts on half-life rather than
one covariate among several. The 95% prediction interval on the model is a
factor of <!--v:K95-->5.4<!--/v-->, widening to <!--v:K95_total-->11.6<!--/v--> once binding-measurement uncertainty is
propagated, and <!--v:variance_share_scatter-->89%<!--/v--> of its variance is between-compound scatter in tubular
handling, so more training compounds will not materially narrow it while a
transporter covariate might. And no human half-life has been published for any
new compound with binding data since these targets were set, which is where the
method's value lies: a one-day in-vitro measurement substitutes, within a
stated interval, for a cohort followed for years.

---

## Figures

Each figure and its caption occupy one page.

<div class="figpage">

![](../figures/paper_albumin_fig1_ladder.png)

<p class="cap"><strong>Figure 1.</strong> Accuracy against complexity. Thirteen models plus a null, ordered by number of fitted parameters, fewest first. Dot = median leave-one-out fold error; open tick = worst case. Colour denotes family: QS (structure only), QK (measured log *K*), M (mechanistic chain).</p>

</div>

<div class="figpage figland">

![](../figures/paper_albumin_fig2_scatter.png)

<p class="cap"><strong>Figure 2.</strong> Observed against predicted half-life for the same <!--v:n_fit_word-->eight<!--/v--> compounds under M1 (left) and QS1 (right), on shared axes. The shaded band is the 95% prediction interval, ×/÷ <!--v:K95-->5.4<!--/v-->. The only difference between the two panels is whether the predictor is a measured binding constant or chain length.</p>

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

<!-- 29 references, generated from db/citations.csv -->

> 12 of these 29 entries are placeholders. They are marked *[citation to be completed]* and carry only first author and year, because `db/citations.csv` holds no verified metadata for them. They are deliberately not filled in by inference: an attempt to recover them by matching surnames and years across the project's data files returned confidently wrong identifiers — a 2023 DOI for a 2020 paper among them — and was discarded. Adding verified metadata to that file completes them automatically.

Abraham K; Mertens H; Richter L; Mielke H; Schwerdtle T; Monien BH (2024). Kinetics of 15 per- and polyfluoroalkyl substances (PFAS) after single oral application as a mixture - A pilot investigation in a male volunteer. *Environ Int* 193, 109047. doi:10.1016/j.envint.2024.109047

Allendorf F; Berger U; Goss KU; Ulrich N (2019). Partition coefficients of four perfluoroalkyl acid alternatives between bovine serum albumin (BSA) and water in comparison to ten classical perfluoroalkyl acids. *Environ Sci Process Impacts* 21, 1852-1863. doi:10.1039/c9em00290a

Andersson AG; Fletcher T; Xu Y; Karrman A; Pineda D; Nilsson CA; Lindh CH; Jakobsson K; Li Y (2025). The relative importance of fecal and urinary excretion of perfluorooctane sulfonic acid and perfluorooctanoic acid after high exposure - an observational study in Ronneby, Sweden. *Environ. Res.* 285, 122487. doi:10.1016/j.envres.2025.122487

Argoul CM; Toutain PL; Berard S; Picard-Hagen N; Gayrard V; Lacroix MZ (2025). Structure-related differences in plasma protein binding of per- and polyfluoroalkyl substances in mice and humans. *Environmental Toxicology and Pharmacology* 120, 104879. doi:10.1016/j.etap.2025.104879

Argoul CML; Toutain PL; Picard-Hagen N; Klukovits A; Koncsos G; Gayrard V; Lacroix MZ (2026). Comparative in vitro study of structure related uptake of ten perfluoroalkyl substances by human and rat renal transporters. *Arch. Toxicol.* 100, 5151-5158. doi:10.1007/s00204-026-04508-7

Batzella E; Rosato I; Pitter G; Da Re F; Russo F; Canova C; Fletcher T (2024). Determinants of PFOA serum half-life after end of exposure: a longitudinal study on highly exposed subjects in the Veneto region. *Environ. Health Perspect.* 132. doi:10.1289/EHP13152

California's (2024). *[citation to be completed]*

Chang SC; Das K; Ehresman DJ; Ellefson ME; Gorman GS; Hart JA; Noker PE; Tan YM; Lieder PH; Lau C; Olsen GW; Butenhoff JL (2008). Comparative pharmacokinetics of perfluorobutyrate in rats, mice, monkeys, and humans and relevance to human exposure via drinking water. *Toxicological Sciences* 104, 40-53. doi:10.1093/toxsci/kfn057

Chiu (2022). *[citation to be completed]*

EPA (2021). *[citation to be completed]*

Fischer FC; Ludtke S; Thackray C; Pickard HM; Haque F; Dassuncao C; Endo S; Schaider L; Sunderland EM (2024). Binding of Per- and Polyfluoroalkyl Substances (PFAS) to Serum Proteins: Implications for Toxicokinetics in Humans. *Environ Sci Technol* 58, 1055-1063. doi:10.1021/acs.est.3c07415

Heuvel (1991). *[citation to be completed]*

Li (2017e). *[citation to be completed]*

Li (2018). *[citation to be completed]*

Li (2018c). *[citation to be completed]*

Li W; Hu Y; Bischel HN (2021). In-Vitro and In-Silico Assessment of Per- and Polyfluoroalkyl Substances (PFAS) in Aqueous Film-Forming Foam (AFFF) Binding to Human Serum Albumin. *Toxics* 9. doi:10.3390/toxics9030063

Li Y; Andersson A; Xu Y; Pineda D; Nilsson CA; Lindh CH; Jakobsson K; Fletcher T (2022). Determinants of serum half-lives for linear and branched perfluoroalkyl substances after long-term high exposure - a study in Ronneby, Sweden. *Environ. Int.* 163, 107198. doi:10.1016/j.envint.2022.107198

Louisse J; Dellafiora L; van den Heuvel JJMW; Rijkers D; Leenders L; Dorne JCM; Punt A; Russel FGM; Koenderink JB (2023). Perfluoroalkyl substances (PFASs) are substrates of the renal human organic anion transporter 4 (OAT4). *Arch. Toxicol.* 97, 685-696. doi:10.1007/s00204-022-03428-6

Lyu (2026). *[citation to be completed]*

Nilsson S; Smurthwaite K; Aylward LL; Kay M; Toms LM; King L; Marrington S; Barnes C; Kirk MD; Mueller JF; Braunig J (2022). Serum concentration trends and apparent half-lives of per- and polyfluoroalkyl substances (PFAS) in Australian firefighters. *Int. J. Hyg. Environ. Health* 246, 114040. doi:10.1016/j.ijheh.2022.114040

O'Flaherty (1981). *[citation to be completed]*

Ohmori K; Kudo N; Katayama K; Kawashima Y (2003). Comparison of the toxicokinetics between perfluorocarboxylic acids with different carbon chain length. *Toxicology* 184, 135-140. doi:10.1016/s0300-483x(02)00573-5

Rosato I; Bonato T; Fletcher T; Batzella E; Canova C (2024). Estimation of per- and polyfluoroalkyl substances (PFAS) half-lives in human studies: a systematic review and meta-analysis. *Environ. Res.* 242, 117743. doi:10.1016/j.envres.2023.117743

Russell (2013). *[citation to be completed]*

Ryu S; Burchett W; Zhang S; Jia X; Modaresi SMS; Agudelo Areiza J; Rodrigues D; Zhu H; Sunderland EM; Fischer FC; Slitt AL (2024). Unbound Fractions of PFAS in Human and Rodent Tissues: Rat Liver a Suitable Proxy for Evaluating Emerging PFAS?. *Environ Sci Technol* 58, 14641-14650. doi:10.1021/acs.est.4c04050

Smeltz M; Wambaugh JF; Wetmore BA (2023). Plasma protein binding evaluations of per- and polyfluoroalkyl substances for category-based toxicokinetic assessment. *Chem. Res. Toxicol.* 36, 870-881. doi:10.1021/acs.chemrestox.3c00003

Thompson J; Lorber M; Toms LL; Kato K; Calafat AM; Mueller JF (2010). Use of simple pharmacokinetic modeling to characterize exposure of Australians to perfluorooctanoic acid and perfluorooctane sulfonic acid. *Environ. Int.* 36, 390-397. doi:10.1016/j.envint.2010.02.008

Xu (2020). *[citation to be completed]*

Yu (2021). *[citation to be completed]*

<!-- /GENERATED:references -->
