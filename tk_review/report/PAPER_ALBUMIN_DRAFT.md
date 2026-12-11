# Predicting human PFAS elimination half-lives from measured serum albumin binding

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

Thirteen models in three families (Table 1), named so that the prefix states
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

**Table 1.** The thirteen models and what each requires.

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

### The fitted set

Table 2 lists the <!--v:n_fit_word-->eight<!--/v--> compounds and every input each contributes. They span
<!--v:t_half_lo-->3 d<!--/v--> to <!--v:t_half_hi-->1969 d<!--/v--> in half-life, a <!--v:t_half_span-->656-fold<!--/v--> range, against a 2.5-fold range in volume
of distribution and under threefold in urinary share. The binding constants
span three orders of magnitude in the implied unbound fraction, so on the
arithmetic of the chain the predictive burden falls on binding whether or not
the mechanism is believed. Table S1 gives the same set with every column,
including the per-compound $T_i$ and the provenance of each volume.

**Table 2.** The fitted set: every input and its source.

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

### Accuracy against complexity

Figure 1 orders all thirteen models and the null by number of fitted
parameters, and Table 3 gives every score.

**Table 3.** Every model, scored by leave-one-out cross-validation.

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

Three things follow. First, the mechanistic chain M1 reaches a median
<!--v:M1_median-->1.46×<!--/v--> on one fitted parameter, which no regression matches at any parameter
count: the best two-parameter regression on a measured log *K* scores
<!--v:QK1_median-->1.27×<!--/v--> and the best on structure alone <!--v:QS_best_median-->3.42×<!--/v-->. Second, at *n* = <!--v:n_fit-->8<!--/v--> extra
parameters cost more than they return — no three- or four-parameter model
beats the one-parameter chain, and both four-parameter regressions are beaten
by two-parameter ones. Third, the comparison between M0 and M1 prices the
reabsorption step directly: M0 assumes the filtered load is excreted and
scores <!--v:M0_median-->7.07×<!--/v-->, so the <!--v:reabsorbed_pct-->89%<!--/v--> the fitted parameter absorbs is worth roughly
fivefold in median accuracy. The chain is therefore not merely a regression
written differently. It imposes the physical constraint that half-life scales
as $1/f_u$, and that constraint earns accuracy rather than costing it.

Figure 2 shows the same result per compound, with M1 and QS1 on shared axes.

Replacing the binding-derived unbound fraction with a measured one (M2) does
not help: <!--v:M2_median-->2.05×<!--/v--> against <!--v:M1_median_on_M2_set-->1.55×<!--/v--> for M1 on the same <!--v:M2_n-->7<!--/v--> compounds. We tested
the stronger form of the idea — make a measured value primary wherever one
exists — against both published series rather than inferring it from one
comparison, and both fail the admission test on every pool. The reason is
that there is no settled measured quantity to defer to. Ryu et al. (2024) and
Argoul et al. (2025) both report equilibrium-dialysis $f_u$ in human plasma,
and across the ten compounds both cover they span 1.94 log, an 87-fold range, <!--other-set-->
disagreeing fivefold on PFDA alone; that is wider than the derived-to-measured
gap a measured series would be invoked to correct. The disagreement is
traceable to equilibration time — on the device class Ryu used, Argoul found
PFDA needed up to 120 h where Ryu sampled at 18 h — but a dialysis longer than
about 4.5 h dilutes plasma protein by osmotic water shift, so the slow devices
face a genuine dilemma rather than a correctable error. Table S8 gives both
series, the per-pool admission tests, the three material caveats on Argoul,
and the out-of-sample cost of switching. That M1 and M2 nonetheless score
within <!--v:M1_M2_median_gap-->0.50×<!--/v--> of each other on the compounds they share is evidence the chain
is doing the work rather than the input.

### Binding carries the structural information

Adding structural descriptors to a measured log *K* degrades the model:
<!--v:QK1_median-->1.27×<!--/v--> for log *K* alone against <!--v:QK2_median-->1.60×<!--/v--> with head group added, <!--v:QK3_median-->1.28×<!--/v--> with chain
length added and <!--v:QK4_median-->1.75×<!--/v--> with both (Figure 3b). At *n* = <!--v:n_fit-->8<!--/v--> part of this is
overfitting, but the direction holds across all four variants. Under the
previously adopted PFHpS target the degradation was strictly monotone in the
number of added descriptors; it is no longer, since QK3 falls slightly below
QK2, and we report the ranking rather than the tidier earlier claim. What
survives the target change is that every variant with structure added scores
worse than the measured log *K* alone, and the four-descriptor version is
worst of all. Log *K* therefore already carries the structural information
that determines half-life: binding is not one descriptor among several but the
channel through which structure acts.

Figure 3a shows why structure cannot substitute for it. Chain length assigns
one log *K* per carbon number, but same-carbon pairs differ by 9× in *K* at C4
(PFBA against PFBS) and 25× at C7 (PFHpA against PFHpS), and by only 1.4× at
C8 (PFOA against PFOS). That within-carbon spread is large, real and not a
function of chain length, so no structure-only model can represent it. Adding
head group does not rescue the median: QS2 improves the tail over QS1
(<!--v:QS1_worst-->31.21×<!--/v--> → <!--v:QS2_worst-->17.38×<!--/v-->) but is worse in the middle (<!--v:QS1_median-->3.42×<!--/v--> → <!--v:QS2_median-->5.26×<!--/v-->), because
the C8 pair shows the head-group effect is itself not constant.

One corollary is counterintuitive enough to state. Routing a QSAR through
predicted binding recovers nothing: QS3 predicts log *K* from chain length and
then half-life from the predicted log *K*, and scores <!--v:QS3_median-->3.83×<!--/v--> against QS1's
<!--v:QS1_median-->3.42×<!--/v-->. The information is lost at the structure-to-log *K* step, where the
leave-one-out error in predicting log *K* is 0.95 log from chain length and
0.51 log with head group added. If binding must be predicted rather than
measured, predicting the half-life directly is no worse.

### The fitted parameter and its uncertainty

$\hat T = <!--v:That-->0.1095<!--/v-->$, with a 95% CI of <!--v:That_ci-->0.062–0.192<!--/v-->; a 20,000-draw bootstrap over
compounds agrees. The value should be read as <!--v:That_2dp-->0.11<!--/v-->, not to four digits. Refitting
on every subset of seven compounds and rescoring those seven gives a median of
1.22–1.69× and a worst case of 3.63–6.19× (Table S12), so no single compound
carries the result; PFNA moves $\hat T$ most, by +23%, because it carries the
smallest $T_i$ in the set at 0.23× of $\hat T$.

The 95% prediction interval for a new compound is a factor of <!--v:K95-->5.4<!--/v-->, computed as
$10^{t_{n-1}\hat\sigma\sqrt{1+1/n}}$ with $\hat\sigma = <!--v:sigma_3dp-->0.293<!--/v-->$ log and
$t_{<!--v:n_fit-->8<!--/v-->-1} = <!--v:t_quantile-->2.365<!--/v-->$. Both the $(1+1/n)$ term for $\hat T$ being estimated and
the use of a $t$ rather than a normal quantile are included; an earlier version
of this analysis omitted them and quoted a narrower figure. This is the only
interval quoted on the model anywhere in this paper.

Decomposing that width is more useful than the width itself. Between-compound
scatter in the prediction error contributes <!--v:variance_share_scatter-->89%<!--/v--> of the variance and
uncertainty in $\hat T$ only <!--v:variance_share_That-->11%<!--/v--> (Table S13), so more compounds would barely
narrow it: *n* = <!--v:n_fit-->8<!--/v--> to *n* = 20 moves the interval from ×/÷ <!--v:K95-->5.4<!--/v--> to ×/÷ <!--v:K95_n20-->4.3<!--/v-->, and
most of that change is the *t* quantile relaxing rather than the $1/n$ term
shrinking. The floor is the spread in $T$ itself, which runs from 0.23× of
$\hat T$ (PFNA) to 4.19× (PFHpA), an <!--v:Ti_span-->18-fold<!--/v--> span in apparent tubular leakiness
(Figure S2). Narrowing the interval therefore means explaining that span,
which is a transporter question rather than a sample-size question.

That interval assumes the inputs are exact, and they are not. Propagating the
published uncertainty on every input through the chain by Monte Carlo raises
the median fold error from <!--v:M1_median-->1.46×<!--/v--> to 2.55×, with log *K* the largest single
contributor and the targets and route split negligible; perturbing only the
quantities shared across compounds returns the unperturbed median, which is the
cancellation property confirmed numerically rather than argued (Table S14).

### What the fitted $T$ represents

Four compounds have a directly measured human renal clearance, from which
reabsorption follows with nothing fitted:
$FR = 1 - CL_R^{\mathrm{meas}}/(f_u\,\mathrm{GFR})$. These give 94.8–98.7%
reabsorbed (PFHxS 95.4%, PFNA 94.8%, PFOA 96.5%, PFOS 98.7%), against the
<!--v:reabsorbed_pct-->89%<!--/v--> the fitted $\hat T$ implies.

The discrepancy has an identifiable cause rather than being noise. $T_i$ was
built from *total* clearance with the urinary share set to 1 for every compound
lacking route data. Human biliary data — bile:serum ratios of 0.21 and 0.25 for
PFOA from two studies and 0.60 for PFOS — combined with OEHHA's faecal
construction imply PFOA is about 34% renally cleared and PFOS only about 5%, so
for the long-chain compounds $T_i$ credits the tubule with clearance that in
fact left through the gut. By the cancellation property a route-split error
shared by all compounds moves $\hat T$ and not the predictions; only the
compound-to-compound pattern matters. Two shares are now measured rather than
bounded and have been adopted (Table S16), and we report the residual
discrepancy rather than correcting for it.

Whether $T$ is renal at all is a prior question, and four independent human
datasets bear on it: the GFR dependence of half-life, a probenecid inhibition
study, an in-vitro permeability series, and the measured route split
(Table S15). They are consistent with a tubular reading and bound, without
excluding, a contribution from a non-renal route. An independent group has
since computed the same quantity from different inputs and reaches a different
number; the comparison traces to their GFR and route assumptions rather than to
the data (Table S17). A bile-acid-sequestrant trial supplies a direct test of
adding a clearance route, and the observed shortening is what the chain
predicts for the route it adds (Table S18).

### Forward predictions

Ten PFAS have a binding constant and a defensible class volume but no usable
human half-life. The chain runs forward for them (Figure 4, Table 4). Four sit
inside the validated C6–C10 straight-chain domain; six are extrapolations and
should be read as upper bounds, because binding keeps rising with chain length
while the observed half-life turns over above C10. Outside the domain the model
does run high, by 3.7× for PFUnDA and 5.4× for PFDoDA, which confirms that
reading.

Where a published human value exists it entered no fit, so these are
out-of-sample comparisons: PFHxA against Russell 2013, PFDA against Abraham
2024, and PFPeS against Xu 2020's 230 d. They should not be over-read. Abraham
fails the graft test as a yardstick, with a 0.47 log spread over a non-monotonic
C4–C7 series, and Xu's PFPeS value fails the resolvability criterion. The
defensible statement about PFDA is that its 95% interval contains Abraham's
observed value, not that the point estimate agreed closely.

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
sulfonamides and ether acids — have binding data but belong to neither the PFCA
nor the PFSA class, so no class volume applies and no half-life can be
predicted. Their unbound fractions are reported in Table S2 as the quantity
this analysis can supply for them.

### The held-out compound

Leave-one-out still refits on data containing the held-out compound's
neighbours, so one compound was removed from the fit entirely. PFHpS was
predicted blind at 23.6 y against an observed 4.55 y, a 5.19× error, worse than
anything inside the fit (Table S19).

The miss points at one binding constant rather than at the kidney, and that
suspicion is testable without reference to any half-life. Decomposing the
curated collection as a two-way random-effects model in study and compound
places Fischer's adopted PFHpS value <!--v:sigma_logK-->0.307<!--/v--> log units of residual and 3.5
standard errors above the pooled estimate, and 89% of the disagreement between
sources is the study rather than the chemistry (Table S20). Substituting the
pooled value for that one compound takes the held-out prediction from 5.19× to
1.01× and changes nothing else — which is suggestive but inside the pooled
value's own 1.6-fold uncertainty, and pooling every compound makes the fit
worse. We therefore report the miss as it stands.

Finding a bad constant after a prediction fails is the wrong order, so four
rules now run over the whole database on every build: values labelled as logs
that are not logs, order-dependent donor selection, rows from the wrong
protein, and chain-length inversions within one study and head group. They
flag the Fischer PFHpS value independently of the prediction (Table S21).

### External validation and the PFHpS target

Everything above is leave-one-out on the same <!--v:n_fit_word-->eight<!--/v--> compounds, and a genuinely
held-out compound is worth more. There are two ways to get one: give one up
from the set, which is PFHpS above, or find a new one in the literature. A
PubMed and Europe PMC sweep to December 2026 found none. No human half-life has
been published since these targets were set for any compound that has albumin
binding data and is not already in the fitted <!--v:n_fit_word-->eight<!--/v--> — checked for PFHxA, PFDA,
PFNS, PFDS, PFPeS, PFUnDA, the fluorotelomer sulfonates, PFOSA, ADONA and
F-53B. The one recent F-53B toxicokinetic study is a murine PBPK with a
human-equivalent dose, not a human half-life, and the half-life meta-analysis
of Rosato et al. (2024) covers only PFOA, PFOS and PFHxS. That absence is not
an inconvenience to be apologised for but the quantitative case for the method:
human half-lives are not being produced for new compounds, and binding
constants are.

Two sources published after the targets were chosen do corroborate them, and
both are graft-tested like every other source (Table S6). Lyu et al. (2026),
17 women in western Tokyo sampled either side of a change of drinking-water
source, fails the test on a 0.38 log spread driven entirely by PFOA and so
cannot move any target, but it agrees with our PFHxS target at 1.04× and PFOS
at 1.26×. The PFHxS agreement matters most, because that target is the one
source which failed the graft test as a donor and was retained only by virtue
of being a target. Li et al. (2022) — the Ronneby cohort, 114 participants, up
to ten samples over 2014–2018 after a dated cessation of exposure — passes, on
a 0.173 log spread, and reports half-lives for four of our <!--v:n_fit_word-->eight<!--/v--> targets. Its
three strong targets agree with ours to within 0.057 log, a 1.14× spread across
three independently chosen sources, which is the best corroboration in this
analysis and is for the three compounds carrying the most weight. PFHpS was the
entire deviation, at 1.63×, and it is the compound independently flagged as
weak before this source was seen.

That is why the PFHpS target is Li 2022's 4.55 y, and the choice was made on
provenance rather than on fit. Li et al. (2018) — the same cohort and senior
author — already supplies the PFOA and PFOS targets, whereas the previous PFHpS
source served that compound alone, so three of the <!--v:n_fit_word-->eight<!--/v--> targets now come from
one internally calibrated cohort rather than two plus an orphan. The adopted
value is also the one that scores worse: the alternative 7.40 y would make the
held-out miss 3.19× instead of 5.19× (Table S22). Selecting the target a model
predicts better is the circularity this analysis rejects elsewhere, so the
target was fixed before the score was examined. Because PFHpS is held out, no
candidate target moves $\hat T$, the median, the worst case or the interval;
the mechanistic median is <!--v:M1_median-->1.46×<!--/v--> under either, and 1.47× under a third variant
taking all four Ronneby compounds from Li 2022 ($\hat T$ = 0.1163, worst
4.80×), which is not adopted because it would override two OEHHA-selected
values. What does move is the regression comparison, where the
chain-length-to-binding advantage is 3.2-fold under the previous target and
1.8-fold under this one. The claim invariant to the most contested input in this
analysis is therefore the mechanistic one.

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
at Spearman −0.86 (Figure S1); Fischer measured at a ratio of 0.004, which is still 60×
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

<!-- 24 references, generated from db/citations.csv -->

> 11 of these 24 entries are placeholders. They are marked *[citation to be completed]* and carry only first author and year, because `db/citations.csv` holds no verified metadata for them. They are deliberately not filled in by inference: an attempt to recover them by matching surnames and years across the project's data files returned confidently wrong identifiers — a 2023 DOI for a 2020 paper among them — and was discarded. Adding verified metadata to that file completes them automatically.

Abraham K; Mertens H; Richter L; Mielke H; Schwerdtle T; Monien BH (2024). Kinetics of 15 per- and polyfluoroalkyl substances (PFAS) after single oral application as a mixture - A pilot investigation in a male volunteer. *Environ Int* 193, 109047. doi:10.1016/j.envint.2024.109047

Allendorf F; Berger U; Goss KU; Ulrich N (2019). Partition coefficients of four perfluoroalkyl acid alternatives between bovine serum albumin (BSA) and water in comparison to ten classical perfluoroalkyl acids. *Environ Sci Process Impacts* 21, 1852-1863. doi:10.1039/c9em00290a

Argoul CM; Toutain PL; Berard S; Picard-Hagen N; Gayrard V; Lacroix MZ (2025). Structure-related differences in plasma protein binding of per- and polyfluoroalkyl substances in mice and humans. *Environmental Toxicology and Pharmacology* 120, 104879. doi:10.1016/j.etap.2025.104879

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

Li Y; Andersson A; Xu Y; Pineda D; Nilsson CA; Lindh CH; Jakobsson K; Fletcher T (2022). Determinants of serum half-lives for linear and branched perfluoroalkyl substances after long-term high exposure - a study in Ronneby, Sweden. *Environ. Int.* 163, 107198. doi:10.1016/j.envint.2022.107198

Louisse J; Dellafiora L; van den Heuvel JJMW; Rijkers D; Leenders L; Dorne JCM; Punt A; Russel FGM; Koenderink JB (2023). Perfluoroalkyl substances (PFASs) are substrates of the renal human organic anion transporter 4 (OAT4). *Arch. Toxicol.* 97, 685-696. doi:10.1007/s00204-022-03428-6

Lyu (2026). *[citation to be completed]*

Nilsson S; Smurthwaite K; Aylward LL; Kay M; Toms LM; King L; Marrington S; Barnes C; Kirk MD; Mueller JF; Braunig J (2022). Serum concentration trends and apparent half-lives of per- and polyfluoroalkyl substances (PFAS) in Australian firefighters. *Int. J. Hyg. Environ. Health* 246, 114040. doi:10.1016/j.ijheh.2022.114040

Ohmori K; Kudo N; Katayama K; Kawashima Y (2003). Comparison of the toxicokinetics between perfluorocarboxylic acids with different carbon chain length. *Toxicology* 184, 135-140. doi:10.1016/s0300-483x(02)00573-5

Rosato I; Bonato T; Fletcher T; Batzella E; Canova C (2024). Estimation of per- and polyfluoroalkyl substances (PFAS) half-lives in human studies: a systematic review and meta-analysis. *Environ. Res.* 242, 117743. doi:10.1016/j.envres.2023.117743

Russell (2013). *[citation to be completed]*

Ryu S; Burchett W; Zhang S; Jia X; Modaresi SMS; Agudelo Areiza J; Rodrigues D; Zhu H; Sunderland EM; Fischer FC; Slitt AL (2024). Unbound Fractions of PFAS in Human and Rodent Tissues: Rat Liver a Suitable Proxy for Evaluating Emerging PFAS?. *Environ Sci Technol* 58, 14641-14650. doi:10.1021/acs.est.4c04050

Thompson J; Lorber M; Toms LL; Kato K; Calafat AM; Mueller JF (2010). Use of simple pharmacokinetic modeling to characterize exposure of Australians to perfluorooctanoic acid and perfluorooctane sulfonic acid. *Environ. Int.* 36, 390-397. doi:10.1016/j.envint.2010.02.008

Xu (2020). *[citation to be completed]*

Yu (2021). *[citation to be completed]*

<!-- /GENERATED:references -->
