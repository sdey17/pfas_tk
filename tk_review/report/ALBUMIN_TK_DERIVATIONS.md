# Albumin binding and PFAS half-life: every equation derived

**Scope.** Straight-chain perfluoroalkyl carboxylic (PFCA) and sulfonic (PFSA)
acids with 4 to 12 carbons — the well-studied PFAS, and the set the human
toxicokinetic data covers. Fluorotelomers, ethers (HFPO-DA, ADONA),
sulfonamides and Cl-PFESAs are excluded by name, not by a filter on the
numbers, because they bind by different chemistry and would turn a chain-length
term into a mixture of chemistries.

Sixteen equations. Each is derived here from its starting assumptions, with the
assumption named, and each is evaluated in the companion notebooks
(`notebooks/01`–`04`) against data in `Data/`. Where a derivation produces a
testable prediction, the notebook tests it and the result is quoted here.

| | equation | where |
|---|---|---|
| (1) | unbound fraction from a binding constant | nb 1 |
| (2) | renal clearance from the filtration balance | nb 1 |
| (3) | half-life from the one-compartment ODE | nb 1 |
| (4) | the binding-only prediction | nb 1 |
| (5) | the two-link error decomposition | nb 1 |
| (6) | the fitted power law | nb 2 |
| (7) | the slope the mechanism requires | nb 2 |
| (8) | the one-parameter mechanistic model | nb 3 |
| (9) | the fitted tubular factor | nb 3 |
| (9b) | the faecal correction | nb 3 |
| (10) | why stoichiometry cancels | nb 3 |
| (10b) | the exact residual when it does not | nb 3 |
| (11) | volume of distribution from tissue binding | nb 4 |
| (12) | the partition form, two proteins | nb 4 |
| (13) | the loading dependence | nb 4 |
| (14) | what loading does to a reported constant | nb 4 |

---

## Part I — the mechanistic chain

### (1) Unbound fraction from a binding constant

For protein $P$ and ligand $L$ with $P + L \rightleftharpoons PL$ and
$K_a = [PL]/([P][L])$, the unbound fraction is

$$f_u = \frac{[L]}{[L]+[PL]} = \frac{1}{1 + K_a[P]_{\text{free}}}$$

**The assumption.** At environmental exposure the ligand is vastly outnumbered
by binding sites, so essentially no site is occupied and
$[P]_{\text{free}} \approx n[\mathrm{Alb}]$:

$$\boxed{\;f_u = \frac{1}{1 + n[\mathrm{Alb}]K_a}\;}\tag{1}$$

with $n$ equivalent sites per albumin and $[\mathrm{Alb}] = 0.6$ mM.

**Flag this assumption now.** It is excellent at environmental loading, and
whether it holds in a given *assay* depends entirely on which assay. Equation
(14) makes the failure exact and quantifies it study by study.

### (2) Renal clearance, from the filtration balance

Only unbound ligand crosses the glomerulus, so the mass filtered per unit time
is $\mathrm{GFR}\cdot f_u C$. Let $T$ be the share of that load which actually
leaves in urine, after whatever the tubule reabsorbs or adds. Excretion rate is
$\mathrm{GFR}\cdot f_u C\cdot T$, and clearance is excretion rate per unit
plasma concentration, so $C$ divides out:

$$\boxed{\;CL_R = \frac{\mathrm{GFR}\cdot f_u C\cdot T}{C} = f_u\cdot\mathrm{GFR}\cdot T\;}\tag{2}$$

$T = 1$ is pure filtration, $T < 1$ net reabsorption, $T > 1$ net secretion.

**What $T$ really is.** It absorbs everything the glomerular picture leaves
out, so it is a residual, not a measured transport rate. Every unmodelled
process — transporter-mediated reabsorption, enterohepatic recycling, binding
in the tubular lumen — lands in $T$.

### (3) Half-life, from the one-compartment ODE

With amount $A = V_d C$ eliminated at a rate proportional to concentration,

$$\frac{dA}{dt} = -CL\cdot C \;\Longrightarrow\; V_d\frac{dC}{dt} = -CL\cdot C
\;\Longrightarrow\; \frac{dC}{dt} = -\frac{CL}{V_d}C$$

which integrates to $C(t) = C_0e^{-kt}$ with $k = CL/V_d$. Setting
$C(t_{1/2}) = C_0/2$ gives $kt_{1/2} = \ln 2$, so

$$\boxed{\;t_{1/2} = \frac{\ln 2}{k} = \frac{\ln 2\cdot V_d}{CL}\;}\tag{3}$$

**This identity is also a trap.** Any compilation that derives one of
$t_{1/2}$, $V_d$, $CL$ from the other two cannot then be used to test a model
predicting them. In this project (3) holds to rounding in all 32 rows of the
species compilation, so the clearance column is not independent evidence. The
notebooks use $t_{1/2}$ and $V_d$ as inputs and never score against $CL$.

### (4) The binding-only prediction

Set $T = 1$ — filtration alone, nothing reabsorbed or secreted — and substitute
(1) into (2) into (3):

$$\boxed{\;t_{1/2}^{\text{pred}} = \frac{\ln 2\cdot V_d}{f_u\,\mathrm{GFR}}
= \frac{\ln 2\cdot V_d(1 + n[\mathrm{Alb}]K_a)}{\mathrm{GFR}}\;}\tag{4}$$

No parameter is fitted. Everything on the right is measured or physiological.

**What it gives, per compound** ($ pooled over studies, 2$):

| PFAS | nC | $K_a$ (M⁻¹) | $V_d$ | predicted | measured | shortfall |
|---|---|---|---|---|---|---|
| PFBA | 4 | 2.6×10³ | 132 | 0.15 d | 4 d | 28× |
| PFBS | 4 | 1.4×10⁴ | 137 | 0.65 d | 51 d | 78× |
| PFHxS | 6 | 1.9×10⁴ | 125 | 0.82 d | 1635 d | 1994× |
| PFHpA | 7 | 2.3×10⁴ | 128 | 0.99 d | 152 d | 153× |
| PFOA | 8 | 2.1×10⁴ | 121 | 0.86 d | 2011 d | 2340× |
| PFOS | 8 | 2.6×10⁴ | 152 | 1.30 d | 1211 d | 932× |
| PFNA | 9 | 3.4×10⁴ | 124 | 1.39 d | 1304 d | 938× |
| PFDA | 10 | 2.8×10⁴ | 184 | 1.73 d | 862 d | 500× |
| PFDoDA | 12 | 3.4×10⁴ | 354 | 4.02 d | 295 d | 73× |

Geometric mean **0.98 days predicted** against **327 days measured**, a
333-fold shortfall. **It is not uniform** — 28× for PFBA, 2340× for PFOA — and
the compounds the kidney reabsorbs hardest are the ones binding misses worst.
That is the tubule's signature, not the binding's. By albumin source the prediction ranges from 0.05 days (Wu) to 36 days
(Chen & Guo); Li's constants give 2.9 days and Chen's 5.0. So "about three
days" is a fair reading of the albumin literature — and every value in that
700-fold range is in *days* while the measurements are in *years*. Being wrong
700-fold about $K_a$ barely matters when the prediction is wrong 2000-fold.

### (5) The two-link error decomposition

Both half-lives come from (3) with the same $V_d$, so $V_d$ and $\ln 2$ cancel
and the ratio is the inverse ratio of clearances. The prediction used $T = 1$
and $f_u^{\text{pred}}$; the observation carries the true $T$ and
$f_u^{\text{obs}}$:

$$t_{1/2}^{\text{pred}} = \frac{\ln 2\,V_d}{f_u^{\text{pred}}\mathrm{GFR}\cdot 1},
\qquad
t_{1/2}^{\text{obs}} = \frac{\ln 2\,V_d}{f_u^{\text{obs}}\mathrm{GFR}\cdot T}$$

Dividing,

$$\boxed{\;\frac{t_{1/2}^{\text{pred}}}{t_{1/2}^{\text{obs}}}
= \underbrace{\frac{f_u^{\text{obs}}}{f_u^{\text{pred}}}}_{\text{link A: binding}}
\times \underbrace{T}_{\text{link B: tubule}}\;}\tag{5}$$

**Mind the direction.** The signed identity carries $T$, not $1/T$. Since
$T < 1$ for every compound here but PFDoDA, assuming $T = 1$ makes the
predicted half-life too *short*, and the size of that error is $1/T$. Charts
therefore plot $1/T$, a fold error $\ge 1$, while the identity uses $T$.

**Verified, not asserted.** Notebook 1 checks (5) on a model that uses a
measured $f_u$ with $T = 1$, so link A is exactly 1 and the ratio must equal
$T$. It does, on all nine compounds, worst deviation **0.005%**. Had the
identity carried $1/T$, PFOA would disagree by $T^2 \approx 20{,}000$.

**What it shows.** Link A (binding) misses the measured $f_u$ by a median
**9.4-fold**; link B (the tubule) contributes 10 to 151-fold. The tubule is the
larger term for nearly every compound.

---

## Part II — calibration instead of mechanism

### (6) The fitted power law

Abandon (4) and fit

$$\boxed{\;\log_{10}t_{1/2} = a + b\log_{10}K_a\;}\tag{6}$$

per species on one binding source, scored leave-one-out so each compound is
predicted from a fit that excluded it.

### (7) The slope the mechanism requires

Return to (4). In the tight-binding limit $n[\mathrm{Alb}]K_a \gg 1$, so
$f_u \approx 1/(n[\mathrm{Alb}]K_a)$ and

$$t_{1/2} = \frac{\ln 2\,V_d}{f_u\,\mathrm{GFR}\,T}
\approx \frac{\ln 2\,V_d\,n[\mathrm{Alb}]}{\mathrm{GFR}\,T}K_a$$

If $V_d$, GFR and $T$ do not themselves track $K_a$, then
$t_{1/2}\propto K_a$, so taking logs

$$\log_{10}t_{1/2} = \text{const} + \underbrace{1}_{b}\cdot\log_{10}K_a
\;\Longrightarrow\; \boxed{\,b = +1\,}\tag{7}$$

**So the fitted slope is testable against a prediction**, which is what makes
(6) more than curve-fitting. A slope far from $+1$ means either those three
terms do track binding, or the binding numbers are not measuring what the model
assumes. A slope of the wrong *sign* means the relationship is not reporting
binding at all.

**What the fits give:** Li +0.49, Chen +0.65, Gao +2.56 (human); Fan
ultrafiltration −1.30, Fan calorimetry +1.45 (rat). **Fan's two arms come from
one paper and differ in sign.** A relationship whose direction depends on which
assay supplied $K_a$ is not reporting a property of the binding.

---

## Part III — one fitted parameter

### (8) The mechanistic model with a fitted tubular factor

Keep (2) and (3), let the tubular factor be a single fitted constant
$\hat{T}$, and take $f_u$ from binding via (1):

$$\boxed{\;t_{1/2} = \frac{\ln 2\cdot V_d}{f_u(K_a)\cdot\mathrm{GFR}\cdot\hat{T}}\;}\tag{8}$$

### (9) The fitted tubular factor

$\hat{T}$ must be derived with the **same** $f_u$ the model then divides by, or
two different definitions enter one prediction:

$$\hat{T} = \Big(\prod_{i\in\text{train}}T_i\Big)^{1/|\text{train}|},
\qquad T_i = \frac{CL_i(1-\varphi_i)}{f_u(K_{a,i})\cdot\mathrm{GFR}}\tag{9}$$

**Why a geometric mean.** $T$ enters (8) multiplicatively and the quantity
scored is a *fold* error, so the natural error scale is $\log T$. The mean
minimising squared error in $\log T$ is the geometric mean, and it is the only
choice making the model invariant to whether you work in $T$ or $1/T$. Across
these compounds $T$ spans two orders of magnitude, so the arithmetic means of
$T$ and of $1/T$ disagree substantially.

### (9b) The faecal correction, and why it is an inequality

Total clearance is the sum over all routes,
$CL = CL_{\text{renal}} + CL_{\text{faecal}} + CL_{\text{other}}$. Removing the
measured faecal share $\varphi$ leaves
$CL(1-\varphi) = CL_{\text{renal}} + CL_{\text{other}}$, so

$$\boxed{\;CL_{\text{renal}} \le CL(1-\varphi)\;}\tag{9b}$$

with equality only if no third route exists. **$T_i$ is therefore an upper
bound on the tubular factor, not an estimate of it.**

This correction matters: for PFDoDA, 60% of elimination is faecal and the
urinary clearance was below detection. An earlier version of this work
attributed total clearance to the kidney and wrongly reported PFDoDA as net
secreting.

### (10) Why stoichiometry cancels

Write $\beta_i = n[\mathrm{Alb}]K_{a,i}$, so (1) is $f_{u,i} = 1/(1+\beta_i)$.
Note $\beta_i \propto n$ exactly — that is the only way $n$ enters.

**Step 1.** Substituting into (9),

$$T_i = \frac{CL_i(1-\varphi_i)}{f_{u,i}\mathrm{GFR}}
= \underbrace{\frac{CL_i(1-\varphi_i)}{\mathrm{GFR}}}_{c_i\;(\text{no }n)}(1+\beta_i)$$

so $\hat{T} = [\prod_i c_i(1+\beta_i)]^{1/N}$ and all the $n$-dependence sits
in the $(1+\beta_i)$ factors.

**Step 2.** Putting that into (8), the prediction for compound $j$ is

$$t_{1/2,j} = \frac{\ln 2\,V_{d,j}}{\mathrm{GFR}}\cdot
\frac{1+\beta_j}{[\prod_i c_i(1+\beta_i)]^{1/N}}$$

**Step 3.** If every compound binds tightly, $\beta_i \gg 1$ and
$(1+\beta_i)\to\beta_i\propto n$. Numerator and denominator are then both
$\propto n$:

$$\frac{1+\beta_j}{[\prod_i(1+\beta_i)]^{1/N}}
\longrightarrow \frac{\beta_j}{[\prod_i\beta_i]^{1/N}}
= \frac{K_{a,j}}{[\prod_i K_{a,i}]^{1/N}}\tag{10}$$

and every $n$ has gone. **The stoichiometry is unidentifiable once $T$ is
fitted** — by algebra, not by noise.

### (10b) The exact residual when the limit does not hold

The $+1$ in $(1+\beta_i)$ does not scale with $n$, so it is the entire
residual. Scoring is leave-one-out, so

$$\log R_j = \log(1+\beta_j) - \frac{1}{N-1}\sum_{i\neq j}\log(1+\beta_i)$$

Since $\beta\propto n$, $d\beta/d\log n = \beta$ and
$d\log(1+\beta)/d\log n = \beta/(1+\beta) = 1 - 1/(1+\beta)$. The $1$s cancel
between the two terms:

$$\boxed{\;\frac{d\log R_j}{d\log n}
= \frac{1}{N-1}\sum_{i\neq j}\frac{1}{1+\beta_i} - \frac{1}{1+\beta_j}\;}\tag{10b}$$

As $\beta_i\to\infty$ all terms vanish, recovering (10). At finite $\beta$ the
sensitivity is **not** set by how small $\beta_j$ is, but by how far
$1/(1+\beta_j)$ sits from the training-set mean of the same quantity. A
compound at the centre of the set is insensitive to $n$ *however weakly it
binds*; one at either edge is sensitive.

**Tested with no free parameter:** (10b) reproduces the measured
$n$-sensitivity to within **1.3%** on all four compounds, Spearman
$\rho = +1.00$. An earlier draft claimed the residual tracks the *smallest*
$\beta$; that scores $\rho = +0.20$ and was refuted by this test.

**What Part III gives.** M1a ($T = 1$) median **62.4-fold**; M1b (measured
$f_u$, fitted $T$) **2.2-fold**; M1d ($f_u$ from $K_a$, fitted $T$)
**2.1-fold**. Binding-derived and measured unbound fractions are
indistinguishable here. The step from 62× to 2× is bought by $\hat{T}$, not by
the binding.

---

## Part IV — is the link correctly specified?

**Nothing below is readable without a null model.** A fold error is
uninterpretable without the error you get by predicting a constant.

### (11) Volume of distribution from tissue binding

$V_d$ is *defined* as the volume holding the whole body burden at the plasma
concentration, $V_d \equiv A_{\text{total}}/C_p$. Splitting the burden,
$A_{\text{total}} = V_pC_p + \sum_t V_tC_t$, so
$V_d = V_p + \sum_t V_t\,C_t/C_p$.

**The one physiological assumption:** at steady state the *unbound*
concentration equilibrates across the membrane, $C_pf_{u,p} = C_tf_{u,t}$,
since only unbound ligand crosses. So $C_t/C_p = f_{u,p}/f_{u,t}$ and

$$\boxed{\;V_d = V_{\text{plasma}} + \sum_t V_t\frac{f_{u,\text{plasma}}}{f_{u,t}}\;}\tag{11}$$

Two consequences. Binding enters the half-life **twice** — explicitly through
$f_u$ in (2), implicitly through $V_d$ in (3) — while the model treats it once.
And the sum runs over *all* tissues, so a partial sum is a lower bound.

**Result: it fails against the null.** 2.6-fold (five tissues) and 2.1-fold
(extended) against **1.2-fold for simply predicting the mean $V_d$**. Two
structural reasons: 90% of body volume is unmeasured, and $V_d$ spans only
2.9-fold across these compounds, so there is almost nothing to predict. What
survives is the sign: $r = +0.546$, the direction (11) requires. The coupling is
demonstrable but not quantitative, and $V_d$ stays a measured input.

### (12) The partition form, with two proteins

This is (1) rewritten, not a new model. In (1), $n[\mathrm{Alb}]K_a$ is the
bound/free ratio contributed by albumin. A partition coefficient expresses the
same ratio without naming sites:
$D = C_{\text{bound per kg protein}}/C_{\text{free}}$, so the bound/free ratio
is $10^{\log D}C_{\text{protein}}$ with $C$ in kg protein per L.

The gain is that **capacity terms add** — each binder contributes its own ratio
to the same denominator:

$$\boxed{\;f_u = \frac{1}{1 + 10^{\log D_{\text{alb}}}C_{\text{alb}}
+ 10^{\log D_{\text{glob}}}C_{\text{glob}}}\;}\tag{12}$$

No $n$ appears, which matters because (10) showed $n$ is unidentifiable: this
form drops a parameter we could never have recovered rather than hiding it.

**Comparisons must stay within one study.** Three studies report albumin on
this basis (Fischer 28 compounds, Muensterman 82, Bischel 1) but only Fischer
reports globulin. Muensterman's albumin sits ~0.75 log units below Fischer's on
exactly the long chains at issue, so pooling flips the sign of
(globulin − albumin) for PFDoDA (−0.24 within Fischer, +0.13 pooled) and PFDS
(−0.09 against +0.29), manufacturing a crossover the paired data do not contain.

**Result:** albumin only 3.1-fold, albumin + globulin 3.0-fold, null 2.9-fold.
Exactly one compound moves more than 5% — PFDoDA, where globulin is 15% of the
capacity and the error falls 2.2× → 1.9×. A chain-length-specific correction,
not a general improvement. Within Fischer's paired design globulin never
overtakes albumin for any compound in scope; across all 27 it does for two,
FDSA and PFTeDA, neither of them in the 4–12 PFCA/PFSA series.

**L-FABP belongs in neither term**: it is intracellular, so it has no place in
a plasma unbound fraction, and the tissue values are whole-homogenate so
already contain it.

### (13) The loading dependence

$$\log_{10}K = \alpha + \beta\log_{10}(\text{loading})\tag{13}$$

fitted **within compound**, so that a loading effect cannot be a chain-length
effect in disguise.

**Result: 15 of 16 compounds give a negative slope**, median **−0.473 per
decade**, spanning −0.85 to +0.07, across six decades of measured loading. Only
PFPeA is flat.

### (14) What loading does to a reported constant

Work per albumin molecule. At loading $L$ (mol ligand per mol albumin) let $b$
be the bound ligands per albumin and $n$ the sites, so the free ligand
concentration is $[L_{\text{free}}] = (L-b)[\mathrm{Alb}]$ and Langmuir binding
gives $b = nK[L_{\text{free}}]/(1 + K[L_{\text{free}}])$.

Now take the experimenter's view. They measure $f_u = (L-b)/L$ and report a
single-site constant by inverting (1):
$n[\mathrm{Alb}]K_{\text{app}} = (1-f_u)/f_u = b/(L-b)$, so

$$K_{\text{app}} = \frac{b}{n[\mathrm{Alb}](L-b)}
\qquad\text{while}\qquad
K_{\text{true}} = \frac{b}{(n-b)(L-b)[\mathrm{Alb}]}$$

Dividing, everything cancels but the site count:

$$\boxed{\;K_{\text{app}} = K_{\text{true}}(1-\theta),
\qquad \theta \equiv b/n = \text{fractional site occupancy}\;}\tag{14}$$

No approximation was made. **A published constant is the true one scaled by the
fraction of sites still free at the loading it was measured at.**

**Loading is a property of the study, not of "the literature."** It spans
5×10⁻⁴ to 150 ligands per albumin across these measurements, median 2:

| study | median loading | $\theta$ | bias $K_{\text{true}}/K_{\text{app}}$ |
|---|---|---|---|
| Bischel 2010 | 0.0005 | 0.0% | 1.0× |
| Fischer 2024 | 0.004 | 0.2% | 1.0× |
| Li 2021 | 0.1 | 4.8% | 1.1× |
| Chi 2018 | 0.5 | 24% | 1.3× |
| Chen 2025, Gao 2019 | 2 | 81% | 5.3× |
| Starnes 2024 | 23 | 99.6% | 238× |
| Hebert 2010, Han 2003 | 60 | 99.8% | 654× |
| *environmental* | 4×10⁻⁸ | 2×10⁻⁶% | 1.000× |

So equation (1)'s free-site assumption is **exact** for the low-loading studies
and violated by two to three orders of magnitude for the high-loading ones. It
is not a blanket flaw in the literature: it is a study-by-study bias, and the
studies nearest the environmental regime need no correction at all. This is
also part of why the albumin literature disagrees 700-fold about $K_a$ — the
disagreement is systematic, not noise.

**Equations (1) and (13) are the same assumption from two ends.** Site
depletion accounts for **1.32 of the 3.64 log units** that (13) extrapolates,
about **36%**. The remainder — a factor of 211 — cannot come from single-site
Langmuir binding at all; it needs multiple site classes, cooperativity, or a
different binding model.

---

## Every method compared, compound by compound

The equations above were each tested in their own section, scored by a median
over compounds. A median hides what a risk assessment actually needs: whether a
method that is good on average is good on *this* compound. Fold error,
leave-one-out wherever a parameter is fitted:

| PFAS | nC | measured | (4) | M1a | (6) | Q:nC | Q:nC² | Q:+head | M1c | M1b | M1d | NULL |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| PFBA | 4 | 4 d | 28 | 27 | 2.4 | 63 | 15 | 4.3 | 2.4 | **2.1** | 23 | 135 |
| PFBS | 4 | 51 d | 78 | 50 | 4.0 | **1.5** | 6.9 | 2.2 | 5.6 | 3.8 | 7.4 | 8.2 |
| PFHxS | 6 | 1635 d | 1994 | 34 | 5.6 | 15 | 7.8 | 3.4 | 2.5 | **2.3** | 5.2 | 6.1 |
| PFHpA | 7 | 152 d | 153 | 20 | 4.0 | **1.8** | 7.2 | 3.5 | 16 | 16 | 3.4 | 2.4 |
| PFOA | 8 | 2011 d | 2340 | 151 | 5.8 | 6.2 | **1.9** | 4.4 | 3.5 | 3.5 | 6.4 | 7.7 |
| PFOS | 8 | 1211 d | 932 | 22 | 2.1 | 3.5 | **1.0** | 9.0 | 8.0 | 8.0 | 2.2 | 4.4 |
| PFNA | 9 | 1304 d | 938 | 73 | **1.1** | 2.4 | **1.1** | 1.5 | 4.1 | 3.8 | 2.5 | 4.7 |
| PFDA | 10 | 862 d | 500 | 11 | **1.1** | 1.2 | 1.4 | **1.1** | 3.5 | 2.8 | 1.2 | 3.0 |
| PFDoDA | 12 | 295 d | 73 | 3.1 | 5.6 | 50 | 3.4 | **1.1** | 1187 | 96 | 7.0 | 1.1 |
| **median** | | | 500 | 27 | 4.0 | 3.5 | **3.4** | **3.4** | 4.1 | 3.8 | 5.2 | 4.7 |
| **worst** | | | 2340 | 151 | **5.8** | 63 | 15 | 9.0 | 1187 | 96 | 23 | 135 |
| **needs** | | | K_a+V_d | f_u+V_d | K_a | struct | struct | struct | f_u+V_d | f_u+V_d+T | K_a+V_d+T | nothing |

**(4)** binding only · **M1a** measured $f_u$, $T=1$ · **(6)** regression on
$\log K_a$ · **Q:** QSAR on chain length, with a quadratic term and a
head-group term added · **M1c** $T$ from chain length · **M1b** measured
$f_u$, $T$ fitted · **M1d** $K_a$-derived $f_u$, $T$ fitted · **NULL** the
geometric mean half-life, no chemistry at all.

![Fold error by compound and method](../figures/halflife_method_heatmap.png)

![Predicted against measured, one panel per method](../figures/halflife_method_scatter.png)

### What the comparison says

**The null is strong, and three methods lose to it.** Predicting a constant
scores 4.7-fold. M1d (5.2×) and both unfitted mechanistic models are worse.
Six of these nine compounds have half-lives between 150 and 2011 days, so a
constant is a genuinely good baseline on this set, and any claim of predictive
skill has to clear it.

**Read the worst-case column, not the median.** The null fails only at the
extremes — 135× on PFBA, 1.1× on PFDoDA — so a method earns its place by
handling the ends. On that column the order changes completely: **(6) at 5.8×
and Q:+head at 9.0× are the only methods that are never badly wrong**, while
M1c reaches 1187× and M1b 96×.

**PFDoDA breaks the mechanistic models.** It is the one compound with $T>1$,
and M1c, which infers $T$ from chain length, extrapolates straight past it.
The 2.2-fold previously quoted for M1b was on four long-chain compounds
*excluding* PFDoDA; across all nine it is 3.8-fold.

**Binding alone (4) is last by two orders of magnitude.** Supplying a measured
$f_u$ (M1a) recovers only part of the gap. Everything that works does so by
supplying $T$ or by calibrating against half-lives directly.

### Does the QSAR work?

Yes, better than any mechanistic model here, and on less information.

Chain length alone gives a 3.5-fold median but a 63-fold miss on PFBA. Adding
a quadratic term halves the worst case to 15×, and adding a head-group term
brings it to **9.0× worst, 3.4× median** — matching the best mechanistic model
on median and beating all of them on the tail, while needing **only the
structure**. Every other method requires a measured $V_d$, an $f_u$, or a
$K_a$ first.

**Two cautions that stop this being a recommendation to use it blindly.**

*The fits are thin.* Four parameters on nine compounds is two observations per
parameter. Refitting leave-one-out moves the intercept across a range of 2.1
log units and the chain-length slope across 0.44 — the coefficients are not
stable, and the good LOO scores come partly from intercept and slope
compensating for each other. The model is interpolating a smooth trend in a
small set, not measuring a chain-length mechanism.

*It cannot leave this series.* The QSAR is fitted on C4–C12 straight-chain
PFCA/PFSA. It has no term that would carry to a fluorotelomer, an ether or a
sulfonamide, and nothing in it transfers across species, because it never
represents filtration, binding or reabsorption at all. It predicts human
half-lives for compounds like the ones it was fitted on, and says nothing
about why.

## What the sixteen equations establish

1. **Binding alone gives days; the measurements are years.** Equation (4) with
   no fitted parameter returns 0.98 days against 327 measured. The 700-fold
   disagreement between albumin studies is irrelevant beside a 2000-fold miss.
2. **The tubule is the missing term, and it is a residual.** Supplying
   $\hat{T}$ moves the prediction from 62-fold to 2-fold. Nothing in the
   binding chemistry does that.
3. **Binding-derived and measured $f_u$ are interchangeable** once $T$ is
   fitted — 2.1× against 2.2×. That is the one positive result, and it is a
   statement about what binding *cannot* add, not what it can.
4. **Stoichiometry is unrecoverable** by algebra (10), with an exact residual
   (10b) that the data confirm to 1.3%.
5. **$V_d$ must stay measured.** The coupling to tissue binding is real in sign
   and useless in magnitude, losing to a constant.
6. **Globulin is a one-compound correction**, and the crossover reported
   earlier was a cross-study artefact.
7. **The loading gap is real, consistent and only partly explainable.** 15 of
   16 compounds, median −0.473 per decade; (14) explains 36% of it exactly and
   the rest is beyond this binding model.

**The ceiling.** Replacing a measured unbound fraction with one computed from
albumin binding moves the prediction 2.2× → 2.1×. Supplying a tubular factor
moves it 62× → 2×. The binding side is not what limits this model, and none of
the refinements above changes that.
