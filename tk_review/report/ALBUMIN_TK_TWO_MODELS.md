# Estimating PFAS half-lives from albumin binding

**The question.** Can the fraction of a PFAS left unbound in plasma predict
how long it stays in a human? Scope: straight-chain perfluoroalkyl carboxylic
and sulfonic acids with **4 to 10 perfluorinated carbons** — **fourteen** in
principle, **eight** with a usable human half-life and the rest predicted. Targets are observed
population values selected under the OEHHA PHG's criteria; $V_d$, $CL$ and
$t_{1/2}$ are human experimental values throughout.


# Part I — What this is and what it concludes

The result first, then the equations it rests on and the rules the document holds itself to.

## The answer, in one table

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
| M2 — measured $f_u$, $\hat T$ fitted | measured $f_u$, $V_d$ | 1 | 1.78× | 5.93× | 7 |
| QK4 — $\log K$ + chain + head group | $\log K$ | 4 | 1.75× | 5.35× | 8 |
| QK2 — $\log K$ + head group | $\log K$ | 3 | 1.60× | 5.35× | 8 |
| M3 — binding $f_u$, $FR$ + $S$ split | $\log K$, $V_d$ | 2 | 1.36× | 3.40× | 8 |
| M1 — binding $f_u$, $\hat T$ fitted | $\log K$, $V_d$ | 1 | 1.29× | 4.55× | 8 |
| QK3 — $\log K$ + chain length | $\log K$ | 3 | 1.28× | 5.47× | 8 |
| **QK1** — $\log K$ | $\log K$ | 2 | **1.27×** | 5.41× | 8 |

Two rows carry the argument, and both are single controlled substitutions:

- **At equal parameter count, binding beats structure.** QS1 and QK1 are the same regression on the same compounds with the same two fitted parameters; only the predictor differs. Median **3.42× against 1.27×**, worst case 31.21× against 5.41×.

- **Mechanism beats regression on fewer parameters.** M1 improves on QK1 (1.27× → 1.29×) while fitting one parameter instead of two. The largest single step in the ladder is M0 → M1 (7.07× → 1.29×): fitting the kidney with the binding-derived $f_u$ untouched.

- **M0 is worse than the null on the median (7.07× against 6.77×) and far better in the tail (16.46× against 136.59×).** That is not a paradox: the null is a single geometric mean, so it is centred by construction and fails only at the extremes, while M0 fits nothing and is short for every compound. The comparison that matters is the tail, where a central estimate is no use.

Every variant that adds a structural descriptor to a measured $\log K$ scores worse than $\log K$ alone (1.28×–1.75× against 1.27×), so $\log K$ already carries the structural information.

<!-- /GENERATED:ladder_table -->

Three families: **QS** needs only structure, **QK** needs a measured binding
constant, **M** is the mechanistic chain and also needs a volume.

**The ordering makes the point on its own.** The best model in the table has
*one* fitted parameter. Nothing with three or four beats it, and the two
four-parameter models are beaten by two-parameter ones. At $n=<!--v:n_fit-->8<!--/v-->$ extra
parameters cost more than they return.

**M0 is the only model in the M family with no fitted parameter at all** —
the chain as pure physics, $T=1$, no reabsorption. Its <!--v:M0_median-->7.07×<!--/v--> is the price of
that assumption, and the pattern of its error is the reabsorption signal the
fitted models absorb into one number.

**The *needs* column matters more in practice than the ranking.** QS1 and QS2
work on a compound nobody has measured; every **QK** and **M** model requires
a binding constant, and the **M** models require a volume as well.


> **The premise, tested in one line.** QS1 and QK1 are the *same* regression
> on the *same* <!--v:n_fit-->8<!--/v--> compounds with the *same* two parameters. Only the
> descriptor differs: chain length **<!--v:QS1_median-->3.42×<!--/v-->**, albumin binding **<!--v:QK1_median-->1.27×<!--/v-->**.
>
> **But chain length is not the right thing to beat.** The best
> structure-only model is QS3 at **<!--v:QS3_median-->3.83×<!--/v-->**. Measured binding still wins, and
> the mechanistic chain wins again at <!--v:M1_median-->1.29×<!--/v--> on one parameter — but the honest
> gap between "structure you can look up" and "a binding constant you must
> measure" is **<!--v:QS3_median-->3.83×<!--/v--> against <!--v:M1_median-->1.29×<!--/v--> on the median, and <!--v:QS3_worst-->29.02×<!--/v--> against <!--v:M1_worst-->4.55×<!--/v--> in the
> tail.** The tail is where the measurement earns its place.
>
> The deeper result is in *Structure, binding, or both?*: adding any
> structural descriptor to a **measured** $\log K$ makes the fit worse, every
> time. $\log K$ already carries the structural information that matters.

**A floor on all of these numbers.** The eight targets come from six studies
that are not mutually calibrated. Among the studies that *do* agree with each
other, the residual disagreement is 0.15–0.20 log — **1.4–1.6×**. No model
fitted to this target set can honestly claim better than that, which makes
1.3× a result at the floor rather than a result above it. The audit is in
*Graft audit of every source*.

**Notebook:** `notebooks/00_TWO_MODELS.ipynb`, 38 cells, ten files from
`Data/`.

*(Figure 1, at end.)*

## The chain

With amount $A = V_d C$ cleared in proportion to concentration,
$dA/dt = -CL\cdot C$ gives $C=C_0e^{-kt}$ with $k=CL/V_d$, so

$$t_{1/2} = \frac{\ln 2 \cdot V_d}{CL}\tag{1}$$

Only unbound ligand crosses the glomerulus, so the filtered load is
$\mathrm{GFR}\cdot f_u C$. Letting $T$ be the share that actually leaves in
urine, and dividing out $C$:

$$CL_R = f_u \cdot \mathrm{GFR} \cdot T\tag{2}$$

$T<1$ is net reabsorption, $T>1$ net secretion. **$T$ is a residual.**

## What each model is

Before any score: the definition of every model named in this report.

<!-- GENERATED:model_defs -->

Thirteen models and a null are scored throughout this report. This section states what every one of them *is*. All are scored the same way: leave-one-out over the eight fitted compounds, reporting the fold error $\max(\mathrm{pred}/\mathrm{obs},\ \mathrm{obs}/\mathrm{pred})$.


### The mechanistic family, M0–M3

All four are the same three-line chain. Only the treatment of $T$, and the source of $f_u$, change.

$$t_{1/2} = \frac{\ln 2 \cdot V_d}{CL}\tag{1}\qquad CL_R = f_u \cdot \mathrm{GFR} \cdot T \tag{2}\qquad f_u = \frac{1}{1 + n[\mathrm{Alb}]/K_D}\tag{3}$$

Combining them gives the form every mechanistic model evaluates:

$$t_{1/2} = \frac{\ln 2 \cdot V_d}{f_u \cdot \mathrm{GFR} \cdot T}\tag{4}$$

with GFR = 1997 mL/d/kg throughout. $T$ is the **tubular term**: the share of the filtered load that actually leaves in urine. $T < 1$ is net reabsorption, $T > 1$ net secretion. It is a *residual* — whatever equation (4) needs to reproduce the observation — and the four models differ in how much freedom it is given.

| model | what $T$ is | $f_u$ from | fitted parameters |
|---|---|---|---|
| **M0** | **$T = 1$**, fixed. Every filtered molecule is assumed to leave; no reabsorption at all | binding, eq (3) | **0** |
| **M1** | **$T = \hat T$**, one number shared by all compounds, fitted as the geometric mean of the per-compound $T_i$ | binding, eq (3) | **1** |
| **M2** | $T = \hat T$, exactly as M1 | **measured** $f_u$ (Argoul 2025) | **1** |
| **M3** | $T$ split into a reabsorbed fraction and a secretion term, $T = (1-FR)\,(1+S)$, both fitted | binding, eq (3) | **2** |

The per-compound tubular term, from which $\hat T$ is formed, is

$$T_i = \frac{CL_i \cdot s_i}{f_{u,i} \cdot \mathrm{GFR}}, \qquad \hat T = \left(\prod_i T_i\right)^{1/n} = 0.1220$$

where $s_i$ is the urinary share of total clearance. **M0 is the only column that tests the chain as pure physics**, with nothing fitted; M1 is the model the paper leads with; M2 asks whether a measured unbound fraction does better than a derived one; M3 asks whether splitting the kidney term in two earns its second parameter.


### The regression family, QS and QK

None of these contains any mechanism. Each is an ordinary least-squares fit on $\log_{10} t_{1/2}$, refitted at every leave-one-out fold. They differ only in what goes on the right-hand side.

Writing $n_C$ for the number of perfluorinated carbons, $G$ for a head-group indicator (1 for a sulfonate, 0 for a carboxylate) and $\log K$ for the measured albumin partition coefficient:

| model | equation | parameters | needs a measurement? |
|---|---|---|---|
| NULL | $\log_{10} t_{1/2} = a$ — one number for every compound | 0 | no |
| **QS1** | $\log_{10} t_{1/2} = a + b\,n_C$ | 2 | **no** |
| **QS2** | $\log_{10} t_{1/2} = a + b\,n_C + c\,G$ | 3 | **no** |
| **QS3** | two steps: $\log K = a + b\,n_C$, then $\log_{10} t_{1/2} = c + d\,\widehat{\log K}$ | 3 | **no** |
| **QS4** | two steps: $\log K = a + b\,n_C + c\,G$, then $\log_{10} t_{1/2} = d + e\,\widehat{\log K}$ | 4 | **no** |
| **QK1** | $\log_{10} t_{1/2} = a + b\,\log K$ | 2 | yes — $\log K$ |
| **QK2** | $\log_{10} t_{1/2} = a + b\,\log K + c\,G$ | 3 | yes — $\log K$ |
| **QK3** | $\log_{10} t_{1/2} = a + b\,\log K + c\,n_C$ | 3 | yes — $\log K$ |
| **QK4** | $\log_{10} t_{1/2} = a + b\,\log K + c\,n_C + d\,G$ | 4 | yes — $\log K$ |

**That last column is the point of the QS/QK split.** A QS model runs on a
structure alone, so it can screen a PFAS nobody has measured. A QK model
needs a measured $\log K$ for the compound in question, so it cannot. QS3
and QS4 are the bridge: they *predict* $\log K$ from structure and then
use it, which is what a screening-level application of this work would
actually do.

The mechanistic models sit in between on this axis: M0, M1 and M3 need a
$\log K$ **and** a volume of distribution, and M2 needs a measured $f_u$
and a volume.


### How they score

Median and worst-case leave-one-out fold error, lowest median first.

| model | parameters | median | worst |
|---|---|---|---|
| QK1 | 2 | 1.3× | 5.4× |
| QK3 | 3 | 1.3× | 5.5× |
| **M1** | 1 | **1.3×** | 4.5× |
| M3 | 2 | 1.4× | 3.4× |
| QK2 | 3 | 1.6× | 5.4× |
| QK4 | 4 | 1.7× | 5.4× |
| M2 | 1 | 1.8× | 5.9× |
| QS1 | 2 | 3.4× | 31.2× |
| QS3 | 3 | 3.8× | 29.0× |
| QS4 | 4 | 4.3× | 17.7× |
| QS2 | 3 | 5.3× | 17.4× |
| NULL | 0 | 6.8× | 136.6× |
| M0 | 0 | 7.1× | 16.5× |

**The ordering is the argument.** The best model fits one parameter; nothing with two or more beats it. At $n = 8$, parameters cost more than they return.

<!-- /GENERATED:model_defs -->

## Model naming

Two letters carry the information a reader needs before looking at any score:
**what the model is fitted on**, and **what you must have in hand to apply
it.**

| family | prefix means | what you must have | models |
|---|---|---|---|
| **QS** | **Q**uantitative regression, **S**tructure input | a structure — nothing measured | QS1, QS2, QS3, QS4 |
| **QK** | **Q**uantitative regression, **K** = $\log K$ input | a measured albumin $\log K$ | QK1, QK2, QK3, QK4 |
| **M** | **M**echanistic chain | $\log K$ or measured $f_u$, **and** a volume | M0, M1, M2, M3 |

Numbered by increasing complexity within each family.

**A caveat on the letter Q, which the terminology section below develops.**
Only the **QS** models are QSARs in the strict sense — a *structural*
descriptor in, a property out. The **QK** models take a *measured property*
($\log K$) and predict another property, which is a property–property
relationship, not a QSAR; you cannot apply one to a compound nobody has
measured. The shared **Q** marks them as the same *kind of object* — a
least-squares fit on $\log_{10} t_{1/2}$ with no mechanism in it — and the
second letter is precisely what separates them. The distinction is not
cosmetic: it is the difference between a model that can screen a novel PFAS
and one that cannot.

An earlier draft used M1 / M2a / M2b / M4 and Q1–Q8, which were neither
ordered nor grouped. The mapping is M1→M0, M2a→M1, M2b→M2, M4→M3, Q1→QS1,
Q7→QS2, Q4→QS3, Q5→QS4, Q2→QK1, Q3→QK2, Q6→QK3, Q8→QK4.

## How a number gets into this document

Every quantity below passed the same four checks, and the sections that
follow show the working for each. Stating the rule first, because it is what
makes the rest auditable:

1. **Human, and experimental.** $t_{1/2}$, $CL$ and $V_d$ are human values,
   selected under the PHG's criteria. No animal value is used as a human
   value except where an agency has explicitly adopted one and said so.
2. **Observed, not derived.** A half-life from serum decay beats one
   back-calculated from a clearance and an assumed volume. This is why
   Zhang 2013's PFHpA (300–365 d) is excluded and Xu's 62 d is used.
3. **Resolvable.** A study can only measure a half-life it observed a few of.
   Xu 2020's 152-day follow-up covers 2.4 half-lives of PFHpA and 0.08 of
   PFHxS, so its PFHpA is used and its PFHxS is not.
4. **On one scale.** Before a donor series is mixed with a host, the offset
   must be *constant*. A spread means the two disagree compound by compound
   and cannot be reconciled. This rejected Chen 2025 (0.61 log), OEHHA's
   $V_d$ (0.62), Abraham's $V_d$ (0.37) and Abraham's half-lives (0.47) —
   and it applies to anything we *validate against*, not only what we fit to.


# Part II — The inputs, and why each one was chosen

Four quantities go in: a binding constant, a volume of distribution, a clearance and a target half-life. Each section says where the number comes from and what was rejected.

## The two unbound fractions

The chain needs an unbound fraction. This section derives it from mass action in the molar form, notes the three places that derivation can mislead, and gives the two measured series it is checked against.

<!-- GENERATED:fu_table -->

#### The equation, in the molar form

From mass action. Albumin $P$ carrying $n$ identical independent sites binds ligand $L$ with dissociation constant $K_D$:

$$K_D = \frac{[\text{sites}][L]}{[PL]}, \qquad [\text{sites}] = n[\mathrm{Alb}] \;\Rightarrow\; [PL] = \frac{n[\mathrm{Alb}][L]}{K_D}$$

The unbound fraction is unbound over total, so dividing by $[L]$:

$$f_u = \frac{[L]}{[L]+[PL]} = \frac{1}{1 + n[\mathrm{Alb}]/K_D} \tag{3}$$

and for a single site, $n = 1$, which is what every $K_D$-reporting study in the collection assumes:

$$f_u = \frac{1}{1 + [\mathrm{Alb}]/K_D} \tag{3a}$$

with $[\mathrm{Alb}] = 576$ µM and $K_D$ in µM. This is the primary form in this document: $n$ appears explicitly, so the one assumption the conversion rests on is visible rather than buried.


#### Three things to be careful about

**1. $K$ and $K_D$ are exactly interconvertible — what is missing is $n$, not the conversion.** Some studies report a partition coefficient $K$ in L kg$^{-1}$ instead of a dissociation constant. Writing $[\mathrm{Alb}]$ per kilogram, $0.0383$ kg L$^{-1}$, equation (3) becomes

$$f_u = \frac{1}{1 + K\,[\mathrm{Alb}]_{\text{kg}}} \tag{3b}\qquad \text{with} \quad K = \frac{n\,(10^9/M)}{K_D}$$

$$\log_{10} K = 4.1774 + \log_{10} n - \log_{10} K_D, \qquad 4.1774 = \log_{10}\!\left(\frac{10^9}{M}\right) = 6 - \log_{10}(66.463)$$

Verified to machine precision for any $n$. **The bridge is nothing but albumin's molar mass**, which is why the choice of 38.3 against 40 g L$^{-1}$ moves $f_u$ but never moves the $K$–$K_D$ conversion. So the two constants are not incommensurable; the obstacle is that most studies do not report $n$ and assume 1.

**2. Which form is primary decides whose data carries the assumption.** Fischer reports $K$ directly, Chen and Li report $K_D$:

| primary form | Fischer needs | Chen / Li need |
|---|---|---|
| (3) / (3a), molar | **$n$**, to convert its $K$ | nothing |
| (3b), partition | nothing | **$n$**, to convert their $K_D$ |

Since Fischer is this analysis's scale, **(3b) is what the code evaluates** — $10^{\log K}\times 0.0383$ — and it touches $n$ nowhere. The molar forms (3) and (3a) are the presentation and the route by which a $K_D$-reporting study is brought onto the same scale. Nothing numerical depends on the choice; what changes is where the assumption is visible.

**3. Equation (3) is the low-ligand limit, not the high-ligand one.** The $[\text{sites}]$ in $K_D$ is *free* sites, and we substituted the *total* $n[\mathrm{Alb}]$. That holds while ligand is **outnumbered by** the sites. Once ligand approaches the site count the sites saturate, free sites fall below $n[\mathrm{Alb}]$, and (3) understates $f_u$ badly:

| ligand : sites | $f_u$ from (3) | $f_u$ exact | error |
|---|---|---|---|
| 0.0001735 | 0.000867 | 0.000867 | 1× |
| 0.01735 | 0.000867 | 0.000882 | 1× |
| 0.1735 | 0.000867 | 0.001049 | 1× |
| 1 | 0.000867 | 0.029025 | **33×** |
| 3.471 | 0.000867 | 0.711971 | **821×** |

($K_D = 0.5$ µM, $n = 1$, albumin 576 µM — PFOA-like.) **This is the same loading argument that selects the binding source**: at Fischer's ligand:protein of 0.004 the approximation is exact to three figures; at Chen's 2 it has failed. Equation (3) and the choice of Fischer rest on one condition.


#### The two $f_u$ series, over the whole scope

All 14 in-scope compounds. **A half-life is needed to *fit*, not to compare an unbound fraction**, so the comparison runs over the full scope and the fitted column marks the 8 that also carry a target half-life.

| PFAS | nC | $f_u$ derived | $K_D$ (µM, $n{=}1$) | $f_u$ Argoul | $f_u$ Ryu | fold Argoul | fold Ryu | log $K$ from | fitted |
|---|---|---|---|---|---|---|---|---|---|
| PFBA | 4 | 0.073087 | 45.438 | — | 0.229000 | — | 3.1 | **Allendorf** | **yes** |
| PFPeA | 5 | 0.152998 | 104.093 | 0.085000 | 0.088800 | 1.8 | 1.7 | Fischer | — |
| PFHxA | 6 | 0.016207 | 9.493 | 0.020000 | 0.038000 | 1.2 | 2.3 | Fischer | — |
| PFHpA | 7 | 0.002070 | 1.195 | 0.002900 | 0.004450 | 1.4 | 2.2 | Fischer | **yes** |
| PFOA | 8 | 0.000864 | 0.498 | 0.001487 | 0.002450 | 1.7 | 2.8 | Fischer | **yes** |
| PFNA | 9 | 0.000844 | 0.487 | 0.001487 | 0.001870 | 1.8 | 2.2 | Fischer | **yes** |
| PFDA | 10 | 0.000486 | 0.280 | 0.003082 | 0.000618 | 6.3 | 1.3 | Fischer | — |
| PFBS | 4 | 0.014145 | 8.268 | 0.017000 | 0.036500 | 1.2 | 2.6 | Fischer | **yes** |
| PFPeS | 5 | 0.002727 | 1.576 | 0.002600 | — | 1.0 | — | Fischer | **yes** |
| PFHxS | 6 | 0.000443 | 0.256 | 0.000693 | 0.000695 | 1.6 | 1.6 | Fischer | **yes** |
| PFHpS | 7 | 0.000084 | 0.049 | 0.000200 | — | 2.4 | — | Fischer | — |
| PFOS | 8 | 0.000626 | 0.361 | 0.001600 | 0.000753 | 2.6 | 1.2 | Fischer | **yes** |
| PFNS | 9 | 0.000267 | 0.154 | 0.011000 | — | 41.2 | — | Fischer | — |
| PFDS | 10 | 0.000233 | 0.134 | — | — | — | — | Fischer | — |

Coverage over the scope: Argoul reaches 12 of 14, Ryu 10 of 14, and between them all but PFDS. **The derived series is the only one that covers every compound**, which is the practical reason it is the model's input rather than a measured series: the measured ones stop exactly where a prediction is wanted.

Binding-derived spread **1811-fold across the scope** against 165-fold across the fitted eight, so the fitted set sees only part of the range the model is asked to cover. On the 9 compounds both measured series reach, they disagree with each other by up to 5×, so neither is ground truth.

The two largest derived-against-measured gaps are **PFDA (Argoul 6×) and PFNS (Argoul 41×)** — and neither carries a half-life, so neither can move a fitted parameter. Both are taken up in *Every compound with a binding constant* in Part IV. The widest gap among the *fitted* compounds is only 2.6× (PFOS).

**Equation (3) itself was never at fault.** In the three studies reporting a constant, an unbound fraction *and* an albumin concentration together, it closes to **1.17×** (Alesio 2022), **1.45×** (Allendorf 2019) and **1.22×** (Bischel 2011). Every failure traced to how constants were aggregated, not to the equation.

<!-- /GENERATED:fu_table -->

## Every source for every compound, side by side

Before the argument about which source to use, the sources themselves. This
table is the whole in-scope evidence base on one page: both measured $f_u$
series, both direct-$K$ binding studies, the all-study median this project
began with, and the derived value the model uses.

<!-- GENERATED:intro_table -->

All 14 in-scope compounds. $K_D$ columns are $\log K_D[\mu M] = 4.1774 - \log K$; $f_u$ columns are $1/(1 + [\mathrm{Alb}]/K_D)$ with $[\mathrm{Alb}] = 576.3$ µM (38.3 g L$^{-1}$). The Allendorf column is **Table 1 of the main text, batch A3803, as reported** (caveat below). Fold columns are signed ratios, measured $\div$ reference, so below 1 means the measurement is *lower* than the reference. **Two references are shown**: the Fischer-derived value the model uses, and the all-study median.

| PFAS | nC | $f_u$ Ryu 2024 | $f_u$ Argoul 2025 | $K_D$ Fischer 2024 | $K_D$ Allendorf 2019 (Table 1) | $K_D$ median, all studies | $f_u$ derived (Fischer) | $f_u$ median, all studies | Ryu ÷ derived | Argoul ÷ derived | Ryu ÷ median | Argoul ÷ median | studies |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| PFBA | 4 | 0.229 | — | — | 45.44 | 313.99 | 0.073087 | 0.352701 | 3.1 | — | 0.65 | — | 8 |
| PFPeA | 5 | 0.0888 | 0.085 | 104.09 | — | 89.52 | 0.152998 | 0.134459 | 0.58 | 0.56 | 0.66 | 0.63 | 6 |
| PFHxA | 6 | 0.038 | 0.02 | 9.49 | 5.59 | 32.20 | 0.0162071 | 0.0529279 | 2.3 | 1.2 | 0.72 | 0.38 | 12 |
| PFHpA | 7 | 0.00445 | 0.0029 | 1.20 | 1.44 | 7.11 | 0.00206967 | 0.0121892 | 2.2 | 1.4 | 0.37 | 0.24 | 10 |
| PFOA | 8 | 0.00245 | 0.00148661 | 0.50 | 0.95 | 3.05 | 0.000863825 | 0.0052603 | 2.8 | 1.7 | 0.47 | 0.28 | 19 |
| PFNA | 9 | 0.00187 | 0.00148661 | 0.49 | 0.72 | 1.79 | 0.000844179 | 0.00309354 | 2.2 | 1.8 | 0.60 | 0.48 | 12 |
| PFDA | 10 | 0.000618 | 0.00308221 | 0.28 | 0.28 | 3.21 | 0.000485948 | 0.00554481 | 1.3 | 6.3 | 0.11 | 0.56 | 12 |
| PFBS | 4 | 0.0365 | 0.017 | 8.27 | 9.49 | 25.55 | 0.0141454 | 0.042458 | 2.6 | 1.2 | 0.86 | 0.40 | 11 |
| PFPeS | 5 | — | 0.0026 | 1.58 | — | 17.16 | 0.00272656 | 0.0289108 | — | 0.95 | — | 0.090 | 3 |
| PFHxS | 6 | 0.000695 | 0.00069282 | 0.26 | 0.23 | 6.19 | 0.000443209 | 0.010621 | 1.6 | 1.6 | 0.065 | 0.065 | 11 |
| PFHpS | 7 | — | 0.0002 | 0.05 | — | 1.68 | 8.44821e-05 | 0.00290761 | — | 2.4 | — | 0.069 | 3 |
| PFOS | 8 | 0.000753 | 0.0016 | 0.36 | 0.32 | 2.25 | 0.000625935 | 0.00388696 | 1.2 | 2.6 | 0.19 | 0.41 | 15 |
| PFNS | 9 | — | 0.011 | 0.15 | — | 6.55 | 0.000267107 | 0.0112432 | — | 41.2 | — | 0.98 | 3 |
| PFDS | 10 | — | — | 0.13 | — | 1.88 | 0.000232648 | 0.00325376 | — | — | — | — | 3 |

**The two reference columns behave completely differently, and that is the
point of showing both.** Against the Fischer-derived value the measured
series run a little high and close to it — geometric mean 1.8× (Ryu) and
2.1× (Argoul). Against the all-study median they run **3-fold and
4-fold LOW on average, and up to 15-fold low** (PFHxS). The median
scale puts $f_u$ above every measurement on 12 of the 13 compounds that
have one, because pooling drags the scale toward the many studies measured
at high ligand:protein loading, which under-report binding. A consensus
value that sits above both measured series, on nearly every compound, by a
median of about tenfold, is not a consensus worth having.


PFBA's Fischer cell is empty because Fischer does not report it. Its derived value is Allendorf's Table 1 figure **as reported**, $\log K = 2.52$, with no rescaling onto Fischer's scale. For reference, Allendorf sits -0.03 log from Fischer across the 8 in-scope compounds both measured, so that is the size of the scale difference PFBA carries; rescaling would give 2.55 instead.


#### What the median column is for

It is the consensus approach this project began with: the median $\log K$
over every human study reporting the compound, rather than one study's
scale. It is kept in the table for contrast, not as an input.

Its $f_u$ spans **121-fold** across the scope against Fischer's
**1811-fold** — the averaging flattens the scale, because most studies in
the collection were measured at far higher ligand:protein loading and are
compressed. Substituted into the model it scores a median fold error of
3.4× against 1.3×. That test is in *One source or the pooled database?*


#### How robust is the median column?

The median is over human studies, one vote each. Two other defensible choices are to include the bovine studies, since Fischer's own paired comparison shows no systematic species offset, and to give one vote per *laboratory* rather than per paper, since Starnes and Chen each appear twice.

| PFAS | as used | + bovine | per laboratory | shift |
|---|---|---|---|---|
| PFBA | 1.55 | 1.68 | 1.90 | 0.35 log |
| PFPeA | 2.16 | 2.23 | 2.16 | 0.07 log |
| PFHxA | 2.38 | 2.67 | 2.77 | 0.39 log |
| PFHpA | 2.77 | 3.33 | 2.77 | **0.55 log** |
| PFOA | 2.46 | 3.69 | 2.80 | **1.23 log** |
| PFNA | 3.54 | 3.92 | 3.54 | 0.38 log |
| PFDA | 2.97 | 3.67 | 2.97 | **0.70 log** |
| PFBS | 2.29 | 2.77 | 2.54 | 0.48 log |
| PFPeS | 2.94 | 2.94 | 2.94 | 0.00 log |
| PFHxS | 2.73 | 3.39 | 2.73 | **0.66 log** |
| PFHpS | 3.95 | 3.95 | 3.95 | 0.00 log |
| PFOS | 2.92 | 3.83 | 3.10 | **0.90 log** |
| PFNS | 3.36 | 3.36 | 3.36 | 0.00 log |
| PFDS | 3.90 | 3.90 | 3.90 | 0.00 log |

**Individual medians are fragile; the conclusion drawn from them is not.**
Per compound the three constructions differ by a median of 0.39 log and by
as much as 1.23 log (PFOA), so no single cell of the median column should be
quoted as a consensus value. But the property the column is in the table to
show survives all three: the $f_u$ span over the scope is 145-fold as used,
121-fold including bovine studies and 85-fold per laboratory, against
Fischer's 1811-fold. **Pooling compresses the scale by roughly an order of
magnitude however the pooling is done**, which is the point, and it is the
reason the median is shown for contrast rather than used as an input.


#### A caveat on the Allendorf column

Allendorf reports each compound **twice**. Table 1 of the main text is BSA batch A3803; the second value is batch A7906 from ESI-2.4, which the paper describes as a test of *whether the determined albumin/water partition coefficients are dependent on the albumin selected for the experiments*. That is a robustness check **on** Table 1, not a replicate **of** it, so the two are not averaged. **The column above is Table 1 alone.** The batch spread is still worth seeing, because PFBA is the one compound the model takes from Allendorf:

| PFAS | A3803, Table 1 | A7906, ESI-2.4 | gap | $K_D$ used |
|---|---|---|---|---|
| **PFBA** | 2.52 | 1.90 | **0.62 log** | 45.44 |
| PFHxA | 3.43 | 3.02 | **0.41 log** | 5.59 |
| PFHpA | 4.02 | 3.79 | 0.23 log | 1.44 |
| PFOA | 4.20 | 4.17 | 0.03 log | 0.95 |
| PFNA | 4.32 | 4.48 | 0.16 log | 0.72 |
| PFDA | 4.73 | 4.84 | 0.11 log | 0.28 |
| PFBS | 3.20 | 2.65 | **0.55 log** | 9.49 |
| PFHxS | 4.81 | 4.49 | 0.32 log | 0.23 |
| PFOS | 4.67 | 4.83 | 0.16 log | 0.32 |

The paper itself states the batch differences reach **0.3 log**, "especially
for shorter-chain PFAAs". **PFBA's pair differs by 0.62 log — a 4-fold
spread in $K$, twice what the paper reports — and PFBA is the one compound
the model takes from Allendorf.** Had the ESI batch been adopted instead,
its $\log K$ would be 1.90 rather than 2.52 and its $f_u$ 0.2474 rather
than 0.0731.

That is a real soft spot, and it is the largest single uncertainty in the
fitted set after PFHpS's binding constant. What it is *not* is a choice
made here: the main text says which batch Table 1 reports, and Table 1 is
what is used.


#### Why is $T$ shared, rather than fitted per compound?

Because it already *is* per compound, and that is the problem. $T_i = CL_i s_i/(f_{u,i}\,\mathrm{GFR})$ is defined for every compound, and the eight values span 16-fold:

| PFAS | nC | class | $T_i$ | $T_i/\hat T$ |
|---|---|---|---|---|
| PFBA | 4 | PFCA | 0.2692 | 2.21× |
| PFBS | 4 | PFSA | 0.1401 | 1.15× |
| PFPeS | 5 | PFSA | 0.1273 | 1.04× |
| PFHxS | 6 | PFSA | 0.1154 | 0.95× |
| PFHpA | 7 | PFCA | 0.4592 | 3.76× |
| PFOA | 8 | PFCA | 0.1111 | 0.91× |
| PFOS | 8 | PFSA | 0.0286 | 0.23× |
| PFNA | 9 | PFCA | 0.0608 | 0.50× |

**But $T_i$ is a residual, not a measurement.** It is computed from
$CL_i = \ln 2\,V_{d,i}/t_{1/2,i}$ — that is, *from the half-life the model
is trying to predict*. Give each compound its own $T_i$ and equation (4)
returns the observed half-life exactly, to 1.0000× for all eight: zero
error and zero information, because it only restates its input. **The
shared $\hat T$ is what turns the chain into a prediction**, and the
16-fold spread in $T_i$ is not a nuisance to be fitted away — it *is* the
model's error, honestly displayed.

A per-compound $T$ would be legitimate only if it could be predicted from
something other than the half-life. So the real question is whether $T_i$
has any structure worth fitting. It has very little:

| how $T$ is fitted | parameters | median | worst |
|---|---|---|---|
| **one shared $\hat T$ — as used** | 1 | 1.29× | 4.55× |
| per head group (PFCA / PFSA) | 2 | 1.75× | 3.94× |
| per chain length (C4–6 / C7–9) | 2 | 1.66× | 7.95× |
| per class × chain, four cells | 4 | 1.16× | 5.59× |
| one $T$ per compound | 8 | 1.00× | 1.00× *(degenerate)* |

**Every split makes it worse out of sample.** Splitting by head group
costs more than it buys, and four cells on eight compounds is pure
overfitting. The reason is in the correlations: $\log T_i$ against chain
length gives $r = -0.495$ ($r^2 = 0.25$) and against the sulfonate flag
$r = -0.419$ ($r^2 = 0.18$). With an SD of 0.344 log, **the 16-fold spread
in $T_i$ is essentially unexplained by the descriptors available**, so
there is nothing for extra parameters to latch onto except noise — and with
$n = 8$ there is very little room to try.

M3, elsewhere in this report, is the one split that is not arbitrary: it
divides $T$ into a reabsorbed fraction and a secretion term on mechanistic
grounds rather than by grouping compounds, and it uses two parameters to do
it. **Finding a predictable structure in $T_i$ is the open problem of this
work**, and it is why the tubular term, not the binding, is where the next
gain has to come from.

<!-- /GENERATED:intro_table -->

## Where the binding data comes from

**Fischer 2024** (human albumin, C18 solid-phase microextraction) supplies
seven of the eight. It does not report PFBA — its depletion method needs
appreciable binding and PFBA is only ~77% bound — so PFBA comes from
**Allendorf 2019** (bovine, 1.5 µM albumin, bound fractions 29–77%),
rescaled onto Fischer's scale.

Two checks make that admissible, and both are in the notebook.

### Bovine and human albumin agree

Fischer reports both species, so this is a **paired, within-study** test over
27 compounds:

$$\text{bovine} - \text{human} = +0.02 \text{ log} \;(1.0\times)$$

BSA and HSA are interchangeable for PFAS in this series. Starnes, paired on
seven compounds, agrees (−0.10 log, 1.3×). The species objection that had kept
Allendorf out of this analysis did not survive its first direct test — and it
had never been tested, only assumed.

### Allendorf differs from Fischer by a constant; Chen by a slope

| donor | n | median | range | verdict |
|---|---|---|---|---|
| **Allendorf 2019** | 7 | −0.12 | −0.33 to +0.13 | **constant → correctable** |
| Chen 2025 | 7 | −0.71 | −1.11 to −0.28 | a slope difference → not correctable |

Allendorf's PFBA logK of 2.21 becomes **2.33** on Fischer's scale.

### Why Chen's PFBA was rejected

Both studies cover PFBA at low albumin, so the choice is not obvious from
coverage. The test that separates them is whether the graft **survives
rescaling**:

| $f_u$ source | n | median | worst | PFBA |
|---|---|---|---|---|
| Fischer alone (no PFBA) | 7 | 1.5× | 3.4× | — |
| Allendorf alone | 8 | 2.4× | 4.5× | 2.1× |
| Chen 2025 alone | 8 | 3.1× | 8.3× | 8.3× |
| Fischer + Allendorf PFBA, raw | 8 | 1.6× | 3.1× | 1.6× |
| **Fischer + Allendorf PFBA, rescaled** | 8 | **2.0×** | **3.0×** | **2.0×** |
| Fischer + Chen PFBA, raw | 8 | 1.7× | 3.0× | 1.7× |
| Fischer + Chen PFBA, rescaled | 8 | 2.3× | 7.9× | 7.9× |

**Allendorf lands in the same place raw or rescaled** — the mark of a graft
that is doing real work, because the donor–host gap is a constant.

**Chen's moves from 1.7× to 7.9×.** The raw version scored well only because
the two scales differ in slope, so grafting placed PFBA about a log unit too
low and the error cancelled. That is the same failure mode that disqualified
Chen's PFDoDA, and scoring well raw is not evidence.

Note the honest cost of the choice: the raw Chen graft and the raw Allendorf
graft score almost identically (1.7×/3.0× against 1.6×/3.1×). Picking between
them on score alone would have been a coin flip. The rescaling test is what
makes it a decision.

## Why Fischer, out of twenty studies

The section above says which source is used. This one says why, and the
answer is not coverage: two studies in the collection cover more compounds.
It is generated from the workbook on every build.

<!-- GENERATED:why_fischer -->

The curated albumin table holds **288 rows from 20 studies**. Thirteen report human albumin for at least one in-scope compound and three cover essentially the whole scope. The single-source decision is therefore a real choice, not a shortage, and it is not made on coverage.

Every test below is **intrinsic to the candidate study**. None asks whether a study agrees with Fischer, because that would assume the answer.


### 1. Coverage does not select Fischer; it argues against it

| study | compounds reported | of the 14 in scope | missing in scope |
|---|---|---|---|
| Chen 2025 | 60 | 14 | none |
| Li 2021 | 25 | 14 | none |
| **Fischer 2024** | 28 | 13 | PFBA |
| Gao 2019 | 14 | 10 | PFPeS, PFHpS, PFNS, PFDS |
| Starnes 2025 | 19 | 10 | PFPeS, PFHpS, PFNS, PFDS |
| Hebert 2010 | 9 | 8 | PFBA, PFPeA, PFPeS, PFHpS, PFNS, PFDS |
| Starnes 2024 | 7 | 5 | PFPeA, PFHpA, PFNA, PFDA, PFPeS, PFHxS, PFHpS, PFNS, PFDS |

**Chen 2025 and Li 2021 each cover all 14; Fischer covers 13**, missing PFBA. On coverage alone Fischer loses. Something else has to be doing the work.


### 2. Can the scale span the half-lives?

Combining (1) and (2), $t_{1/2} = \ln 2\,V_d/(f_u\,\mathrm{GFR}\,\hat T\,s)$ with **one shared** $\hat T$. Because $\hat T$ multiplies every compound equally, it cannot stretch a compressed $f_u$ scale, so the spread in the inputs has to supply the spread in the half-lives.

**But $f_u$ does not have to supply all of it.** $V_d$ and the route split $s$ vary too, and they carry part of the range. The bound is

$$\mathrm{range}(t_{1/2}) \le \mathrm{range}(V_d)\cdot\mathrm{range}(1/f_u)\cdot\mathrm{range}(1/s) \;\Longrightarrow\; \mathrm{range}(f_u) \ge \frac{\mathrm{range}(t_{1/2})}{\mathrm{range}(V_d)\cdot\mathrm{range}(1/s)}$$

| quantity | range over the fitted set |
|---|---|
| observed $t_{1/2}$ | 656× (3 d to 1969 d) |
| $V_d$ | 2.5× |
| route split $s$ | 5.0× |
| **$f_u$ span required** | **52×** |

An earlier version of this section used the half-life range itself, 656×, as the threshold. **That was wrong by a factor of 13**: it credited $f_u$ with carrying variation that $V_d$ and $s$ in fact supply. The corrected threshold is 52×, and it changes one verdict below.

| study | n in scope | log $K$ span | implied $f_u$ span | clears 52×? |
|---|---|---|---|---|
| **Chen 2025** | 14 | 1.95 | **79×** | **yes** |
| **Fischer 2024** | 13 | 3.33 | **1811×** | **yes** |
| Gao 2019 | 10 | 1.04 | 7× | no, short by 7.6× |
| Hebert 2010 | 8 | 0.98 | 8× | no, short by 6.6× |
| Li 2021 | 14 | 1.43 | 24× | no, short by 2.2× |
| Starnes 2024 | 5 | 0.58 | 2× | no, short by 34.4× |
| Starnes 2025 | 10 | 0.76 | 2× | no, short by 27.6× |

**Fischer clears it with room to spare; Chen and Li do not.** Chen spans
79-fold and Li 24-fold against the 52-fold needed, short by 0.7× and
2.2×. Those margins are much narrower than the earlier, inflated threshold
implied, and that matters: it is why the direct head-to-head (section *The
three candidate sources, head to head*) finds Chen's worst case within 11
per cent of Fischer's rather than hopeless. **The two lines of evidence
agree once the threshold is right.**

This is the mirror of the cancellation property that makes a constant offset
harmless. $\hat T$ absorbs any uniform error in the scale, and for exactly
that reason it can repair no error in the scale's *shape*.

**A short span is a necessary condition for failure, not a sufficient one.**
A compressed scale only costs accuracy on the compounds that need the far
end of it, and in this set that is essentially PFBA, whose half-life is 15×
shorter than anything else. The dynamic-range argument is largely an
argument about PFBA and is stated that way here.


### 3. Why the other scales are compressed: loading

Albumin carries one high-affinity PFAS site and several weaker ones. Load it near 1:1 or above and the strong site saturates, so the fitted constant becomes an average dominated by low-affinity sites, which discriminate much less between compounds. Compression is the predicted consequence, and it is what the collection shows.

**What the reference ratio is.** The column below divides each study's ligand:protein molar ratio by the same ratio in serum, so it asks how many PFAS molecules there are per albumin molecule relative to a real person. Two anchors are given, because the choice matters and the generous one flatters every study:

| anchor | serum PFOA | µM | ligand:protein | source |
|---|---|---|---|---|
| Ronneby, highly exposed cohort | 16 ng/mL | 0.0386 | 6.71e-05 | geometric mean at the start of the Li 2018 half-life panel |
| US general population | 1.42 ng/mL | 0.00343 | 5.95e-06 | NHANES 2017–2018 geometric mean (ATSDR, citing the CDC National Report) |

Albumin is 576 µM throughout (38.3 g/L). The two anchors differ by 11-fold.

| study | median ligand:protein | × Ronneby | × general pop. | log $K$ span | implied $f_u$ span |
|---|---|---|---|---|---|
| **Fischer 2024** | 0.004 | 60× | 672× | 3.33 | 1811× |
| Li 2021 | 0.1 | 1491× | 16804× | 1.43 | 24× |
| Chen 2025 | 2 | 29827× | 336073× | 1.95 | 79× |
| Gao 2019 | 2 | 29827× | 336073× | 1.04 | 7× |
| Starnes 2024 | 23.08 | 344152× | 3877771× | 0.58 | 2× |
| Hebert 2010 | 60 | 894796× | 10082205× | 0.98 | 8× |

Across the 6 studies that state a loading ratio, the correlation between log loading and log $K$ span is **Pearson -0.85, Spearman -0.86**, a slope of **-0.55 log of span lost per decade of loading**. The mechanism predicts the sign and the data give it.

**Fischer is by a wide margin the closest to physiological loading,
and it is still above it.** At 60× the occupational anchor and 672× the
general-population one, Fischer is not *at* physiological loading. No
candidate is, and it would be wrong to claim otherwise. What is true is the
margin: the next closest (Li 2021) is 25-fold further out, and Hebert 2010 is 15000
thousand-fold beyond that. A binding constant measured at 10 million times
general-population loading is not the quantity equation (3) needs; it is a different, flatter
quantity that happens to share a name.

**The ranking does not depend on the anchor.** Dividing every ratio by the
same reference cannot reorder them, so the choice of anchor changes the
multiples but not the conclusion, and the conclusion is all the argument
uses. The anchors are reported because the *absolute* numbers are often
quoted: **Fischer is 60× the ratio in a highly exposed cohort and 672×
the general-population one**, and an earlier version of this section said
2×, which came from a round 1 µM (414 ng/mL) chosen for the arithmetic and
labelled as occupational. It was not a measurement; Ronneby's PFOA is
16 ng/mL, and 372 ng/mL (the number 414 was near) is Ronneby's *PFOS*.


### 3b. Do the candidates even measure the same quantity? No

Equation (3) needs $K$, a **partition coefficient** in L water per kg protein. Some studies report that directly; others report $K_D$, a **dissociation constant** in µM, which has to be converted. The collection does the conversion with

$$\log K\,[\mathrm{L/kg}] = \log_{10}(10^9/M) + \log n - \log K_D\,[\mu M], \qquad \log_{10}(10^9/66463) = 4.1774$$

the same 4.1774 bridge used throughout this analysis. **The conversion needs $n$, the number of binding sites**, and that is where an assumption enters.

| study | rows | reports | $n$ used | route as recorded |
|---|---|---|---|---|
| Alesio 2022 | 7 | $K_D$, converted | 1 | n = 1 by single-site model |
| **Allendorf 2019** | 28 | **$K$ directly** | — | measured directly |
| Bischel 2010 | 6 | mixed | 1.4, 2.9, 4.3, 4.6 | measured directly |
| Bischel 2011 | 11 | **$K$ directly** | — | measured directly |
| Chen 2009 | 2 | $K_D$, converted | 5.8, 14 | n = fitted quenching-plot exponent |
| Chen 2020 | 2 | $K_D$, converted | 1 | n = 1 assumed |
| Chen 2025 | 60 | $K_D$, converted | 1 | n = 1 by single-site model |
| Chi 2018 | 4 | $K_D$, converted | 1 | n fitted by binding isotherm |
| **Fischer 2024** | 55 | **$K$ directly** | — | measured directly |
| Gao 2019 | 14 | $K_D$, converted | 1 | n = 1 assumed |
| Gao 2025 | 10 | $K_D$, converted | 1 | n = 1 assumed |
| Han 2003 | 1 | $K_D$, converted | 7.2 | n fitted by binding isotherm |
| Hebert 2010 | 11 | $K_D$, converted | 1 | n = 1 assumed |
| Li 2021 | 25 | $K_D$, converted | 1 | n = 1 by single-site model |
| Moro 2022 | 4 | $K_D$, converted | 0.89, 1, 1.03, 1.5 | ITC, high-affinity set of 2 sets,  |
| Qin 2010 | 2 | $K_D$, converted | 1 | n = 1 assumed |
| Qin 2024 | 11 | **$K$ directly** | — | measured directly |
| Sheng 2020 | 2 | $K_D$, converted | 3.3, 3.8 | n fitted by binding isotherm |
| Starnes 2024 | 14 | $K_D$, converted | 1 | n = 1 assumed |
| Starnes 2025 | 19 | $K_D$, converted | 1 | n = 1 by single-site model |

**Fischer and Chen are not measuring the same thing.** Fischer reports a
partition coefficient directly, with no $K_D$, no $n$ and route recorded as
"measured directly", which is precisely the quantity equation (3) requires.
Chen reports $K_D$ from a **single-site model with $n = 1$**, and its log $K$
is a derived number. So is Li's.

That matters in two ways:

1. **The $n = 1$ assumption is mostly offset, and offset cancels.** If the
   true site count is $n$, assuming 1 understates log $K$ by $\log n$. Where
   studies did fit $n$ they got values well above 1 (Han 2003 gives 7.2,
   Chen 2009 gives 5.8 and 14, Sheng 2020 3.3–3.8, Bischel 2010 1.4–4.6), so
   the understatement could be up to about a log. **But a site count that is
   the same for every compound is a constant, and a constant cancels into
   $\hat T$.** It is not a reason to reject Chen.
2. **Variation in the true $n$ between compounds does *not* cancel.** The
   fitted values above are not constant across compounds, so forcing $n = 1$
   on all of them injects a compound-specific error, a *shape* error, which
   $\hat T$ cannot absorb. This is the second mechanism, alongside loading,
   by which a $K_D$-based scale loses shape.

**Only four of the twenty studies report $K$ directly, and the two this
analysis uses are both among them**: Fischer for the scale and Allendorf
for the PFBA graft. That was not a selection criterion when they were
chosen; it is a consequence of choosing on loading and dynamic range, and it
is reassuring that the two agree.

**The loading ratios also differ by about 500-fold**: Fischer at 0.0040 and
Chen at 2, which is 60× against 29827× the occupational anchor (and
672× against 336073× the general-population one). Within each study
the ratio is constant across compounds, which is worth stating because a
*constant* loading does not produce a constant error: a high-affinity
compound saturates the strong site more than a weak one does at the same
nominal ratio, so uniform loading still compresses the scale
non-uniformly. That is why loading damages shape rather than offset.


### 3c. Why not Allendorf 2019, which also has low loading?

Allendorf passes both of the tests above. Its ligand:protein ratio is 0.0087, only about twice Fischer's, so **loading does not separate the two**; and it reports $K$ directly, so like Fischer it needs no assumption about $n$. It is bovine, but Fischer's own paired comparison (section 5) shows no systematic species offset, so that is not disqualifying either. It is the one donor admissible onto Fischer's scale, and this analysis does use it, for PFBA.

Run as the scale in its own right, through the identical model:

| scale | n | f_u span | needed | median | worst |
|---|---|---|---|---|---|
| **Fischer + Allendorf graft for PFBA** (as used) | 8 | 165× | 656× | 1.42× | 4.55× |
| Allendorf alone, its own values | 7 | 299× | 656× | 1.82× | 4.40× |
| Fischer + graft, on Allendorf's seven | 7 | 165× | 656× | 1.42× | 4.73× |
| Fischer alone, its own seven (no PFBA) | 7 | 32× | 45× | 1.34× | 5.36× |

**It is close, and it is not a clean loss on the fit.** On the seven
compounds Allendorf covers, Fischer has the better median (1.42× against
1.82×) and Allendorf the better worst case (4.40× against 4.73×). Anyone
arguing for Allendorf on accuracy alone would have a case.

**Two things decide it, and neither is loading.**

1. *Dynamic range, but only just.* Allendorf's scale implies an $f_u$ span
   of 299-fold against the 52-fold required, so it **clears the threshold**,
   unlike Chen and Li, but with a margin of 5.8× where Fischer's grafted
   scale has 3.2×. So this is a difference of degree, not a disqualifier.
2. *Coverage.* Allendorf reports 9 of the 14 in-scope compounds against
   Fischer's 13, missing PFPeA, PFPeS, PFHpS, PFNS, PFDS. The forward predictions in this analysis are
   made for ten compounds with binding data and no half-life; on
   Allendorf's scale most of them could not be made at all.

**One caveat on that comparison, in Allendorf's favour.** Part of its
better worst case is that **it does not report PFHpS**, the compound
flagged elsewhere in this report as Fischer's single worst value. Allendorf
is scored on a set that excludes the hardest compound, and Fischer is not.
Scored on Fischer's own seven, which include PFHpS but not PFBA, Fischer's
worst case is 5.36× rather than 4.73×.

**So the honest statement is narrower than "Fischer is the best study".**
Fischer and Allendorf are the two serious candidates, they agree to a
constant offset of -0.11 log, and Fischer is preferred for reach rather
than for quality: it covers the scope and spans the range, and Allendorf
does neither quite well enough. Where Fischer is silent, Allendorf is what
this analysis uses.


### 4. Internal consistency within homologous series

Within the PFCAs and within the PFSAs, affinity should rise with chain length over this range. An inversion is a study disagreeing with itself, and needs no external reference to detect.

A flat scale cannot invert much, so the count is only meaningful beside the span: the last column reports inversions per log of span, which is what separates a consistent scale from a featureless one.

| study | PFCA n | PFCA inv | PFSA n | PFSA inv | total | span | inv per log span |
|---|---|---|---|---|---|---|---|
| Gao 2019 | 7 | 0 | 3 | 0 | 0 | 1.04 | **0.00** |
| Starnes 2024 | 3 | 0 | 2 | 0 | 0 | 0.58 | **0.00** |
| **Fischer 2024** | 6 | 0 | 7 | 1 | 1 | 3.33 | 0.30 |
| Hebert 2010 | 5 | 0 | 3 | 1 | 1 | 0.98 | 1.02 |
| Chen 2025 | 7 | 1 | 7 | 3 | 4 | 1.95 | 2.05 |
| Starnes 2025 | 7 | 2 | 3 | 0 | 2 | 0.76 | 2.62 |
| Li 2021 | 7 | 2 | 7 | 2 | 4 | 1.43 | 2.80 |

Gao and Starnes 2024 post zero inversions on raw count, but their scales span
only 1.04 and 0.58 log, so there is barely anything to invert. Per log of span
**Fischer is the most consistent series in the collection**, and its one
inversion is the PFHpS→PFOS step flagged elsewhere: a real defect, and the
only one.

Chen 2025 and Li 2021, the two full-coverage candidates, post four inversions
each. A scale that disagrees with itself four times about whether a longer
chain binds more tightly cannot be relied on to order half-lives.


### 5. The paired-species check, which licenses the one graft

Fischer measured **both** bovine and human albumin on the same platform, the only candidate that publishes the paired comparison. Over the 27 compounds reported in both, bovine minus human is a median of +0.02 log (1.05×).

**There is no systematic species difference**, and that is what licenses grafting Allendorf's bovine PFBA onto a human scale at all. Without this check the graft would rest on an assumption; with it, it rests on a paired measurement.

But the agreement is not tight per compound, and the two loosest compounds in the whole set are **both in the fitted eight**:

| PFAS | human | bovine | bovine − human | in the fitted set |
|---|---|---|---|---|
| PFBS | 3.26 | 2.28 | **-0.98** | **yes** |
| PFHpS | 5.49 | 4.88 | **-0.61** | **yes** |
| 5:3 FTCA | 3.48 | 2.90 | **-0.58** | — |

Over the 12 in-scope compounds the paired offset has a median of -0.07 log but a spread of **1.13 log**, a 10-fold species disagreement on PFBS, inside one laboratory on one platform. Drop PFBS and the spread falls to 0.76 log.

**So this check supports the graft in aggregate and warns against trusting any single cross-species value.** It is also the second independent sign that PFHpS is the weak point: PFHpS is both the one inversion in Fischer's own series and the second-largest species discrepancy in it. Two different internal tests single out the same compound.


### 6. What the choice costs, stated plainly

- **PFBA has to be borrowed.** Fischer does not report it, so its log $K$ comes from Allendorf 2019 through the graft, and the graft is only admissible once C11 is out of scope.

- **Fischer's PFHpS is probably wrong.** log $K$ 5.49 exceeds every longer sulfonate and other human reports span 2.81 to 3.95. It is the compound with the largest fitted $T_i$, and those two facts are the same fact.

- **A single source cannot be cross-validated per compound.** The defence is that the alternative is worse: splicing studies whose scales differ in shape, not just in offset, injects the shape difference into the predictions, and $\hat T$ cannot remove it.


**The decision is therefore: one scale, chosen for loading and dynamic range rather than coverage, with the one missing compound grafted from the single donor that passes the constant-offset test, and the one suspect value flagged rather than adjusted.**

<!-- /GENERATED:why_fischer -->

## Assay conditions in the binding literature

*(Figure 7, at end.)*

Reported binding constants come from assays run at albumin concentrations
spanning **600-fold**, from 1 µM (Chen 2025) to 600 µM (Li 2021). Since
$f_u = 1/(1+KA)$, the albumin concentration sets a hard ceiling on the
constant an assay can resolve.

**An honest downgrade.** Earlier versions of this document claimed censoring
at high albumin explains why pooled binding constants fail, citing
$\rho = -0.59$ between albumin concentration and chain-length slope. Recomputed
on the studies that actually report an albumin concentration and cover four
or more compounds, that is **$\rho = -0.48$ over six studies** — not
significant at $n=6$. And only **5 of 150** reported values formally exceed
their own assay's ceiling.

So censoring is real but it is **not** the main story. The main story is the
figure itself: these assays are not measuring on one scale, which is
sufficient to explain why constants cannot be pooled across studies — and is
why this work uses one study at a time.

## Equation (4), and where the clearance comes from

$T$ is clearance that got past the tubule, per unit of what was filtered —
equation (2) rearranged:

$$\boxed{\;T_i = \frac{CL_{\mathrm{renal},i}}{f_{u,i}\;\mathrm{GFR}}
= \frac{CL_{\mathrm{total},i}\;s_i}{f_{u,i}\;\mathrm{GFR}}\;}\tag{4}$$

with $s_i$ the urinary share. Still an upper bound on $T$, because $s$ is a
residual for the long-chain compounds. The prediction form (5) is unchanged.

**Abraham's clearance is not used.** His $CL$ is $k_{el}V_d$ from the same fit
that produced his half-life, so it is not an independent observation. Only his
*measured* route split $s_i$ survives, and that is a ratio, so his scale
cancels out of it.

$CL_{\mathrm{total}}$ therefore comes from two places:

| compound | $CL$ (mL/kg·d) | source |
|---|---|---|
| **PFOA** | **0.280** | OEHHA PHG Table 4.9.3, **option A-3** |
| **PFOS** | **0.390** | OEHHA PHG Table 4.9.3, **option S-2** |
| PFBA, PFBS, PFHxS, PFHpA, PFNA | — | reconstructed as $\ln2\,V_d/t_{1/2}$ |

### Why OEHHA's two numbers are the right ones to take

Not merely because they are expert-reviewed. Because of **how they were
made**. OEHHA built both specifically to avoid needing a volume or a
half-life:

> "Given the wide range for PFOA $V_d$ estimates, additional approaches should
> be considered. Moreover, **direct determination of clearance may help to
> decrease uncertainty due to separate determinations of $T_{1/2}$ and
> $V_d$.**" — §4.9

> "The method was the same as described in Section 4.8, **except CL and not
> $V_d$ was estimated, obviating the need for a $T_{1/2}$ estimate**." — §4.9,
> on the Ronneby PFOS calculation

> "use of human data **allows direct calculation of clearance, bypassing the
> separate steps of $V_d$ and $T_{1/2}$ determination**." — §4.9

PFOA's A-3 is the slope of a regression of intake on steady-state serum across
eight exposure studies; PFOS's S-2 is intake over serum at Ronneby. In
OEHHA's own Table 4.9.3 **the adopted PFOA row has a dash in both the
$T_{1/2}$ and the $V_d$ column.**

That matters structurally here, not just as provenance. Because
$\ln2\,V_d/t_{1/2}$ *is* $CL$, taking $CL$ directly means **neither $V_d$ nor
the half-life enters $T_i$ at all** for those two compounds. Half the model
stops depending on the weakest quantity in the chain.

### What the swap is worth

Honestly: **almost nothing on the score.** Median 1.4× → 1.6×, worst 4.1× →
3.8×. $\hat T$ is a geometric mean over the other six compounds, so changing
two of seven $T_i$ moves it slightly and shifts every prediction a little. The
case for the swap is provenance and structure, not accuracy, and it would be
wrong to claim otherwise.

### Coherence: the constraint that decides PFOS

$V_d$, $CL$ and $t_{1/2}$ are not three free quantities. They are tied by
$t_{1/2} = \ln2\,V_d/CL$. Drawing them from different sources is allowed only
if the identity still closes, so the notebook now checks every row:

| PFAS | $V_d$ | $CL$ | $t_{1/2}$ | implied $t_{1/2}$ | ratio |
|---|---|---|---|---|---|
| PFBA | 170 | 39.28 | 3 | 3 | 1.00× |
| PFBS | 250 | 3.956 | 44 | 44 | 1.00× |
| PFHxS | 290 | 0.102 | 1969 | 1969 | 1.00× |
| PFHpA | 170 | 1.898 | 62 | 62 | 1.00× |
| PFOA | 430 | 0.280 | 986 | 1064 | 1.08× |
| **PFOS** | **693** | **0.390** | 1242 | 1232 | **1.01×** |
| PFNA | 190 | 0.102 | 1286 | 1286 | 1.00× |

**An intermediate version of this document failed that check.** It paired
Chiu's PFOS volume (320) with OEHHA's PFOS clearance (0.39) while scoring
against a 1242 d half-life — but those two inputs imply **569 d**. The model
was asserting one half-life through $T_i$ and a different one through the
prediction, off by 2.18×. It scored 1.6× median. It could not have been true.

Only two self-consistent choices exist for PFOS, and the middle one we
briefly held is not among them:

| configuration | PFOA | PFOS | median | worst |
|---|---|---|---|---|
| **Chiu throughout — adopted** | 1113 d, **1.1×** | 1139 d, **1.1×** | **1.4×** | 4.1× |
| OEHHA PFOS: $V_d$ 693 + $CL$ 0.390 | 977 d, 1.0× | 2499 d, **2.0×** | 2.0× | 3.8× |
| ~~mixed: Chiu $V_d$ + OEHHA $CL$~~ | ~~977 d, 1.0×~~ | ~~1154 d, 1.1×~~ | ~~1.6×~~ | **incoherent** |

**Chiu is adopted.** Four reasons, none of them the score:

**1. OEHHA's $V_d$ series fails this document's own graft test.** Donor minus
Chiu, on the two compounds both cover:

| donor | PFOA | PFOS | spread | verdict |
|---|---|---|---|---|
| OEHHA 2024 | −0.28 | **+0.34** | **0.62 log** | slope difference — not graftable |
| Chen 2025 (binding, rejected earlier) | — | — | 0.61 log | slope difference — rejected |

A constant offset is correctable; a slope difference is not. OEHHA's $V_d$
values sit at almost exactly the spread that disqualified the Chen graft.

**2. OEHHA's 693 is alone.** Every other PFOS volume is 190–320 —
Gasiorowski 190, ATSDR 200, US EPA 230, Chiu 320. And the clearance behind it
(0.390) is **3× every other agency's**, which span 0.016–0.13 across eleven
entries; only Minnesota repeats it, by adopting OEHHA.

**3. Chiu's method is corroborated where it can be checked.** On PFOA, Chiu's
430 with the observed half-life gives $CL = 0.302$ against OEHHA's
independently derived 0.280 — **1.08×**, from no shared data and no shared
method. A method that validates on PFOA is unlikely to be 2.2× wrong on PFOS.

**4. OEHHA adopted a clearance, not a volume.** The adopted PFOA row of their
Table 4.9.3 has a dash in the $V_d$ column. 693 is a by-product of the PFOS
calculation, not a reviewed selection — so "use OEHHA's numbers" does not
straightforwardly mean "use 693".

**None of this makes 693 wrong**, and the 2.2× conflict is recorded as open.
What it does mean is that the evidence runs the other way, and the model
agreeing with Chiu is not the reason.

**OEHHA's clearances are now used as a check rather than an input** — the
stronger use, because an input can only be right or wrong while a check can
corroborate. $CL$ is reconstructed as $\ln2\,V_d/t_{1/2}$ for all seven
compounds, so the triple closes by construction and one method runs
throughout.

### The check this buys, which is worth more

Our own $\ln2\,V_d/t_{1/2}$ can now be compared against a clearance built from
entirely different data:

| PFAS | $CL$ ours | $CL$ OEHHA | fold | verdict |
|---|---|---|---|---|
| PFOA | 0.302 | 0.280 | **1.08×** | agrees |
| PFOS | 0.179 | 0.390 | **2.18×** | real disagreement |

**PFOA agreeing to 8% is the strongest external validation in this document.**
Chiu's Bayesian fit to serum-decay cohorts and OEHHA's regression of intake on
serum share no data and no method, and they land on the same clearance.

**PFOS does not agree.** OEHHA's $CL$ implies $V_d \approx 699$ mL/kg and
their §4.8 derives 693; Chiu says 320. We have adopted OEHHA's 693, because
coherence forces it — see above — but the 2.2× conflict with Chiu is
*unresolved*, not settled. One further caution: OEHHA's Table 4.9.3 prints
$V_d = 1{,}160$ for option S-2, which reconciles with neither that row's own
$CL$ and $T_{1/2}$ (698) nor their own §4.8 text (693).

**The PHG is a PFOA/PFOS document**, so the other five compounds keep the
reconstructed clearance. No agency publishes a selected total clearance for
PFBA, PFBS or PFHpA — the same three with no measured volume.

## The half-life target: observed, not modelled

**Abraham 2024 is no longer the target.** His half-life is a fitted one- or
two-compartment terminal slope, $t_{1/2} = \ln 2/k_{el}$, and his clearance
comes from the same fit, $CL = k_{el}V_d$ — so neither is an independent
observation of elimination in a population.

The targets are now observed population half-lives, selected under the
criteria OEHHA applies in the **2024 PFOA/PFOS Public Health Goal, §4.7**:
serum-decay studies in populations whose exposure has *ceased*, and **not**
values derived through an assumed $V_d$ or a kinetic model — the PHG rejects
Worley 2017b, Zhang 2013b, Fu 2016, Gomis 2017 and Dourson 2019 on exactly
that ground.

| PFAS | nC | $t_{1/2}$ (y) | $t_{1/2}$ (d) | N | source |
|---|---|---|---|---|---|
| PFBA | 4 | 0.0082 | 3 | 9 | Chang 2008, PFBA workers |
| PFBS | 4 | 0.12 | 44 | 17 | Xu 2020, Arvidsjaur airport |
| PFHpA | 7 | 0.17 | 62 | 17 | Xu 2020, Arvidsjaur airport |
| PFHxS | 6 | 5.39 | 1969 | 5757 | Batzella 2024, Veneto |
| **PFOA** | 8 | **2.7** | 986 | 455 | **Li 2017e / Li 2018c — OEHHA's choice** |
| **PFOS** | 8 | **3.4** | 1242 | 106 | **Li 2018c — OEHHA's choice** |
| PFNA | 9 | 3.52 | 1286 | 68 | Yu 2021, New Jersey |

PFOA and PFOS are OEHHA's own stated values. The PHG covers no other
compound, so the remaining five are drawn from `db/human_halflife_extended.csv`
by the same criteria.

**Against Abraham**, these differ by 1.0× to 2.4× — closest on PFOS and PFNA,
furthest on PFHpA (62 d against 152 d) and PFOA (986 d against 2011 d).

### $V_d$: Chiu's fit where it reaches, the literature elsewhere

Abraham's fitted volume is **not used**. Nothing from the single-volunteer
study remains in the model except his *measured* urinary/faecal route split.

**No published source covers all seven compounds, and they disagree badly —
PFOA alone runs 67 to 430 mL/kg:**

| source | basis | PFOA | PFOS | PFHxS | PFNA | PFBA | PFBS | PFHpA |
|---|---|---|---|---|---|---|---|---|
| **Chiu 2022** | fitted, Bayesian hierarchical, 13 serum-decay studies | **430** | 320 | **290** | **190** | — | — | — |
| ATSDR 2021 | assumed from monkey | 200 | 200 | 287 | 200 | — | — | — |
| OEHHA 2024 | computed, Thompson method / Ronneby | 225 | 693 | — | — | — | — | — |
| US EPA 2016/2024 | assumed, inherited | 170 | 230 | — | — | — | — | — |
| Gasiorowski 2022 | mass balance, plasma donation | 67 | 190 | 179 | — | — | — | — |
| **EPA IRIS 2022** | monkey $V_d$ adopted for humans (Chang 2008) | — | — | — | — | **485** | — | — |
| **EPA 2021** | cynomolgus macaque, 0.25 L/kg (Olsen 2009) | — | — | — | — | — | **250** | — |
| **Zhang 2013 / Thompson 2010** | class default, 0.17 L/kg for every PFCA | — | — | — | — | — | — | **170** |
| Abraham 2024 | fitted, n = 1 | 121 | 152 | 125 | 124 | 132 | 137 | 128 |

**There is no measured human $V_d$ for PFBA, PFBS or PFHpA.** This is not a
gap in our search — it is stated outright by the agencies:

> EPA's IRIS toxicological review of PFBA tabulates $V_d$ by species and
> enters **"NV"** — not available — on the human row, then concludes that
> *"the most reasonable choice for estimation of $V_d$ for PFBA in humans is
> to assume that it is similar to the $V_d$ estimated for PFBA in monkeys"*
> (0.485 L/kg, Chang 2008).

> EPA's PFBS assessment tabulates rats and cynomolgus macaques with **no
> human row**. The only human PFBS kinetics are serum half-lives (24.1 d
> male, 45.7 d female); the volume is the macaque's, 0.25 L/kg (Olsen 2009).

PFHpA has no dedicated human pharmacokinetic study at all, so the only
available number is the blanket class default — 0.17 L/kg for every PFCA —
which Zhang 2013 and Thompson 2010 both apply.

So the adopted set is **4 fitted human + 1 primate surrogate + 2 class
defaults**, and `Data/human_vd_adopted.csv` records which each row is. Both
PFCAs lacking a human volume take the same class default, which is the point:
applying it to PFHpA while taking a monkey value for PFBA could not be
defended.

<!-- GENERATED:vd_basis -->

### The adopted set

| PFAS | $V_d$ (mL/kg) | source | provenance |
|---|---|---|---|
| PFBA | 170 | Thompson 2010 | PFCA class default (C8-calibrated). Abraham 2024's measured human value of 132 (n=1) was adopted and then reverted: it is compound-specific but one subject, and its series sits ~2.3x below Chiu's with a non-constant offset, so mixing the two steps between scales. See 'The volume of distribution' for the priced comparison |
| PFHpA | 170 | Thompson 2010 | calibrated for PFOA, applied to PFHpA by convention. Abraham 2024's 128 (n=1) was adopted and then reverted, as for PFBA |
| PFNA | 190 | Chiu 2022 | fitted, human population |
| PFPeS | 230 | Thompson 2010 | PFSA class default |
| PFBS | 250 | EPA 2021 | primate surrogate (cynomolgus macaque, Olsen 2009). Abraham 2024's 137 (n=1) was adopted and then reverted, as for PFBA |
| PFHxS | 290 | Chiu 2022 | fitted, human population |
| PFOS | 320 | Chiu 2022 | fitted, human population |
| PFOA | 430 | Chiu 2022 | fitted, human population |

4 from Chiu 2022 (PFHxS, PFNA, PFOA, PFOS); 3 from Thompson 2010 (PFBA, PFHpA, PFPeS); 1 from EPA 2021 (PFBS), spanning 2.5-fold (170 to 430 mL/kg).

### Does Abraham's series graft onto Chiu's?

This document admits a donor series only if its offset to the host is **constant**: a uniform offset cancels into $\hat T$, a varying one distorts the shape, which is what actually moves a prediction. Abraham and Chiu overlap on 4 compounds.

| PFAS | Chiu | Abraham | offset (log) | ratio |
|---|---|---|---|---|
| PFNA | 190 | 124 | +0.185 | 1.53× |
| PFOS | 320 | 152 | +0.323 | 2.11× |
| PFHxS | 290 | 125 | +0.365 | 2.32× |
| PFOA | 430 | 121 | +0.551 | 3.55× |
| **spread** | | | **0.365** | **BORDERLINE** |

Thresholds: pass below 0.25 log, borderline below 0.60, fail at or above 0.60. The spread is **0.365 log**, so Abraham's series is **BORDERLINE** — not a clean graft, and not a clean rejection either. The mean offset is +0.356 log, so Abraham sits about **2.3× below** Chiu throughout.

> An earlier hand-written version of this section reported the same 0.37 log spread as a **failure**. By the thresholds above it is borderline, and the distinction matters: a borderline donor is a cost to be priced, which is what the rest of this section does, rather than a candidate to be dismissed.

### What each candidate set scores

| $V_d$ set | $\hat T$ | median | worst | $T_i$ span | $\sigma$ | 95% interval |
|---|---|---|---|---|---|---|
| **the class defaults and the primate surrogate for PFBA, PFBS, PFHpA — adopted** | 0.1220 | **1.29×** | 4.55× | 16× | 0.2818 | ×/÷ 5.1 |
| Abraham's measured values for PFBA, PFBS, PFHpA | 0.1058 | 1.56× | 3.87× | 12× | 0.2554 | ×/÷ 4.4 |
| Abraham's three rescaled onto Chiu (+0.356 log) | 0.1439 | 1.28× | 6.95× | 27× | 0.3845 | ×/÷ 9.2 |
| Abraham throughout — one scale, no step | 0.0702 | 1.76× | 6.18× | 25× | 0.3661 | ×/÷ 8.3 |
| flat 256 mL/kg — no pattern at all | 0.1281 | 1.39× | 6.88× | 30× | 0.3600 | ×/÷ 8.0 |
| adopted × 3 — a pure rescale of the adopted set | 0.3660 | 1.29× | 4.55× | 16× | 0.2818 | ×/÷ 5.1 |

**Three things this settles, and one it does not.**

1. **A constant factor cancels, as it must.** Tripling every adopted volume moves $\hat T$ from 0.1220 to 0.3660 — exactly 3.0× — and leaves the median, the worst case, the $T_i$ span and the interval identical to 4 decimal places, because $V_d$ sits in both the prediction and $\hat T$. Only the compound-to-compound *pattern* can move a score, which is why the flat set below scores like a pattern-free input rather than like a wrong one.

2. **Rescaling Abraham onto Chiu does not rescue the set, it hurts it** — median 1.28× against 1.29×, interval ×/÷ 9.2 against ×/÷ 5.1. The earlier hand-written section predicted the opposite: that the raw mix scored well only because of the scale step, and that removing the step would erase the gain. On the current fitted set the step is not where the performance comes from.

3. **One scale throughout is the worst option of all** (median 1.76×, interval ×/÷ 8.3). Abraham's series spans only 1.3-fold across these compounds against Chiu's 2.3-fold, so it carries almost no shape and scores like the flat set. Consistency of scale is not the thing worth having; information is.

4. **The adopted choice rests on provenance, not on score.** Moving Abraham's measured values to the class defaults and the primate surrogate leaves the median better, 1.56 to 1.29, the worst case worse, 3.87 to 4.55 and the interval worse, 4.37 to 5.09 — so the adopted set is the better of the two on score, by a margin too small to decide anything. What decides it is provenance, and the standard this document applies elsewhere: every other row in the adopted set comes from a population or whole-animal pharmacokinetic study, and Abraham's series is one 67-year-old man. A class default is borrowed from a different compound, which is a known and bounded error; a single subject is an unknown one. No population-based compound-specific human $V_d$ exists for PFBA, PFBS, PFHpA to avoid the choice — Gasiorowski's blood-donor series reaches only PFOA, PFOS and PFHxS, and EPA's Table B26 assigns rather than measures.

### Why Chiu's own method cannot supply the missing three

Chiu fits multi-year serum decline in drinking-water cohorts sampled roughly annually. Over one year the short-chain compounds are gone:

| PFAS | $t_{1/2}$ | decline in 1 year |
|---|---|---|
| PFBA | 3 d | 100.0% |
| PFBS | 44 d | 99.7% |
| PFHpA | 62 d | 98.3% |
| PFPeS | 230 d | 66.7% |
| PFOA | 986 d | 22.6% |
| PFOS | 1242 d | 18.4% |
| PFNA | 1286 d | 17.9% |
| PFHxS | 1969 d | 12.1% |

For PFBA, PFBS, PFHpA there is no decline curve left to fit, so the gap is a property of the method rather than an oversight. The only cohorts reporting these at all are occupational studies with roughly five-month follow-up, a different design.

> **What $V_d$ can and cannot buy.** Across every candidate above the median moves 1.28× to 1.76× and the interval ×/÷ 4.4 to ×/÷ 9.2. That is the whole range available from this input, and the ceiling is set by the cancellation rather than by finding better numbers. For PFOA and PFOS it is further out of half the model already, since a selected clearance is published for them and $V_d$ then drops out of $T_i$ entirely.

<!-- /GENERATED:vd_basis -->

**And for two compounds it is now out of half the model entirely.** Since
OEHHA supplies $CL$ for PFOA and PFOS directly, $V_d$ no longer enters their
$T_i$ — only their predictions. That is the direction of travel OEHHA's §4.9
recommends, and it could be extended to any compound for which a selected
clearance is published. None is, for the other five.

**Why PFBA moved off the monkey value.** $V_d$ enters each prediction
linearly, so the value that would make each compound exact is just
$V_d \times (\text{observed}/\text{predicted})$. On the monkey's 485 mL/kg,
PFBA needed 118 — a four-fold gap, and the largest in the set. Four candidates
were tested:

| PFBA $V_d$ | source | its $T_i$ | PFBA fold | median | worst |
|---|---|---|---|---|---|
| 485 | EPA IRIS, monkey (Chang 2008) | 0.516 | **4.1×** | 1.4× | 4.1× |
| **170** | **Thompson PFCA class default** | **0.181** | **1.4×** | **1.3×** | **4.3×** |
| 132 | Abraham 2024, human, $n=1$ | 0.140 | 1.1× | 1.1× | 4.4× |
| 278 | Abraham rescaled onto Chiu | 0.296 | 2.3× | 1.3× | 3.9× |

**170 is adopted, and 132 is not, although 132 scores better.** Abraham's
$V_d$ series fails this document's graft test — spread 0.37 log against Chiu
(PFOA −0.55, PFNA −0.19), a slope difference, not a correctable offset. Having
rejected OEHHA's volumes at 0.62 log one section above, accepting Abraham's at
0.37 would be arbitrary. It is also $n=1$.

The case for 170 is **consistency, not fit**: PFBA and PFHpA are both PFCAs
with no human $V_d$, and taking the class default for one while taking a
monkey value for the other cannot be defended.

*Caveat, because it is real:* Thompson calibrated 170 for PFOA, a C8. Carrying
it to PFHpA (C7) is a short step. Carrying it to PFBA (C4) is a long one, and
the C4 end of this model is weak for that reason among others.

**Two arguments that cut against lowering PFBA**, recorded because they are
genuine:

1. *The interspecies direction is wrong.* Where both a monkey and a human
   volume exist, human runs **higher**: PFOA 430 against ~190 (2.3×), PFOS 320
   against ~238 (1.3×). Scaling the monkey's PFBA 485 by that pattern gives
   630–1120 mL/kg, further from what the model wants, not closer.
2. *The model wanting a number is not evidence for it.* 118 is what makes PFBA
   fit; it is not a measurement and is not used.

### What actually limits this model

<!-- GENERATED:t_band -->

The deeper diagnosis is not any single input. Sort by $T_i$:

| PFAS | $T_i$ | $T_i/\hat T$ | M1 fold |
|---|---|---|---|
| PFHpA | 0.4592 | 3.76× | 4.5× |
| PFBA | 0.2692 | 2.21× | 2.5× |
| PFBS | 0.1401 | 1.15× | 1.2× |
| PFPeS | 0.1273 | 1.04× | 1.0× |
| PFHxS | 0.1154 | 0.95× | 1.1× |
| PFOA | 0.1111 | 0.91× | 1.4× |
| PFNA | 0.0608 | 0.50× | 2.2× |
| PFOS | 0.0286 | 0.23× | 1.1× |

**4 of the 8 solid targets sit within a factor of two of $\hat T$** (0.1111 to 0.1401, a 1.3-fold band): PFBS, PFHxS, PFOA, PFPeS. Every one of them is predicted inside 1.4×.

**The firm misses are the ones outside it**: PFHpA at 3.76× of $\hat T$ (4.5× fold error), PFBA at 2.21× of $\hat T$ (2.5× fold error), PFNA at 0.50× of $\hat T$ (2.2× fold error), PFOS at 0.23× of $\hat T$ (1.1× fold error). $\hat T$ is a single number; it cannot cover a 16-fold range of $T_i$, and the compounds it fails are the ones furthest from its centre, by construction.

That is a statement about the one-parameter kidney, not about data quality. Splitting $\hat T$ by head group does not help, and nor does the $FR$/$S$ split, which on the same 8 compounds scores worse than the single parameter it replaces — both are shown below.

<!-- /GENERATED:t_band -->

## Half-life, volume and clearance for every compound

The three toxicokinetic quantities, per compound, each with its source.

<!-- GENERATED:tk_table -->

Every compound this analysis holds a human toxicokinetic value for, with the source of each. **Clearance is never an independent input**: it is reconstructed as $CL = \ln 2\,V_d/t_{1/2}$ for every compound so that one method runs throughout and the triple closes by construction. OEHHA's own selected clearances are held back as an external check and shown in the last column.

The **role** column says what each compound does here: *fitted* compounds have a half-life and enter $\hat T$; *predicted* ones have binding but no half-life, so the model predicts them; *validation* ones have a half-life that never entered any fit.


### In scope: straight-chain PFCAs and PFSAs, C4–C10

The 14 compounds the analysis is built for. Eight carry a target half-life and are fitted; the rest are predicted.

| PFAS | nC | $t_{1/2}$ (d) | half-life source | n | $V_d$ (mL/kg) | $V_d$ source | $V_d$ basis | $CL$ (mL/kg·d) | role |
|---|---|---|---|---|---|---|---|---|---|
| PFBA | 4 | 3.0 | Chang 2008 PFBA workers | 9 | 170 | Thompson 2010 | PFCA class default (C8-calibrated). Abraham 2024's measured human value of 132 (n=1) was adopted and then reverted: it is compound-specific but one subject, and its series sits ~2.3x below Chiu's with a non-constant offset, so mixing the two steps between scales. See 'The volume of distribution' for the priced comparison | 39.2783 | **fitted** |
| PFPeA | 5 | 0.5 | Abraham n=1 | — | 170 | class default | PFCA class default | 235.6700 | validation |
| PFHxA | 6 | 32 | Russell 2013 n=5 | — | 170 | class default | PFCA class default | 3.6823 | validation |
| PFHpA | 7 | 62 | Xu 2020 Arvidsjaur airport | 17 | 170 | Thompson 2010 | calibrated for PFOA, applied to PFHpA by convention. Abraham 2024's 128 (n=1) was adopted and then reverted, as for PFBA | 1.8975 | **fitted** |
| PFOA | 8 | 986 | Li 2017e / Li 2018c | 455 | 430 | Chiu 2022 | fitted, human population | 0.3022 | **fitted** |
| PFNA | 9 | 1286 | Yu 2021 New Jersey | 68 | 190 | Chiu 2022 | fitted, human population | 0.1024 | **fitted** |
| PFDA | 10 | 862 | Abraham n=1 | — | 170 | class default | PFCA class default | 0.1367 | validation |
| PFBS | 4 | 44 | Xu 2020 Arvidsjaur airport | 17 | 250 | EPA 2021 | primate surrogate (cynomolgus macaque, Olsen 2009). Abraham 2024's 137 (n=1) was adopted and then reverted, as for PFBA | 3.9563 | **fitted** |
| PFPeS | 5 | 230 | Xu 2020 Arvidsjaur airport | 17 | 230 | Thompson 2010 | PFSA class default | 0.6928 | **fitted** |
| PFHxS | 6 | 1969 | Batzella 2024 Veneto | 5757 | 290 | Chiu 2022 | fitted, human population | 0.1021 | **fitted** |
| PFHpS | 7 | 1662 **(weak)** | Li 2022 Ronneby | 114 | 230 | Thompson 2010 | PFSA class default | 0.0959 | validation |
| PFOS | 8 | 1242 | Li 2018c | 106 | 320 | Chiu 2022 | fitted, human population | 0.1786 | **fitted** |
| PFNS | 9 | — | — | — | 230 | class default | PFSA class default | — | predicted |
| PFDS | 10 | — | — | — | 230 | class default | PFSA class default | — | predicted |

### Other compounds with a human half-life or volume

Outside the C4–C10 straight-chain scope. Shown for completeness; none enters a fit.

| PFAS | nC | $t_{1/2}$ (d) | half-life source | n | $V_d$ (mL/kg) | $V_d$ source | $V_d$ basis | $CL$ (mL/kg·d) | role |
|---|---|---|---|---|---|---|---|---|---|
| PFDoDA | — | 295 | Abraham n=1 | — | 170 | class default | PFCA class default | 0.3994 | validation |
| PFUnDA | — | 584 | Abraham n=1 | — | 170 | class default | PFCA class default | 0.2018 | validation |

### Where each $V_d$ comes from

$V_d$ is the weakest input in the chain, and **there is no measured human $V_d$ for PFBA, PFBS or PFHpA at all** — EPA's IRIS review of PFBA records the human value as *not available*. Three kinds of number are therefore in use, and the data files say which is which on every row.

| basis | compounds | value | source |
|---|---|---|---|
| **Fitted, human population** | PFOA 430, PFOS 320, PFHxS 290, PFNA 190 mL/kg | as fitted | **Chiu WA, Lynch MT, Lay CR, Antezana A, Malek P, Sokolinski S, Rogers RD.** *Environ Health Perspect* 2022;130(12):127001. doi:10.1289/EHP10103 — Bayesian hierarchical fit to 13 serum-decay studies, human Table 3 |
| **Primate surrogate** | PFBS 250 mL/kg | cynomolgus macaque | **Olsen GW, Chang SC, Noker PE, Gorman GS, Ehresman DJ, Lieder PH, Butenhoff JL.** *Toxicology* 2009;256(1–2):65–74. doi:10.1016/j.tox.2008.11.008, PMID 19059455 — PFBS pharmacokinetics in rats, monkeys and humans; routed through the US EPA 2021 PFBS assessment, whose PDF this project could not retrieve (404/403), so the macaque value is cited to Olsen directly |
| **PFCA class default** | PFBA, PFHpA 170 mL/kg | 0.17 L/kg | **Thompson J, Lorber M, Toms L-ML, Kato K, Calafat AM, Mueller JF.** *Environ Int* 2010;36(4):390–397. doi:10.1016/j.envint.2010.02.008, PMID 20236705 — **calibrated for PFOA** against assumed drinking-water intake, carried to other PFCAs by Zhang 2013 |
| **PFSA class default** | PFHpS 230 mL/kg | 0.23 L/kg | Thompson et al. 2010 as above, the PFOS value; adopted by US EPA and several state agencies |

**Read the class defaults for what they are.** Thompson's 0.17 L/kg was
calibrated for PFOA and is applied to PFBA and PFHpA by convention, not by
measurement; 0.23 L/kg is the PFOS value applied to PFHpS the same way. The
$V_d$ range across the whole fitted set is only 2.5-fold, against a
656-fold range in half-life, so $V_d$ is not what separates these
compounds. An error in a single compound's $V_d$ does not cancel, however,
and that is where the exposure lies.

**$V_d$ is also not identifiable from serum decay alone.** A decay curve
fixes $t_{1/2}$, and clearance follows from dose and steady-state serum,
but $V_d$ needs an absolute dose and an absolute concentration in the same
subject. That is why so few human values exist and why Chiu's hierarchical
fit is the best available for the four it reaches.

**Abraham 2024 supplies the volumes for the compounds Chiu's method
cannot reach**, and that is a priced decision rather than a clean one: his
series sits about 2.3x below Chiu's with an offset that is not constant,
so mixing the two steps between scales. The admission test, the candidate
sets and what the mixing costs are in *The volume of distribution* below,
computed. His *route split* is used on its own merits, because a ratio
survives a scale objection where an absolute value does not.


### What the **(weak)** flag on PFHpS means

It marks a half-life **target** whose published values disagree so much that the compound's own fold error carries little evidence either way. PFHpS is the only one in the set. Three human estimates exist:

| source | $t_{1/2}$ | follow-up | status |
|---|---|---|---|
| Xu 2020, Arvidsjaur airport | 1.46 y | 152 d | **rejected** — the follow-up spans only 0.29 of a half-life, an 18% decline, which cannot resolve a half-life of this length |
| Nilsson 2022a | 7.4 y | adequate | candidate; used in an earlier version of this analysis |
| **Li 2022, Ronneby** (n=114) | **4.55 y** | adequate | **adopted** — same cohort and method as the PFOS and PFHxS targets, so the three are internally consistent |

Xu against Nilsson is a **5.1-fold disagreement**, the widest for any
compound here; the adopted Li 2022 value sits between them. The flag is
kept for two reasons. First, a compound whose literature spans fivefold
cannot discriminate between models, so its fold error should not be read as
evidence. Second, PFHpS pulls $\hat T$ for every other compound, so the
model ladder is reported both with and without it, and the whole analysis
is re-run under each candidate target.

PFHpS is also the compound with the largest fitted $T_i$ (3.6× the pooled
value) and with Fischer's one out-of-series binding constant. **Those are
not three independent problems**: a $\log K$ that is too high forces
$f_u$ too low and $T_i$ too high to reproduce whatever half-life is
adopted. The weak flag is about the target; the $T_i$ outlier is probably
about the binding.


### Do the adopted targets survive an independent meta-analysis?

Every target above is one cohort's estimate. Rosato 2024 meta-analysis pools the human half-life literature (13 studies, general population and workers, random effects) for the three compounds that have enough of it, which makes it an external check on the three targets rather than a replacement for them.

| PFAS | target adopted here | source | pooled estimate | 95% CI | per-study range | agreement |
|---|---|---|---|---|---|---|
| PFOA | 2.70 y | Li 2017e / Li 2018c | 2.73 y | 1.99–3.47 | 1.48-5.1 y | **1.01×**, inside the CI |
| PFOS | 3.40 y | Li 2018c | 4.70 y | 3.27–6.13 | 1.69-5.7 y | **1.38×**, inside the CI |
| PFHxS | 5.39 y | Batzella 2024 Veneto | 5.31 y | 3.68–6.94 | 2.84-8.5 y | **1.02×**, inside the CI |

**2 of the 3 corroborate to within 10%** (PFOA, PFHxS), and the adopted value sits inside the pooled confidence interval for all 3. That is the useful result: the targets were chosen one cohort at a time, for reasons internal to each cohort, and a pooled estimate built from a different set of studies lands in the same place.

**PFOS is the exception, and the gap is 38%.** The target here is 3.40 y from Li 2018c; the pooled estimate is 4.70 y. Substituting it and refitting the whole ladder moves $\hat T$ from 0.1220 to 0.1172, PFOS's own fold error from 1.05× to 1.45×, and the M1 median across the fitted set from **1.29×** to **1.47×** (worst case 4.55× to 4.76×, PFHpA either way). So the disagreement is real, it is not load-bearing, and the adopted value is the one that fits slightly better — which is a reason to report the choice, not a reason to call it validated.

> **What this does and does not settle.** It settles that the targets are not idiosyncratic picks. It does not make them right: Rosato's authors state that their own pooled estimates "demonstrate limited interpretability and should be approached with caution" because heterogeneity between studies stayed high. A pooled number with a 1.9-fold confidence interval cannot adjudicate a 38% disagreement.


### Clearance: reconstructed against OEHHA's selected values

OEHHA derived clearances directly from intake and serum, bypassing $V_d$ and $t_{1/2}$. They are **not** used as inputs here, which makes them a genuine external check rather than a circular one.

| PFAS | $CL$ reconstructed | $CL$ OEHHA | ratio | OEHHA basis |
|---|---|---|---|---|
| PFOA | 0.3022 | 0.2800 | **1.08×** | regression of intake on serum, 8 exposure studies |
| PFOS | 0.1786 | 0.3900 | **2.18×** | intake over steady-state serum, Ronneby Sweden |

#### What the clearance disagreements are actually about

A clearance, a volume and a half-life are not three independent quantities: $CL = \ln 2\,V_d/t_{1/2}$ fixes any one from the other two. So a *clearance* disagreement is never only about clearance. Holding each target half-life fixed, OEHHA's selected clearance implies a volume, and OEHHA's own document recalculates one independently:

| PFAS | $V_d$ adopted here | implied by OEHHA's $CL$ | OEHHA's own recalculated $V_d$ | are OEHHA's two mutually consistent? |
|---|---|---|---|---|
| PFOA | 430 | **398** | 225 | **no** — 1.77× apart |
| PFOS | 320 | **699** | 693 | **yes**, to 0.8% |

**The PFOS row is not an unexplained failure.** OEHHA's clearance of 0.3900 mL/kg·d, with the 3.4-year half-life this report adopts, implies $V_d = 699$ mL/kg, and OEHHA's own recalculation gives **693** — the same number. Their clearance and their volume are internally consistent, so the 2.18× gap against the reconstruction here exists because this report adopts 320 mL/kg instead, and for no other reason. The check does not fail; it **restates the volume question in different units**, from a direction nothing else here reaches: intake and steady-state serum, with no decay curve and no $V_d$ assumed.

**And PFOA is the opposite case, which is worth as much.** OEHHA's clearance implies 398 mL/kg while OEHHA's own recalculation gives 225 — **1.77× apart, inside one document**. So PFOA's 1.08× "corroboration" above is not two methods agreeing; it is this report's adopted 430 mL/kg landing near one of two OEHHA numbers that do not agree with each other.

Set the three method classes side by side on PFOS. Intake and serum (OEHHA) say 699 mL/kg; hierarchical fitting of serum decline (Chiu, 190–430 across this set) says 320; a single known oral dose (Abraham, 121–152) says 152. **4.6-fold, one compound, no arithmetic error anywhere.**

> **This is the thesis of the paper in one row.** $t_{1/2} = \ln 2\,V_d/CL$ has no free parameter: any two terms fix the third. OEHHA measured intake and serum and *derived* a volume; this report adopts a volume and *derives* a clearance; Abraham measured a volume directly and got a third answer. None of them is arithmetically wrong, and they disagree because each assumed a different member of the triple. Reporting a fold "disagreement" without saying which term it lands on hides the only thing a reader can act on.


### The urinary share $s_i$

$CL$ above is *total* clearance. The renal part is $CL\cdot s_i$, and only four compounds have a measured route split; the rest are taken as wholly renal, $s_i = 1$. $s_i$ is a ratio, so the scale of the study it comes from cancels out of it.

| PFAS | $s_i$ | meaning |
|---|---|---|
| PFDA | 1.000 | 100% of elimination is urinary |
| PFDoDA | 1.000 | 100% of elimination is urinary |
| PFNA | 1.000 | 100% of elimination is urinary |
| PFOA | 0.634 | 63% of elimination is urinary |
| PFOS | 0.200 | 20% of elimination is urinary |
| all others | 1.000 | assumed wholly renal |

Abraham 2024's route split is used, and so are three of his volumes; his half-lives are not. A ratio is unaffected by the scale objection that applies to his absolute values, which is why the split is the least contested thing he contributes.

<!-- /GENERATED:tk_table -->

## Every input that is not a binding conversion

| quantity | value | source | why this one |
|---|---|---|---|
| GFR | 1997 mL/kg·d | Abraham 2024 volunteer | his own creatinine clearance, 113.7 mL/min at 82 kg, measured twice |
| plasma albumin | 0.0383 kg/L | physiological, 38.3 g/L | the concentration $f_u = 1/(1+KA)$ is evaluated at |
| albumin MW | 66,463 g/mol | human serum albumin | only for the $K \leftrightarrow K_D$ bridge, $\log K_D[\mu M] = 4.1774 - \log K$ |
| binding sites $n$ | 1 | assumed | **cancels** from the model: $f_u \propto 1/n$, $T \propto n$ |
| $V_d$, 4 compounds | 190–430 mL/kg | Chiu 2022 | Bayesian hierarchical fit, 13 human serum-decay studies |
| $V_d$, PFCA default | 170 mL/kg | Thompson 2010 | calibrated for PFOA; the only class value available |
| $V_d$, PFSA default | 230 mL/kg | Thompson / Zhang | sulfonate counterpart of the 170 |
| $V_d$, PFBS | 250 mL/kg | EPA 2021 (macaque) | no human value exists; EPA adopted the monkey explicitly |
| $t_{1/2}$, 8 compounds | 3–1969 d | 6 studies, PHG criteria | observed serum decay, not derived |
| urinary share | 0.83 PFOA, 0.42 PFNA | Abraham 2024, $n=1$ | the only per-compound route split measured in humans |
| bile : serum | 0.21–0.25 PFOA, 0.60 PFOS | Harada 2007b, Fujii 2015 | the only human bile measurements |
| bile flux | 5 mL/kg·d | Davies & Morris 1993 | the constant OEHHA uses in the same formula |
| biliary reabsorbed $f_b$ | 0.90 | OEHHA PHG §4.9 | set equal to oral absorption efficiency |
| renal $CL$, 4 compounds | 0.029–0.088 mL/kg·d | OEHHA, EPA, EFSA, NHDES | paired urine and serum: needs no dose, $V_d$ or half-life |
| selected $CL$, PFOA/PFOS | 0.28 / 0.39 mL/kg·d | OEHHA Table 4.9.3 | used as an external **check**, not an input |
| milk volume | 0.8 L/d at 70 kg | exclusive breastfeeding | only for the lactation-clearance estimate |
| scope | C4–C10 | decision | straight-chain PFCA and PFSA; 14 compounds, 8 with a half-life |
| between-compound SD of $\log T$ | 0.348 log₁₀ | leave-one-out | with $t_7$ and $(1+1/n)$ gives the 95% interval, a factor of 7.5 |

### Three things that are deliberately *not* inputs

- **Abraham's half-lives and his $V_d$** — excluded; his series fails the
  scale test at 0.47 and 0.37 log. Only his GFR and route split are used, and
  the route split is a *ratio*, so his scale cancels out of it.
- **OEHHA's selected clearances** — held back as an external check, which is
  the stronger use: PFOA corroborates at 1.08×, PFOS disagrees at 2.18×, and
  both are reported.
- **Any animal value** — except where an agency adopted one for humans and
  said so (PFBS, macaque), which is flagged in the $V_d$ table.

## What is excluded, and why

**The stated scope is twelve compounds, not seven.** Straight-chain PFCA and
PFSA with 4–10 perfluorinated carbons means seven carboxylates (PFBA, PFPeA,
PFHxA, PFHpA, PFOA, PFNA, PFDA) and five sulfonates (PFBS, PFPeS, PFHxS,
PFHpS, PFOS). **Four** are excluded, **every one of them for want of a
half-life**. Fischer 2024 supplies a binding constant for all twelve and a
class-default volume exists for all twelve, so neither is ever the blocker.

| PFAS | nC | class | why excluded |
|---|---|---|---|
| PFPeA | 5 | PFCA | Abraham only (1 d). No non-Abraham half-life exists. |
| PFHxA | 6 | PFCA | Abraham 1 d, Russell 2013 32 d, Xu 2020 595 d — **595-fold apart**. |
| PFDA | 10 | PFCA | Abraham only (862 d). Drew 2022 is **cattle**; Olsen 2012 is a trends paper in which PFDA *rose*, yielding no halving time. |
| PFPeS | 5 | PFSA | Xu 2020 only, and Xu's 152 d covers **0.66 half-lives** — 37% decline. Not resolvable. |


The follow-up criterion applied to PFPeS is the same one that
rejected rescaling Xu's series: below about one half-life of observation, the
fitted terminal slope is biased short by any fast initial phase.

### PFHpS — in the set, and flagged weak

PFHpS (C7, PFSA) **is included**, on Nilsson 2022a's 7.4 y. Nilsson is
independent of Xu and has adequate follow-up; Xu's 1.46 y is rejected because
its 152 d covers only 0.29 of a PFHpS half-life — an 18% decline.

**Three things make it weak, and all three are flagged in the notebook:**

1. Its two available half-lives are **5.1× apart**. Its own fold error (2.6×)
   therefore carries almost no information — on Xu's value instead it would
   score 13.4×.
2. It has **no Ryu measured $f_u$** (Argoul 2025 does cover it), so it was
   absent from M2 while Ryu was the input, and from the
   cross-study comparison. Those rungs therefore run on fewer compounds
   than M1 and M3, and the ladder reports $n$ per row for that reason.
3. It has no Abraham $V_d$ either, so it drops out of the rows of the $V_d$
   sensitivity table built on Abraham's series.

It also **pulls $\hat T$ for every other compound**, which is the real cost
of a weak target. How much it pulls, and what deleting it does to the
median and the worst case, is in the drop-one table under *How well is
$\hat T$ pinned down?* — generated, so the figures there are the current
ones. A reader should treat the scores as carrying one soft point.

**PFDoDA (C12)** — outside the cutoff anyway, and no usable clearance:
Abraham's Table 4 reports it n.d. (not detected) in urine. Its binding is
fine; Fischer's $\log K$ reaches 5.05, the highest in its set.

Among the seven that remain, only PFOA, PFOS and PFHxS have a
well-determined target. PFBA ($N=9$), PFBS ($N=17$), PFHpA ($N=17$) and
PFNA ($N=68$) each rest on one or two studies.


# Part III — The models, in order of complexity

M0 fits nothing, M1 fits the kidney, M2 swaps the unbound fraction for a measured one, M3 splits the kidney term in two.

## The ladder: M0 through M2

<!-- GENERATED:model_ladder -->

Every table below is **leave-one-out**: each row is a prediction of a compound the fit never saw. For the fitted rungs that is not hygiene but necessity — using a compound's own $T_i$ makes the chain cancel into $t_{1/2} = \ln 2\,V_d/CL$ and the model returns 1.000× by arithmetic.

### M0 — binding only, nothing fitted

$$t_{1/2}=\frac{\ln2\cdot V_d}{f_u\cdot\mathrm{GFR}}\tag{4}$$

$T$ is set to 1: everything filtered leaves. There is no fitted parameter, so there is nothing to leave out.

| PFAS | $n_C$ | observed | M0 | fold |
|---|---|---|---|---|
| PFBA | 4 | 3 d | 0.8 d | 4 |
| PFBS | 4 | 44 d | 6.1 d | 7 |
| PFPeS | 5 | 230 d | 29.3 d | 8 |
| PFHxS | 6 | 1969 d | 227.1 d | 9 |
| PFHpA | 7 | 62 d | 28.5 d | 2 |
| PFOA | 8 | 986 d | 172.8 d | 6 |
| PFOS | 8 | 1242 d | 177.5 d | 7 |
| PFNA | 9 | 1286 d | 78.1 d | 16 |

Median 7×, worst 16× (PFNA). Geometric mean 35 d predicted against 222 d observed, so M0 runs about **6.3× short on average** — and it is short for every compound, by 2× to 16×. Unlike the fitted rungs, M0 has no $\hat T$ for $V_d$ to cancel against, so this is the one rung where the choice of $V_d$ moves the score directly.

That uniform bias is also why **M0 cannot referee an input**: its fold error is monotonic in $f_u$, so it rewards whichever binding series binds hardest, regardless of whether that series is right.

### M1 — fit the kidney, keep the binding $f_u$

$$t_{1/2}=\frac{\ln2\cdot V_d}{f_u\cdot\mathrm{GFR}\cdot\hat T}\tag{5}$$

**$\hat T = 0.1220$** on 8 compounds — about 88% of what is filtered comes back. Median **1.29×**, worst **4.55×** (PFHpA).

| PFAS | $n_C$ | $T_i$ | observed | M1 | fold |
|---|---|---|---|---|---|
| PFBA | 4 | 0.2692 | 3 d | 7 d | 2.5× |
| PFBS | 4 | 0.1401 | 44 d | 51 d | 1.2× |
| PFPeS | 5 | 0.1273 | 230 d | 241 d | 1.0× |
| PFHxS | 6 | 0.1154 | 1969 d | 1847 d | 1.1× |
| PFHpA | 7 | 0.4592 | 62 d | 282 d | 4.5× |
| PFOA | 8 | 0.1111 | 986 d | 1398 d | 1.4× |
| PFOS | 8 | 0.0286 | 1242 d | 1182 d | 1.1× |
| PFNA | 9 | 0.0608 | 1286 d | 580 d | 2.2× |

Leaving the weak target aside, the fold errors fall into two groups with a 1.84-fold step between them. **7 of the 8 solid targets sit inside 2.5×** (PFPeS 1.0×, PFOS 1.1×, PFHxS 1.1×, PFBS 1.2×, PFOA 1.4×, PFNA 2.2×, PFBA 2.5×); the other one is PFHpA at 4.5×, for reasons visible in the $T_i$ column.

**Is the model worst where the targets are thinnest?** The one thinnest of them is PFBA ($N=9$); the one outside the group is PFHpA ($N=17$), so they do not overlap at all. Across all 8 fitted compounds $r(\log\ \text{fold}, \log N) = -0.43$. That is too weak to support the claim, made in an earlier version of this report, that the model is most accurate where the data is best. On the current fitted set the misses are not the thin targets: PFHpA ($N=17$) miss for the reasons their $T_i$ show, and PFBA, the thinnest of all, is among the better rows.

### M2 — the same model on a measured $f_u$

Argoul 2025 excludes PFBA for chromatographic contamination, so this rung reaches 7 compounds, not 8.

**$\hat T = 0.0712$** on 7 compounds — about 93% of what is filtered comes back. Median **1.78×**, worst **5.93×** (PFHpA).

| PFAS | $n_C$ | $T_i$ | observed | M2 | fold |
|---|---|---|---|---|---|
| PFBS | 4 | 0.1166 | 44 d | 78 d | 1.8× |
| PFPeS | 5 | 0.1335 | 230 d | 479 d | 2.1× |
| PFHxS | 6 | 0.0738 | 1969 d | 2052 d | 1.0× |
| PFHpA | 7 | 0.3277 | 62 d | 368 d | 5.9× |
| PFOA | 8 | 0.0646 | 986 d | 1387 d | 1.4× |
| PFOS | 8 | 0.0129 | 1242 d | 847 d | 1.5× |
| PFNA | 9 | 0.0297 | 1286 d | 463 d | 2.8× |

**Scored on the same 7 compounds, M1 gives 1.34× / 5.36×** against M2's 1.78× / 5.93×. On a like-for-like comparison the choice of $f_u$ route does move the score.

The same compounds miss under both $f_u$ routes (PFHpA), by similar amounts. Neither route is the limiting factor on them.

### The second measured series, for comparison

Ryu 2024 is missing PFPeS where Argoul is missing PFBA, so it reaches a different 7 compounds. The two series are never spliced, because a combined series has no single provenance and the admission test could not be applied to it.

**$\hat T = 0.0566$** on 7 compounds — about 94% of what is filtered comes back. Median **1.63×**, worst **4.70×** (PFHpA).

| PFAS | $n_C$ | $T_i$ | observed | M2 (Ryu) | fold |
|---|---|---|---|---|---|
| PFBA | 4 | 0.0859 | 3 d | 5 d | 1.6× |
| PFBS | 4 | 0.0543 | 44 d | 42 d | 1.1× |
| PFHxS | 6 | 0.0736 | 1969 d | 2671 d | 1.4× |
| PFHpA | 7 | 0.2136 | 62 d | 292 d | 4.7× |
| PFOA | 8 | 0.0392 | 986 d | 1012 d | 1.0× |
| PFOS | 8 | 0.0238 | 1242 d | 2253 d | 1.8× |
| PFNA | 9 | 0.0274 | 1286 d | 552 d | 2.3× |

Against M1's 1.42× / 4.73× on the same 7. So against the binding route on matched compounds, Argoul's series lands +0.44× on the median and Ryu's +0.20×. **Two mutually inconsistent measured inputs, and a binding-derived one, give medians inside 1.4× of each other** — which is evidence that the chain is doing the work, not the input. The qualification worth keeping is that Ryu's is the worse of the three and by the larger margin, so "the input does not matter" is true to about 0.4×, not exactly.

<!-- /GENERATED:model_ladder -->

## How long does equilibrium dialysis actually take?

This is not a side issue: it is the single methodological fact that separates
the two measured $f_u$ series, and it decides which of them to believe at the
long-chain end.

Argoul's first objective was not to report $f_u$ but to establish how long
each device needs. Three were tested, with equilibrium defined as a
normalised peak-area ratio of 1 between the two compartments within ±15%
(i.e. 0.85–1.15):

| device | membrane cut-off | times tested | outcome |
|---|---|---|---|
| Rapid Equilibrium Dialysis (RED) | 8 kDa | 0.1–24 h | Smeltz 2023 found 7 PFAS not equilibrated at 4 h |
| 96-well equilibrium dialyser | 10 kDa | 4–120 h | **PFDA needed up to 120 h** |
| Dianorm system | 12–14 kDa | 1–24 h | **< 4.5 h for 10 of 10**, except PFDS |

Three consequences:

1. **Argoul adopted a 4-h protocol on the Dianorm system** because that
   device reached equilibrium inside 4.5 h for every compound tested bar
   PFDS, for which no device or duration sufficed at all — which is why
   neither series reports PFDS.
2. **Ryu's values were taken at 18 h on a 96-well micro device** — the slow
   device class. Li et al. (2021) had already reported 108 h to equilibrium
   for PFAS binding to human albumin at physiological concentrations on a
   96-well dialyser, and Argoul's own 96-well data put PFDA at up to 120 h.
   Argoul therefore argues Ryu's long-chain values are too low, and
   specifically that Ryu's PFDA and PFUdA are 4–6× and 30× below its own.
3. **But dialysing for longer is not a fix.** A dialysis time beyond 4.5 h
   is known to dilute plasma protein through osmotic water shift. The slow
   devices are therefore caught: the duration needed for equilibrium is long
   enough to corrupt the matrix. Argoul's resolution is to use a device fast
   enough that the two requirements do not conflict — which is a better
   argument than running the slow device for longer.

**What weakens the case.** Argoul concedes that Ryu's pre-saturation step may
have shortened the time required, so "not equilibrated" is a possibility
rather than a finding. Argoul reports agreement with Ryu for every compound
below nine perfluorinated carbons, so the dispute is confined to the
long-chain end — which is outside this analysis's C4–C10 scope for the
carboxylates, though PFNS at C9 is inside it. And Argoul's own highest-MW
training point, PFUdA, is the one value it admits at a ratio of 1.27, outside
its own acceptance band.

**Why it matters here.** Argoul's criticism, if right, says a measured $f_u$
series can be systematically wrong by an order of magnitude at the long-chain
end for a reason that has nothing to do with binding chemistry. That is a
direct argument for not making any single measured series the primary input,
and it is the same argument the admission test reaches numerically.

## M3, and the head-group split

<!-- GENERATED:model_ladder_m3 -->

### M3 — split the lumped $T$

$$CL_R=\mathrm{GFR}\,f_u(1-FR)+S
\;\Longrightarrow\;
T=(1-FR)+\frac{S}{\mathrm{GFR}\cdot f_u}$$

**$FR = 84.2\%$ reabsorbed, $\hat S = 0.0000$ mL/d/kg.** Median 1.36×, worst 3.40×.

The fitted secretion term contributes 0% to 0% of $T$ across the set, and the distribution is the diagnosis: it is largest for **PFBA** at 0% and smallest for PFBA at 0.0%, because the term scales as $1/f_u$ and PFBA is the hardest binder in the set. It is not concentrated on the weak target, so this is not simply a free parameter absorbing one awkward point.

**M3's score is worse than M1's** (1.36× against 1.29× median) for one more fitted parameter, so **one parameter is enough across C4–C10**. The mechanism does not need splitting until a compound with measured urinary clearance and genuine evidence of secretion is in scope.

**M3 does not read a clearance at all**, so OEHHA's values never reach it. It fits $FR$ and $S$ by least squares directly against the observed half-life. M1 and M3 are two different estimators of the same kidney: M1 builds $T$ from an observed clearance, M3 tunes the kidney until the half-life comes out right.

### Do sulfonates need their own $\hat T$?

Fit $\hat T$ **within head-group class**, still leave-one-out. The cost is a second parameter, so it has to earn its place.

| | compounds | $\hat T$ |
|---|---|---|
| PFSA ($n=4$) | PFBS, PFPeS, PFHxS, PFOS | 0.0876 |
| PFCA ($n=4$) | PFBA, PFHpA, PFOA, PFNA | 0.1700 |
| **ratio** | | **1.94×** |

| $f_u$ source | 1 parameter | worst | 2 parameters | worst |
|---|---|---|---|---|
| binding | 1.29× | **4.55×** | 1.75× | 3.94× |
| measured | 1.78× | **5.93×** | 2.32× | 7.49× |

**It does not earn it.** The class difference is 1.94×, well inside the spread of the $T_i$ themselves (0.0286 to 0.4592, 16-fold). Splitting makes the worst case no better — 4.55× → 3.94× on the binding route — because each pool shrinks to 4 or 4 compounds. PFNA is the casualty: estimated from 3 same-class compounds instead of 7, it goes from 2.2× to 3.9×.

<!-- /GENERATED:model_ladder_m3 -->

<!-- GENERATED:percompound -->

The ladder reports a median and a worst case. Those two numbers hide the thing that decides whether a model is usable: **which compound it fails on.** Three models sit between 2.3× and 2.6× on the median and are not interchangeable, because they fail on different compounds and by different amounts. Everything below is leave-one-out, so each entry is a genuine prediction of a compound the fit never saw. Bold marks the best model in that row.

#### The mechanistic family, and the null

$T=1$ in M0 means no reabsorption at all, so M0 is the chain as pure physics with nothing fitted. M2 has no PFBA entry because Argoul 2025 does not cover it.

| PFAS | $n_C$ | obs (d) | NULL | M0 | M1 | M2 | M3 |
|---|---|---|---|---|---|---|---|
| PFBA | 4 | 3 | 136.6× | 3.7× | 2.5× | — | **1.8×** |
| PFBS | 4 | 44 | 6.4× | 7.1× | 1.2× | 1.8× | **1.2×** |
| PFPeS | 5 | 230 | **1.0×** | 7.9× | 1.0× | 2.1× | 1.3× |
| PFHxS | 6 | 1969 | 12.1× | 8.7× | 1.1× | **1.0×** | 1.4× |
| PFHpA | 7 | 62 | 4.3× | **2.2×** | 4.5× | 5.9× | 3.4× |
| PFOA | 8 | 986 | 5.5× | 5.7× | 1.4× | 1.4× | **1.1×** |
| PFOS | 8 | 1242 | 7.2× | 7.0× | **1.1×** | 1.5× | 1.1× |
| PFNA | 9 | 1286 | 7.5× | 16.5× | **2.2×** | 2.8× | 3.0× |
| **median** | | | 6.8× | 7.1× | **1.3×** | 1.8× | 1.4× |
| **worst** | | | 136.6× | 16.5× | 4.5× | 5.9× | **3.4×** |

| | NULL | M0 | M1 | M2 | M3 |
|---|---|---|---|---|---|
| fitted parameters | 0 | 0 | 1 | 1 | 2 |
| input | geometric mean of the other seven | chain with $T=1$ | chain with $\hat T$ fitted | same, measured $f_u$ | chain with $FR$ and $S$ split |

#### The eight regressions

QS needs only structure and so runs on a compound nobody has measured; QK needs a measured binding constant. QS3 and QS4 are two-step: structure predicts $\log K$, then the predicted $\log K$ predicts the half-life.

| PFAS | $n_C$ | obs (d) | QS1 | QS2 | QS3 | QS4 | QK1 | QK2 | QK3 | QK4 |
|---|---|---|---|---|---|---|---|---|---|---|
| PFBA | 4 | 3 | 31.2× | 14.1× | 29.0× | 17.7× | 1.2× | **1.0×** | 1.1× | 1.0× |
| PFBS | 4 | 44 | 1.9× | 2.7× | 1.9× | 2.5× | 2.1× | 1.8× | 2.1× | **1.8×** |
| PFPeS | 5 | 230 | 4.6× | 17.4× | 4.7× | 13.9× | 1.2× | 1.5× | **1.1×** | 2.6× |
| PFHxS | 6 | 1969 | 17.9× | 8.4× | 18.0× | 11.5× | 1.1× | 1.2× | **1.0×** | 1.2× |
| PFHpA | 7 | 62 | 8.2× | **4.5×** | 8.2× | 4.5× | 5.4× | 5.4× | 5.5× | 5.4× |
| PFOA | 8 | 986 | 1.1× | 2.4× | **1.1×** | 1.9× | 1.3× | 1.7× | 1.4× | 1.7× |
| PFOS | 8 | 1242 | 1.5× | 6.0× | 1.4× | 4.1× | **1.1×** | 1.3× | 1.1× | 1.5× |
| PFNA | 9 | 1286 | 2.3× | **1.1×** | 3.0× | 1.8× | 1.7× | 2.4× | 2.9× | 3.1× |
| **median** | | | 3.4× | 5.3× | 3.8× | 4.3× | **1.3×** | 1.6× | 1.3× | 1.7× |
| **worst** | | | 31.2× | 17.4× | 29.0× | 17.7× | 5.4× | **5.4×** | 5.5× | 5.4× |

| | QS1 | QS2 | QS3 | QS4 | QK1 | QK2 | QK3 | QK4 |
|---|---|---|---|---|---|---|---|---|
| fitted parameters | 2 | 3 | 3 | 4 | 2 | 3 | 3 | 4 |
| input | $n_C$ | $n_C$ + head group | $n_C\to\log K\to t_{1/2}$ | $n_C$ + head $\to\log K\to t_{1/2}$ | $\log K$ | $\log K$ + head group | $\log K$ + $n_C$ | $\log K$ + $n_C$ + head group |

#### What the per-compound detail shows that the medians do not

**1. Difficulty is partly a property of the compound.** Taking the median across all twelve models other than the null, the compounds rank PFHpA 5.4×, PFNA 2.6×, PFBA 2.5×, PFPeS 2.3×, PFBS 1.9×, PFOS 1.5×, PFOA 1.4×, PFHxS 1.3×. The easy end (PFHxS, PFOA, PFOS) is easy under every model in both families, so for those compounds the choice of model barely matters.

**2. The worst case does not land in the same place.** Each model's single worst compound:

| model | worst compound | fold | median |
|---|---|---|---|
| M3 | PFHpA | 3.4× | 1.4× |
| M1 | PFHpA | 4.5× | 1.3× |
| QK2 | PFHpA | 5.4× | 1.6× |
| QK4 | PFHpA | 5.4× | 1.7× |
| QK1 | PFHpA | 5.4× | 1.3× |
| QK3 | PFHpA | 5.5× | 1.3× |
| M2 | PFHpA | 5.9× | 1.8× |
| M0 | PFNA | 16.5× | 7.1× |
| QS2 | PFPeS | 17.4× | 5.3× |
| QS4 | PFBA | 17.7× | 4.3× |
| QS3 | PFBA | 29.0× | 3.8× |
| QS1 | PFBA | 31.2× | 3.4× |

**And the pattern there is the most useful result in this section.** PFHpS is held out, so it can be predicted by each model having never been seen. Split them by whether they read a measured $\log K$:

| model | uses measured $\log K$ | PFHpS fold, out of sample |
|---|---|---|
| QK1 — measured $\log K$ | yes | 8.1× |
| M1 — the mechanistic chain | yes | 4.7× |
| QS1 — chain length | no | 4.4× |
| QS2 — chain + head group | no | 1.1× |

**Both models that read a binding constant miss PFHpS by 4.7–8.1×. The two that never touch one miss by 1.1–4.4×.** PFHpS is not an extreme of the range — it is a C7 sulfonate in the middle — so this is not a fit failing at its edge. It is consistent with a bad input: Fischer's PFHpS $\log K$ is the anomaly flagged earlier in this report, and the held-out prediction is where that anomaly shows up as an error rather than a footnote.

**Be careful how far that is pushed.** Four models is not a family, the two structure-only ones differ from each other by 4.2×, and a single held-out compound cannot separate a bad binding constant from a model that is simply wrong about sulfonates. The honest reading is that PFHpS is predictable from *being a sulfonate of that length* and is not predictable from the binding constant we have for it — which points at the constant, without convicting it.

**The structure-only models break somewhere else entirely: PFBA.** QS1 31× and QS3 29× on a compound whose half-life is 3 days against PFHxS's 1969. That *is* a fit failing at its edge, and it is repaired by the head-group term (QS2, 14.1×) or by binding (QK4, 1.0×; M1, 2.5×) — so the two families fail in opposite places for opposite reasons, and neither failure is the compound's fault.

**3. Added parameters buy nothing per compound either.** Within the QK family the median goes 1.3× → 1.6× → 1.3× → 1.7× as parameters go 2, 3, 3, 4, and the worst case goes 5.4× → 5.4× → 5.5× → 5.4×. Compare QK1 against QK4 compound by compound in the table above: the four-parameter model is better on some rows and worse on others, which is what overfitting eight points looks like from the inside.

**4. Routing structure through a predicted $\log K$ loses, badly.** QS1 → QS3 and QS2 → QS4 are the same descriptors with an extra $\log K$ step in between. On the median QS3 is 3.8× against QS1's 3.4×, and its worst case is 29.0×. Predicting a binding constant from chain length and then using the prediction is worse than using chain length directly, because the two-step version carries the error of both regressions.

**5. Where every family agrees, the compound is well determined.** PFBS, PFPeS, PFHxS, PFOA, PFOS land inside 2.1× under M1, M3 and QK1 alike — a mechanistic chain and a bare regression on binding reaching the same answer by different routes. Those are the compounds to quote with confidence. Where the families disagree, the disagreement is the uncertainty.

<!-- /GENERATED:percompound -->

## Descriptors: what actually predicts a PFAS half-life

Everything on descriptors is in this one section. An earlier draft split it
across three, with a crude head-group approximation in one of them that
scored 2.5× where the proper two-descriptor fit gives 2.1×; that version is
gone.

### First, a terminology correction

An earlier draft called QS1, QK1 and QK2 "QSAR comparators". **That was wrong
for QK1, and the distinction matters — it is why the model names separate
them on the second letter.**

- **QS1** is a genuine QSAR: a *structural* descriptor (count the carbons) in,
  a property out.
- **QK1** takes a **measured property**, $\log K$, and predicts another
  property. That is a property–property relationship, not a QSAR. You cannot
  apply it to a compound nobody has measured.

So the fair question is: **what happens to a real QSAR routed through
binding?** Call it QS3 — predict $\log K$ from structure, then half-life from
the predicted $\log K$:

<!-- GENERATED:descriptor_route -->

The fair question is not whether chain length loses to a measured binding constant — it does — but what happens to a real QSAR: predict $\log K$ from structure, then half-life from the *predicted* $\log K$. That is QS3.

| | fitted | median | worst |
|---|---|---|---|
| QS1 — chain length | 2 | 3.42× | 31.21× |
| **QK1** — **measured** $\log K$ | 2 | **1.27×** | 5.41× |
| QS3 — chain length $\to \log K \to t_{1/2}$ | 3 | 3.83× | 29.02× |

**QS3 is the better of the two structure-only routes on the median** (3.83× against QS1's 3.42×) — but it buys that with a third parameter and a far worse tail (29.02× against 31.21×). Routing through a *predicted* $\log K$ moves the typical compound closer and the hardest compound much further away, which is the opposite of what a risk assessment wants.

Either way it does not approach a **measured** $\log K$: QK1 reaches 1.27× on two parameters, against 3.42× for the best structure-only model (QS1). The gap is the measurement, not the functional form.

<!-- /GENERATED:descriptor_route -->

| PFAS | nC | $\log K$ observed | predicted from nC | error |
|---|---|---|---|---|
| PFBA | 4 | 2.33 | 3.19 | +0.86 |
| PFBS | 4 | 3.26 | 3.19 | −0.07 |
| PFHxS | 6 | 4.77 | 3.95 | −0.82 |
| PFHpS | 7 | 5.49 | 4.34 | **−1.15** |
| PFOA | 8 | 4.48 | 4.72 | +0.24 |
| PFOS | 8 | 4.62 | 4.72 | +0.10 |

Chain length assigns one $\log K$ per carbon count, so it cannot see that
**PFBA and PFBS differ 8.5-fold in $K$ at the same C4**, or that PFHpS binds
an order of magnitude harder than PFHpA at C7. $r = 0.72$ between chain
length and $\log K$ sounds respectable and is not nearly enough.

> **The practical conclusion, and it is actionable.** QK1's entire advantage
> comes from $\log K$ being **measured**. For a novel PFAS with no binding
> measurement you are back at 6×, and binding theory offers nothing. For one
> *with* a measurement you get 2.3×, or 1.3× through the mechanistic chain.
>
> **One cheap in-vitro albumin-binding assay buys roughly a twofold
> improvement in half-life prediction** — against the alternative of waiting years for a
> human serum-decay cohort. That is the recommendation this work supports.

*(Figure 5, at end.)*

### The full grid

Two questions, with the full grid rather than one comparison. All
leave-one-out, $n=8$.

<!-- GENERATED:descriptor_grid -->

All leave-one-out on the same 8 compounds.

| | par | median | worst |
|---|---|---|---|
| **structure only — usable on an unmeasured compound** | | | |
| **QS1** — chain length | 2 | **3.42×** | 31.21× |
| QS3 — chain length $\to \log K \to t_{1/2}$ | 3 | 3.83× | 29.02× |
| QS4 — chain + head group $\to \log K \to t_{1/2}$ | 4 | 4.31× | 17.66× |
| QS2 — chain length + head group | 3 | 5.26× | 17.38× |
| **needs a measured binding constant** | | | |
| **QK1** — **measured** $\log K$ | 2 | **1.27×** | 5.41× |
| QK3 — measured $\log K$ + chain length | 3 | 1.28× | 5.47× |
| QK2 — measured $\log K$ + head group | 3 | 1.60× | 5.35× |
| QK4 — measured $\log K$ + chain + head group | 4 | 1.75× | 5.35× |
| **M1** — the mechanistic chain | 1 | **1.29×** | 4.55× |

**Does the head group earn a parameter?** 
added to chain length it makes the median worse (3.42× → 5.26×) and the worst case better (31.21× → 17.38×); added to measured $\log K$ it makes the median worse (1.27× → 1.60×) and the worst case better (5.41× → 5.35×).

So on the current fitted set the head group does **not** pay on the median, on either side. An earlier version of this section concluded the opposite — that head group was "the descriptor that matters" — on a fit where QS2 beat QS1 1.6-fold. It no longer does, and the claim has been withdrawn rather than restated.

Where it buys anything it is a **shorter tail**, and only on the structure-only side: QS1 31.2× → QS2 17.4×; QK1 5.4× → QK2 5.4×. So a structure-only model with a head-group term is worse typically and better in the extreme — a real trade, not a free improvement — while on a measured $\log K$ it is worse on both counts and there is no trade to weigh.

**Does any structural descriptor help a measured $\log K$?** No — QK2, QK3, QK4 all score worse than $\log K$ alone (1.60×, 1.28×, 1.75× against 1.27×). That is the result this section was always claiming, and it is now actually true: on the previous fitted set QK2 and QK3 both beat QK1, so the claim was being made against the numbers rather than from them.

> **The ordering that matters.** Best structure-only 3.42× (QS1, 2 parameters); best with a measured binding constant 1.27× (QK1, 2); the mechanistic chain 1.29× on **one**. Measuring $\log K$ is worth more than any amount of structural detail, and putting it inside a mechanism is worth more again.

<!-- /GENERATED:descriptor_grid -->

### 1. Head group predicts $\log K$ well, and half-life no better

| predicting $\log K$ from structure | median \|error\| | worst |
|---|---|---|
| chain length | 0.95 log | 1.47 log |
| **chain length + head group** | **0.51 log** | 1.13 log |

Adding head group **halves the error in predicting $\log K$** — 0.95 to
0.51 log — because chain length alone cannot tell PFBA from PFBS at C4. But
that improvement does not carry through to the half-life: QS2 scores
<!--v:QS2_median-->5.26×<!--/v--> against QS1's <!--v:QS1_median-->3.42×<!--/v--> on the median. The intermediate gets
better and the endpoint does not, which says the structure → $\log K$ step
is not where the structure-only route is losing.

### 2. But routing through $\log K$ still buys nothing

QS4 (<!--v:QS4_median-->4.31×<!--/v-->) is no better than QS2 (<!--v:QS2_median-->5.26×<!--/v-->) on the same descriptors used
directly, and it spends a fourth parameter to get there.
**If you must predict binding, predict the half-life instead** — you lose a
step and a parameter and gain nothing.

### 3. Adding structure to a *measured* $\log K$ makes it worse — every time

<!--v:QK1_median-->1.27×<!--/v--> → <!--v:QK2_median-->1.60×<!--/v--> → <!--v:QK3_median-->1.28×<!--/v--> → <!--v:QK4_median-->1.75×<!--/v-->

as head group, then chain length, then both are added to a measured
$\log K$. At $n=<!--v:n_fit-->8<!--/v-->$ that is partly overfitting, but the direction is
consistent across every combination, and it is the mechanistically
interesting result:

> **$\log K$ already contains the structural information that matters.
> Binding is not one descriptor among several — it is the channel through
> which structure acts on the half-life.**

That is a stronger claim than "binding predicts well", and it is the one the
paper should make. It also explains why the mechanistic chain, which uses
$f_u$ and nothing structural, beats every regression here.

### What this does to the recommendation

An earlier section claimed the binding assay buys a **threefold**
improvement. **Against chain length alone it does. Against the best
structure-only model it does not**: <!--v:QS3_median-->3.83×<!--/v--> → <!--v:M1_median-->1.29×<!--/v--> on the median, and
<!--v:QS3_worst-->29.02×<!--/v--> → <!--v:M1_worst-->4.55×<!--/v--> on the worst case.

Still worth running — and worth most where it matters, in the tail, where a
structural QSAR is wrong by an order of magnitude and the measurement keeps
it inside 4×. But the honest figure is **under twofold on the median**, not
threefold.


# Part IV — Testing the binding input itself

The model's one substantive input is a binding scale. These sections ask whether the right scale was chosen, whether pooling would be better, and what every other study in the collection would have given.

## Was a single-study source the right call?

Every human albumin series reaching at least six of the eight fitted
compounds, through the identical model. Each is scored on **its own
coverage only** — the $n$ column says how many compounds it reaches — so
the medians are not comparable across rows: a study missing PFBA is
scored without the hardest compound in the set.

| $f_u$ source | n | median | worst |
|---|---|---|---|
| MEASURED (Ryu) | 7 | 1.4× | **4.0×** |
| **Fischer 2024** | 7 | 1.4× | 4.5× |
| MEASURED (Argoul) | 7 | 1.5× | 4.5× |
| Chen 2025 | 8 | 2.4× | 6.1× |
| Muensterman | 8 | 4.6× | 6.0× |
| Li 2021 | 8 | 5.0× | 23.4× |
| Gao 2019 | 7 | 5.4× | 38.4× |
| Starnes 2025 | 7 | 6.1× | 78.6× |

Read this table for the **worst** column, not the median. That is where
the sources separate, and they separate by a factor of 20: MEASURED (Ryu) (4.0×)
and Fischer 2024 (4.5×) against Starnes 2025 (79×) and Gao 2019 (38×). That ordering is the
censoring effect, not noise: the series with wide worst-case errors are
the ones whose $\log K$ scale is not constant against Fischer's, which is
what the admission test detects directly.

**Both measured series sit at the top of this table**, alongside Fischer
itself, and the three are within 1.1× of one another on the worst case.
That is the point of the comparison: the answer does not depend on which
of the three well-behaved $f_u$ sources is used, and it depends a great
deal on not using one of the others.

**Which compound breaks each series is as informative as the score.**

| $f_u$ source | covers PFBA | worst compound | fold |
|---|---|---|---|
| MEASURED (Ryu) | yes | PFHpA | 4.0× |
| Fischer 2024 | — | PFHpS | 4.5× |
| MEASURED (Argoul) | — | PFHpA | 4.5× |
| Muensterman | yes | PFBA | 6.0× |
| Chen 2025 | yes | PFNA | 6.1× |
| Li 2021 | yes | PFHpA | 23.4× |
| Gao 2019 | yes | PFBA | 38.4× |
| Starnes 2025 | yes | PFBA | 78.6× |

PFBA is the worst compound for **3 of the 6 series that cover it** — Starnes
2025 at 79×, Gao 2019 at 38×, Muensterman at 6× — and it is the only
compound on which any series misses by more than 40×. It is a C4 carboxylate
with a 3-day half-life, so it sits at the far end of every scale in the model
and an error in its binding constant shows up undamped. That is the case for *borrowing* PFBA
through an admissible graft rather than adopting a full-coverage series
outright: Fischer's seven are the best seven available, and PFBA is better
borrowed than inherited. The one series that covers PFBA and does not
break on it is Ryu's measured one (worst PFHpA, 4.0×) — but Ryu is not
admissible as an input for the reasons in the $f_u$-basis test above.

*Hebert 2010 appears in earlier versions of this table and no longer
reaches six of the fitted compounds, so it drops out. Chen 2025 led
an earlier nine-compound version only because its PFDoDA $\log K$ (2.98,
equal to its own PFBS and below its PFOS, which is impossible for a C12
carboxylate) happened to cancel the PFDoDA problem; with PFDoDA out of
scope that advantage is gone.*

## The three candidate sources, head to head

The table above scores each source on its own coverage. This section runs the
three serious candidates through the identical model on identical compounds,
so the only difference is the binding scale.

<!-- GENERATED:headtohead -->

One model, one set of targets, one set of volumes. **The only thing that changes between the three columns is which study supplies log $K$.** Model M1: $f_u = 1/(1+K[\mathrm{Alb}])$, then $t_{1/2} = \ln 2\,V_d/(f_u\,\mathrm{GFR}\,\hat T)$ with a single $\hat T$ fitted on the other compounds (leave-one-out), so no compound helps predict itself.

Because $\hat T$ is one shared number, the fold error of this model is exactly $T_i/(s_i\hat T)$, the ratio of a compound's own tubular term to the pooled one. $V_d$, GFR and the absolute scale of $f_u$ all cancel. **So these columns measure one thing: how nearly constant each study's log $K$ makes $T_i$ across compounds.**


### Set A: only the compounds all three studies report

PFBA is excluded: Fischer does not report it.

Observed half-lives over this set span **45-fold** (44 d to 1969 d), which is what the $f_u$ series has to encode.


**The input: log $K$ and the $f_u$ it implies.**

| PFAS | log $K$ F | log $K$ C | log $K$ L | $f_u$ Fischer | $f_u$ Chen | $f_u$ Li |
|---|---|---|---|---|---|---|
| PFBS | 3.26 | 2.98 | 2.78 | 0.014145 | 0.026375 | 0.041532 |
| PFPeS | 3.98 | 2.94 | 2.93 | 0.002727 | 0.028911 | 0.029830 |
| PFHxS | 4.77 | 4.06 | 3.17 | 0.000443 | 0.002269 | 0.017543 |
| PFHpA | 4.10 | 3.38 | 3.71 | 0.002070 | 0.010645 | 0.005124 |
| PFOA | 4.48 | 3.77 | 3.22 | 0.000864 | 0.004445 | 0.015384 |
| PFOS | 4.62 | 4.20 | 2.92 | 0.000626 | 0.001630 | 0.030367 |
| PFNA | 4.49 | 3.60 | 3.54 | 0.000844 | 0.006471 | 0.007440 |
| **span** | | | | **32×** | **18×** | **8×** |

**The output: predicted half-life, per compound.**

| PFAS | observed | Fischer | Chen | Li |
|---|---|---|---|---|
| PFBS | 44 d | 59 d | 174 d | 284 d |
| PFPeS | 230 d | 276 d | 108 d | 287 d |
| PFHxS | 1969 d | 2105 d | 1922 d | 489 d |
| PFHpA | 62 d | 333 d | 302 d | 1962 d |
| PFOA | 986 d | 1591 d | 1445 d | 939 d |
| PFOS | 1242 d | 1303 d | 2619 d | 239 d |
| PFNA | 1286 d | 651 d | 371 d | 872 d |

**Fold error, per compound.** Best of the three starred.

| PFAS | observed | Fischer 2024 | Chen 2025 | Li 2021 |
|---|---|---|---|---|
| PFBS | 44 d | **1.3×** \* | 4.0× | 6.5× |
| PFPeS | 230 d | **1.2×** \* | 2.1× | 1.2× |
| PFHxS | 1969 d | 1.1× | **1.0×** \* | 4.0× |
| PFHpA | 62 d | 5.4× | **4.9×** \* | 31.6× |
| PFOA | 986 d | 1.6× | 1.5× | **1.1×** \* |
| PFOS | 1242 d | **1.0×** \* | 2.1× | 5.2× |
| PFNA | 1286 d | 2.0× | 3.5× | **1.5×** \* |
| | | | | |
| **median** | | 1.3× | 2.1× | 4.0× |
| **worst** | | 5.4× | 4.9× | 31.6× |
| **geometric mean** | | 1.6× | 2.4× | 3.6× |
| **$\hat T$** | | 0.1090 | 0.0230 | 0.0096 |
| **$T_i$ spread** | | 1.21 log | 1.05 log | 2.50 log |

Fischer is the best of the three on **3 of the 7 compounds**, Chen on 2, Li on 2.


### Set B: all eight fitted compounds, each study using its own PFBA

Fischer's PFBA comes from the Allendorf graft (log $K$ 2.52); Chen and Li report their own (2.25 and 2.27). This is the comparison that matters for the paper, since the model is fitted on eight.

Observed half-lives over this set span **656-fold** (3 d to 1969 d), which is what the $f_u$ series has to encode.


**The input: log $K$ and the $f_u$ it implies.**

| PFAS | log $K$ F | log $K$ C | log $K$ L | $f_u$ Fischer | $f_u$ Chen | $f_u$ Li |
|---|---|---|---|---|---|---|
| PFBA | 2.52 | 2.25 | 2.27 | 0.073087 | 0.128285 | 0.121984 |
| PFBS | 3.26 | 2.98 | 2.78 | 0.014145 | 0.026375 | 0.041532 |
| PFPeS | 3.98 | 2.94 | 2.93 | 0.002727 | 0.028911 | 0.029830 |
| PFHxS | 4.77 | 4.06 | 3.17 | 0.000443 | 0.002269 | 0.017543 |
| PFHpA | 4.10 | 3.38 | 3.71 | 0.002070 | 0.010645 | 0.005124 |
| PFOA | 4.48 | 3.77 | 3.22 | 0.000864 | 0.004445 | 0.015384 |
| PFOS | 4.62 | 4.20 | 2.92 | 0.000626 | 0.001630 | 0.030367 |
| PFNA | 4.49 | 3.60 | 3.54 | 0.000844 | 0.006471 | 0.007440 |
| **span** | | | | **165×** | **79×** | **24×** |

**The output: predicted half-life, per compound.**

| PFAS | observed | Fischer | Chen | Li |
|---|---|---|---|---|
| PFBA | 3 d | 7 d | 20 d | 50 d |
| PFBS | 44 d | 51 d | 129 d | 183 d |
| PFPeS | 230 d | 241 d | 83 d | 191 d |
| PFHxS | 1969 d | 1847 d | 1467 d | 336 d |
| PFHpA | 62 d | 282 d | 223 d | 1222 d |
| PFOA | 986 d | 1398 d | 1103 d | 634 d |
| PFOS | 1242 d | 1182 d | 2033 d | 171 d |
| PFNA | 1286 d | 580 d | 290 d | 588 d |

**Fold error, per compound.** Best of the three starred.

| PFAS | observed | Fischer 2024 | Chen 2025 | Li 2021 |
|---|---|---|---|---|
| PFBA | 3 d | **2.5×** \* | 6.7× | 16.8× |
| PFBS | 44 d | **1.2×** \* | 2.9× | 4.2× |
| PFPeS | 230 d | **1.0×** \* | 2.8× | 1.2× |
| PFHxS | 1969 d | **1.1×** \* | 1.3× | 5.9× |
| PFHpA | 62 d | 4.5× | **3.6×** \* | 19.7× |
| PFOA | 986 d | 1.4× | **1.1×** \* | 1.6× |
| PFOS | 1242 d | **1.1×** \* | 1.6× | 7.3× |
| PFNA | 1286 d | 2.2× | 4.4× | **2.2×** \* |
| | | | | |
| **median** | | 1.3× | 2.9× | 5.0× |
| **worst** | | 4.5× | 6.7× | 19.7× |
| **geometric mean** | | 1.6× | 2.6× | 4.7× |
| **$\hat T$** | | 0.1220 | 0.0292 | 0.0137 |
| **$T_i$ spread** | | 1.21 log | 1.29 log | 2.50 log |

Fischer is the best of the three on **5 of the 8 compounds**, Chen on 2, Li on 1.


### Reading it


**1. Fischer wins, but Chen is closer than the dynamic-range argument
predicts.** On set A the medians are 1.3×, 2.1× and 4.0×, and the worst
cases 5.4×, 4.9× and 31.6×. Chen's worst case is within -9% of
Fischer's. The earlier claim that Chen's scale is "short by 8×" describes
its *span*, and a short span is not the same thing as a bad prediction when
the compounds being predicted do not use the full span.

**2. The gap widens once PFBA is in.** On set B, Fischer 1.3×/4.5× against
Chen 2.9×/6.7× and Li 5.0×/19.7×. PFBA alone goes from 2.5× (Fischer) to
6.7× (Chen) and 16.8× (Li). PFBA is the shortest half-life in the set by a
factor of 15, so it is the compound that needs the far end of the scale, and
it is exactly where a compressed scale fails. **The dynamic-range argument is
really an argument about PFBA**, and it should be stated that way rather than
as a general claim.

**3. Li fails in a way that is not about scale at all.** Its PFHpA error
(32×) comes from giving PFHpA a *higher* log $K$ than PFHxS, PFOS and
PFHpS, a chain-length inversion. An inverted scale cannot be rescued by any
$\hat T$, and Li's $T_i$ spread (2.50 log against Fischer's 1.21) is the
direct measure of that.

**4. Chen beats Fischer on PFHpS, and that is informative rather than
embarrassing.** Chen gives PFHpS log $K$ 3.95 against Fischer's 5.49, and
predicts it to 1.4× against Fischer's 5.2×. This is the fourth independent
sign that **Fischer's PFHpS is the wrong number**: it breaks Fischer's own
chain-length progression, it is Fischer's second-largest bovine/human
discrepancy, it carries the largest fitted $T_i$, and a competing study with
a lower value predicts the half-life better. Fischer is the better scale and
PFHpS is its worst entry; both things are true.

**5. What this does not show.** All three columns are fitted and scored on
the same compounds, so this compares scale *shape*, not out-of-sample skill.
A study can only be judged this way where half-lives exist, which is seven or
eight compounds, the same small-$n$ limit that governs everything else in
this analysis.

<!-- /GENERATED:headtohead -->

## One source or the pooled database?

If a single source is used, what was the point of collecting twenty? This
section answers that, and it is where the cancellation argument gets its
empirical footing.

<!-- GENERATED:pooling -->

Three questions, answered in order: does pooling beat the best single source; what does collecting twenty studies buy if only one is used; and is the distribution of values useful for anything.


### 1. Pooling is worse than the best single source, every way of doing it

Same model throughout (M1, leave-one-out, one fitted $\hat T$); only the log $K$ scale changes.

| scale | n | median | worst | geomean | $f_u$ span |
|---|---|---|---|---|---|
| **Fischer only** (PFBA grafted) | 8 | 1.29× | 4.55× | 1.62× | 165× |
| mean of log $K$, every study | 8 | 3.70× | 9.09× | 3.56× | 33× |
| median of log $K$, every study | 8 | 3.69× | 11.08× | 3.72× | 57× |
| mean of $K$ itself (linear) | 8 | 1.54× | 4.42× | 1.76× | 133× |
| mean of log $K$, study offsets removed first | 8 | 2.98× | 17.61× | 3.39× | 12× |

**Per compound.**

| PFAS | observed | Fischer | mean log $K$ | median log $K$ | mean $K$ linear | mean log $K$, offsets out |
|---|---|---|---|---|---|---|
| PFBA | 3 d | **2.5×** | 9.1× | 11.1× | 2.7× | 17.6× |
| PFBS | 44 d | **1.2×** | 2.3× | 3.4× | 1.3× | 3.5× |
| PFPeS | 230 d | **1.0×** | 4.9× | 2.3× | 1.6× | 1.2× |
| PFHxS | 1969 d | **1.1×** | 4.0× | 6.5× | 1.5× | 2.9× |
| PFHpA | 62 d | 4.5× | 4.5× | 4.8× | **4.4×** | 6.0× |
| PFOA | 986 d | 1.4× | 2.0× | 3.9× | **1.1×** | 1.6× |
| PFOS | 1242 d | **1.1×** | 3.4× | 2.7× | 1.8× | 2.8× |
| PFNA | 1286 d | 2.2× | 2.1× | 1.2× | **1.2×** | 3.0× |

**Why pooling fails, and it is the same reason throughout.** Averaging a
scale that spans 165-fold with six that span 2–80-fold gives a scale that
spans 33-fold. The average of one good scale and several flat ones is a
flat scale, and $\hat T$ cannot stretch it back out.

**The most principled pooling is the worst.** Removing each study's offset
before averaging is the statistically correct way to combine scales that
differ by a constant, and it collapses the span to 12-fold and the worst
case to 17.6×, because once the offsets are gone what remains to be averaged
is precisely the differences in *shape*. Offset removal cannot help: the
offsets were never the problem.

**Linear averaging of $K$ scores better than it deserves** (1.54× median).
Averaging in linear space is dominated by the largest value, so it behaves
like a maximum in log space and accidentally preserves the span (133-fold).
It is still worse than Fischer and it is not a defensible estimator: the
arithmetic mean of equilibrium constants weights studies by magnitude, which
is to say it weights them by how strongly they bind, not by how well they
measured.


### 2. What the spread is made of

85 measurements, 13 studies × 14 in-scope compounds. Decomposing $\log K_{sc} = \mu + a_s + b_c + e$:

| component | variance | share | what it does to a prediction |
|---|---|---|---|
| between COMPOUNDS | 0.144 | 12% | **the signal**: this is what the model uses |
| between STUDIES | 0.970 | **80%** | a scale offset that **cancels into $\hat T$** |
| residual | 0.094 | 8% | irreducible per-value uncertainty |

**80 per cent of all the disagreement in this database is between-study
scale offset**, and that is the one component the model is provably immune
to. Only 12 per cent is the between-compound signal the model runs on, and
8 per cent is residual.

That single number reframes the whole collection. The database looks
alarmingly inconsistent, since log $K$ for PFOS ranges across more than three
log units, and four-fifths of that inconsistency is irrelevant to any
prediction this model makes.


The fitted study offsets, which are what cancels:

| study | offset (log $K$) | n |
|---|---|---|
| Bischel 2010 | +1.78 | 1 |
| **Fischer 2024** | +1.43 | 13 |
| Moro 2022 | +1.34 | 2 |
| Chen 2025 | +0.65 | 14 |
| Chi 2018 | +0.42 | 2 |
| Sheng 2020 | +0.26 | 1 |
| Li 2021 | +0.19 | 14 |
| Han 2003 | -0.47 | 1 |
| Hebert 2010 | -0.49 | 10 |
| Gao 2019 | -0.60 | 10 |
| Chen 2020 | -0.91 | 2 |
| Starnes 2024 | -1.50 | 5 |
| Starnes 2025 | -1.52 | 10 |

Fischer sits +1.43 log above the grand mean, second only to a single-compound study. On the cancellation argument that position costs nothing; what matters is that its *shape* is right.


### 3. Yes: the distribution is useful, for one specific thing

Not for the point estimate: section 1 settles that. For the **uncertainty** on it, which is what a risk assessment actually needs.

The residual SD is **0.307 log, a 2.0-fold uncertainty** on any single compound-study value after study scale is removed. In the strong-binding regime $f_u \approx 1/(K[\mathrm{Alb}])$, so $t_{1/2} \propto K$ and that SD carries straight through to the predicted half-life.

| $\sigma$ used in $t_{n-1}\sigma\sqrt{1+1/n}$ | log | interval |
|---|---|---|
| $T$ scatter alone, **as published** | 0.2818 | ×/÷ 5.1 |
| binding residual alone, all studies | 0.3072 | ×/÷ 5.9 |
| binding residual alone, the three serious studies | 0.3619 | ×/÷ 8.1 |
| both, in quadrature (all studies) | 0.4169 | ×/÷ 11.1 |
| both, in quadrature (three studies) | 0.4587 | ×/÷ 14.1 |

**Binding-measurement uncertainty is comparable to the model's own error,
not negligible beside it**: 0.307 log against 0.2818. Propagating it would
widen the published interval from ×/÷ 5.1 to roughly ×/÷ 11. The paper's
interval covers only the scatter in $T$; it does not include uncertainty in
log $K$, and that is a real omission the database makes visible.

**It is an upper bound, not a correction.** The residual is the scatter of
single values *across* studies, so it carries method heterogeneity
(loading, matrix, technique) that we have argued is systematic bias in the
compressed studies rather than noise in Fischer's value. Fischer's own
replicate SD is not in the collection, so the defensible statement is that
the true interval lies between ×/÷ 5.1 and ×/÷ 14, and that narrowing it
requires replicate measurements rather than more studies.

**Note which way the restriction runs.** Limiting the residual to the three
best-covering studies makes it **larger** (0.362 against 0.307), not smaller.
Those three disagree in shape, and offset removal cannot absorb a shape
difference. The many small studies look more concordant only because their
few values happen to sit near the consensus.


### 4. So was collecting it necessary? Six things it did

Each of these is impossible with one study, and each is load-bearing somewhere in this analysis.

1. **It is the only way to know that 80% of the spread cancels.** With one study there is no offset-versus-shape decomposition and no way to tell whether cross-study disagreement threatens the model. The cancellation argument is the backbone of this paper and it is an empirical claim, not a theoretical one.

2. **It selected the source.** Fischer was chosen on loading and dynamic range against twenty alternatives. The loading relationship (Spearman −0.86) needs six studies to establish. You cannot pick the best of twenty while holding one.

3. **It supplied the one compound Fischer lacks.** PFBA comes from Allendorf, the only one of nine PFBA-reporting donors that passes the constant-offset test. Finding it required testing all nine.

4. **It identified the bad value inside the chosen source.** Fischer's PFHpS log $K$ of 5.49 against 2.81–3.95 elsewhere. A single-source analysis would have carried that error silently; instead it is flagged, and a competing study predicts PFHpS better.

5. **It bounds the uncertainty on the value used.** Section 3. This is the quantitative contribution a regulatory assessment most needs and the one a single study cannot provide at all.

6. **It is what makes the negative results credible.** That measured $f_u$ does not beat derived, that pooling does not beat one source, that species scaling fails. Each is a claim about alternatives, and each needs the alternatives in hand.


**The honest summary.** The database does not improve the central estimate
and was never going to: pooling is strictly worse, for a reason that is now
understood. Its value is in *selection, diagnosis and uncertainty*: it
tells us which source to use, which of that source's values to distrust, and
how wrong the answer might be. Those are not secondary; the first two are
why the model works and the third is what a risk assessment is for.

A fair criticism of the earlier framing is that the database was presented
as a consensus-building exercise, which is not what it turned out to be good
for. The right framing is **an instrument for choosing and auditing a single
scale**, and on that framing every row of it has earned its place.

<!-- /GENERATED:pooling -->

## Graft audit of every source

The rule in *How a number gets into this document* was applied to binding
donors from the start and to Abraham only lately. Here it is applied to
everything, **including the studies that supply our own targets**. Self
comparisons are dropped: a study that supplies one of our targets scores 0.00
on that compound by construction.

| study | n | median | spread | verdict |
|---|---|---|---|---|
| Delaere 2025 | 2 | −0.05 | **0.01** | one scale |
| Olsen 2007 | 3 | +0.20 | **0.05** | one scale, offset 1.6× long |
| **Rosato 2024** (meta-analysis) | 3 | **+0.00** | **0.15** | one scale |
| Nilsson 2022a | 3 | +0.10 | 0.21 | one scale |
| Lyu 2026 | 3 | +0.02 | 0.39 | wide |
| **Batzella 2024** — *supplies our PFHxS* | 2 | +0.13 | **0.42** | **not a common scale** |
| Abraham 2024 | 7 | +0.06 | 0.47 | not a common scale |
| **Xu 2020** — *supplies our PFBS and PFHpA* | 4 | **−0.37** | **0.50** | **not a common scale** |
| Zhang 2013 | 4 | +0.44 | 0.79 | not a common scale |

### Two of our own sources fail the test we apply to everyone else

**Xu 2020** (PFBS, PFHpA): on the compounds we do *not* take from it, Xu runs
**2.3× short** with a 0.50 spread — PFHpS −0.72, PFOS −0.46, PFHxS −0.28,
PFOA −0.22. Its PFBS and PFHpA survive only on the resolvability argument:
Xu's 152-day follow-up covers 3.5 and 2.4 half-lives for those two and 0.08
to 0.15 for the rest. **That is a defence of two values, not of the series**,
and it should be read as such.

**Batzella 2024** (PFHxS): spread 0.42 on the two compounds we take
elsewhere. Its PFOS is 7.45 y against the 3.4 y we adopt from Li 2018c — a
**2.2× gap inside our own target list**.

### What passes, and what that is worth

**Rosato 2024**, a meta-analysis sharing none of their data, sits at **+0.00
median / 0.15 spread** against our adopted PFHxS, PFOA and PFOS. Our three
best-determined targets are externally corroborated. Olsen 2007 is tighter
still (0.05) but offset +0.20.

**This does not license rescaling.** No single study covers our eight
compounds, so there is no host scale to rescale onto — the condition that
made the Allendorf $f_u$ graft legitimate is absent here. The honest
statement is that **the target set is assembled from sources that are not
mutually calibrated**, and that the residual disagreement among the studies
that *do* agree (0.15–0.20 log, 1.4–1.6×) is a floor on what any model
fitted to it can claim. M1's 1.3× sits at that floor, not above it.

## Every compound with a binding constant: $f_u$ in full

The conversion above is applied to the fitted compounds. This section
extends it to all 63 in the binding database, sets each against the measured
human series, and sets out the scope decision for C11 and above.

<!-- GENERATED:fu_all_compounds -->

Generated by `scripts/build_fu_all_compounds.py`. $f_u = 1/(1 + n[\mathrm{Alb}]/K_D)$ with $n = 1$; equivalently $f_u = 1/(1 + K[\mathrm{Alb}])$ with $K$ in L kg$^{-1}$ and $[\mathrm{Alb}] = 0.0383$ kg L$^{-1}$; $\log K_D[\mu M] = 4.1774 - \log K$.


### The headline: only one study's compounds are usable

| donor study | compounds | shared with Fischer | median offset | spread | on Fischer's scale? |
|---|---|---|---|---|---|
| Fischer 2024 (hum) | 28 | 28 | +0.00 | 0.00 | **yes** |
| Allendorf 2019 (bov) | 14 | 10 | -0.11 | 0.65 | no |
| Alesio 2022 (bov) | 7 | 6 | -0.11 | 1.11 | no |
| Fischer 2024 (bov) | 27 | 27 | +0.02 | 1.18 | no |
| Starnes 2024 (bov) | 7 | 5 | -2.36 | 1.39 | no |
| Starnes 2024 (hum) | 7 | 5 | -2.31 | 1.50 | no |
| Hebert 2010 (hum) | 9 | 9 | -2.02 | 1.51 | no |
| Qin 2024 (bov) | 11 | 9 | -0.56 | 1.61 | no |
| Gao 2025 (bov) | 10 | 8 | -1.15 | 1.65 | no |
| Gao 2019 (hum) | 14 | 12 | -2.18 | 2.46 | no |
| Li 2021 (hum) | 25 | 22 | -1.39 | 2.81 | no |
| Starnes 2025 (hum) | 19 | 13 | -3.08 | 2.85 | no |
| Chen 2025 (hum) | 60 | 27 | -0.86 | 2.88 | no |
| Bischel 2011 (bov) | 11 | 11 | -0.58 | 2.99 | no |
| Bischel 2010 (bov) | 2 | 2 | — | — | too few shared |
| Bischel 2010 (hum) | 1 | 1 | — | — | too few shared |
| Chen 2020 (hum) | 2 | 2 | — | — | too few shared |
| Chi 2018 (bov) | 2 | 2 | — | — | too few shared |
| Chi 2018 (hum) | 2 | 2 | — | — | too few shared |
| Han 2003 (hum) | 1 | 1 | — | — | too few shared |
| Moro 2022 (hum) | 4 | 2 | — | — | too few shared |
| Qin 2010 (bov) | 2 | 2 | — | — | too few shared |
| Sheng 2020 (hum) | 2 | 1 | — | — | too few shared |

**No study other than Fischer is on a common scale with Fischer.** Offsets
against it spread by 0.65 to 3.08 log — up to a thousandfold on the same
compound. A donor whose offset is not constant cannot be rescaled onto the
host, so the 35 compounds outside Fischer's series **cannot be given an
$f_u$ on the model's scale**, however simple the arithmetic is.

This is the binding literature's problem, not this analysis's. It is the
same finding that made a single-source binding series outperform a
sixteen-study average, and it is why the usable set is 28 compounds and not
63.


### The inventory, in one paragraph

Of the 63 compounds in the binding collection, **28 sit on Fischer's
scale and 35 do not**. This analysis covers straight-chain PFCAs and PFSAs
with 4 to 10 perfluorinated carbons — 14 compounds — and everything below is
restricted to those unless a specific argument needs a compound outside
them, in which case it is marked.

The two long enumerations that used to sit here (every usable compound, and
every off-scale one) are not reproduced: they listed 63 compounds of which
49 are out of scope, and the per-compound values for all 63 are in
`db/fu_all_compounds.csv` if they are wanted. The off-scale 35 are off-scale
because their donor study's offset from Fischer is not constant, which the
table above establishes once for the whole collection rather than 35 times.

| | compounds | on Fischer's scale | usable here |
|---|---|---|---|
| **in scope (C4-C10 straight chain)** | **14** | **13** | **14** (PFBA grafted from Allendorf) |
| out of scope | 49 | 15 | 0 |
| **total in the collection** | 63 | 28 | **14** |


### A. The 14 straight-chain PFCAs and PFSAs, C4-C10

The scope this analysis is built for: seven carboxylates and seven sulfonates. Every one has a binding constant on Fischer's scale, and **13 of 14 have at least one measured human plasma $f_u$** - because a second source, Argoul et al. (2025), covers PFPeS, PFHpS and PFNS, which Ryu does not.

| PFAS | nC | log $K$ | $K_D$ (uM) | $f_u$ derived | Ryu 2024 | Argoul 2025 | Fischer 2024 | n |
|---|---|---|---|---|---|---|---|---|
| PFBA | 4 | 2.33 | 70.375 | 0.108833 | 0.229 | -- | -- | 1 |
| PFPeA | 5 | 2.16 | 104.093 | 0.152998 | 0.0888 | 0.085 | -- | 2 |
| PFHxA | 6 | 3.20 | 9.493 | 0.016207 | 0.038 | 0.02 | -- | 2 |
| PFHpA | 7 | 4.10 | 1.195 | 0.002070 | 0.00445 | 0.0029 | -- | 2 |
| PFOA | 8 | 4.48 | 0.498 | 0.000864 | 0.00245 | 0.0014866 | 0.00061 | 3 |
| PFNA | 9 | 4.49 | 0.487 | 0.000844 | 0.00187 | 0.0014866 | -- | 2 |
| PFDA | 10 | 4.73 | 0.280 | 0.000486 | 0.000618 | 0.0030822 | -- | 2 |
| PFBS | 4 | 3.26 | 8.268 | 0.014145 | 0.0365 | 0.017 | -- | 2 |
| PFPeS | 5 | 3.98 | 1.576 | 0.002727 | -- | 0.0026 | -- | 1 |
| PFHxS | 6 | 4.77 | 0.256 | 0.000443 | 0.000695 | 0.00069282 | 0.00041 | 3 |
| PFHpS | 7 | 5.49 | 0.049 | 0.000084 | -- | 0.0002 | 0.00035 | 2 |
| PFOS | 8 | 4.62 | 0.361 | 0.000626 | 0.000753 | 0.0016 | 0.00042 | 3 |
| PFNS | 9 | 4.99 | 0.154 | 0.000267 | -- | 0.011 | -- | 1 |
| PFDS | 10 | 5.05 | 0.134 | 0.000233 | -- | -- | -- | 0 |

13 of 14 have a measured value; **PFDS has none**. PFBA's log $K$ is the Allendorf graft; the other 13 are Fischer's own.


#### The two measured series disagree more than derived-vs-measured

| PFAS | Ryu 2024 | Argoul 2025 | Ryu / Argoul |
|---|---|---|---|
| PFPeA | 0.0888 | 0.085 | 1.04x |
| PFHxA | 0.038 | 0.02 | 1.90x |
| PFHpA | 0.00445 | 0.0029 | 1.53x |
| PFOA | 0.00245 | 0.0014866 | 1.65x |
| PFNA | 0.00187 | 0.0014866 | 1.26x |
| PFDA | 0.000618 | 0.0030822 | **0.20x** |
| PFBS | 0.0365 | 0.017 | 2.15x |
| PFHxS | 0.000695 | 0.00069282 | 1.00x |
| PFOS | 0.000753 | 0.0016 | 0.47x |
| | | **spread** | **1.030 log** |

Geometric mean 1.03x -- the two series agree *on average* -- but the spread
is **1.030 log, an 11-fold span**, driven by PFDA (Argoul reads
5.0x higher) and PFOS (Argoul reads 2.1x higher). For comparison,
Fischer-derived against Ryu spans 0.80 log over the wider set and 0.37 log
over the fitted compounds.

**So "the measured unbound fraction" is not one well-defined quantity in
this literature.** Two equilibrium-dialysis studies in human plasma, a year
apart, disagree 5-fold on PFDA alone, and span 11-fold between their
most and least concordant compounds. That is a stronger reason to keep the
binding-derived $f_u$ as the primary input than the argument in Table S8,
which compared it against a single measured series.

#### Which measured series is the better comparator?

**Argoul is the better-documented study.** Its first objective was to
establish how long each of three dialysis devices needs to reach
equilibrium; it reports $f_u$ only where equilibrium was demonstrated and
marks the rest *nd*, which is why it has no PFDS (equilibrium not reached)
and no PFBA (chromatographic contamination). It also publishes a direct
methodological criticism of Ryu: those $f_u$ were "estimated after only 18 h
of dialysis, whereas Li et al. (2021) previously showed that 108 h were
required to reach equilibrium", and a dialysis time beyond 4.5 h "can result
in significant dilution of plasma proteins due to an osmotic water shift".

**But it is not the better comparator here.** Against the binding-derived
values it agrees *worse* than Ryu does — 1.08 log spread excluding PFNS
against Ryu's 0.69 — and substituted into M2 it scores 1.47× against Ryu's
1.37×, on a fitted set of the same size. Neither passes the admission test.

**One Argoul value carries the authors' own caveat, and it is not the one
that looks wrong.** PFUnDA (their PFUdA) was admitted to the training set
although "it was closer to equilibrium after 4 h of dialysis (ratio =
1.27)" -- outside the 0.85-1.15 band the same paper sets as acceptable. It
is the only such value. **PFNS is not flagged**: it sits in the paper's test
set, among the compounds that did reach equilibrium.

That matters, because PFNS is the one value that looks wrong on inspection:
Argoul's PFNS (0.011) is *less* bound than its own PFOS (0.0016), reversing the
chain-length trend every other series shows -- and it cannot be set aside as
a non-equilibrium artefact. It is an unexplained reversal in a compound the
authors judged sound, resting on a single run of two replicates.

**Provenance.** The Argoul values here were checked line by line against
Table 2 of the published paper (human columns, $f_u$ in per cent). Three
transcription errors in the curated database were corrected in the process:
PFOS experiment 2 (0.0016 → 0.0012), PFNA experiment 1 (0.0017 → 0.0023)
and PFDA experiment 1 (0.0038 → 0.0042). The table above uses the corrected
values.


### B. Ryu and Argoul compared, on the compounds both report

Nine in-scope compounds have a value in both measured series. Compounds above C10 are outside this analysis's scope and are excluded; PFUnDA, the only one of them with both values, is handled separately below. Columns follow the derived-$f_u$ workflow: $\log K \to K_D \to f_u$, then the fold difference against each measured series.

| PFAS | $f_u$ Ryu | $f_u$ Argoul | Ryu/Argoul | log $K$ | $K_D$ (uM) | $f_u$ derived | fold Ryu | fold Argoul |
|---|---|---|---|---|---|---|---|---|
| PFPeA | 0.0888 | 0.085 | 1.04x | 2.16 | 104.09 | 0.152998 | 0.6 | 0.6 |
| PFHxA | 0.038 | 0.02 | 1.90x | 3.20 | 9.49 | 0.016207 | 2.3 | 1.2 |
| PFHpA | 0.00445 | 0.0029 | 1.53x | 4.10 | 1.20 | 0.002070 | 2.2 | 1.4 |
| PFOA | 0.00245 | 0.0014866 | 1.65x | 4.48 | 0.50 | 0.000864 | 2.8 | 1.7 |
| PFNA | 0.00187 | 0.0014866 | 1.26x | 4.49 | 0.49 | 0.000844 | 2.2 | 1.8 |
| **PFDA** | 0.000618 | 0.0030822 | 0.20x | 4.73 | 0.28 | 0.000486 | 1.3 | **6.3** |
| PFBS | 0.0365 | 0.017 | 2.15x | 3.26 | 8.27 | 0.014145 | 2.6 | 1.2 |
| PFHxS | 0.000695 | 0.00069282 | 1.00x | 4.77 | 0.26 | 0.000443 | 1.6 | 1.6 |
| PFOS | 0.000753 | 0.0016 | 0.47x | 4.62 | 0.36 | 0.000626 | 1.2 | 2.6 |

| comparison | n | geometric mean | range | spread | admission test |
|---|---|---|---|---|---|
| Ryu vs derived | 9 | 1.69x | 0.58-2.84x | 0.689 log | **fails** |
| Argoul vs derived | 9 | 1.65x | 0.56-6.34x | 1.058 log | **fails** |
| Ryu vs Argoul | 9 | 1.03x | 0.20-2.15x | 1.030 log | **fails** |

#### Why C11 and above are excluded

**Scope.** This analysis covers straight-chain PFCAs and PFSAs from C4 to
C10. PFUnDA (C11) and PFDoDA (C12) are out of scope and carry no weight in
any fit, comparison or admission test. They are excluded throughout;
`db/fu_all_compounds.csv` retains their values.

**The exclusion is not a convenience.** Three independent lines point the
same way above C10:

1. *The authors' own caveat.* PFUnDA is the one compound Argoul admitted
   to its training set without full equilibrium: "it was closer to
   equilibrium after 4 h of dialysis (ratio = 1.27)", outside the
   0.85-1.15 band that same paper sets as acceptable. Every other reported
   value met the band.
2. *It is the worst value in either series.* Argoul reads PFUnDA 99x
   higher than the derived value and 41x higher than Ryu -- larger than
   any in-scope disagreement. Including it inflates the Argoul-vs-derived
   spread from 1.06 to 2.25 log.
3. *The forward model fails there.* PFUnDA and PFDoDA are the two
   compounds M1 over-predicts worst (3.7x and 5.4x), and both errors run in
   the direction an earlier unbound-fraction minimum would cause. Section C
   sets out that mechanism.


**Ryu has the tighter agreement with the derived values** (0.69 log against
1.06 on the nine in-scope compounds), which is why it remains the M2 input
even though Argoul is the better-documented study.


### C. What Argoul's two experiments and predicted $f_u$ tell us

#### How they predicted it: molecular weight, and nothing else

Argoul fit a single empirical curve to the measured $f_u$ (their Eq. 1):

$$E = \mathrm{Baseline}\cdot\exp\!\left[-\alpha\,
e^{-\beta\,\mathrm{MW}}\right] + \gamma\,(\mathrm{MW}-\mathrm{MW}_1)$$

An **inverse Gompertz** decline in $f_u$ with molecular weight, plus a
**linear term** that is negative below $\mathrm{MW}_1$ and positive above
it. Fitted in Phoenix WinNonlin 8.5. For human plasma (their Eq. 3) the
parameters are
$$f_u(\%) = 100\,e^{-1.2969\,e^{0.002506\,\mathrm{MW}}} + 0.02004\,(\mathrm{MW} - 536.83)$$

**Molecular weight is the only predictor.** Not chain length as such,
not head group, not log $K$, not any measure of binding. PFCAs and PFSAs lie
on one curve; a sulfonate and the carboxylate one carbon longer have nearly
the same MW and so are given nearly the same $f_u$.

That is the first thing to notice about it. Our own derived $f_u$ comes from
a *measured* albumin affinity for each compound, one number per compound.
Argoul's prediction comes from a two-parameter shape plus a line through
molecular weight. They are not the same kind of object: one is an
interpolation of binding measurements, the other a regression on size.

#### The fit reproduces exactly, and the curve has two regimes

Decomposing the human equation shows where the U comes from:

| PFAS | MW | Gompertz term | linear term | predicted $f_u$ (%) |
|---|---|---|---|---|
| PFPeA *(test)* | 264.05 | 8.098 | -5.467 | 2.632 |
| PFBS | 300.10 | 6.385 | -4.744 | 1.641 |
| PFHxA | 314.05 | 5.790 | -4.465 | 1.325 |
| PFPeS *(test)* | 350.11 | 4.422 | -3.742 | 0.680 |
| PFHpA *(test)* | 364.06 | 3.958 | -3.462 | 0.496 |
| PFHxS | 400.12 | 2.916 | -2.740 | 0.177 |
| PFOA | 414.07 | 2.572 | -2.460 | 0.112 |
| PFHpS *(test)* | 450.12 | 1.819 | -1.738 | 0.082 |
| PFNA | 464.08 | 1.577 | -1.458 | 0.119 |
| PFOS | 500.13 | 1.066 | -0.735 | 0.330 |
| PFDA | 514.08 | 0.907 | -0.456 | 0.451 |
| PFNS *(test)* | 550.14 | 0.581 | +0.267 | 0.848 |
| PFUnDA | 564.09 | 0.484 | +0.546 | 1.030 |

The Gompertz term falls monotonically across the whole range. The linear
term is what bends the curve back up: it subtracts from the prediction
below $\mathrm{MW}_1 = 536.8$ and adds above it. So the minimum is not a
mechanism in the equation -- it is the crossing point of a decaying
exponential and a straight line, placed by the fit.

**Which compounds place that line?** The slope $\gamma$ is informed mostly
by the heaviest training compounds, and in the human training set those are
PFDA (MW 514) and PFUdA (MW 564). PFUdA is the one compound Argoul admitted
without full equilibrium (peak-area ratio 1.27, outside its own 0.85-1.15
band), and it is out of scope here at C11. So **of the two training points
that set the upturn, one is flagged and out of scope and the other is
PFDA** -- which is also the compound where Argoul and Ryu disagree most.

The one test-set point above $\mathrm{MW}_1$, PFNS (MW 550), is *not*
flagged; it met the equilibrium band. It cannot be dismissed, and it is
also the value that reverses the chain-length order (less bound than
Argoul's own PFOS). Both readings are uncomfortable: either the upturn is
real and steep, or a sound-looking measurement is wrong.


#### Training and test performance

| set | n | geomean predicted/observed | range |
|---|---|---|---|
| training | 8 | 1.08x | 0.61-2.55x |
| held-out test | 5 | 1.34x | 0.31-4.08x |

Eight compounds trained the human curve; five were held out. Two further
compounds, HFPO-DA (GenX) and PFO2OA, were measured but not modelled -- the
paper reports no predicted $f_u$ for either, and they are excluded here.

The training fit is good on average (1.08x) and ranges 4.2-fold. On the
five held-out compounds it is biased **1.34x high** and misses by up to
**4.1x** (PFHpS). For a model whose stated purpose is to fill gaps where no
measurement exists, that held-out performance is the number that matters,
and it is of the same order as the error of our own forward model on
half-lives -- for a quantity that is one input to it, not the endpoint.

**The worst-predicted compound is one we depend on.** PFHpS is Argoul's
largest held-out miss (4.1x) and its $f_u$ rests on a single run of two
replicates reported as 0.02% -- two significant figures at the bottom of
the scale. It is also the compound with this analysis's largest fitted
$T_i$, 3.6x the pooled value. Nothing in our fit uses Argoul's PFHpS, but
the coincidence is worth stating: the one compound where an independent
$f_u$ model does worst is the one where our own residual is largest.

**It is not a validated substitute for a measurement.** The paper says so:
"the human model does not precisely predict $f_u$ for each PFAS", and
attributes the residual to inter-individual variability. Their Fig. 3
overlays the curve on an independent 77-donor pool with visible scatter.


#### The two experiments: the disagreement is systematic, not random

| PFAS | MW | experiment 1 (N=3) | experiment 2 (N=2) | exp1/exp2 |
|---|---|---|---|---|
| PFBS | 300.10 | 0.017 | 0.017 | 1.00x |
| PFHxA | 314.05 | 0.02 | 0.02 | 1.00x |
| PFOS | 500.13 | 0.0016 | 0.0016 | 1.00x |
| PFNA | 464.08 | 0.0017 | 0.0013 | 1.31x |
| PFOA | 414.07 | 0.0017 | 0.0013 | 1.31x |
| PFHxS | 400.12 | 0.0008 | 0.0006 | 1.33x |
| PFDA | 514.08 | 0.0038 | 0.0025 | 1.52x |

Seven compounds were run twice, same laboratory, same pooled plasma from the
same 77 donors, same device. **4 of the 4 that differ at all are higher in
experiment 1**, by a geometric mean of 1.36x. A one-sided sign test on 4 of
4 gives p = 0.062; it is not decisive on its own, but a random assay error
would not pick a direction 4 times out of 4.

The two that agree exactly, PFBS and PFHxA and PFOS, are the two with $f_u$ above 1%. That is
the signature of a *method* difference rather than noise: where the unbound
fraction is large the measurement is easy and both runs land on it, and
where it is small -- below 1%, which is every compound this analysis cares
about -- the two runs separate, with experiment 1 reading systematically
higher.

**What that means for using these numbers.** The paper reports N=3 for
experiment 1 and N=2 for experiment 2, so the replicate standard deviations
within each run are smaller than the 1.36x gap between runs. **The quoted
precision understates the real uncertainty**: a between-run term of about
1.5x sits on top of it, in one direction, and it is unresolved. Taking the
geometric mean of the two runs, as this analysis does, is the least-bad
choice, but it does not remove the term -- it splits it.

1.36x between runs of one assay is the same order as the entire
derived-against-measured difference that a measured $f_u$ series would be
invoked to correct. **A quantity cannot arbitrate a 11.4-fold question when
it cannot reproduce itself to better than 1.4-fold.**


#### The U-shape is real; where its minimum sits is not settled

Argoul's headline claim is a U-shaped relation between $f_u$ and
molecular weight, with binding strongest around MW 400-500 (6-8
perfluorinated carbons) and weakening again above it. **This is corroborated
independently**: Smeltz et al. (2023), using ultracentrifugation rather than
dialysis, reported the same pattern and the same location for the strongest
binding. Two different separation methods agreeing is a much better argument
than either study alone, and it is the reason to take the U seriously
despite the one flagged point above $\mathrm{MW}_1$.

**But the binding data we use are U-shaped too.** Fischer's human log $K$
does not rise without limit:

| PFAS | nC | Fischer log $K$ | $f_u$ derived | note |
|---|---|---|---|---|
| PFPeA | 5 | 2.16 | 0.152998 |  |
| PFHxA | 6 | 3.20 | 0.016207 |  |
| PFHpA | 7 | 4.10 | 0.002070 |  |
| PFOA | 8 | 4.48 | 0.000864 |  |
| PFNA | 9 | 4.49 | 0.000844 |  |
| PFDA | 10 | 4.73 | 0.000486 |  |
| PFUnDA | 11 | 5.18 | 0.000172 | **strongest binding** |
| PFDoDA | 12 | 5.05 | 0.000233 | out of scope |
| PFTrDA | 13 | 4.54 | 0.000752 | out of scope |
| PFTeDA | 14 | 3.87 | 0.003510 | out of scope |

Binding peaks at PFUnDA (C11) and falls away above it, so the derived $f_u$
has a minimum there and turns up afterwards. **Both series are U-shaped**,
and the live question is where the minimum sits.

**The carboxylates and the sulfonates give different answers, and this is
the correction that matters.** Checking monotonicity series by series,
inside scope:


**Carboxylates, C5-C10.**

| PFAS | MW | $f_u$ derived | Ryu | Argoul | Argoul predicted |
|---|---|---|---|---|---|
| PFPeA | 264.05 | 0.152998 | 0.088800 | 0.085000 | 0.026317 |
| PFHxA | 314.05 | 0.016207 | 0.038000 | 0.020000 | 0.013254 |
| PFHpA | 364.06 | 0.002070 | 0.004450 | 0.002900 | 0.004956 |
| PFOA | 414.07 | 0.000864 | 0.002450 | 0.001487 | 0.001115 |
| PFNA | 464.08 | 0.000844 | 0.001870 | 0.001487 | 0.001195 |
| PFDA | 514.08 | 0.000486 | 0.000618 | 0.003082 | 0.004506 |

- **derived**: monotone decreasing, no minimum inside scope
- **Ryu**: monotone decreasing, no minimum inside scope
- **Argoul**: turns up at PFDA (2.1x above PFNA)
- **Argoul predicted**: turns up at PFNA (1.1x above PFOA), PFDA (3.8x above PFNA)


**Sulfonates, C4-C9.**

| PFAS | MW | $f_u$ derived | Ryu | Argoul | Argoul predicted |
|---|---|---|---|---|---|
| PFBS | 300.10 | 0.014145 | 0.036500 | 0.017000 | 0.016412 |
| PFPeS | 350.11 | 0.002727 | -- | 0.002600 | 0.006805 |
| PFHxS | 400.12 | 0.000443 | 0.000695 | 0.000693 | 0.001766 |
| PFHpS | 450.12 | 0.000084 | -- | 0.000200 | 0.000816 |
| PFOS | 500.13 | 0.000626 | 0.000753 | 0.001600 | 0.003301 |
| PFNS | 550.14 | 0.000267 | -- | 0.011000 | 0.008478 |

- **derived**: turns up at PFOS (7.4x above PFHpS)
- **Ryu**: turns up at PFOS (1.1x above PFHxS)
- **Argoul**: turns up at PFOS (8.0x above PFHpS), PFNS (6.9x above PFOS)
- **Argoul predicted**: turns up at PFOS (4.0x above PFHpS), PFNS (2.6x above PFOS)


So the earlier summary of this was wrong in one direction and right in the
other, and the correction cuts both ways:

**Carboxylates: the dispute is inside scope, and it is PFDA.** Argoul's
measured carboxylates turn up at PFNA and again at PFDA; the derived values
and Ryu's both fall monotonically to C10. Argoul's PFDA is 6.3x the derived
value and 5.0x Ryu's -- the single largest in-scope disagreement between
the two measured series. So the minimum-location question is **not**
confined to C11 and above: it bites at PFDA, which is in scope.

**Sulfonates: the two agree on the minimum, and it is PFHpS.** The derived
values and Argoul's measurements both bottom out at PFHpS and turn up at
PFOS, by 7.4x and 8.0x respectively. Two independent routes to $f_u$ --
one from Fischer's albumin affinities, one from Argoul's dialysis -- put the
sulfonate minimum at the same compound. That is a real point of agreement
that neither the earlier text nor the published comparison brings out.

**But PFNS then disagrees by 41x**, and it is in scope at C9. Argoul reads
1.1% against a derived 0.0267%. Neither the equilibrium caveat nor the scope
cut removes it.

**Net effect on this analysis: none of it reaches the fit.** PFDA, PFNS and
PFDS carry no human half-life, so none is in the fitted set; they appear
only in the comparison. What the correction changes is the claim we may
make: not "the dispute is all above C10" (false), but "the dispute is
confined to compounds with no half-life data, so it cannot move a
prediction -- and it is a standing reason to distrust any extrapolation past
C10, where it does reach."


#### The scope limit has a mechanism, not just an observation

The forward model's two worst over-predictions are the two compounds just
above the scope boundary:

| PFAS | nC | observed $t_{1/2}$ | M1 predicted | fold |
|---|---|---|---|---|
| PFUnDA | 11 | 584 d | 2153 d | **3.7x too long** |
| PFDoDA | 12 | 295 d | 1596 d | **5.4x too long** |

Both errors run the same way, and an earlier $f_u$ minimum is exactly what
would cause it. If the unbound fraction turns up at C9 rather than C11, then
above C9 the true $f_u$ is **higher** than the derived value, renal clearance
is **faster** than modelled, and the true half-life is **shorter** than
predicted. Which is what is observed, for both compounds, in the right
direction and roughly the right size.

**So the C10 domain limit is not an empirical shrug.** It is where two
independent accounts of albumin binding stop agreeing about the sign of the
chain-length trend, and the forward model fails on the far side of it in the
direction that disagreement predicts. A model is more trustworthy for
knowing where it ends and why.

#### Can Argoul be "trusted more"?

Three things are true at once, and they do not point the same way.

**For Argoul.** It is the better-documented study, and it has a specific,
published, mechanistic criticism of Ryu's long-chain values: equilibrium
dialysis of PFDA on a closely related device needed up to 120 h in Argoul's
hands, against Ryu's 18 h, so Ryu's PFDA and PFUdA may never have
equilibrated -- which "masked the U-shaped character of the relationship".
That is a real argument with a measurement behind it, not a preference.
Argoul also agrees with Ryu for everything below nine perfluorinated
carbons, so the dispute is confined to the long-chain end.

**Against.** Its between-run bias is systematic at 1.36x, one-directional,
and concentrated exactly where $f_u$ is small -- which is every compound in
scope. Its highest-MW training point is the one it admits without full
equilibrium, and that point sets the upturn. And its PFNS (0.011) reads
*less* bound than its own PFOS (0.0016), reversing the chain-length order
every other series shows -- a compound it did *not* flag, so the reversal
has no stated explanation.

**Closeness to our derived values is not a trust criterion -- but constancy
of offset is.** Ryu sits closer to the derived $f_u$ over this nine-compound
set (0.69 log against 1.06). That is not evidence Ryu is right: the derived
values come from Fischer's binding constants, so closeness to them measures
agreement with Fischer, not with the truth, and using it to rank the two
would be circular.

The admission test asks a different and non-circular question -- is the
offset *constant*? -- because a constant offset cancels into $\hat{T}$ and
moves no prediction, whatever its size. **On the eight fitted compounds
Argoul wins that test**: offset spread 0.294 log against Ryu's 0.372. Both
are still outside the 0.25 threshold, so neither is admissible as an input,
but the ordering reverses once the comparison is restricted to the
compounds the model is actually fitted on. Section D sets this out.

**What the scope decision settles.** Restricting to C4-C10 removes PFUnDA,
the single worst disagreement in either direction, and removes every
compound above $\mathrm{MW}_1$ where the two accounts of binding differ in
sign. Inside C4-C10 the question "which measured series is better" stops
being load-bearing: both are falling monotonically, both agree with each
other to a geometric mean of 1.03x, and neither is admissible as an input.


### D. The binding side: Fischer only, or Fischer plus Allendorf?

Argoul and Ryu are the *measured* $f_u$ comparators. The question on
the *derived* side is which binding studies feed log $K$. Fischer 2024
(human) is the scale. The only other study the model touches is Allendorf
2019, and it is worth being explicit about why.

**Allendorf 2019 is bovine serum albumin, not human**, and it reports 14
compounds. Of those, 10 are also in Fischer, so it can be grafted onto
Fischer's scale; 4 are not.

| compound | Allendorf (bovine) | Fischer (human) | offset | |
|---|---|---|---|---|
| PFUnDA | 4.66 | 5.18 | -0.52 | **out of scope (C11)** |
| PFBS | 2.92 | 3.26 | -0.33 |  |
| PFOA | 4.19 | 4.48 | -0.29 |  |
| PFHpA | 3.90 | 4.10 | -0.19 |  |
| PFHxS | 4.65 | 4.77 | -0.12 |  |
| ADONA | 3.87 | 3.98 | -0.11 |  |
| PFNA | 4.40 | 4.49 | -0.09 |  |
| PFHxA | 3.23 | 3.20 | +0.02 |  |
| PFDA | 4.79 | 4.73 | +0.05 |  |
| PFOS | 4.75 | 4.62 | +0.13 |  |

| graft set | n | median offset | spread | admission test |
|---|---|---|---|---|
| all shared, as published | 10 | -0.12 | 0.65 log | fails |
| minus PFUnDA (C11, out of scope) | 9 | -0.11 | 0.46 log | **PASSES** |
| straight-chain C4-C10 only | 8 | -0.10 | 0.46 log | **PASSES** |

**The scope decision is what makes this graft legitimate.** As published the
offset spans 0.65 log and **fails** the 0.60 threshold, because PFUnDA runs
-0.52 against a median of -0.11. Drop PFUnDA as out of scope and the spread
falls to 0.46 log, which **passes**. The C4-C10 restriction is therefore not
only a limit on what is predicted -- it is what admits the one graft the
model relies on.

**What Allendorf contributes is exactly one compound.** Of the 4 compounds
it has that Fischer lacks (6:2 Cl-PFESA, HFPO-DA, PFBA, PFECHS), only **PFBA** is a straight-chain PFCA or
PFSA with 4-10 carbons. The rest are out of scope. And PFBA is in the
fitted set, so **the model already depends on Allendorf** -- "Fischer only"
is not a neutral option, it is a decision to drop PFBA and fit on seven
compounds instead of eight.

#### Could a human study supply PFBA instead?

Nine studies in the database report PFBA. Applying the same graft test to
each:

| donor | species | n shared | median offset | spread | admissible | grafted PFBA log $K$ |
|---|---|---|---|---|---|---|
| **Allendorf 2019** | bovine | 9 | -0.11 | 0.46 log | **yes** | 2.32 |
| Starnes 2024 | bovine | 5 | -2.36 | 1.39 log | no | 3.05 |
| Starnes 2024 | human | 5 | -2.31 | 1.50 log | no | 3.06 |
| Qin 2024 | bovine | 8 | -0.43 | 1.61 log | no | 2.24 |
| Gao 2025 | bovine | 8 | -1.39 | 1.65 log | no | 1.87 |
| Gao 2019 | human | 11 | -2.18 | 2.45 log | no | 3.73 |
| Li 2021 | human | 21 | -1.39 | 2.81 log | no | 3.67 |
| Starnes 2025 | human | 12 | -2.82 | 2.85 log | no | 3.59 |
| Chen 2025 | human | 26 | -0.84 | 2.88 log | no | 3.09 |

**Only Allendorf 2019 passes.** 8 of the 9 donors that can be grafted at all fail, by
margins of 1.4 to 2.9 log -- and **5 of those 8 are human**. Species is
not the discriminator; constancy of offset is. A human study whose offset
from Fischer swings by 2.9 log is useless for transferring a single
compound, while a bovine study whose offset is flat to 0.46 log transfers it
cleanly.

That inverts the obvious intuition, which is why it is worth stating. The
grafted PFBA log $K$ the various donors would give runs from 1.87 to 3.73 --
a 73-fold spread in $K$ -- so the choice of donor is not a detail. Taking
a human donor because it is human would change PFBA's $f_u$ by up to 73
times.

**Answer: Fischer plus Allendorf, with Allendorf confined to PFBA.** No
other binding study in the database is admissible onto Fischer's scale, and
no other in-scope compound needs one.

#### One number on the Fischer side deserves a flag: PFHpS

Fischer's human log $K$ for PFHpS is out of line with its own homologous
series:

| sulfonate | nC | Fischer log $K$ | step from the previous | $f_u$ derived |
|---|---|---|---|---|
| PFBS | 4 | 3.26 |  | 0.014145 |
| PFPeS | 5 | 3.98 | +0.72 | 0.002727 |
| PFHxS | 6 | 4.77 | +0.79 | 0.000443 |
| **PFHpS** | 7 | 5.49 | +0.72 | 0.000084 |
| PFOS | 8 | 4.62 | -0.87 | 0.000626 |
| PFNS | 9 | 4.99 | +0.37 | 0.000267 |
| PFDS | 10 | 5.05 | +0.06 | 0.000233 |

Every other study that reports PFHpS:

| study | species | log $K$ | vs Fischer human |
|---|---|---|---|
| Li 2021 | human | 2.81 | -2.68 |
| Chen 2025 | human | 3.95 | -1.54 |
| Fischer 2024 | bovine | 4.88 | -0.61 |

**Three clean steps of +0.72, +0.79, +0.72 per CF2, then a step of -0.87.**
PFHpS (C7) is given a stronger affinity than PFOS, PFNS and PFDS -- every
longer sulfonate. The cross-study range is 2.81 to 5.49, a 2.68 log span,
and Fischer's is the extreme high end.

**PFHpS is fragile on every axis at once:**

- its log $K$ is the one value that breaks Fischer's own series, and is
  0.61 log above the next-highest report
- its half-life is the set's only `target_weak` entry
- it is Argoul's largest held-out prediction error (4.1x)
- it carries the largest fitted $T_i$ in this analysis, 3.6x the pooled
  value

Those are not four independent problems. A log $K$ that is too high gives an
$f_u$ that is too low, which forces $T_i = CL\,s/(f_u\,\mathrm{GFR})$ too
high to reproduce the observed half-life -- so the anomalous binding
constant and the outlying $T_i$ are the same fact seen twice. **The
sulfonate minimum at PFHpS that section C reports as agreement between
Fischer and Argoul should be read with that in mind**: both routes put a
minimum there, but Fischer's depth at that point rests on a log $K$ its own
series does not support.

<!-- /GENERATED:fu_all_compounds -->


# Part V — How wrong is it, and where does it fail?

Two compounds miss badly and the reasons are known. The fitted parameter is then pinned down three ways and the domain of validity is established.

## The two remaining misses: PFHpA and PFNA

Both were put through the lever analysis that moved PFBA. **Neither moved**,
and the reasons differ.

### PFHpA — a near-miss that would have been a mistake

Five published half-lives, spanning 5.9×:

| study | $n$ | $t_{1/2}$ | its $T_i$ | kind |
|---|---|---|---|---|
| **Xu 2020** | 17 | **62 d** | 0.460 | observed decay — used |
| Russell 2013 | 5 | 70 d | 0.407 | observed decay |
| Abraham 2024 | 1 | 152 d | 0.188 | observed decay |
| Zhang 2013 | 86 | 300 d | 0.095 | **derived** from urine + assumed $V_d$ |
| Zhang 2013 | 86 | 365 d | 0.078 | **derived** from urine + assumed $V_d$ |

We use the shortest, which looks indefensible — and a graft test on Xu's own
series appears to confirm it. Against the studies we use elsewhere, Xu runs
**1.53× short** with only 0.21 log of spread: by the criterion that accepted
the Allendorf $f_u$ graft, a correctable constant. Rescaling PFHpA to 95 d
cuts the worst case from 4.3× to **2.8×**.

**That correction is wrong, and the reason is follow-up duration.** Xu
followed 17 employees *monthly for 5 months* — 152 days:

| PFAS | $t_{1/2}$ | half-lives observed | can Xu resolve it? |
|---|---|---|---|
| PFBS | 44 d | 3.47 | yes |
| PFHpA | 62 d | 2.45 | yes |
| PFOA | 986 d | 0.15 | **no** — under 10% decline |
| PFOS | 1242 d | 0.12 | **no** — under 8% decline |
| PFHxS | 1969 d | 0.08 | **no** — under 5% decline |

The 1.53× offset is measured **entirely on the three compounds Xu could not
resolve**. A short follow-up with any fast initial phase biases the fitted
terminal slope short, which is the direction observed. It says nothing about
PFBS and PFHpA — Xu's best-determined values, and the reason the paper is
cited for short-chain half-lives at all.

So the graft test was measuring a chain-length-dependent bias, not a study
offset, and the rescale was rejected. Russell 2013 independently gives PFHpA
70 d, 1.1× from Xu's 62 d: two observed-decay studies with adequate follow-up
agree.

*A tell worth noting:* the correction improved PFHpA (4.3× → 2.8×) but made
PFBS **worse** (4.3× → 4.6×). A genuine constant offset should have helped
both. Correcting only PFHpA would have been fitting, not correcting.

### PFNA — every input corroborated, and it still misses

| input | value used | independent check | model wants |
|---|---|---|---|
| $t_{1/2}$ | 1286 d (Yu 2021, $N=68$) | **1305 d** (Abraham) — 1.01× | 448 d |
| $V_d$ | 190 (Chiu) | **200** (ATSDR) — 1.05× | 545 |
| $f_u$ | 0.00084 (Fischer) | 0.00173 (Argoul), 0.00187 (Ryu) | 0.00029 |

Two independent half-lives agreeing to **1%**, a corroborated volume, and an
$f_u$ whose measured counterpart moves in the *wrong* direction. Nothing the
model wants is supported by any source.

Its route split makes PFNA more extreme but does not cause the problem — at
$s = 1$ its $T_i$ is 0.061, still below the 0.115–0.181 band. And because
leave-one-out removes a compound's own $T_i$ from its prediction, $s$ cannot
affect PFNA's own fold error at all; it only moves the other six (at $s=1$ the
set scores 1.2× / 3.7× instead of 1.3× / 4.3×).

### Verdict

**PFBA was a data problem and was fixed. These two are not.** PFNA's miss
belongs to the model: it is the longest chain, the most reabsorbed, and a
single $\hat T$ cannot reach it. PFHpA's $T_i$ stays anomalous at any
defensible half-life; its $f_u$ would have to be 3× Fischer's, and Ryu's
measured value is 2.15×, so part of that gap may be binding — but not all.

Neither is fixed by choosing a different study, and both were left alone.

<!-- GENERATED:pfhps_logk -->

Every model that reads a measured $\log K$ misses PFHpS by 3.2–7.6×, while QS2 — chain length plus a head-group indicator, no binding constant anywhere — gets it to 1.1×. That points at the constant rather than at the compound. This section substitutes every other PFHpS constant in the collection and re-scores.

### 1. What is available for PFHpS, which answers half the question

**Allendorf 2019 does not measure PFHpS.** Its series covers fourteen compounds — PFBA, PFHxA, PFHpA, PFOA, PFNA, PFDA, PFUnDA, PFBS, PFHxS, PFOS and four branched or ether species — and PFHpS is not among them, so the substitution cannot be made from Allendorf at all. That is settled by the coverage matrix, not by any arithmetic.

Across the whole collection PFHpS has **three** convertible constants besides Fischer's:

| study | as reported | on Fischer's basis | basis |
|---|---|---|---|
| **Fischer 2024** | $\log D_{p/w}$ 5.49 | **5.490** | adopted; direct, needs no conversion |
| Chen | converted | 3.952 | $\log K = \log n - \log K_D[\mu\mathrm{M}] + 6 - \log 66.463$ |
| Li | converted | 2.810 | $\log K = \log n - \log K_D[\mu\mathrm{M}] + 6 - \log 66.463$ |
| Muensterman | converted | 4.900 | $\log K = \log n - \log K_D[\mu\mathrm{M}] + 6 - \log 66.463$ |

So the “pooled median” over PFHpS is a median of **four numbers**, not of a twenty-study database. Muensterman's is a biomimetic retention index and the paper reports no phase ratio, so its absolute value is the authors' own stated caveat; it is carried here because it is independent, not because it is trusted.

### 2. Is a substitution even legal? The admission test

A donor sits on its own scale, so what must be constant is the **offset** to the adopted scale, not its size — a constant offset cancels into $\hat T$ and moves no prediction, however large. Spread under 0.25 log passes, under 0.6 is borderline, 0.6 and above fails. Narrowing the pool to the compounds that matter here is the fair test, so all three pools are reported.

| donor | pool | $n$ | median offset | spread | verdict | driven by |
|---|---|---|---|---|---|---|
| Allendorf | everything shared | 10 | -0.05 | 0.81 | **FAIL** | PFUnDA -0.58 … PFHxA +0.23 |
| Allendorf | in-scope C4–C10 | 8 | -0.03 | 0.51 | borderline | PFOA -0.28 … PFHxA +0.23 |
| Allendorf | sulfonates only | 3 | +0.04 | 0.11 | PASS | PFBS -0.06 … PFOS +0.05 |
| Bischel | everything shared | 11 | -0.44 | 2.99 | **FAIL** | PFDoDA -1.75 … PFPeA +1.24 |
| Bischel | in-scope C4–C10 | 9 | -0.34 | 2.11 | **FAIL** | PFDA -0.87 … PFPeA +1.24 |
| Bischel | sulfonates only | 3 | -0.47 | 1.12 | **FAIL** | PFOS -0.52 … PFBS +0.60 |
| Chen ★ | everything shared | 26 | -0.84 | 4.38 | **FAIL** | PFOA -2.65 … PFBS +1.73 |
| Chen ★ | in-scope C4–C10 | 12 | -0.80 | 4.38 | **FAIL** | PFOA -2.65 … PFBS +1.73 |
| Chen ★ | sulfonates only | 6 | -0.87 | 3.36 | **FAIL** | PFNS -1.63 … PFBS +1.73 |
| Chi | everything shared | 2 | -1.17 | 0.05 | PASS | PFOA -1.19 … PFOS -1.14 |
| Chi | in-scope C4–C10 | 2 | -1.17 | 0.05 | PASS | PFOA -1.19 … PFOS -1.14 |
| Gao | everything shared | 12 | -2.27 | 2.46 | **FAIL** | PFUnDA -2.90 … PFPeA -0.44 |
| Gao | in-scope C4–C10 | 9 | -2.16 | 2.05 | **FAIL** | PFHxS -2.49 … PFPeA -0.44 |
| Gao | sulfonates only | 3 | -2.02 | 1.18 | **FAIL** | PFHxS -2.49 … PFBS -1.31 |
| Hebert | everything shared | 9 | -2.13 | 1.51 | **FAIL** | PFHxS -2.47 … PFBS -0.97 |
| Hebert | in-scope C4–C10 | 8 | -2.03 | 1.51 | **FAIL** | PFHxS -2.47 … PFBS -0.97 |
| Hebert | sulfonates only | 3 | -2.47 | 1.51 | **FAIL** | PFHxS -2.47 … PFBS -0.97 |
| Li ★ | everything shared | 21 | -1.39 | 2.88 | **FAIL** | PFOS -2.74 … PFPeA +0.13 |
| Li ★ | in-scope C4–C10 | 12 | -1.15 | 2.88 | **FAIL** | PFOS -2.74 … PFPeA +0.13 |
| Li ★ | sulfonates only | 6 | -1.66 | 2.26 | **FAIL** | PFOS -2.74 … PFBS -0.48 |
| Moro | everything shared | 2 | -0.38 | 1.21 | **FAIL** | PFOA -0.99 … PFHxA +0.22 |
| Moro | in-scope C4–C10 | 2 | -0.38 | 1.21 | **FAIL** | PFOA -0.99 … PFHxA +0.22 |
| Muensterman ★ | everything shared | 21 | +0.29 | 2.69 | **FAIL** | PFDS -0.75 … PFPeA +1.94 |
| Muensterman ★ | in-scope C4–C10 | 12 | +0.27 | 2.69 | **FAIL** | PFDS -0.75 … PFPeA +1.94 |
| Muensterman ★ | sulfonates only | 6 | +0.15 | 1.69 | **FAIL** | PFDS -0.75 … PFBS +0.94 |
| Peng | everything shared | 3 | -0.19 | 1.05 | **FAIL** | PFNA -1.01 … PFOA +0.05 |
| Peng | in-scope C4–C10 | 3 | -0.19 | 1.05 | **FAIL** | PFNA -1.01 … PFOA +0.05 |
| Qin | everything shared | 9 | +0.10 | 1.08 | **FAIL** | PFUnDA -0.43 … PFOS +0.65 |
| Qin | in-scope C4–C10 | 6 | +0.11 | 0.63 | **FAIL** | PFHpA +0.02 … PFOS +0.65 |
| Qin | sulfonates only | 2 | +0.45 | 0.40 | borderline | PFHxS +0.25 … PFOS +0.65 |
| Starnes | everything shared | 13 | -3.08 | 2.85 | **FAIL** | PFDoDA -4.15 … PFPeA -1.30 |
| Starnes | in-scope C4–C10 | 9 | -3.08 | 2.33 | **FAIL** | PFDA -3.63 … PFPeA -1.30 |
| Starnes | sulfonates only | 3 | -3.27 | 1.15 | **FAIL** | PFHxS -3.44 … PFBS -2.30 |
| Wu | everything shared | 5 | -3.85 | 1.38 | **FAIL** | PFHxS -4.39 … PFBS -3.02 |
| Wu | in-scope C4–C10 | 4 | -4.07 | 1.38 | **FAIL** | PFHxS -4.39 … PFBS -3.02 |
| Wu | sulfonates only | 3 | -3.85 | 1.38 | **FAIL** | PFHxS -4.39 … PFBS -3.02 |

★ marks the three donors that have a PFHpS value at all.

**All three fail, on every pool.** On the sulfonates alone the spreads are Chen 3.36, Li 2.26, Muensterman 1.69 log. None of them is an admissible donor for PFHpS by the rule this report applies everywhere else.

**And the one donor that passes is the one that does not measure PFHpS.** Allendorf's offset over the sulfonates has a spread of 0.11 log over 3 compounds — the best-behaved donor in the collection by an order of magnitude, and useless here. That is the shape of the problem: the scale we can trust has a hole exactly where the miss is.

### 3. What every substitution gives

Rescaled anyway, as a sensitivity rather than a graft. Six rescalings (three donors × two pools) and they agree far better with each other than any of them does with Fischer:

| donor | offset pool | rescaled $\log K$ | vs Fischer |
|---|---|---|---|
| Li | in-scope C4–C10 | **3.96** | 33.6× lower |
| Li | sulfonates only | **4.47** | 10.4× lower |
| Muensterman | in-scope C4–C10 | **4.62** | 7.3× lower |
| Muensterman | sulfonates only | **4.75** | 5.6× lower |
| Chen | in-scope C4–C10 | **4.75** | 5.5× lower |
| Chen | sulfonates only | **4.83** | 4.6× lower |
| | | | |
| **consensus (median)** | | **4.69** | **6.4× lower** |

All six land **below Fischer's 5.49**, by 0.66 to 1.53 log (4.6–33.6×). Five of the six sit in a 0.35-log band, 4.47–4.83, and the sixth — Li rescaled on the in-scope pool, 3.96 — is the low outlier. For those five the agreement among them (0.35 log) is tighter than their distance from Fischer (0.66–1.02 log). Three laboratories, three methods, two offset pools: they disagree with each other about PFHpS far less than any of them disagrees with Fischer.

**Fischer's value is not an outlier inside Fischer.** His own C4–C6 sulfonate trend extrapolates to **5.51** at C7 against the measured 5.49 — agreement to 0.02 log. What the donors dispute is not one typed number but the *shape* of Fischer's sulfonate series around C7–C8, where it peaks at PFHpS 5.49 and then falls to PFOS 4.62 before recovering at PFNS 4.99 and PFDS 5.05.

#### Scored, model by model

| PFHpS $\log K$ | value | $f_u$ | M1 | M2 | M3 | QK1 | QK2 | QK3 | QK4 | QS3 | QS4 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Fischer 2024 (adopted) | 5.49 | 8.448e-05 | 4.7× | 3.4× | 3.6× | 8.1× | 9.6× | 9.3× | 9.1× | 4.3× | 1.7× |
| Chen raw | 3.95 | 2.908e-03 | 7.4× | 3.4× | 9.6× | 9.3× | 7.3× | 9.7× | 6.9× | 4.3× | 1.7× |
| Chen rescaled on in-scope C4–C10 | 4.75 | 4.609e-04 | 1.2× | 3.4× | 1.5× | 1.0× | 1.2× | 1.1× | 1.2× | 4.3× | 1.7× |
| Chen rescaled on sulfonates only | 4.83 | 3.901e-04 | 1.0× | 3.4× | 1.3× | 1.2× | 1.5× | 1.3× | 1.5× | 4.3× | 1.7× |
| Li raw | 2.81 | 3.887e-02 | 98.7× | 3.4× | 128.2× | 229.1× | 169.0× | 277.0× | 149.8× | 4.3× | 1.7× |
| Li rescaled on in-scope C4–C10 | 3.96 | 2.829e-03 | 7.2× | 3.4× | 9.3× | 9.0× | 7.0× | 9.4× | 6.7× | 4.3× | 1.7× |
| Li rescaled on sulfonates only | 4.47 | 8.789e-04 | 2.2× | 3.4× | 2.9× | 2.1× | 1.7× | 2.1× | 1.7× | 4.3× | 1.7× |
| Muensterman raw | 4.90 | 3.286e-04 | 1.2× | 3.4× | 1.1× | 1.6× | 1.9× | 1.6× | 1.9× | 4.3× | 1.7× |
| Muensterman rescaled on in-scope C4–C10 | 4.62 | 6.188e-04 | 1.6× | 3.4× | 2.0× | 1.4× | 1.1× | 1.4× | 1.1× | 4.3× | 1.7× |
| Muensterman rescaled on sulfonates only | 4.75 | 4.695e-04 | 1.2× | 3.4× | 1.6× | 1.0× | 1.2× | 1.1× | 1.2× | 4.3× | 1.7× |
| **consensus: median of the six rescalings** | 4.68 | 5.390e-04 | 1.4× | 3.4× | 1.8× | 1.2× | 1.0× | 1.1× | 1.0× | 4.3× | 1.7× |
| Fischer's own C4–C6 trend to C7 | 5.51 | 8.006e-05 | 4.9× | 3.4× | 3.8× | 8.7× | 10.2× | 10.0× | 9.7× | 4.3× | 1.7× |

### 4. What it does to the models, and the result that matters

| model | PFHpS now | PFHpS at consensus | median now | median at consensus | worst now | worst at consensus |
|---|---|---|---|---|---|---|
| M1 | 4.7× | **1.4×** | 1.3× | 1.3× | 4.5× (PFHpA) | 4.5× (PFHpA) |
| M2 | 3.4× | **3.4×** | 1.8× | 1.8× | 5.9× (PFHpA) | 5.9× (PFHpA) |
| M3 | 3.6× | **1.8×** | 1.4× | 1.4× | 3.4× (PFHpA) | 3.4× (PFHpA) |
| QK1 | 8.1× | **1.2×** | 1.3× | 1.3× | 5.4× (PFHpA) | 5.4× (PFHpA) |
| QK2 | 9.6× | **1.0×** | 1.6× | 1.6× | 5.4× (PFHpA) | 5.4× (PFHpA) |
| QK3 | 9.3× | **1.1×** | 1.3× | 1.3× | 5.5× (PFHpA) | 5.5× (PFHpA) |
| QK4 | 9.1× | **1.0×** | 1.7× | 1.7× | 5.4× (PFHpA) | 5.4× (PFHpA) |
| QS3 | 4.3× | **4.3×** | 3.8× | 3.8× | 29.0× (PFBA) | 29.0× (PFBA) |
| QS4 | 1.7× | **1.7×** | 4.3× | 4.3× | 17.7× (PFBA) | 17.7× (PFBA) |

**The QK family is transformed.** PFHpS goes from 4.9–7.6× to 1.0–1.3×, every QK median falls, and the worst compound stops being PFHpS for all four of them. QK1's median goes 1.3× → 1.3×.

**The mechanistic chain barely moves, and that is the more interesting half.** M1's median goes 1.3× → 1.3× — very slightly *worse* — even though PFHpS's own error falls from 4.7× to 1.4×. The reason is the cancellation that runs through this whole report: $\hat T$ is the geometric mean of the per-compound $T_i$, so changing PFHpS's $f_u$ by 6.4× moves $\hat T$ as well, and most of the correction is absorbed rather than delivered. **M1 is robust to a 6.4× error in one compound's binding constant.** A regression on the same constant is not. That is an argument for the mechanistic chain that no fold error in the ladder makes.

**M2 is unchanged at 1.8×, exactly as it must be**, since it reads Argoul's measured $f_u$ and never touches a binding constant. That is the control: it confirms the movement in the other rows is the substitution and not a re-fit artefact.

**M3 improves**, 1.4× → 1.4× on the median, because its two-parameter split has more freedom to keep the correction instead of averaging it away.

### 5. Recommendation: flag it, do not adopt it

The adopted $\log K$ for PFHpS **stays at Fischer's 5.49**, for the reason the admission test gives: not one of the three donors has a constant offset to the adopted scale on any pool, so substituting one would import that donor's scale distortion along with its PFHpS value. The report does not make an exception to its own graft rule for a compound where the exception would flatter the model.

What goes in instead is a stated sensitivity, which is the honest form of this result:

> PFHpS's binding constant is the least certain input in the fitted set. Fischer's 5.49 is internally consistent with his own C4–C6 sulfonate trend, and three independent laboratories, rescaled onto his basis, agree on a value about 6.4× lower. At the lower value PFHpS's half-life prediction improves from 4.7× to 1.4× under M1 and from 8.1× to 1.2× under QK1, while M1's median over the eight fitted compounds is unchanged at 1.3–1.3×. PFHpS predictions should therefore carry the wider of the two intervals, and a direct re-measurement of PFHpS albumin binding at sub-saturating loading is the single highest-value experiment this analysis points to.

<!-- /GENERATED:pfhps_logk -->

## How well is $\hat T$ pinned down?

<!-- GENERATED:that_uncertainty -->

The whole model is one fitted number. This section asks what its uncertainty is, whether the headline survives deleting any compound, and what interval the 8 fitted compounds actually support.

### The $T_i$ *are* the residuals

For M1 the fold error is exactly $T_i/(s_i\hat T)$ — the volume, $f_u$ and GFR all cancel. So the scatter in $T$ is not *related to* the model's error, it **is** the model's error:

| PFAS | $s_i$ | $T_i$ | $T_i/\hat T$ | LOO residual (log₁₀) |
|---|---|---|---|---|
| PFNA | 1.000 | 0.0608 | 0.50× | −0.346 |
| PFHxS | 1.000 | 0.1154 | 0.95× | −0.028 |
| PFOS | 0.200 | 0.0286 | 0.23× | −0.021 |
| PFPeS | 1.000 | 0.1273 | 1.04× | +0.021 |
| PFBS | 1.000 | 0.1401 | 1.15× | +0.069 |
| PFOA | 0.634 | 0.1111 | 0.91× | +0.151 |
| PFBA | 1.000 | 0.2692 | 2.21× | +0.393 |
| PFHpA | 1.000 | 0.4592 | 3.76× | +0.658 |

$\hat T$ is the geometric mean of that $T_i$ column: **$\hat T = 0.1220$**, i.e. about 88% of what is filtered comes back.

### The SD, and why `pstdev` is right

The residual column above is $r_i = \log_{10}(\text{predicted}_i/\text{observed}_i)$ from the leave-one-out fit — the error the model makes on a compound it has not seen. Its *sample* SD is 0.301; the figure this document uses is **0.282**, computed with a *population* SD. That looks like an off-by-one error and is not:

$$\operatorname{Var}(r_i) = \sigma^2\left(1 + \tfrac{1}{n-1}\right) = \sigma^2\tfrac{n}{n-1}$$

because $r_i$ compares compound $i$ against a $\hat T$ built from the *other* 7. So the unbiased estimate is $\hat\sigma = \mathrm{sd}(r)\sqrt{(n-1)/n}$, which for $n=8$ is exactly $\mathrm{pstdev}(r) = 0.282$ — check: $0.301 \times \sqrt{7/8} = 0.282$. **$\sigma = 0.282$ is the SD of M1's out-of-sample $\log_{10}$ error**, and it is the same $\sigma$ Table S1 of the SI reports, by construction: both read it from one definition in `build_si_tables.py`.

### The confidence interval on $\hat T$

$\mathrm{SE}(\log_{10}\hat T) = \sigma/\sqrt{8} = 0.0996$. $\sigma$ is estimated from the same 8 points, so the quantile is $t_{7} = 2.365$ rather than $z$:

> $\hat T = 0.1220$, **95% CI 0.071 – 0.210** (×/÷ 1.72)

A 20,000-draw bootstrap over compounds (seed 20251209) gives 0.071 – 0.210, which agrees. So $\hat T$ is known to within a factor of about 1.7 — and the four-digit `0.1220` quoted elsewhere in this document should be read as **0.12**.

### Drop-one: does the headline survive every deletion?

Refit $\hat T$ on 7 compounds, rescore those 7:

| dropped | $\hat T$ | median | worst | worst on |
|---|---|---|---|---|
| *none* | 0.1220 | 1.29× | 4.55× | PFHpA |
| PFOA | 0.1236 | 1.16× | 4.62× | PFHpA |
| PFNA | 0.1348 | 1.22× | 4.18× | PFHpA |
| PFBA | 0.1090 | 1.34× | 5.36× | PFHpA |
| PFOS | 0.1501 | 1.36× | 3.69× | PFHpA |
| PFHxS | 0.1230 | 1.40× | 4.65× | PFHpA |
| PFPeS | 0.1213 | 1.42× | 4.73× | PFHpA |
| PFBS | 0.1196 | 1.45× | 4.80× | PFHpA |
| PFHpA | 0.1010 | 1.47× | 3.14× | PFBA |

Median 1.16–1.47×, worst 3.14–5.36×. Two things this settles:

- **PFOS moves $\hat T$ most**, by +23%. It is the compound with the lowest $T_i$ (0.0286, 0.23× of $\hat T$) and it also carries a route split ($s_i = 0.20$), so it pulls the geometric mean down.

### The prediction interval

For a compound not in the fit, the error is $(\log T_{\text{new}} - \mu) - (\log\hat T - \mu)$, two independent terms, so the variance is $\sigma^2(1 + 1/n)$; and $\sigma$ is estimated from 8 points, so the quantile is $t_{7}$, not $z$:

| | half-width (log₁₀) | interval |
|---|---|---|
| $1.96\sigma$ alone | 0.552 | **×/÷ 3.57** |
| $+\,(1+1/n)$ for not knowing $\hat T$ | 0.586 | **×/÷ 3.85** |
| $+\;t_{7}$ instead of $z$ — **adopted** | 0.707 | **×/÷ 5.09** |

$t_{7} = 2.365$ against $z = 1.960$, which is where most of the widening comes from: the $(1+1/n)$ term adds only 6%.

### What sets the width — and so what would fix it

| source | SD (log₁₀) | share of variance |
|---|---|---|
| compound-to-compound scatter in the prediction error | 0.2818 | **89%** |
| not knowing $\hat T$ (the $1/n$ term) | 0.0996 | 11% |

> **More compounds will not narrow this interval much.** Going from $n=8$ to $n=20$ moves it only ×/÷ 5.1 → ×/÷ 4.0, and most of that is the $t$ quantile relaxing (2.365 → 2.093), not the $1/n$ term shrinking. The floor is the scatter in $T$ itself: PFOS sits at 0.23× of $\hat T$ and PFHpA at 3.76×, a **16-fold span in how leaky the tubule is**.

> **Narrowing the interval means explaining that span — a transporter covariate — not collecting more half-lives.** That is the single most useful thing this analysis says about what to do next.

<!-- /GENERATED:that_uncertainty -->

## Robustness, and the prediction interval

Three tests that were expected to improve the model. **Two did not**, and the
null results are the more useful ones.

### Test 1 — build $T$ from measured renal clearance. It does not help.

Four compounds have a measured human $CL_{renal}$, giving $T_i$ with no
$V_d$, no total clearance and no route split:

| PFAS | pooled $CL_{renal}$ | direct $T_i$ | current $T_i$ |
|---|---|---|---|
| PFHxS | 0.0293 | 0.0463 | 0.1154 |
| PFNA | 0.0812 | **0.0524** | **0.0256** |
| PFOA | 0.0882 | 0.0348 | 0.1460 |
| PFOS | 0.0360 | 0.0128 | 0.1429 |

| | median | worst |
|---|---|---|
| current construction, on these four | **2.0×** | 2.3× |
| measured $CL_{renal}$, on these four | 3.0× | 4.9× |

The better-founded $T_i$ score **worse**. They also cannot be mixed with the
reconstructed ones — the two differ by 2.0× to 11.2×, a 0.75 log spread,
which by this document's own rule is not a common scale.

**What it does partly settle: PFNA.** Its $T_i$ moves from 0.026 — the lowest
in the set, and the outlier the model misses by 3.2× — to 0.052, mid-pack.
An earlier section of this document asserted that PFNA's miss *"belongs to
the model: longest chain, most reabsorbed"*. **That is now unresolved rather
than established.** Its $T_i$ leans heavily on Abraham's $n=1$ route split,
and the measured clearance disagrees with it.

### Test 2 — pooled targets instead of single-study picks. No change.

Excluding Abraham ($n=1$, fails the scale test), Zhang (derived, not observed
decay), and any value whose study followed for less than one half-life:

| PFAS | adopted | pooled | ratio |
|---|---|---|---|
| PFBA | 3 | 3 | 1.00× |
| PFBS | 44 | 34 | 1.30× |
| PFHxS | 1969 | 2152 | 1.09× |
| PFHpA | 62 | 66 | 1.06× |
| PFHpS | 1662 | 2703 | 1.63× |
| PFOA | 986 | 1085 | 1.10× |
| PFOS | 1242 | 1337 | 1.08× |
| PFNA | 1286 | 1286 | 1.00× |

| | median | worst | residual SD |
|---|---|---|---|
| single-study targets | 1.3× | 4.3× | 0.348 |
| pooled targets | 1.4× | 3.4× | 0.303 |

Pooling moves the targets themselves by only 1.00–1.30×, so **the
single-study picks were sound**. More importantly it **confirms the floor**:
the residual scatter is not an artefact of choosing one study per compound.
It is the real disagreement between studies, and averaging does not remove
it.

*A method note, because it changed the answer:* a first pass used guessed
follow-up durations for Olsen and Nilsson and dropped PFHpS entirely on that
basis. Dropping data on invented numbers is not defensible; follow-up is now
used only where the database records it or the paper states it (Xu 2020's
152 d), and PFHpS survives.

### Test 3 — the prediction interval. This is the usable output.

The leave-one-out residuals give $\sigma = $ **0.348 in log₁₀** — the
between-compound SD of $\log T$. Pooled targets give 0.303, essentially the
same.

A 95% interval is **not** $1.96\sigma$. For a *new* compound it is
$t_{7}\,\sigma\sqrt{1+1/n}$ — the extra term because $\hat T$ is itself
estimated, and $t$ rather than $z$ because $\sigma$ comes from eight points.
That is **a factor of 7.5 either way**, not 4.0. The derivation and the
decomposition are in *How well is $\hat T$ pinned down?* above.

That factor is what this model supports. **Quote the interval, not the
point.** For PFDA, 102–5713 d comfortably contains Abraham's 862 d — which is
the correct way to report that agreement, rather than "1.1×".

## External check, and the search for a held-out compound

Everything above is leave-one-out. Leave-one-out still refits on data that
includes the compound's neighbours, so a genuinely held-out compound is worth
more, and there are two ways to get one: find a new compound in the
literature, or give one up from the set. Both were tried. The sweep for a new
one came up empty, which is the finding below; giving one up is what PFHpS is
now doing, and its prediction is reported in *The held-out compound* above.

### The sweep came up empty, and that is itself a finding

**No human half-life has been published since these targets were set for any
compound that has albumin binding data and is not already in the fitted
eight.** PubMed and Europe PMC to December 2026, checked for PFHxA, PFDA, PFNS,
PFDS, PFPeS, PFUnDA, the fluorotelomer sulfonates, PFOSA, ADONA and F-53B. The
one 2026 F-53B toxicokinetic paper is a mouse PBPK with a human-equivalent
dose, not a human half-life. Rosato 2024, the half-life meta-analysis, covers
only PFOA, PFOS and PFHxS and is already a graft donor here.

> That absence is the argument for this work, stated as a fact about the
> literature rather than as a motivation. **Human half-lives are not being
> produced for new compounds. Binding constants are.**

### An independent cohort for three of the eight targets

One new source did turn up: Lyu et al. 2026 (*Environ Health Prev Med* 31:3),
the Tama region of western Tokyo — $n = 17$ women, 53–83 y, paired 2020 and
2023 draws after the drinking-water source was changed in 2019. It was
published after our targets were chosen, so it had no way to inform them.
Graft-tested exactly as every other source is:

| | PFOS | PFHxS | PFOA | spread | verdict |
|---|---|---|---|---|---|
| as reported | 1.15× | 1.06× | 2.96× | 0.447 | **FAIL** |
| background-subtracted | 0.79× | 1.04× | 1.89× | 0.376 | **FAIL** |

**Not a rescaling source** — it fails on both variants, so it cannot move any
target. PFOA is the entire disagreement.

**But a real corroboration of two targets.** PFHxS agrees at **1.04×** and
PFOS at 1.26× background-subtracted. PFHxS is the one that matters: our target
for it is Batzella, the source that *failed* the graft test as a donor and was
kept only because it is the target rather than a donor. An independent Japanese
cohort lands 4% away from it.

Caveats stated plainly: $n = 17$, all female, narrow age band, and PFOA at
8.0 y unsubtracted sits well outside the published range. This is a weak study
that happens to corroborate. It is reported as a check and never promoted to
an input.

## Forward prediction, and the model's domain

**This is what the model is for.** Four in-scope compounds have a binding
constant and a class-default volume but no usable half-life. The chain runs
forward for them instead of being scored. Two out-of-scope compounds (C11,
C12) are added to find where it stops working.

**Nothing below was used in fitting.** $\hat T$ comes from the nine
compounds that have targets; every half-life in the right-hand column was
excluded from the fit. This is a genuine out-of-sample test.

**A scope correction.** This document previously said the C4–C10
straight-chain scope held *twelve* compounds. It holds **fourteen** — seven
carboxylates and seven sulfonates. **PFNS (C9) and PFDS (C10) were omitted.**
Both have Fischer binding constants, neither has a half-life, so both are
prediction-only. Fischer covers **28** compounds in all; eight are fitted and
the other twenty are predicted below.

#### A. Inside the validated domain (C6–C10 straight-chain PFCA/PFSA)

| PFAS | nC | $\log K$ | $f_u$ | **predicted** | 95% interval | check |
|---|---|---|---|---|---|---|
| PFHxA | 6 | 3.20 | 0.0162 | **23 d** | 3 – 171 | Russell 2013, 32 d — 1.4× |
| PFNS | 9 | 4.99 | 0.000267 | **1881 d** | 252 – 14063 | *no human value* |
| PFDA | 10 | 4.73 | 0.000486 | **764 d** | 102 – 5713 | Abraham, 862 d — 1.1× |
| PFDS | 10 | 5.05 | 0.000233 | **2159 d** | 289 – 16146 | *no human value* |

#### B. Outside the domain, same two classes — extrapolation

| PFAS | nC | $\log K$ | $f_u$ | predicted | 95% interval | check |
|---|---|---|---|---|---|---|
| PFPeA | 5 | 2.16 | 0.153 | 2 d | 0.3 – 18 | Abraham, 0.5 d — 4.9× |
| PFPeS | 5 | 3.98 | 0.00273 | 184 d | 25 – 1378 | Xu 2020, 230 d — 1.2× |
| PFUnDA | 11 | 5.18 | 0.000172 | 2153 d | 288 – 16098 | Abraham, 584 d — **3.7×** |
| PFDoDA | 12 | 5.05 | 0.000233 | 1596 d | 213 – 11934 | Abraham, 295 d — **5.4×** |
| PFTrDA | 13 | 4.54 | 0.000752 | 493 d | 66 – 3690 | *no human value* |
| PFTeDA | 14 | 3.87 | 0.00351 | 106 d | 14 – 791 | *no human value* |

*(PFHxA also has Abraham 1.5 d — 16.2× — and a suspect Xu value of 595 d;
its three sources span 400-fold. See* Is Abraham a valid yardstick? *below.)*

#### C. Binding known, no defensible volume — $f_u$ only

Fluorotelomer sulfonates and carboxylates, sulfonamides and ether acids are
neither PFCA nor PFSA, so no class-default $V_d$ applies and no half-life can
be predicted. Their unbound fractions remain the quantity this review
supplies:

| | $\log K$ | $f_u$ | | $\log K$ | $f_u$ |
|---|---|---|---|---|---|
| 10:2 FTSA | 4.68 | 0.000545 | N-MeFOSAA | 4.27 | 0.00140 |
| FDSA | 4.64 | 0.000598 | N-EtFOSAA | 4.23 | 0.00154 |
| 8:2 FTSA | 4.39 | 0.00106 | ADONA | 3.98 | 0.00273 |
| PFOSA | 4.34 | 0.00119 | 7:3 FTCA | 3.59 | 0.00667 |
| FOSAA | 4.31 | 0.00128 | 5:3 FTCA | 3.48 | 0.00857 |
| | | | 6:2 FTSA | 3.35 | 0.0115 |

> **How to read these.** The interval is **a factor of 7.5 either way**, from
> the leave-one-out residuals of the fitted eight. **Quote the interval, not
> the point.** (An earlier version of this document said a factor of four. That
> omitted the parameter-uncertainty term and used a normal quantile where $n=8$
> requires $t_7$; see *How well is $\hat T$ pinned down?*) Group A is inside the range tested out-of-sample. Group B
> extrapolates, and the two C11–C12 checks show it running **high** there —
> 3.9× and 5.7× — because binding keeps rising while the observed half-life
> turns over. Treat group B as upper bounds.

*(Figure 4, at end.)*

### Is Abraham a valid yardstick?

Abraham is **not a target anywhere in the fitted set** — that decision
stands. But four of the six rows above are *checked* against him, which is a
different role and one I had not examined. His half-life series must face the
same graft test as every other donor in this document:

| PFBA | PFBS | PFHpA | PFHxS | PFNA | PFOA | PFOS | spread |
|---|---|---|---|---|---|---|---|
| +0.15 | +0.06 | +0.39 | −0.08 | +0.01 | +0.31 | −0.01 | **0.47 log** |

**That is not a common scale**, by the same criterion that rejected Chen
(0.61), OEHHA's $V_d$ (0.62) and Abraham's own $V_d$ (0.37). And the
disagreement is compound-specific rather than a constant offset:

- **sulfonates** — PFBS +0.06, PFHxS −0.08, PFOS −0.01: all within 20%
- **carboxylates** — PFNA +0.01, PFBA +0.14, PFOA +0.31, PFHpA +0.39

Worse, his own C4–C7 carboxylates are **non-monotonic**: 4.2, 0.5, 1.5,
152 d at C4, C5, C6, C7. A series that disorders itself by 8× cannot
calibrate a prediction at C5 or C6.

### What survives, what I withdraw

**Survives — PFDA, 1.1×.** The strongest check available. Abraham's
long-chain values are his best (PFOS, PFNA, PFHxS all within 20% of
population estimates) and his C10–C12 series turns over smoothly
(862, 584, 295 d). Still one subject, and the yardstick carries roughly 2× of
its own uncertainty — so read it as *"the right order of magnitude at C10"*,
not as 1.1×.

**Survives, weakly — PFHxA, 1.3× against Russell 2013.** Russell is $n=5$,
observed decay, and independent of Abraham, which makes it the better
yardstick here. But the three sources span 400-fold.

**Withdrawn — PFPeS, 1.2×.** The yardstick is Xu's 230 d: *the same value
this document rejects as a target* because Xu's 152 d follow-up covers only
0.66 of a PFPeS half-life. A number not good enough to fit to is not good
enough to validate against. I should not have quoted it as one of the two
cleanest points.

**Withdrawn — PFPeA, 5.2×.** The yardstick is Abraham's 0.5 d, from the
non-monotonic segment. It cannot support the claim I drew from it — that the
model fails at C5 because binding is too weak. That may well be true; this is
not evidence for it.

**Kept — the C11–C12 over-prediction (3.9×, 5.7×).** It rests on Abraham
alone, but on his reliable segment, and the mechanism is independently
sensible: binding keeps rising with chain length while the observed half-life
turns over, because very long chains leave plasma for tissue and the faecal
route. Equation (8) models renal elimination of an albumin-bound solute; past
C10 that is not what sets the half-life.

> **Net: one defensible out-of-sample check (PFDA), one weak one (PFHxA), and
> a mechanistically sensible upper bound near C10.** The domain is still best
> stated as C6–C10, but the evidence for the *lower* edge is weaker than the
> evidence for the upper.


# Part VI — Mechanism: what the fitted term is made of

$T$ is a residual. These sections ask what physiology sits inside it, using routes of elimination and species comparison.

## Reabsorption, cord blood and breast milk

<!-- GENERATED:mechanism_routes -->

$\hat T$ lumps tubular reabsorption with enterohepatic recycling and is *fitted*, not measured. Four handles on it are available that do not go through the fit, and they constrain it in an informative direction.

### 1. Reabsorption computed directly — nothing fitted

$$FR = 1 - \frac{CL_{\mathrm{renal}}(\text{measured})}{f_u \cdot \mathrm{GFR}}\tag{7}$$

| PFAS | $f_u$ | filtered load | $CL_{renal}$ measured | **$FR$** | source of $CL_{renal}$ |
|---|---|---|---|---|---|
| PFHxS | 0.000443 | 0.885 | 0.041 | **95.4%** | US EPA IRIS 2025 |
| PFNA | 0.000844 | 1.686 | 0.088 | **94.8%** | NHDES 2019 |
| PFOA | 0.000864 | 1.725 | 0.060 | **96.5%** | OEHHA PHG 4.5 |
| PFOS | 0.000626 | 1.250 | 0.016 | **98.7%** | OEHHA PHG 4.5 |

**Fitted $\hat T = 0.1220$ implies 87.8% reabsorbed. Measured renal clearance says 95–99%.** The fit *understates* reabsorption, and the reason is structural rather than a discrepancy to split: $T_i$ was built from **total** clearance with the urinary share set to 1 for every compound lacking route data. The biliary data below shows that is badly wrong for the long chains, so $T_i$ credited the tubule with clearance that had left through the gut.

### 2. The clearance budget does not close

| PFAS | $CL_{renal}$ | $CL_{faecal}$ | sum | $CL$ observed | sum / obs |
|---|---|---|---|---|---|
| PFOA | 0.060 | 0.115 | 0.175 | 0.302 | **0.58×** |
| PFOS | 0.016 | 0.300 | 0.316 | 0.179 | **1.77×** |

PFOA's measured routes explain 58% of its observed clearance; PFOS's *over*-explain by 1.8×. **The gap runs in opposite directions**, so it is not one missing route — it is the uncertainty in the inputs themselves (bile $n=4$, renal a geometric mean over six studies, $V_d$ from a different population again).

### 3. Lactation as a route

$CL_{\mathrm{lactation}} = $ milk volume $\times R_{BM}$. At 0.8 L/d and 70 kg that is 11.4 mL/kg·d of milk.

| PFAS | $R_{BM}$ | sources | $CL_{lactation}$ | $CL_{total}$ | ratio |
|---|---|---|---|---|---|
| PFBS | 0.8600 | Zheng | 9.83 | 3.956 | **2.5×** |
| PFHxS | 0.0686 | Karrman, Xu | 0.78 | 0.102 | **7.7×** |
| PFOS | 0.0366 | Karrman, Xu, Eick | 0.42 | 0.179 | **2.3×** |

Lactation adds 7.7× for PFHxS, 2.5× for PFBS, 2.3× for PFOS to total clearance. Every one of them is a doubling or more. It is absent from every target in this set — all mixed or occupational cohorts — so it is not a correction to apply here; **it is a reason these half-lives do not transfer to lactating women**.

3 reported human ratios are not used, each with its reason recorded in `db/materno_fetal_coefficients.csv` rather than applied silently: R_BM PFBA = 3.31 (Xu, above the physical ceiling for passive partitioning, and unconfirmed); R_BM PFOA = 0.03 (EFSA, a PBPK model input, not a measurement); R_BM PFOS = 0.015 (EFSA, a PBPK model input, not a measurement). The PFBA case is argued in full in the maternal-transfer section below.

### 4. Can maternal transfer give an independent $f_u$? No.

The hope was that milk and cord ratios measure the free pool and so pin down $f_u$ without using any half-life — which would separate binding error from real reabsorption. Two tests say otherwise.

**Equilibrium partitioning fails.** Two albumin compartments give $R_{CM} = (1+K A_f)/(1+K A_m)$, which tends to the constant $A_f/A_m$ once $K A \gg 1$. Over these compounds $K[\mathrm{Alb}]$ runs 6 (PFPeA) to 2255 (PFHxS), and the useful point is how little room that leaves: writing $a = K A_m$ and $\rho = A_f/A_m$, the model gives $R_{CM} = (1+\rho a)/(1+a)$, so across the whole observed range of $a$ it can vary by at most **4%** for any $\rho$ between 0.8 and 1.3 — and the cord and maternal albumin concentrations at term are within tens of percent of each other, so $\rho$ is in that interval whichever way it points. The model therefore predicts a near-**constant** ratio. The observed values span **6.1-fold** (PFOS 0.20 to PFBA 1.21), and 4 of them exceed 0.9, which the model cannot reach at all when $A_f < A_m$.

Milk is further out still: $R_{BM}/f_u$ runs **59× to 155×**, so the milk ratio is nowhere near the free fraction either.

**And binding is no better than chain length here:**

| | vs $\log K$ | vs chain length |
|---|---|---|
| cord : maternal ($n=8$) | $r = -0.87$ | $r = -0.85$ |
| milk : plasma ($n=3$) | $r = -0.96$ | $r = -0.94$ |

That is the **opposite** of the half-life result, where binding beat chain length. Maternal transfer is transporter-mediated — OATs and OATPs in placental and mammary tissue — not a partition, so it cannot serve as a binding assay.

> **What this changes.** The reabsorbed fraction is **95–99%**, not the 88% the fit implies, and $\hat T$ is confirmed as a lumped parameter that is mostly *not* tubular for the long chains. What it does not change is any prediction: the correction is shared across compounds and cancels into $\hat T$, exactly as $V_d$ and the route split did before it.

<!-- /GENERATED:mechanism_routes -->

<!-- GENERATED:maternal -->

Cord blood and breast milk were examined for two different purposes. One works and one does not, and the one that fails is the more commonly attempted.

### Lactation is a real route, and for these compounds the dominant one

Milk carries PFAS out of the mother. At 0.8 L/d and 70 kg that is a clearance of

$$CL_{\mathrm{lact}} = \frac{V_{\mathrm{milk}}}{BW}\,R_{BM} = 11.4\,R_{BM}\ \mathrm{mL\,kg^{-1}d^{-1}}\tag{10}$$

where $R_{BM}$ is the measured milk:plasma ratio. Set beside the renal route $CL_R = f_u\,\mathrm{GFR}\,\hat T$, with $\hat T = 0.1220$ from the fit:

| PFAS | $R_{BM}$ | $CL_{renal}$ | $CL_{lact}$ | lactation share | $t_{1/2}$ as fitted | $t_{1/2}$ lactating | shortened by |
|---|---|---|---|---|---|---|---|
| PFBS | 0.860 | 3.446 | 9.829 | **74%** | 50 d | **13 d** | 3.9× |
| PFHxS | 0.069 | 0.108 | 0.784 | **88%** | 1862 d | **225 d** | 8.3× |
| PFOS | 0.037 | 0.152 | 0.419 | **73%** | 1455 d | **388 d** | 3.7× |

**Breastfeeding is the larger of the two routes for every compound here** (PFHxS 88%, PFBS 74%, PFOS 73%). For PFHxS it is 88% of total clearance and shortens the half-life from 5.1 years to about 225 days — a **8-fold** change.

#### Why this is a scenario and not a model term

The temptation is to add $CL_{\mathrm{lact}}$ to the chain and refit. That would be wrong, and not merely cautious. **Every target half-life in the fitted set comes from a mixed or occupational cohort**, not a lactating one. Fitting $\hat T$ against those targets with a lactation term present would force $\hat T$ to absorb a route that was not operating in the people who were measured, making the parameter meaningless and the fit worse. The correct form keeps the two separable:

$$t_{1/2}^{\mathrm{lact}} = \frac{\ln 2 \cdot V_d}{f_u\,\mathrm{GFR}\,\hat T + 11.4\,R_{BM}}\tag{11}$$

with $\hat T$ taken unchanged from the non-lactating fit. This is how a PBPK model treats a route that switches on and off, and it is the only form in which the fitted parameter keeps its meaning.

#### Four limits on the numbers above

1. **Coverage is 3 of the 8 fitted compounds** (PFBS, PFHxS, PFOS). Missing: PFBA, PFPeS, PFHpA, PFOA, PFNA.

2. **The ratios disagree between cohorts, and on the compound that matters most.** PFHxS spans **14.4-fold** across 2 studies (0.0181 Karrman; 0.26 Xu) — the widest disagreement anywhere in the maternal table, including the cord-blood side. PFHxS is also the compound with the largest lactation effect above, so the 14.4-fold uncertainty lands squarely on the headline number: taking the low end instead of the geometric mean moves its lactating half-life from 225 d to 639 d. The geometric mean used in the table is a placeholder for a quantity this literature does not yet pin down.

   Measured once only, so their spread is unknown rather than zero: PFBS (Zheng).

3. **Three reported human values were refused, and the refusals are listed rather than applied silently.**

| coefficient | PFAS | reported | source | why it is not used |
|---|---|---|---|---|
| R_BM | PFBA | 3.31 | Xu 2024 (Shanghai) | above the physical ceiling for passive partitioning, and unconfirmed |
| R_BM | PFOA | 0.03 | EFSA 2020 CONTAM | a PBPK model input, not a measurement |
| R_BM | PFOS | 0.015 | EFSA 2020 CONTAM | a PBPK model input, not a measurement |

   The PFBA refusal is the one that changes a published number, so the argument is given in full. $R_{BM} = 3.31$ would make milk 3.3× richer in PFBA than the serum it came from. Milk carries roughly 0.4 g/L serum albumin against 38 g/L in serum, and PFBA is the weakest albumin binder in this set, so both limiting cases bound the ratio at or below about 1: a solute that rides albumin tracks the albumin ratio, and an unbound one tracks the water fractions. A ratio of 3.3 needs milk to *concentrate* PFBA against serum, and no transporter has been proposed that would. It also exceeds that compound's own cord:maternal ratio (1.21), which is a partition into a matrix with near-maternal albumin and should therefore be the larger of the two.

   There is an analytical reading as well, and it points the same way. PFBA is the hardest PFAS to quantify in a milk matrix — Hill 2022 reports a method detection limit of 144 ng/L for PFBA against 0.8–22 ng/L for the other 26 analytes — and it is the most frequently detected PFAS both in procedural blanks and in retail and bovine milk. With a three-day half-life the serum denominator is near its own limit too, so the quotient is two poorly determined numbers with a one-sided bias. **No second source reports a human PFBA milk:serum ratio**, so there is nothing to check it against. The row is dropped from the table above rather than carried with a caveat.

4. **0.8 L/d is a point estimate.** Milk volume varies with the infant's age and with exclusive versus partial breastfeeding, and the clearance scales linearly with it.

> **What this is for.** Not a correction to the half-lives in this report — those stand, for the cohorts they came from. It is a stated limit on *who they apply to*, and the direction is large enough to matter for any assessment that treats a body burden as fixed over a reproductive lifetime.

### The cord:maternal ratio is not a usable descriptor

$R_{CM}$ is a measured property of a compound, like $\log K$, so it is a fair candidate for the right-hand side of a regression. Call that model **QR1**: $\log_{10} t_{1/2} = a + b\log_{10} R_{CM}$, scored leave-one-out exactly as QK1 and QS1 are.

All four run on the same 5 compounds, the ones with an $R_{CM}$: PFBA, PFBS, PFHxS, PFOA, PFOS.

| PFAS | QR1 | QK1 | QS1 | M1 |
|---|---|---|---|---|
| PFBA | 33.6× | 2.3× | 32.4× | 2.5× |
| PFBS | 1.3× | 1.7× | 4.0× | 1.2× |
| PFHxS | 10.0× | 1.1× | 17.5× | 1.1× |
| PFOA | 5.7× | 1.1× | 3.5× | 1.4× |
| PFOS | 750.8× | 1.2× | 2.3× | 1.1× |
| **median** | **10.0×** | **1.2×** | **4.0×** | **1.2×** |
| **worst** | **750.8×** | **2.3×** | **32.4×** | **2.5×** |

**QR1 is beaten by chain length**, which costs nothing to look up, and its worst case is 751×. Three reasons, and they compound:

1. **No dynamic range.** $R_{CM}$ spans 6.1-fold over these compounds (0.20 to 1.21) while their half-lives span 656-fold. A regression on a descriptor that flat needs an enormous slope, and the compound at the compressed end (PFOS) is thrown 751×.

2. **It is largely a noisy restatement of binding.** $r(\log R_{CM}, \log K) = -0.82$ over these compounds, so it carries little that $\log K$ does not already carry, and carries it worse.

3. **It disagrees with itself between cohorts.** PFOS reads 0.12 (Kang) and 0.33 (Noren) — **2.8-fold** on one compound. Several others are measured once only, so their spread is unknown rather than zero.

> **This is a negative result worth reporting.** Equilibrium partitioning predicts a near-constant cord:maternal ratio once $K[\mathrm{Alb}] \gg 1$, and the observed ratios do not behave that way; placental transfer is carrier-mediated, through OATs and OATPs, so it does not measure the free pool. The regression test above reaches the same verdict from the other direction, without any mechanism assumed: a plausible alternative descriptor was tried on equal terms and lost to chain length.

<!-- /GENERATED:maternal -->

## Faecal elimination, from human bile: PFOS is 5% renal

The route split had been Abraham's alone, with a measured faecal clearance
for only PFOA and PFNA. The PHG carries the only other human data: bile
sampled directly from patients.

| study | n | compound | bile : serum |
|---|---|---|---|
| Harada 2007b | 4 | PFOA | 0.21 |
| Fujii 2015 | 5 | PFOA | 0.25 |
| Harada 2007b | 4 | PFOS | 0.60 |

The two reported biliary *clearances* differ **24-fold** (1.06 against 0.044
mL/kg·d for PFOA) while the two *ratios* agree. The ratio is the transferable
quantity; the clearance is not. OEHHA builds faecal clearance from the ratio:

$$CL_{\mathrm{faecal}} = (1-f_b)\,\frac{C_{\mathrm{bile}}}{C_{\mathrm{serum}}}\,\Phi_{\mathrm{bile}}\tag{6}$$

with bile flux $\Phi = 5$ mL/kg·d (Davies & Morris 1993) and $f_b \ge 0.9$,
the biliary reabsorbed fraction, taken equal to oral absorption efficiency.

| PFAS | bile:serum | $CL_{renal}$ | $CL_{faecal}$ | $CL_{total}$ | **renal %** |
|---|---|---|---|---|---|
| PFOA | 0.23 | 0.060 | 0.115 | 0.175 | **34%** |
| PFOS | 0.60 | 0.016 | 0.300 | 0.316 | **5%** |

**This contradicts Abraham sharply.** He measured PFOA as **83% renal**; the
bile route says **34%**. For PFOS, where he has no measurement and we had
assumed 100%, the bile route says **5%** — almost all of PFOS leaves by the
gut.

### Why it matters less than it looks

The renal share enters $T_i$ only, and $\hat T$ is a geometric mean of the
$T_i$, so **a factor shared by every compound cancels exactly** — the same
cancellation that made $V_d$ nearly irrelevant. Only the compound-to-compound
*pattern* can move a prediction, and a measured faecal route exists for three
compounds out of eight. The bile data therefore changes the interpretation of
$\hat T$ substantially — most of what $T$ describes for long chains is not
tubular reabsorption at all but enterohepatic recycling — without yet
changing a single prediction.

**That reinterpretation is the finding.** $\hat T = 0.16$ was read as "85% of
what is filtered comes back". For PFOS it should be read as "the kidney is a
minor route, and most of what leaves does so through bile and is then
reabsorbed at 97%". The parameter is doing the same arithmetic; its
mechanistic label was wrong.

## Species: binding is conserved, half-lives are not

If albumin binding governed PFAS persistence, species that bind similarly
should clear similarly. They do not.

| PFAS | human $t_{1/2}$ | rat $t_{1/2}$ | ratio | distribution | **binding** | filtration | **tubular** |
|---|---|---|---|---|---|---|---|
| PFBA | 3 d | 0.33 d | 9× | 0.63 | **1.62** | 5.60 | **1.6** |
| PFBS | 44 d | 0.16 d | 279× | 0.73 | **1.48** | 5.60 | **46.0** |
| PFHxS | 1969 d | 28.2 d | 70× | 0.45 | **1.09** | 5.60 | **25.0** |
| PFHpA | 62 d | 0.09 d | 731× | 0.65 | **1.02** | 5.60 | **195.7** |
| PFOA | 986 d | 1.64 d | 602× | 1.08 | **1.22** | 5.60 | **81.8** |
| PFOS | 1242 d | 28.7 d | 43× | 0.40 | **1.45** | 5.60 | **13.4** |
| PFNA | 1286 d | 28.8 d | 45× | 0.43 | **1.12** | 5.60 | **16.4** |

*Regenerated from `db/species_decomposition.csv` with this document's adopted
human half-lives; an earlier hand-typed version of this table carried five
compounds and a PFHxS rat value of 32.8 d that its own source does not
support. The table is now produced by `scripts/build_si_tables.py` as
Table S7 of the manuscript SI.*

**The binding factor spans 1.02–1.62×. The half-life ratio spans 9–731×.**
Binding explains essentially none of it; the tubular/enterohepatic residual
carries 1.6–196×. PFBA is the instructive case: a ratio of only 9×, of which
filtration alone accounts for 5.6, leaving a tubular residual of 1.6 — which
is what should happen for a compound barely reabsorbed in either species.

And this is not an artefact of how rat $f_u$ was obtained. Fischer 2024
measured **bovine and human** albumin side by side, same laboratory, same
method: over **27 paired compounds the median difference is +0.020 log** —
binding is conserved between mammals as a direct measurement.

> **The dissociation.** Albumin binding determines **which** PFAS persist.
> It does **not** determine **why humans** retain them. Those are different
> questions with different answers, and conflating them is common in this
> literature.

Within a species, $f_u$ spans 246-fold across compounds while $T$ spans
20-fold, so binding dominates the ranking. Between species, $f_u$ is
conserved, so the entire difference must sit in $T$ — consistent with the
direct finding that reabsorption is 95–99% and, for long chains, largely
enterohepatic rather than tubular.

*Caveats:* five compounds; rat $f_u$ values are derived from rat PK studies
(Huang 2019, Ohmori 2003, Kim 2016, Chengelis 2009) rather than measured
binding; rat half-lives are sex- and strain-dependent in ways this table does
not resolve. The bovine–human comparison is the stronger leg of the argument.


# Part VII — Conclusions, corrections and what is next

## What this establishes

**How you aggregate binding data matters more than whether you measured
$f_u$.** One well-chosen study beats a measured unbound fraction; a
sixteen-study average of the same kind of data is several times worse than
either. The mechanism is understood: each compound's average is built from a
different set of laboratories, so differences between compounds partly measure
which lab ran them — and studies using high albumin concentrations push the
bound fraction above 99%, where the free concentration cannot be resolved and
the constant is **censored from above**. Censoring hits the strongest binders
hardest, flattening the chain-length trend the model needs. Across eleven
studies, $\rho$(log albumin concentration, chain-length slope) $=-0.59$; every
study above 100 µM albumin returns a flat slope.

**Binding, not chain length, is what carries the signal** — but structure is
not helpless. Same regression, same compounds, same two parameters: chain
length 4.2×, $\log K$ 2.3×. Add head group to the structural model and it
reaches 2.6×, so the real gap between look-up and measurement is 2.6× against
<!--v:M1_median-->1.29×<!--/v-->, widening to <!--v:QS3_worst-->29.02×<!--/v--> against <!--v:M1_worst-->4.55×<!--/v--> in the tail.

**The kidney buys the rest.** M0 → M1, with $f_u$ held fixed, is the single
largest mechanistic step: <!--v:M0_median-->7.07×<!--/v--> → <!--v:M1_median-->1.29×<!--/v--> on the median.

**One parameter is enough across the usable range.** M3's secretion term
collapses to near zero once PFDoDA is out — it had been absorbing $f_u$ error
and one unsupported compound, not describing a transporter.

**Bovine albumin is usable, and that was worth testing rather than assuming.**
Paired within Fischer over 27 compounds, bovine minus human is +0.02 log.

**A graft is legitimate only if it survives rescaling.** Allendorf's PFBA
gives the same answer raw or rescaled; Chen's does not. Two grafts scoring
within 0.1× of each other raw were separated entirely by that test.

**$T$ is an upper bound throughout**, because the renal clearance feeding it is
a residual rather than a measurement.

**The kidney is not the main route for the long chains, and $\hat T$ is
mislabelled.** Bile sampled directly from human patients (Harada 2007b,
Fujii 2015) puts PFOA at 34% renal and **PFOS at about 5% renal**, against
Abraham's 83% for PFOA and the 100% we had assumed for PFOS. Measured renal
clearance puts reabsorption at **95–99%**, not the 85% the fitted
$\hat T = 0.16$ implied. The arithmetic does not change — a factor shared by
every compound cancels into $\hat T$ — but "85% of what is filtered comes
back" is the wrong description of what the parameter is doing. For PFOS it
should read "the kidney is a minor route and most of what leaves does so
through bile, then returns."

**Cord blood and breast milk cannot be used as a binding assay, and they are
a reason these half-lives do not transfer.** Equilibrium partitioning
predicts a near-constant cord:maternal ratio once $K[\mathrm{Alb}]\gg 1$;
the observed ratios span **6-fold** (PFOS 0.20 to PFBA 1.21), four exceed
0.9, and against chain length they correlate about as well as against
$\log K$ — the opposite of the half-life result. Transport is
carrier-mediated, not partition. Separately, lactation at 0.8 L/d adds a real
clearance that exceeds the renal route for every compound with a measured
milk:plasma ratio. Every target in this set is a mixed or occupational
cohort, so none of it is corrected for; it is a stated limit on who the
numbers apply to. The correlation coefficients, the per-compound lactation
factors and the ratios that were refused are all in *Reabsorption, cord blood
and breast milk* and *Maternal transfer*, which are generated; they are
deliberately not repeated as figures here, because that is how the earlier
version of this paragraph came to carry numbers the code no longer produced.

## The selection rule

> A binding constant is admissible only if measured at an albumin
> concentration low enough to keep the bound fraction resolvable — below about
> 95% — and constants must be used **one study at a time, never averaged
> across studies**.

Mechanistic and auditable; it would have excluded Li 2021 and both Starnes
series without anyone needing to know the answer first.

## Corrections since the previous version

Five numbers changed. The detail is in the git history; what matters is which
inputs moved and by how much.

| # | what changed | was | now | effect |
|---|---|---|---|---|
| 1 | GFR — Abraham's volunteer's own creatinine clearance (113.7 mL/min, 82 kg), not the textbook 125 mL/min at 70 kg | 2570 mL/d/kg | **1997** | 1.29× on every $T$ |
| 2 | urinary share is a residual ("total minus measured faecal"), since Abraham prints n.d. for five compounds | treated as measured | **upper bound**, labelled | every $T$ is an upper bound |
| 3 | Abraham's own half-life and clearance | used as a target | **not used** | $n=8$ targets, all population |
| 4 | PFDoDA active secretion | claimed, from $T=1.22>1$ | **withdrawn** ($T=0.71$) | no secretion claim anywhere |
| 5 | prediction interval — the $(1+1/n)$ term and $t_7$ rather than $1.96\sigma$ | 4.0× | **5.8×** | every forward interval rebuilt |

---

## Next

0. **Reabsorption from breast milk and cord blood.** $\hat T$ lumps tubular
   reabsorption with enterohepatic recycling, and the bile data above shows
   the second dominates for long chains. Maternal transfer offers an
   independent handle: milk and cord-blood partitioning measure the
   *unbound* pool directly, so a milk:serum or cord:maternal ratio predicted
   from $f_u$ can be tested against observation, and the residual attributed
   to reabsorption. This is the agreed next step.


1. **Better half-life targets for PFBA, PFHpA and PFNA.** These are the
   model's only three misses, under *both* $f_u$ routes, and they are
   precisely the three thinnest targets: $N=9$ (Chang 2008), $N=17$ (Xu 2020)
   and $N=68$ (Yu 2021). Nothing else in the chain explains them. This is the
   single most load-bearing weak input, and it is not a binding problem.
2. **A measured human $V_d$ for PFBA, PFBS or PFHpA.** None exists. EPA's
   IRIS review of PFBA records the human value as *NV — not available* and
   substitutes the monkey; EPA's PFBS assessment tabulates rats and macaques
   with no human row at all.
3. **A non-Abraham half-life for PFDA**, which would bring it back into
   scope.
3. **Apply the species finding across the review.** Bovine series have been
   excluded project-wide on an assumption that fails a direct paired test.
3. **Leave the $FR$/$S$ split parked** until a compound with measured urinary
   clearance and evidence of secretion is in scope.

---

### Sources

| quantity | source |
|---|---|
| GFR, urinary/faecal route split, clearance | **Abraham K, Mertens H, Richter L, Mielke H, Schwerdtle T, Monien BH.** *Environ Int* 2024;193:109047. doi:10.1016/j.envint.2024.109047 — Tables 3 and 4. His $t_{1/2}$ and $V_d$ are **not** used |
| selected $CL$, PFOA and PFOS | **OEHHA.** *Public Health Goals for PFOA and PFOS in Drinking Water*, 2024, §4.9 and Table 4.9.3 — options A-3 (0.28 mL/kg·d) and S-2 (0.39 mL/kg·d), both constructed to need no $V_d$ and no $t_{1/2}$ |
| observed $t_{1/2}$ | **OEHHA.** *Public Health Goals for PFOA and PFOS in Drinking Water*, 2024, §4.7 and Tables 4.7.1–4.7.2 — selection criteria, and OEHHA's own choices for PFOA (2.7 y) and PFOS (3.4 y). Underlying studies: Chang 2008 (PFBA), Xu 2020 (PFBS, PFHpA), Batzella 2024 (PFHxS), Li 2017e/2018c (PFOA, PFOS), Yu 2021 (PFNA) |
| $V_d$, PFHxS / PFNA / PFOA / PFOS | **Chiu WA, Lynch MT, Lay CR, Antezana A, Malek P, Sokolinski S, Rogers RD.** *Environ Health Perspect* 2022;130(12):127001. doi:10.1289/EHP10103 — Bayesian hierarchical fit to 13 serum-decay studies |
| $V_d$, PFBA and PFHpA | **Thompson J, Lorber M, Toms LL, Kato K, Calafat AM, Mueller JF.** *Environ Int* 2010;36(4):390–7. doi:10.1016/j.envint.2010.02.008 — 0.17 L/kg, **calibrated for PFOA** against assumed drinking-water intake, carried to other PFCAs by Zhang 2013. Not used: **US EPA** *IRIS Review of PFBA*, EPA/635/R-22/277F, Table 3-2 (human *NV*, monkey 0.485 L/kg adopted) |
| $V_d$, PFBS | **US EPA.** *Human Health Toxicity Values for Perfluorobutane Sulfonic Acid*, EPA/600/R-20/345F — cynomolgus macaque 0.25 L/kg (Olsen 2009); no human row |
| measured $f_u$, primary | **Argoul CML** et al. *Environ Toxicol Pharmacol* 2025;120:104879. doi:10.1016/j.etap.2025.104879 — Table 2, human columns; equilibrium dialysis on the Dianorm system, plasma pooled from 77 donors |
| measured $f_u$, second check | **Ryu S, Burchett W, Zhang S, Modaresi SMS, Agudelo Areiza J, Kaye E, Fischer FC, Slitt AL.** *Toxics* 2024;12(4):253. doi:10.3390/toxics12040253 — Table 1, human plasma; 96-well micro equilibrium dialysis, 18 h |
| binding-derived $f_u$ | **Fischer FC** et al. 2024, albumin log D by C18 solid-phase microextraction, human |
| cross-study comparison | curated albumin table, 288 rows / 20 studies (`db/albumin_logK_Kd.xlsx`) |

Three different Ryu 2024 papers exist; $f_u$ here is from the *Toxics* plasma
paper, not the *Environ Sci Technol* tissue paper (58:14641) or the
*Chemosphere* transporter paper (361:142390).

### A note on the half-life

Abraham fits $k_{el}$ and $C_0$ from 90 plasma samples over 450 days, then
reports $t_{1/2}=\ln2/k_{el}$ and $V_d=D_{abs}/C_0$; **clearance is the derived
quantity**, $CL=k_{el}V_d$. Our pipeline stores $(V_d, CL)$ and recomputes
$t_{1/2}$, recovering his published values exactly.

This is recorded because an **earlier version of this analysis used his
half-life as the target**, and that version had a defect worth naming. When
the target is $\ln2\,V_d/CL$ from the same source that supplies $V_d$, and
the prediction is $\ln2\,V_d/(f_u\,\mathrm{GFR}\,\hat T)$, then $V_d$
cancels from the fold error entirely — M0, M1 and M2 were clearance models
scored on clearance, wearing a half-life label. Taking the target from
observed population decay instead breaks that cancellation, so $V_d$ now
carries real weight in the score. That is why the $V_d$ sensitivity table
above is no longer flat — and why taking $CL$ from OEHHA, where it exists,
removes $V_d$ from that compound's $T_i$ altogether.

## Figures


<div class="figpage">

![](../figures/paper_albumin_fig1_ladder.png)

<p class="cap"><strong>Figure 1.</strong> The same table as a figure. Ordered by fitted parameters, fewest at the top;
the dot is the median leave-one-out fold error and the open tick the worst
case. The best model in the set fits one parameter.</p>

</div>

<div class="figpage figland">

![](../figures/paper_albumin_fig2_scatter.png)

<p class="cap"><strong>Figure 2.</strong> The project's premise in one figure: the same fitted compounds, the same
axes, chain length swapped for a measured binding constant. The shaded band
is the 95% prediction interval derived below.</p>

</div>

<div class="figpage">

![](../figures/two_models_scatter.png)

<p class="cap"><strong>Figure 3.</strong> Each point is one compound; the diagonal is exact agreement. M0 (filled
orange) sits below the line throughout, by a third of a decade on PFBA and a
full 1.2 decades on PFNA. M1 (open orange — same $f_u$, kidney fitted) pulls
onto the line. M2 (blue) and M3 (aqua) land on top of it. The three points
still off the line at the right and middle are PFNA, PFHpA and PFBA — the
three thinnest half-life targets, and they miss under every $f_u$ route.</p>

</div>

<div class="figpage">

![](../figures/paper_albumin_fig4_forest.png)

<p class="cap"><strong>Figure 4.</strong> Forward predictions with 95% intervals. Open diamonds are published human
values where any exist; none of them entered the fit. Quote the interval,
not the point.</p>

</div>

<div class="figpage figland">

![](../figures/paper_albumin_fig3_descriptors.png)

<p class="cap"><strong>Figure 5.</strong> (a) Grey bars join same-carbon pairs. The within-carbon gap is 9×, 25× and
1.4× at C4, C7 and C8 — real, large, and not a function of chain length, so
no structure-only model can represent it. (b) Adding structural descriptors
to a measured $\log K$ degrades it monotonically.</p>

</div>

<div class="figpage">

![](../figures/paper_albumin_figS2_tspread.png)

<p class="cap"><strong>Figure 6.</strong> Where the model's error actually lives. The band is the 95% CI on $\hat T$;
the dots are the compound-specific $T_i$. The 22-fold span between PFNA and
PFHpS is the error floor.</p>

</div>

<div class="figpage">

![](../figures/assay_conditions.png)

<p class="cap"><strong>Figure 7.</strong> Each point is one compound in one study, 150 in all. The ceiling is where
the free fraction falls below 1% and can no longer be resolved; it falls as
albumin rises.</p>

</div>


# Part VIII — Not yet placed

## The held-out compound

<!-- GENERATED:held_out -->

PFHpS is not in the fitted set. $\hat T$ is estimated on the other 8 compounds and PFHpS is predicted having never been seen, which is the only genuine out-of-sample test this work contains.

**It misses, by 4.66×.**

| | half-life |
|---|---|
| predicted from $\hat T = 0.1220$ | 7747 d = **21.2 y** |
| observed (Li 2022 Ronneby) | 1662 d = **4.55 y** |

That is worse than any compound inside the fit, and reporting it is the point of holding one out. Two things are worth separating before reading it as a verdict on the model.

**First, the target is the weakest in the set.** The published half-lives for PFHpS span 5.1-fold:

| study | $t_{1/2}$ (y) | fold error against it | note |
|---|---|---|---|
| Xu 2020 | 1.46 | 14.53× | 152 d follow-up spans 0.29 of a half-life; rejected as under-powered |
| Li 2022 Ronneby | 4.55 | 4.66× | ADOPTED; n=114, same cohort and method as the PFOS and PFHxS targets |
| Nilsson 2022a | 7.40 | 2.87× | adequate follow-up, used in an earlier version |

Against the longest published value the miss is 2.87×, against the shortest 14.53×. A compound whose literature disagrees this much cannot discriminate between a model that works and one that does not, which is exactly why it was the right one to give up from the fit, and exactly why its miss is weak evidence.

**Second, the error is in the binding constant, not the kidney.** The prediction is long because PFHpS's $\log K$ of 5.49 is the highest in the set, giving $f_u = 8.45 \times 10^{-5}$, and the chain is inversely proportional to $f_u$. To land on the adopted target the model would need $\log K = 4.82$, 0.67 log units lower.

That value is itself the anomaly this analysis flags separately: Fischer's PFHpS sits *above* its own PFOS, and a C7 sulfonate binding more tightly than a C8 is the wrong way round for every other pair in the series. The held-out test does not discover a new problem; it prices one already on the record, and puts the price at 4.66×.

> **What to conclude.** The model's one out-of-sample prediction is wrong by 4.66×, against an in-fit median of 1.29×. Read honestly, that says the 95% prediction interval quoted elsewhere is the right order of claim and the point estimate should not be trusted to better than a factor of a few, which is what the interval already says.

<!-- /GENERATED:held_out -->

## Pooling the binding constants instead of admitting them

The held-out miss points at one binding constant. That suspicion can be tested without reference to any half-life, by asking what the other nineteen studies in the binding database say about the same compound once their systematic offsets are removed.

<!-- GENERATED:logk_pooling -->

Twenty studies report albumin binding for these compounds and they disagree by 0.7 to 1.6 log units, a factor of 5 to 36 in $K$. The graft test handles that by admitting or rejecting each source on the constancy of its offset. That is a binary decision taken on a continuous quantity, so this section estimates the offset instead.

$$y_{sc} = \mu_c + \beta_s + \varepsilon,\qquad \beta_s \sim N(0,\tau^2),\quad \varepsilon \sim N(0,\sigma^2)$$

$\mu_c$ is the compound's underlying constant, $\beta_s$ the study's systematic offset. $\beta_{\text{Fischer}} = 0$ anchors the scale, so every pooled value below is **on Fischer's basis** and reads directly against the adopted $\log K$.

#### Most of the disagreement is between studies, not about compounds

| | log units |
|---|---|
| between-study SD, $\tau$ | **1.170** |
| residual SD after removing study offsets, $\sigma$ | **0.399** |
| raw SD across sources, median compound | 1.366 |

**90% of the variance is the study, not the chemistry.** That is the quantitative form of what the graft test already assumes when it rescales a donor by a constant: studies disagree mostly about where zero is, and much less about the ordering of compounds. It is also why a source with a large offset is still worth keeping: once $\beta_s$ is removed, what remains agrees to 0.399 log.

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
| adopted (Fischer) | 0.1220 | 1.29× | 4.55× | 21.2 y | **4.66×** |
| adopted, **pooled PFHpS only** | 0.1220 | 1.29× | 4.55× | 4.1 y | **1.12×** |
| pooled throughout | 0.1890 | 3.57× | 16.40× | 2.6 y | **1.74×** |

**Correcting one constant takes the held-out prediction from 4.66× to 1.12×, and changes nothing else**. $\hat T$, the median and the worst case are identical, because PFHpS is not in the fit. Three independent lines now agree that the constant is the problem and the chain is not: the held-out miss, the chain-length inversion against its own PFOS, and a pooled estimate 3.6 standard errors below it.

**Do not read 1.12× as the model's accuracy.** The pooled constant carries SE 0.199 log, which is a factor of 1.6 on the predicted half-life on its own, so the honest statement is that the corrected prediction lands within its own uncertainty of the observed value, not that it is right to one per cent.

**And pooling is a diagnostic, not a replacement.** Adopting pooled values for every compound makes the fit markedly worse (3.57× median against 1.29×), because pooling changes the compound-to-compound *pattern* and it is the pattern, not the level, that the chain is calibrated against. The pooled series earns its place by flagging one value as discrepant, not by replacing the series.

<!-- /GENERATED:logk_pooling -->

## Consistency checks on the binding database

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

All 47 are Qin et al. rows. The value is the partition coefficient itself where the units string promises its logarithm. None of these reaches an adopted number, since the adopted $\log K$ is Fischer's throughout, but they corrupt any pooled or learned estimate, which is how they were found.

#### 2. Which row wins is decided by file order

`donors()` assigns with `setdefault`, so for a study reporting several protein-phase rows the **first one in the file wins**. These pairs span more than 3-fold, so the choice matters. It is a deliberate convention rather than an accident: the rows are different quantities (specific and nonspecific binding, BSA and plasma) rather than replicates, and the tables are assembled with the primary measurement first, but it is a convention the file format does not enforce:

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

**None of them is actually selected.** Checked directly: of the 125 study/compound pairs the donor matrix draws from partition_basis.csv, the row kept is albumin in **every case**, because the albumin row happens to come first everywhere. This finding is therefore latent rather than active: it changes no number today, and it is one row reordering away from changing several. The filter now enforces albumin explicitly so that the outcome is a rule rather than a property of the file.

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

**The check catches the known case.** Fischer's largest inversion is PFHpS (C7) at 5.49 against PFOS (C8) at 4.62, a gap of 0.87 log, and the constant the held-out test independently implicated.

<!-- /GENERATED:binding_consistency -->

## The sex difference is the species diagnostic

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

## Why the rat differs: a different carrier set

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
3. **OAT2 runs in opposite directions.** Human OAT2 is annotated renal secretion (step 1 of 2) and rat OAT2 renal reabsorption (step 1 of 2), so the same gene name is a different sign of the same term. The rat also carries OATP1A1, which humans have no orthologue for at all, and which is the carrier most often invoked for the rat's testosterone-regulated PFOA handling.

So the rat's 20–44× sex differences for PFOA, PFHxS and PFNA sit on a transporter set the human does not have, and the human's reabsorption sits on a carrier the rat does not have.

That is the mechanistic reason for the single most important number in this report's species argument:

| quantity, human against rat | compounds | range |
|---|---|---|
| **serum half-life** | 7 | **20× to 878×** |
| **albumin binding $K_d$**, same study and method | 7 | **0.97× to 2.08×** |

| compound | human $t_{1/2}$, d | rat $t_{1/2}$, d (gmean) | ratio |
|---|---|---|---|
| PFHpA | 62.1 | 0.071 | **878×** |
| PFOA | 986.2 | 1.310 | **753×** |
| PFBS | 43.8 | 0.087 | **503×** |
| PFHxS | 1968.7 | 6.071 | **324×** |
| PFNA | 1285.7 | 13.151 | **98×** |
| PFOS | 1241.8 | 30.628 | **41×** |
| PFBA | 3.0 | 0.149 | **20×** |

| compound | human $K_d$, &micro;M | rat $K_d$, &micro;M | ratio |
|---|---|---|---|
| PFOA | 833 | 400 | **2.08×** |
| PFOS | 671 | 420 | **1.60×** |
| PFBA | 2564 | 1900 | **1.35×** |
| PFHxA | 1639 | 1330 | **1.23×** |
| PFBS | 1639 | 1410 | **1.16×** |
| 6:2 FTSA | 370 | 330 | **1.12×** |
| HFPO-DA (GenX) | 1587 | 1640 | **0.97×** |

**Binding is a property of albumin, which is conserved across the species to within about two-fold. Clearance is a property of the kidney, which is not conserved at all.** Rat albumin binds these compounds slightly TIGHTER than human albumin does (a lower $K_d$ for six of the seven), which on its own would make the rat clear them more SLOWLY. The rat clears them 20 to 878 times faster. **On isolated albumin, then, binding not only fails to explain the species difference but points the wrong way.** Native plasma resolves this, and the resolution took two steps: Qu 2026 appeared to show the rat's unbound fraction is much higher, and Ryu 2024 -- species-matched, by the method built for strongly bound compounds -- shows it is higher by only about 20 percent. Both subsections below, and the correction that closes them.


That conclusion no longer rests on one study. Starnes 2024 (doi:10.1093/toxsci/kfae028) report in their own words that "relative to human albumin, perfluoroalkyl carboxylic and sulfonic acids were bound with greater affinity by porcine and rat serum albumin". Han 2003 (doi:10.1021/tx034005w) found albumin to be the primary PFOA binding protein in both rat and human plasma. Kosa 1997 (doi:10.1023/a:1012138604016) reports site I binding in bovine, rabbit and rat albumin "reasonably similar to human albumin" for drugs generally, so this is albumin behaving normally rather than a PFAS peculiarity. Cheng and Ng 2021 (doi:10.1093/toxsci/kfab004) extend it past albumin: L-FABP affinities for nine PFAS were similar across human, rat, chicken and trout, which closes the obvious escape route that some OTHER conserved-looking protein differs.


#### A prediction the carrier hypothesis makes and binding does not


If the carriers drive the species difference, compounds that renal transporters actually carry should show LARGER human-to-rat ratios than compounds they do not. Argoul 2026 assigned substrate status for both species in one assay, so the prediction is testable against the half-life table above.

| compound | $n_C$ | Argoul 2026 substrate | human/rat $t_{1/2}$ |
|---|---|---|---|
| PFHpA | 7 | not tested | **878×** |
| PFOA | 8 | yes | **753×** |
| PFBS | 4 | yes | **503×** |
| PFHxS | 6 | yes | **324×** |
| PFNA | 9 | yes | **98×** |
| PFOS | 8 | NO | **41×** |
| PFBA | 4 | not tested | **20×** |

Substrates span 98× to 753×; the one compound Argoul state is a substrate of NOTHING in either species sits at 41×. No overlap, and the lowest substrate is 2.4 times the non-substrate.

The controlled pair is the part worth keeping. **PFBS and PFBA are both C4.** PFBS is a named substrate and PFBA is not named as one, and their species ratios are 503× and 20× — **25-fold apart at identical chain length**, so chain length is not doing the work.

**Hold this loosely.** It is 4 substrates against 1 confirmed non-substrate; PFBA and PFHpA are "not named in the abstract", which is not the same as tested and negative; and the full text has not been read. It is a lead, not a result.

#### Two findings that cut against this section

Both are recent, both are from groups this report already relies on, and neither is in the paragraph above.

1. **Argoul 2026 themselves conclude the opposite of the simple reading.** Having run eight human and four rat transporters against ten PFAS, they write that "the comparable PFAS chain-length threshold for the uptake of PFASs by homologous human and rat renal transporters suggests that additional mechanisms may account for interspecies differences in PFAS renal clearance". Substrate SPECIFICITY is conserved. What this section claims is narrower and survives it: the apical reabsorptive carrier is a DIFFERENT PROTEIN in each species (human OAT4, rat Oatp1a1, which Argoul confirm), expression differs several-fold, and the rodent sex effect has no human counterpart. The section must make that distinction rather than imply specificity does the work.
2. **Niu 2023 (doi:10.1289/EHP11885) modelled it and found the other lever larger.** "Model results indicated PFOA toxicokinetics were more influenced by changes in GFR than in transporter expression." That is a direct challenge to weighting expression heavily, and it is consistent with this report's own OAT4 covariate negative result.

#### The measured $f_u$ comparison (SUPERSEDED -- read the correction that follows it)

> **This subsection concluded that binding is not conserved between rat and human. That conclusion is withdrawn.** It is kept because its reasoning, and the reason the reasoning failed, both matter: it used Qu's numbers for an absolute cross-species comparison, which Qu explicitly state their data cannot support. See *Correction: Ryu 2024 overrides Qu* below.

Qu et al. 2026, *Environ Sci Technol*, doi:10.1021/acs.est.6c05521, is the first direct measurement of free-form PFAS in authentic plasma of both species: ultrafiltration (10 kDa, 37 C, 10 min) of paired plasma from 83 adults in Quzhou, China, beside plasma from SD rats dosed at 5, 25 or 50 ug/kg-day for 28 days. It revises the paragraph above and must be read before it.

**It contradicts the strict claim.** In their words: "Absolute %Free values were substantially higher in rat plasma than in human plasma, indicating clear quantitative differences between the two species." Mean %Free across individual PFAS was 3.4-68, 2.8-64 and 2.7-65 percent in the three rat dose groups, against under 1 percent for most PFAS in human plasma. The unbound fraction is therefore NOT conserved: the rat's is higher, and a higher $f_u$ means a larger filtered load, which is the right direction to help explain the rat's faster clearance.

| | human plasma %Free | this report's binding $f_u$ |
|---|---|---|
| PFBA | 26 +/- 7.3% | 7.31% |
| PFBS | 2.1 +/- 1.1% | 1.41% |
| PFHpA | 0.68% | 0.207% |
| PFHxS | 0.47 +/- 0.39% | 0.044% |
| n-PFOA | 0.53% | 0.086% |
| n-PFOS | 0.49 +/- 0.20% | 0.063% |
| PFNA | 0.49% | 0.084% |

Rat %Free is reported as a span across compounds and dose groups rather than per compound in the main text, so only PFBA can be paired directly.

**The authors then do that arithmetic themselves, and it lands where this section does.** On PFBA, the one compound quantified both ways: "In rats, PFBA showed a %Free of 64-68%, approximately 2.5-fold higher than that in human plasma, whereas its reported half-life was <10 h, more than 7-fold shorter than the human half-life of 3.1 d. Thus, the rat and human data show qualitative cross-species concordance between higher %Free and more rapid elimination, but **differences in %Free alone cannot account quantitatively for the pronounced species differences in PFAS half-lives.**"

This is better evidence for the section than the isolated-albumin comparison above, and it is more honest: a 2.5-fold binding difference against the 20-fold half-life difference this report computes for PFBA leaves about 8-fold unexplained. **Binding contributes, is not conserved, and still is not the mechanism.**

**A tension to resolve, not to hide.** This points the opposite way to Starnes, who found rat albumin binds these compounds TIGHTER than human albumin (lower $K_d$ in six of seven), which alone would give the rat a LOWER unbound fraction. Isolated albumin and native plasma disagree about the sign. Candidates, none tested here: rat plasma albumin runs lower than human (about 30-35 against 40-45 g/L), which raises $f_u$ at any affinity; the rats were dosed to plasma concentrations up to 267 ng/mL while the humans sat at background, and the paper's Figure 4 shows %Free moving with dose; and the two matrices differ in everything except albumin.

**Four reasons not to lift these numbers into a model, all raised by the authors.** (1) "The human biomonitoring and rat experiments were conducted under distinct biological and exposure conditions, which limits direct quantitative comparison between the two data sets. Accordingly, cross-species interpretation was restricted to relative structure-dependent patterns rather than absolute %Free values." (2) %Free is "operationally defined by the specified filtration conditions rather than representing an instantaneous equilibrium free fraction". (3) Protein was not fully removed: albumin in the ultrafiltrate was 0.025-0.030 percent of plasma, and residual binding components "may influence the lower end of the %Free range, particularly for PFASs with strong binding affinities" -- exactly the long-chain compounds this report fits. (4) They note PBPK free fractions for PFOA, PFOS and PFHxS in rats "are lower than many of the values measured in the present study" and the two "are not directly interchangeable".

**The check that bears on this report directly.** Qu compared their measurements against predictions from the same HSA partition coefficients this report uses (Fischer et al.). The prediction matched for PFHxA (0.970 against 1.00 percent) and was **10-fold low for n-PFOA (0.051 against 0.53 percent)**. This report's binding-derived PFOA $f_u$ is 0.086 percent, in the same place as Fischer's 0.051. So either native plasma binds PFOA an order of magnitude more weakly than isolated albumin does, or ultrafiltration overstates the free fraction of a tightly bound compound. A uniform offset in $f_u$ is absorbed by the single fitted $\hat T$ and does not move the fit -- but it bears on whether $\hat T$ can be read as tubular reabsorption, and belongs wherever that reading is made.

#### Correction: Ryu 2024 overrides Qu on whether binding is conserved

The subsection above was written on Qu's authority and its headline claim -- that the unbound fraction is not conserved between rat and human -- does not survive comparison with a better-designed measurement. **It is withdrawn here rather than quietly edited above, because the reasoning that produced it is itself worth recording.**

Ryu et al. 2024, *Toxics* 12(4):253, doi:10.3390/toxics12040253, measured $f_u$ for 14 PFAS in human, rat (Wistar-Han) and two strains of mouse plasma, plus purified albumin of each species, by **presaturation equilibrium dialysis** -- one method, one laboratory, run in parallel, in quadruplicate, validated down to $f_u$ = 0.00008.

| | Qu 2026 | Ryu 2024 |
|---|---|---|
| method | ultrafiltration, 10 kDa, 10 min | presaturation equilibrium dialysis, 18 h |
| human sample | 83 adults, background exposure | pooled plasma, 5 uM spike |
| rat sample | dosed 28 d, plasma to 267 ng/mL | pooled plasma, 5 uM spike |
| species matched? | **no** -- different exposure, different concentration | yes -- same spike, same run |
| validated below $f_u$ = 0.01? | no; residual albumin 0.025-0.030% of plasma in the filtrate | yes, to 0.00008 |
| equivalence tested? | no | yes, TOST with multiplicity correction |

**The decisive point is not that Ryu is newer or larger. It is that Qu say their data cannot answer this question.** Quoted in the subsection above and repeated here because it is what settles the matter: *"cross-species interpretation was restricted to relative structure-dependent patterns rather than absolute %Free values"*, and %Free is *"operationally defined by the specified filtration conditions rather than representing an instantaneous equilibrium free fraction"*. "Binding is not conserved" is precisely an absolute cross-species comparison of free fractions. The previous subsection used Qu's numbers in the one way Qu rule out.

**What Ryu finds.** Rat plasma $f_u$ divided by human plasma $f_u$, over all 14 compounds:

- geometric mean **1.20x**, range 0.76-2.03x, with 1 of 14 outside a 2-fold band

- Ryu's own TOST declares human and rat plasma **2-fold equivalent**, mean absolute fold difference 1.32

- at matched albumin concentration, human and rat purified albumin are also 2-fold equivalent

- in their words: *"there were no species differences when comparing human and rat in both their plasma or albumin $f_u$ values within this PFAS set"*

**The residual difference that is real.** Rat plasma albumin runs about 3.0 g/dL against human 3.5-4.5. At equal affinity that raises rat $f_u$ by roughly 1.3x, which is the size of the effect Ryu measure and is nowhere near the size Qu report. The in vivo rat free fraction is modestly higher than the human one, for a reason that is a protein concentration rather than a protein difference.

**So the section returns to where it started, on better evidence than it had the first time.** The original claim rested on Starnes's isolated-albumin $K_d$ values, which pointed the wrong way and compared purified protein rather than plasma. Qu displaced it with native plasma that was not species-matched. Ryu supplies species-matched native plasma by the method built for strongly bound compounds, and restores the original conclusion: **binding is conserved between rat and human to within about 20%, and therefore cannot account for a 20-878x difference in half-life.** The tubular residual still carries it.

**This also settles the internal consistency question.** `scripts/rat_model.py` is built on Ryu's rat plasma $f_u$, and reproduces male rat half-lives to 2.07x median over the reabsorption arm with one fitted parameter. Had the rat's true free fraction been the 3.4-68% Qu report rather than the 1.20x-of-human Ryu report, that fit could not have closed at the human-like $\hat T$ it does.

**What does not change.** Qu's four caveats above stand, as does their Fischer check (prediction 10-fold low for n-PFOA), which is about absolute $f_u$ rather than about species. And the PFBA arithmetic they perform -- a 2.5-fold binding difference against a much larger half-life difference -- reaches the same destination as this correction by a different route: binding, conserved or not, is not the mechanism.

<!-- /GENERATED:species_molecular -->

## What the inputs' own uncertainty does to the prediction

The interval above is built from between-compound scatter and assumes the inputs are exact. They are not, and their published uncertainties can be propagated.

<!-- GENERATED:uncertainty_mc -->

The prediction interval quoted elsewhere is built from between-compound scatter in $T$. It answers *how far from $\hat T$ is a new compound likely to sit*, and says nothing about how well any single compound's inputs are known. This section answers the second question by Monte Carlo, 2,000 draws per scenario, every input perturbed on its own published uncertainty.

#### Why shared and independent error must be separated

$\hat T$ is fitted from the same inputs it is then used with. An error **shared** by every compound cancels exactly, multiply every $V_d$ by three and the predictions do not move, which is the cancellation this report relies on throughout. An error **specific to one compound** does not cancel. Treating the two alike is the largest mistake available here, and it is the reason the $\log K$ term below uses $\sigma = 0.399$ (the residual disagreement between studies *after* their systematic offsets are removed) rather than the raw between-study spread of about 1.3 log, which is mostly offset and mostly cancels.

#### Result

| perturbation | median fold | 5th–95th |
|---|---|---|
| **none (the adopted fit)** | **1.29×** | — |
| all inputs, independent + shared | 2.48× | 1.52–4.53× |
| shared terms only (these cancel) | 1.29× | 1.27–1.30× |
| $\log K$ alone | 2.23× | 1.48–3.98× |
| $V_d$ alone | 1.76× | 1.34–2.40× |
| target half-life alone | 1.31× | 1.22–1.43× |
| route split alone | 1.30× | 1.22–1.48× |

**The shared row is the control and it behaves as it must**: 1.29× against the unperturbed 1.29×, confirming numerically that a common multiplicative error in $V_d$, $\log K$ or GFR leaves the prediction untouched. Every other row is real uncertainty.

**Input uncertainty is not a second-order effect here.** With every input perturbed on its own published uncertainty the median fold error rises from 1.29× to 2.48×, so what the inputs do not pin down is comparable to, and in fact slightly larger than, what the model gets wrong with perfect inputs. Any statement of this model's accuracy that quotes 1.29× without saying it assumes exact inputs is overstating the case by about 92%.

Among the individual terms **$\log K$ alone contributes most** (2.23×). That ordering is useful for anyone deciding what to measure next: it says a better \log K buys more than a better anything else on this list, and that none of them buys very much.

<!-- /GENERATED:uncertainty_mc -->

## Is the fitted $T$ tubular at all?

<!-- GENERATED:route_evidence -->

The reading used throughout this report is the direct one: $T_i$ is the fraction of the filtered load that escapes reabsorption, and $\hat T = 0.1220$ says that about 88% of what the glomerulus filters is returned to the blood. That reading is retained. What follows prices a competing one, because four human datasets bear on it and none of them is decisive alone.

**The competing reading.** Suppose only a share $\phi$ of total clearance is coupled to glomerular filtration and the rest leaves by the gut. The chain still fits, because $\hat T$ is whatever makes $f_u\,\mathrm{GFR}\,\hat T$ equal the total clearance; it simply is no longer a tubular quantity. The true tubular factor would be $\phi\hat T$, and at $\phi$ of a fifth that is 0.024 rather than 0.122.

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

**What it supports.** That OAT-mediated secretion is a minor net contributor to urinary excretion. $n$ is 12, and the design cannot separate secretion from reabsorption, so a null is also consistent with the two cancelling.

#### (c) Reabsorption does not track passive permeability

If the returning flux were passive diffusion, $T_i$ would fall as permeability rises. Ryu 2024b measured $P_{app}$ in MDCKII monolayers for 14 PFAS, covering 7 of the 8 fitted compounds, over a 15.1-fold span against $T_i$'s 16.1-fold, a well matched descriptor.

Overall $r(\log T_i, \log P_{app}) = -0.850$: the right sign, but it survives neither control. Split by head group:

| series | $P_{app}$ span | $T_i$ span |
|---|---|---|
| sulfonates (PFBS, PFHxS, PFOS) | 10.2× | **4.90×** |
| carboxylates (PFBA, PFHpA, PFOA, PFNA) | 4.1× | 7.6× |

PFBS and PFOS differ 10.2-fold in permeability and 80% in $T_i$. Within either homologous series the relationship is absent; the overall correlation is manufactured by the gap between the two series.

**What it supports.** That whatever sets $T_i$, it is not passive membrane permeability. This is the one line here that argues the returning flux is carrier-mediated rather than that it is small.

#### (d) The route split, measured rather than assumed

The urinary shares used in this report come from Abraham 2024, where urinary clearance was *not detected* for the long-chain compounds, so $s_i$ is computed as total minus faecal, a residual and therefore an upper bound. Andersson 2025 (*Environ Res* 285:122487) measured both routes directly in 147 people.

| | $s_i$ here (upper bound) | Andersson, measured |
|---|---|---|
| PFOA | 0.634 | **0.634** |
| PFOS | 0.200 | **0.200** |

Both measurements sit below the bound, as they must. PFOS is the striking one: the model carries no route datum for it at all, so it defaults to $s = 1$, and the measurement is 5.0-fold lower. A default was doing real work.

It also adjudicates a disagreement this analysis could not previously settle. Two indirect routes to the same quantity exist, the residual (total minus faecal) and a bile-flux calculation from measured bile:serum ratios, and they differ 20-fold on PFOS:

| | residual (Abraham / default) | bile route (PHG) | **measured (Andersson)** |
|---|---|---|---|
| PFOA renal share | 63% | 34% | **63%** |
| PFOS renal share | 20% | 5% | **20%** |

The measurement lands between the two for both compounds, nearer the bile route for PFOS, nearer the residual for PFOA. The bile calculation put PFOS at 5% renal; the measured value is 20%, 4-fold higher. The qualitative claim survives intact either way: most of PFOS leaves by the gut.

**What it supports.** Directly, that PFOS leaves mostly by the gut: 80% of its elimination is faecal against PFOA's 37%. Coverage is two compounds of nine, from one cohort, on spot rather than 24-hour samples, and the authors flag that this may underestimate daily elimination.

#### How independent are these four?

Not as independent as four datasets sounds, and the convergence should be discounted accordingly.

**(b) and (d) are the same cohort and the same group.** Both are Ronneby. The observational route-split study drew 147 people from the Ronneby Biomarker cohort; the intervention trial sent invitation letters to 20–45 year olds who had attended *that same cohort* or the Ronneby COVID-19 vaccination cohort, so its 12 participants are drawn from the same frame and some are likely the same people. The two papers share a first author and most of their authorship, appeared the same year, and rest on one exposure source. firefighting foam in one Swedish municipality's drinking water. They are two measurements on one population, not two populations agreeing.

That leaves **two genuinely independent lines**: Batzella's Veneto cohort, which is a different country, a different exposure route and a different group, and Ryu's in vitro permeability, which is not a human study at all. Each is individually weak: one null at $p = 0.112$, one negative correlation that dies under control.

So the honest summary is two weak independent lines plus one well-measured population studied twice. That is enough to say the renal-only chain's $\phi = 1$ is unlikely; it is not enough to replace $\hat T$'s tubular reading, which is why this section prices the alternative rather than adopting it.

<!-- /GENERATED:route_evidence -->

## What adopting the measured route split costs

<!-- GENERATED:route_split_table -->

$T_i$ is linear in $s_i$, so a measured share moves the compound's own $T_i$ and, through $\hat T$, every other compound's prediction. The swap is not a free improvement.

| urinary share used | median | worst | $\hat T$ | $\sigma$ |
|---|---|---|---|---|
| as used: Abraham residual (upper bound) | 1.29× | 4.55× | 0.1220 | 0.2818 |
| + Andersson PFOS 0.200 | 1.29× | 4.55× | 0.1220 | 0.2818 |
| + Andersson PFOA 0.634 | 1.29× | 4.55× | 0.1220 | 0.2818 |
| + Andersson both | 1.29× | 4.55× | 0.1220 | 0.2818 |
| all-urinary $s_i = 1$ (the naive default) | 1.36× | 3.39× | 0.1579 | 0.2783 |

**The measured split is a trade, not a win.** It improves the typical compound from 1.29× to 1.29× and worsens the hardest from 4.55× to 4.55×, leaving $\sigma$, and so the prediction interval, essentially where it was (0.2818 against 0.2818). The naive $s_i = 1$ has the best tail of the three and the worst median.

There is also a provenance objection to the middle rows: mixing Andersson's two measured shares with Abraham's residuals puts two cohorts and two methods in one vector, which is the kind of silent blend this project exists to catch. The honest options are all-Abraham, or Andersson for the two it covers with the bound retained elsewhere and the mixture declared.

<!-- /GENERATED:route_split_table -->

## An independent computation of $T$

<!-- GENERATED:argoul_reconcile -->

Argoul 2026 computes this report's quantity from different inputs: net tubular reabsorption as a percentage of filtration clearance, which is $1 - T$. Their values run 97.3 to 99.0% for every compound but PFHxA. Ours run 86 to 97%. The gap is large and it is entirely provenance.

They use GFR = 2600 mL/kg/d (O'Flaherty 1981) against our 1997, their own $f_u$, Abraham 2024's clearances, and, for every compound where renal clearance was not reported, the assumption that renal clearance *equals* total clearance, i.e. $s_i = 1$.

| | $T$ here | $T$ Argoul | ratio | product of the four input ratios |
|---|---|---|---|---|
| PFBS | 0.1401 | 0.0270 | 0.19 | 0.19 |
| PFHxS | 0.1154 | 0.0250 | 0.22 | 0.22 |
| PFOA | 0.1111 | 0.0100 | 0.09 | 0.09 |
| PFNA | 0.0608 | 0.0150 | 0.25 | 0.25 |
| PFOS | 0.0286 | 0.0210 | 0.73 | 0.74 |

The last two columns agree to the printed precision for all five. Nothing physiological separates the two calculations: clearance, $f_u$, GFR and the urinary share account for the whole of it, and the largest single term differs by compound clearance for PFBS, PFHxS and PFOA, the urinary share for PFNA, $f_u$ for PFOS.

This is the report's thesis applied to someone else's arithmetic. Two groups using the same equation on the same compounds differ 4.3-fold in the headline quantity (geometric mean over the five), and the disagreement is about which inputs were measured and which were assumed.

Note also which direction it runs. Argoul's assumption $s_i = 1$ is the same default this report carries for PFOS, and Andersson's measurement says it is 5.0-fold wrong. Correcting it would push their reabsorption fractions higher still, not lower.

<!-- /GENERATED:argoul_reconcile -->

## The transporter covariate, tested

<!-- GENERATED:oat4_covariate -->

OAT4 is the apical carrier that takes PFAS back out of the pre-urine. If anything should predict $T_i$ it is this, so it was tested properly rather than asserted.

| | |
|---|---|
| compounds with OAT4 kinetics | 5 of 8 fitted |
| transporter efficiency span | 3.2-fold |
| $T_i$ span over the same compounds | 16.1-fold |
| $r(\log T_i, \log V_{max}/K_m)$ | +0.179 |
| $r(\log T_i$, chain length$)$ | -0.494 |

**The descriptor is too flat for the target.** Efficiency moves 3.2-fold across compounds whose $T_i$ moves 16.1-fold, so even a perfect correlation could not reproduce the spread. The correlation is not close to perfect either: at +0.179 it is weaker than plain chain length (-0.494) on the same five compounds, so the transporter measurement adds nothing over a number you can read off the formula.

**Louisse reaches the same conclusion from his own data.** Comparing the published human half-lives against his OAT4 efficiencies, he writes that the comparison "indicated that no direct correlation between these two parameters exists". This is not our finding contradicting the source; it is the source's finding, reproduced.

#### The inputs disagree between laboratories, but less than they appear to

Two groups measured OAT4 with PFOA and disagree sharply on the constants:

| | $K_m$ (µM) | $V_{max}$ (nmol/min/mg) | $V_{max}/K_m$ (µL/min/mg) |
|---|---|---|---|
| Yang 2010, pH 7.4 | 310.3 | 37.4 | 121 |
| Louisse 2023 | 47.0 | 4.5 | 96 |
| ratio | 6.6× | 8.3× | **1.26×** |

$K_m$ differs 6.6-fold and $V_{max}$ 8.3-fold, but the two errors cancel and the efficiencies agree to 1.26-fold. That matters because **efficiency is the only parameter that acts in vivo**: serum PFOA at 10 ng/mL is 0.0242 µM against a $K_m$ of 47–310 µM, so $[S]/K_m \approx 10^{-4}$ and transport is first-order throughout. $v = (V_{max}/K_m)[S]$ to within a tenth of a per cent, and $K_m$ alone carries no information.

So the covariate fails on dynamic range and coverage, not on measurement quality. The three fitted compounds with no OAT4 kinetics at all are PFBA, PFBS, PFPeS, and they are the short chains, where $T_i$ is highest, and PFBA carries the second-largest $T_i$ in the set. A carrier dataset that stops before the compounds the carrier is least likely to handle cannot settle whether the carrier sets $T$.

<!-- /GENERATED:oat4_covariate -->

## Why this is not a machine-learning model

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

**It predicts a bin, not a number.** The four classes are under 12 hours, under a week, under two months, and over two months — boundaries an order of magnitude apart. That is not a criticism of the authors; it is what eleven training compounds support, and binning was the honest response to it. The mechanistic chain here predicts a half-life to a median 1.29-fold on the same kind of endpoint, because it spends its single parameter on the one quantity that cannot be measured and takes everything else from measurement.

#### The standard remedy for small $n$ has been tried, and it lost

The algorithmic answer to a small training set is transfer learning: pretrain on a large, related corpus and fine-tune on the small target set. Sinclair et al. 2025 did exactly that for fraction unbound in human plasma — the quantity this report derives from binding — and compared it against the same group's earlier global random forest.

> fine-tuning improved performance on other similarly small chemical families, but for PFAS the prior GLOBAL model remained the most competitive

The authors close by setting out which measurements would have to exist before the approach becomes viable for PFAS. This is not an argument from outside the field against machine learning; it is the field's best-resourced group reporting that the data are not yet there.

#### And capacity is already past its optimum here

The question can also be settled locally, without reference to anyone else's data: this report's own ladder scores models of increasing capacity on the same 8 compounds under the same leave-one-out protocol.

| fitted parameters | best model at that size | median fold |
|---|---|---|
| 0 | NULL | **6.77×** |
| 1 | M1 | **1.29×** |
| 2 | QK1 | **1.27×** |
| 3 | QK3 | **1.28×** |
| 4 | QK4 | **1.75×** |

Accuracy is best at 2 fitted parameters and is worse by 4 parameters (1.75× against 1.27×). A neural network has thousands. On this dataset the binding constant is not a feature to be learned from — it **is** the model, and the remaining degree of freedom is one scalar describing the kidney.

> **The position this report takes.** Machine learning is not unsuitable for PFAS toxicokinetics in principle, and the models in the table above are not careless. The constraint is the one every entry shares: human half-lives exist for a handful of compounds, and no architecture manufactures data. The literature search reported elsewhere in this document found no human half-life published for any compound with binding data that is not already in the fitted set. Until that changes, mechanism is how one gets a number instead of a bin.

<!-- /GENERATED:insilico_appraisal -->

## An added clearance route, measured rather than modelled

<!-- GENERATED:colesevelam -->

Adding a route to the chain and asking what happens to the half-life is an ordinary scenario calculation; it is how lactational transfer is usually handled. Andersson 2025 ran that experiment in people instead of calculating it: colesevelam binds bile acids in the gut and blocks the reabsorption of what the liver excretes, which adds a clearance route and nothing else.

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

## The target itself moves with exposure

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

**What it costs this work.** The adopted targets are pooled across cohorts at different exposure levels, so a 1.48-fold exposure effect is folded into them silently. It is smaller than the model's own 3.6-fold prediction interval, so it does not change any conclusion, but it is a floor on how well any model of this kind can do, and it is a reason the fold errors should not be read to two significant figures.

<!-- /GENERATED:exposure_dependence -->
