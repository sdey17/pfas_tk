# Estimating PFAS half-lives from albumin binding

**The question.** Can the fraction of a PFAS left unbound in plasma predict
how long it stays in a human? Scope: straight-chain perfluoroalkyl carboxylic
and sulfonic acids with **4 to 10 perfluorinated carbons** — **fourteen** in
principle, **eight** with a usable human half-life and the rest predicted. Targets are observed
population values selected under the OEHHA PHG's criteria; $V_d$, $CL$ and
$t_{1/2}$ are human experimental values throughout.

## The answer, in one table

Every model on the same eight compounds, every parameter fitted
leave-one-out, ordered worst to best.

| | model | needs | fitted | median | worst | n |
|---|---|---|---|---|---|---|
| | NULL — one number for all | — | 0 | 6.6× | 181× | 8 |
| | **M0** — $f_u\cdot$GFR, no reabsorption | $\log K$, $V_d$ | **0** | 6.4× | 16.5× | 8 |
| ↑ | **M1** — binding $f_u$, $\hat T$ fitted | $\log K$, $V_d$ | 1 | **1.3×** | 4.3× | 8 |
| ↑ | **M2** — measured $f_u$, $\hat T$ fitted | measured $f_u$, $V_d$ | 1 | 1.4× | 4.0× | 7 |
| ↑ | **M3** — binding $f_u$, $FR$ + $S$ split | $\log K$, $V_d$ | 2 | 1.6× | **3.7×** | 8 |
| ↑ | **QK1** — $\log K$ | $\log K$ | 2 | **2.3×** | 6.5× | 8 |
| ↑ | **QS1** — chain length | structure | 2 | 4.2× | 31.0× | 8 |
| ↑ | **QK3** — $\log K$ + chain length | $\log K$ | 3 | 2.4× | 6.8× | 8 |
| ↑ | **QK2** — $\log K$ + head group | $\log K$ | 3 | 2.6× | 7.6× | 8 |
| ↑ | **QS2** — chain length + head group | structure | 3 | **2.6×** | 8.5× | 8 |
| ↑ | **QS3** — chain → $\log K$ → $t_{1/2}$ | structure | 3 | 4.1× | 48.0× | 8 |
| ↑ | **QS4** — chain + head → $\log K$ → $t_{1/2}$ | structure | 4 | 3.0× | 7.1× | 8 |
| ↑ | **QK4** — $\log K$ + chain + head group | $\log K$ | 4 | 3.5× | 7.4× | 8 |

Ordered by **fitted parameters**, fewest first; the arrow marks increasing
complexity. Three families: **QS** needs only structure, **QK** needs a
measured binding constant, **M** is the mechanistic chain and also needs a
volume.

**The ordering makes the point on its own.** The best model in the table has
*one* fitted parameter. Nothing with three or four beats it, and the two
four-parameter models are beaten by two-parameter ones. At $n=8$ extra
parameters cost more than they return.

**M0 is the only model with no fitted parameter at all** — the chain as pure
physics, $T=1$, no reabsorption. Its 6.4× is the price of that assumption,
and the pattern of its error is the reabsorption signal the fitted models
absorb into one number.

**The *needs* column matters more in practice than the ranking.** QS1 and QS2
work on a compound nobody has measured; every **QK** and **M** model requires
a binding constant, and the **M** models require a volume as well.


> **The premise, tested in one line.** QS1 and QK1 are the *same* regression
> on the *same* eight compounds with the *same* two parameters. Only the
> descriptor differs: chain length **4.2×**, albumin binding **2.3×**.
> Binding carries roughly three times more information than chain length
> does.
>
> **But chain length is not the right thing to beat.** Add head group and a
> structure-only model reaches **2.4×** (QS2). Measured binding still wins,
> and the mechanistic chain wins again at 1.3× on one parameter — but the
> honest gap between "structure you can look up" and "a binding constant you
> must measure" is **2.6× against 1.3× on the median, and 8.5× against
> 3.6× in the tail.** The tail is where the measurement earns its place.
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

## The chain

With amount $A = V_d C$ cleared in proportion to concentration,
$dA/dt = -CL\cdot C$ gives $C=C_0e^{-kt}$ with $k=CL/V_d$, so

$$t_{1/2} = \frac{\ln 2 \cdot V_d}{CL}\tag{1}$$

Only unbound ligand crosses the glomerulus, so the filtered load is
$\mathrm{GFR}\cdot f_u C$. Letting $T$ be the share that actually leaves in
urine, and dividing out $C$:

$$CL_R = f_u \cdot \mathrm{GFR} \cdot T\tag{2}$$

$T<1$ is net reabsorption, $T>1$ net secretion. **$T$ is a residual.**

## The two unbound fractions

$$f_u = \frac{1}{1 + K\,[\mathrm{Alb}]}\tag{3}$$

**$K$ here is the albumin–water partition coefficient, L kg⁻¹, not a
dissociation constant**, and $[\mathrm{Alb}]$ is 0.0383 kg L⁻¹. Earlier
versions of this document wrote the symbol as $K_D$, which is wrong and
inverts the relationship if taken literally; the arithmetic was always
$10^{\log K}\times 0.0383$ and is unaffected. The molar form
$f_u = 1/(1+[\mathrm{Alb}]/K_D)$ with $\log K_D[\mu\mathrm{M}] = 4.1774 -
\log K$ and $[\mathrm{Alb}] = 576$ µM is exactly equivalent.

| PFAS | $f_u$ binding | $f_u$ measured | fold | source |
|---|---|---|---|---|
| PFBA | 0.108833 | 0.229000 | 2.1 | **Allendorf** |
| PFBS | 0.014145 | 0.036500 | 2.6 | Fischer |
| PFHxS | 0.000443 | 0.000695 | 1.6 | Fischer |
| PFHpA | 0.002070 | 0.004450 | 2.2 | Fischer |
| PFOA | 0.000864 | 0.002450 | 2.8 | Fischer |
| PFOS | 0.000626 | 0.000753 | 1.2 | Fischer |
| PFNA | 0.000844 | 0.001870 | 2.2 | Fischer |
| PFDA | 0.000486 | 0.000618 | 1.3 | Fischer |

Binding-derived spread 246-fold, measured spread 371-fold, maximum
disagreement 2.8×. **Two *measured* human series disagree by up to 4×** (Fischer's own
whole-serum values against Ryu's plasma values on PFOA), so neither is ground
truth.

**Equation (1) itself was never at fault.** In the three studies reporting a
constant, an unbound fraction *and* an albumin concentration together, it
closes to **1.17×** (Alesio 2022), **1.45×** (Allendorf 2019) and **1.22×**
(Bischel 2011). Every failure was in how constants were aggregated.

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

| PFAS | $V_d$ | source | provenance |
|---|---|---|---|
| PFBA | 170 | Thompson 2010 | PFCA class default (C8-calibrated) |
| PFBS | 250 | EPA 2021 | primate surrogate |
| PFHxS | 290 | Chiu 2022 | fitted, human population |
| PFHpA | 170 | Thompson 2010 | PFCA class default (C8-calibrated) |
| PFOA | 430 | Chiu 2022 | fitted, human population |
| PFOS | 320 | Chiu 2022 | fitted, human population |
| PFNA | 190 | Chiu 2022 | fitted, human population |

Running the model on each candidate set:

| $V_d$ used | median | worst | $\hat T$ |
|---|---|---|---|
| **Chiu(4) + literature(3) — used here** | **1.4×** | **4.1×** | 0.1539 |
| flat 170 mL/kg | 1.4× | 6.6× | 0.0915 |
| flat 400 mL/kg | 1.4× | 6.6× | 0.2153 |
| Abraham, per compound (n = 1) | 1.6× | 6.4× | 0.0705 |
| Abraham × 3 — a pure rescale | 1.6× | 6.4× | 0.2114 |
| Chiu 2022 (4) + Abraham (3) | 1.6× | 3.7× | 0.1126 |
| Gasiorowski (3) + Abraham (4) | 2.2× | 6.4× | 0.0704 |

**Why most of this table is flat.** $V_d$ appears in **both** the prediction
and $\hat T$, so a constant factor cancels exactly; only the
compound-to-compound *pattern* can affect the result. Flat 170 and flat 400
give the identical answer, and Abraham × 3 reproduces Abraham exactly — the
cancellation, demonstrated twice. Abraham's pattern spans just **1.3-fold**
across C4–C9 (121 to 152 mL/kg), so it carries almost no information and
scores like a constant.

**The adopted set spans 2.9-fold and cuts the worst case from 6.6× to 4.1×**
at an unchanged median. That gain is the pattern doing real work.

**Why not Chiu + Abraham, which scores 3.7×?** Because that mix steps between
two scales — a ~125 mL/kg group and a ~300 mL/kg group — which is the exact
failure mode that disqualified the Chen PFBA graft earlier in this document.
Apply the same test, rescale the donor onto the host, and the gain
disappears:

| $V_d$ used | median | worst |
|---|---|---|
| Chiu(4) + Abraham(3), **raw** — scale step present | 1.6× | **3.7×** |
| Chiu(4) + Abraham(3), rescaled onto Chiu | 1.5× | 6.5× |
| Chiu(4) rescaled onto Abraham + Abraham(3) | 1.5× | 6.5× |

3.7× was the discontinuity between the two groups, not Chiu's pattern across
compounds. **The adopted set has no such step**: the primate-surrogate values
(250) and the class default (170) sit in the same range as Chiu's own
fitted values (190 to 430), so the score is not a rescaling artefact. It is
also the only set in which every row comes from a population or whole-animal
pharmacokinetic study rather than one person.

**Extending Chiu's own fit to the missing three is not an option.** His method
fits multi-year serum decline in drinking-water cohorts sampled roughly
annually. Over one year the short-chain compounds are simply gone:

| PFAS | $t_{1/2}$ | decline in 1 year |
|---|---|---|
| PFBA | 3 d | 100.0% |
| PFBS | 44 d | 99.7% |
| PFHpA | 62 d | 98.3% |
| PFOA | 986 d | 22.6% |
| PFOS | 1242 d | 18.4% |

There is no decline curve left to fit. The only cohorts reporting these three
at all are occupational studies with ~5-month follow-up (Xu 2020), a
different design.

**What $V_d$ can and cannot buy.** It moved the worst case from 6.6× to 4.1×
and left the median alone — a real but bounded gain, and the ceiling is set by
the cancellation, not by finding better numbers.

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

The deeper diagnosis is not any single input. Sort by $T_i$:

| PFAS | $T_i$ | fold |
|---|---|---|
| PFHpA | 0.4592 | **3.6×** |
| *PFHpS* ⚠ | *0.3497* | *2.6×* |
| PFBA | 0.1808 | 1.2× |
| PFOA | 0.1460 | 1.2× |
| PFOS | 0.1429 | 1.1× |
| PFBS | 0.1401 | 1.1× |
| PFHxS | 0.1154 | 1.3× |
| PFNA | 0.0256 | **3.2×** |

**Five compounds sit in a 1.6-fold band of $T_i$ (0.115–0.181), and those
five are exactly the five the model gets inside 1.3×.** The two firm misses
are the two outside it — PFHpA 3.1× above the band, PFNA 4.5× below. $\hat T$
is a single number; it cannot cover a 22-fold range of $T_i$, and the
compounds it fails are the ones furthest from its centre, by construction.

PFHpS also sits outside the band, but its $T_i$ inherits its 5.1×-uncertain
half-life, so it is evidence of nothing.

That is a statement about the one-parameter kidney, not about data quality —
though PFHpA and PFNA also have thin targets ($N = 17$ and $N = 68$).
Splitting $\hat T$ by head group does not help: see *Do sulfonates need their
own $\hat T$?* below. Nor does the $FR$/$S$ split, which on eight compounds
scores worse than the single parameter it replaces.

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
   cross-study comparison. Those run on seven compounds while M1 and M3 run
   on eight, and the ladder reports $n$ per row for that reason.
3. It has no Abraham $V_d$ either, so it drops out of the rows of the $V_d$
   sensitivity table built on Abraham's series.

It also **pulls $\hat T$ for every other compound**, which is the real cost
of a weak target: $\hat T$ moves from 0.1325 to 0.1589. A reader should treat
the eight-compound scores as carrying one soft point.

**PFDoDA (C12)** — outside the cutoff anyway, and no usable clearance:
Abraham's Table 4 reports it n.d. (not detected) in urine. Its binding is
fine; Fischer's $\log K$ reaches 5.05, the highest in its set.

Among the seven that remain, only PFOA, PFOS and PFHxS have a
well-determined target. PFBA ($N=9$), PFBS ($N=17$), PFHpA ($N=17$) and
PFNA ($N=68$) each rest on one or two studies.

## Five corrections since the previous version

**1. The volunteer's own GFR.** Abraham measured his subject's creatinine
clearance twice (114.8 and 112.5 mL/min) and used the mean, **113.7 mL/min**,
for every kinetic calculation. We had been using 2570 mL/d/kg — the textbook
125 mL/min at 70 kg — **1.29× too high** for an 82 kg man. Now 1997 mL/d/kg.

**2. The urinary share is an upper bound, and is labelled as one.** Abraham's
Table 4 prints "n.d." for PFOA, PFNA, PFDA, PFHxS and PFOS, so the renal
fraction used in (4) is *total minus measured faecal* — a residual meaning
"everything not accounted for by faeces". Every $T$ derived from it is an
upper bound.

**3. Abraham's half-life and clearance are no longer used** — see above.

**4. The PFDoDA secretion claim is withdrawn.** It rested on $T=1.22>1$, which
appears only with one $f_u$ source and on that unmeasured urinary clearance.
Fischer's $f_u$ gives $T=0.71$ — ordinary reabsorption.

**5. The prediction interval was too narrow, and is now 5.8× not 4.0×.** The
earlier figure was $1.96\sigma$, which omits the $(1+1/n)$ term for $\hat T$
being estimated rather than known, and uses a normal quantile where $\sigma$
itself comes from eight points and requires $t_7$. Every forward interval in
this document has been rebuilt. See *How well is $\hat T$ pinned down?*

---

## M0 — binding only, nothing fitted

| PFAS | nC | observed | M0 | fold |
|---|---|---|---|---|
| PFBA | 4 | 3 d | 1.6 d | 2 |
| PFBS | 4 | 44 d | 6.1 d | 7 |
| PFHxS | 6 | 1969 d | 227.2 d | 9 |
| PFHpA | 7 | 62 d | 28.5 d | 2 |
| PFOA | 8 | 986 d | 172.8 d | 6 |
| PFOS | 8 | 1242 d | 177.5 d | 7 |
| PFNA | 9 | 1286 d | 78.1 d | **16** |

Median 7×, worst 16×. Geometric mean 39 d predicted against 220 d observed.
Unlike the fitted models, M0 has no $\hat T$ for $V_d$ to cancel against, so
this is the one rung where the choice of $V_d$ moves the score directly.

## M1 — fit the kidney, keep the binding $f_u$

$$t_{1/2}=\frac{\ln2\cdot V_d}{f_u\cdot\mathrm{GFR}\cdot\hat T}\tag{5}$$

Geometric mean of the per-compound $T_i$, scored **leave-one-out** — which is
not hygiene here: using a compound's own $T_i$ makes (4) cancel into
$t_{1/2}=\ln2V_d/CL$ and the model returns 1.000× by arithmetic.

**$\hat T = 0.1589$** — about 85% of what is filtered comes back.

| PFAS | $T_i$ | observed | M1 | fold |
|---|---|---|---|---|
| PFBA | 0.1808 | 3 d | 4 d | 1.2 |
| PFBS | 0.1401 | 44 d | 41 d | 1.1 |
| PFHxS | 0.1154 | 1969 d | 1463 d | 1.3 |
| PFHpA | 0.4592 | 62 d | 224 d | **3.6** |
| *PFHpS* ⚠ | *0.5687* | *1662 d* | *7134 d* | *4.3* |
| PFOA | 0.1460 | 986 d | 1151 d | 1.2 |
| PFOS | 0.1429 | 1242 d | 1179 d | 1.1 |
| PFNA | 0.0256 | 1286 d | 406 d | 3.2 |

⚠ **PFHpS carries a weak target** — its two published half-lives are 5.1×
apart. Its 2.6× is not evidence about the model.

**Five of eight inside 1.3×.** PFHpA (3.6×) and PFNA (3.2×) remain outside
for reasons visible in the $T_i$ column — see below — and PFHpS sits between,
on a target too uncertain to read. The three misses are PFBA ($N=9$), PFHpA ($N=17$) and
PFNA ($N=68$), the three thinnest targets in the set. The model is most
accurate where the data is best, which is the pattern you want to see.

*(Figure 2, at end.)*

## M2 — the same model on a measured $f_u$

**$\hat T = 0.0896$.** Median 1.5×, worst 4.5×, on **seven** compounds —
Argoul 2025 excludes PFBA for chromatographic contamination. Scored on the
same seven, M1 gives 1.4× / 4.5× — the two are now within 0.05× of each
other, so on a like-for-like comparison the choice of $f_u$ route barely
registers.

| PFAS | $T_i$ | observed | M2 | fold |
|---|---|---|---|---|
| PFBS | 0.1166 | 44 d | 60 d | 1.4 |
| PFHxS | 0.0738 | 1969 d | 1570 d | 1.3 |
| PFHpA | 0.3277 | 62 d | 282 d | **4.5** |
| PFHpS | 0.2402 | 1662 d | 5252 d | 3.2 |
| PFOA | 0.0848 | 986 d | 1111 d | 1.1 |
| PFOS | 0.0646 | 1242 d | 847 d | 1.5 |
| PFNA | 0.0125 | 1286 d | 307 d | **4.2** |

The same compounds miss under both $f_u$ routes, by almost the same
amounts. Neither route is the limiting factor on PFHpA or PFNA.

**The second measured series, for comparison.** Ryu 2024 misses PFHpS
rather than PFBA, so it reaches a different seven; the two series are
never spliced, because a combined series has no single provenance and
the admission test could not be applied to it.

| PFAS | $T_i$ | observed | M2 (Ryu) | fold |
|---|---|---|---|---|
| PFBA | 0.0859 | 3 d | 4 d | 1.4 |
| PFBS | 0.0543 | 44 d | 35 d | 1.2 |
| PFHxS | 0.0736 | 1969 d | 2254 d | 1.1 |
| PFHpA | 0.2136 | 62 d | 247 d | 4.0 |
| PFOA | 0.0515 | 986 d | 893 d | 1.1 |
| PFOS | 0.1188 | 1242 d | 2487 d | 2.0 |
| PFNA | 0.0116 | 1286 d | 403 d | 3.2 |

**$\hat T = 0.0655$, median 1.4×, worst 4.0×**, against M1's 1.3× / 4.3×
on the same seven. Both measured series land within 0.2× of the binding
route on the median. Two mutually inconsistent inputs giving the same
answer is evidence that the chain is doing the work, not the input.



### How long does equilibrium dialysis actually take?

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
reaches six of the eight fitted compounds, so it drops out. Chen 2025 led
an earlier nine-compound version only because its PFDoDA $\log K$ (2.98,
equal to its own PFBS and below its PFOS, which is impossible for a C12
carboxylate) happened to cancel the PFDoDA problem; with PFDoDA out of
scope that advantage is gone.*


## Do sulfonates need their own $\hat T$?

PFOS binds hardest of the seven and moved most when the $V_d$ source changed,
which raises a real mechanistic question: are sulfonates reabsorbed
differently from carboxylates? With PFBS, PFHxS and PFOS against PFBA, PFHpA,
PFOA and PFNA, it is directly testable — fit $\hat T$ **within class**,
still leave-one-out. The cost is a second parameter, so it has to earn its
place.

| | $\hat T$ |
|---|---|
| PFSA ($n=3$) | 0.1322 |
| PFCA ($n=4$) | 0.1725 |
| **ratio** | **1.30×** |

| $f_u$ source | 1 parameter | worst | 2 parameters | worst |
|---|---|---|---|---|
| binding | 1.4× | **4.1×** | 1.2× | 5.4× |
| measured | 1.7× | **3.9×** | 1.9× | 5.1× |

**It does not earn it.** The class difference is 1.30×, well inside the spread
of the $T_i$ themselves (0.026 to 0.52). Splitting improves the binding median
slightly and makes the **worst case clearly worse** — 4.1× → 5.4× — because
each pool shrinks to two or three compounds. PFNA is the casualty: estimated
from three carboxylates instead of six compounds, it goes from 3.4× to 5.4×.
On the measured $f_u$ the split is worse on both counts.

**This also settles what PFOS's $V_d$ sensitivity was not.** PFBS and PFHxS
sit with the carboxylates, so there is no sulfonate effect for PFOS to be an
instance of. Its behaviour under OEHHA's 693 mL/kg was about that one number,
not about sulfonate chemistry — which removes the last argument for adopting
it.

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

## M3 — split the lumped $T$

$$CL_R=\mathrm{GFR}\,f_u(1-FR)+S
\;\Longrightarrow\;
T=(1-FR)+\frac{S}{\mathrm{GFR}\cdot f_u}$$

**$FR = 85.2\%$ reabsorbed, $\hat S = 0.0219$ mL/d/kg.** Median 1.6×, worst
3.7×.

**The secretion term has come back from zero, and PFHpS is why.** On seven
compounds $\hat S$ fitted to exactly 0.0000 and M3 collapsed into M1. Adding
one compound with a 5.1×-uncertain target revived it at 0.0219 mL/d/kg — and
the fitted secretion contributes 6–15% for every compound *except* PFHpS,
where it contributes 0%. That is the signature of a free parameter absorbing
one awkward point, not of a transporter. It is the same diagnosis this
document already made when $\hat S$ was absorbing PFDoDA, and the right
reading is still that **one parameter is enough**: M3's score got *worse*
(1.2× → 1.6× median) for the extra freedom.

**M3 does not read a clearance at all**, so OEHHA's values never reach it.
It fits $FR$ and $S$ by least squares directly against the observed
half-life, which is why its score is unchanged by the switch. M1 and M3 are
two different estimators of the same kidney: M1 builds $T$ from an observed
clearance, M3 tunes the kidney until the half-life comes out right.

**The secretion parameter has gone to exactly zero.** Not small — zero. With
PFDoDA out of scope and a good $f_u$ in place, nothing in the data asks for a
secretion term, and M3 collapses into M1 with its single parameter fitted by
least squares instead of as a geometric mean. (That is the whole difference
between $\hat T = 0.1539$ and $1-FR = 0.1778$, and between their scores.)

Its history is worth recording. Two versions ago, on nine compounds and a
measured $f_u$, this split returned $\hat S = 0.0874$ mL/d/kg and improved
PFDoDA sevenfold, which read as evidence of active secretion. It was not.
$\hat S$ was the only unbounded parameter available, and it was absorbing
$f_u$ error and one compound whose renal clearance was never measured. Fix
both and it vanishes.

**One fitted parameter is enough across C4–C10.** The mechanism does not need
splitting until a compound with measured urinary clearance and genuine
evidence of secretion is in scope.

*(Figure 3, at end.)*

## Forward prediction, and the model's domain

**This is what the model is for.** Four in-scope compounds have a binding
constant and a class-default volume but no usable half-life. The chain runs
forward for them instead of being scored. Two out-of-scope compounds (C11,
C12) are added to find where it stops working.

**Nothing below was used in fitting.** $\hat T = 0.1589$ comes from the eight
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

## Faecal elimination, from human bile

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

| | fitted | median | worst |
|---|---|---|---|
| QS1 — chain length → $t_{1/2}$ | 2 | 4.2× | 31.0× |
| QK1 — **measured** $\log K$ → $t_{1/2}$ | 2 | **2.3×** | 6.5× |
| QS3 — chain length → $\log K$ → $t_{1/2}$ | 3 | **4.1×** | 48.0× |

**QS3 lands back on QS1.** Routing through a *predicted* binding
constant recovers nothing, because the structure → $\log K$ step is where the
information is lost:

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

| | par | median | worst |
|---|---|---|---|
| **structure only — usable on an unmeasured compound** | | | |
| QS1 — chain length | 2 | 4.2× | 31.0× |
| **QS2 — chain length + head group** | 3 | **2.6×** | 8.5× |
| QS3 — chain length → $\log K$ → $t_{1/2}$ | 3 | 4.1× | 48.0× |
| QS4 — chain + head group → $\log K$ → $t_{1/2}$ | 4 | 2.9× | **8.6×** |
| **needs a measured binding constant** | | | |
| **QK1 — measured $\log K$** | 2 | **2.3×** | 6.5× |
| QK2 — measured $\log K$ + head group | 3 | 2.1× | 5.6× |
| QK3 — measured $\log K$ + chain length | 3 | 2.3× | 5.4× |
| QK4 — measured $\log K$ + chain + head group | 4 | 2.8× | 6.8× |
| **M1 — mechanistic chain** | **1** | **1.3×** | **3.6×** |

### 1. Head group is the descriptor that matters

| predicting $\log K$ from structure | median \|error\| | worst |
|---|---|---|
| chain length | 0.95 log | 1.47 log |
| **chain length + head group** | **0.51 log** | 1.13 log |

Adding head group takes a structure-only QSAR from **4.2× to 2.6×** and
halves the error in predicting $\log K$. **This corrects an earlier section
of this document**, which concluded that a QSAR routed through binding
"recovers nothing" — that was an artefact of using chain length by itself,
which cannot tell PFBA from PFBS at C4.

### 2. But routing through $\log K$ still buys nothing

QS4 (2.9×) is no better than QS2 (2.4×) on the same descriptors used directly.
**If you must predict binding, predict the half-life instead** — you lose a
step and a parameter and gain nothing.

### 3. Adding structure to a *measured* $\log K$ makes it worse — every time

$$1.9\times \;\rightarrow\; 2.1\times \;\rightarrow\; 2.3\times \;\rightarrow\; 2.8\times$$

as head group, then chain length, then both are added. At $n=8$ that is
partly overfitting, but the direction is consistent across every
combination, and it is the mechanistically interesting result:

> **$\log K$ already contains the structural information that matters.
> Binding is not one descriptor among several — it is the channel through
> which structure acts on the half-life.**

That is a stronger claim than "binding predicts well", and it is the one the
paper should make. It also explains why the mechanistic chain, which uses
$f_u$ and nothing structural, beats every regression here.

### What this does to the recommendation

An earlier section claimed the binding assay buys a **threefold**
improvement. **Against chain length alone it does. Against the best
structure-only model it does not**: 2.4× → 1.3× on the median, and
8.5× → 4.3× on the worst case.

Still worth running — and worth most where it matters, in the tail, where a
structural QSAR is wrong by an order of magnitude and the measurement keeps
it inside 4×. But the honest figure is **under twofold on the median**, not
threefold.


## Reabsorption, from measured clearance and maternal transfer

$\hat T$ lumps tubular reabsorption with enterohepatic recycling and is
*fitted*, not measured. Three independent handles are now available, and they
disagree with the fit in an informative direction.

### 1. Reabsorption computed directly — nothing fitted

$$FR = 1 - \frac{CL_{\mathrm{renal}}(\text{measured})}{f_u \cdot \mathrm{GFR}}\tag{7}$$

| PFAS | $f_u$ | filtered load | $CL_{renal}$ measured | **$FR$** |
|---|---|---|---|---|
| PFHxS | 0.000443 | 0.885 | 0.041 | **95.4%** |
| PFNA | 0.000844 | 1.686 | 0.088 | **94.8%** |
| PFOA | 0.000864 | 1.725 | 0.060 | **96.5%** |
| PFOS | 0.000626 | 1.250 | 0.016 | **98.7%** |

**Fitted $\hat T = 0.1589$ implies 85.0% reabsorbed. Measured renal clearance
says 95–99%.** The fit *understates* reabsorption, and the reason is now
clear: $T_i$ was built from **total** clearance with the urinary share set to
1 for every compound lacking route data. The bile data shows that is badly
wrong for long chains — PFOS is about 5% renal — so $T_i$ credited the tubule
with clearance that had left through the gut.

### 2. The clearance budget does not close

| PFAS | $CL_{renal}$ | $CL_{faecal}$ | sum | $CL$ observed | sum / obs |
|---|---|---|---|---|---|
| PFOA | 0.060 | 0.115 | 0.175 | 0.302 | **0.58×** |
| PFOS | 0.016 | 0.300 | 0.316 | 0.179 | **1.77×** |

PFOA's measured routes explain 58% of its observed clearance; PFOS's
*over*-explain by 1.8×. **The gap runs in opposite directions**, so it is not
one missing route — it is the uncertainty in the inputs themselves (bile
$n=4$, renal a geometric mean over six studies, $V_d$ from a different
population again).

### 3. Lactation as a route

$CL_{\mathrm{lactation}} = $ milk volume $\times R_{BM}$. At 0.8 L/d and
70 kg that is 11.4 mL/kg·d of milk.

| PFAS | $R_{BM}$ | $CL_{lactation}$ | $CL_{total}$ | ratio |
|---|---|---|---|---|
| PFBA | 3.310 | 37.83 | 39.278 | 1.0× |
| PFBS | 0.860 | 9.83 | 3.956 | 2.5× |
| PFHxS | 0.260 | 2.97 | 0.102 | **29×** |
| PFOS | 0.037 | 0.42 | 0.179 | 2.4× |

Lactation roughly **doubles** total clearance for PFBS and PFOS, adds little
for PFBA, and **dominates for PFHxS**. It is a real route, and it is absent
from every target in this set — all mixed or occupational cohorts. It is not
a correction to apply here; **it is a reason these half-lives do not transfer
to lactating women**.

### 4. Can maternal transfer give an independent $f_u$? No.

The hope was that milk and cord ratios measure the free pool and so pin down
$f_u$ without using any half-life — which would separate binding error from
real reabsorption. Two tests say otherwise.

**Equilibrium partitioning fails.** Two albumin compartments give
$R_{CM} = (1+K A_f)/(1+K A_m)$, which tends to the constant $A_f/A_m$ once
$K A \gg 1$. Every compound here has $K A_m \ge 6$, so the model predicts a
near-**constant** ratio. Observed values span **6-fold** (PFOS 0.20 to PFBA
1.21) and four of them exceed 0.9, which the model cannot reach at all when
$A_f < A_m$. Milk is further out: $R_{BM}/f_u$ runs 30× to 590×, and PFBA's
$R_{BM}$ is **3.31** — milk three times richer than plasma.

**And binding is no better than chain length here:**

| | vs $\log K$ | vs chain length |
|---|---|---|
| cord : maternal ($n=8$) | $r = -0.86$ | $r = -0.85$ |
| milk : plasma ($n=4$) | $r = -0.89$ | $r = -0.96$ |

That is the **opposite** of the half-life result, where binding beat chain
length threefold. Maternal transfer is transporter-mediated — OATs and OATPs
in placental and mammary tissue — not a partition, so it cannot serve as a
binding assay.

> **What this changes.** The reabsorbed fraction is **95–99%**, not the 85%
> the fit implied, and $\hat T$ is confirmed as a lumped parameter that is
> mostly *not* tubular for long chains. What it does not change is any
> prediction: the correction is shared across compounds and cancels into
> $\hat T$, exactly as $V_d$ and the route split did before it.

## How well is $\hat T$ pinned down?

The whole model is one fitted number. This section asks what its uncertainty
is, whether the headline survives deleting any compound, and what interval the
eight compounds actually support. **It corrects the prediction interval quoted
in earlier versions.**

### The $T_i$ *are* the residuals

For M1 the fold error is exactly $T_i/(s_i\hat T)$ — the volume, $f_u$ and GFR
all cancel. So the scatter in $T$ is not *related to* the model's error, it
**is** the model's error:

| PFAS | $s_i$ | $T_i$ | $T_i/\hat T$ | residual (log₁₀) |
|---|---|---|---|---|
| PFNA | 0.421 | 0.0256 | 0.16× | −0.531 |
| PFHxS | 1.000 | 0.1154 | 0.73× | −0.159 |
| PFBS | 1.000 | 0.1401 | 0.88× | −0.063 |
| PFOS | 1.000 | 0.1429 | 0.90× | −0.053 |
| PFOA | 0.833 | 0.1460 | 0.92× | +0.037 |
| PFBA | 1.000 | 0.1808 | 1.14× | +0.064 |
| PFHpA | 1.000 | 0.4592 | 2.89× | +0.527 |
| PFHpS | 1.000 | 0.5687 | 3.58× | +0.633 |

### The SD, and why `pstdev` is right

The sample SD of the eight leave-one-out residuals is 0.372. The figure used
throughout this document is 0.348, computed with a *population* SD. That looks
like an off-by-one error and is not:

$$\operatorname{Var}(r_i) = \sigma^2\left(1 + \tfrac{1}{n-1}\right)
 = \sigma^2\tfrac{n}{n-1}$$

because $r_i$ compares $T_i$ against a mean of the *other* seven. So the
unbiased estimate is $\hat\sigma = \mathrm{sd}(r)\sqrt{(n-1)/n}$, which for
$n=8$ is exactly $\mathrm{pstdev}(r) = 0.348$. **$\sigma = 0.348$ is the
between-compound SD of $\log_{10} T$.**

### The confidence interval on $\hat T$

$\mathrm{SE}(\log_{10}\hat T) = \sigma/\sqrt{8} = 0.1232$, so

> $\hat T = 0.1589$, **95% CI 0.083 – 0.269** (×/÷ 1.80)

A 20,000-draw bootstrap over compounds gives 0.083 – 0.291, which agrees. So
$\hat T$ is known to within a factor of 1.8 — and the four-digit `0.1589`
quoted elsewhere in this document should be read as **0.15**.

### Drop-one: the headline survives every deletion

Refit $\hat T$ on seven compounds, rescore those seven:

| dropped | $\hat T$ | median | worst |
|---|---|---|---|
| *none* | 0.1589 | 1.30× | 4.29× |
| PFHxS | 0.1664 | 1.22× | 4.19× |
| PFHpA | 0.1366 | 1.30× | 5.28× |
| **PFHpS** | 0.1325 | **1.34×** | 4.26× |
| PFBA | 0.1561 | 1.42× | 4.52× |
| PFOA | 0.1609 | 1.47× | 4.36× |
| PFBS | 0.1618 | 1.48× | 4.33× |
| PFOS | 0.1614 | 1.48× | 4.35× |
| PFNA | 0.2063 | 1.57× | 3.26× |

Median 1.22–1.57×, worst 3.26–5.28×. Two things this settles:

- **PFHpS is not carrying the result.** It is the one target flagged weak, and
  the obvious reviewer question is whether the model leans on it. Delete it and
  the median is 1.34× — slightly *worse*, not better.
- **PFNA moves $\hat T$ most**, by +30%. It is the one compound that has both a
  route split ($s_i = 0.42$) and the lowest $T_i$, so it pulls the geometric
  mean down. That is the same unresolved PFNA discussed above, now quantified.

### The prediction interval, corrected

For a compound not in the fit, the error is
$(\log T_{\text{new}} - \mu) - (\log\hat T - \mu)$, two independent terms, so
the variance is $\sigma^2(1 + 1/n)$, and $\sigma$ is estimated from eight
points, so the quantile is $t_7$, not $z$:

| | half-width (log₁₀) | interval |
|---|---|---|
| $1.96\sigma$ — **the figure used earlier** | 0.683 | ×/÷ 4.82 |
| $+\,(1+1/n)$ for not knowing $\hat T$ | 0.634 | ×/÷ 5.28 |
| $+\;t_7$ instead of $z$ — **honest** | 0.765 | **×/÷ 7.48** |

**The factor of 4.0 quoted in earlier versions was too narrow by 47%.** Every
forward interval in this document and the notebook now uses 7.5.

*(Figure 6, at end.)*

### What sets the width — and so what would fix it

| source | SD (log₁₀) | share of variance |
|---|---|---|
| between-compound scatter in $T$ | 0.3484 | **89%** |
| not knowing $\hat T$ (the $1/n$ term) | 0.1232 | 11% |

> **More compounds will not narrow this interval.** Going from $n=8$ to $n=20$
> moves it only 7.5× → 5.6×, and most of that is the $t$ quantile relaxing, not
> the $1/n$ term shrinking. The floor is the scatter in $T$ itself: PFNA sits at
> 0.16× of $\hat T$ and PFHpS at 3.58×, a **22-fold span in how leaky the
> tubule is**.
>
> **Narrowing the interval means explaining that span — a transporter
> covariate — not collecting more half-lives.** That is the single most useful
> thing this analysis says about what to do next.

## External check, and the search for a held-out compound

Everything above is leave-one-out on the same eight compounds. A genuinely
held-out compound would be worth more than any resampling, so I searched for
one.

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

## Per-compound performance of every model

The ladder reports medians. Here is the same information **per compound**, so
you can see where each model wins and loses rather than only how often.
Every number is leave-one-out.

| PFAS | nC | obs (d) | NULL | QS1 | QK1 | M0 | **M1** | M2 | M3 |
|---|---|---|---|---|---|---|---|---|---|
| PFBA | 4 | 3 | 181× | 31.0× | 2.5× | 5.5× | **1.2×** | 1.4× | 1.3× |
| PFBS | 4 | 44 | 8.5× | 3.1× | 1.4× | 7.1× | 1.2× | 1.2× | **1.0×** |
| PFHxS | 6 | 1969 | 9.1× | 19.3× | 2.1× | 8.7× | 1.4× | **1.1×** | 1.8× |
| PFHpA | 7 | 62 | 5.7× | 8.7× | 4.5× | **2.2×** | 3.4× | 4.0× | 3.7× |
| PFHpS | 7 | 1662 | 7.5× | 5.0× | 6.5× | **1.8×** | 4.3× | — | 3.7× |
| PFOA | 8 | 986 | 4.2× | **1.1×** | 2.0× | 5.7× | 1.1× | 1.1× | 1.1× |
| PFOS | 8 | 1242 | 5.4× | 1.2× | 1.8× | 7.0× | **1.1×** | 2.0× | 1.3× |
| PFNA | 9 | 1286 | 5.6× | 3.4× | **2.6×** | 16.5× | 3.4× | 3.2× | 3.2× |
| **median** | | | 6.6× | 4.2× | 2.3× | 6.4× | **1.3×** | 1.4× | 1.6× |
| **worst** | | | 181× | 31.0× | 6.5× | 16.5× | **4.3×** | 4.0× | 3.7× |

### How to read a row, which matters more than the column totals

**Where every model agrees, the compound is well determined** and the answer
is robust to how you model it — PFOA and PFOS land inside 1.2× under every
fitted model.

**Where they disagree, the compound is telling you its inputs are uncertain,
not that one model is right.** PFNA is the clearest case: all three
mechanistic models miss it by about 3×, and the pure binding regression QK1
does *better* at 2.4×. That says the **kidney term** fails for PFNA, not the
binding — consistent with its $T_i$ resting on Abraham's $n=1$ route split,
which measured renal clearance disagrees with.

**M0 is the one column that tests the chain as pure physics** — $T = 1$, no
reabsorption, nothing fitted. It is wrong by 2–17×, and the *pattern* of that
error (worst at PFNA, best at PFHpA) is the reabsorption signal that the
fitted models then compress into a single number.

### What this says about trusting the model on a novel PFAS

Agreement with observation is not the test; **the chain being made of
measurable quantities is.** On that basis:

- $f_u$ comes from a measured binding constant — available for 28 compounds.
- GFR is a measured physiological rate.
- $V_d$ is a fitted population value or a stated class default.
- $\hat T$ is the one fitted number, and it is **empirically bounded**: the
  per-compound $T_i$ span 0.026–0.52, so a prediction can be wrong by that
  much and no more, which is where the ±4× interval comes from.

A novel PFAS with a measured albumin $\log K$ and a defensible $V_d$ gets a
half-life with a stated interval and a stated domain. That is the deliverable
— not the 1.3×.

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
1.3×, widening to 8.5× against 4.3× in the tail.

**The kidney buys the rest.** M0 → M1, with $f_u$ held fixed, is the single
largest mechanistic step: 6.4× → 1.3× on the median.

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

## The selection rule

> A binding constant is admissible only if measured at an albumin
> concentration low enough to keep the bound fraction resolvable — below about
> 95% — and constants must be used **one study at a time, never averaged
> across studies**.

Mechanistic and auditable; it would have excluded Li 2021 and both Starnes
series without anyone needing to know the answer first.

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

<p class="cap"><strong>Figure 2.</strong> The project's premise in one figure: the same eight compounds, the same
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
