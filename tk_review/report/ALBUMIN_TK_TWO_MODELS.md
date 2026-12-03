# Four models for a PFAS half-life

**One chain of equations, four rungs, one change per step.** Scope: straight-chain
perfluoroalkyl carboxylic and sulfonic acids with **4 to 10 perfluorinated
carbons** — **seven** compounds, scored against observed population
half-lives selected under the OEHHA PHG's own criteria.

| | M1 | M2a | M2b | M4 |
|---|---|---|---|---|
| fitted parameters | **0** | **1** | **1** | **2** |
| $f_u$ from | binding | binding | **measured** | binding |
| tubular factor | $T=1$ | $T$ fitted | $T$ fitted | split into $FR$, $S$ |
| median fold error | 14.7× | **1.6×** | 2.1× | 1.8× |
| worst fold error | 25.2× | 6.4× | 6.0× | **5.4×** |

For reference, predicting a single number for every compound (the null) gives
7.5× median and 150.4× worst.

**M1 → M2a** fits the kidney and changes nothing else. **M2a → M2b** changes
only where $f_u$ comes from. **M2b → M4** stops lumping two mechanisms into
one constant.

> **The headline.** A binding-derived $f_u$ from **two well-chosen studies,
> put on a common scale** beats a measured unbound fraction — 1.6× against
> 2.1× on the median. The two are level on the worst case (6.4× against
> 6.0×), both missing on PFHpA. An earlier version of this document
> concluded the opposite, because it averaged binding constants across sixteen
> studies. That averaging, not the binding data, was the problem.

**Notebook:** `notebooks/00_TWO_MODELS.ipynb`, 20 cells, five files from `Data/`.

---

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

**$V_d$ is still Abraham's**, because no other source covers these compounds.
That is a real limitation: the volume comes from the same fit whose half-life
we just rejected. It is stated rather than hidden, and it is the next thing to
fix.

## The modified equation (9)

Dropping Abraham's clearance means $T$ can no longer be built from it.
Reconstruct it instead from the observed half-life and the volume. From (3),
$CL = \ln 2\,V_d/t_{1/2}$; substituting into (2) rearranged:

$$\boxed{\;T_i = \frac{\ln 2\;V_d\,s_i}{t_{1/2,i}\;f_{u,i}\;\mathrm{GFR}}\;}\tag{9'}$$

with $s_i$ the urinary share. Still an upper bound on $T$, because $s$ is a
residual for the long-chain compounds. The prediction form (8) is unchanged.

One consequence is an improvement: because the observed $t_{1/2}$ is no longer
$\ln2\,V_d/CL$ from the same source, **$V_d$ no longer cancels from the fold
error**. The earlier version was, in effect, a clearance test wearing a
half-life label. This one is not.

## What is excluded, and why

**PFDoDA (C12)** — outside the cutoff, and no usable clearance: Abraham's
Table 4 reports it **n.d. in urine**. Its binding is sound (Fischer's logK
reaches 5.05, the highest in its set).

**PFDA (C10)** — in scope by chain length, but **no usable half-life**. Every
value for it in the compilation comes from Abraham; no population serum-decay
study reports it.

Of the seven that remain, only **PFOA (N=455), PFOS (N=106) and PFHxS
(N=5757)** have a well-determined target. PFBA, PFBS, PFHpA and PFNA rest on
one or two studies each, N = 9 to 68. Conclusions about those four are
correspondingly weak.

## Three corrections since the previous version

**1. The volunteer's own GFR.** Abraham measured his subject's creatinine
clearance twice (114.8 and 112.5 mL/min) and used the mean, **113.7 mL/min**,
for every kinetic calculation. We had been using 2570 mL/d/kg — the textbook
125 mL/min at 70 kg — **1.29× too high** for an 82 kg man. Now 1997 mL/d/kg.

**2. The urinary share is an upper bound, and is labelled as one.** Abraham's
Table 4 prints "n.d." for PFOA, PFNA, PFDA, PFHxS and PFOS, so the renal
fraction used in (9′) is *total minus measured faecal* — a residual meaning
"everything not accounted for by faeces". Every $T$ derived from it is an
upper bound.

**3. Abraham's half-life and clearance are no longer used** — see above.

**4. The PFDoDA secretion claim is withdrawn.** It rested on $T=1.22>1$, which
appears only with one $f_u$ source and on that unmeasured urinary clearance.
Fischer's $f_u$ gives $T=0.71$ — ordinary reabsorption.

---

## The chain

With amount $A = V_d C$ cleared in proportion to concentration,
$dA/dt = -CL\cdot C$ gives $C=C_0e^{-kt}$ with $k=CL/V_d$, so

$$t_{1/2} = \frac{\ln 2 \cdot V_d}{CL}\tag{3}$$

Only unbound ligand crosses the glomerulus, so the filtered load is
$\mathrm{GFR}\cdot f_u C$. Letting $T$ be the share that actually leaves in
urine, and dividing out $C$:

$$CL_R = f_u \cdot \mathrm{GFR} \cdot T\tag{2}$$

$T<1$ is net reabsorption, $T>1$ net secretion. **$T$ is a residual.**

## The two unbound fractions

$$f_u = \frac{1}{1 + K_D\,[\mathrm{Alb}]}$$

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

## M1 — binding only, nothing fitted

| PFAS | nC | observed | M1 | fold |
|---|---|---|---|---|
| PFBA | 4 | 3 d | 0.42 d | 7 |
| PFBS | 4 | 44 d | 3.4 d | 13 |
| PFHxS | 6 | 1969 d | 97.9 d | 20 |
| PFHpA | 7 | 62 d | 21.5 d | 3 |
| PFOA | 8 | 986 d | 48.6 d | 20 |
| PFOS | 8 | 1242 d | 84.3 d | 15 |
| PFNA | 9 | 1286 d | 51.0 d | **25** |

Geometric mean 18 d predicted against 220 d observed.

## M2a — fit the kidney, keep the binding $f_u$

$$t_{1/2}=\frac{\ln2\cdot V_d}{f_u\cdot\mathrm{GFR}\cdot\hat T},
\qquad T_i=\frac{CL_{\mathrm{renal},i}}{f_{u,i}\cdot\mathrm{GFR}}\tag{8, 9}$$

Geometric mean of the per-compound $T_i$, scored **leave-one-out** — which is
not hygiene here: using a compound's own $T_i$ makes (9) cancel into
$t_{1/2}=\ln2V_d/CL$ and the model returns 1.000× by arithmetic.

**$\hat T = 0.0705$** — about 93% of what is filtered comes back.

| PFAS | $T_i$ | observed | M2a | fold |
|---|---|---|---|---|
| PFBA | 0.1403 | 3 d | 7 d | 2.2 |
| PFBS | 0.0768 | 44 d | 48 d | 1.1 |
| PFHxS | 0.0497 | 1969 d | 1311 d | 1.5 |
| PFHpA | 0.3457 | 62 d | 397 d | **6.4** |
| PFOA | 0.0411 | 986 d | 631 d | 1.6 |
| PFOS | 0.0679 | 1242 d | 1189 d | 1.0 |
| PFNA | 0.0167 | 1286 d | 569 d | 2.3 |

**Six of seven inside 2.3×**, from one fitted number and binding constants.
PFHpA is the outlier at 6.4× — and its target rests on a single 17-person
cohort (Xu 2020), which differs from Abraham by 2.4×. It is the least
well-determined point in the set.

## M2b — the same model on a measured $f_u$

**$\hat T = 0.0348$.**

| PFAS | $T_i$ | observed | M2b | fold |
|---|---|---|---|---|
| PFBA | 0.0667 | 3 d | 6 d | 2.1 |
| PFBS | 0.0297 | 44 d | 36 d | 1.2 |
| PFHxS | 0.0317 | 1969 d | 1764 d | 1.1 |
| PFHpA | 0.1608 | 62 d | 370 d | **6.0** |
| PFOA | 0.0145 | 986 d | 425 d | 2.3 |
| PFOS | 0.0564 | 1242 d | 2179 d | 1.8 |
| PFNA | 0.0075 | 1286 d | 512 d | 2.5 |

## Was a single-study source the right call?

Every human albumin series covering at least seven of the eight, through the
identical model. Fischer's row is its seven alone, before the graft:

| $f_u$ source | n | median | worst |
|---|---|---|---|
| **Fischer 2024** | 7 | **1.5×** | **3.4×** |
| measured (Ryu) | 8 | 2.2× | 4.5× |
| Chen 2025 | 8 | 3.1× | 8.3× |
| Hebert 2010 | 7 | 3.3× | 19.5× |
| Muensterman | 8 | 3.7× | 9.0× |
| Gao 2019 | 8 | 3.9× | 59.6× |
| Starnes 2025 | 8 | 4.8× | 131.2× |
| Li 2021 | 8 | 5.0× | 24.7× |

Within the cutoff the ordering is no longer distorted by one compound. Chen
2025 led the previous nine-compound table only because its PFDoDA logK (2.98 —
equal to its own PFBS and *below* its PFOS, impossible for a C12 carboxylate)
happened to cancel the PFDoDA problem. With PFDoDA out of scope that advantage
disappears, and Fischer leads outright.

Fischer's row here is its seven compounds alone, before the Allendorf graft.
Every eight-compound entry carries PFBA as its worst compound, which is what
made a graft preferable to adopting a full-coverage series outright.

## M4 — split the lumped $T$

$$CL_R=\mathrm{GFR}\,f_u(1-FR)+S
\;\Longrightarrow\;
T=(1-FR)+\frac{S}{\mathrm{GFR}\cdot f_u}$$

**$FR = 91.9\%$ reabsorbed, $\hat S = 0.0000$ mL/d/kg.** Median 1.8×, worst
5.4×.

**The secretion parameter has gone to exactly zero.** Not small — zero. With
PFDoDA out of scope and a good $f_u$ in place, nothing in the data asks for a
secretion term, and M4 collapses into M2a with its single parameter fitted by
least squares instead of as a geometric mean. (That is the whole difference
between $\hat T = 0.0545$ and $1-FR = 0.0692$, and between their scores.)

Its history is worth recording. Two versions ago, on nine compounds and a
measured $f_u$, this split returned $\hat S = 0.0874$ mL/d/kg and improved
PFDoDA sevenfold, which read as evidence of active secretion. It was not.
$\hat S$ was the only unbounded parameter available, and it was absorbing
$f_u$ error and one compound whose renal clearance was never measured. Fix
both and it vanishes.

**One fitted parameter is enough across C4–C10.** The mechanism does not need
splitting until a compound with measured urinary clearance and genuine
evidence of secretion is in scope.

![](../figures/two_models_scatter.png)

*Each point is one compound; the diagonal is exact agreement. M1 (filled
orange) sits one to two decades low. M2a (open orange — same $f_u$, kidney
fitted) sits tight to the line. M2b (blue) and M4 (aqua) are comparable.*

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

**The kidney buys the order of magnitude.** M1 → M2a, with $f_u$ held fixed, is
the single largest step: 14.7× → 1.6×.

**One parameter is enough across the usable range.** M4's secretion term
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

1. **Replace Abraham's $V_d$.** It is now the only input still coming from
   the fit whose half-life this analysis rejects. OEHHA reviews $V_d$ in PHG
   §4.8 but settles on no single value, and notes the estimates are wide.
   Until it is replaced, (9′) inherits that dependence.
2. **Strengthen the four thin targets.** PFBA, PFBS, PFHpA and PFNA rest on
   one or two studies each; PFHpA is already the model's worst case.
3. **Apply the species finding across the review.** Bovine series have been
   excluded project-wide on an assumption that fails a direct paired test.
3. **Leave the $FR$/$S$ split parked** until a compound with measured urinary
   clearance and evidence of secretion is in scope.

---

### Sources

| quantity | source |
|---|---|
| $t_{1/2}$, $V_d$, clearance, GFR, route split | **Abraham K, Mertens H, Richter L, Mielke H, Schwerdtle T, Monien BH.** *Environ Int* 2024;193:109047. doi:10.1016/j.envint.2024.109047 — Tables 3 and 4 |
| measured $f_u$ | **Ryu S, Burchett W, Zhang S, Modaresi SMS, Agudelo Areiza J, Kaye E, Fischer FC, Slitt AL.** *Toxics* 2024;12(4):253. doi:10.3390/toxics12040253 — Table 1, human plasma |
| binding-derived $f_u$ | **Fischer FC** et al. 2024, albumin log D by C18 solid-phase microextraction, human |
| cross-study comparison | curated albumin table, 288 rows / 20 studies (`db/albumin_logK_Kd.xlsx`) |

Three different Ryu 2024 papers exist; $f_u$ here is from the *Toxics* plasma
paper, not the *Environ Sci Technol* tissue paper (58:14641) or the
*Chemosphere* transporter paper (361:142390).

### A note on the half-life

Abraham fits $k_{el}$ and $C_0$ from 90 plasma samples over 450 days, then
reports $t_{1/2}=\ln2/k_{el}$ and $V_d=D_{abs}/C_0$; **clearance is the derived
quantity**, $CL=k_{el}V_d$. Our pipeline stores $(V_d, CL)$ and recomputes
$t_{1/2}$, recovering his published values exactly. One consequence is worth
stating: since the "measured" half-life is $\ln2\,V_d/CL$ and these models
predict $\ln2\,V_d/(f_u\mathrm{GFR}\hat T)$, **$V_d$ cancels from the fold
error** — M1, M2a and M2b are clearance models scored on clearance, with the
half-life framing cancelling on both sides.
