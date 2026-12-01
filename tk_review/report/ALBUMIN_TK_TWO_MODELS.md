# Four models for a PFAS half-life

**One chain of equations, four rungs, one change per step.** Eight compounds —
the straight-chain PFCA/PFSA with human toxicokinetic data that the binding
source covers.

| | M1 | M2a | M2b | M4 |
|---|---|---|---|---|
| fitted parameters | **0** | **1** | **1** | **2** |
| $f_u$ from | binding | binding | **measured** | binding |
| tubular factor | $T=1$ | $T$ fitted | $T$ fitted | split into $FR$, $S$ |
| median fold error | 15.0× | **2.2×** | 2.7× | 2.8× |
| worst fold error | 41.4× | 35.8× | 149.5× | **25.2×** |
| worst, excluding PFDoDA | 41.4× | **3.4×** | 6.7× | 4.6× |

**M1 → M2a** fits the kidney and changes nothing else. **M2a → M2b** changes
only where $f_u$ comes from. **M2b → M4** stops lumping two mechanisms into
one constant. Each step therefore attributes its gain to one thing.

> **The headline.** A binding-derived $f_u$ from **one well-chosen study**
> beats a measured unbound fraction — 2.2× against 2.7× on the median, 3.4×
> against 6.7× on the worst case excluding PFDoDA. The previous version of
> this document concluded the opposite, because it averaged binding constants
> across sixteen studies. That averaging, not the binding data, was the
> problem.

**Notebook:** `notebooks/00_TWO_MODELS.ipynb`, 20 cells, five files from `Data/`.

---

## Three corrections since the last version

**1. The volunteer's own GFR.** Abraham measured his subject's creatinine
clearance twice (114.8 and 112.5 mL/min) and used the mean, **113.7 mL/min**,
for every kinetic calculation. We had been using 2570 mL/d/kg — the textbook
125 mL/min at 70 kg — which is **1.29× too high** for an 82 kg man. Everything
else in this chain is his data; the GFR now is too (1997 mL/d/kg).

**2. The urinary clearance is an upper bound, and is labelled as one.**
Abraham's Table 4 prints the urinary clearance as **"n.d." — not detected —**
for PFOA, PFNA, PFDA, PFDoDA, PFHxS and PFOS. Long-chain PFAS were below the
limit of detection in urine. What this analysis calls renal clearance is
*total minus measured faecal*, a residual meaning "everything not accounted
for by faeces". Every $T$ derived from it is an upper bound.

**3. The PFDoDA secretion claim is withdrawn.** The previous version reported
that the kidney *secretes* PFDoDA, on the strength of $T = 1.22 > 1$. That
does not survive: its urinary clearance was never measured, and $T>1$ appears
only with one particular $f_u$. Fischer's gives $T = 0.71$ — ordinary
reabsorption. No other compound changes its qualitative answer between the two
sources.

---

## The chain

With amount $A = V_d C$ cleared in proportion to concentration,
$dA/dt = -CL\cdot C$ gives $C = C_0e^{-kt}$ with $k = CL/V_d$, so

$$t_{1/2} = \frac{\ln 2 \cdot V_d}{CL}\tag{3}$$

Only unbound ligand crosses the glomerulus, so the filtered load is
$\mathrm{GFR}\cdot f_u C$. Letting $T$ be the share that actually leaves in
urine, and dividing out $C$:

$$CL_R = f_u \cdot \mathrm{GFR} \cdot T\tag{2}$$

$T<1$ is net reabsorption, $T>1$ net secretion. **$T$ is a residual** —
everything the glomerular picture leaves out lands in it.

## The two unbound fractions

Equation (1) in its site form, $f_u = 1/(1+n[\mathrm{Alb}]K_a)$, needs a site
constant. We use the partition form instead,

$$f_u = \frac{1}{1 + K_D\,[\mathrm{Alb}]}$$

| PFAS | $f_u$ binding | $f_u$ measured | fold |
|---|---|---|---|
| PFBS | 0.014145 | 0.036500 | 2.6 |
| PFHxS | 0.000443 | 0.000695 | 1.6 |
| PFHpA | 0.002070 | 0.004450 | 2.2 |
| PFOA | 0.000864 | 0.002450 | 2.8 |
| PFOS | 0.000626 | 0.000753 | 1.2 |
| PFNA | 0.000844 | 0.001870 | 2.2 |
| PFDA | 0.000486 | 0.000618 | 1.3 |
| PFDoDA | 0.000233 | 0.000105 | 2.2 |

Binding-derived spread 61-fold; measured spread 348-fold. They disagree by at
most 2.8× — but **two *measured* human series disagree by up to 4×** (Fischer's
own whole-serum values against Ryu's plasma values on PFOA), so neither is
ground truth.

**Equation (1) itself was never at fault.** In the three studies reporting a
constant, an unbound fraction *and* an albumin concentration together, it
closes to **1.17×** (Alesio 2022), **1.45×** (Allendorf 2019) and **1.22×**
(Bischel 2011). Every failure was in how constants were aggregated.

## M1 — binding only, nothing fitted

$$t_{1/2} = \frac{\ln 2\cdot V_d}{f_u\cdot\mathrm{GFR}}\tag{4}$$

| PFAS | nC | measured | M1 | fold |
|---|---|---|---|---|
| PFBS | 4 | 51 d | 3.4 d | 15 |
| PFHxS | 6 | 1635 d | 97.9 d | 17 |
| PFHpA | 7 | 152 d | 21.5 d | 7 |
| PFOA | 8 | 2011 d | 48.6 d | **41** |
| PFOS | 8 | 1211 d | 84.3 d | 14 |
| PFNA | 9 | 1304 d | 51.0 d | 26 |
| PFDA | 10 | 862 d | 131.4 d | 7 |
| PFDoDA | 12 | 295 d | 528.2 d | 2 |

Geometric mean 56 d predicted against 563 d measured. Worth noting against the
previous version, which reported M1 missing by **932×**: most of that was the
pooled binding data and the wrong GFR, not the model.

## M2a — fit the kidney, keep the binding $f_u$

$$t_{1/2}=\frac{\ln2\cdot V_d}{f_u\cdot\mathrm{GFR}\cdot\hat T},
\qquad T_i=\frac{CL_{\mathrm{renal},i}}{f_{u,i}\cdot\mathrm{GFR}}\tag{8, 9}$$

$\hat T$ is the geometric mean of the per-compound $T_i$ — geometric because
$T$ multiplies and the score is a fold. **Leave-one-out**, which is not hygiene
here: using a compound's own $T_i$ makes (9) cancel into $t_{1/2}=\ln2V_d/CL$
and the model returns 1.000× by arithmetic.

**$\hat T = 0.0696$** — about 93% of what is filtered comes back.

| PFAS | $T_i$ | measured | M2a | fold |
|---|---|---|---|---|
| PFBS | 0.0665 | 51 d | 48 d | 1.1 |
| PFHxS | 0.0599 | 1635 d | 1376 d | 1.2 |
| PFHpA | 0.1413 | 152 d | 341 d | 2.2 |
| PFOA | 0.0201 | 2011 d | 585 d | 3.4 |
| PFOS | 0.0696 | 1211 d | 1211 d | 1.0 |
| PFNA | 0.0165 | 1304 d | 596 d | 2.2 |
| PFDA | 0.0599 | 862 d | 1848 d | 2.1 |
| PFDoDA | 0.7104 | 295 d | 10570 d | **35.8** |

Seven of eight inside 3.4×.

## M2b — the same model on a measured $f_u$

Only the $f_u$ source changes. **$\hat T = 0.0442$.**

| PFAS | $T_i$ | measured | M2b | fold |
|---|---|---|---|---|
| PFBS | 0.0258 | 51 d | 27 d | 1.9 |
| PFHxS | 0.0382 | 1635 d | 1382 d | 1.2 |
| PFHpA | 0.0657 | 152 d | 239 d | 1.6 |
| PFOA | 0.0071 | 2011 d | 299 d | 6.7 |
| PFOS | 0.0579 | 1211 d | 1646 d | 1.4 |
| PFNA | 0.0074 | 1304 d | 403 d | 3.2 |
| PFDA | 0.0471 | 862 d | 2358 d | 2.7 |
| PFDoDA | 1.5740 | 295 d | 44078 d | **149.5** |

## Was one study the right call?

Every human albumin series covering at least eight of the nine, through the
identical model:

| $f_u$ source | n | median | worst | median¹ | worst¹ |
|---|---|---|---|---|---|
| **Fischer 2024** | 8 | 2.2× | 35.8× | **1.5×** | **3.4×** |
| measured (Ryu) | 9 | **1.9×** | 138.8× | 2.2× | 4.5× |
| Chen 2025 | 9 | 2.5× | **8.9×** | 3.1× | 8.3× |
| Muensterman | 9 | 3.1× | 8.6× | 3.7× | 9.0× |
| Gao 2019 | 9 | 3.8× | 53.1× | 3.9× | 59.6× |
| Starnes 2025 | 9 | 4.1× | 119.5× | 4.8× | 131.2× |
| Li 2021 | 9 | 4.2× | 24.8× | 5.0× | 24.7× |

¹ excluding PFDoDA.

**Chen 2025 covers all nine and appears to win on worst case — do not use it.**
Its PFDoDA logK is **2.98**, identical to its PFBS (C4) and *below* its PFOS.
A C12 carboxylate cannot bind more weakly than a C8 sulfonate; C12 PFAS are
poorly soluble and prone to loss, which depresses an apparent constant. That
single artefact happens to cancel the PFDoDA problem. Strip PFDoDA out and
Fischer is clearly best. **Scoring well for the wrong reason is not a reason.**

Fischer's own series rises monotonically to 5.05 at C12, the highest in its
set, as chemistry requires.

**Why no full-coverage study was adopted.** None matches Fischer once PFDoDA
is removed, and PFBA — the one compound Fischer lacks — is the compound for
which the binding route works *best* anyway. Buying one compound at the cost
of doubling the error on the other seven is a bad trade.

## M4 — split the lumped $T$

$$CL_R=\mathrm{GFR}\,f_u(1-FR)+S
\;\Longrightarrow\;
T=(1-FR)+\frac{S}{\mathrm{GFR}\cdot f_u}$$

Two terms of different shape: $(1-FR)$ is bounded and carries no $f_u$;
$S/(\mathrm{GFR}f_u)$ is unbounded and scales as $1/f_u$. A single shared $T$
can represent the first and not the second.

**$FR = 96.0\%$ reabsorbed, $\hat S = 0.0874$ mL/d/kg.** Median 2.8×, worst
25.2×.

**M4 does not beat M2a here**, and that is itself informative. When the
earlier version ran this split on the *measured* $f_u$ it improved PFDoDA
sevenfold. With a better $f_u$ the improvement largely disappears — because
the secretion term had been absorbing $f_u$ error, not describing a
transporter.

![](../figures/two_models_scatter.png)

*Each point is one compound; the diagonal is exact agreement. M1 (filled
orange) sits one to two decades low. M2a (open orange — same $f_u$, kidney
fitted) straddles the line tightly. M2b (blue) is comparable except for
PFDoDA, two decades high. M4 (aqua) tracks M2a.*

## What this establishes

**How you aggregate binding data matters more than whether you measured
$f_u$.** One well-chosen study beats a measured unbound fraction; a
sixteen-study average of the same kind of data is roughly seven times worse
than either. The mechanism is understood: each compound's average is built
from a different set of laboratories, so differences between compounds partly
measure which lab ran them — and studies using high albumin concentrations
push the bound fraction above 99%, where the free concentration cannot be
resolved and the constant is **censored from above**. Censoring hits the
strongest binders hardest, which flattens the chain-length trend the model
needs. Across eleven studies, $\rho$(log albumin concentration, chain-length
slope) $= -0.59$; every study above 100 µM albumin returns a flat slope.

**The kidney buys the first order of magnitude.** M1 → M2a, with $f_u$ held
fixed, is the single largest step: 15.0× → 2.2×.

**PFDoDA defeats every source.** Its residual is about the kidney, not the
binding, and no $f_u$ fixes it. It is also the compound whose renal clearance
is least supported — never detected in urine.

**$T$ is an upper bound throughout**, because the renal clearance feeding it
is a residual rather than a measurement.

## The selection rule

Rather than a list of approved studies:

> A binding constant is admissible only if measured at an albumin
> concentration low enough to keep the bound fraction resolvable — below about
> 95% — and constants must be used **one study at a time, never averaged
> across studies**.

Mechanistic and auditable, and it would have excluded Bischel 2011, Li 2021
and both Starnes series without anyone needing to know the answer first.

## Next

1. **Find a low-albumin human series covering PFBA**, to close the one gap.
2. **Resolve PFDoDA's renal clearance** — or drop it from the fit and say so.
3. **Revisit the bovine series.** Allendorf 2019 reaches 1.4× median against
   Ryu and validates internally at 1.45×, better than anything human. It is
   excluded only on species grounds — and two *human* measurements already
   differ by 4×.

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
reports $t_{1/2}=\ln2/k_{el}$ and $V_d=D_{abs}/C_0$; **clearance is the
derived quantity**, $CL = k_{el}V_d$. Our pipeline stores $(V_d, CL)$ and
recomputes $t_{1/2}$, recovering his published values exactly. One consequence
is worth stating: since the "measured" half-life is $\ln2\,V_d/CL$ and these
models predict $\ln2\,V_d/(f_u\mathrm{GFR}\hat T)$, **$V_d$ cancels from the
fold error** — M1, M2a and M2b are clearance models scored on clearance, with
the half-life framing cancelling on both sides.
