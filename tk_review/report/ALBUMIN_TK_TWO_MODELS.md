# Four models for a PFAS half-life

**One chain of equations, four rungs, one change per step.** Scope: straight-chain
perfluoroalkyl carboxylic and sulfonic acids with **4 to 10 perfluorinated
carbons**. Eight compounds in that range have human toxicokinetic data; the
fit uses **seven**, with PFDoDA and PFBA excluded and documented below.

| | M1 | M2a | M2b | M4 |
|---|---|---|---|---|
| fitted parameters | **0** | **1** | **1** | **2** |
| $f_u$ from | binding | binding | **measured** | binding |
| tubular factor | $T=1$ | $T$ fitted | $T$ fitted | split into $FR$, $S$ |
| median fold error | 15.0× | **1.5×** | 2.5× | 1.9× |
| worst fold error | 41.4× | 3.4× | 5.0× | **3.2×** |

For reference, predicting a single number for every compound (the null) gives
3.1× median and 18.5× worst.

**M1 → M2a** fits the kidney and changes nothing else. **M2a → M2b** changes
only where $f_u$ comes from. **M2b → M4** stops lumping two mechanisms into
one constant.

> **The headline.** A binding-derived $f_u$ from **one well-chosen study**
> beats a measured unbound fraction — 1.5× against 2.5× on the median, 3.4×
> against 5.0× on the worst case. An earlier version of this document
> concluded the opposite, because it averaged binding constants across sixteen
> studies. That averaging, not the binding data, was the problem.

**Notebook:** `notebooks/00_TWO_MODELS.ipynb`, 20 cells, five files from `Data/`.

---

## Scope, and two documented exclusions

The cutoff is **4 to 10 perfluorinated carbons**. Eight compounds in that
range have human toxicokinetic data; the fit uses **seven**. Two are excluded,
at opposite ends of the series, for opposite reasons — and in both cases
because one of the two *inputs* is unsupported, never because the compound
scored badly.

### PFDoDA (C12) — no usable clearance

Abraham's Table 4 reports it as **n.d. — not detected — in urine**, so its
renal clearance is a residual (total minus faecal), not a measurement. Every
$T$ computed for it rests on that residual. Its *binding* is fine: Fischer's
logK rises to 5.05, the highest in its set, exactly as a C12 carboxylate
should. Scored anyway on a $\hat T$ fitted without it, it misses by **36×**.

### PFBA (C4) — no usable binding

The mirror image. Its clearance is well measured (Abraham detected it readily
in urine, 1.00 mL/min) and **its kidney is unremarkable** — on the measured
$f_u$ its tubular factor is 0.048, squarely inside the other seven's 0.007 to
0.066. What the literature cannot agree on is how tightly it binds:

| study | PFBA logK |
|---|---|
| Starnes 2024 | 0.76 |
| Starnes 2025 | 0.77 |
| Gao 2019 | 1.55 |
| **required by the measured $f_u$** | **1.94** |
| Chen 2025 | 2.25 |
| Li 2021 | 2.27 |
| Muensterman | 3.30 |

**2.54 log units — a 350-fold spread**, the widest of any compound in scope.
Fischer does not report PFBA at all; its SPME depletion method needs
appreciable binding and PFBA is only ~77% bound.

The consequence shows up everywhere: **in every full-coverage binding study,
PFBA is the worst compound** — Chen 2025 8.3×, Muensterman 9.0×, Li 2021
24.7×, Gao 2019 59.6×, Starnes 2025 131.2×.

**Grafting one study's PFBA onto Fischer was tried and rejected.** Chen's
value bolted on scores 1.7× median / 3.0× worst, apparently better than
Fischer alone. But the two studies differ in **slope**, not by a constant —
the Chen − Fischer gap runs from −0.28 at C4 to −1.11 at C10 — so no single
offset puts one on the other's scale, and the raw graft places PFBA too low
by roughly a log unit. The error happens to cancel. Rescaled properly, PFBA
scores 7.9× to 82.7× depending on the donor. That is the same failure mode
that disqualified Chen's PFDoDA, and it is not a basis for including a
compound.

> **The symmetry is the reassuring part.** PFDoDA fails on clearance, PFBA
> fails on binding, and the model works on everything between them. Neither
> exclusion is a model failure dressed up as a scope decision, and the
> notebook scores both so the reader can check.

## Three corrections since the previous version

**1. The volunteer's own GFR.** Abraham measured his subject's creatinine
clearance twice (114.8 and 112.5 mL/min) and used the mean, **113.7 mL/min**,
for every kinetic calculation. We had been using 2570 mL/d/kg — the textbook
125 mL/min at 70 kg — **1.29× too high** for an 82 kg man. Now 1997 mL/d/kg.

**2. The urinary clearance is an upper bound, and is labelled as one.** Table 4
prints "n.d." for PFOA, PFNA, PFDA, PFHxS and PFOS. What this analysis calls
renal clearance is *total minus measured faecal*: a residual meaning
"everything not accounted for by faeces". Every $T$ derived from it is an
upper bound.

**3. The PFDoDA secretion claim is withdrawn.** It rested on $T=1.22>1$, which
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

| PFAS | $f_u$ binding | $f_u$ measured | fold |
|---|---|---|---|
| PFBS | 0.014145 | 0.036500 | 2.6 |
| PFHxS | 0.000443 | 0.000695 | 1.6 |
| PFHpA | 0.002070 | 0.004450 | 2.2 |
| PFOA | 0.000864 | 0.002450 | 2.8 |
| PFOS | 0.000626 | 0.000753 | 1.2 |
| PFNA | 0.000844 | 0.001870 | 2.2 |
| PFDA | 0.000486 | 0.000618 | 1.3 |

Binding-derived spread 32-fold, measured spread 59-fold, maximum disagreement
2.8×. **Two *measured* human series disagree by up to 4×** (Fischer's own
whole-serum values against Ryu's plasma values on PFOA), so neither is ground
truth.

**Equation (1) itself was never at fault.** In the three studies reporting a
constant, an unbound fraction *and* an albumin concentration together, it
closes to **1.17×** (Alesio 2022), **1.45×** (Allendorf 2019) and **1.22×**
(Bischel 2011). Every failure was in how constants were aggregated.

## M1 — binding only, nothing fitted

| PFAS | nC | measured | M1 | fold |
|---|---|---|---|---|
| PFBS | 4 | 51 d | 3.4 d | 15 |
| PFHxS | 6 | 1635 d | 97.9 d | 17 |
| PFHpA | 7 | 152 d | 21.5 d | 7 |
| PFOA | 8 | 2011 d | 48.6 d | **41** |
| PFOS | 8 | 1211 d | 84.3 d | 14 |
| PFNA | 9 | 1304 d | 51.0 d | 26 |
| PFDA | 10 | 862 d | 131.4 d | 7 |

Geometric mean 41 d predicted against 618 d measured.

## M2a — fit the kidney, keep the binding $f_u$

$$t_{1/2}=\frac{\ln2\cdot V_d}{f_u\cdot\mathrm{GFR}\cdot\hat T},
\qquad T_i=\frac{CL_{\mathrm{renal},i}}{f_{u,i}\cdot\mathrm{GFR}}\tag{8, 9}$$

Geometric mean of the per-compound $T_i$, scored **leave-one-out** — which is
not hygiene here: using a compound's own $T_i$ makes (9) cancel into
$t_{1/2}=\ln2V_d/CL$ and the model returns 1.000× by arithmetic.

**$\hat T = 0.0500$** — about 95% of what is filtered comes back.

| PFAS | $T_i$ | measured | M2a | fold |
|---|---|---|---|---|
| PFBS | 0.0665 | 51 d | 71 d | 1.4 |
| PFHxS | 0.0599 | 1635 d | 2019 d | 1.2 |
| PFHpA | 0.1413 | 152 d | 511 d | **3.4** |
| PFOA | 0.0201 | 2011 d | 836 d | 2.4 |
| PFOS | 0.0696 | 1211 d | 1783 d | 1.5 |
| PFNA | 0.0165 | 1304 d | 848 d | 1.5 |
| PFDA | 0.0599 | 862 d | 2711 d | 3.1 |

**Nothing worse than 3.4×, from one fitted number and a binding constant.**

## M2b — the same model on a measured $f_u$

**$\hat T = 0.0266$.**

| PFAS | $T_i$ | measured | M2b | fold |
|---|---|---|---|---|
| PFBS | 0.0258 | 51 d | 49 d | 1.0 |
| PFHxS | 0.0382 | 1635 d | 2498 d | 1.5 |
| PFHpA | 0.0657 | 152 d | 437 d | 2.9 |
| PFOA | 0.0071 | 2011 d | 518 d | 3.9 |
| PFOS | 0.0579 | 1211 d | 3005 d | 2.5 |
| PFNA | 0.0074 | 1304 d | 701 d | 1.9 |
| PFDA | 0.0471 | 862 d | 4283 d | **5.0** |

## Was one study the right call?

Every human albumin series covering at least six of the seven, through the
identical model:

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

**Fischer does not cover PFBA**, and no binding series covers it usably — see
the exclusions above. The eight-compound entries in this table all carry PFBA
as their worst compound.

## M4 — split the lumped $T$

$$CL_R=\mathrm{GFR}\,f_u(1-FR)+S
\;\Longrightarrow\;
T=(1-FR)+\frac{S}{\mathrm{GFR}\cdot f_u}$$

**$FR = 93.5\%$ reabsorbed, $\hat S = 0.0031$ mL/d/kg.** Median 1.9×, worst
3.2×.

**The second parameter buys almost nothing, and that is the finding.** $\hat S$
has collapsed from 0.0874 mL/d/kg (the previous version, nine compounds, on a
measured $f_u$) to 0.0031 — a factor of 28. Secretion now accounts for 0–13%
of renal clearance across the set, against 96% for PFDoDA before. M4 edges M2a
on the worst case (3.2× against 3.4×) and loses on the median (1.9× against
1.5×).

Two conclusions follow. The secretion term had been **absorbing $f_u$ error and
one unsupported compound**, not describing a transporter. And within C4–C10
with a good $f_u$, **one fitted parameter is enough** — the mechanism does not
need splitting until a genuinely secreted compound is in scope.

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
the single largest step: 15.0× → 1.5×.

**One parameter is enough across the usable range.** M4's secretion term
collapses to near zero once PFDoDA is out — it had been absorbing $f_u$ error
and one unsupported compound, not describing a transporter.

**Both exclusions are input failures, not model failures.** PFDoDA has sound
binding and unusable clearance; PFBA has sound clearance and unusable binding.
Each is scored in the notebook on parameters fitted without it.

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

1. **A usable PFBA binding measurement** would close the short-chain end. It
   needs a method with signal at ~77% bound, which the current literature
   lacks; a direct $f_u$ measurement is the more likely route.
2. **Revisit the bovine series.** Allendorf 2019 reaches 1.4× median against
   Ryu and validates internally at 1.45×, better than anything human. It is
   excluded only on species grounds — and two *human* measurements already
   differ by 4×.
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
