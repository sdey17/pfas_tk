# Where we are focusing: four models

**The simplest rungs, in order, one change at a time.** Model 1 fits nothing.
Models 2a and 2b fit one number each — the *same* number, differing only in
where $f_u$ comes from. Model 3 fits two and throws the mechanism away.

| | Model 1 | Model 2a | Model 2b | Model 3 |
|---|---|---|---|---|
| fitted parameters | **0** | **1** | **1** | **2** |
| $f_u$ from | $K_a$ | $K_a$ | **measured** | not used |
| tubular factor $T$ | assumed $=1$ | fitted | fitted | not used |
| what it needs | $K_a$, $V_d$ | $K_a$, $V_d$ | $f_u$, $V_d$ | $K_a$ + past $t_{1/2}$ |
| median fold error | 500× | 5.2× | **1.9×** | 4.0× |
| worst fold error | 2340× | 23× | 139× | **5.8×** |
| mechanistic? | yes | yes | yes | **no** |

Models 1, 2a and 2b rest on the same two equations, so those comparisons are
clean — exactly one thing changes at each step. **1 → 2a** fits $T$ and alters
nothing else. **2a → 2b** swaps the $f_u$ source and alters nothing else. That
is what lets us say *which* change paid.

**Scope.** Straight-chain perfluoroalkyl carboxylic and sulfonic acids with 4
to 12 carbons — the nine with human toxicokinetic data. Fluorotelomers,
ethers, sulfonamides and Cl-PFESAs are excluded by name, because they bind by
different chemistry.

**Notebook:** `notebooks/00_TWO_MODELS.ipynb`, 17 cells, reads three files
from `Data/`.

---

## The shared chain

Two standard results, then one assumption each.

With amount $A = V_d C$ cleared in proportion to concentration,
$\frac{dA}{dt} = -CL\cdot C$ integrates to $C = C_0 e^{-kt}$ with $k = CL/V_d$,
so

$$t_{1/2} = \frac{\ln 2 \cdot V_d}{CL}\tag{3}$$

Only unbound ligand crosses the glomerulus, so the filtered load is
$\mathrm{GFR}\cdot f_u C$. Letting $T$ be the share of it that actually leaves
in urine, clearance is excretion per unit plasma concentration and $C$ divides
out:

$$CL_R = f_u \cdot \mathrm{GFR} \cdot T\tag{2}$$

$T=1$ is pure filtration, $T<1$ net reabsorption, $T>1$ net secretion. **$T$ is
a residual** — everything the glomerular picture leaves out lands in it.

## Model 1 — binding only

With $n$ equivalent sites per albumin and the ligand vastly outnumbered by
them, $f_u = 1/(1 + n[\mathrm{Alb}]K_a)$. Setting $T=1$ and substituting into
(2) and (3):

$$\boxed{\;t_{1/2} = \frac{\ln 2 \cdot V_d\,(1 + n[\mathrm{Alb}]K_a)}{\mathrm{GFR}}\;}\tag{4}$$

Nothing is fitted.

| PFAS | nC | measured | Model 1 | fold |
|---|---|---|---|---|
| PFBA | 4 | 4 d | 0.15 d | 28 |
| PFBS | 4 | 51 d | 0.65 d | 78 |
| PFHxS | 6 | 1635 d | 0.82 d | 1994 |
| PFHpA | 7 | 152 d | 0.99 d | 153 |
| PFOA | 8 | 2011 d | 0.86 d | 2340 |
| PFOS | 8 | 1211 d | 1.30 d | 932 |
| PFNA | 9 | 1304 d | 1.39 d | 938 |
| PFDA | 10 | 862 d | 1.73 d | 500 |
| PFDoDA | 12 | 295 d | 4.02 d | 73 |

**Geometric mean: 0.98 days predicted, 327 days measured.**

A reasonable prior is "a few days" — binding is strong, so the compound is
mostly bound, so filtration is slow. That prior is right, and that is the
problem: the measurements are in years. The albumin literature disagrees about
$K_a$ by ~700-fold, which moves this between 0.05 and 36 days — **every value
in that range is still in days.**

## Model 2a — which of the two changes pays?

Before accepting Model 2b, note that it alters **two** things at once: it fits
$\hat T$ *and* replaces the binding-derived $f_u$ with a measured one. The
250-fold gain cannot be attributed to either. So hold $f_u$ at the
binding-derived value and fit $\hat T$ anyway.

There is an exact identity here. Because $t_{1/2} = \ln2\,V_d/CL$, equation (9)
evaluated with the binding-derived $f_u$ collapses to

$$T_i \;=\; \underbrace{\frac{t^{\,\mathrm{M1}}_{1/2,i}}{t^{\,\mathrm{obs}}_{1/2,i}}}_{\text{Model 1's fold bias}}\times\;(\text{urinary share})_i$$

so **fitting $\hat T$ is arithmetically identical to recentring Model 1 on its
own geometric-mean bias.** It can remove an offset; it cannot add information.
Whether that suffices is an empirical question.

| PFAS | measured | Model 2a | fold |
|---|---|---|---|
| PFBA | 4 d | 97 d | **23.1** |
| PFBS | 51 d | 372 d | 7.4 |
| PFHxS | 1635 d | 314 d | 5.2 |
| PFHpA | 152 d | 523 d | 3.4 |
| PFOA | 2011 d | 315 d | 6.4 |
| PFOS | 1211 d | 547 d | 2.2 |
| PFNA | 1304 d | 525 d | 2.5 |
| PFDA | 862 d | 699 d | 1.2 |
| PFDoDA | 295 d | 2074 d | 7.0 |

$\hat T = 0.0022$, against 0.0347 for Model 2b. The 16-fold gap *is* the $f_u$
offset, absorbed wholesale.

### It does not work, and the failure is the lesson

The fold errors look respectable — median 5.2×, worst 23×, far better than
Model 1's 500×. Three diagnostics say that is an illusion:

| diagnostic | Model 2a | |
|---|---|---|
| median fold error | 5.2× | **worse than the null's 4.7×** |
| spread of predictions | 21-fold | measurements span 481-fold |
| rank correlation with measurement | **+0.03** | i.e. none |

A predictor that never leaves the middle of the range cannot be badly wrong,
and cannot be right for a reason. The respectable worst case is
**under-dispersion, not accuracy**. Strip out the two C4 compounds and the
null beats it on both metrics (2.1× vs 2.6× median, 5.2× vs 15.6× worst) — so
what little 2a achieves is separating short-chain from long-chain, which is
chain length, not binding.

**Why.** Binding-derived $f_u$ spans 10-fold across these nine compounds;
measured $f_u$ spans **2181-fold**. Equation (1) fed with literature $K_a$
cannot generate the range that exists. Worse, the discrepancy is not constant
— it runs from 1× for PFBA to 226× for PFDoDA, a monotone trend with chain
length. **A single $\hat T$ removes offsets, never trends.**

> **The finding.** Literature albumin binding constants cannot substitute for a
> measured unbound fraction in a PFAS toxicokinetic model — not because they
> are biased (a fitted constant removes bias), but because they compress the
> very range the model needs, and compress it systematically with chain length.

This is a negative result worth more than the model would have been, and it
pre-empts the obvious question: *why not just use the binding constants?*

## Model 2b — one fitted number, measured $f_u$

Keep (2) and (3). Use the measured $f_u$, and fit one $\hat{T}$ shared by all
nine:

$$\boxed{\;t_{1/2} = \frac{\ln 2 \cdot V_d}{f_u \cdot \mathrm{GFR} \cdot \hat{T}}\;}\tag{8}$$

$\hat{T}$ is the geometric mean of the per-compound tubular factors, each from
that compound's own **urinary** clearance:

$$T_i = \frac{CL_{\mathrm{urinary},i}}{f_{u,i}\cdot \mathrm{GFR}}\tag{9}$$

**Urinary, not total.** $T$ describes the kidney, so clearance that left by the
gut must not be counted as filtrate that survived. Abraham measured the split
for four compounds (PFOA 83% urinary, PFNA 42%, PFDA 39%, PFDoDA 40%); for the
other five, elimination was urinary in full.

Geometric mean, because $T$ enters multiplicatively and the score is a *fold*
error. Scoring is **leave-one-out**, so the one parameter is never fitted on
the compound it predicts — without which equation (9) substituted into (8)
cancels to $t_{1/2} = \ln2\,V_d/CL$ and the model becomes arithmetic.

**$\hat{T} = 0.035$** — about 97% of what is filtered comes back.

| PFAS | measured | Model 2b | fold | own $T_i$ |
|---|---|---|---|---|
| PFBA | 4 d | 5 d | 1.1 | 0.037 |
| PFBS | 51 d | 27 d | 1.9 | 0.020 |
| PFHxS | 1635 d | 1372 d | 1.2 | 0.030 |
| PFHpA | 152 d | 235 d | 1.5 | 0.051 |
| PFOA | 2011 d | 305 d | 6.6 | 0.006 |
| PFOS | 1211 d | 1622 d | 1.3 | 0.045 |
| PFNA | 1304 d | 412 d | 3.2 | 0.006 |
| PFDA | 862 d | 2332 d | 2.7 | 0.037 |
| PFDoDA | 295 d | 40947 d | **139** | **1.22** |

## Model 3 — regression on $\log K_a$

Now abandon the mechanism entirely. Do not derive $f_u$, do not model the
kidney. Fit a straight line in log–log space:

$$\boxed{\;\log_{10}t_{1/2} = a + b\log_{10}K_a\;}\tag{6}$$

Two parameters, both by ordinary least squares, scored leave-one-out.

**Fit on all nine: $a = -6.75$, $b = +2.17$, $r^2 = 0.698$.**

| PFAS | $\log_{10}K_a$ | measured | Model 3 | fold |
|---|---|---|---|---|
| PFBA | 3.42 | 4 d | 10 d | 2.4 |
| PFBS | 4.14 | 51 d | 201 d | 4.0 |
| PFHxS | 4.29 | 1635 d | 291 d | 5.6 |
| PFHpA | 4.36 | 152 d | 605 d | 4.0 |
| PFOA | 4.32 | 2011 d | 345 d | **5.8** |
| PFOS | 4.41 | 1211 d | 582 d | 2.1 |
| PFNA | 4.53 | 1304 d | 1144 d | 1.1 |
| PFDA | 4.45 | 862 d | 775 d | 1.1 |
| PFDoDA | 4.54 | 295 d | 1663 d | 5.6 |

**It is the most consistent of the four.** Nothing worse than 5.8×, where
Model 2b misses PFDoDA by 139× and Model 1 misses PFOA by 2340×.

### The slope says it is not measuring binding

In the tight-binding limit $n[\mathrm{Alb}]K_a \gg 1$, so $f_u \approx
1/(n[\mathrm{Alb}]K_a)$ and (8) becomes

$$t_{1/2} \approx \frac{\ln 2\,V_d\,n[\mathrm{Alb}]}{\mathrm{GFR}\,T}\,K_a$$

If $V_d$, GFR and $T$ do not themselves track $K_a$, then
$t_{1/2}\propto K_a^{1}$, so

$$\log_{10}t_{1/2} = \text{const} + \underbrace{1}_{b}\cdot\log_{10}K_a
\;\Longrightarrow\; \boxed{\,b = +1\,}\tag{7}$$

The fit returns $b = +2.17$ — **more than double**. The arithmetic of why is
simple: $K_a$ spans **13-fold** across these nine compounds while measured
$t_{1/2}$ spans **481-fold**, and $\log(481)/\log(13) = 2.4$. **The slope is
set by the ratio of the two spans, not by binding chemistry.**

Note this is the *same* range compression that sank Model 2a, seen from the
other side: binding constants that are too tightly bunched either under-predict
the spread (2a) or force the slope to steepen (3).

What it actually tracks is chain length: $\rho(\log K_a, n_C) = +0.75$. The
dedicated QSAR in `ALBUMIN_TK_DERIVATIONS.pdf` ($n_C$, $n_C^2$, head group)
gets median 3.4× and worst 9.0× — the same information, stated honestly.

### The input is the least certain number here

The per-compound $K_a$ values are geometric means over 5 to 23 literature
values each, disagreeing by up to **54 000-fold** for PFBA and 24 000-fold for
PFOA. The regression treats each mean as a known $x$. It is not.

![](../figures/two_models_scatter.png)

*Each point is one compound; the diagonal is exact agreement. Model 1 (filled
orange) sits two to three decades low. Model 2a (open orange — same $f_u$
source, recentred) straddles the line but as a nearly flat band: it barely
varies. Model 2b (blue) tracks the line but throws PFDoDA two decades high.
Model 3 (aqua) hugs the line most tightly and is the only one with no outlier.*

## What this establishes

**One fitted number is worth about 250-fold — and it is the kidney, not the
chemistry.** Models 2a and 2b separate the claim: fitting $\hat T$ while
holding $f_u$ fixed buys 96-fold of it; swapping in a measured $f_u$ buys the
remaining 2.8-fold. $\hat T \approx 0.035$ means ~97% of the filtered load
returns, and nothing in the binding data could have told you that.

**Model 1 is not rescued by better $K_a$.** The gap is three orders of
magnitude; the entire disagreement in the albumin literature is less than one.

**Binding constants cannot replace a measured $f_u$.** Model 2a is the test,
and it fails — not on bias but on range. See above.

**Model 2b's failure is the informative part.** PFDoDA is the one compound
with $T > 1$ — the kidney *secretes* it — so a single shared $\hat{T}$ cannot
fit it. A real limit of a one-parameter model, not noise.

**Model 3 wins on the score and loses on the claim.** Best worst case, no
mechanism, a slope contradicting the mechanism it borrowed its $x$-axis from,
and an $x$-axis uncertain by four orders of magnitude. Quote it as an empirical
bound, not as evidence that albumin binding sets the half-life.

> **The one-line version for the meeting.** Binding alone is wrong by a
> thousand-fold. Fitting one kidney parameter fixes almost all of it. Binding
> constants still cannot replace a measured unbound fraction, because they
> compress a 2000-fold range into 10-fold. And the regression that fits best
> does so at a slope the mechanism forbids.

## The next rungs

1. **Split $T$ into its parts.** $T = (1-FR) + S/(\mathrm{GFR}\,f_u)$ — a
   reabsorbed fraction plus a secretion clearance. Two parameters, mechanistic,
   and the term that is missing for PFDoDA. A first fit gives $FR = 98.3\%$,
   $S = 0.10$ mL/d/kg, median 2.9× and worst **20.8×** — PFDoDA improves
   sevenfold without a special case.
2. **Let $FR$ vary with chain length** rather than being one constant.
3. **Carry the faecal route into the prediction**, not just the fit. All three
   faecal-dominant compounds are over-predicted.

`ALBUMIN_TK_DERIVATIONS.pdf` carries all sixteen equations and a ten-method
comparison when you want the rest.

---

### Sources

| quantity | source |
|---|---|
| $t_{1/2}$, $V_d$, clearance, urinary/faecal split | **Abraham K, Mertens H, Richter L, Mielke H, Schwerdtle T, Monien BH.** Kinetics of 15 PFAS after single oral application as a mixture — a pilot investigation in a male volunteer. *Environ Int* 2024;193:109047. doi:10.1016/j.envint.2024.109047 |
| unbound fraction $f_u$ | **Ryu S, Burchett W, Zhang S, Modaresi SMS, Agudelo Areiza J, Kaye E, Fischer FC, Slitt AL.** Species-specific unbound fraction differences in highly bound PFAS. *Toxics* 2024;12(4):253. doi:10.3390/toxics12040253 — Table 1, human plasma |
| albumin $K_a$ | curated table, 288 rows / 20 studies (`db/albumin_logK_Kd.xlsx`) |

Note there are **three** Ryu 2024 papers from the same group; the $f_u$ values
here are from the *Toxics* plasma paper, not the *Environ Sci Technol* tissue
paper (58:14641) or the *Chemosphere* transporter paper (361:142390).

### A note on the numbers

Model 2b uses Ryu's $f_u$ for all nine compounds, the simplest self-consistent
choice. The fuller treatment in `ALBUMIN_TK_DERIVATIONS.pdf` uses Smeltz where
available and Ryu otherwise, reporting 3.8× rather than 1.9× for the same
model. The difference is the $f_u$ source, not the method.

Model 3's $K_a$ is the per-compound geometric mean of human serum-albumin rows
in `Data/albumin_ka.csv`, quenching rows included.
