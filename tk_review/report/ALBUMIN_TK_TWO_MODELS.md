# Where we are focusing: three models

**The three simplest, not the three best.** Model 1 fits nothing at all.
Model 2 fits exactly one number. Model 3 fits two, and throws the mechanism
away to get them. Every other model in this project is one of these three with
parameters added, so this is the rung to stand on before climbing.

| | Model 1 | Model 2 | Model 3 |
|---|---|---|---|
| fitted parameters | **0** | **1** | **2** |
| what it needs | $K_a$, $V_d$ | measured $f_u$, $V_d$, $CL$ | $K_a$ only |
| $f_u$ from | the binding constant $K_a$ | measured | *not used* |
| tubular factor $T$ | assumed $=1$ | fitted, one value shared | *not used* |
| median fold error | **500×** | **1.9×** | **4.0×** |
| worst fold error | 2340× | 139× | **5.8×** |
| mechanistic? | yes | yes | **no** |

Model 3 is the most *consistent* of the three and the least *explanatory*.
That trade is the point of this document.

**Scope.** Straight-chain perfluoroalkyl carboxylic and sulfonic acids with 4
to 12 carbons — the nine with human toxicokinetic data. Fluorotelomers,
ethers, sulfonamides and Cl-PFESAs are excluded by name, because they bind by
different chemistry.

**Notebook:** `notebooks/00_TWO_MODELS.ipynb`, 14 cells, reads three files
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

## Model 2 — one fitted number

Keep (2) and (3). Use the measured $f_u$, and fit one $\hat{T}$ shared by all
nine:

$$\boxed{\;t_{1/2} = \frac{\ln 2 \cdot V_d}{f_u \cdot \mathrm{GFR} \cdot \hat{T}}\;}\tag{8}$$

$\hat{T}$ is the geometric mean of the per-compound tubular factors, each from
that compound's own clearance with the faecal share removed first:

$$T_i = \frac{CL_i\,(1-\varphi_i)}{f_{u,i}\cdot \mathrm{GFR}}\tag{9}$$

Geometric, because $T$ enters multiplicatively and the score is a *fold* error.
Scoring is **leave-one-out**, so the one parameter is never fitted on the
compound it predicts.

**$\hat{T} = 0.035$** — about 97% of what is filtered comes back.

| PFAS | measured | Model 2 | fold |
|---|---|---|---|
| PFBA | 4 d | 5 d | 1.1 |
| PFBS | 51 d | 27 d | 1.9 |
| PFHxS | 1635 d | 1372 d | 1.2 |
| PFHpA | 152 d | 235 d | 1.5 |
| PFOA | 2011 d | 305 d | 6.6 |
| PFOS | 1211 d | 1622 d | 1.3 |
| PFNA | 1304 d | 412 d | 3.2 |
| PFDA | 862 d | 2332 d | 2.7 |
| PFDoDA | 295 d | 40947 d | **139** |

## Model 3 — regression on $\log K_a$

Now abandon the mechanism entirely. Do not derive $f_u$, do not model the
kidney. Just ask the data whether the binding constant predicts the half-life,
and fit a straight line in log–log space:

$$\boxed{\;\log_{10}t_{1/2} = a + b\log_{10}K_a\;}\tag{6}$$

Two parameters, $a$ and $b$, both fitted by ordinary least squares. Scoring is
**leave-one-out** again, so each compound is predicted by a line fitted to the
other eight.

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

**It is the most consistent of the three.** Nothing is worse than 5.8×, where
Model 2 misses PFDoDA by 139× and Model 1 misses PFOA by 2340×. If the only
question were "how wrong might I be on a compound I have not measured", this is
the model to quote.

### The slope says it is not measuring binding

The mechanism makes a sharp prediction about $b$. In the tight-binding limit
$n[\mathrm{Alb}]K_a \gg 1$, so $f_u \approx 1/(n[\mathrm{Alb}]K_a)$ and (8)
becomes

$$t_{1/2} \approx \frac{\ln 2\,V_d\,n[\mathrm{Alb}]}{\mathrm{GFR}\,T}\,K_a$$

If $V_d$, GFR and $T$ do not themselves track $K_a$, then
$t_{1/2}\propto K_a^{1}$, so

$$\log_{10}t_{1/2} = \text{const} + \underbrace{1}_{b}\cdot\log_{10}K_a
\;\Longrightarrow\; \boxed{\,b = +1\,}\tag{7}$$

The fit returns $b = +2.17$ — **more than double**. That is not a small
miscalibration; it is the model telling you it is doing something other than
what (7) describes.

The arithmetic of why is simple. Across these nine compounds:

| quantity | span |
|---|---|
| $K_a$ (human, geometric mean per compound) | **13-fold** |
| measured $t_{1/2}$ | **481-fold** |

A predictor that moves 13-fold cannot cover 481-fold at unit slope. It needs
$\log(481)/\log(13) = 2.4$ — and the fit duly returns 2.17. **The slope is set
by the ratio of the two spans, not by binding chemistry.**

What it is actually tracking is chain length: $\rho(\log K_a, n_C) = +0.75$
over this set. Model 3 is a chain-length QSAR wearing a binding constant's
label. The dedicated QSAR in `ALBUMIN_TK_DERIVATIONS.pdf` ($n_C$, $n_C^2$ and
head group, three parameters) gets median 3.4× and worst 9.0× — the same
information, stated honestly.

### The second caveat: the input is the least certain number here

The per-compound $K_a$ values above are geometric means over 5 to 23 literature
values each, and those values disagree by up to **54 000-fold** for PFBA and
24 000-fold for PFOA. The regression treats each mean as a known $x$. It is
not. A different defensible averaging rule moves $x$ by more than the whole
13-fold span the fit is leaning on.

![](../figures/two_models_scatter.png)

*Each point is one compound. The diagonal is exact agreement. Model 1 (orange)
sits two to three decades low and roughly flat — it carries almost no
compound-to-compound signal. Model 2 (blue) straddles the line but throws
PFDoDA two decades high. Model 3 (aqua) hugs the line most tightly and is the
only one with no outlier.*

## What this establishes

**One fitted number is worth about 250-fold** — and it is the kidney, not the
chemistry. Nothing in the binding data could have told you that 97% of the
filtered load returns.

**Model 1 is not rescued by better $K_a$.** The gap is three orders of
magnitude; the entire disagreement in the albumin literature is less than one.

**Model 2's failure is the informative part.** PFDoDA is the one compound with
$T > 1$ — the kidney *secretes* it — so a single shared $\hat{T}$ cannot fit
it. That is a real limit of a one-parameter model, not noise.

**Model 3 wins on the score and loses on the claim.** Best worst-case of the
three, no mechanism, a slope that contradicts the mechanism it borrowed its
$x$-axis from, and an $x$-axis uncertain by four orders of magnitude. Quote it
as an empirical bound; do not quote it as evidence that albumin binding sets
the half-life.

> **The one-line version for the meeting.** Binding alone is wrong by a
> thousand-fold. One fitted kidney parameter fixes it. Regressing on the
> binding constant fits even better — but at a slope of 2.17 where the
> mechanism demands 1, which means it is reading chain length, not binding.

## The next rungs

1. **Let $T$ vary with chain length** rather than being one constant. Two
   parameters; fixes the trend, still fails PFDoDA.
2. **Take $f_u$ from $K_a$ again, now that $T$ is fitted.** This is the real
   test of whether binding can replace a measurement — and it nearly can.
3. **Give PFDoDA its own $T$,** or model secretion explicitly. One compound
   drives Model 2's entire worst-case.

`ALBUMIN_TK_DERIVATIONS.pdf` carries all sixteen equations and a ten-method
comparison when you want the rest.

---

### A note on the numbers

Model 2 here uses Ryu's $f_u$ for all nine compounds, which is the simplest
self-consistent choice. The fuller treatment in `ALBUMIN_TK_DERIVATIONS.pdf`
uses Smeltz where available and Ryu otherwise, and reports 3.8× rather than
1.9× for the same model. The difference is the $f_u$ source, not the method;
this document says so rather than quietly presenting the better number.

Model 3's $K_a$ is the per-compound geometric mean of the human serum-albumin
rows in `Data/albumin_ka.csv`, quenching rows included. It is reported to two
decimals above because that is what the fit consumes, not because it is known
to two decimals — see the caveat above.
