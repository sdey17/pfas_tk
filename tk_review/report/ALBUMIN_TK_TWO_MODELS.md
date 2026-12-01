# Where we are focusing: two models

**The two simplest, not the two best.** Model 1 fits nothing at all. Model 2
fits exactly one number. Every other model in this project adds parameters on
top of Model 2, so these are the rung to stand on before climbing.

| | Model 1 | Model 2 |
|---|---|---|
| fitted parameters | **0** | **1** |
| $f_u$ from | the binding constant $K_a$ | measured |
| tubular factor $T$ | assumed $=1$ | fitted, one value shared |
| median fold error | **500×** | **1.9×** |
| worst fold error | 2340× | 139× |

**Scope.** Straight-chain perfluoroalkyl carboxylic and sulfonic acids with 4
to 12 carbons — the nine with human toxicokinetic data. Fluorotelomers,
ethers, sulfonamides and Cl-PFESAs are excluded by name, because they bind by
different chemistry.

**Notebook:** `notebooks/00_TWO_MODELS.ipynb`, 11 cells, reads three files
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

![Model 1 against Model 2](../figures/two_models_scatter.png)

## What this establishes

**One fitted number is worth about 250-fold** — and it is the kidney, not the
chemistry. Nothing in the binding data could have told you that 97% of the
filtered load returns.

**Model 1 is not rescued by better $K_a$.** The gap is three orders of
magnitude; the entire disagreement in the albumin literature is less than one.

**Model 2's failure is the informative part.** PFDoDA is the one compound with
$T > 1$ — the kidney *secretes* it — so a single shared $\hat{T}$ cannot fit
it. That is a real limit of a one-parameter model, not noise.

## The next rungs

1. **Let $T$ vary with chain length** rather than being one constant. Two
   parameters; fixes the trend, still fails PFDoDA.
2. **Take $f_u$ from $K_a$ again, now that $T$ is fitted.** This is the real
   test of whether binding can replace a measurement — and it nearly can.
3. **Drop the mechanism** and regress $\log t_{1/2}$ on $\log K_a$ or on chain
   length. More accurate on these nine, and it explains nothing.

`ALBUMIN_TK_DERIVATIONS.pdf` carries all sixteen equations and a ten-method
comparison when you want the rest.

---

### A note on the numbers

Model 2 here uses Ryu's $f_u$ for all nine compounds, which is the simplest
self-consistent choice. The fuller treatment in `ALBUMIN_TK_DERIVATIONS.pdf`
uses Smeltz where available and Ryu otherwise, and reports 3.8× rather than
1.9× for the same model. The difference is the $f_u$ source, not the method;
this document says so rather than quietly presenting the better number.
