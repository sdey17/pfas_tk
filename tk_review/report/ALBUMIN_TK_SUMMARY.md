# Can albumin binding carry a toxicokinetic model?

**Scope.** Straight-chain perfluoroalkyl carboxylic (PFCA) and sulfonic
(PFSA) acids with 4 to 12 carbons — the well-studied PFAS, and the set the
human toxicokinetic data covers. Fluorotelomers, ethers (HFPO-DA, ADONA),
sulfonamides and Cl-PFESAs are excluded by name, because they bind by
different chemistry.


**A short summary of three attempts and what each established**

Souvik Dey · Office of Environmental Health Hazard Assessment, California
Environmental Protection Agency, Sacramento, CA

---

## The question

Plasma protein binding is the standard explanation for why perfluoroalkyl
acids are eliminated so slowly, and albumin is the protein almost always
named. If that explanation carries the kinetics, then an albumin binding
constant should be enough to predict a half-life. We tested that directly,
in three increasingly permissive forms, on the nine human compounds with a
measured volume of distribution and total clearance.

The governing identity throughout is

> t½ = ln2 · V_d / (f_u · GFR · T)

where f_u is the unbound fraction in plasma and T is the tubular factor, the
share of the filtered load surviving the renal tubule. Albumin binding enters
only through f_u, by the single-site relation f_u = 1/(1 + n[Alb]K_a) with
[Alb] = 0.6 mM.

---

## Attempt 1 — binding alone, nothing fitted

Take K_a, convert to f_u, assume T = 1, predict. No parameters.

**It fails, and the arithmetic says why before the model is run.** A binding
constant has units of M⁻¹ and a half-life has units of time; with no volume
and no clearance scale supplied, the relation can be *calibrated* but not
*derived*. Supplying V_d and GFR fixes the units but not the problem:

| quantity | median | range |
|---|---|---|
| f_u from K_a vs measured f_u | **10.6-fold** error | 0.2 to 1395 |

The binding-derived unbound fraction disagrees with the measured one by a
median factor of ten and, at the extreme, by three orders of magnitude. The
half-life predictions are correspondingly short, because T = 1 credits the
kidney with clearing everything it filters.

**What this establishes:** binding data alone cannot supply a human unbound
fraction to better than about tenfold, so it cannot supply a half-life.

---

## Attempt 2 — a fitted regression on the binding constant

Abandon the mechanism and calibrate: fit log t½ = a + b·log K_a within a
species, on one binding source, scored leave-one-out so each compound is
predicted from a fit that excluded it.

| species | binding source | n | LOO median | LOO worst | fitted slope |
|---|---|---|---|---|---|
| human | Gao (dialysis) | 9 | **2.4-fold** | 9.7 | +2.56 |
| human | Chen (dialysis) | 9 | 3.4 | 87.1 | +0.65 |
| human | Li (fluorescence) | 9 | 5.7 | 173.6 | +0.49 |
| rat | Fan (calorimetry) | 8 | 13.8 | 95.3 | **+1.45** |
| rat | Fan (ultrafiltration) | 8 | 14.7 | 39.2 | **−1.30** |

This buys accuracy and costs the mechanism. The calibration absorbs V_d, GFR
and T together, so the systematic shortfall of Attempt 1 disappears by
construction — but a and b have no physiological reading, they differ between
species, and because they are estimated *from* half-lives the model cannot be
carried to a species whose half-lives are the unknown, which is the usual
reason for wanting it.

**The slope is a diagnostic, and it fails.** If V_d, GFR and T do not track
binding, then t½ ∝ 1/f_u ∝ K_a and the slope must be **+1**. The human arms
give +0.49, +0.65 and +2.56 — a fivefold span on the same nine compounds,
differing only in which laboratory supplied K_a. Worse, the two rat arms come
from **the same paper by two methods** and differ in *sign*: −1.30 by
ultrafiltration against +1.45 by calorimetry. A relationship whose direction
depends on the assay cannot be reporting a property of the binding.

**Two coverage facts belong with the table.** No usable mouse albumin binding
constant exists in this compilation, so the mouse arm cannot be built under
this constraint. One mouse albumin row is present — Fischer et al. (2025) —
but it is a PBTK parameterisation carrying no numeric K_a or K_d and naming
its chemicals in prose ("9 PFAA with 4–10 perfluorinated carbons") rather than
per compound, so it cannot enter a per-compound regression. And Fan's two methods disagree by up to 63-fold on a single
compound within that one paper (PFBS: 2.78 µM by ultrafiltration against
176.30 µM by calorimetry).

**What this establishes:** a fitted binding–half-life relationship is as much
a property of the assay as of the chemistry, and is not transferable between
species.

---

## Attempt 3 — binding-derived f_u inside the mechanistic model

Keep the mechanism, keep V_d and GFR, fit *one* parameter — a constant
tubular factor — and let albumin binding supply f_u in place of a measured
value. This is the only form in which binding data earned their place.

Scored on the four long-chain compounds (PFOA, PFOS, PFNA, PFDA) whose
tubular factor is determined, leave-one-out:

| model | f_u from | k | median | worst |
|---|---|---|---|---|
| M1d | **albumin K_a** | 1 | **2.1-fold** | 3.6 |
| M1b | measured (Smeltz 2023) | 1 | 2.2-fold | 2.4 |
| M1a | measured, T = 1 | 0 | 62.4 | 133 |

**Binding-derived and measured unbound fractions perform the same here**, at
this sample size. That is the one positive result in this line of work:
albumin binding is a usable stand-in for a measured f_u *once a tubular
factor is fitted*. It is not an improvement on a measured f_u, and it does
nothing about T — the step from 62.4-fold to about 2-fold is bought entirely
by the fitted tubular constant, not by the binding.

**The number of binding sites is not identifiable.** Varying n over 1, 2 and
3 moves the median by 2.3%. Under tight binding f_u ≈ 1/(n[Alb]K_a) is
proportional to 1/n while the fitted T is proportional to n, so n cancels in
the product f_u·T. It survives only through the weakest binder, PFBA, which
moves 1.29-fold; no other compound moves more than 4.9%. These data therefore
cannot be used to infer stoichiometry.

---

## Three further tests of the link, and a methodological note

Attempts 1–3 ask whether binding predicts a half-life. Three remaining
questions ask whether the *link itself* is properly specified. All three were
run; two return negative results and one is confined to a single compound.

### A note that changed a verdict

None of the fold errors below can be read without a **null model** — what you
get by predicting a constant. I nearly reported Test 1 as a modest success at
2.6-fold before computing that predicting the mean V_d gives 1.2-fold. The
benchmark reversed the conclusion. It is stated here because the same trap
applies to every fold error in this document: a 3-fold error is impressive on
a quantity spanning 886-fold and worthless on one spanning 2.9-fold.

### Test 1 — V_d is coupled to binding, and is not predictable from it

The model treats V_d as an independent input, but classical pharmacokinetics
makes it a function of the same binding:

> V_d = V_plasma + Σ V_t · (f_u,plasma / f_u,tissue)

so binding enters the half-life twice and is modelled once. Ryu measured
unbound fractions in human liver, kidney, brain, heart and lung for these
compounds, so this is testable with data in hand.

| model | median | worst |
|---|---|---|
| five measured tissues | 2.6-fold | 3.1 |
| extended to whole body | 2.1-fold | 7.2 |
| **null — predict the mean V_d** | **1.2-fold** | **2.3** |

**It does not beat the null, so it has no value as a predictor here.** Two
structural reasons: the five tissues are about 60 of roughly 1000 mL/kg of
body volume, leaving muscle, adipose, skin, bone and gut unmeasured; and V_d
spans only 2.9-fold across the nine compounds, so there is almost nothing to
predict.

What survives is the direction. The correlation between
log(f_u,plasma/f_u,tissue) and log V_d is **+0.546** — the sign the relation
requires. So the coupling is demonstrable but not quantitative, and V_d must
stay a measured input.

### Test 2 — albumin is not the only plasma binder above C11

Fischer measured gamma-globulin on the same partition basis for eight of the
nine compounds. The comparison has to stay **within one study**. On the logD
basis three studies report albumin (Fischer 28 compounds, Muensterman 82,
Bischel 1) but only Fischer reports globulin. Averaging albumin across studies
while globulin comes from one of them is the same method confound this project
corrected for in the L-FABP comparison, and here it manufactures a crossover
the paired data do not contain. Muensterman's albumin sits about 0.75 log
units below Fischer's on exactly the long-chain compounds at issue, so pooling
drags the albumin term down while the globulin term stays put.

The sign flips on that alone. Writing (globulin − albumin) in log units:

| | within Fischer | albumin pooled across studies |
|---|---|---|
| PFDoDA | −0.24 | **+0.13** |
| PFUnDA | −0.54 | −0.20 |
| PFDS | −0.09 | **+0.29** |

Within Fischer's paired design globulin binds 2–3 log units more weakly than
albumin below C10, and the gap narrows with chain length but never closes for
any compound studied here. Across all 27 compounds Fischer measured both
proteins for, globulin exceeds albumin in two — FDSA (+0.31) and PFTeDA
(+0.13) — neither of them ours. So the correct statement is not that globulin
takes over above C11, but that it stops being negligible there.

Adding it as a second capacity term, in partition form so the unidentifiable
stoichiometry never appears, and with albumin at the **38.3 g/L measured in
Abraham's own subject**:

> f_u = 1 / (1 + 10^logD_alb · C_alb + 10^logD_glob · C_glob)

| model | median | worst |
|---|---|---|
| albumin only | 3.1-fold | 7.2 |
| albumin + gamma-globulin | 3.0-fold | 7.3 |
| null — predict the geometric mean f_u | 2.9-fold | 11.1 |

**Exactly one compound moves by more than 5%: PFDoDA**, where globulin is 15%
of the binding capacity and the error falls from 2.2- to 1.9-fold. Every other
compound moves under 3%, and two of them (PFDA, PFOS) move the wrong way. The
median shifts 3.1 → 3.0-fold, which is not a result. Robust to the assumed
globulin concentration across 6–37.7 g/L. So this is a chain-length-specific
correction, not a general improvement.

Note where the albumin-only model does beat the null: on the worst case,
7.2-fold against 11.1, while losing on the median. Across these eight
compounds measured f_u spans 44-fold against V_d's 2.9-fold, so there is more
for a binding model to explain on this quantity than on the other — but 44-fold
is a far easier target than the 886-fold of the full nine-compound set, and
the model does not clear it.

**L-FABP belongs in neither term.** It is intracellular, so it has no place in
a plasma unbound fraction; and it cannot be added to Test 1's tissue term
either, because Ryu's tissue values are measured on whole homogenate and
therefore already contain whatever it contributes. The staged plan — albumin,
then add L-FABP and globulin — resolves to: globulin is a real second term
that happens to matter for one compound, and L-FABP is already inside the
tissue term.

### Test 3 — the constants were measured far from the relevant regime

| | ligand : albumin |
|---|---|
| published measurements, median | 2 : 1 |
| published measurements, range | 5 × 10⁻⁴ to 150 : 1 |
| environmental, 10 ng/mL PFOA | 4 × 10⁻⁸ : 1 |

Fitted **within compound**, so that a loading effect cannot be a chain-length
effect in disguise. Sixteen compounds carry three or more distinct loadings:
**15 of 16 give a negative slope**, median **−0.473** log units per decade,
spanning −0.85 to +0.07 across six decades of measured loading. Only PFPeA is
flat. That consistency is the only thing recommending the extrapolation.

Carried the 7.7 decades to environmental loading, that raises K by
**4393-fold**, which would lower every unbound fraction and lengthen every
predicted half-life by the same factor: PFOA's prediction would move from
about 2-fold to thousands-fold too long. **So the extrapolation is
self-defeating, and that is the finding.**

Part of it is explicable. Equation (14) — $K_{app} = K_{true}(1-\theta)$,
exact, with $\theta$ the fractional site occupancy — says a published constant
is the true one scaled by the fraction of sites still free. Evaluated per
study, that accounts for **1.32 of the 3.64 log units, about 36%**. The
remaining 211-fold cannot come from single-site Langmuir binding at all.

Crucially, **loading is a property of the study, not of the literature**:
Fischer 2024 measures at 0.004 ligands per albumin and Han 2003 at 60, so the
free-site assumption behind equation (1) is exact in the first and violated
650-fold in the second. The studies nearest the environmental regime need no
correction. No correction is applied here, and the gap stands as a limitation
on every binding constant used.

---

## Bottom line

1. **Albumin binding cannot set the scale.** Alone it predicts no half-life;
   with V_d and GFR supplied it still misses the measured unbound fraction by
   a median tenfold.
2. **A fitted binding–half-life relation is assay-dependent to the point of
   sign reversal** within a single paper, and cannot cross species.
3. **Binding-derived f_u does work inside the mechanistic model** — matching a
   measured f_u on the long chains with one fitted parameter — but the
   parameter doing the work is the tubular factor, not the binding.
4. **Stoichiometry is unrecoverable** once T is fitted, by algebra rather than
   by noise.
5. **V_d is coupled to binding in direction but not in magnitude.** The
   coupling is demonstrable (r = +0.546) and the prediction loses to a
   constant. V_d stays a measured input.
6. **Globulin matters above C11 and nowhere else**, changing one compound of
   nine. L-FABP cannot be added to either term without double-counting.
7. **The loading gap cannot be closed** with
   existing measurements. It is a limitation on every constant used, not a
   correction available to us.

This is consistent with the main finding of the larger analysis: binding is
arithmetically incapable of carrying the interspecies difference in the rat,
and the tubular term is where the difference lives. The modelling reaches the
same place from the forward direction.

---

## Caveats that bound everything above

- **Every human half-life and volume of distribution is from one volunteer**
  (Abraham et al. 2024). No fold error above is an estimate of population
  accuracy.
- **Four compounds per stratum** in Attempt 3, so at most two residual
  degrees of freedom per fitted model. The comparison is real; its size is
  not estimable at that n.
- Attempt 3's tubular factors are **renal-only upper bounds**, corrected for
  a measured faecal route; urinary clearance was below detection for every
  long-chain compound, so they are not measurements.
- f_u is Smeltz 2023 except PFDoDA, which Smeltz does not report and which
  takes Ryu's value.
- **Nine compounds throughout**, and in Test 1 only five tissues of a body.
  Several comparisons here turn on one or two compounds, and are reported as
  such rather than as trends.
- The gamma-globulin concentration is **assumed at 12 g/L**. Abraham's subject
  had 37.7 g/L of total globulins but the gamma fraction was not reported. The
  conclusion is unchanged across 6–37.7 g/L, which is the whole plausible
  range, so this assumption does not carry the result.

---

## Scripts

| script | what it does |
|---|---|
| `scripts/stage25_binding_only_tk.py` | Attempt 1: binding-only mechanistic, two-link decomposition |
| `scripts/stage26_albumin_only_model.py` | Attempt 2: fitted log t½ ~ log K_a, slope diagnostic |
| `scripts/stage30_rerun_corrected.py` | Attempt 3: M1d within the stratified model comparison |
| `scripts/stage29_pfdoda_and_fu_consensus.py` | the f_u consensus and faecal correction both rely on |
| `scripts/stage31_binding_gaps.py` | Tests 1–3: V_d from tissue binding, gamma-globulin, the loading regime |

Each writes only into `db/` and is idempotent. Run as
`python3 -I scripts/<name>.py` from `tk_review/`. See
`report/SCRIPTS_README.md` for run order and for the two claims in Stage 28
that later stages withdrew.
