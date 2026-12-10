# Supplementary Material

**One measured albumin binding constant predicts human PFAS elimination half-life better than any structural descriptor**

Souvik Dey — Office of Environmental Health Hazard Assessment, California EPA

*Every table here is generated directly from the executable notebook released with this paper (`scripts/build_si_tables.py`). No value is transcribed by hand.*


---


## Table S1. The 9 fitted compounds: every input and its source

$f_u^{\mathrm{bind}}$ is derived from the albumin partition coefficient by $f_u = 1/(1 + n[\mathrm{Alb}]/K_D)$ with $n = 1$, equivalently $f_u = 1/(1+K[\mathrm{Alb}])$ with $K$ in L kg$^{-1}$ and $[\mathrm{Alb}] = 0.0383$ kg L$^{-1}$ (equivalently $1/(1+[\mathrm{Alb}]/K_D)$ with both in µM, $\log K_D[\mu M] = 4.1774 - \log K$). $f_u^{\mathrm{meas}}$ is the directly measured plasma unbound fraction (Argoul et al. 2025), used only in model M2; it is reported for 8 of the 9 -- Argoul excludes PFBA for chromatographic contamination. $T_i$ is the compound-specific tubular term of equation (5); the fold error is leave-one-out under M1.

| PFAS | nC | class | $t_{1/2}$ (d) | half-life source | $V_d$ (mL/kg) | $V_d$ basis | log $K$ | $f_u^{\mathrm{bind}}$ | $f_u^{\mathrm{meas}}$ | $CL$ (mL/kg·d) | $s_i$ | $T_i$ | M1 fold |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| PFBA | 4 | PFCA | 3.0 | Chang 2008 PFBA workers | 170 | PFCA class default (C8-calibrated). Abraham 2024's measured human value of 132 (n=1) was adopted and then reverted: it is compound-specific but one subject, and its series sits ~2.3x below Chiu's with a non-constant offset, so mixing the two steps between scales. See 'The volume of distribution' for the priced comparison | 2.52 | 0.073087 | — | 39.2783 | 1.00 | 0.2692 | 1.77× |
| PFBS | 4 | PFSA | 43.8 | Xu 2020 Arvidsjaur airport | 250 | primate surrogate (cynomolgus macaque, Olsen 2009). Abraham 2024's 137 (n=1) was adopted and then reverted, as for PFBA | 3.26 | 0.014145 | 0.017000 | 3.9563 | 1.00 | 0.1401 | 1.18× |
| PFPeS | 5 | PFCA | 230.1 | Xu 2020 Arvidsjaur airport | 230 | PFSA class default | 3.98 | 0.002727 | 0.002600 | 0.6928 | 1.00 | 0.1273 | 1.31× |
| PFHxS | 6 | PFSA | 1968.7 | Batzella 2024 Veneto | 290 | fitted, human population | 4.77 | 0.000443 | 0.000693 | 0.1021 | 1.00 | 0.1154 | 1.47× |
| PFHpA | 7 | PFCA | 62.1 | Xu 2020 Arvidsjaur airport | 170 | calibrated for PFOA, applied to PFHpA by convention. Abraham 2024's 128 (n=1) was adopted and then reverted, as for PFBA | 4.10 | 0.002070 | 0.002900 | 1.8975 | 1.00 | 0.4592 | 3.23× |
| PFHpS | 7 | PFSA | 1661.9 **(weak)** | Li 2022 Ronneby | 230 | PFSA class default | 5.49 | 0.000084 | 0.000200 | 0.0959 | 1.00 | 0.5687 | 4.10× |
| PFOA | 8 | PFCA | 986.2 | Li 2017e / Li 2018c | 430 | fitted, human population | 4.48 | 0.000864 | 0.001487 | 0.3022 | 0.83 | 0.1460 | 1.07× |
| PFOS | 8 | PFSA | 1241.8 | Li 2018c | 320 | fitted, human population | 4.62 | 0.000626 | 0.001386 | 0.1786 | 1.00 | 0.1429 | 1.15× |
| PFNA | 9 | PFCA | 1285.7 | Yu 2021 New Jersey | 190 | fitted, human population | 4.49 | 0.000844 | 0.001729 | 0.1024 | 0.42 | 0.0256 | 3.36× |

$\hat T$ = 0.1621 (95% CI 0.090–0.293). $\sigma$ = 0.3336. Median leave-one-out fold error 1.47×, worst 4.10×; 95% prediction interval ×/÷ 6.5.


## Table S2. Unbound fractions for compounds with binding data but no applicable class volume

Fluorotelomer sulfonates and carboxylates, sulfonamides and ether acids are neither PFCA nor PFSA, so no class $V_d$ applies and no half-life can be predicted. The unbound fraction is the quantity this analysis can supply for them, and it is the input a PBPK model would need. Derived from Fischer et al. (2024) at $[\mathrm{Alb}] = 0.0383$ kg/L.

| compound | log $K$ | $f_u$ | | compound | log $K$ | $f_u$ |
|---|---|---|---|---|---|---|
| 10:2 FTSA | 4.68 | 0.000545 |  | N-EtFOSAA | 4.23 | 0.001535 |
| FDSA | 4.64 | 0.000598 |  | ADONA | 3.98 | 0.002727 |
| 8:2 FTSA | 4.39 | 0.001063 |  | 7:3 FTCA | 3.59 | 0.006666 |
| PFOSA | 4.34 | 0.001192 |  | 5:3 FTCA | 3.48 | 0.008572 |
| FOSAA | 4.31 | 0.001277 |  | 6:2 FTSA | 3.35 | 0.011528 |
| N-MeFOSAA | 4.27 | 0.001400 |  | | | |

11 compounds. Fischer et al. (2024) covers 28 PFAS in all: eight are fitted (Table S1), ten are predicted (Table 4 of the main text), and these 11 have binding data only.


## Table S3. Every model scored, leave-one-out

The full version of Figure 1. Ordered by number of fitted parameters, then by median. *Requires* states what must be in hand to apply the model to a new compound — the column that matters in practice.

| model | fitted | median | worst | requires |
|---|---|---|---|---|
| NULL | 0 | 5.6× | 162.7× | nothing |
| M0 | 0 | 7.0× | 16.5× | log $K$, $V_d$ |
| **M1** | 1 | **1.5×** | 4.1× | log $K$, $V_d$ |
| M2 | 1 | 1.5× | 4.2× | measured $f_u$, $V_d$ |
| M3 | 2 | 1.8× | 3.6× | log $K$, $V_d$ |
| QK1 | 2 | 2.0× | 8.1× | log $K$ |
| QS1 | 2 | 3.9× | 34.9× | structure |
| QK2 | 3 | 2.3× | 9.6× | log $K$ |
| QK3 | 3 | 2.4× | 9.3× | log $K$ |
| QS3 | 3 | 3.3× | 47.7× | structure |
| QS2 | 3 | 4.5× | 17.5× | structure |
| QK4 | 4 | 2.9× | 9.1× | log $K$ |
| QS4 | 4 | 4.3× | 20.2× | structure |


## Table S4. Graft audit of every half-life source

A donor source may contribute values to the target series only if its offset from that series is **constant** across the compounds both cover, because a constant offset is a calibration difference that rescaling removes exactly, whereas a varying offset is a disagreement about the compounds themselves. *Spread* is max − min of the per-compound $\log_{10}$ offset; the threshold is 0.25 log (a factor of 1.8). Studies covering fewer than two of the fitted omitted.

| source | n | median offset | spread | verdict |
|---|---|---|---|---|
| Delaere 2025 SAMFS voluntary treatment programme | 2 | -0.05 | 0.01 | **passes** |
| Olsen 2007 retired 3M workers (exposure audit) | 3 | +0.20 | 0.05 | **passes** |
| Rosato 2024 meta-analysis (narrative pooled values) | 3 | +0.00 | 0.15 | **passes** |
| Nilsson 2022a Australian firefighters (background audit) | 4 | +0.16 | 0.21 | **passes** |
| Xu 2020 Arvidsjaur airport | 4 | -0.37 | 0.29 | fails — not a common scale |
| Lyu 2026 Tokyo Tama | 3 | +0.02 | 0.39 | fails — not a common scale |
| Batzella 2024 Veneto | 2 | +0.13 | 0.42 | fails — not a common scale |
| Abraham 2024 controlled oral dose (n=1) | 7 | +0.06 | 0.47 | fails — not a common scale |
| Zhang 2013 (primary-source correction) | 4 | +0.44 | 0.79 | fails — not a common scale |

**Per-compound offsets** ($\log_{10}$ donor ÷ adopted):

| source | PFBA | PFBS | PFPeS | PFHxS | PFHpA | PFHpS | PFOA | PFOS | PFNA |
|---|---|---|---|---|---|---|---|---|---|
| Delaere 2025 SAMFS voluntary treatment programme | — | — | — | -0.05 | — | — | — | -0.06 | — |
| Olsen 2007 retired 3M workers (exposure audit) | — | — | — | +0.20 | — | — | +0.15 | +0.20 | — |
| Rosato 2024 meta-analysis (narrative pooled values) | — | — | — | -0.01 | — | — | +0.00 | +0.14 | — |
| Nilsson 2022a Australian firefighters (background audit) | — | — | — | +0.10 | — | +0.21 | +0.07 | +0.28 | — |
| Xu 2020 Arvidsjaur airport | — | — | — | -0.28 | — | -0.51 | -0.22 | -0.46 | — |
| Lyu 2026 Tokyo Tama | — | — | — | +0.02 | — | — | +0.41 | +0.02 | — |
| Batzella 2024 Veneto | — | — | — | — | — | — | -0.08 | +0.34 | — |
| Abraham 2024 controlled oral dose (n=1) | +0.14 | +0.06 | — | -0.08 | +0.39 | — | +0.31 | -0.01 | +0.01 |
| Zhang 2013 (primary-source correction) | — | — | — | +0.39 | +0.73 | — | -0.06 | +0.48 | — |

**Two of our own target sources fail this test.** Xu 2020 (the source of the PFBS and PFHpA targets) has a spread of 0.50; its PFBS and PFHpA survive on the resolvability argument — a 152-day follow-up resolves those two half-lives and not the others — which defends two values, not the series. Batzella 2024 (PFHxS) has a spread of 0.42 on two compounds; its PFOS is 7.45 y against the 3.4 y adopted here. Neither source is rescaled; both are used only as the targets they are, and both are flagged.

**What passes sets a floor on achievable accuracy.** The sources that pass still disagree among themselves by 0.15–0.2 log (1.4–1.6×). No model fitted to a target set assembled from mutually uncalibrated sources can claim better than that.


## Table S5. Every input that is not a binding constant

| quantity | value | source | why this one |
|---|---|---|---|
| GFR | 1997 mL/kg·d | Abraham 2024 volunteer | his own creatinine clearance, 113.7 mL/min at 82 kg, measured twice |
| plasma albumin | 0.0383 kg/L | physiological, 38.3 g/L | the concentration at which $f_u = 1/(1 + n[\mathrm{Alb}]/K_D)$ is evaluated |
| albumin MW | 66,463 g/mol | human serum albumin | only used for the $K \leftrightarrow K_D$ bridge |
| binding sites $n$ | 1 | assumed | cancels from the model: $f_u \propto 1/n$ and $T \propto n$ |
| $V_d$, 4 compounds | 190–430 mL/kg | Chiu 2022 | Bayesian hierarchical fit over 13 human serum-decay studies |
| $V_d$, PFCA default | 170 mL/kg | Thompson 2010 | calibrated for PFOA; the only class value available |
| $V_d$, PFSA default | 230 mL/kg | Thompson 2010 / Zhang 2013 | sulfonate counterpart of the 170 |
| $V_d$, PFBS | 250 mL/kg | EPA 2021 (macaque) | no human value exists; EPA adopted the monkey explicitly |
| $t_{1/2}$, 8 compounds | 3–1969 d | 6 studies, PHG criteria | observed serum decay, not derived; see Table S4 |
| urinary share | 0.83 PFOA, 0.42 PFNA | Abraham 2024, n=1 | the only per-compound route split measured in humans |
| bile : serum | 0.21–0.25 PFOA, 0.60 PFOS | Harada 2007, Fujii 2015 | the only human bile measurements; the ratios agree, the clearances do not |
| bile flux | 5 mL/kg·d | Davies and Morris 1993 | physiological constant, used by OEHHA in the same formula |
| biliary reabsorbed $f_b$ | 0.90 | OEHHA PHG §4.9 | set equal to oral absorption efficiency |
| renal $CL$, 4 compounds | 0.029–0.088 mL/kg·d | OEHHA, EPA, EFSA, NHDES | from paired urine and serum: needs no dose, $V_d$ or half-life |
| selected $CL$, PFOA/PFOS | 0.28 / 0.39 mL/kg·d | OEHHA PHG Table 4.9.3 | an external **check**, not an input |
| chain-length scope | C4–C10 | scope decision | straight-chain PFCA and PFSA; 14 compounds, 8 with a half-life |
| $\sigma$ of $\log_{10} T$ | 0.334 log | leave-one-out | with $t_7$ and $(1+1/n)$ gives the 95% interval, a factor of 6.5 |

**Three quantities are deliberately *not* inputs.** Abraham's half-lives and his $V_d$ (his series fails the scale test at 0.47 and 0.37 log; only his GFR and route split are used, and the route split is a ratio so his scale cancels from it). OEHHA's selected clearances (held back as an external check: PFOA corroborates at 1.08×, PFOS disagrees at 2.18×, both reported). Any animal value, except where an agency adopted one for humans and said so — PFBS, macaque — which is flagged in Table S1.


## Table S6. External checks published after the targets were set

Neither source could have informed the target choice. Both are graft-tested on the same criterion as Table S4.

Li et al. 2022 is **now the source of the PFHpS target**, adopted on consistency with the PFOA and PFOS targets, which come from the same Ronneby cohort (Li et al. 2018). The comparison below is therefore against the targets **as they stood before that change**, which is what motivated it.


**Li et al. 2022** — Ronneby, n=114, up to ten samples 2014–2018, dated cessation, linear mixed models — compared against the PREVIOUS target set

| PFAS | reported (d) | target (d) | ratio | log offset |
|---|---|---|---|---|
| PFOA | 902 | 986 | 0.91× | -0.039 |
| PFOS | 997 | 1242 | 0.80× | -0.095 |
| PFHpS | 1662 | 2703 | 0.61× | -0.211 |
| PFHxS | 1651 | 1969 | 0.84× | -0.076 |
| | | | **spread** | **0.173 — passes** |

**Passed.** The three unchanged targets agree to within 0.057 log — a 1.14× spread across three independently chosen sources. PFHpS, already flagged weak, was the entire deviation at 1.63×, and its target was subsequently changed to this source.


**Lyu et al. 2026** — Tama, western Tokyo, n=17 women aged 53–83, paired 2020/2023 draws, background-subtracted

| PFAS | reported (d) | target (d) | ratio | log offset |
|---|---|---|---|---|
| PFOA | 1863 | 986 | 1.89× | +0.276 |
| PFOS | 986 | 1242 | 0.79× | -0.100 |
| PFHxS | 2045 | 1969 | 1.04× | +0.017 |
| | | | **spread** | **0.376 — fails** |

**Fails**, driven entirely by PFOA. Cannot move a target, but corroborates PFHxS at 1.04× — and PFHxS is the target whose source fails the graft test as a donor.


**Sensitivity to the PFHpS target.** The adopted value is Li 2022's 4.55 y; the alternative is 7.40 y. The adopted choice is the one that scores WORSE, which is the point — the target was fixed on provenance before the score was examined.

| PFHpS target | $\hat T$ | M1 median | M1 worst | 95% interval |
|---|---|---|---|---|
| **Li 2022, 4.55 y (adopted)** | 0.1589 | 1.30× | 4.29× | ×/÷ 7.5 |
| Nilsson 2022, 7.40 y | 0.1496 | 1.29× | 3.60× | ×/÷ 5.8 |
| all four Ronneby from Li 2022 | 0.1689 | 1.25× | 4.01× | ×/÷ 7.1 |

The third row is the logical end of the consistency argument and is **not** adopted, because it would override two OEHHA-selected values. It is shown because it demonstrates that the choice of Li vintage does not matter: the mechanistic median is 1.25–1.30× under all three.


**What the target choice moves, and what it does not.** The mechanistic median is 1.3× under every variant. The regression comparison is not invariant: the chain-length-to-binding advantage is 1.8-fold under the adopted target and 3.2-fold under the alternative. A reader who prefers the alternative should narrow every interval in the main text from ×/÷ 7.5 to ×/÷ 5.8.


## Table S7. Interspecies decomposition: inputs and sources

The decomposition in the Discussion, with every input and where it came from. Because equation (4) factorises, the half-life ratio is an exact product:

$$\frac{t_{1/2}^{\,\mathrm{human}}}{t_{1/2}^{\,\mathrm{rat}}} = \underbrace{\frac{V_d^{\,h}}{V_d^{\,r}}}_{\text{distribution}} \cdot \underbrace{\frac{f_u^{\,r}}{f_u^{\,h}}}_{\text{binding}} \cdot \underbrace{\frac{\mathrm{GFR}^{\,r}}{\mathrm{GFR}^{\,h}}}_{\text{filtration}} \cdot \underbrace{\frac{T^{\,r}}{T^{\,h}}}_{\text{tubular}}$$

**Unbound fractions are the measured ones for both species** (Ryu et al. 2024, same laboratory and method), not the binding-derived values used elsewhere in this paper. A species comparison requires like for like, and a derived human $f_u$ against a measured rat one would confound the comparison with the derivation.

| PFAS | human $t_{1/2}$ (d) | rat $t_{1/2}$ (d) | ratio | $V_d^h$ | $V_d^r$ | $f_u^h$ | $f_u^r$ | distribution | **binding** | filtration | **tubular** | rat source |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| PFBA | 3 | 0.326 | 9× | 132 | 209 | 0.229 | 0.37 | 0.63 | **1.62** | 5.60 | **1.6** | Chang 2008, SD, IV |
| PFBS | 44 | 0.157 | 279× | 137 | 188 | 0.0365 | 0.0542 | 0.73 | **1.48** | 5.60 | **46.0** | Huang 2019 NTP, SD, IV |
| PFHxS | 1969 | 28.239 | 70× | 125 | 275 | 0.000695 | 0.00076 | 0.45 | **1.09** | 5.60 | **25.0** | Sundstrom 2012, SD, IV |
| PFHpA | 62 | 0.085 | 731× | 128 | 196 | 0.00445 | 0.00454 | 0.65 | **1.02** | 5.60 | **195.7** | Ohmori 2003, Wistar, IV, Vss |
| PFOA | 986 | 1.638 | 602× | 121 | 112 | 0.00245 | 0.00298 | 1.08 | **1.22** | 5.60 | **81.8** | Kim 2016, SD, IV, non-compartmental |
| PFOS | 1242 | 28.731 | 43× | 152 | 383 | 0.000753 | 0.00109 | 0.40 | **1.45** | 5.60 | **13.4** | Kim 2016, SD, IV, non-compartmental |
| PFNA | 1286 | 28.831 | 45× | 124 | 287 | 0.00187 | 0.0021 | 0.43 | **1.12** | 5.60 | **16.4** | Ohmori 2003, Wistar, IV, Vss |

Human half-lives are this paper's adopted targets (Table S1); human $V_d$ and the rat values are as cited. **The binding factor spans 1.02–1.62× while the half-life ratio spans 9–731×**, so binding is arithmetically incapable of carrying the difference; the tubular residual carries 1.6–196×.

Rat GFR is taken as 5.60× the human value per kg. Rat half-lives are sex- and strain-dependent in ways this table does not resolve, and rat unbound fractions are from one laboratory. The within-rat sex comparison discussed in the main text is the stronger leg of the argument, because it holds albumin constant by construction and needs no cross-species $f_u$ at all.


## Table S8. Why a measured $f_u$ is not the primary input

Preferring an experimentally measured unbound fraction wherever one exists, and falling back on the binding-derived value elsewhere, is the obvious construction. It was tested against **both** published measured series and rejected for both. The notebook cell *Should a measured $f_u$ be the primary input?* reproduces all of this.

Neither series covers the fitted set: Ryu has no PFHpS, Argoul excludes PFBA for chromatographic contamination. Each reaches seven of the fitted set; their union reaches all of it. They are never combined, because a spliced series has no single provenance and the admission test could not be applied to it.


**Fitting — within each pair the input is the only thing that changes.**

| basis | n | $\hat T$ | median | worst | 95% interval |
|---|---|---|---|---|---|
| **derived $f_u$, all 9** | 9 | 0.1621 | **1.47×** | 4.10× | ×/÷ 6.5 |
| derived $f_u$, Argoul's 8 | 8 | 0.1521 | 1.30× | 4.51× | ×/÷ 7.7 |
| measured, Argoul 2025 | 8 | 0.0942 | 1.51× | 4.24× | ×/÷ 8.2 |
| derived $f_u$, Ryu's 7 | 7 | 0.1402 | 1.26× | 3.99× | ×/÷ 6.7 |
| measured, Ryu 2024 | 7 | 0.0655 | 1.37× | 3.97× | ×/÷ 6.8 |

Compare each measured row with the derived row above it, on the same compounds. The harder input does not pay in either case: the median does not improve and the interval does not narrow.


**Predicting — compounds with a measured $f_u$, a class volume and a published half-life that entered no fit.**

| series | PFAS | pred, measured | pred, derived | published | measured | derived |
|---|---|---|---|---|---|---|
| Argoul | PFPeA | 7 d | 2 d | 0.5 d | 14.7× | **4.8×** |
| Argoul | PFHxA | 31 d | 22 d | 32.0 d | 1.0× | **1.4×** |
| Argoul | PFDA | 203 d | 749 d | 862.0 d | 4.2× | **1.2×** |
| Argoul | PFUnDA | 37 d | 2111 d | 584.0 d | 15.8× | **3.6×** |
| Argoul | **median / worst** | | | | 9.49× / **15.8×** | 2.52× / **4.8×** |
| Ryu | PFPeA | 10 d | 2 d | 0.5 d | 20.3× | **4.8×** |
| Ryu | PFHxA | 24 d | 22 d | 32.0 d | 1.3× | **1.4×** |
| Ryu | PFDA | 1458 d | 749 d | 862.0 d | 1.7× | **1.2×** |
| Ryu | PFUnDA | 2150 d | 2111 d | 584.0 d | 3.7× | **3.6×** |
| Ryu | PFDoDA | 8580 d | 1565 d | 295.0 d | 29.1× | **5.3×** |
| Ryu | **median / worst** | | | | 3.68× / **29.1×** | 3.61× / **5.3×** |

A measured basis is worse out of sample for both series, and the two fail on different compounds.


**Why — the admission test, which asks whether the offset is *constant*, not whether it is small.**

A constant offset cancels into $\hat T$ and moves no prediction, however large it is. Closeness to the derived values is *not* a criterion: those come from Fischer, so closeness to them measures agreement with Fischer rather than with the truth.

| series | pool | n | median | spread | verdict | driven by |
|---|---|---|---|---|---|---|
| Argoul 2025 | fitted set | 8 | +0.215 | 0.428 | borderline | PFPeS (-0.02) to PFOS (+0.41) |
| Argoul 2025 | in-scope C4–C10 | 12 | +0.215 | **1.870** | **fails** | PFPeA (-0.26) to PFNS (+1.61) |
| Argoul 2025 | every compound with both | 13 | +0.236 | **2.249** | **fails** | PFPeA (-0.26) to PFUnDA (+1.99) |
| Ryu 2024 | fitted set | 7 | +0.345 | 0.416 | borderline | PFOS (+0.08) to PFBA (+0.50) |
| Ryu 2024 | in-scope C4–C10 | 10 | +0.339 | **0.732** | **fails** | PFPeA (-0.24) to PFBA (+0.50) |
| Ryu 2024 | every compound with both | 14 | +0.283 | **0.842** | **fails** | PFDoDA (-0.35) to PFBA (+0.50) |

**Argoul wins on the fitted set and only there** — 0.428 log against 0.416 —
which is why it is the primary comparator: that is the pool M2 runs on. On
every wider pool Ryu is the better behaved (0.732 against 1.870 in scope,
0.842 against 2.249 overall), and Argoul's in-scope failure is one compound,
PFNS, at +1.61 log against a median of +0.21. PFNS is a C9 sulfonate, so it
is in scope; Argoul does not flag it, and reads it as less bound than its own
PFOS. It has no half-life and cannot enter any fit.

**Both series exceed the 0.25 log threshold on every pool, so neither is
admissible as an input**, and over the wider pools both fail on the
long-chain compounds — precisely those a measured-$f_u$ basis would be
extended to. Adopting one would graft a relationship across the one place it
is known to break.

**The two measured series agree with each other worse than either agrees
with the derived values**: over the 10 compounds both report, geometric mean
0.71× but a spread of 1.940 log, an 87-fold range. There is no settled
measured quantity here to defer to.

**The binding-derived $f_u$ therefore remains the primary input on every fitted
compounds**, with Argoul as model M2 and Ryu as a second external check.
That M1 and M2 score within 0.2× of one another on two mutually inconsistent
$f_u$ series is evidence that the chain rather than the input is doing the
work.


## Table S9. Why a single binding source, and why Fischer 2024

The curated albumin collection holds 288 rows from 20 studies. Two of them cover all 14 in-scope compounds where Fischer covers 13, so the choice is not made on coverage. Every column below is intrinsic to the candidate study: none asks whether it agrees with Fischer.

In-scope observed half-lives span 3 d to 1969 d, a **656-fold range**. Because $\hat T$ is one shared number it multiplies every compound equally and cannot stretch a compressed scale, so the inputs must supply that spread — but $f_u$ need not supply all of it. $V_d$ spans 2.5× and the route split 2.4×, so the requirement is $\mathrm{range}(t_{1/2})/[\mathrm{range}(V_d)\cdot\mathrm{range}(1/s)] = $ **109×**, not 656×. (An earlier version used the raw half-life range, which overstated the requirement about sixfold.)

| study | in scope | log $K$ span | implied $f_u$ span | reaches 109×? | ligand:protein | × physiological | chain inversions |
|---|---|---|---|---|---|---|---|
| **Fischer 2024** | 13 | 3.33 | **1811×** | **yes** | 0.004 | 60× | 1 |
| Chen 2025 | 14 | 1.95 | 79× | no | 2 | 29827× | 4 |
| Li 2021 | 14 | 1.43 | 24× | no | 0.1 | 1491× | 4 |
| Hebert 2010 | 8 | 0.98 | 8× | no | 60 | 894796× | 1 |
| Gao 2019 | 10 | 1.04 | 7× | no | 2 | 29827× | 0 |
| Starnes 2025 | 10 | 0.76 | 2× | no | — | — | 2 |
| Starnes 2024 | 5 | 0.58 | 2× | no | 23.08 | 344152× | 0 |

**Only Fischer 2024 clears the arithmetic requirement** (1811× against the 109×
needed). Chen and Li are short by 1.4× and 4.6× before any parameter is
fitted — narrower margins than the raw half-life range would suggest, and
consistent with the head-to-head in Table S10, where Chen's worst case
lands within 11 per cent of Fischer's.

**Loading explains why.** Albumin has one high-affinity PFAS site and several
weaker ones; at or above 1:1 the strong site saturates and the fitted
constant becomes a less structure-selective average. Across the 6 studies
reporting a ligand:protein ratio, log loading against log $K$ span gives
Spearman -0.86, a slope of -0.55 log of span lost per decade. Fischer is the
only candidate near physiological loading; a constant measured a
thousandfold above it is a different and flatter quantity.

Per log of span Fischer is also the most internally consistent series: its
single chain-length inversion is the PFHpS→PFOS step, against four each for
the two full-coverage candidates. The section *Why Fischer, out of twenty studies* carries the full
derivation, including the paired bovine/human comparison that licenses the
Allendorf graft for PFBA.


## Table S10. The same model on three binding sources, per compound

One model, one set of targets, one set of volumes; the only thing that changes is which study supplies log $K$. Because $\hat T$ is a single shared number, the fold error of this model is exactly $T_i/(s_i\hat T)$ — $V_d$, GFR and the absolute scale of $f_u$ all cancel — so these columns measure one thing: how nearly constant each study's log $K$ makes $T_i$ across compounds.


**Set A — only the 8 compounds all three report.** Observed half-lives span 45-fold.

| PFAS | observed | Fischer 2024 | Chen 2025 | Li 2021 |
|---|---|---|---|---|
| PFBS | 44 d | **1.1×** | 3.5× | 7.2× |
| PFPeS | 230 d | **1.2×** | 2.3× | 1.4× |
| PFHxS | 1969 d | 1.4× | **1.1×** | 3.4× |
| PFHpA | 62 d | **3.5×** | 4.3× | 34.1× |
| PFHpS | 1662 d | 4.5× | **1.6×** | 9.0× |
| PFOA | 986 d | **1.1×** | 1.4× | 1.2× |
| PFOS | 1242 d | **1.1×** | 2.4× | 3.3× |
| PFNA | 1286 d | 3.2× | 4.2× | **1.4×** |
| **median** | | 1.3× | 2.4× | 3.4× |
| **worst** | | 4.5× | 4.3× | 34.1× |
| **geometric mean** | | 1.8× | 2.3× | 4.0× |
| **$T_i$ spread** | | 1.35 log | 1.43 log | 2.18 log |

**Set B — all 9 fitted, each study using its own PFBA (Fischer's is the Allendorf graft).** Observed half-lives span 656-fold.

| PFAS | observed | Fischer 2024 | Chen 2025 | Li 2021 |
|---|---|---|---|---|
| PFBA | 3 d | **1.8×** | 6.1× | 19.1× |
| PFBS | 44 d | **1.2×** | 2.7× | 4.8× |
| PFPeS | 230 d | 1.3× | 2.9× | **1.0×** |
| PFHxS | 1969 d | 1.5× | **1.4×** | 4.8× |
| PFHpA | 62 d | **3.2×** | 3.3× | 22.3× |
| PFHpS | 1662 d | 4.1× | **2.0×** | 12.6× |
| PFOA | 986 d | **1.1×** | 1.1× | 1.2× |
| PFOS | 1242 d | **1.2×** | 1.9× | 4.7× |
| PFNA | 1286 d | 3.4× | 5.1× | **2.0×** |
| **median** | | 1.5× | 2.7× | 4.8× |
| **worst** | | 4.1× | 6.1× | 22.3× |
| **geometric mean** | | 1.8× | 2.6× | 4.9× |
| **$T_i$ spread** | | 1.35 log | 1.66 log | 2.18 log |

**The ranking holds on both sets, but the margin over Chen is narrower than
the span comparison in Table S9 implies**, and it is concentrated in PFBA.
On set A, Chen's worst case is within -5% of Fischer's; on set B, PFBA
alone runs 1.8× (Fischer), 6.1× (Chen) and 19.1× (Li). PFBA's half-life is
15× shorter than anything else in the set, so it is the only compound that
needs the far end of the scale — which is where a compressed scale fails.
A short span is a necessary condition for failure, not a sufficient one.

**Li fails for a second and independent reason.** It assigns PFHpA a higher
log $K$ (3.71) than PFHxS (3.17), PFOS (2.92) and PFHpS (2.81) — a
chain-length inversion that no value of $\hat T$ can rescue — and misses
PFHpA by 22×.

**Chen predicts PFHpS better than Fischer does** (1.6× against 4.5×, from
log $K$ 3.95 against 5.49). That is the fourth independent indication that
Fischer's PFHpS is the wrong entry, alongside its breaking Fischer's own
chain-length progression, its being Fischer's second-largest bovine/human
discrepancy, and its carrying the largest fitted $T_i$. Fischer is the better
scale and PFHpS is its worst value; both hold.


## Table S11. Pooling the collection against the single source

Same model throughout (M1, leave-one-out, one fitted $\hat T$); only the log $K$ scale changes. Every pooling rule is worse than the best single source.

| scale | median | worst | geomean | $f_u$ span |
|---|---|---|---|---|
| **Fischer only** | 1.47× | 4.10× | 1.82× | 865× |
| mean log $K$, all | 3.32× | 6.62× | 3.38× | 205× |
| median log $K$, all | 2.72× | 8.23× | 3.28× | 145× |
| mean $K$, linear | 1.92× | 5.07× | 1.93× | 978× |
| mean log $K$, offsets removed | 3.14× | 15.38× | 3.06× | 25× |

| PFAS | observed | Fischer only | mean log $K$, all | median log $K$, all | mean $K$, linear | mean log $K$, offsets removed |
|---|---|---|---|---|---|---|
| PFBA | 3 d | 1.8× | 6.6× | 8.2× | 1.9× | 15.4× |
| PFBS | 44 d | 1.2× | 1.7× | 2.6× | 1.1× | 3.1× |
| PFPeS | 230 d | 1.3× | 3.6× | 1.8× | 1.1× | 1.3× |
| PFHxS | 1969 d | 1.5× | 5.2× | 8.2× | 2.1× | 3.2× |
| PFHpA | 62 d | 3.2× | 3.3× | 3.6× | 3.1× | 5.3× |
| PFHpS | 1662 d | 4.1× | 3.0× | 2.6× | 5.1× | 1.5× |
| PFOA | 986 d | 1.1× | 2.5× | 4.8× | 1.2× | 1.7× |
| PFOS | 1242 d | 1.2× | 3.6× | 2.7× | 2.0× | 2.4× |
| PFNA | 1286 d | 3.4× | 3.0× | 1.2× | 1.9× | 3.6× |

**Why.** Decomposing the 85 in-scope measurements as
$\log K_{sc} = \mu + a_s + b_c + e$: **80% of the variance is
between-study offset**, which cancels into $\hat T$; 12% is the
between-compound signal the model uses; 8% is residual. Averaging a
scale with the required dynamic range into six compressed ones produces a
compressed scale, and removing the offsets first — the statistically correct
way to combine scales differing by a constant — is the *worst* option,
because what then remains to be averaged is precisely the differences in
shape. The residual SD of 0.307 log is comparable to the 0.3484 log scatter in
$T$, so binding-measurement uncertainty is not negligible beside the model's
own; see the section *One source or the pooled database?*.

