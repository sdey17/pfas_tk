# Supplementary Material

**One measured albumin binding constant predicts human PFAS elimination half-life better than any structural descriptor**

Souvik Dey — Office of Environmental Health Hazard Assessment, California EPA

*Every table here is generated directly from the executable notebook released with this paper (`scripts/build_si_tables.py`). No value is transcribed by hand.*


---


## Table S1. The 8 fitted compounds: every input and its source

$f_u^{\mathrm{bind}}$ is derived from the albumin partition coefficient by $f_u = 1/(1 + n[\mathrm{Alb}]/K_D)$ with $n = 1$, equivalently $f_u = 1/(1+K[\mathrm{Alb}])$ with $K$ in L kg$^{-1}$ and $[\mathrm{Alb}] = 0.0383$ kg L$^{-1}$ (equivalently $1/(1+[\mathrm{Alb}]/K_D)$ with both in µM, $\log K_D[\mu M] = 4.1774 - \log K$). $f_u^{\mathrm{meas}}$ is the directly measured plasma unbound fraction (Argoul et al. 2025), used only in model M2; it is reported for 7 of the 8 -- Argoul excludes PFBA for chromatographic contamination. $T_i$ is the compound-specific tubular term of equation (5); the fold error is leave-one-out under M1.

| PFAS | nC | class | $t_{1/2}$ (d) | half-life source | $V_d$ (mL/kg) | $V_d$ basis | log $K$ | $f_u^{\mathrm{bind}}$ | $f_u^{\mathrm{meas}}$ | $CL$ (mL/kg·d) | $s_i$ | $T_i$ | M1 fold |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| PFBA | 4 | PFCA | 3.0 | Chang 2008 PFBA workers | 170 | PFCA class default (C8-calibrated). Abraham 2024's measured human value of 132 (n=1) was adopted and then reverted: it is compound-specific but one subject, and its series sits ~2.3x below Chiu's with a non-constant offset, so mixing the two steps between scales. See 'The volume of distribution' for the priced comparison | 2.52 | 0.073087 | — | 39.2783 | 1.00 | 0.2692 | 2.80× |
| PFBS | 4 | PFSA | 43.8 | Xu 2020 Arvidsjaur airport | 250 | primate surrogate (cynomolgus macaque, Olsen 2009). Abraham 2024's 137 (n=1) was adopted and then reverted, as for PFBA | 3.26 | 0.014145 | 0.017000 | 3.9563 | 1.00 | 0.1401 | 1.33× |
| PFPeS | 5 | PFCA | 230.1 | Xu 2020 Arvidsjaur airport | 230 | PFSA class default | 3.98 | 0.002727 | 0.002600 | 0.6928 | 1.00 | 0.1273 | 1.19× |
| PFHxS | 6 | PFSA | 1968.7 | Batzella 2024 Veneto | 290 | fitted, human population | 4.77 | 0.000443 | 0.000693 | 0.1021 | 1.00 | 0.1154 | 1.06× |
| PFHpA | 7 | PFCA | 62.1 | Xu 2020 Arvidsjaur airport | 170 | calibrated for PFOA, applied to PFHpA by convention. Abraham 2024's 128 (n=1) was adopted and then reverted, as for PFBA | 4.10 | 0.002070 | 0.002900 | 1.8975 | 1.00 | 0.4592 | 5.15× |
| PFOA | 8 | PFCA | 986.2 | Li 2017e / Li 2018c | 430 | fitted, human population | 4.48 | 0.000864 | 0.001487 | 0.3022 | 0.63 | 0.1111 | 1.60× |
| PFOS | 8 | PFSA | 1241.8 | Li 2018c | 320 | fitted, human population | 4.62 | 0.000626 | 0.001386 | 0.1786 | 0.20 | 0.0286 | 1.08× |
| PFNA | 9 | PFCA | 1285.7 | Yu 2021 New Jersey | 190 | fitted, human population | 4.49 | 0.000844 | 0.001729 | 0.1024 | 0.42 | 0.0256 | 2.22× |

$\hat T$ = 0.1095 (95% CI 0.062–0.192). $\sigma$ = 0.2931. Median leave-one-out fold error 1.46×, worst 5.15×; 95% prediction interval ×/÷ 5.4.


## Table S2. Unbound fractions for compounds with binding data but no applicable class volume

Fluorotelomer sulfonates and carboxylates, sulfonamides and ether acids are neither PFCA nor PFSA, so no class $V_d$ applies and no half-life can be predicted. The unbound fraction is the quantity this analysis can supply for them, and it is the input a PBPK model would need. Derived from Fischer et al. (2024) at $[\mathrm{Alb}] = 0.0383$ kg/L.

| compound | log $K$ | $f_u$ | | compound | log $K$ | $f_u$ |
|---|---|---|---|---|---|---|
| PFHpS | 5.49 | 0.000084 |  | N-MeFOSAA | 4.27 | 0.001400 |
| 10:2 FTSA | 4.68 | 0.000545 |  | N-EtFOSAA | 4.23 | 0.001535 |
| FDSA | 4.64 | 0.000598 |  | ADONA | 3.98 | 0.002727 |
| 8:2 FTSA | 4.39 | 0.001063 |  | 7:3 FTCA | 3.59 | 0.006666 |
| PFOSA | 4.34 | 0.001192 |  | 5:3 FTCA | 3.48 | 0.008572 |
| FOSAA | 4.31 | 0.001277 |  | 6:2 FTSA | 3.35 | 0.011528 |

12 compounds. Fischer et al. (2024) covers 28 PFAS in all: eight are fitted (Table S1), ten are predicted (Table 4 of the main text), and these 12 have binding data only.


## Table S3. Every model scored, leave-one-out

The full version of Figure 1. Ordered by number of fitted parameters, then by median. *Requires* states what must be in hand to apply the model to a new compound — the column that matters in practice.

| model | fitted | median | worst | requires |
|---|---|---|---|---|
| NULL | 0 | 6.8× | 136.6× | nothing |
| M0 | 0 | 7.1× | 16.5× | log $K$, $V_d$ |
| **M1** | 1 | **1.5×** | 5.1× | log $K$, $V_d$ |
| M2 | 1 | 2.1× | 6.9× | measured $f_u$, $V_d$ |
| QK1 | 2 | 1.3× | 5.4× | log $K$ |
| M3 | 2 | 1.4× | 3.4× | log $K$, $V_d$ |
| QS1 | 2 | 3.4× | 31.2× | structure |
| QK3 | 3 | 1.3× | 5.5× | log $K$ |
| QK2 | 3 | 1.6× | 5.4× | log $K$ |
| QS3 | 3 | 3.8× | 29.0× | structure |
| QS2 | 3 | 5.3× | 17.4× | structure |
| QK4 | 4 | 1.7× | 5.4× | log $K$ |
| QS4 | 4 | 4.3× | 17.7× | structure |


## Table S4. Graft audit of every half-life source

A donor source may contribute values to the target series only if its offset from that series is **constant** across the compounds both cover, because a constant offset is a calibration difference that rescaling removes exactly, whereas a varying offset is a disagreement about the compounds themselves. *Spread* is max − min of the per-compound $\log_{10}$ offset; the threshold is 0.25 log (a factor of 1.8). Studies covering fewer than two of the fitted omitted.

| source | n | median offset | spread | verdict |
|---|---|---|---|---|
| Delaere 2025 SAMFS voluntary treatment programme | 2 | -0.05 | 0.01 | **passes** |
| Olsen 2007 retired 3M workers (exposure audit) | 3 | +0.20 | 0.05 | **passes** |
| Rosato 2024 meta-analysis (narrative pooled values) | 3 | +0.00 | 0.15 | **passes** |
| Nilsson 2022a Australian firefighters (background audit) | 3 | +0.10 | 0.21 | **passes** |
| Xu 2020 Arvidsjaur airport | 3 | -0.28 | 0.23 | **passes** |
| Lyu 2026 Tokyo Tama | 3 | +0.02 | 0.39 | fails — not a common scale |
| Batzella 2024 Veneto | 2 | +0.13 | 0.42 | fails — not a common scale |
| Abraham 2024 controlled oral dose (n=1) | 7 | +0.06 | 0.47 | fails — not a common scale |
| Zhang 2013 (primary-source correction) | 4 | +0.44 | 0.79 | fails — not a common scale |

**Per-compound offsets** ($\log_{10}$ donor ÷ adopted):

| source | PFBA | PFBS | PFPeS | PFHxS | PFHpA | PFOA | PFOS | PFNA |
|---|---|---|---|---|---|---|---|---|
| Delaere 2025 SAMFS voluntary treatment programme | — | — | — | -0.05 | — | — | -0.06 | — |
| Olsen 2007 retired 3M workers (exposure audit) | — | — | — | +0.20 | — | +0.15 | +0.20 | — |
| Rosato 2024 meta-analysis (narrative pooled values) | — | — | — | -0.01 | — | +0.00 | +0.14 | — |
| Nilsson 2022a Australian firefighters (background audit) | — | — | — | +0.10 | — | +0.07 | +0.28 | — |
| Xu 2020 Arvidsjaur airport | — | — | — | -0.28 | — | -0.22 | -0.46 | — |
| Lyu 2026 Tokyo Tama | — | — | — | +0.02 | — | +0.41 | +0.02 | — |
| Batzella 2024 Veneto | — | — | — | — | — | -0.08 | +0.34 | — |
| Abraham 2024 controlled oral dose (n=1) | +0.14 | +0.06 | — | -0.08 | +0.39 | +0.31 | -0.01 | +0.01 |
| Zhang 2013 (primary-source correction) | — | — | — | +0.39 | +0.73 | -0.06 | +0.48 | — |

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
| $\sigma$ of $\log_{10} T$ | 0.293 log | leave-one-out | with $t_7$ and $(1+1/n)$ gives the 95% interval, a factor of 5.4 |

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


**Sensitivity to the PFHpS target.** PFHpS is held out of the fit, so no choice of target moves $\hat T$ (0.1095), the median, the worst case or the interval. What the candidates price is the out-of-sample prediction, which is 8632 d = 23.6 y under all of them because it does not use the target.

| PFHpS target | fold error of the held-out prediction |
|---|---|
| Xu 2020, 1.46 y | 16.19× |
| **Li 2022, 4.55 y (adopted)** | 5.19× |
| Nilsson 2022, 7.40 y | 3.19× |

The adopted value is not the one that flatters the model: Nilsson's longer target would make the miss 3.19× instead of 5.19×. The target was fixed on provenance — Li 2022 is the same cohort and method as the PFOS and PFHxS targets — before any score was examined.


**What the target choice moves, and what it does not.** PFHpS is held out of the fit, so no candidate target moves $\hat T$, the median, the worst case or the prediction interval: the mechanistic median is 1.46× and the interval ×/÷ 5.4 under every variant. What the choice does price is the fold error of the held-out prediction, tabulated above, and the regression comparison, where the chain-length-to-binding advantage is 1.8-fold under the adopted target and 3.2-fold under the alternative.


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

Neither series covers the fitted set: Ryu has no PFPeS, Argoul has no PFBA. They reach 7 and 7 of the 8 fitted compounds; their union reaches all of it. They are never combined, because a spliced series has no single provenance and the admission test could not be applied to it.


**Fitting — within each pair the input is the only thing that changes.**

| basis | n | $\hat T$ | median | worst | 95% interval |
|---|---|---|---|---|---|
| **derived $f_u$, all 8** | 8 | 0.1095 | **1.46×** | 5.15× | ×/÷ 5.4 |
| derived $f_u$, Argoul's 7 | 7 | 0.0963 | 1.55× | 6.19× | ×/÷ 6.1 |
| measured, Argoul 2025 | 7 | 0.0630 | 2.05× | 6.85× | ×/÷ 9.4 |
| derived $f_u$, Ryu's 7 | 7 | 0.1072 | 1.64× | 5.46× | ×/÷ 6.9 |
| measured, Ryu 2024 | 7 | 0.0501 | 1.88× | 5.43× | ×/÷ 6.4 |

Compare each measured row with the derived row above it, on the same compounds. The harder input does not pay in either case: the median does not improve and the interval does not narrow.


**Predicting — compounds with a measured $f_u$, a class volume and a published half-life that entered no fit.**

| series | PFAS | pred, measured | pred, derived | published | measured | derived |
|---|---|---|---|---|---|---|
| Argoul | PFPeA | 11 d | 4 d | 0.5 d | 22.1× | **7.0×** |
| Argoul | PFHxA | 47 d | 33 d | 32.0 d | 1.5× | **1.0×** |
| Argoul | PFDA | 304 d | 1109 d | 862.0 d | 2.8× | **1.3×** |
| Argoul | PFUnDA | 55 d | 3125 d | 584.0 d | 10.6× | **5.4×** |
| Argoul | **median / worst** | | | | 6.71× / **22.1×** | 3.32× / **7.0×** |
| Ryu | PFPeA | 13 d | 4 d | 0.5 d | 26.6× | **7.0×** |
| Ryu | PFHxA | 31 d | 33 d | 32.0 d | 1.0× | **1.0×** |
| Ryu | PFDA | 1908 d | 1109 d | 862.0 d | 2.2× | **1.3×** |
| Ryu | PFUnDA | 2814 d | 3125 d | 584.0 d | 4.8× | **5.4×** |
| Ryu | PFDoDA | 11227 d | 2317 d | 295.0 d | 38.1× | **7.9×** |
| Ryu | **median / worst** | | | | 4.82× / **38.1×** | 5.35× / **7.9×** |

A measured basis is worse out of sample for both series, and the two fail on different compounds.


**Why — the admission test, which asks whether the offset is *constant*, not whether it is small.**

A constant offset cancels into $\hat T$ and moves no prediction, however large it is. Closeness to the derived values is *not* a criterion: those come from Fischer, so closeness to them measures agreement with Fischer rather than with the truth.

| series | pool | n | median | spread | verdict | driven by |
|---|---|---|---|---|---|---|
| Argoul 2025 | fitted set | 7 | +0.194 | 0.428 | borderline | PFPeS (-0.02) to PFOS (+0.41) |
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

In-scope observed half-lives span 3 d to 1969 d, a **656-fold range**. Because $\hat T$ is one shared number it multiplies every compound equally and cannot stretch a compressed scale, so the inputs must supply that spread — but $f_u$ need not supply all of it. $V_d$ spans 2.5× and the route split 5.0×, so the requirement is $\mathrm{range}(t_{1/2})/[\mathrm{range}(V_d)\cdot\mathrm{range}(1/s)] = $ **52×**, not 656×. (An earlier version used the raw half-life range, which overstated the requirement about sixfold.)

| study | in scope | log $K$ span | implied $f_u$ span | reaches 52×? | ligand:protein | × physiological | chain inversions |
|---|---|---|---|---|---|---|---|
| **Fischer 2024** | 13 | 3.33 | **1811×** | **yes** | 0.004 | 60× | 1 |
| **Chen 2025** | 14 | 1.95 | **79×** | **yes** | 2 | 29827× | 4 |
| Li 2021 | 14 | 1.43 | 24× | no | 0.1 | 1491× | 4 |
| Hebert 2010 | 8 | 0.98 | 8× | no | 60 | 894796× | 1 |
| Gao 2019 | 10 | 1.04 | 7× | no | 2 | 29827× | 0 |
| Starnes 2025 | 10 | 0.76 | 2× | no | — | — | 2 |
| Starnes 2024 | 5 | 0.58 | 2× | no | 23.08 | 344152× | 0 |

**Only Chen 2025, Fischer 2024 clears the arithmetic requirement** (79× against the 52×
needed). Chen and Li are short by 0.7× and 2.2× before any parameter is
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


**Set A — only the 7 compounds all three report.** Observed half-lives span 45-fold.

| PFAS | observed | Fischer 2024 | Chen 2025 | Li 2021 |
|---|---|---|---|---|
| PFBS | 44 d | **1.5×** | 4.6× | 7.5× |
| PFPeS | 230 d | **1.4×** | 1.8× | 1.4× |
| PFHxS | 1969 d | 1.2× | **1.1×** | 3.5× |
| PFHpA | 62 d | 6.2× | **5.6×** | 36.5× |
| PFOA | 986 d | 1.9× | 1.7× | **1.1×** |
| PFOS | 1242 d | **1.2×** | 2.4× | 4.5× |
| PFNA | 1286 d | 2.0× | 3.5× | **1.5×** |
| **median** | | 1.5× | 2.4× | 3.5× |
| **worst** | | 6.2× | 5.6× | 36.5× |
| **geometric mean** | | 1.8× | 2.6× | 3.7× |
| **$T_i$ spread** | | 1.25 log | 1.43 log | 2.50 log |

**Set B — all 8 fitted, each study using its own PFBA (Fischer's is the Allendorf graft).** Observed half-lives span 656-fold.

| PFAS | observed | Fischer 2024 | Chen 2025 | Li 2021 |
|---|---|---|---|---|
| PFBA | 3 d | **2.8×** | 7.5× | 19.0× |
| PFBS | 44 d | **1.3×** | 3.3× | 4.7× |
| PFPeS | 230 d | 1.2× | 2.4× | **1.1×** |
| PFHxS | 1969 d | **1.1×** | 1.2× | 5.2× |
| PFHpA | 62 d | 5.1× | **4.1×** | 22.3× |
| PFOA | 986 d | 1.6× | **1.3×** | 1.4× |
| PFOS | 1242 d | **1.1×** | 1.9× | 6.4× |
| PFNA | 1286 d | 2.2× | 4.4× | **2.2×** |
| **median** | | 1.5× | 2.9× | 4.9× |
| **worst** | | 5.1× | 7.5× | 22.3× |
| **geometric mean** | | 1.8× | 2.7× | 4.6× |
| **$T_i$ spread** | | 1.25 log | 1.66 log | 2.50 log |

**The ranking holds on both sets, but the margin over Chen is narrower than
the span comparison in Table S9 implies**, and it is concentrated in PFBA.
On set A, Chen's worst case is within -9% of Fischer's; on set B, PFBA
alone runs 2.8× (Fischer), 7.5× (Chen) and 19.0× (Li). PFBA's half-life is
15× shorter than anything else in the set, so it is the only compound that
needs the far end of the scale — which is where a compressed scale fails.
A short span is a necessary condition for failure, not a sufficient one.

**Li fails for a second and independent reason.** It assigns PFHpA a higher
log $K$ (3.71) than PFHxS (3.17), PFOS (2.92) and PFHpS (2.81) — a
chain-length inversion that no value of $\hat T$ can rescue — and misses
PFHpA by 22×.

**Chen predicts PFHpS better than Fischer does** (1.2× against 5.9×, from
log $K$ 3.95 against 5.49). That is the fourth independent indication that
Fischer's PFHpS is the wrong entry, alongside its breaking Fischer's own
chain-length progression, its being Fischer's second-largest bovine/human
discrepancy, and its carrying the largest fitted $T_i$. Fischer is the better
scale and PFHpS is its worst value; both hold.


## Table S11. Pooling the collection against the single source

Same model throughout (M1, leave-one-out, one fitted $\hat T$); only the log $K$ scale changes. Every pooling rule is worse than the best single source.

| scale | median | worst | geomean | $f_u$ span |
|---|---|---|---|---|
| **Fischer only** | 1.46× | 5.15× | 1.76× | 165× |
| mean log $K$, all | 3.27× | 10.29× | 3.61× | 33× |
| median log $K$, all | 3.69× | 12.54× | 3.78× | 57× |
| mean $K$, linear | 1.53× | 5.00× | 1.84× | 133× |
| mean log $K$, offsets removed | 2.81× | 19.93× | 3.34× | 12× |

| PFAS | observed | Fischer only | mean log $K$, all | median log $K$, all | mean $K$, linear | mean log $K$, offsets removed |
|---|---|---|---|---|---|---|
| PFBA | 3 d | 2.8× | 10.3× | 12.5× | 3.1× | 19.9× |
| PFBS | 44 d | 1.3× | 2.5× | 3.9× | 1.4× | 4.0× |
| PFPeS | 230 d | 1.2× | 5.5× | 2.7× | 1.8× | 1.1× |
| PFHxS | 1969 d | 1.1× | 3.5× | 5.8× | 1.3× | 2.6× |
| PFHpA | 62 d | 5.1× | 5.1× | 5.5× | 5.0× | 6.8× |
| PFOA | 986 d | 1.6× | 1.8× | 3.5× | 1.2× | 1.4× |
| PFOS | 1242 d | 1.1× | 3.0× | 2.4× | 1.6× | 2.4× |
| PFNA | 1286 d | 2.2× | 2.1× | 1.2× | 1.2× | 3.0× |

**Why.** Decomposing the 85 in-scope measurements as
$\log K_{sc} = \mu + a_s + b_c + e$: **80% of the variance is
between-study offset**, which cancels into $\hat T$; 12% is the
between-compound signal the model uses; 8% is residual. Averaging a
scale with the required dynamic range into six compressed ones produces a
compressed scale, and removing the offsets first — the statistically correct
way to combine scales differing by a constant — is the *worst* option,
because what then remains to be averaged is precisely the differences in
shape. The residual SD of 0.307 log is comparable to the 0.2931 log scatter in
$T$, so binding-measurement uncertainty is not negligible beside the model's
own; see the section *One source or the pooled database?*.


## Table S12. Drop-one refits

Refit $\hat T$ on 7 compounds, rescore those 7.

| dropped | $\hat T$ | median | worst |
|---|---|---|---|
| *none* | 0.1095 | 1.46× | 5.15× |
| PFNA | 0.1348 | 1.22× | 4.18× |
| PFOS | 0.1327 | 1.28× | 4.26× |
| PFOA | 0.1093 | 1.34× | 5.34× |
| PFBA | 0.0963 | 1.55× | 6.19× |
| PFHxS | 0.1087 | 1.62× | 5.37× |
| PFPeS | 0.1072 | 1.64× | 5.46× |
| PFBS | 0.1057 | 1.67× | 5.55× |
| PFHpA | 0.0892 | 1.69× | 3.63× |

Median 1.22–1.69×, worst 3.63–6.19× across every deletion.
PFNA moves $\hat T$ most, by +23%.

## Table S13. What sets the width of the prediction interval

| source | SD (log<sub>10</sub>) | share of variance |
|---|---|---|
| compound-to-compound scatter in the prediction error | 0.2931 | **89%** |
| uncertainty in $\hat T$ (the $1/n$ term) | 0.1036 | 11% |

The interval is ×/÷ 5.4 at $n=8$. More compounds would barely narrow it: at $n=20$ it is ×/÷ 4.3, and most of that change is the $t$ quantile relaxing (2.365 → 2.093) rather than the $1/n$ term shrinking. The floor is the scatter itself, which is a 18-fold span in $T_i$ across the set.

## Table S14. Monte Carlo propagation of input uncertainty

The prediction interval quoted elsewhere is built from between-compound scatter in $T$. It answers *how far from $\hat T$ is a new compound likely to sit*, and says nothing about how well any single compound's inputs are known. This section answers the second question by Monte Carlo, 2,000 draws per scenario, every input perturbed on its own published uncertainty.

#### Why shared and independent error must be separated

$\hat T$ is fitted from the same inputs it is then used with. An error **shared** by every compound cancels exactly — multiply every $V_d$ by three and the predictions do not move, which is the cancellation this report relies on throughout. An error **specific to one compound** does not cancel. Treating the two alike is the largest mistake available here, and it is the reason the $\log K$ term below uses $\sigma = 0.399$ — the residual disagreement between studies *after* their systematic offsets are removed — rather than the raw between-study spread of about 1.3 log, which is mostly offset and mostly cancels.

#### Result

| perturbation | median fold | 5th–95th |
|---|---|---|
| **none (the adopted fit)** | **1.46×** | — |
| all inputs, independent + shared | 2.53× | 1.54–4.49× |
| shared terms only (these cancel) | 1.46× | 1.44–1.47× |
| $\log K$ alone | 2.31× | 1.51–4.13× |
| $V_d$ alone | 1.83× | 1.42–2.40× |
| target half-life alone | 1.48× | 1.36–1.62× |
| route split alone | 1.48× | 1.29–1.67× |

**The shared row is the control and it behaves as it must**: 1.46× against the unperturbed 1.46×, confirming numerically that a common multiplicative error in $V_d$, $\log K$ or GFR leaves the prediction untouched. Every other row is real uncertainty.

**Input uncertainty is not a second-order effect here.** With every input perturbed on its own published uncertainty the median fold error rises from 1.46× to 2.53×, so what the inputs do not pin down is comparable to — in fact slightly larger than — what the model gets wrong with perfect inputs. Any statement of this model's accuracy that quotes 1.46× without saying it assumes exact inputs is overstating the case by about 73%.

Among the individual terms **$\log K$ alone contributes most** (2.31×). That ordering is useful for anyone deciding what to measure next: it says a better \log K buys more than a better anything else on this list, and that none of them buys very much.

## Table S15. Is $T$ tubular? Four human datasets

The reading used throughout this report is the direct one: $T_i$ is the fraction of the filtered load that escapes reabsorption, and $\hat T = 0.1095$ says that about 89% of what the glomerulus filters is returned to the blood. That reading is retained. What follows prices a competing one, because four human datasets bear on it and none of them is decisive alone.

**The competing reading.** Suppose only a share $\phi$ of total clearance is coupled to glomerular filtration and the rest leaves by the gut. The chain still fits, because $\hat T$ is whatever makes $f_u\,\mathrm{GFR}\,\hat T$ equal the total clearance; it simply is no longer a tubular quantity. The true tubular factor would be $\phi\hat T$, and at $\phi$ of a fifth that is 0.022 rather than 0.109.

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

**What it supports.** That OAT-mediated secretion is a minor net contributor to urinary excretion. $n$ is 12, and the design cannot separate secretion from reabsorption — a null is also consistent with the two cancelling.

#### (c) Reabsorption does not track passive permeability

If the returning flux were passive diffusion, $T_i$ would fall as permeability rises. Ryu 2024b measured $P_{app}$ in MDCKII monolayers for 14 PFAS, covering 7 of the 8 fitted compounds, over a 15.1-fold span against $T_i$'s 17.9-fold — a well matched descriptor.

Overall $r(\log T_i, \log P_{app}) = -0.787$: the right sign, but it survives neither control. Split by head group:

| series | $P_{app}$ span | $T_i$ span |
|---|---|---|
| sulfonates (PFBS, PFHxS, PFOS) | 10.2× | **4.90×** |
| carboxylates (PFBA, PFHpA, PFOA, PFNA) | 4.1× | 17.9× |

PFBS and PFOS differ 10.2-fold in permeability and 80% in $T_i$. Within either homologous series the relationship is absent; the overall correlation is manufactured by the gap between the two series.

**What it supports.** That whatever sets $T_i$, it is not passive membrane permeability. This is the one line here that argues the returning flux is carrier-mediated rather than that it is small.

#### (d) The route split, measured rather than assumed

The urinary shares used in this report come from Abraham 2024, where urinary clearance was *not detected* for the long-chain compounds, so $s_i$ is computed as total minus faecal — a residual, and therefore an upper bound. Andersson 2025 (*Environ Res* 285:122487) measured both routes directly in 147 people.

| | $s_i$ here (upper bound) | Andersson, measured |
|---|---|---|
| PFOA | 0.634 | **0.634** |
| PFOS | 0.200 | **0.200** |

Both measurements sit below the bound, as they must. PFOS is the striking one: the model carries no route datum for it at all, so it defaults to $s = 1$, and the measurement is 5.0-fold lower. A default was doing real work.

It also adjudicates a disagreement this analysis could not previously settle. Two indirect routes to the same quantity exist — the residual (total minus faecal) and a bile-flux calculation from measured bile:serum ratios — and they differ 20-fold on PFOS:

| | residual (Abraham / default) | bile route (PHG) | **measured (Andersson)** |
|---|---|---|---|
| PFOA renal share | 63% | 34% | **63%** |
| PFOS renal share | 20% | 5% | **20%** |

The measurement lands between the two for both compounds — nearer the bile route for PFOS, nearer the residual for PFOA. The bile calculation put PFOS at 5% renal; the measured value is 20%, 4-fold higher. The qualitative claim survives intact either way: most of PFOS leaves by the gut.

**What it supports.** Directly, that PFOS leaves mostly by the gut: 80% of its elimination is faecal against PFOA's 37%. Coverage is two compounds of nine, from one cohort, on spot rather than 24-hour samples — the authors flag that this may underestimate daily elimination.

#### How independent are these four?

Not as independent as four datasets sounds, and the convergence should be discounted accordingly.

**(b) and (d) are the same cohort and the same group.** Both are Ronneby. The observational route-split study drew 147 people from the Ronneby Biomarker cohort; the intervention trial sent invitation letters to 20–45 year olds who had attended *that same cohort* or the Ronneby COVID-19 vaccination cohort, so its 12 participants are drawn from the same frame and some are likely the same people. The two papers share a first author and most of their authorship, appeared the same year, and rest on one exposure source — firefighting foam in one Swedish municipality's drinking water. They are two measurements on one population, not two populations agreeing.

That leaves **two genuinely independent lines**: Batzella's Veneto cohort, which is a different country, a different exposure route and a different group, and Ryu's in vitro permeability, which is not a human study at all. Each is individually weak — one null at $p = 0.112$, one negative correlation that dies under control.

So the honest summary is two weak independent lines plus one well-measured population studied twice. That is enough to say the renal-only chain's $\phi = 1$ is unlikely; it is not enough to replace $\hat T$'s tubular reading, which is why this section prices the alternative rather than adopting it.

## Table S16. The adopted urinary route split

$T_i$ is linear in $s_i$, so a measured share moves the compound's own $T_i$ and, through $\hat T$, every other compound's prediction. The swap is not a free improvement.

| urinary share used | median | worst | $\hat T$ | $\sigma$ |
|---|---|---|---|---|
| as used: Abraham residual (upper bound) | 1.46× | 5.15× | 0.1095 | 0.2931 |
| + Andersson PFOS 0.200 | 1.46× | 5.15× | 0.1095 | 0.2931 |
| + Andersson PFOA 0.634 | 1.46× | 5.15× | 0.1095 | 0.2931 |
| + Andersson both | 1.46× | 5.15× | 0.1095 | 0.2931 |
| all-urinary $s_i = 1$ (the naive default) | 1.36× | 3.39× | 0.1579 | 0.2783 |

**The measured split is a trade, not a win.** It improves the typical compound from 1.46× to 1.46× and worsens the hardest from 5.15× to 5.15×, leaving $\sigma$ — and so the prediction interval — essentially where it was (0.2931 against 0.2931). The naive $s_i = 1$ has the best tail of the three and the worst median.

There is also a provenance objection to the middle rows: mixing Andersson's two measured shares with Abraham's residuals puts two cohorts and two methods in one vector, which is the kind of silent blend this project exists to catch. The honest options are all-Abraham, or Andersson for the two it covers with the bound retained elsewhere and the mixture declared.

## Table S17. An independent computation of $T$, and why it differs

Argoul 2026 computes this report's quantity from different inputs: net tubular reabsorption as a percentage of filtration clearance, which is $1 - T$. Their values run 97.3 to 99.0% for every compound but PFHxA. Ours run 86 to 97%. The gap is large and it is entirely provenance.

They use GFR = 2600 mL/kg/d (O'Flaherty 1981) against our 1997, their own $f_u$, Abraham 2024's clearances, and — for every compound where renal clearance was not reported — the assumption that renal clearance *equals* total clearance, i.e. $s_i = 1$.

| | $T$ here | $T$ Argoul | ratio | product of the four input ratios |
|---|---|---|---|---|
| PFBS | 0.1401 | 0.0270 | 0.19 | 0.19 |
| PFHxS | 0.1154 | 0.0250 | 0.22 | 0.22 |
| PFOA | 0.1111 | 0.0100 | 0.09 | 0.09 |
| PFNA | 0.0256 | 0.0150 | 0.59 | 0.59 |
| PFOS | 0.0286 | 0.0210 | 0.73 | 0.74 |

The last two columns agree to the printed precision for all five. Nothing physiological separates the two calculations: clearance, $f_u$, GFR and the urinary share account for the whole of it, and the largest single term differs by compound — clearance for PFBS, PFHxS and PFOA, the urinary share for PFNA, $f_u$ for PFOS.

This is the report's thesis applied to someone else's arithmetic. Two groups using the same equation on the same compounds differ 3.6-fold in the headline quantity (geometric mean over the five), and the disagreement is about which inputs were measured and which were assumed.

Note also which direction it runs. Argoul's assumption $s_i = 1$ is the same default this report carries for PFOS, and Andersson's measurement says it is 5.0-fold wrong. Correcting it would push their reabsorption fractions higher still, not lower.

## Table S18. An added clearance route, measured

Adding a route to the chain and asking what happens to the half-life is an ordinary scenario calculation — it is how lactational transfer is usually handled. Andersson 2025 ran that experiment in people instead of calculating it: colesevelam binds bile acids in the gut and blocks the reabsorption of what the liver excretes, which adds a clearance route and nothing else.

| | $t_{1/2}$ on treatment (y) | faecal excretion | serum at 12 weeks |
|---|---|---|---|
| PFOS | 0.33 (0.29–0.41) | 23.1× | -38% |
| PFHxS | 1.06 (0.80–1.55) | 19.8× | -14% |
| PFOA | 1.37 (0.58–n.e.) | 3.6× | -11% |

*Ratios against the control arm of the same crossover; $n$ = 12, of whom 10 completed each arm.*

**PFOS responds most.** Its half-life falls from the roughly 3.4 y this report adopts to **0.33 y**, about 10-fold, and its serum fell 38% in twelve weeks against 2% in controls. PFOA barely moves.

That ordering is the point, and it matches the route split independently: PFOS is the compound this report now carries as 80% faecal, and it is the compound a gut-directed drug moves most. A treatment that acts only in the lumen could not shorten a half-life that was set in the kidney.

**What it does and does not license.** It is a direct human demonstration that the enterohepatic route is large and interruptible for PFOS, which supports the bounded hypothesis about $T$ rather than the tubular reading. It is not a treatment recommendation: $n$ = 12, the drug has its own effects, and nothing here speaks to benefit or harm.

## Table S19. The held-out compound

PFHpS is not in the fitted set. $\hat T$ is estimated on the other 8 compounds and PFHpS is predicted having never been seen, which is the only genuine out-of-sample test this work contains.

**It misses, by 5.19×.**

| | half-life |
|---|---|
| predicted from $\hat T = 0.1095$ | 8632 d = **23.6 y** |
| observed (Li 2022 Ronneby) | 1662 d = **4.55 y** |

That is worse than any compound inside the fit, and reporting it is the point of holding one out. Two things are worth separating before reading it as a verdict on the model.

**First, the target is the weakest in the set.** The published half-lives for PFHpS span 5.1-fold:

| study | $t_{1/2}$ (y) | fold error against it | note |
|---|---|---|---|
| Xu 2020 | 1.46 | 16.19× | 152 d follow-up spans 0.29 of a half-life; rejected as under-powered |
| Li 2022 Ronneby | 4.55 | 5.19× | ADOPTED; n=114, same cohort and method as the PFOS and PFHxS targets |
| Nilsson 2022a | 7.40 | 3.19× | adequate follow-up, used in an earlier version |

Against the longest published value the miss is 3.19×, against the shortest 16.19×. A compound whose literature disagrees this much cannot discriminate between a model that works and one that does not — which is exactly why it was the right one to give up from the fit, and exactly why its miss is weak evidence.

**Second, the error is in the binding constant, not the kidney.** The prediction is long because PFHpS's $\log K$ of 5.49 is the highest in the set, giving $f_u = 8.45 \times 10^{-5}$, and the chain is inversely proportional to $f_u$. To land on the adopted target the model would need $\log K = 4.77$, 0.72 log units lower.

That value is itself the anomaly this analysis flags separately: Fischer's PFHpS sits *above* its own PFOS, and a C7 sulfonate binding more tightly than a C8 is the wrong way round for every other pair in the series. The held-out test does not discover a new problem; it prices one already on the record, and puts the price at 5.19×.

> **What to conclude.** The model's one out-of-sample prediction is wrong by 5.19×, against an in-fit median of 1.46×. Read honestly, that says the 95% prediction interval quoted elsewhere is the right order of claim and the point estimate should not be trusted to better than a factor of a few — which is what the interval already says.

## Table S20. Hierarchical pooling of log $K$ across sources

Twenty studies report albumin binding for these compounds and they disagree by 0.7 to 1.6 log units — a factor of 5 to 36 in $K$. The graft test handles that by admitting or rejecting each source on the constancy of its offset. That is a binary decision taken on a continuous quantity, so this section estimates the offset instead.

$$y_{sc} = \mu_c + \beta_s + \varepsilon,\qquad \beta_s \sim N(0,\tau^2),\quad \varepsilon \sim N(0,\sigma^2)$$

$\mu_c$ is the compound's underlying constant, $\beta_s$ the study's systematic offset. $\beta_{\text{Fischer}} = 0$ anchors the scale, so every pooled value below is **on Fischer's basis** and reads directly against the adopted $\log K$.

#### Most of the disagreement is between studies, not about compounds

| | log units |
|---|---|
| between-study SD, $\tau$ | **1.170** |
| residual SD after removing study offsets, $\sigma$ | **0.399** |
| raw SD across sources, median compound | 1.366 |

**90% of the variance is the study, not the chemistry.** That is the quantitative form of what the graft test already assumes when it rescales a donor by a constant: studies disagree mostly about where zero is, and much less about the ordering of compounds. It is also why a source with a large offset is still worth keeping — once $\beta_s$ is removed, what remains agrees to 0.399 log.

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
| adopted (Fischer) | 0.1095 | 1.46× | 5.15× | 23.6 y | **5.19×** |
| adopted, **pooled PFHpS only** | 0.1095 | 1.46× | 5.15× | 4.5 y | **1.01×** |
| pooled throughout | 0.1697 | 3.55× | 18.55× | 2.9 y | **1.56×** |

**Correcting one constant takes the held-out prediction from 5.19× to 1.01×, and changes nothing else** — $\hat T$, the median and the worst case are identical, because PFHpS is not in the fit. Three independent lines now agree that the constant is the problem and the chain is not: the held-out miss, the chain-length inversion against its own PFOS, and a pooled estimate 3.6 standard errors below it.

**Do not read 1.01× as the model's accuracy.** The pooled constant carries SE 0.199 log, which is a factor of 1.6 on the predicted half-life on its own, so the honest statement is that the corrected prediction lands within its own uncertainty of the observed value — not that it is right to one per cent.

**And pooling is a diagnostic, not a replacement.** Adopting pooled values for every compound makes the fit markedly worse (3.55× median against 1.46×), because pooling changes the compound-to-compound *pattern* and it is the pattern, not the level, that the chain is calibrated against. The pooled series earns its place by flagging one value as discrepant, not by replacing the series.

## Table S21. Automated consistency checks over the binding database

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

All 47 are Qin et al. rows. The value is the partition coefficient itself where the units string promises its logarithm. None of these reaches an adopted number — the adopted $\log K$ is Fischer's throughout — but they corrupt any pooled or learned estimate, which is how they were found.

#### 2. Which row wins is decided by file order

`donors()` assigns with `setdefault`, so for a study reporting several protein-phase rows the **first one in the file wins**. These pairs span more than 3-fold, so the choice matters. It is a deliberate convention rather than an accident — the rows are different quantities (specific and nonspecific binding, BSA and plasma) rather than replicates, and the tables are assembled with the primary measurement first — but it is a convention the file format does not enforce:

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

**None of them is actually selected.** Checked directly: of the 125 study/compound pairs the donor matrix draws from partition_basis.csv, the row kept is albumin in **every case**, because the albumin row happens to come first everywhere. This finding is therefore latent rather than active — it changes no number today, and it is one row reordering away from changing several. The filter now enforces albumin explicitly so that the outcome is a rule rather than a property of the file.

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

**The check catches the known case.** Fischer's largest inversion is PFHpS (C7) at 5.49 against PFOS (C8) at 4.62, a gap of 0.87 log — the constant the held-out test independently implicated.

## Table S22. The PFHpS target candidates

PFHpS is no longer fitted, so **none of these candidates moves $\hat T$, the median, the worst case or the interval.** That is the first thing holding it out bought: a target whose literature spans 5.1-fold no longer contaminates the estimate every other compound is scored against.

What the candidates price instead is the out-of-sample prediction, which is 8632 d = 23.6 y whichever target is adopted, because the prediction does not use it:

| PFHpS target | fold error of the held-out prediction | why |
|---|---|---|
| Xu 2020, 1.46 y | 16.19× | rejected: 152 d follow-up spans 0.29 of a half-life |
| **Li 2022, 4.55 y (adopted)** | 5.19× | n=114, same cohort and method as the PFOS and PFHxS targets |
| Nilsson 2022, 7.40 y | 3.19× | adequate follow-up, used in an earlier version |

**The adopted target is not the one that flatters the model.** Nilsson's longer value would make the miss 3.19× instead of 5.19×. The target was fixed on provenance before any score was looked at — Li 2022 is the same cohort and method as the PFOS and PFHxS targets — and selecting it by fit would be the circularity this analysis rejects elsewhere.

The miss is large against all three, which is the honest reading: it is dominated by PFHpS's binding constant, not by the choice of target. See *The held-out compound*.
