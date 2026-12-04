# Supplementary Material

**One measured albumin binding constant predicts human PFAS elimination half-life better than any structural descriptor**

Souvik Dey — Office of Environmental Health Hazard Assessment, California EPA

*Every table here is generated directly from the executable notebook released with this paper (`scripts/build_si_tables.py`). No value is transcribed by hand.*


---


## Table S1. The eight fitted compounds: every input and its source

$f_u^{\mathrm{bind}}$ is derived from the albumin binding constant by $f_u = 1/(1+K_D[\mathrm{Alb}])$ at $[\mathrm{Alb}] = 0.0383$ kg/L. $f_u^{\mathrm{meas}}$ is the directly measured plasma unbound fraction (Ryu et al. 2024), used only in model M2. $T_i$ is the compound-specific tubular term of equation (5); the fold error is leave-one-out under M1.

| PFAS | nC | class | $t_{1/2}$ (d) | half-life source | $V_d$ (mL/kg) | $V_d$ basis | log $K$ | $f_u^{\mathrm{bind}}$ | $f_u^{\mathrm{meas}}$ | $CL$ (mL/kg·d) | $s_i$ | $T_i$ | M1 fold |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| PFBA | 4 | PFCA | 3.0 | Chang 2008 PFBA workers | 170 | PFCA class default (C8-calibrated) | 2.33 | 0.108833 | 0.229000 | 39.2783 | 1.00 | 0.1808 | 1.24× |
| PFBS | 4 | PFSA | 43.8 | Xu 2020 Arvidsjaur airport | 250 | primate surrogate | 3.26 | 0.014145 | 0.036500 | 3.9563 | 1.00 | 0.1401 | 1.08× |
| PFHxS | 6 | PFSA | 1968.7 | Batzella 2024 Veneto | 290 | fitted, human population | 4.77 | 0.000443 | 0.000695 | 0.1021 | 1.00 | 0.1154 | 1.35× |
| PFHpA | 7 | PFCA | 62.1 | Xu 2020 Arvidsjaur airport | 170 | calibrated for PFOA, applied to PFHpA by convention | 4.10 | 0.002070 | 0.004450 | 1.8975 | 1.00 | 0.4592 | 3.60× |
| PFHpS | 7 | PFSA | 2702.8 **(weak)** | Nilsson 2022a Australian firefighters | 230 | PFSA class default | 5.49 | 0.000084 | — | 0.0590 | 1.00 | 0.3497 | 2.64× |
| PFOA | 8 | PFCA | 986.2 | Li 2017e / Li 2018c | 430 | fitted, human population | 4.48 | 0.000864 | 0.002450 | 0.3022 | 0.83 | 0.1460 | 1.17× |
| PFOS | 8 | PFSA | 1241.8 | Li 2018c | 320 | fitted, human population | 4.62 | 0.000626 | 0.000753 | 0.1786 | 1.00 | 0.1429 | 1.05× |
| PFNA | 9 | PFCA | 1285.7 | Yu 2021 New Jersey | 190 | fitted, human population | 4.49 | 0.000844 | 0.001870 | 0.1024 | 0.42 | 0.0256 | 3.17× |

$\hat T$ = 0.1496 (95% CI 0.083–0.269). Median leave-one-out fold error 1.29×, worst 3.60×.


## Table S2. Unbound fractions for compounds with binding data but no applicable class volume

Fluorotelomer sulfonates and carboxylates, sulfonamides and ether acids are neither PFCA nor PFSA, so no class $V_d$ applies and no half-life can be predicted. The unbound fraction is the quantity this analysis can supply for them, and it is the input a PBPK model would need. Derived from Fischer et al. (2024) at $[\mathrm{Alb}] = 0.0383$ kg/L.

| compound | log $K$ | $f_u$ | | compound | log $K$ | $f_u$ |
|---|---|---|---|---|---|---|
| 10:2 FtS | 4.68 | 0.000545 |  | N-EtFOSAA | 4.23 | 0.001535 |
| FDSA | 4.64 | 0.000598 |  | ADONA | 3.98 | 0.002727 |
| 8:2 FtS | 4.39 | 0.001063 |  | 7:3 FTCA | 3.59 | 0.006666 |
| FOSA | 4.34 | 0.001192 |  | 5:3 FTCA | 3.48 | 0.008572 |
| FOSAA | 4.31 | 0.001277 |  | 6:2 FtS | 3.35 | 0.011528 |
| N-MeFOSAA | 4.27 | 0.001400 |  | | | |

11 compounds. Fischer et al. (2024) covers 28 PFAS in all: eight are fitted (Table S1), ten are predicted (Table 4 of the main text), and these 11 have binding data only.


## Table S3. Every model scored, leave-one-out

The full version of Figure 1. Ordered by number of fitted parameters, then by median. *Requires* states what must be in hand to apply the model to a new compound — the column that matters in practice.

| model | fitted | median | worst | requires |
|---|---|---|---|---|
| M0 | 0 | 6.4× | 16.5× | log $K$, $V_d$ |
| NULL | 0 | 7.3× | 194.2× | nothing |
| **M1** | 1 | **1.3×** | 3.6× | log $K$, $V_d$ |
| M2 | 1 | 1.4× | 4.0× | measured $f_u$, $V_d$ |
| M3 | 2 | 1.4× | 3.7× | log $K$, $V_d$ |
| QK1 | 2 | 1.9× | 4.8× | log $K$ |
| QS1 | 2 | 6.0× | 33.3× | structure |
| QK2 | 3 | 2.1× | 5.6× | log $K$ |
| QK3 | 3 | 2.3× | 5.4× | log $K$ |
| QS2 | 3 | 2.4× | 10.8× | structure |
| QS3 | 3 | 6.0× | 45.6× | structure |
| QK4 | 4 | 2.8× | 6.8× | log $K$ |
| QS4 | 4 | 2.9× | 8.6× | structure |


## Table S4. Graft audit of every half-life source

A donor source may contribute values to the target series only if its offset from that series is **constant** across the compounds both cover, because a constant offset is a calibration difference that rescaling removes exactly, whereas a varying offset is a disagreement about the compounds themselves. *Spread* is max − min of the per-compound $\log_{10}$ offset; the threshold is 0.25 log (a factor of 1.8). Studies covering fewer than two of the eight are omitted.

| source | n | median offset | spread | verdict |
|---|---|---|---|---|
| Delaere 2025 SAMFS voluntary treatment programme | 2 | -0.05 | 0.01 | **passes** |
| Olsen 2007 retired 3M workers (exposure audit) | 3 | +0.20 | 0.05 | **passes** |
| Rosato 2024 meta-analysis (narrative pooled values) | 3 | +0.00 | 0.15 | **passes** |
| Nilsson 2022a Australian firefighters (background audit) | 3 | +0.10 | 0.21 | **passes** |
| Lyu 2026 Tokyo Tama | 3 | +0.02 | 0.39 | fails — not a common scale |
| Batzella 2024 Veneto | 2 | +0.13 | 0.42 | fails — not a common scale |
| Abraham 2024 controlled oral dose (n=1) | 7 | +0.06 | 0.47 | fails — not a common scale |
| Xu 2020 Arvidsjaur airport | 4 | -0.37 | 0.50 | fails — not a common scale |
| Zhang 2013 (primary-source correction) | 4 | +0.44 | 0.79 | fails — not a common scale |

**Per-compound offsets** ($\log_{10}$ donor ÷ adopted):

| source | PFBA | PFBS | PFHxS | PFHpA | PFHpS | PFOA | PFOS | PFNA |
|---|---|---|---|---|---|---|---|---|
| Delaere 2025 SAMFS voluntary treatment programme | — | — | -0.05 | — | — | — | -0.06 | — |
| Olsen 2007 retired 3M workers (exposure audit) | — | — | +0.20 | — | — | +0.15 | +0.20 | — |
| Rosato 2024 meta-analysis (narrative pooled values) | — | — | -0.01 | — | — | +0.00 | +0.14 | — |
| Nilsson 2022a Australian firefighters (background audit) | — | — | +0.10 | — | — | +0.07 | +0.28 | — |
| Lyu 2026 Tokyo Tama | — | — | +0.02 | — | — | +0.41 | +0.02 | — |
| Batzella 2024 Veneto | — | — | — | — | — | -0.08 | +0.34 | — |
| Abraham 2024 controlled oral dose (n=1) | +0.14 | +0.06 | -0.08 | +0.39 | — | +0.31 | -0.01 | +0.01 |
| Xu 2020 Arvidsjaur airport | — | — | -0.28 | — | -0.72 | -0.22 | -0.46 | — |
| Zhang 2013 (primary-source correction) | — | — | +0.39 | +0.73 | — | -0.06 | +0.48 | — |

**Two of our own target sources fail this test.** Xu 2020 (the source of the PFBS and PFHpA targets) has a spread of 0.50; its PFBS and PFHpA survive on the resolvability argument — a 152-day follow-up resolves those two half-lives and not the others — which defends two values, not the series. Batzella 2024 (PFHxS) has a spread of 0.42 on two compounds; its PFOS is 7.45 y against the 3.4 y adopted here. Neither source is rescaled; both are used only as the targets they are, and both are flagged.

**What passes sets a floor on achievable accuracy.** The sources that pass still disagree among themselves by 0.15–0.2 log (1.4–1.6×). No model fitted to a target set assembled from mutually uncalibrated sources can claim better than that.


## Table S5. Every input that is not a binding constant

| quantity | value | source | why this one |
|---|---|---|---|
| GFR | 1997 mL/kg·d | Abraham 2024 volunteer | his own creatinine clearance, 113.7 mL/min at 82 kg, measured twice |
| plasma albumin | 0.0383 kg/L | physiological, 38.3 g/L | the concentration at which $f_u = 1/(1+K_D[\mathrm{Alb}])$ is evaluated |
| albumin MW | 66,463 g/mol | human serum albumin | only used for the $K \leftrightarrow K_D$ bridge |
| binding sites $n$ | 1 | assumed | cancels from the model: $f_u \propto 1/n$ and $T \propto n$ |
| $V_d$, 4 compounds | 190–430 mL/kg | Chiu 2022 | Bayesian hierarchical fit over 13 human serum-decay studies |
| $V_d$, PFCA default | 170 mL/kg | Thompson 2010 | calibrated for PFOA; the only class value available |
| $V_d$, PFSA default | 230 mL/kg | Thompson 2010 / Zhang 2013 | sulfonate counterpart of the 170 |
| $V_d$, PFBS | 250 mL/kg | EPA 2021 (macaque) | no human value exists; EPA adopted the monkey explicitly |
| $t_{1/2}$, 8 compounds | 3–2703 d | 6 studies, PHG criteria | observed serum decay, not derived; see Table S4 |
| urinary share | 0.83 PFOA, 0.42 PFNA | Abraham 2024, n=1 | the only per-compound route split measured in humans |
| bile : serum | 0.21–0.25 PFOA, 0.60 PFOS | Harada 2007, Fujii 2015 | the only human bile measurements; the ratios agree, the clearances do not |
| bile flux | 5 mL/kg·d | Davies and Morris 1993 | physiological constant, used by OEHHA in the same formula |
| biliary reabsorbed $f_b$ | 0.90 | OEHHA PHG §4.9 | set equal to oral absorption efficiency |
| renal $CL$, 4 compounds | 0.029–0.088 mL/kg·d | OEHHA, EPA, EFSA, NHDES | from paired urine and serum: needs no dose, $V_d$ or half-life |
| selected $CL$, PFOA/PFOS | 0.28 / 0.39 mL/kg·d | OEHHA PHG Table 4.9.3 | an external **check**, not an input |
| chain-length scope | C4–C10 | scope decision | straight-chain PFCA and PFSA; 14 compounds, 8 with a half-life |
| $\sigma$ of $\log_{10} T$ | 0.305 log | leave-one-out | with $t_7$ and $(1+1/n)$ gives the 95% interval, a factor of 5.8 |

**Three quantities are deliberately *not* inputs.** Abraham's half-lives and his $V_d$ (his series fails the scale test at 0.47 and 0.37 log; only his GFR and route split are used, and the route split is a ratio so his scale cancels from it). OEHHA's selected clearances (held back as an external check: PFOA corroborates at 1.08×, PFOS disagrees at 2.18×, both reported). Any animal value, except where an agency adopted one for humans and said so — PFBS, macaque — which is flagged in Table S1.


## Table S6. External checks published after the targets were set

Neither source could have informed the target choice. Both are graft-tested on the same criterion as Table S4.


**Li et al. 2022** — Ronneby, n=114, up to ten samples 2014–2018, dated cessation, linear mixed models

| PFAS | reported (d) | adopted (d) | ratio | log offset |
|---|---|---|---|---|
| PFOA | 902 | 986 | 0.91× | -0.039 |
| PFOS | 997 | 1242 | 0.80× | -0.095 |
| PFHxS | 1651 | 1969 | 0.84× | -0.076 |
| PFHpS | 1662 | 2703 | 0.61× | -0.211 |
| | | | **spread** | **0.173 — passes** |

**Passes.** The three strong targets agree to within 0.057 log — a 1.14× spread across three independently chosen sources. PFHpS, the target already flagged weak, is the entire deviation at 1.63×.


**Lyu et al. 2026** — Tama, western Tokyo, n=17 women aged 53–83, paired 2020/2023 draws, background-subtracted

| PFAS | reported (d) | adopted (d) | ratio | log offset |
|---|---|---|---|---|
| PFOA | 1863 | 986 | 1.89× | +0.276 |
| PFOS | 986 | 1242 | 0.79× | -0.100 |
| PFHxS | 2045 | 1969 | 1.04× | +0.017 |
| | | | **spread** | **0.376 — fails** |

**Fails**, driven entirely by PFOA. Cannot move a target, but corroborates PFHxS at 1.04× — and PFHxS is the target whose source fails the graft test as a donor.


**Sensitivity to the PFHpS target.** Li 2022 gives 4.55 y where the adopted source gives 7.40 y. Adopting Li 2022 leaves the median unchanged but worsens the tail and widens the prediction interval:

| PFHpS target | $\hat T$ | median | worst | 95% interval |
|---|---|---|---|---|
| Nilsson 2022, 7.40 y (adopted) | 0.1496 | 1.29× | 3.60× | ×/÷ 5.8 |
| Li 2022, 4.55 y | 0.1589 | 1.30× | 4.29× | ×/÷ 7.5 |

The swap is **not** rejected because it fits worse — selecting the target a model predicts better is the circularity this analysis rejects elsewhere. The adopted value is retained for continuity with the released data, the compound is flagged, and both are reported. A reader who prefers Li 2022 should read every interval in the main text as ×/÷ 7.5.

