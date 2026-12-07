# Fischer vs Chen vs Li, head to head

One model, one set of targets, one set of volumes. **The only thing that changes between the three columns is which study supplies log $K$.** Model M1: $f_u = 1/(1+K[\mathrm{Alb}])$, then $t_{1/2} = \ln 2\,V_d/(f_u\,\mathrm{GFR}\,\hat T)$ with a single $\hat T$ fitted on the other compounds (leave-one-out), so no compound helps predict itself.

Because $\hat T$ is one shared number, the fold error of this model is exactly $T_i/(s_i\hat T)$ — the ratio of a compound's own tubular term to the pooled one. $V_d$, GFR and the absolute scale of $f_u$ all cancel. **So these columns measure one thing: how nearly constant each study's log $K$ makes $T_i$ across compounds.**


## Set A — only the compounds all three studies report

PFBA is excluded: Fischer does not report it.

Observed half-lives over this set span **45-fold** (44 d to 1969 d), which is what the $f_u$ series has to encode.


**The input: log $K$ and the $f_u$ it implies.**

| PFAS | log $K$ F | log $K$ C | log $K$ L | $f_u$ Fischer | $f_u$ Chen | $f_u$ Li |
|---|---|---|---|---|---|---|
| PFBS | 3.26 | 2.98 | 2.78 | 0.014145 | 0.026375 | 0.041532 |
| PFHxS | 4.77 | 4.06 | 3.17 | 0.000443 | 0.002269 | 0.017543 |
| PFHpA | 4.10 | 3.38 | 3.71 | 0.002070 | 0.010645 | 0.005124 |
| PFHpS | 5.49 | 3.95 | 2.81 | 0.000084 | 0.002908 | 0.038867 |
| PFOA | 4.48 | 3.77 | 3.22 | 0.000864 | 0.004445 | 0.015384 |
| PFOS | 4.62 | 4.20 | 2.92 | 0.000626 | 0.001630 | 0.030367 |
| PFNA | 4.49 | 3.60 | 3.54 | 0.000844 | 0.006471 | 0.007440 |
| **span** | | | | **167×** | **16×** | **8×** |

**The output: predicted half-life, per compound.**

| PFAS | observed | Fischer | Chen | Li |
|---|---|---|---|---|
| PFBS | 44 d | 39 d | 139 d | 348 d |
| PFHxS | 1969 d | 1384 d | 1538 d | 600 d |
| PFHpA | 62 d | 219 d | 242 d | 2405 d |
| PFHpS | 1662 d | 7513 d | 904 d | 186 d |
| PFOA | 986 d | 1095 d | 1210 d | 1205 d |
| PFOS | 1242 d | 1121 d | 2741 d | 383 d |
| PFNA | 1286 d | 370 d | 257 d | 926 d |

**Fold error, per compound.** Best of the three starred.

| PFAS | observed | Fischer 2024 | Chen 2025 | Li 2021 |
|---|---|---|---|---|
| PFBS | 44 d | **1.1×** \* | 3.2× | 7.9× |
| PFHxS | 1969 d | 1.4× | **1.3×** \* | 3.3× |
| PFHpA | 62 d | **3.5×** \* | 3.9× | 38.7× |
| PFHpS | 1662 d | 4.5× | **1.8×** \* | 8.9× |
| PFOA | 986 d | **1.1×** \* | 1.2× | 1.2× |
| PFOS | 1242 d | **1.1×** \* | 2.2× | 3.2× |
| PFNA | 1286 d | 3.5× | 5.0× | **1.4×** \* |
| | | | | |
| **median** | | 1.4× | 2.2× | 3.3× |
| **worst** | | 4.5× | 5.0× | 38.7× |
| **geometric mean** | | 2.0× | 2.3× | 4.7× |
| **$\hat T$** | | 0.1561 | 0.0278 | 0.0081 |
| **$T_i$ spread** | | 1.35 log | 1.43 log | 2.18 log |

Fischer is the best of the three on **4 of the 7 compounds**, Chen on 2, Li on 1.


## Set B — all eight fitted compounds, each study using its own PFBA

Fischer's PFBA comes from the Allendorf graft (log $K$ 2.33); Chen and Li report their own (2.25 and 2.27). This is the comparison that matters for the paper, since the model is fitted on eight.

Observed half-lives over this set span **656-fold** (3 d to 1969 d), which is what the $f_u$ series has to encode.


**The input: log $K$ and the $f_u$ it implies.**

| PFAS | log $K$ F | log $K$ C | log $K$ L | $f_u$ Fischer | $f_u$ Chen | $f_u$ Li |
|---|---|---|---|---|---|---|
| PFBA | 2.33 | 2.25 | 2.27 | 0.108833 | 0.128285 | 0.121984 |
| PFBS | 3.26 | 2.98 | 2.78 | 0.014145 | 0.026375 | 0.041532 |
| PFHxS | 4.77 | 4.06 | 3.17 | 0.000443 | 0.002269 | 0.017543 |
| PFHpA | 4.10 | 3.38 | 3.71 | 0.002070 | 0.010645 | 0.005124 |
| PFHpS | 5.49 | 3.95 | 2.81 | 0.000084 | 0.002908 | 0.038867 |
| PFOA | 4.48 | 3.77 | 3.22 | 0.000864 | 0.004445 | 0.015384 |
| PFOS | 4.62 | 4.20 | 2.92 | 0.000626 | 0.001630 | 0.030367 |
| PFNA | 4.49 | 3.60 | 3.54 | 0.000844 | 0.006471 | 0.007440 |
| **span** | | | | **1288×** | **79×** | **24×** |

**The output: predicted half-life, per compound.**

| PFAS | observed | Fischer | Chen | Li |
|---|---|---|---|---|
| PFBA | 3 d | 3 d | 17 d | 60 d |
| PFBS | 44 d | 38 d | 107 d | 217 d |
| PFHxS | 1969 d | 1365 d | 1212 d | 401 d |
| PFHpA | 62 d | 209 d | 184 d | 1455 d |
| PFHpS | 1662 d | 7134 d | 717 d | 127 d |
| PFOA | 986 d | 1074 d | 948 d | 785 d |
| PFOS | 1242 d | 1100 d | 2114 d | 256 d |
| PFNA | 1286 d | 379 d | 212 d | 619 d |

**Fold error, per compound.** Best of the three starred.

| PFAS | observed | Fischer 2024 | Chen 2025 | Li 2021 |
|---|---|---|---|---|
| PFBA | 3 d | **1.2×** \* | 5.5× | 20.0× |
| PFBS | 44 d | **1.2×** \* | 2.4× | 5.0× |
| PFHxS | 1969 d | **1.4×** \* | 1.6× | 4.9× |
| PFHpA | 62 d | 3.4× | **3.0×** \* | 23.4× |
| PFHpS | 1662 d | 4.3× | **2.3×** \* | 13.1× |
| PFOA | 986 d | 1.1× | **1.0×** \* | 1.3× |
| PFOS | 1242 d | **1.1×** \* | 1.7× | 4.9× |
| PFNA | 1286 d | 3.4× | 6.1× | **2.1×** \* |
| | | | | |
| **median** | | 1.3× | 2.4× | 4.9× |
| **worst** | | 4.3× | 6.1× | 23.4× |
| **geometric mean** | | 1.8× | 2.5× | 6.1× |
| **$\hat T$** | | 0.1589 | 0.0345 | 0.0117 |
| **$T_i$ spread** | | 1.35 log | 1.66 log | 2.18 log |

Fischer is the best of the three on **4 of the 8 compounds**, Chen on 3, Li on 1.


## Reading it


**1. Fischer wins, but Chen is closer than the dynamic-range argument
predicts.** On set A the medians are 1.4×, 2.2× and 3.3×, and the worst
cases 4.5×, 5.0× and 38.7×. Chen's worst case is within 11% of
Fischer's. The earlier claim that Chen's scale is "short by 8×" describes
its *span*, and a short span is not the same thing as a bad prediction when
the compounds being predicted do not use the full span.

**2. The gap widens once PFBA is in.** On set B, Fischer 1.3×/4.3× against
Chen 2.4×/6.1× and Li 4.9×/23.4×. PFBA alone goes from 1.2× (Fischer) to
5.5× (Chen) and 20.0× (Li). PFBA is the shortest half-life in the set by a
factor of 15, so it is the compound that needs the far end of the scale, and
it is exactly where a compressed scale fails. **The dynamic-range argument is
really an argument about PFBA**, and it should be stated that way rather than
as a general claim.

**3. Li fails in a way that is not about scale at all.** Its PFHpA error
(39×) comes from giving PFHpA a *higher* log $K$ than PFHxS, PFOS and
PFHpS — a chain-length inversion. An inverted scale cannot be rescued by any
$\hat T$, and Li's $T_i$ spread (2.18 log against Fischer's 1.35) is the
direct measure of that.

**4. Chen beats Fischer on PFHpS, and that is informative rather than
embarrassing.** Chen gives PFHpS log $K$ 3.95 against Fischer's 5.49, and
predicts it to 1.8× against Fischer's 4.5×. This is the fourth independent
sign that **Fischer's PFHpS is the wrong number**: it breaks Fischer's own
chain-length progression, it is Fischer's second-largest bovine/human
discrepancy, it carries the largest fitted $T_i$, and a competing study with
a lower value predicts the half-life better. Fischer is the better scale and
PFHpS is its worst entry; both things are true.

**5. What this does not show.** All three columns are fitted and scored on
the same compounds, so this compares scale *shape*, not out-of-sample skill.
A study can only be judged this way where half-lives exist, which is seven or
eight compounds — the same small-$n$ limit that governs everything else in
this analysis.

