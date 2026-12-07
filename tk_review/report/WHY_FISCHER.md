# Why Fischer 2024, when the collection holds twenty studies?

The curated albumin table holds **288 rows from 20 studies**. Thirteen report human albumin for at least one in-scope compound and three cover essentially the whole scope. The single-source decision is therefore a real choice, not a shortage, and it is not made on coverage.

Every test below is **intrinsic to the candidate study**. None asks whether a study agrees with Fischer, because that would assume the answer.


## 1. Coverage does not select Fischer — it argues against it

| study | compounds reported | of the 14 in scope | missing in scope |
|---|---|---|---|
| Chen 2025 | 60 | 14 | none |
| Li 2021 | 25 | 14 | none |
| **Fischer 2024** | 28 | 13 | PFBA |
| Gao 2019 | 14 | 10 | PFPeS, PFHpS, PFNS, PFDS |
| Starnes 2025 | 19 | 10 | PFPeS, PFHpS, PFNS, PFDS |
| Hebert 2010 | 9 | 8 | PFBA, PFPeA, PFPeS, PFHpS, PFNS, PFDS |
| Starnes 2024 | 7 | 5 | PFPeA, PFHpA, PFNA, PFDA, PFPeS, PFHxS, PFHpS, PFNS, PFDS |

**Chen 2025 and Li 2021 each cover all 14; Fischer covers 13**, missing PFBA. On coverage alone Fischer loses. Something else has to be doing the work.


## 2. The decisive test: can the scale span the half-lives?

From equations (1) and (2), $t_{1/2} = \ln 2\, V_d / (f_u\,\mathrm{GFR}\,T)$ with **one shared** $\hat T$. So at fixed $V_d$, the $f_u$ series must span the observed half-life range or no value of $\hat T$ can reach both ends: $\hat T$ multiplies every compound equally and cannot stretch a compressed scale.

In-scope observed half-lives run 3 d (PFBA) to 1969 d (PFHxS), a **656-fold range**.

| study | n in scope | log $K$ min | max | span | implied $f_u$ span | can it reach 656×? |
|---|---|---|---|---|---|---|
| Chen 2025 | 14 | 2.25 | 4.20 | 1.95 | 79× | no — short by 8× |
| **Fischer 2024** | 13 | 2.16 | 5.49 | 3.33 | **1811×** | **yes** |
| Gao 2019 | 10 | 1.55 | 2.60 | 1.04 | 7× | no — short by 96× |
| Hebert 2010 | 8 | 1.99 | 2.97 | 0.98 | 8× | no — short by 84× |
| Li 2021 | 14 | 2.27 | 3.71 | 1.43 | 24× | no — short by 28× |
| Starnes 2024 | 5 | 0.76 | 1.34 | 0.58 | 2× | no — short by 435× |
| Starnes 2025 | 10 | 0.77 | 1.53 | 0.76 | 2× | no — short by 348× |

**Only Fischer's scale can carry the observed range.** Chen 2025 spans 79-fold and Li 2021 24-fold against the 656-fold needed; Starnes 2025 spans 2-fold. This is arithmetic, not a preference: a model built on Li's scale is short by a factor of 28 before any parameter is fitted, and the only free parameter cannot help, because it scales all compounds together.

That is the same cancellation property that makes a constant offset harmless. It cuts both ways: $\hat T$ absorbs any uniform error in the scale, and for exactly that reason it can repair no error in the scale's *shape*.

**A caveat on this test, established by running it.** A short span is a *necessary* condition for failure, not a sufficient one: a compressed scale only costs accuracy on the compounds that need the far end of it. The direct head-to-head in `SOURCE_HEADTOHEAD` fits all three scales through the identical model and finds Chen's worst case within 11 per cent of Fischer's on the seven compounds all three report — much closer than the 8× span shortfall implies. The gap opens only when PFBA is included, because PFBA's half-life is 15× shorter than anything else in the set and is the one compound that uses the far end of the scale. **The dynamic-range argument is therefore largely an argument about PFBA, and is stated that way here.**


## 3. Why the other scales are compressed: loading

Albumin carries one high-affinity PFAS site and several weaker ones. Load it near 1:1 or above and the strong site saturates, so the fitted constant becomes an average dominated by low-affinity sites — which discriminate much less between compounds. Compression is the predicted consequence, and it is what the collection shows.

A highly exposed human population carries roughly 1 µM PFOA against 576 µM albumin, a ligand:protein ratio near **0.0017**.

| study | median ligand:protein | × physiological | log $K$ span | implied $f_u$ span |
|---|---|---|---|---|
| **Fischer 2024** | 0.004 | 2× | 3.33 | 1811× |
| Li 2021 | 0.1 | 58× | 1.43 | 24× |
| Chen 2025 | 2 | 1153× | 1.95 | 79× |
| Gao 2019 | 2 | 1153× | 1.04 | 7× |
| Starnes 2024 | 23.08 | 13298× | 0.58 | 2× |
| Hebert 2010 | 60 | 34576× | 0.98 | 8× |

Across the 6 studies that state a loading ratio, the correlation between log loading and log $K$ span is **Pearson -0.85, Spearman -0.86**, a slope of **-0.55 log of span lost per decade of loading**. The mechanism predicts the sign and the data give it.

**Fischer is the only candidate measured at physiological loading** — 2× physiological, against 58× for the next closest (Li 2021) and 34576× for Hebert 2010. A binding constant measured at a thousand times physiological loading is not the quantity equation (3) needs; it is a different, flatter quantity that happens to share a name.


## 4. Internal consistency within homologous series

Within the PFCAs and within the PFSAs, affinity should rise with chain length over this range. An inversion is a study disagreeing with itself, and needs no external reference to detect.

A flat scale cannot invert much, so the count is only meaningful beside the span: the last column reports inversions per log of span, which is what separates a consistent scale from a featureless one.

| study | PFCA n | PFCA inv | PFSA n | PFSA inv | total | span | inv per log span |
|---|---|---|---|---|---|---|---|
| Gao 2019 | 7 | 0 | 3 | 0 | 0 | 1.04 | **0.00** |
| Starnes 2024 | 3 | 0 | 2 | 0 | 0 | 0.58 | **0.00** |
| **Fischer 2024** | 6 | 0 | 7 | 1 | 1 | 3.33 | 0.30 |
| Hebert 2010 | 5 | 0 | 3 | 1 | 1 | 0.98 | 1.02 |
| Chen 2025 | 7 | 1 | 7 | 3 | 4 | 1.95 | 2.05 |
| Starnes 2025 | 7 | 2 | 3 | 0 | 2 | 0.76 | 2.62 |
| Li 2021 | 7 | 2 | 7 | 2 | 4 | 1.43 | 2.80 |

Gao and Starnes 2024 post zero inversions on raw count, but their scales span
only 1.04 and 0.58 log — there is barely anything to invert. Per log of span
**Fischer is the most consistent series in the collection**, and its one
inversion is the PFHpS→PFOS step flagged elsewhere: a real defect, and the
only one.

Chen 2025 and Li 2021, the two full-coverage candidates, post four inversions
each. A scale that disagrees with itself four times about whether a longer
chain binds more tightly cannot be relied on to order half-lives.


## 5. The paired-species check, which licenses the one graft

Fischer measured **both** bovine and human albumin on the same platform — the only candidate that publishes the paired comparison. Over the 27 compounds reported in both, bovine minus human is a median of +0.02 log (1.05×).

**There is no systematic species difference**, and that is what licenses grafting Allendorf's bovine PFBA onto a human scale at all. Without this check the graft would rest on an assumption; with it, it rests on a paired measurement.

But the agreement is not tight per compound, and the two loosest compounds in the whole set are **both in the fitted eight**:

| PFAS | human | bovine | bovine − human | in the fitted set |
|---|---|---|---|---|
| PFBS | 3.26 | 2.28 | **-0.98** | **yes** |
| PFHpS | 5.49 | 4.88 | **-0.61** | **yes** |
| 5:3 FTCA | 3.48 | 2.90 | **-0.58** | — |

Over the 12 in-scope compounds the paired offset has a median of -0.07 log but a spread of **1.13 log** — a 10-fold species disagreement on PFBS, inside one laboratory on one platform. Drop PFBS and the spread falls to 0.76 log.

**So this check supports the graft in aggregate and warns against trusting any single cross-species value.** It is also the second independent sign that PFHpS is the weak point: PFHpS is both the one inversion in Fischer's own series and the second-largest species discrepancy in it. Two different internal tests single out the same compound.


## 6. What the choice costs, stated plainly

- **PFBA has to be borrowed.** Fischer does not report it, so its log $K$ comes from Allendorf 2019 through the graft, and the graft is only admissible once C11 is out of scope.

- **Fischer's PFHpS is probably wrong.** log $K$ 5.49 exceeds every longer sulfonate and other human reports span 2.81 to 3.95. It is the compound with the largest fitted $T_i$, and those two facts are the same fact.

- **A single source cannot be cross-validated per compound.** The defence is that the alternative is worse: splicing studies whose scales differ in shape, not just in offset, injects the shape difference into the predictions, and $\hat T$ cannot remove it.


**The decision is therefore: one scale, chosen for loading and dynamic range rather than coverage, with the one missing compound grafted from the single donor that passes the constant-offset test, and the one suspect value flagged rather than adjusted.**

