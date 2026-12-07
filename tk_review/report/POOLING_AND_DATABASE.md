# One source or the whole database? And what is the database for?

Three questions, answered in order: does pooling beat the best single source; what does collecting twenty studies buy if only one is used; and is the distribution of values useful for anything.


## 1. Pooling is worse than the best single source — every way of doing it

Same model throughout (M1, leave-one-out, one fitted $\hat T$); only the log $K$ scale changes.

| scale | n | median | worst | geomean | $f_u$ span |
|---|---|---|---|---|---|
| **Fischer only** (PFBA grafted) | 8 | 1.30× | 4.29× | 1.81× | 1288× |
| mean of log $K$, every study | 8 | 3.36× | 8.03× | 3.42× | 205× |
| median of log $K$, every study | 8 | 3.42× | 9.16× | 3.62× | 145× |
| mean of $K$ itself (linear) | 8 | 2.00× | 5.27× | 2.09× | 978× |
| mean of log $K$, study offsets removed first | 8 | 3.21× | 15.53× | 3.50× | 25× |

**Per compound.**

| PFAS | observed | Fischer | mean log $K$ | median log $K$ | mean $K$ linear | mean log $K$, offsets out |
|---|---|---|---|---|---|---|
| PFBA | 3 d | **1.2×** | 8.0× | 9.2× | 1.9× | 15.5× |
| PFBS | 44 d | 1.2× | 2.0× | 2.8× | **1.1×** | 3.1× |
| PFHxS | 1969 d | **1.4×** | 4.5× | 7.9× | 2.1× | 3.3× |
| PFHpA | 62 d | 3.4× | 4.0× | 4.0× | **3.1×** | 5.3× |
| PFHpS | 1662 d | 4.3× | 3.6× | 2.8× | 5.3× | **1.6×** |
| PFOA | 986 d | **1.1×** | 2.2× | 4.6× | 1.2× | 1.8× |
| PFOS | 1242 d | **1.1×** | 3.1× | 2.6× | 2.0× | 2.5× |
| PFNA | 1286 d | 3.4× | 2.7× | **1.1×** | 1.9× | 3.9× |

**Why pooling fails, and it is the same reason throughout.** Averaging a
scale that spans 1288-fold with six that span 2–80-fold gives a scale that
spans 205-fold. The average of one good scale and several flat ones is a
flat scale, and $\hat T$ cannot stretch it back out.

**The most principled pooling is the worst.** Removing each study's offset
before averaging is the statistically correct way to combine scales that
differ by a constant — and it collapses the span to 25-fold and the worst
case to 15.5×, because once the offsets are gone what remains to be averaged
is precisely the differences in *shape*. Offset removal cannot help: the
offsets were never the problem.

**Linear averaging of $K$ scores better than it deserves** (2.00× median).
Averaging in linear space is dominated by the largest value, so it behaves
like a maximum in log space and accidentally preserves the span (978-fold).
It is still worse than Fischer and it is not a defensible estimator: the
arithmetic mean of equilibrium constants weights studies by magnitude, which
is to say it weights them by how strongly they bind, not by how well they
measured.


## 2. What the spread is made of

85 measurements, 13 studies × 14 in-scope compounds. Decomposing $\log K_{sc} = \mu + a_s + b_c + e$:

| component | variance | share | what it does to a prediction |
|---|---|---|---|
| between COMPOUNDS | 0.144 | 12% | **the signal** — this is what the model uses |
| between STUDIES | 0.970 | **80%** | a scale offset — **cancels into $\hat T$** |
| residual | 0.094 | 8% | irreducible per-value uncertainty |

**80 per cent of all the disagreement in this database is between-study
scale offset**, and that is the one component the model is provably immune
to. Only 12 per cent is the between-compound signal the model runs on, and
8 per cent is residual.

That single number reframes the whole collection. The database looks
alarmingly inconsistent — log $K$ for PFOS ranges across more than three
log units — and four-fifths of that inconsistency is irrelevant to any
prediction this model makes.


The fitted study offsets, which are what cancels:

| study | offset (log $K$) | n |
|---|---|---|
| Bischel 2010 | +1.78 | 1 |
| **Fischer 2024** | +1.43 | 13 |
| Moro 2022 | +1.34 | 2 |
| Chen 2025 | +0.65 | 14 |
| Chi 2018 | +0.42 | 2 |
| Sheng 2020 | +0.26 | 1 |
| Li 2021 | +0.19 | 14 |
| Han 2003 | -0.47 | 1 |
| Hebert 2010 | -0.49 | 10 |
| Gao 2019 | -0.60 | 10 |
| Chen 2020 | -0.91 | 2 |
| Starnes 2024 | -1.50 | 5 |
| Starnes 2025 | -1.52 | 10 |

Fischer sits +1.43 log above the grand mean, second only to a single-compound study. On the cancellation argument that position costs nothing; what matters is that its *shape* is right.


## 3. Yes — the distribution is useful, for one specific thing

Not for the point estimate: section 1 settles that. For the **uncertainty** on it, which is what a risk assessment actually needs.

The residual SD is **0.307 log, a 2.0-fold uncertainty** on any single compound-study value after study scale is removed. In the strong-binding regime $f_u \approx 1/(K[\mathrm{Alb}])$, so $t_{1/2} \propto K$ and that SD carries straight through to the predicted half-life.

| $\sigma$ used in $t_{n-1}\sigma\sqrt{1+1/n}$ | log | interval |
|---|---|---|
| $T$ scatter alone — **as published** | 0.3484 | ×/÷ 7.5 |
| binding residual alone, all studies | 0.3072 | ×/÷ 5.9 |
| binding residual alone, the three serious studies | 0.3619 | ×/÷ 8.1 |
| both, in quadrature (all studies) | 0.4645 | ×/÷ 14.6 |
| both, in quadrature (three studies) | 0.5023 | ×/÷ 18.2 |

**Binding-measurement uncertainty is comparable to the model's own error,
not negligible beside it** — 0.307 log against 0.3484. Propagating it would
widen the published interval from ×/÷ 7.5 to roughly ×/÷ 15. The paper's
interval covers only the scatter in $T$; it does not include uncertainty in
log $K$, and that is a real omission the database makes visible.

**It is an upper bound, not a correction.** The residual is the scatter of
single values *across* studies, so it carries method heterogeneity —
loading, matrix, technique — that we have argued is systematic bias in the
compressed studies rather than noise in Fischer's value. Fischer's own
replicate SD is not in the collection, so the defensible statement is that
the true interval lies between ×/÷ 7.5 and ×/÷ 18, and that narrowing it
requires replicate measurements rather than more studies.

**Note which way the restriction runs.** Limiting the residual to the three
best-covering studies makes it **larger** (0.362 against 0.307), not smaller.
Those three disagree in shape, and offset removal cannot absorb a shape
difference. The many small studies look more concordant only because their
few values happen to sit near the consensus.


## 4. So was collecting it necessary? Six things it did

Each of these is impossible with one study, and each is load-bearing somewhere in this analysis.

1. **It is the only way to know that 80% of the spread cancels.** With one study there is no offset-versus-shape decomposition and no way to tell whether cross-study disagreement threatens the model. The cancellation argument is the backbone of this paper and it is an empirical claim, not a theoretical one.

2. **It selected the source.** Fischer was chosen on loading and dynamic range against twenty alternatives. The loading relationship (Spearman −0.86) needs six studies to establish. You cannot pick the best of twenty while holding one.

3. **It supplied the one compound Fischer lacks.** PFBA comes from Allendorf, the only one of nine PFBA-reporting donors that passes the constant-offset test. Finding it required testing all nine.

4. **It identified the bad value inside the chosen source.** Fischer's PFHpS log $K$ of 5.49 against 2.81–3.95 elsewhere. A single-source analysis would have carried that error silently; instead it is flagged, and a competing study predicts PFHpS better.

5. **It bounds the uncertainty on the value used.** Section 3. This is the quantitative contribution a regulatory assessment most needs and the one a single study cannot provide at all.

6. **It is what makes the negative results credible.** That measured $f_u$ does not beat derived, that pooling does not beat one source, that species scaling fails — each is a claim about alternatives, and each needs the alternatives in hand.


**The honest summary.** The database does not improve the central estimate
and was never going to: pooling is strictly worse, for a reason that is now
understood. Its value is in *selection, diagnosis and uncertainty* — it
tells us which source to use, which of that source's values to distrust, and
how wrong the answer might be. Those are not secondary; the first two are
why the model works and the third is what a risk assessment is for.

A fair criticism of the earlier framing is that the database was presented
as a consensus-building exercise, which is not what it turned out to be good
for. The right framing is **an instrument for choosing and auditing a single
scale**, and on that framing every row of it has earned its place.

