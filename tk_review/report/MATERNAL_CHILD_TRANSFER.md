# PFAS transfer from mother to child

**Distribution coefficients, the three processes called "reabsorption", and
what connects them to the renal work**

Souvik Dey · Office of Environmental Health Hazard Assessment, California
Environmental Protection Agency, Sacramento, CA

*Literature reviewed to November 2026. Every value below is read from the
cited primary source; the compiled table is
`db/materno_fetal_coefficients.csv`.*

---

## 1. Two coefficients, and why they must not be pooled

There are two distribution coefficients in this literature, and they measure
different things:

> **R_CM** = cord serum : maternal serum — transplacental transfer efficiency
> (also TTE, PTE, or C:T3)
>
> **R_BM** = breast milk : maternal serum — lactational transfer efficiency
> (also M:T3, or the milk/plasma M/P ratio)

**Both are concentration ratios between two matrices sampled once.** Neither
is a rate, a flux, or a clearance. This matters because several studies report
values above 1 — Xu 2024 gives 1.40–2.00 for PFOSA, PFDoA and PFTrA, and Gao
2019 gives 1.46 for PFBA — and a ratio above 1 does **not** mean the fetus
received more than the mother held. It means the fetal compartment had
concentrated the compound relative to maternal serum at the moment of
sampling.

### Three reservations that apply to every number

1. **The denominators differ.** Some studies divide by third-trimester
   maternal serum (Xu 2024 uses 30–34 weeks), others by serum at delivery.
   Maternal PFAS fall through pregnancy by roughly 15–21% (Nielsen 2020), so
   the choice shifts the ratio systematically.
2. **Whole blood is not serum.** At least one cohort (Liu 2024, Zhoushan)
   reports cord *whole blood*.
3. **Milk timing matters.** Colostrum is not mature milk, and milk PFAS
   decline over lactation (EFSA 2020). Xu 2024 sampled at 2–3 days — i.e.
   colostrum.

---

## 2. The compiled values

### Transplacental (R_CM)

| compound | nC | value | statistic | n | source |
|---|---|---|---|---|---|
| PFBA | 4 | **1.46** | mean | 132 | Gao 2019 (Beijing) |
| PFBA | 4 | ~1.00 | median | 988 | Xu 2024 (Shanghai) |
| PFBS | 4 | 0.97 | mean | 132 | Gao 2019 |
| PFPeA | 5 | 1.18 | mean | 132 | Gao 2019 |
| PFHxA | 6 | 1.10 | mean | 132 | Gao 2019 |
| PFHxS | 6 | 0.36 | mean | 62 | Kang 2021 (Korea) |
| PFHxS | 6 | 0.68 | median | 200 | Norén 2025 (Ronneby) |
| PFOA | 8 | 0.32 | mean | 62 | Kang 2021 |
| PFOA | 8 | 0.65 | median | 157 | Yang 2016 (Beijing) |
| PFOA | 8 | 0.75 | median | 988 | Xu 2024 |
| PFOS | 8 | **0.12** | mean | 62 | Kang 2021 |
| PFOS | 8 | 0.33 | median | 200 | Norén 2025 |
| PFDA | 10 | 0.25 | median | 157 | Yang 2016 |

Human values span **0.12 to 1.46**, a 12-fold range, geometric mean 0.57.

### Lactational (R_BM)

| compound | nC | value | statistic | n | source |
|---|---|---|---|---|---|
| PFBA | 4 | **3.31** | median | 551 | Xu 2024 |
| PFBS | 4 | 0.86 | median | 60 | Zheng 2022 |
| PFHxS | 6 | 0.26 | median | 551 | Xu 2024 |
| PFOA | 8 | 0.03 | *PBPK parameter* | — | EFSA 2020 |
| PFOS | 8 | 0.07 | median | 551 | Xu 2024 |
| PFOS | 8 | **0.010** | mean | 12 | Kärrman 2007 (Sweden) |
| PFOS | 8 | 0.015 | *PBPK parameter* | — | EFSA 2020 |

Human values span **0.010 to 3.31**, a 331-fold range, geometric mean 0.11.

### The headline comparison

**Placental transfer exceeds lactational transfer by one to two orders of
magnitude.** Zheng 2022 puts it most cleanly in one cohort: R_CM median
0.40–1.45 against R_BM median 0.02–0.10. Xu 2024 agrees on 1,076 pairs.

**With one striking exception: PFBS.** Zheng reports R_CM 0.89 *and* R_BM
0.86 — high by both routes. And PFBA is the only compound whose milk ratio
(3.31) *exceeds* its own placental ratio.

---

## 3. Where the sources disagree

| coefficient | compound | range | spread | cohorts |
|---|---|---|---|---|
| R_CM | PFOA | 0.32 – 0.75 | 2.3× | 3 |
| R_CM | PFOS | 0.12 – 0.33 | 2.8× | 2 |
| R_CM | PFHxS | 0.36 – 0.68 | 1.9× | 2 |
| R_BM | PFOS | 0.010 – 0.07 | 7.0× | 2 |

**These are not measurement errors.** The cohorts differ in exposure level
(Norén's Ronneby cohort drank contaminated water), in the denominator used,
and in gestational age at sampling. Norén found TTE *lower* in highly exposed
dyads than in background-exposed ones, which means the coefficient is not even
a constant within a compound.

**So a single transfer coefficient per compound is not supportable from this
literature. A range is.**

---

## 4. The one regularity that survives: a U in chain length

Short **and** long chains cross the placenta better than intermediate ones.
Reported as curvilinear or U-shaped by Gao 2019 (complete C4–C13 for
carboxylates), Pan 2017, Xu 2024, the Appel 2022 meta-analysis (39 studies, 20
PFAS) and the McAdam 2023 determinants review.

**Xu 2024 supplies the detail that makes it mechanistically readable.** The
*minimum* of placental transfer and the *maximum* of binding affinity to
L-FABP and P-gp fall at the same compound — **PFUnDA, C11**. Transfer is
lowest exactly where binding is tightest.

Two further structural rules:

- **Carboxylates transfer better than sulfonates at equal chain length.** Xu
  2024: PFOA 0.75 against PFOS ≈0.37, a twofold gap.
- **Branched isomers transfer better than linear.** Beesoon 2011 found this
  for both PFOS (p < 0.01) and PFOA (p = 0.02), with placental transfer of
  branched PFOS rising as the branch point moves toward the sulfonate group.
  Norén 2025 agrees.

**But the U is the modal finding, not a law.** Kim 2011 reports transfer
falling 70% per added CF₂ across the carboxylates with no upturn, and Hanssen
2013 reports maternal–cord ratios *rising* with chain length. Both are real
cohorts.

---

## 5. "Reabsorption" covers three different processes

This is the part worth separating carefully, because only one of them is
reabsorption in the renal sense.

### 5.1 Maternal renal tubular reabsorption — via OAT4

This is the strict sense, and it is the process already quantified in the
companion work: human tubular factors of 0.0066–0.093, meaning **98–99.5% of
the filtered load is returned to blood**.

Nielsen 2020 states the mechanism plainly: *"In humans, tubular reabsorption
of PFAS is extremely effective and a critical process in determining renal
clearance. Reabsorption is an active process governed by apical membrane
transporters, in particular organic anion transporter 4 (OAT4), whose activity
may also be altered during pregnancy."*

Two pregnancy-specific consequences:

- **GFR rises ~50% by the third trimester.** More filtration, so lower serum
  concentration — part of why maternal PFAS fall through pregnancy.
- **OAT4 activity may itself change**, so the maternal tubular factor is not
  necessarily the non-pregnant one. Nobody has measured this.

Nielsen's own data complicate the first point: PFNA, PFOA and PFOS fell 15–21%
through pregnancy but the magnitude was **uncorrelated** with change in eGFR
or glomerular pore size (partial R = −0.06 to 0.11). So haemodilution and
fetal transfer, not filtration, may dominate the decline.

### 5.2 Fetal amniotic recirculation

The fetus excretes into amniotic fluid, swallows it, and reabsorbs solute
through the gut. Hudson 2023 names this explicitly for drugs: *"drugs that are
renally excreted by the fetus can recirculate through the amniotic fluid and
be reabsorbed through fetal swallowing."*

For PFAS the loop is **plausible and modelled but not measured**:

- PFOS **is** present in human amniotic fluid — median 1.1 ng/mL,
  IQR 0.66–1.60, in 300 second-trimester Danish samples (Jensen 2012), and it
  rises 9.4% per gestational week.
- Pregnancy PBPK models (Loccisano 2013, Verner 2015) carry an **amniotic
  fluid compartment**, so the loop is in the structure of the models.
- Fetal swallowing is 500–1000 mL/day near term, comparable to urine output.

**But no study has quantified PFAS flux around this loop.** This is a genuine
gap, not a settled mechanism.

### 5.3 Infant intestinal and renal handling

Milk PFAS are near-completely absorbed, and **infant renal clearance is
immature**.

Yao 2023 measured paired cord blood and urine in Chinese infants:

| compound | infant CL_renal (median) | adult studies | direction |
|---|---|---|---|
| PFOA | 0.049 | 0.061 – 0.180 | infant slower |
| PFNA | 0.047 | 0.055 – 0.200 | infant slower |
| PFDA | 0.022 | 0.015 – 0.047 | comparable |
| PFHxS | 0.270 | 0.006 – 0.033 | infant **faster** |

mL/kg/day. Their conclusion: **estimated long-chain PFCA (>C8) half-lives are
3- to 8-fold longer in infants than adults.**

**Read that table with the authors' own caveats.** They assumed renal
clearance *is* total clearance (which overestimates half-life), used a single
time point, and — critically — **borrowed volumes of distribution from rats
and mice** because human values were unavailable. The PFHxS row running the
opposite way suggests the method is not uniformly reliable.

Kim 2026 reaches the same place by modelling: a two-compartment PBPK with
postnatal GFR maturation finds *"immature renal clearance substantially
prolongs internal PFAS half-lives."*

---

## 6. What governs placental transfer? Two candidate mechanisms

### 6.1 Protein binding — the strong quantitative link

**Gao 2019 is the key result.** In 132 paired sera, with binding measured *in
the same study*, dissociation constants of PFAS–protein complexes correlated
with placental transfer efficiency:

| complex | r | p |
|---|---|---|
| **human serum albumin–PFAS** | **0.92** | < 0.01 |
| whole serum protein–PFAS | 0.89 | < 0.01 |
| L-FABP–PFAS | 0.86 | < 0.01 |

The mechanistic reading is simple: only unbound PFAS crosses by passive
diffusion, and the albumin complex is too large to filter. Wu 2023 states it
directly — *"only free PFASs could pass through the placenta."*

### 6.2 Transporters — weaker evidence, unresolved direction

| transporter | localisation | claim | evidence |
|---|---|---|---|
| **OAT4** | basal, fetal-facing syncytiotrophoblast | Kummu 2015: OAT4 protein correlated **negatively** with transfer index of PFOA and PFOS | **n = 4** placentas, ex vivo perfusion, correlation only |
| **OAT4** | syncytiotrophoblast | Xu 2024: strong PFAS–OAT4 binding restricts *fetal-to-maternal return*, raising placental concentrations | molecular docking only |
| P-gp | apical | efflux pump, placenta → maternal blood | docking + literature |
| MRP2 | brush border | Li 2020: positively associated with PFOS TTE at term, negative/non-significant preterm | mRNA association, n = 187 term / 86 preterm |
| BCRP | apical | appears independent of PFOA/PFOS transfer | ex vivo perfusion |

**The placental OAT4 direction is unresolved and should not be stated as
settled.** Kummu's empirical correlation says OAT4 *limits* fetal transfer;
Xu's docking argument says it restricts the *return* leg. These have opposite
signs, and both rest on weak evidence — n = 4 and an in-silico calculation
respectively.

### 6.3 A milk-side binding determinant? One new in vitro result

Everything above concerns the *serum* side. Wilson 2026 raises the
possibility that the milk partition has a binding determinant of its own:
**PFDA alters the structure of α-lactalbumin**, a major globular milk protein,
impairing its ability to bind a physiologically crucial cofactor
([DOI](https://doi.org/10.1021/acs.chemrestox.5c00547)).

If PFAS bind milk proteins appreciably, then R_BM is not simple passive
diffusion into a lipid-and-water matrix, and the milk coefficient would have
its own protein term — the mammary analogue of albumin in serum. That would
also help explain why R_BM values cluster so low (0.01–0.07 for long chains)
while milk lipid content might predict otherwise.

**This is one in vitro study on one compound, and it measures no transfer
coefficient.** It is the first candidate for the mechanism, not evidence for
it. Noted because it was found only by citation chasing and would have been
missed by keyword search.

### 6.4 Albumin and GFR as physiological determinants — not replicated

Pan 2017 (100 paired samples, Wuhan) found:

- **Cord** serum albumin **positively** associated with transfer (+1.1 to
  +4.1% per g/L)
- **Maternal** serum albumin **negatively** associated (−2.4 to −4.3% per g/L)
- Lower maternal GFR → higher transfer

That is a coherent binding-plus-filtration story, and it is the first report of
physiological determinants.

**Campbell 2026 failed to replicate it.** In the Arkansas Glowing cohort
(n = 151), with trimester-specific sampling and parametric g-formula models,
they *"failed to identify an association between any transfer efficiencies and
maternal albumin serum concentrations or estimated glomerular filtration
rate,"* and found no evidence of confounding by either.

So the physiological-determinant layer is in active dispute.

---

## 7. The mouse is not a model for lactational transfer

Fujii 2020 drew mouse milk **directly with a milking device** — so the animal
side is not a sampling artefact.

| compound | nC | mouse M/P |
|---|---|---|
| PFOA | 8 | 0.32 |
| PFNA | 9 | 0.30 |
| PFDA | 10 | 0.17 |
| PFUnDA | 11 | 0.21 |
| PFDoDA | 12 | 0.32 |
| PFTriDA | 13 | 0.49 |

**Every mouse M/P ratio (0.17–0.49) lies above every human R_BM reported here
for a long-chain compound (0.010–0.070).** Only PFOA is measured in both, and
there the gap is ~11-fold — but the human side of that single comparison is
EFSA's model parameter, not a measurement, so the one-compound comparison is
thin and the wider range comparison is the defensible one.

**Two quantities that are easy to conflate move in opposite directions.**
Fujii's M/P ratios are flat (2.9-fold across C8–C13, shallow U, minimum at
C10) and the authors conclude M/P is **not** related to lipophilicity. But the
relative daily intake delivered to the pups rose monotonically with chain
length, 4.16 → 10.49. **The dose to the pup tracks chain length; the fraction
entering milk does not.** The difference is the pup's own clearance.

---

## 8. What this adds to the renal work

**Binding predicts placental transfer far better than it predicts renal
elimination, and that is a result rather than a contradiction.**

| compartment | binding's role |
|---|---|
| placental transfer | r = 0.92 against albumin K_d (Gao 2019) |
| rat/human half-life ratio | 3–8% of the log ratio |
| human half-life prediction | swapping measured f_u for binding-derived changes 2.2× → 2.1× |

The reason is structural. Placental transfer is a **partition across a
barrier**, where the unbound fraction is directly the thing that moves — so
binding should dominate. Renal elimination adds an **active tubular step** that
binding does not touch, which is why binding is a minority term there. The
same albumin data predict one compartment well and the other badly, for a
reason that follows from the physiology.

**And OAT4 appears in both compartments.** The transporter that carries six of
the measured human renal clearances, and that is **absent from both rodent
genomes** (Thakur 2024), is also expressed in human placenta. If placental
handling depends on it to any degree, rodent studies are mechanistically
uninformative about human maternal–fetal transfer for the same genomic reason
they are uninformative about human renal reabsorption.

**That is an extension of the existing argument, not a new one — and it is
currently supported by n = 4.** It should be offered as a hypothesis, with the
evidence level stated.

---

## 9. What is missing

1. **No PFAS flux measurement around the amniotic loop.** The compartment is
   in the models; the number is not in the literature.
2. **Human volumes of distribution for infants.** Yao 2023 had to borrow
   rodent V_d, which makes every infant half-life in that paper conditional
   on an interspecies assumption this project has shown to be unsafe.
3. **The placental OAT4 direction**, on more than four placentas.
4. **Whether maternal OAT4 activity changes in pregnancy.** Nielsen raises it;
   nobody has measured it.
5. **Paired binding and transfer in a second cohort.** Gao 2019's r = 0.92 is
   the strongest link in this literature and rests on one study.
6. **Milk ratios for long-chain carboxylates in humans.** The mouse covers
   C8–C13; the human data are essentially PFOS, PFOA, PFHxS and PFBA.
7. **Reconciling Pan 2017 with Campbell 2026** on albumin and GFR.

---

## 10. Sources

Appel 2022 *J Toxicol Environ Health B* 25:23 ([DOI](https://doi.org/10.1080/10937404.2021.2009946)) ·
Beesoon 2011 *EHP* 119:1659 ([DOI](https://doi.org/10.1289/ehp.1003265)) ·
Campbell 2026 ([DOI](https://doi.org/10.64898/2026.02.02.703409)) ·
EFSA CONTAM 2020 *EFSA J* 18:6223 ([DOI](https://doi.org/10.2903/j.efsa.2020.6223)) ·
Fujii 2020 *Toxics* 8:23 ([DOI](https://doi.org/10.3390/toxics8020023)) ·
Gao 2019 *ES&T* 53:6529 ([DOI](https://doi.org/10.1021/acs.est.9b00715)) ·
Hanssen 2013 *Sci Total Environ* ([DOI](https://doi.org/10.1016/j.scitotenv.2013.01.029)) ·
Hudson 2023 *Front Pharmacol* 14:1111601 ([DOI](https://doi.org/10.3389/fphar.2023.1111601)) ·
Jensen 2012 *EHP* 120:897 ([DOI](https://doi.org/10.1289/ehp.1104522)) ·
Kang 2021 *Toxics* 9:168 ([DOI](https://doi.org/10.3390/toxics9070168)) ·
Kärrman 2007 *EHP* 115:226 ([DOI](https://doi.org/10.1289/ehp.9491)) ·
Kim 2011 *Environ Pollut* 159:169 ([DOI](https://doi.org/10.1016/j.envpol.2010.09.008)) ·
Kim 2026 *ES&T* ([DOI](https://doi.org/10.1021/acs.est.6c05230)) ·
Kummu 2015 *Placenta* 36:1185 ([DOI](https://doi.org/10.1016/j.placenta.2015.07.119)) ·
Li 2020 *ES&T* 54:5062 ([DOI](https://doi.org/10.1021/acs.est.0c00829)) ·
Loccisano 2013 *J Toxicol Environ Health A* 76:25 ([DOI](https://doi.org/10.1080/15287394.2012.722523)) ·
Ma 2022 *ES&T* 56:6014 ([DOI](https://doi.org/10.1021/acs.est.1c01057)) ·
McAdam 2023 *Environ Health* 22:41 ([DOI](https://doi.org/10.1186/s12940-023-00992-x)) ·
Nielsen 2020 *Environ Health* 19:80 ([DOI](https://doi.org/10.1186/s12940-020-00626-6)) ·
Norén 2025 *J Expo Sci Environ Epidemiol* ([DOI](https://doi.org/10.1038/s41370-025-00758-2)) ·
Pan 2017 *ES&T* 51:634 ([DOI](https://doi.org/10.1021/acs.est.6b04590)) ·
Verner 2015 *EHP* 123:1317 ([DOI](https://doi.org/10.1289/ehp.1408837)) ·
Wu 2023 *Toxics* 11:430 ([DOI](https://doi.org/10.3390/toxics11050430)) ·
Xu 2024 *Eco-Environ Health* 3:308 ([DOI](https://doi.org/10.1016/j.eehl.2024.04.007)) ·
Yang 2016 *Sci Rep* 6:21699 ([DOI](https://doi.org/10.1038/srep21699)) ·
Yao 2023 *EHP* 131:37003 ([DOI](https://doi.org/10.1289/EHP11403)) ·
Zheng 2022 *Sci Total Environ* 812:152446 ([DOI](https://doi.org/10.1016/j.scitotenv.2021.152446))

Literature identified through PubMed and the Firecrawl research index.
Compiled values are in `db/materno_fetal_coefficients.csv`; the mechanism
table with evidence levels and caveats is in
`db/materno_fetal_mechanism.csv`.
