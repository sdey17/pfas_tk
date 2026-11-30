# Maternal–child PFAS transfer: the literature

**A systematic sweep of 281 papers across two databases and the citation
graph — what exists, what it says, and what it still does not cover**

Souvik Dey · Office of Environmental Health Hazard Assessment, California
Environmental Protection Agency, Sacramento, CA

---

## 1. How this was searched, and what "all possible" does not mean

Eight PubMed queries across the compartment's distinct axes:

| axis | query | hits |
|---|---|---|
| cord blood | `perfluoroalkyl cord blood maternal serum` | 82 |
| milk | `perfluoroalkyl human breast milk` | 84 |
| placenta | `PFAS placenta transfer pregnancy` | 40 |
| naming variant | `polyfluoroalkyl maternal fetal transfer` | 47 |
| breastfeeding | `perfluoroalkyl breastfeeding duration infant serum` | 12 |
| amniotic | `PFAS amniotic fluid` | 3 |
| modelling | `perfluoroalkyl physiologically based pharmacokinetic gestation lactation model` | 4 |
| combined terms | `perfluorooctanoic perfluorooctane sulfonate lactation gestation transfer offspring` | 1 |

**273 hits → 233 unique papers**, metadata retrieved for all 233 (0 missing).
35 were found by more than one query, which is a weak internal check on
recall. Titles and abstracts for all 233 were parsed and classified by script;
the classification is keyword-based and therefore imperfect.

### Then two further methods, which is the point of this version

**Citation chasing.** Forward (papers citing) and backward (papers cited) from
seven anchor papers — Appel 2022, Gao 2019, Xu 2024, Blomberg 2023, Norén
2025, Kummu 2015, Yao 2023 — through the Firecrawl citation graph, 120
candidates in each direction.

**A second database.** Europe PMC, which indexes everything in PubMed *plus*
preprints (bioRxiv, medRxiv, Qeios), patents and agency material. Three
queries, including one restricted to preprints.

| | candidates | not already held | on topic | new ratio-reporting |
|---|---|---|---|---|
| citation chasing | 240 | — | 30 | 2 |
| Europe PMC | 272 | — | 18 | 0 |
| **combined** | **512** | **478** | **48** | **2** |

"On topic" required a PFAS term **and** a maternal–child matrix term in title
or abstract. The 430 off-topic hits are the citation graph pulling in general
PFAS epidemiology and endocrine-disruption work — expected behaviour, not a
failure.

### The result is a convergence check, and it is reassuring

**48 new on-topic papers, but only 2 reporting a transfer ratio — and I had
already cited both** (Hanssen 2013 and Beesoon 2011, which the PubMed queries
missed but an earlier semantic search had surfaced).

**That is the most useful thing this exercise produced.** Two independent
discovery methods, run over a corpus built by keyword search, added almost
nothing to the quantitative core. The original sweep had good recall on the
papers that actually report coefficients. What it had poorer recall on is
health-outcome work and preprints — neither of which contributes a
distribution coefficient.

### What the new methods genuinely added

1. **One new mechanistic thread, and it matters.** Wilson 2026 (*Chem Res
   Toxicol*) shows **PFDA alters the structure of α-lactalbumin**, a major
   globular milk protein, impairing its binding of a physiologically crucial
   cofactor. Found only by citation chasing. This raises the possibility that
   the milk partition has its own binding determinant — as serum does with
   albumin — rather than being passive diffusion into a lipid-and-water
   matrix. No coefficient is measured, so it bears on mechanism only, but it
   is the first candidate for a mammary-side analogue of the albumin story.
2. **Eleven preprints PubMed does not index**, including placental
   transcriptomics (Perez 2025), placental DNA methylation (Everson 2024) and
   a comprehensive milk review (González 2024, Qeios).
3. **Two milk-burden syntheses** from forward citations: Su 2025
   (*Environ Int*) and González 2024.
4. **More non-human work to exclude**, including pregnant sharks
   (Mehdi 2025). The bibliography now carries a `likely_non_human` flag; 20
   papers are flagged.

### Three limits that remain

1. **Still no Web of Science, Scopus or Embase.** Europe PMC overlaps PubMed
   heavily, so it is a weaker second database than a truly independent index
   would be — its distinct contribution here was almost entirely preprints.
2. **Grey literature is still largely absent.** The EFSA 2020 CONTAM opinion
   appears; state and agency assessments generally do not.
3. **Non-English work is still under-represented.** One Chinese-language
   review appears only by its translated title.

**So: a broad, reproducible, two-database sweep with citation chasing in both
directions — but not a certified-complete systematic review.** The remaining
gap is a genuinely independent index.

---

## 2. What the corpus looks like

**281 papers, 2008 to 2027** (one 2027 ahead-of-print). The field is young and
accelerating:

| period | papers |
|---|---|
| pre-2011 | 10 |
| 2011–2015 | 38 |
| 2016–2020 | 77 |
| **2021–2026** | **156** |

**56% of the literature is from the last six years.** Discovery method:
PubMed keyword sweep 233, citation chasing 30, Europe PMC 18.

### By topic (papers carry several tags)

| category | papers |
|---|---|
| health outcome | 109 |
| **cord : maternal** | **92** |
| **breast milk** | **73** |
| breastfeeding as exposure route | 50 |
| review / meta-analysis | 25 |
| mechanism (transporters, binding, in vitro) | 23 |
| model / PBPK | 14 |
| placenta tissue | 13 |
| fetal tissue / meconium | 6 |
| kinetics / half-life | 5 |
| **amniotic fluid** | **4** |

**The shape of the field is the first finding.** Health-outcome studies
outnumber mechanism studies roughly **5 : 1**, and amniotic fluid — the
compartment through which any fetal recirculation must pass — has **four
papers**. The literature is far better at asking whether prenatal PFAS
correlates with birth weight than at establishing how PFAS gets to the fetus.

### Where the work is done

United States 73 · China 60 · Denmark 40 · Norway 27 · Sweden 21 · Canada 14 ·
Netherlands 12 · Korea 12 · France 11 · Italy 11 · Germany 11 · Spain 10
*(affiliation counts; papers with multinational author lists count more than
once)*

Concentrated in **Environ Int** (37), **Environ Res** (18), **Environ Sci
Technol** (18) and **EHP** (15).

### The quantitative core

**Only 53 of 281 papers report a transfer ratio at all** — 19%. That subset is
the usable one for distribution coefficients, and it is listed in
`db/materno_fetal_bibliography.csv` with `reports_a_transfer_ratio = yes`.
Citation chasing and a second database raised that count by two.

**The corpus also contains non-human studies** that the queries could not
exclude: hooded seals (Grønnestad 2017), minke and killer whales (Andvik
2023, Lee 2023), dairy cows (Vestergren 2013, Barbarossa 2014), and rodent
PBPK and dosing studies (Loccisano 2012 ×2, Chou 2021, Das 2008, Zhang 2023).
These are relevant to mechanism but must not be pooled with human
coefficients.

---

## 3. What the corpus collectively establishes

### 3.1 Placental transfer is substantial; lactational transfer is small

| | human range | n sources |
|---|---|---|
| **R_CM** cord : maternal | 0.12 – 1.46 | 5 |
| **R_BM** milk : maternal | 0.002 – 3.31 | 7 |

Typically **one to two orders of magnitude** between them (Zheng 2022, one
cohort: R_CM 0.40–1.45 vs R_BM 0.02–0.10).

Independent convergence worth noting: **Xu 2024 (Shanghai, n = 551) and Eick
2025 (Thailand, n = 46) both give PFOS milk transfer at 7.0%** — against
Kärrman 2007's 1.0% in Sweden.

Three multi-PFAS milk ranges, all consistent:

| study | cohort | n | median TE range |
|---|---|---|---|
| Blomberg 2023 | Ronneby, Sweden (high exposure) | 126 | 0.9 – 4.3% |
| Zhang 2024 | China, milk at 0.5 mo | 76 | 0.20 – 16.9% |
| Zheng 2022 | China | 60 | 2 – 10% |

Blomberg adds that transfer is **higher for carboxylic acids than
sulfonates** — the same head-group ordering seen in placental transfer.

### 3.2 The U-shape in chain length is the modal finding, not a law

Curvilinear or U-shaped transfer against chain length is reported by Gao 2019
(complete C4–C13), Pan 2017, Xu 2024 (minimum at PFUnDA), the Appel 2022
meta-analysis (39 studies, 20 PFAS) and the McAdam 2023 review. **But**
Kim 2011 reports monotone decline (−70% per CF₂) and Hanssen 2013 reports
monotone *increase*. Both are real cohorts.

### 3.3 Binding is the strongest quantitative explanation

Gao 2019 remains the key result: dissociation constants of PFAS–protein
complexes correlate with placental transfer at **r = 0.92** (albumin), 0.89
(whole serum protein), 0.86 (L-FABP), with binding measured in the same 132
subjects. Nothing else in this corpus comes close to that effect size.

### 3.4 Lactation-time trend: a genuine disagreement

- **EFSA 2020** models milk PFOA as *declining* over the lactation period.
- **Zhang 2024** (76 women, milk at 0.5, 1 and 3 months) found the number of
  PFAS detected in milk *increased* with lactation time, and **10 PFAS rose in
  concentration** (p < 0.05).
- **Eick 2025** (milk at 9.5 and 11.5 months) found PFOS transfer efficiency
  falling slightly, 7.03% → 5.83%.

These are not reconcilable as stated, and the direction matters for infant
dose estimates.

### 3.5 A correction to what I told you earlier

I previously said the amniotic compartment was unmeasured for PFAS. **That
was wrong as of 2026.** Zhang 2026 (Chengdu, 47 pairs, 24 PFAS) measured
maternal serum, cord serum, **amniotic fluid**, maternal urine, infant urine
and breast milk *in the same pairs*, with the emerging compound OBS dominant
in amniotic fluid. A gestational mouse study (Zhang 2026, ES&T) also measured
amniotic fluid for PFOA and four HFPO alternatives.

**What remains unquantified is the recirculation flux** — the rate around
the urine → amniotic fluid → swallowing → gut loop. The compartment is now
measured; the loop is not.

### 3.6 Scale of the prediction problem

Abrahamsson 2022 compiled measured cord:maternal ratios for **260 compounds**,
trained a neural network, and applied it to **7,982 PFAS**. **3,623 were
predicted to have log R_CM > 0** — preferential partitioning *into* cord
blood. Measured human coefficients exist for perhaps 20–25 compounds. That is
the gap between what is regulated and what is characterised.

---

## 4. The seven best-evidenced papers, if you read only seven

| paper | why |
|---|---|
| **Appel 2022** *J Toxicol Environ Health B* | the only meta-analysis; 39 studies, 20 PFAS |
| **Gao 2019** *ES&T* | binding–transfer correlation r = 0.92, measured in the same subjects |
| **Xu 2024** *Eco-Environ Health* | largest paired triple-matrix cohort, n = 1,076; placental *and* milk |
| **Blomberg 2023** *EHP* | milk transfer in a high-exposure cohort, matched colostrum and mature milk |
| **Norén 2025** *JESEE* | placental transfer in the same high-exposure cohort; tests exposure-dependence |
| **Kummu 2015** *Placenta* | the only ex vivo human placental perfusion study of OAT4 |
| **Yao 2023** *EHP* | the only infant renal clearance estimates |

---

## 5. The gaps the whole corpus leaves

1. **Mechanism is 23 papers against 109 health-outcome papers.** The field
   measures associations far more than processes.
2. **Placental OAT4 direction rests on n = 4** (Kummu 2015) and is contradicted
   in sign by docking work (Xu 2024).
3. **Human infant volumes of distribution do not exist.** Yao 2023 had to
   borrow rodent V_d, making every infant half-life conditional on exactly the
   interspecies assumption the companion work finds unsafe.
4. **No PFAS flux measurement around the amniotic loop** — only compartment
   concentrations.
5. **The albumin/GFR determinant layer is in dispute**: Pan 2017 found
   associations, Campbell 2026 failed to replicate them.
6. **Milk coefficients for long-chain carboxylates in humans are nearly
   absent.** The mouse covers C8–C13 (Fujii 2020); the human data are
   essentially PFOA, PFOS, PFHxS and PFBA.
7. **Only 53 of 281 papers report a ratio**, so four fifths of the corpus
   cannot contribute a distribution coefficient even in principle.
8. **Whether the milk partition has a protein determinant** of its own. The
   α-lactalbumin finding (Wilson 2026) is one in vitro study on one compound.

---

## 6. Files

| file | contents |
|---|---|
| `db/materno_fetal_bibliography.csv` | all 233 papers: PMID, DOI, year, journal, first author, title, categories, country, n, whether a ratio is reported, and which queries found it |
| `db/materno_fetal_coefficients.csv` | 31 extracted coefficient values with statistic, species, n and source |
| `db/materno_fetal_summary.csv` | between-cohort disagreement per compound |
| `db/materno_fetal_mechanism.csv` | 11 mechanism rows, each with evidence level and caveat |
| `report/MATERNAL_CHILD_TRANSFER.md` | the mechanistic review this corpus supports |

Searched via PubMed and the Firecrawl research index, November 2026.
