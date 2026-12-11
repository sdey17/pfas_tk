# PFAS half-lives from albumin binding — handover package

Run `notebooks/00_TWO_MODELS.ipynb` from the `notebooks/` directory.
It reads `../Data/*.csv` and `../db/*.csv`, both included here.
Requirements: python3, pandas, matplotlib, nbformat/nbclient (to re-execute).

```
cd notebooks && jupyter nbconvert --execute --inplace 00_TWO_MODELS.ipynb
```

## What is in `report/`

| file | what it is |
|---|---|
| `PAPER_ALBUMIN_DRAFT.md/.pdf` | **the manuscript.** Toxicological Sciences format. **~14,100 words of prose — roughly twice a typical limit.** Everything the analysis supports is in it so that cutting is a reading decision, not a rediscovery exercise; the sections listed under *Added since the December 7 bundle* below are the obvious candidates to move to the SI or drop |
| `PAPER_ALBUMIN_SI.md/.pdf` | **the supplementary tables (S1–S11)**, generated from the notebook by `scripts/build_si_tables.py` — no value transcribed by hand |
| `ALBUMIN_TK_TWO_MODELS.md/.pdf` | **the full working report.** Every decision, every rejected alternative, every withdrawn claim. The manuscript's audit trail |

The manuscript is the argument; the report is the evidence that the argument
survived being attacked. Read the report when you want to know *why* a number
is what it is.

## The thirteen CSVs, and what each is for

### Data/ — the curated inputs the model consumes

| file | rows | supplies | used for |
|---|---|---|---|
| `binding_logd_human.csv` | many | albumin log K per compound per study | **the core input.** Fischer 2024 is the adopted series (28 compounds); the others drive the cross-study comparison |
| `albumin_logk_loading.csv` | 181 | log K with albumin concentration and loading | the censoring diagnosis — why high-albumin studies flatten the chain-length trend |
| `human_halflife_phg.csv` | 8 | **the targets.** t½ per compound, source, n, `target_weak` flag | what every model is scored against |
| `human_vd_adopted.csv` | 8 | the V_d actually used, with provenance per row | the prediction numerator, ln2·V_d/… |
| `human_vd_sources.csv` | 18 | every published human V_d found | the V_d sensitivity table and the graft test on V_d donors |
| `human_tk.csv` | 10 | n_carbons, and Ryu's measured f_u | chain length for the QSARs; `fu_ryu` is the M2b input |
| `abraham2024_clearance_routes.csv` | — | urinary / total clearance per compound | the route split s (PFOA, PFNA only) |
| `human_renal_cl.csv` | 4 | measured human renal clearance | direct reabsorption FR = 1 − CL_R/(f_u·GFR) |
| `human_biliary.csv` | 3 | bile:serum ratios (Harada, Fujii) | faecal clearance, and the 34%/5% renal shares |
| `human_clearance_oehha.csv` | 2 | OEHHA's selected total CL | an external **check**, never an input |

### db/ — the wider compilations the audit cells read

| file | supplies | used for |
|---|---|---|
| `human_halflife_extended.csv` | every human half-life found, with follow-up | the graft audit of all sources, and the pooled-target test |
| `all_agency_clearance.csv` | agency clearance values with method labels | pooled renal clearance; the agency comparison |
| `materno_fetal_coefficients.csv` | milk:plasma and cord:maternal ratios | the maternal-transfer analysis |

## The one-line summary

Same regression, same compounds, same two parameters: **chain length gives
6.0×, albumin binding gives 1.9×.** The mechanistic chain then gives 1.3× on
one fitted parameter. Predictions carry a **×/÷ 4.0** 95% interval and are
validated out-of-sample over **C6–C10**.

## Added since the December 7 bundle

The fitted set changed and nine sections were added. Both documents carry
all nine; they are generated, so each appears identically in the report and
the manuscript.

**Two changes to the model itself.**

* **PFHpS is held out.** The fitted set is eight compounds, not nine. PFHpS
  is predicted blind and the model misses it by 5.19× — the only
  out-of-sample test in the work, and it fails. A structure-only model
  predicts the same compound to 1.1×, which points at its binding constant
  rather than at the chain.
* **The route split is measured, not assumed,** for PFOA (0.634) and PFOS
  (0.200), from Andersson 2025. PFOS had been defaulting to 1.0.

Together: $\hat T$ 0.1621 → 0.1095, $\sigma$ 0.3336 → 0.2931, median 1.47×
→ 1.46×, worst 4.10× → 5.15×.

**Nine new sections**, in reading order within each document:

| section | what it adds |
|---|---|
| Is the fitted $T$ tubular at all? | four human datasets, stated as a bounded hypothesis with the tubular reading kept primary |
| What adopting the measured route split costs | the change priced against the alternatives |
| An independent computation of $T$ | Argoul 2026 gets 97–99% reabsorption against our 85–97%; the four input ratios reproduce the gap exactly |
| An added clearance route, measured | colesevelam: PFOS half-life 0.33 y on treatment |
| The held-out compound | the out-of-sample test, and why it misses |
| The transporter covariate, tested | it fails; Louisse reaches the same conclusion from his own data |
| The sex difference is the species diagnostic | spread across compounds: 4× mouse, 52× rat, 4× primate, 1.16× human |
| Why the rat differs | OAT4 is human-only; the carrier sets differ |
| The targets carry an exposure dependence | the PFOA target moves 1.48× across exposure quartiles |

**Refreshing this bundle** is one command, run after a clean build:

```
python3 -I scripts/refresh_deliverable.py
```

It copies only files the bundle already declares, reports what changed, and
refuses to run if `build/.build-complete` is absent. It does **not** rebuild
`pfas_albumin_tk_package.zip`; that archive still dates from 7 December, and
repackaging is a release decision.
