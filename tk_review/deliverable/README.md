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
| `PAPER_ALBUMIN_DRAFT.md/.pdf` | **the manuscript.** Draft 1, Toxicological Sciences format, ~7,100 words, 5 figures, 4 tables |
| `PAPER_ALBUMIN_SI.md/.pdf` | **the supplementary tables (S1–S6)**, generated from the notebook by `scripts/build_si_tables.py` — no value transcribed by hand |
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
