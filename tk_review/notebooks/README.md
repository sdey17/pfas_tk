# PFAS half-lives from albumin binding — runnable notebook

Everything this notebook reads is in `Data/`. Nothing else is needed.

    jupyter lab 00_TWO_MODELS.ipynb      # then Run All

Requires Python 3.9+, `pandas`, `numpy`, `matplotlib`. No other packages.

## If it cannot find the data

It will not. The notebook locates every file by searching upward from the
working directory, looking in `Data/`, `data/`, `tk_review/db/`, `db/` and
the folder itself at every level. So it runs whether you start Jupyter in
this folder, in `Data/`, or anywhere above it, on Windows, macOS or Linux.

Earlier versions hard-coded `DATA = "../../Data"` and only worked from one
directory inside the full repository checkout; that is what produced
`No such file or directory: 'data\human_vd_adopted.csv'`. Fixed.

If it still fails, the error names every folder it looked in. The fallback
is to set the path by hand in the first code cell:

    DATA = pathlib.Path(r"C:\full\path\to\Data")

## The fourteen files

From the project's `Data/` folder:

| file | what it holds |
|---|---|
| `human_tk.csv` | the compound table: chain length, head group, measured f_u |
| `human_halflife_phg.csv` | the eight target half-lives, OEHHA PHG selection |
| `human_vd_adopted.csv` | adopted volumes of distribution |
| `human_vd_sources.csv` | every published Vd, with its source |
| `human_clearance_oehha.csv` | OEHHA clearance values |
| `human_renal_cl.csv` | measured renal clearances |
| `human_biliary.csv` | bile:serum ratios (Harada 2007b, Fujii 2015) |
| `abraham2024_clearance_routes.csv` | Abraham's urinary/faecal route split |
| `albumin_logk_loading.csv` | albumin binding constants with assay loading |
| `binding_logd_human.csv` | Fischer 2024 log D, human albumin |

From the project's `tk_review/db/` folder:

| file | what it holds |
|---|---|
| `human_halflife_extended.csv` | every published human half-life, not just the targets |
| `all_agency_clearance.csv` | agency-published clearances for comparison |
| `materno_fetal_coefficients.csv` | cord:maternal and milk:plasma ratios |
| `plasma_unbound_fraction.csv` | measured f_u — Argoul 2025, Ryu 2024 and others |

## One thing to know about the binding input

`albumin_logk_loading.csv` has a `batch` column. Allendorf 2019 reports every
compound twice: batch A3803 is Table 1 of the main text, batch A7906 is an
ESI-2.4 check of whether the result depends on which albumin was used. The
notebook reads A3803 only, as reported, with no rescaling onto Fischer's
scale. PFBA log K = 2.52.
