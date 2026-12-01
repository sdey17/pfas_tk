# Data — what each file is and where it came from

Eight CSVs, 108 KB. This is everything the four albumin-TK notebooks read;
they open nothing else. Each file is a **projection of a table in
`tk_review/db/`** — no new numbers are introduced here, and every filter
applied is named below.

Rebuild with:

```
cd tk_review
python3 -I scripts/export_notebook_data.py        # writes ../Data/
```

The notebooks expect this folder at `../../Data`, i.e. they sit two levels
below it (`tk_review/notebooks/`).

---

## The primary sources behind these numbers

| source | what it supplies | citation |
|---|---|---|
| **Abraham 2024** | every human half-life, V_d and clearance; the GFR; the route split | Abraham K et al. *Environ Int* 193:109047. [doi:10.1016/j.envint.2024.109047](https://doi.org/10.1016/j.envint.2024.109047) |
| **Smeltz 2023** | human unbound fraction, ultracentrifugation, 67 PFAS (US EPA) | Smeltz M, Wambaugh JF, Wetmore BA. *Chem Res Toxicol* 36:870–881. [doi:10.1021/acs.chemrestox.3c00003](https://doi.org/10.1021/acs.chemrestox.3c00003) |
| **Ryu 2024** | unbound fraction in plasma *and tissue homogenate*, human + rat + two mouse strains, one laboratory | presaturation equilibrium dialysis, 14 PFAS |
| **Argoul 2025** | human unbound fraction, Dianorm equilibrium dialysis, 16 PFAS | third independent human series |
| **Fischer 2024** | protein–water partition coefficients (log D) for albumin **and** gamma-globulin on the same compounds | C18 solid-phase microextraction, 29 PFAS |
| **Muensterman 2026** | albumin log D, 82 compounds | used for coverage, *not* mixed with Fischer's globulin — see the warning below |
| binding K_a studies | Li 2021, Chen 2025, Gao 2019/2025, Qin 2024, Starnes 2024/2025, Sheng 2016, Fan 2025, Allendorf 2019, Yang 2020 and others | 40 studies in all |
| **`albumin_logK_Kd.xlsx`** | the curated albumin log K / K_d table **with the ligand:protein ratio each constant was measured at** — the primary albumin source here | user-supplied, 288 rows across 20 studies |

**Abraham is not an independent binding series.** Its Table 4 carries the
footnote "as published by Smeltz et al. (2023)", and its filtration clearance
is computed as f_u × GFR using Smeltz's f_u. So there are **four** independent
human binding datasets, not five. This mattered: an earlier version of this
review treated Abraham's tubular factor as needing no cross-study join, which
was wrong.

---

## The files

### `human_tk.csv` (9 rows)
From `db/species_decomposition.csv` (built by `scripts/stage15_species_decomposition.py`).
Human columns only, deduplicated — that table repeats each compound once per
animal comparison.

Human is **Abraham 2024 throughout**: one male volunteer, isotopically
labelled single oral doses, V_d and CL both *measured*, with the identity
ln2·V_d/CL closing at a consistent 82.9 kg across all 15 compounds. No other
human source has measured V_d and CL for more than three compounds.
`fu_ryu` is Ryu 2024, the only study measuring human, rat and two mouse
strains in one laboratory.

> **Circularity warning.** t½ = ln2·V_d/CL holds to rounding in all 32 rows of
> the parent table. Any model that predicts one of these three from the other
> two is testing arithmetic, not biology. The notebooks use t½ and V_d as
> inputs and never score against CL.

### `human_fu_sources.csv` (14 rows)
From `db/human_fu_comparison.csv` (`scripts/stage9_human_fu_resolution.py`).
The four independent human binding datasets, one column each, blank where a
study lacks the compound. Across these compounds the four disagree by up to
886-fold, which is why the notebooks state which f_u they use every time.

### `albumin_ka.csv` (361 rows)
From `db/protein_binding.csv`. Serum albumin rows, human **and rat** (notebook
2 fits both species). Units differ by study — some report log K_a, some K_a in
M⁻¹, some a K_d in µM/mM/M — so all are normalised to **M⁻¹ here, once**,
rather than in each notebook. The `study` and `method` columns are kept so
single-study and single-method fits can be taken.

### `rat_half_life.csv` (8 rows)
From `db/species_decomposition.csv`, the human/rat rows. Animal rows are
**male** (matching Abraham), measured, at the **lowest dose reported**, since
several of these compounds show dose-dependent clearance. One study per
compound, named in the `source` column.

### `binding_logd_human.csv` (139 rows)
From `db/combined/binding.csv`, `measure == "log D"`, human. Carries albumin,
gamma-globulin and L-FABP.

> **Keep comparisons within one study.** Three studies report albumin on this
> basis (Fischer 28 compounds, Muensterman 82, Bischel 1) but only Fischer
> reports globulin. Pooling albumin across studies and comparing it to
> Fischer's globulin manufactures a crossover above C11 that the paired data
> do not contain: Muensterman's albumin sits ~0.75 log units below Fischer's
> on exactly those compounds, which flips the sign of (globulin − albumin) for
> PFDoDA (−0.24 within Fischer, +0.13 pooled) and PFDS (−0.09 against +0.29).
> The `study` column exists so this cannot happen by accident. The same
> confound was identified and corrected for L-FABP elsewhere in this review.

> **Reconciled against the breadth-first extract.** `db/albumin_logK_shareable.xlsx`
> (448 rows) is a *different kind of file*, not an older version of this one:
> it is deliberately maximal, built to show how much the literature disagrees,
> and its own notes say "do not take a mean down a column". The two share 266
> keys and disagree on log K for 17. `scripts/reconcile_logk.py` establishes
> that both apply the Kd→log K conversion correctly (worst deviation 0.0006
> log), so every disagreement is an input disagreement about Kd — and that
> **all 17 are the same thing: a condition selection.** These studies report
> one compound at several temperatures or ionic strengths. The shareable
> extract takes the first row of each series; the curated table takes the
> physiological one, every time:
>
> | source | what varies | shareable | curated |
> |---|---|---|---|
> | Gao 2025 (10 rows) | added NaCl, 0 → 80 mM | 0 mM | **80 mM** |
> | Qin 2010 (2) | 300 / 310 / 320 K | 300 K | **310 K** |
> | Chen 2020 (2) | 296 / 303 / 310 K | 296 K | **310 K** |
> | Moro 2022 (3) | 298 / 310 K | 298 K | **310 K** |
>
> 310 K is body temperature, and 80 mM added NaCl is the nearest Gao offers to
> plasma ionic strength. For a toxicokinetic model that is the right choice,
> and it is plainly deliberate. It also explains the one disagreement that
> runs the other way: HFPO-DA binds *more* tightly at 310 K (Kd 19 → 9.9 µM),
> so the same rule raises its log K while lowering everyone else's.
>
> Impact: the median Test 3 slope is −0.473 either way. **The curated values
> stand, and the selection rule is the reason.**

### `tissue_fu_human.csv` (80 rows)
From `db/protein_binding.csv`, human tissue-homogenate rows (Ryu 2024). These
are **whole-homogenate** unbound fractions — total tissue protein — so they
already contain L-FABP and everything else in the tissue. Adding purified
L-FABP constants on top would double-count, which is why the notebooks say
L-FABP belongs in neither the plasma term nor the tissue term.

### `albumin_logk_loading.csv` (288 rows) — *user-supplied, primary*
From `db/albumin_logK_Kd.xlsx`, the curated albumin partition-coefficient
table: 288 rows, 20 studies, 63 compounds, human and bovine. **This is the
primary albumin source and supersedes the loading column previously taken from
`db/combined/binding.csv`**, which carried a ligand:protein ratio *(max)*
rather than the ratio each constant was actually measured at. The replacement
took Test 3 from 3 fittable compounds to 24.

The workbook's own Notes sheet states the conversion used:

> `log K = log10(1e9 / M) + log n − log Kd(µM)`, M = 66,463 g/mol.
> Quenching rows use the paper's own fitted exponent, which is not a counted
> site.

The `route` column preserves that distinction, and the notebooks drop
quenching rows before fitting.

> **Loading is a property of the study, not of "the literature".** It spans
> 5×10⁻⁴ to 150 ligands per albumin, median 2. Fischer 2024 measures at 0.004
> and Han 2003 at 60 — so equation (1)'s free-site assumption is exact in the
> first and violated by 650-fold in the second. Any statement about "the
> assay loading" that does not name a study is wrong.

### `abraham2024_clearance_routes.csv` (4 rows)
Abraham 2024 Table 4: urinary, total and faecal clearance in mL/min as
published. Needed for the faecal correction. For PFDoDA, 60% of elimination
is faecal and the urinary clearance was below detection — which is why an
earlier version of this analysis, which attributed total clearance to the
kidney, wrongly reported PFDoDA as net-secreting.

---

## Two tables deliberately *not* exported

`db/human_tubular_factor.csv` and `db/human_tk_models.csv` are pipeline
outputs, and the notebooks used to read them. They now recompute both from
`human_tk.csv` instead:

```
T      = cl / (fu * GFR)                 # equation (2), inverted
t_pred = ln2 * vd / (fu * GFR)           # equation (4) with T = 1
```

This reproduces the stored values on all nine compounds (worst deviation
0.005%, better than the stored files' own rounding) and means a derivation
notebook derives rather than reads. If you want to check this yourself, that
is the first cell of notebook 1.
