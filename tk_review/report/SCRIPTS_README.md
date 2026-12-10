# TK modelling scripts — what each does and how to run

All scripts are **idempotent** (verified over three consecutive runs each) and
write only into `db/`. Run from the `tk_review/` directory:

```
python3 -I scripts/<name>.py
```

The `-I` flag is deliberate: it isolates the interpreter so nothing is picked
up from the working directory.

## Rebuilding the report and the manuscript

`sh scripts/build_all.sh`, from `tk_review/`. It regenerates the notebook,
splices every generated block into `ALBUMIN_TK_TWO_MODELS.md` and
`PAPER_ALBUMIN_DRAFT.md`, resolves the `<!--v:key-->` prose spans, runs the
two consistency gates, and renders three PDFs.

**Wait for the stamp, not for the process.** The PDFs are written last, so a
build that looks finished may not be, and `pgrep -f build_all.sh` is not a
usable test — it matches any shell whose command line mentions the script,
including the one doing the checking. Instead:

```
test -f build/.build-complete       # the only reliable "finished"
```

The stamp is deleted when the build starts and written when it succeeds,
carrying the UTC time and the git HEAD it was built from. The last line of
output is also a sentinel, `BUILD COMPLETE ...`. A failed step leaves
neither, so no stamp means "not finished" — still running, or broken.

Committing on a guess instead of the stamp once paired a current
`PAPER_ALBUMIN_DRAFT.md` with the PDF from the previous build: the markdown
said the 1/n term carries 10% of the variance and the PDF still said 11%.

Two other properties worth knowing:

- **Each PDF is rendered to `<name>.partial.pdf` and moved into place**, so
  an interrupted render cannot leave a truncated file where a commit would
  pick it up. Verified by killing a render mid-flight: the committed PDF was
  byte-identical afterwards.
- **One build at a time.** `build/.build-lock` is a directory, since `mkdir`
  either creates it or fails atomically. A build killed outright leaves the
  lock; rerun with `BUILD_FORCE=1` to clear it.

Generated output is reproducible run to run. Where a table iterates a Python
`set`, it sorts on a key that includes the compound name — sorting on carbon
number alone made PFPeA and PFPeS swap rows between builds, because string
hashing is randomised per process.

## Run order

The scripts are independent of each other — each reads from `db/` and writes
new files — so they can be run in any order. They were *developed* in the
order below, and the narrative only makes sense that way.

| # | script | what it establishes |
|---|---|---|
| 25 | `stage25_binding_only_tk.py` | Binding-only mechanistic model. f_u from K_a, T = 1, nothing fitted. Fails; the two-link decomposition shows binding-derived f_u misses measured f_u by a median 10.6-fold. |
| 26 | `stage26_albumin_only_model.py` | Fitted `log t½ ~ log K_a`, leave-one-out. Human 2.4–5.7×. The slope diagnostic fails: mechanism requires +1, the arms give +0.49 to +2.56, and Fan's two methods in one paper reverse sign (−1.30 / +1.45). |
| 27 | `stage27_tk_tiers_and_qsar.py` | Tiered TK model on all measured inputs, QSAR separate. **Superseded by 28–30** but retained: it is where the renal-clearance screen (7 of 26 values exceed total clearance) and the rat renal-fraction conflict (91.4% vs 9.0%) were found. |
| 28 | `stage28_human_tk_and_qsar.py` | Human-only models M1a–M1d plus QSAR, on Ryu f_u and T from total clearance. **Two claims here were later withdrawn** — see 29. |
| 29 | `stage29_pfdoda_and_fu_consensus.py` | PFDoDA verified at source; the faecal-route correction (eq. 7); the four-source f_u consensus and the recommendation of Smeltz. |
| 30 | `stage30_rerun_corrected.py` | The models re-run on renal-only T with Smeltz f_u, stratified by chain length. The ranking reversal between regimes. **This is the current result.** |
| 31 | `stage31_binding_gaps.py` | Three tests of the binding/half-life link: V_d from tissue binding (fails against the null), gamma-globulin (one compound), the loading regime (8 decades, cannot be closed). |

## The notebooks

`notebooks/` holds the same three attempts as runnable Jupyter notebooks, with
the equations derived in LaTeX and the figures plotted inline. They read the
same `db/` CSVs as the scripts and compute everything from scratch — nothing is
copied across — so a disagreement between a notebook and a script is a real
disagreement, which is how the gamma-globulin method confound was found.

| notebook | equations | what it plots |
|---|---|---|
| `01_attempt1_binding_only.ipynb` | (1)–(5) | the two-link decomposition; where each link fails |
| `02_attempt2_fitted_regression.ipynb` | (6)–(7) | fitted slopes against the +1 the mechanism requires |
| `03_attempt3_mechanistic.ipynb` | (8)–(10) | model comparison; the n-cancellation |
| `04_gap_tests.ipynb` | (11)–(13) | the three gap tests, each against its null |

Regenerate them with `python3 scripts/build_albumin_notebooks.py` (needs
`nbformat`; on this machine that is `/usr/bin/python3`, not `python3`). The
generator is the source of truth — edit it, not the `.ipynb` files, or your
changes are overwritten on the next build. Run order does not matter; each is
self-contained.

**Scope.** Straight-chain PFCA/PFSA with 4–12 carbons, defined by name as
`CORE_PFAS` in the notebook prelude. Fluorotelomers, ethers, sulfonamides and
Cl-PFESAs are excluded because they bind by different chemistry.

**Data.** The notebooks read only `../../Data`, built by
`scripts/export_notebook_data.py` from `db/`. The primary albumin source is
`db/albumin_logK_Kd.xlsx` (288 rows, 20 studies), which records the
ligand:protein ratio each constant was *measured* at. See `Data/PROVENANCE.md`.

## The derivations document

`report/ALBUMIN_TK_DERIVATIONS.md` derives all sixteen equations from their
starting assumptions, with each assumption named and each result quoted from
the notebooks. Build it with the **maths-capable** renderer:

```
python3 -I scripts/md_to_pdf_math.py \
    report/ALBUMIN_TK_DERIVATIONS.md report/ALBUMIN_TK_DERIVATIONS.pdf
```

`md_to_pdf.py` cannot be used for that document: it prints `$f_u$` literally
and silently eats a `<` inside maths. `md_to_pdf_math.py` goes through pandoc
and headless Chromium with a **local MathJax**, so `\boxed`, `\underbrace`
and `\tag` all typeset properly in real TeX fonts and nothing is fetched from
the network. It needs one system package:

```
apt-get install -y libjs-mathjax
```

The script checks for pandoc, Chromium and MathJax by name and prints the fix
if one is missing. (Native MathML was tried first and rejected: the browser
falls back to a non-maths font, and pandoc parses `\tag` then drops it, so
every equation number vanished silently.)

## Two things to know before reading the outputs

**Stage 28 contains two withdrawn claims.** It reports PFDoDA as net
secreting (T = 3.08) and gives a single pooled model ranking. Stage 29 showed
the first was an artefact of attributing total clearance to the kidney — 60%
of PFDoDA's elimination is faecal and its urinary clearance was below
detection — and Stage 30 showed the second conceals a regime reversal. Read 28
for the method, 30 for the numbers.

**Stage 30's pooled numbers are worse than Stage 28's** (M1b 2.1× → 3.8×).
That is not a regression. Stage 28's lower numbers came from a tubular factor
that credited the kidney with the faecal route, and from an f_u whose T
happens to be more uniform across compounds. A model is not improved by an
input that is wrong in a convenient direction.

## Rebuilding the documents

```
python3 -I scripts/make_paper_figures.py            # figures/paper_fig1..8.png
python3 -I scripts/md_to_pdf.py report/PAPER_DRAFT.md report/PAPER_DRAFT.pdf
python3 -I scripts/md_to_pdf.py report/ALBUMIN_TK_SUMMARY.md report/ALBUMIN_TK_SUMMARY.pdf
```

Figure paths in the markdown are `../figures/paper_figN.png`, resolved
relative to `report/`. If a build reports success but the PDF is ~75 KB
rather than ~900 KB, the figures did not resolve and the PDF will contain
`[missing figure]` placeholders — check with `pdftotext`.

## The Route-vocabulary hazard

Several scripts classify a binding measurement by matching prose inside the
`Route` column, with a silent fallback branch. The two albumin workbooks spell
the same routes differently:

| route | `albumin_logK_Kd.xlsx` (curated) | `albumin_logK_shareable.xlsx` |
|---|---|---|
| ITC | `ITC, one set of sites, 37 C` | `converted; n counted by ITC` |
| paper's own fit | `n = 1 by single-site model` | `converted; n = 1 fixed by the paper's single-site model, …` |
| | `n fitted by binding isotherm` | `converted; n fitted by the paper from its own binding isotherm, …` |
| reader's assumption | `n = 1 assumed` | `converted; n = 1 assumed by the reader, the paper reports none` |
| Qin anchor | `measured directly` | `measured; Qin Table S6 equation at IC10,free = …` |

**A stale test does not raise. It relabels.** This bit four times in one
session: ITC and isotherm rows reported as "n = 1 assumed" in the route-split
figure; the Qin anchor silently vanishing from its comparison figure; and —
the costly one — `fu_physiological.py` collapsing two preference tiers into
one, which moved human PFBA's chosen coefficient and its unbound fraction from
0.16 to 0.81 against a measured 0.093.

Three rules, applied to every script that has been through this:

1. **Key on `Source`, not on `Route`,** when you mean "which study is this".
2. **Collect unmatched values and fail**, rather than letting the fallback
   absorb them. `make_route_and_loading_figures.py` and
   `fu_physiological.py` both now refuse with the offending strings listed.
3. **Prefer a column to a sentence.** The curated table carries the operating
   concentration and the loading as data; older files buried them in prose.

Swept and clear: `albumin_loading_data.py` (already keys Qin on `Source`),
`albumin_chainlength_data.py` (substring tests that match both vocabularies),
`what_drives_albumin_spread.py` (reads the old-vocabulary snapshot, and its
tests match it). Not applicable: `make_figures.py` (its "route" is gavage vs
IV dosing), `stage17_renal_only_decomposition.py` (prose only),
`albumin_shareable.py` (defines the vocabulary rather than consuming it).

## One standing caution

Do **not** regression-test by looping over `scripts/*.py`. Several of the
older ingestion scripts are not idempotent and will corrupt
`db/protein_binding.csv`. The seven scripts listed above are safe; run them
individually.

## Where the numbers live

| file | contents |
|---|---|
| `db/stage30_summary.csv` | current model results, by stratum |
| `db/stage30_T_smeltz.csv` | the f_u and tubular factor each model used, with per-compound f_u provenance |
| `db/stage30_vs_stage28.csv` | what the two corrections changed |
| `db/human_fu_consensus.csv` | four human f_u sources, per-compound spread, consensus |
| `db/abraham2024_route_split.csv` | Abraham Table 4: urinary / total / faecal clearance |
| `db/human_tubular_factor_renal.csv` | tubular factors before and after the faecal correction |
| `db/stage31_*.csv` | the three binding-gap tests |

## The two numbers worth carrying forward

On the four long-chain compounds with a determined tubular factor, a
structure-only regression on chain length predicts human half-life to
**1.5-fold** and a one-parameter mechanistic model to **2.2-fold**. On the
short and mid chains the same two give **23.5-fold** and **8.2-fold**. The
ranking reverses; neither model is generally better.

And the ceiling: replacing a measured unbound fraction with one computed from
albumin binding moves the prediction 2.2-fold → 2.1-fold, while supplying a
tubular factor moves it 62-fold → 2-fold. The binding side is not what limits
this model.
