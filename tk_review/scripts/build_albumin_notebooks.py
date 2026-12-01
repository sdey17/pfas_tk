#!/usr/bin/env python3
"""Generate the albumin-TK notebooks.

    /usr/bin/python3 scripts/build_albumin_notebooks.py

Writes notebooks/01..04*.ipynb. Idempotent: regenerating produces identical
files. Run with /usr/bin/python3 (3.13), which carries nbformat; the
notebooks themselves also need matplotlib, which both interpreters have.
"""
import nbformat as nbf
import pathlib

HERE = pathlib.Path(__file__).resolve().parent.parent
OUT = HERE / "notebooks"
OUT.mkdir(exist_ok=True)

# Palette validated with the dataviz skill's validator:
#   node scripts/validate_palette.js "#2a78d6,#eb6834,#1baf7a" --mode light --pairs all
#   PASS lightness, chroma, CVD (worst all-pairs dE 9.2 deutan), normal-vision 24.0
#   WARN contrast: #1baf7a at 2.82 vs white -> relief required, so every
#        series carries a direct label in addition to the legend.
PRELUDE = '''# ---------------------------------------------------------------- setup
# Every CSV this notebook reads lives in ../../Data and nothing else is needed.
# Data/PROVENANCE.md says where each file came from and what was filtered out.
import math
import pathlib
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

DATA = pathlib.Path("../../Data")
assert DATA.is_dir(), f"expected the data folder at {DATA.resolve()}"

# --- physiology ------------------------------------------------------------
LN2 = math.log(2.0)
GFR_HUMAN = 2570.0        # mL/day/kg, the volunteer in Abraham 2024
ALBUMIN_M = 6.0e-4        # mol/L, plasma albumin
C_ALB_KG_L = 0.0383       # kg albumin per L plasma (38.3 g/L, same subject)
C_GLOB_KG_L = 0.012       # kg gamma-globulin per L (assumed; see Test 2)

# --- plotting: three hues, assigned in order, never cycled -----------------
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
CAT = [BLUE, ORANGE, AQUA]
INK, MUTED, GRID = "#1a1a1a", "#6b6b6b", "#e4e4e4"
mpl.rcParams.update({
    "figure.dpi": 120, "savefig.dpi": 120,
    "font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
    "axes.edgecolor": MUTED, "axes.linewidth": 0.8,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.axisbelow": True, "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "text.color": INK, "axes.labelcolor": INK,
    "legend.frameon": False, "figure.facecolor": "white",
})


def gmean(values):
    """Geometric mean -- the right average for a quantity read as a fold."""
    values = list(values)
    return 10 ** (sum(math.log10(v) for v in values) / len(values))


def fu_from_ka(ka, n=2):
    """Equation (1): unbound fraction from an association constant."""
    return 1.0 / (1.0 + n * ALBUMIN_M * ka)


def fold(predicted, observed):
    """Fold error, always >= 1; direction discarded."""
    return max(predicted / observed, observed / predicted)


def label_right(ax, x, y, text, color):
    """Direct label; the aqua fails the 3:1 contrast check without one."""
    ax.annotate(text, (x, y), xytext=(6, 0), textcoords="offset points",
                color=color, fontsize=9, va="center")


# --- scope -----------------------------------------------------------------
# Straight-chain perfluoroalkyl carboxylic (PFCA) and sulfonic (PFSA) acids
# with 4 to 12 carbons: the well-studied PFAS, and the set the human TK data
# covers. Keeping to one homologous series means a chain-length term is a
# chain-length term; fluorotelomers, ethers (HFPO-DA, ADONA), sulfonamides and
# Cl-PFESAs bind by different chemistry and are excluded by name, not by a
# filter on the numbers.
CORE_PFAS = {
    "PFBA": 4, "PFPeA": 5, "PFHxA": 6, "PFHpA": 7, "PFOA": 8,
    "PFNA": 9, "PFDA": 10, "PFUnDA": 11, "PFDoDA": 12,
    "PFBS": 4, "PFPeS": 5, "PFHxS": 6, "PFHpS": 7, "PFOS": 8,
    "PFNS": 9, "PFDS": 10, "PFUnDS": 11, "PFDoDS": 12,
}


def in_scope(frame, column="chemical"):
    """Keep only the n = 4-12 PFCA/PFSA rows."""
    return frame[frame[column].isin(CORE_PFAS)]


# --- the data --------------------------------------------------------------
# One row per compound: t_half_d, vd_mL_kg, cl_mL_d_kg, fu_ryu, n_carbons.
HUM = pd.read_csv(DATA / "human_tk.csv").set_index("chemical")

# The four independent human binding studies, one column each.
FU = pd.read_csv(DATA / "human_fu_sources.csv").set_index("chemical")
SMELTZ = FU["smeltz"].dropna().to_dict()

# Albumin K_a in M^-1, one row per measurement, human and rat.
KA_ROWS = in_scope(pd.read_csv(DATA / "albumin_ka.csv"))


def albumin_ka(species="human", study=None, method=None):
    """Geometric-mean K_a per compound, filtered as asked."""
    df = KA_ROWS[KA_ROWS["species"] == species]
    if study:
        df = df[df["study"] == study]
    if method:
        df = df[df["method"].str.contains(method, na=False)]
    return df.groupby("chemical")["ka_M"].apply(gmean).to_dict()


KA = albumin_ka("human")        # pooled over studies, the default everywhere

# Rat half-lives, for the two-species comparison in notebook 2.
RAT = pd.read_csv(DATA / "rat_half_life.csv").set_index("chemical")
HALF_LIFE = {"human": HUM["t_half_d"].to_dict(),
             "rat": RAT["t_half_d"].to_dict()}


# Faecal share of total clearance, for the correction in equation (9b).
ROUTES = pd.read_csv(DATA / "abraham2024_clearance_routes.csv")
FECAL = dict(zip(ROUTES["chemical"],
                 ROUTES["cl_faecal_mL_min"] / ROUTES["cl_total_mL_min"]))

print("scope: PFCA/PFSA with %d-%d carbons" % (min(CORE_PFAS.values()),
                                                  max(CORE_PFAS.values())))
print("loaded %d compounds: %s" % (len(HUM), ", ".join(sorted(HUM.index))))'''


def nb(cells):
    n = nbf.v4.new_notebook()
    n.cells = cells
    n.metadata = {
        "kernelspec": {"display_name": "Python 3", "language": "python",
                       "name": "python3"},
        "language_info": {"name": "python"},
    }
    return n


def md(t): return nbf.v4.new_markdown_cell(t)
def co(t): return nbf.v4.new_code_cell(t)


# ===================================================================== NB 1
nb1 = nb([
md(r"""# Attempt 1 — binding alone, nothing fitted

**Question.** Given an albumin association constant $K_a$, can we predict a
human half-life with no fitted parameter?

## The equations

Single-site occupancy. For protein $P$ and ligand $L$ with
$P + L \rightleftharpoons PL$ and $K_a = \dfrac{[PL]}{[P][L]}$, the unbound
fraction is

$$f_u \;=\; \frac{[L]}{[L]+[PL]} \;=\; \frac{1}{1 + K_a[P]_{\text{free}}}$$

At environmental exposure the ligand is vastly outnumbered by binding sites, so
$[P]_{\text{free}} \approx n[\mathrm{Alb}]$ and

$$\boxed{\;f_u = \frac{1}{1 + n[\mathrm{Alb}]K_a}\;}\tag{1}$$

with $n$ the number of equivalent sites per albumin and $[\mathrm{Alb}]=0.6$ mM.

**Flag that approximation.** $[P]_{\text{free}} \approx n[\mathrm{Alb}]$ says
the ligand never depletes the sites. It is excellent at environmental loading,
and whether it holds in a given *assay* depends entirely on which assay: the
measurements behind these constants span 5×10⁻⁴ to 150 ligands per albumin, so
the sites are essentially empty in some studies and 99.8% full in others. That
is not a footnote. Notebook 4 shows it is an exact, quantifiable, study-by-study
bias, $K_{\text{app}} = K_{\text{true}}(1-\theta)$, which is part of why the
nine albumin studies below disagree 700-fold. Equation (1) and Test 3 are the
same assumption seen from two ends.

### (2) renal clearance, from the filtration balance

Only unbound ligand crosses the glomerulus, so the mass filtered per unit time
is the plasma concentration $C$ times the unbound fraction times the filtration
rate:

$$\text{filtered load} = \mathrm{GFR}\cdot f_u\, C$$

Let $T$ be the share of that load that actually leaves in urine, after whatever
the tubule reabsorbs or adds. Excretion rate is then
$\mathrm{GFR}\cdot f_u\,C\cdot T$, and clearance is excretion rate per unit
plasma concentration, so $C$ divides out:

$$\boxed{\;CL_R = \frac{\mathrm{GFR}\cdot f_u\, C\cdot T}{C}
= f_u \cdot \mathrm{GFR} \cdot T\;}\tag{2}$$

$T=1$ is pure filtration; $T<1$ net reabsorption; $T>1$ net secretion. Note
what $T$ is doing here: it absorbs *everything* the glomerular picture leaves
out, so it is a residual, not a measured transport rate.

### (3) half-life, from the one-compartment ODE

With amount $A = V_d C$ eliminated at a rate proportional to concentration,

$$\frac{dA}{dt} = -CL\cdot C
\qquad\Longrightarrow\qquad
V_d\frac{dC}{dt} = -CL\cdot C
\qquad\Longrightarrow\qquad
\frac{dC}{dt} = -\frac{CL}{V_d}C$$

which integrates to $C(t) = C_0 e^{-kt}$ with $k = CL/V_d$. Setting
$C(t_{1/2}) = C_0/2$ gives $e^{-k t_{1/2}} = \tfrac12$, so
$k\,t_{1/2} = \ln 2$ and

$$\boxed{\;t_{1/2} = \frac{\ln 2}{k} = \frac{\ln 2 \cdot V_d}{CL}\;}\tag{3}$$

This identity is worth pausing on, because it is also a trap: any compilation
that *derives* one of $t_{1/2}$, $V_d$, $CL$ from the other two cannot then be
used to test a model that predicts them. In this project (3) holds to rounding
in all 32 rows of the species compilation, which is why the clearance column
cannot be treated as independent evidence.

Setting $T=1$ — filtration alone, nothing reabsorbed or secreted — and
substituting (1) into (2) into (3):

$$\boxed{\;t_{1/2}^{\text{pred}} = \frac{\ln 2 \cdot V_d}{f_u\,\mathrm{GFR}}
= \frac{\ln 2 \cdot V_d\,(1 + n[\mathrm{Alb}]K_a)}{\mathrm{GFR}}\;}\tag{4}$$

**No parameter is fitted.** Everything on the right is measured or physiological.

## The two-link decomposition

The error factors exactly into two independent links. Both half-lives come from
(3) with the same $V_d$, so $V_d$ and $\ln 2$ cancel and the ratio is just the
inverse ratio of clearances. The prediction used $T=1$ and $f_u^{\text{pred}}$;
the observation carries the true $T$ and $f_u^{\text{obs}}$:

$$t_{1/2}^{\text{pred}} = \frac{\ln 2\, V_d}{f_u^{\text{pred}}\,\mathrm{GFR}\cdot 1},
\qquad
t_{1/2}^{\text{obs}} = \frac{\ln 2\, V_d}{f_u^{\text{obs}}\,\mathrm{GFR}\cdot T}$$

Dividing,

$$\frac{t_{1/2}^{\text{pred}}}{t_{1/2}^{\text{obs}}}
= \frac{f_u^{\text{obs}}\,\mathrm{GFR}\,T}{f_u^{\text{pred}}\,\mathrm{GFR}}
\qquad\Longrightarrow\qquad
\boxed{\;\frac{t_{1/2}^{\text{pred}}}{t_{1/2}^{\text{obs}}}
= \underbrace{\frac{f_u^{\text{obs}}}{f_u^{\text{pred}}}}_{\text{link A: binding}}
\;\times\;
\underbrace{\vphantom{\frac{f^o}{f^p}}T}_{\text{link B: tubule}}\;}\tag{5}$$

**Mind the direction.** The signed identity carries $T$, not $1/T$. Since
$T<1$ for every compound here but PFDoDA, assuming $T=1$ makes the predicted
half-life too *short*, and the size of that error is $1/T$. So the chart below
plots $1/T$ — a fold error, always $\ge 1$ — while the identity above uses $T$.
The cell after it checks (5) numerically rather than asking you to take it on
trust.

Link A asks whether $K_a$ reproduces the *measured* unbound fraction. Link B is
the price of assuming $T=1$. Separating them says which half of the model fails."""),
co(PRELUDE),
co('''# Verify equation (5) rather than trusting it. M1a uses a MEASURED f_u and
# T = 1, so link A is exactly 1 and the identity must collapse to ratio == T.
# If the identity carried 1/T instead, this would disagree by T^2 -- a factor
# of ~20000 on PFOA -- so it is a sharp test of the direction, not a formality.
print("%-8s %12s %10s %10s   %s" % ("cmpd", "t_pred/t_obs", "T", "1/T", "eq (5)"))
worst = 0.0
for c in sorted(HUM.index):
    row = HUM.loc[c]
    # the T=1 prediction of (4), using the MEASURED f_u so link A is exactly 1
    t_pred = LN2 * row["vd_mL_kg"] / (row["fu_ryu"] * GFR_HUMAN)
    ratio = t_pred / row["t_half_d"]
    # T from its definition in (2): the clearance the kidney actually achieves,
    # over the clearance pure filtration would give
    T = row["cl_mL_d_kg"] / (row["fu_ryu"] * GFR_HUMAN)
    rel = abs(ratio - T) / T
    worst = max(worst, rel)
    print("%-8s %12.4f %10.4f %10.1f   %s"
          % (c, ratio, T, 1/T, "= T" if rel < 0.02 else "MISMATCH"))
print()
print("worst relative deviation from T: %.3f%%" % (100*worst))
assert worst < 0.02, "equation (5) does not hold as written"
print("equation (5) verified: the signed ratio carries T, and 1/T is the fold error.")'''),
md("""## Link A — does $K_a$ reproduce the measured $f_u$?

Three human albumin sources, three assumed stoichiometries."""),
co('''rows = []
for src in ("Li et al.", "Chen et al.", "Gao et al."):
    ka = albumin_ka("human", src)
    for n in (1, 2, 3):
        for c, k in sorted(ka.items()):
            if c not in HUM.index: continue
            # Smeltz where it has the compound, Ryu otherwise -- the same
            # f_u the final model uses
            obs = SMELTZ.get(c) or HUM.loc[c, "fu_ryu"]
            pred = fu_from_ka(k, n)
            rows.append(dict(source=src, n=n, chemical=c, nc=HUM.loc[c, "n_carbons"],
                             ka=k, fu_pred=pred, fu_obs=obs,
                             fold=fold(pred, obs)))

f = sorted(r["fold"] for r in rows)
print("link A, f_u fold error over %d rows" % len(rows))
print("  median %.1fx   min %.2fx   max %.0fx" % (f[len(f)//2], f[0], f[-1]))
print()
print("NOTE ON THE REFERENCE f_u. This uses Smeltz where available and Ryu")
print("otherwise, matching the final model. The project's Stage 25 used Ryu")
print("throughout and reported 10.6x; the difference is the f_u source, not")
print("the calculation. Either way it is about an order of magnitude.")'''),
co('''fig, ax = plt.subplots(figsize=(5.4, 5.0))
# Job: compare a prediction against an identity -> scatter with a 1:1 line.
lo, hi = 1e-6, 1.0
ax.plot([lo, hi], [lo, hi], color=MUTED, lw=1.2, zorder=1)
ax.annotate("exact agreement", (3e-2, 3e-2), xytext=(-4, 10),
            textcoords="offset points", color=MUTED, fontsize=9, rotation=45)
for i, src in enumerate(("Li et al.", "Chen et al.", "Gao et al.")):
    s = [r for r in rows if r["source"] == src and r["n"] == 2]
    ax.scatter([r["fu_obs"] for r in s], [r["fu_pred"] for r in s],
               s=34, color=CAT[i], edgecolor="white", linewidth=0.8,
               label=src.replace(" et al.", ""), zorder=3)
    if s:  # direct label, required by the contrast WARN on the aqua
        t = max(s, key=lambda r: r["fu_obs"])
        label_right(ax, t["fu_obs"], t["fu_pred"], src.replace(" et al.", ""), CAT[i])
ax.set(xscale="log", yscale="log", xlim=(lo, hi), ylim=(lo, hi),
       xlabel="measured $f_u$", ylabel="$f_u$ predicted from $K_a$  (n = 2)",
       title="Link A: binding-derived unbound fraction vs measured")
ax.legend(loc="upper left", fontsize=9)
plt.tight_layout(); plt.show()'''),
md("""**Read it against the diagonal, not against a trend.** Points above the line
over-predict $f_u$ (too little binding); below, under-predict. The spread across
the diagonal *is* link A."""),
co('''# Link B: the price of T = 1. T is computed from the compilation's own CL.
print("%-9s %4s %10s %10s %9s" % ("cmpd", "nC", "T", "1/T = link B", "link A"))
for c in sorted(HUM.index, key=lambda x: HUM.loc[x, "n_carbons"]):
    h = HUM.loc[c]
    T = h["cl_mL_d_kg"] / (h["fu_ryu"] * GFR_HUMAN)
    la = [r["fold"] for r in rows if r["chemical"] == c and r["n"] == 2]
    la = gmean(la) if la else float("nan")
    print("%-9s %4d %10.4f %10.1f %12.1f" % (c, h["n_carbons"], T, 1/T, la))'''),
co('''fig, ax = plt.subplots(figsize=(7.0, 4.2))
# Job: compare two magnitudes per category -> paired dots on a log axis,
# not bars (a truncated log baseline makes bar length meaningless).
cs = sorted(HUM.index, key=lambda x: HUM.loc[x, "n_carbons"])
xs = range(len(cs))
lb = [1.0 / (HUM.loc[c, "cl_mL_d_kg"] / (HUM.loc[c, "fu_ryu"] * GFR_HUMAN)) for c in cs]
la = [gmean([r["fold"] for r in rows if r["chemical"] == c and r["n"] == 2] or [1])
      for c in cs]
for x, a, b in zip(xs, la, lb):
    ax.plot([x, x], [a, b], color=GRID, lw=2, zorder=1)
ax.scatter(xs, la, s=40, color=BLUE, zorder=3, label="link A — binding")
ax.scatter(xs, lb, s=40, color=ORANGE, zorder=3, label="link B — tubule (1/T)")
label_right(ax, xs[-1], la[-1], "binding", BLUE)
label_right(ax, xs[-1], lb[-1], "tubule", ORANGE)
ax.axhline(1, color=MUTED, lw=1)
ax.set(yscale="log", xticks=list(xs), xticklabels=cs,
       ylabel="fold error contributed", xlim=(-0.6, len(cs) + 0.9),
       title="Which link carries the failure? (equation 5)")
ax.legend(loc="upper left", fontsize=9)
plt.tight_layout(); plt.show()'''),
md(r"""## What number does binding alone actually give?

Before the fold errors, the blunt version. Equation (4) has no fitted
parameter, so just evaluate it and read the answer in days. A reasonable prior
before looking is "a few days" — albumin binding is strong, so the compound is
mostly protein-bound, so filtration is slow. That prior is **right**, and that
is the problem: the measured half-lives are years.

The cell below evaluates (4) on every human albumin study in the dataset
separately, rather than only the pooled value, because the choice of source
moves the answer and pretending otherwise would hide the real uncertainty."""),
co(r'''ours = set(HUM.index)
sub = KA_ROWS[(KA_ROWS["species"] == "human") & (KA_ROWS["chemical"].isin(ours))]


def binding_only(ka_by_compound, n=2):
    """Equation (4) in days, for the compounds we have a V_d for."""
    return {c: LN2 * HUM.loc[c, "vd_mL_kg"] * (1 + n * ALBUMIN_M * k) / GFR_HUMAN
            for c, k in ka_by_compound.items() if c in HUM.index}


print("BINDING-ONLY HALF-LIFE BY ALBUMIN SOURCE   (n = 2, T = 1, nothing fitted)")
print("%-28s %7s %11s %14s" % ("albumin study", "n cmpd", "median K_a", "t_half (days)"))
for s, g in sorted(sub.groupby("study")):
    K = g.groupby("chemical")["ka_M"].apply(gmean)
    if len(K) < 3:
        continue
    print("%-28s %7d %11.3g %14.2f"
          % (s, len(K), K.median(), gmean(binding_only(K.to_dict()).values())))

pooled = binding_only(KA)
print()
print("pooled over all studies        %.2f days" % gmean(pooled.values()))
print("MEASURED, same compounds      %.0f days  (%.1f years)"
      % (gmean(HUM["t_half_d"]), gmean(HUM["t_half_d"]) / 365))
print()
print("stoichiometry moves it, but not by three orders of magnitude:")
for n in (1, 2, 3, 6):
    print("   n = %d  ->  %.2f days" % (n, gmean(binding_only(KA, n).values())))'''),
co(r'''# The same equation PER COMPOUND, which is the view that matters for any
# single PFAS. K_a range is across studies, and it is the width of that range
# -- not the central value -- that the per-study table above was showing.
print("%-8s %3s %11s %17s %7s %9s %9s %8s"
      % ("PFAS", "nC", "K_a", "K_a range", "V_d", "pred (d)", "meas (d)",
         "shortfall"))
rows_pc = []
for c in sorted(HUM.index, key=lambda x: (HUM.loc[x, "n_carbons"], x)):
    g = KA_ROWS[(KA_ROWS["species"] == "human") & (KA_ROWS["chemical"] == c)]
    if g.empty:
        continue
    K = gmean(g["ka_M"])
    vd = HUM.loc[c, "vd_mL_kg"]
    pred = LN2 * vd * (1 + 2 * ALBUMIN_M * K) / GFR_HUMAN
    meas = HUM.loc[c, "t_half_d"]
    rows_pc.append((c, HUM.loc[c, "n_carbons"], K, pred, meas))
    print("%-8s %3d %11.3g %8.2g-%-8.2g %7.0f %9.2f %9.0f %7.0fx"
          % (c, HUM.loc[c, "n_carbons"], K, g["ka_M"].min(), g["ka_M"].max(),
             vd, pred, meas, meas / pred))

print()
print("geometric mean    predicted %.2f d    measured %.0f d    shortfall %.0fx"
      % (gmean([r[3] for r in rows_pc]), gmean([r[4] for r in rows_pc]),
         gmean([r[4] for r in rows_pc]) / gmean([r[3] for r in rows_pc])))
print()
print("The shortfall is not uniform: 28x for PFBA, 2340x for PFOA. It is the")
print("compounds the kidney reabsorbs hardest that binding misses worst, which")
print("is the tubule's signature, not the binding's.")'''),
md(r"""**So "about three days" is a fair reading of the albumin data** — Li's
constants give 2.9 days, Chen's 5.0, and six sites per albumin on the pooled
constants give 2.8. The pooled two-site answer is nearer 1 day. Across the nine
studies the binding-only prediction spans 0.05 to 36 days, a 700-fold range
that is entirely disagreement between albumin assays.

And that range is the point. **Every value in it is in days, and the measured
half-lives are in years** — PFOA 2011 days against 0.9 predicted, PFHxS 1635
against 0.8. Being wrong by 700-fold about $K_a$ barely matters when the thing
you are predicting is wrong by 2000-fold. Binding is not the term that sets a
PFAS half-life, and no improvement in albumin chemistry will make it so.

What does set it is the tubule: the kidney reabsorbs most of what it filters,
and that is a factor of $1/T$, typically 20–150 here, applied on top. Attempt 3
supplies it and the prediction lands within about 2-fold."""),

md("""## What Attempt 1 establishes

A binding constant alone cannot supply a half-life to better than about an order
of magnitude on link A, and link B — the tubule — is the larger term for nearly
every compound. **The dimensional problem is the deeper one**: $K_a$ carries
units of M⁻¹ and $t_{1/2}$ carries time, so without $V_d$ and GFR there is no
route from one to the other at all. Attempt 2 abandons the derivation and
calibrates instead."""),
])

# ===================================================================== NB 2
nb2 = nb([
md(r"""# Attempt 2 — a fitted regression on the binding constant

**Question.** If the mechanism will not deliver a half-life, will a calibration?

## The equations

Abandon (4) and fit a power law between half-life and binding:

$$\boxed{\;\log_{10} t_{1/2} = a + b\,\log_{10} K_a\;}\tag{6}$$

$a$ and $b$ are fitted per species on one binding source, and scored
**leave-one-out** so each compound is predicted from a fit that excluded it.

## The slope is a diagnostic, and mechanism fixes its value

This is the useful part. Return to (4). In the tight-binding limit
$n[\mathrm{Alb}]K_a \gg 1$, so $f_u \approx \dfrac{1}{n[\mathrm{Alb}]K_a}$ and

$$t_{1/2} \;=\; \frac{\ln 2\, V_d}{f_u\,\mathrm{GFR}\,T}
\;\approx\; \frac{\ln 2\, V_d\, n[\mathrm{Alb}]}{\mathrm{GFR}\,T}\;K_a$$

If $V_d$, GFR and $T$ do not themselves track $K_a$, then $t_{1/2} \propto K_a$,
so taking logs

$$\log_{10} t_{1/2} = \text{const} + \underbrace{1}_{b}\cdot\log_{10}K_a
\qquad\Longrightarrow\qquad \boxed{\,b = +1\,}\tag{7}$$

**So the fitted slope is testable against a prediction.** A slope far from $+1$
means either those three terms *do* track binding, or the binding numbers are
not measuring what the model assumes. A slope of the *wrong sign* means the
relationship is not reporting binding at all."""),
co(PRELUDE),
co('''def fit(xs, ys):
    """Ordinary least squares for y = a + b x."""
    n = len(xs)
    mx, my = sum(xs)/n, sum(ys)/n
    sxx = sum((x-mx)**2 for x in xs)
    if sxx == 0: return None
    b = sum((x-mx)*(y-my) for x, y in zip(xs, ys)) / sxx
    return my - b*mx, b

HL = HALF_LIFE
ARMS = [("human", "Li (fluorescence)", "Li et al.", None),
        ("human", "Chen (dialysis)",   "Chen et al.", None),
        ("human", "Gao (dialysis)",    "Gao et al.", None),
        ("rat",   "Fan (ultrafiltration)", "Fan et al.", "ultrafiltration"),
        ("rat",   "Fan (calorimetry)",     "Fan et al.", "isothermal")]

arms = []
for sp, lab, study, meth in ARMS:
    ka = albumin_ka(sp, study, meth)
    pairs = sorted((c, k) for c, k in ka.items() if c in HL[sp])
    if len(pairs) < 4: continue
    xs = [math.log10(k) for _, k in pairs]
    ys = [math.log10(HL[sp][c]) for c, _ in pairs]
    a, b = fit(xs, ys)
    my = sum(ys)/len(ys)
    r2 = 1 - sum((ys[i]-(a+b*xs[i]))**2 for i in range(len(ys))) \\
             / sum((y-my)**2 for y in ys)
    folds = []
    for i in range(len(pairs)):
        f2 = fit([xs[j] for j in range(len(xs)) if j != i],
                 [ys[j] for j in range(len(ys)) if j != i])
        folds.append(10 ** abs((f2[0] + f2[1]*xs[i]) - ys[i]))
    folds.sort()
    arms.append(dict(species=sp, label=lab, n=len(pairs), a=a, b=b, r2=r2,
                     xs=xs, ys=ys, chems=[c for c, _ in pairs],
                     loo_med=folds[len(folds)//2], loo_worst=folds[-1]))

print("%-24s %-6s %3s %7s %7s %9s %10s" % ("arm","species","n","slope","r2","LOO med","LOO worst"))
for A in arms:
    print("%-24s %-6s %3d %+7.2f %7.3f %8.1fx %9.1fx"
          % (A["label"], A["species"], A["n"], A["b"], A["r2"],
             A["loo_med"], A["loo_worst"]))'''),
co('''fig, axes = plt.subplots(1, 2, figsize=(10.4, 5.0))
# Job: show a relationship and its fitted slope -> scatter + fitted line.
for ax, sp in zip(axes, ("human", "rat")):
    sub = [A for A in arms if A["species"] == sp]
    assert len(sub) <= len(CAT), "would repeat a hue; use small multiples"
    for i, A in enumerate(sub):
        col = CAT[i]
        ax.scatter(A["xs"], A["ys"], s=30, color=col, edgecolor="white",
                   linewidth=0.8, zorder=3, label=A["label"])
        lo, hi = min(A["xs"]), max(A["xs"])
        ax.plot([lo, hi], [A["a"]+A["b"]*lo, A["a"]+A["b"]*hi],
                color=col, lw=2, zorder=2)
        label_right(ax, hi, A["a"]+A["b"]*hi,
                    "b = %+.2f" % A["b"], col)
    # the mechanistic reference slope of +1, anchored at each panel's centre
    if sub:
        cx = sum(sum(A["xs"]) / len(A["xs"]) for A in sub) / len(sub)
        cy = sum(sum(A["ys"]) / len(A["ys"]) for A in sub) / len(sub)
        xr = [min(min(A["xs"]) for A in sub), max(max(A["xs"]) for A in sub)]
        ax.plot(xr, [cy + 1*(x-cx) for x in xr], color=MUTED, lw=1.4,
                dashes=(5, 3), zorder=1)
        # anchor the reference label at the LEFT end, away from the fitted
        # slope labels which all sit at the right
        ax.annotate("slope +1\\n(mechanism)", (xr[0], cy + 1*(xr[0]-cx)),
                    xytext=(2, -22), textcoords="offset points",
                    color=MUTED, fontsize=8.5, ha="left")
    ax.set(xlabel="$\\\\log_{10} K_a$  (M$^{-1}$)",
           ylabel="$\\\\log_{10} t_{1/2}$  (days)",
           title="%s albumin arms" % sp.capitalize())
    # legend outside the data region: every panel has points in all corners
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), fontsize=9,
              ncol=len(sub))
    ax.margins(x=0.13, y=0.13)
plt.tight_layout(); plt.show()'''),
md("""**The rat panel is the result.** Fan's two methods come from *one paper* and
their fitted slopes differ in **sign**. A relationship whose direction depends on
which assay supplied $K_a$ is not reporting a property of the binding."""),
co('''fig, ax = plt.subplots(figsize=(6.6, 3.6))
# Job: compare each fitted slope against a single reference value -> dot plot
# with a reference line. One series, so no legend; the title names it.
order = sorted(arms, key=lambda A: A["b"])
ys = range(len(order))
ax.axvline(1.0, color=MUTED, lw=1.4, dashes=(5, 3))
ax.annotate("mechanism requires +1", (1.0, len(order)-0.4), xytext=(6, 0),
            textcoords="offset points", color=MUTED, fontsize=9)
ax.axvline(0, color=INK, lw=0.9)
for y, A in zip(ys, order):
    col = ORANGE if A["b"] < 0 else BLUE
    ax.plot([0, A["b"]], [y, y], color=col, lw=2, alpha=0.5, zorder=2)
    ax.scatter([A["b"]], [y], s=52, color=col, zorder=3)
ax.set(yticks=list(ys), yticklabels=[A["label"] for A in order],
       xlabel="fitted slope $b$ of $\\\\log_{10}t_{1/2}$ on $\\\\log_{10}K_a$",
       xlim=(-2.0, 3.1),
       title="The slope diagnostic: five arms against one prediction")
plt.tight_layout(); plt.show()'''),
md("""## What Attempt 2 establishes

The calibration buys accuracy and costs the mechanism. $a$ and $b$ have no
physiological reading, they differ between species, and because they are
estimated *from* half-lives the model cannot be carried to a species whose
half-lives are the unknown — which is the usual reason for wanting it.

And the diagnostic fails: the human slopes span a fivefold range on the same
nine compounds, and the two rat arms disagree in sign."""),
])

# ===================================================================== NB 3
nb3 = nb([
md(r"""# Attempt 3 — binding-derived $f_u$ inside the mechanistic model

**Question.** Keep the mechanism, fit *one* parameter, and let binding supply
$f_u$. Does binding then earn its place?

## The equations

Keep (2) and (3), but let the tubular factor be a single fitted constant
$\hat{T}$ and take $f_u$ from binding via (1):

$$\boxed{\;t_{1/2} = \frac{\ln 2 \cdot V_d}{f_u(K_a)\cdot \mathrm{GFR}\cdot \hat{T}}\;}\tag{8}$$

$\hat{T}$ is the geometric mean of the observed tubular factors over the
*training* compounds, and it must be derived with the **same** $f_u$ the model
then divides by, or two different definitions enter one prediction:

$$\hat{T} = \Big(\textstyle\prod_{i \in \text{train}} T_i\Big)^{1/|{\rm train}|},
\qquad
T_i = \frac{CL_i\,(1-\varphi_i)}{f_u(K_{a,i})\cdot \mathrm{GFR}}\tag{9}$$

where $\varphi_i$ is the measured faecal fraction of total clearance (Abraham
2024 Table 4), so $T_i$ is renal-only.

**Why the faecal correction is an inequality.** Total clearance is the sum over
all routes, $CL = CL_{\text{renal}} + CL_{\text{faecal}} + CL_{\text{other}}$.
Removing the measured faecal part leaves
$CL(1-\varphi) = CL_{\text{renal}} + CL_{\text{other}}$, so

$$CL_{\text{renal}} \;\le\; CL\,(1-\varphi)\tag{9b}$$

with equality only if no third route exists. $T_i$ above is therefore an
**upper bound** on the tubular factor, not an estimate of it. Everything
below that calls something a tubular factor means this bound.

**Why a geometric mean and not an arithmetic one.** $T$ enters (8)
multiplicatively, and the quantity being scored is a *fold* error, so the
natural error scale is $\log T$. The mean that minimises squared error in
$\log T$ is the geometric mean, and it is the only choice that makes the model
invariant to whether you work in $T$ or $1/T$ — an arithmetic mean of $T_i$
and an arithmetic mean of $1/T_i$ disagree, and across these compounds $T$
spans two orders of magnitude, so they disagree substantially. The same
argument is why every fold error in these notebooks is summarised by a median
or geometric mean, never a plain average.

## Why the number of binding sites cancels

Write $\beta_i = n[\mathrm{Alb}]K_{a,i}$, so that (1) is
$f_{u,i} = 1/(1+\beta_i)$. Note $\beta_i \propto n$ exactly — that is the only
way $n$ enters.

**Step 1 — what $\hat{T}$ becomes.** Substituting $f_u$ into (9),

$$T_i = \frac{CL_i(1-\varphi_i)}{f_{u,i}\,\mathrm{GFR}}
      = \underbrace{\frac{CL_i(1-\varphi_i)}{\mathrm{GFR}}}_{\textstyle c_i\;
        (\text{no } n)}\,(1+\beta_i)$$

so $\hat{T} = \big[\prod_i c_i(1+\beta_i)\big]^{1/N}$, and all the
$n$-dependence sits in the $(1+\beta_i)$ factors.

**Step 2 — what the prediction becomes.** Putting that into (8), the predicted
half-life for compound $j$ is

$$t_{1/2,j} = \frac{\ln 2\, V_{d,j}}{f_{u,j}\,\mathrm{GFR}\,\hat{T}}
= \frac{\ln 2\, V_{d,j}}{\mathrm{GFR}}\cdot
\frac{1+\beta_j}{\big[\prod_i c_i(1+\beta_i)\big]^{1/N}}$$

**Step 3 — the limit.** If every compound binds tightly, $\beta_i \gg 1$ and
$(1+\beta_i)\to\beta_i \propto n$. Then the numerator is $\propto n$ and the
geometric mean in the denominator is $\propto n$ as well, so

$$\frac{1+\beta_j}{\big[\prod_i(1+\beta_i)\big]^{1/N}}
\;\longrightarrow\;
\frac{\beta_j}{\big[\prod_i \beta_i\big]^{1/N}}
\;=\;\frac{K_{a,j}}{\big[\prod_i K_{a,i}\big]^{1/N}}\tag{10}$$

and every $n$ has gone. **The stoichiometry is unidentifiable** once $T$ is
fitted — by algebra, not by noise.

**Step 4 — the residual has a closed form.** The $+1$ in $(1+\beta_i)$ does
not scale with $n$, so it is the entire residual — and we can say exactly how
large it is. Scoring is leave-one-out, so $\hat{T}$ for compound $j$ is the
geometric mean over the other $N-1$ compounds:

$$\log R_j = \log(1+\beta_j)
\;-\; \frac{1}{N-1}\sum_{i\neq j}\log(1+\beta_i)$$

Since $\beta \propto n$ we have $d\beta/d\log n = \beta$, hence
$\dfrac{d\log(1+\beta)}{d\log n} = \dfrac{\beta}{1+\beta} = 1 - \dfrac{1}{1+\beta}$.
The $1$s cancel between the two terms, leaving

$$\boxed{\;\frac{d\log R_j}{d\log n}
= \frac{1}{N-1}\sum_{i\neq j}\frac{1}{1+\beta_i}\;-\;\frac{1}{1+\beta_j}\;}
\tag{10b}$$

Read it directly. As every $\beta_i \to \infty$ all terms vanish and the
sensitivity goes to zero — which is (10) again. At finite $\beta$ the
sensitivity is **not** set by how small $\beta_j$ is, but by how far
$1/(1+\beta_j)$ sits from the training set's mean of the same quantity. A
compound at the centre of the set is insensitive to $n$ *however weakly it
binds*; a compound at either edge is sensitive, high or low.

That is a sharp prediction with no free parameter, and the cell below checks it
against the measured movement, compound by compound.

*(An earlier draft of this notebook claimed the residual tracks the smallest
$\beta$. The test below refuted it — rank correlation $-0.20$ — which is how
(10b) came to be derived. Its ordering is the one the data show.)*"""),
co(PRELUDE),
co('''LONG = ["PFDA", "PFNA", "PFOA", "PFOS"]      # determined T, nC >= 8

def fu_used(c):
    return SMELTZ.get(c) or HUM.loc[c, "fu_ryu"]

def T_renal(c, fu):
    """Equation (9): renal-only tubular factor at a given f_u."""
    return HUM.loc[c, "cl_mL_d_kg"] * (1 - FECAL.get(c, 0.0)) / (fu * GFR_HUMAN)

def predict(cs, target, n=2, use_binding=True, T_one=False):
    """Equation (8), leave-one-out. T_one=True gives the M1a baseline."""
    fu_t = fu_from_ka(KA[target], n) if use_binding else fu_used(target)
    if T_one:
        return LN2 * HUM.loc[target, "vd_mL_kg"] / (fu_t * GFR_HUMAN)
    tr = [c for c in cs if c != target and (not use_binding or c in KA)]
    That = gmean([T_renal(c, fu_from_ka(KA[c], n) if use_binding else fu_used(c))
                  for c in tr])
    return LN2 * HUM.loc[target, "vd_mL_kg"] / (fu_t * GFR_HUMAN * That)

print("%-8s %10s %12s %12s %12s" % ("cmpd","measured","M1a  T=1","M1b meas f_u","M1d from K_a"))
res = {}
for c in LONG:
    obs = HUM.loc[c, "t_half_d"]
    a = predict(LONG, c, use_binding=False, T_one=True)
    b = predict(LONG, c, use_binding=False)
    d = predict(LONG, c, use_binding=True, n=2)
    res[c] = (obs, a, b, d)
    print("%-8s %10.0f %12.0f %12.0f %12.0f" % (c, obs, a, b, d))
print()
for i, name in enumerate(("M1a  T = 1", "M1b  measured f_u", "M1d  f_u from K_a")):
    f = sorted(fold(res[c][i+1], res[c][0]) for c in LONG)
    print("%-20s median %6.1fx   worst %6.1fx" % (name, f[len(f)//2], f[-1]))'''),
co('''fig, ax = plt.subplots(figsize=(5.6, 5.2))
# Job: compare three predictions against an identity -> scatter, 1:1 line.
lo, hi = 20, 2e5
ax.plot([lo, hi], [lo, hi], color=MUTED, lw=1.2, zorder=1)
ax.annotate("exact", (3e3, 3e3), xytext=(-2, 9), textcoords="offset points",
            color=MUTED, fontsize=9, rotation=45)
series = [("M1a  T = 1", 1, BLUE), ("M1b  measured $f_u$", 2, ORANGE),
          ("M1d  $f_u$ from $K_a$", 3, AQUA)]
for lab, idx, col in series:
    xs = [res[c][0] for c in LONG]; ys = [res[c][idx] for c in LONG]
    ax.scatter(xs, ys, s=44, color=col, edgecolor="white", linewidth=0.9,
               zorder=3, label=lab)
    j = xs.index(max(xs))
    label_right(ax, xs[j], ys[j], lab.split()[0], col)
ax.set(xscale="log", yscale="log", xlim=(lo, hi), ylim=(lo, hi),
       xlabel="measured $t_{1/2}$  (days)", ylabel="predicted $t_{1/2}$  (days)",
       title="Four long-chain compounds, leave-one-out")
ax.legend(loc="upper left", fontsize=9)
plt.tight_layout(); plt.show()'''),
md("""**M1b and M1d sit on top of each other.** That is the one positive result in
this line of work: a binding-derived $f_u$ matches a measured one once a tubular
factor is fitted. The step from M1a is bought by $\\hat{T}$, not by the binding."""),
co('''# Equation (10) in the data: vary n and watch the medians refuse to move.
print("%-8s %9s %9s %9s %9s" % ("cmpd","n = 1","n = 2","n = 3","spread"))
per = {}
for c in LONG:
    v = [fold(predict(LONG, c, n=n), HUM.loc[c, "t_half_d"]) for n in (1, 2, 3)]
    per[c] = v
    print("%-8s %9.3f %9.3f %9.3f %8.3fx" % (c, v[0], v[1], v[2], max(v)/min(v)))
meds = []
for k in range(3):
    f = sorted(per[c][k] for c in LONG)
    meds.append(f[len(f)//2])
print()
print("median fold error: n=1 %.4fx   n=2 %.4fx   n=3 %.4fx   -> spread %.2f%%"
      % (*meds, 100*(max(meds)/min(meds)-1)))'''),
md(r"""### Testing (10b) against the measured movement

No fitting and no free parameter: (10b) gives each compound's sensitivity from
the $\beta$s alone, and the notebook measured the movement independently a few
cells up. If the $+1$ bookkeeping is right the two agree compound by compound;
if it is wrong they will not."""),
co('''# beta = n[Alb]Ka, the only place n enters. Quoted at n = 2; it scales with n.
beta2 = {c: 2 * ALBUMIN_M * KA[c] for c in LONG}
move = {c: 100*(max(per[c])/min(per[c]) - 1) for c in LONG}      # measured


def logR(c, n):
    \"\"\"log R_j at stoichiometry n, with a LEAVE-ONE-OUT training mean.\"\"\"
    b = {k: v * n / 2 for k, v in beta2.items()}
    train = [v for k, v in b.items() if k != c]
    return math.log(1 + b[c]) - sum(math.log(1 + v) for v in train) / len(train)


print("%-8s %10s %12s %12s %8s"
      % ("cmpd", "beta(n=2)", "(10b) pred", "measured", "ratio"))
worst = 0.0
for c in sorted(LONG, key=lambda x: move[x]):
    pred = 100 * (math.exp(logR(c, 3) - logR(c, 1)) - 1)
    rel = abs(abs(pred) / move[c] - 1)
    worst = max(worst, rel)
    print("%-8s %10.1f %11.2f%% %11.2f%% %8.2f"
          % (c, beta2[c], abs(pred), move[c], abs(pred)/move[c]))

print()
print("worst disagreement between (10b) and the measured movement: %.1f%%"
      % (100*worst))
assert worst < 0.05, "(10b) does not reproduce the measured n-sensitivity"

# The ordering (10b) predicts is distance from the training mean of 1/(1+beta),
# NOT smallness of beta. Check both, since the first draft got this wrong.
centre = {c: abs(sum(1/(1+beta2[k]) for k in LONG if k != c)/(len(LONG)-1)
                 - 1/(1+beta2[c])) for c in LONG}


def rho(x):
    rx = [sorted(x, key=x.get).index(c) for c in LONG]
    ry = [sorted(move, key=move.get).index(c) for c in LONG]
    n = len(LONG)
    return 1 - 6*sum((a-b)**2 for a, b in zip(rx, ry))/(n*(n*n-1))


print()
print("Spearman rho against measured movement")
print("  distance from training mean, per (10b): %+.2f" % rho(centre))
print("  beta itself (the refuted draft):        %+.2f"
      % rho({c: -beta2[c] for c in LONG}))'''),
co('''# Job: show that a quantity does NOT change across a condition.
# FOUR series on a three-hue palette would force a repeated colour, so this is
# small multiples instead -- one compound per panel, one ink, no legend needed.
# Each panel's y-axis is a FIXED +/-5% window around that compound's n=2 value,
# so flatness is read against a stated tolerance rather than an autoscaled axis
# that would magnify a 1% wobble into a visible trend.
fig, axes = plt.subplots(1, len(LONG), figsize=(10.4, 3.1), sharex=True)
for ax, c in zip(axes, LONG):
    mid = per[c][1]
    ax.axhspan(mid*0.99, mid*1.01, color=BLUE, alpha=0.10, zorder=0)
    ax.plot([1, 2, 3], per[c], marker="o", ms=6, lw=2, color=BLUE, zorder=3)
    ax.set(xticks=[1, 2, 3], ylim=(mid*0.95, mid*1.05), title=c,
           xlabel="$n$")
    ax.set_yticks([mid*0.95, mid, mid*1.05])
    ax.set_yticklabels(["\u22125%", "%.2fx" % mid, "+5%"], fontsize=8)
    spread = 100*(max(per[c])/min(per[c]) - 1)
    ax.annotate("spread %.1f%%" % spread, (0.5, 0.04), xycoords="axes fraction",
                ha="center", color=MUTED, fontsize=8)
axes[0].set_ylabel("fold error of eq. (8)")
fig.suptitle("$n$ cancels: equation (10) in the data "
             r"(shaded band = $\\pm$1%)", y=1.02)
plt.tight_layout(); plt.show()'''),
md("""## What Attempt 3 establishes

1. **Binding-derived $f_u$ is a usable stand-in for a measured one** — on these
   four compounds the two are indistinguishable.
2. **It is not an improvement on a measured $f_u$**, and it does nothing about
   $T$.
3. **Stoichiometry is unrecoverable.** The lines above are flat because
   equation (10) says they must be."""),
])

# ===================================================================== NB 4
nb4 = nb([
md(r"""# The three gap tests

Attempts 1–3 ask whether binding predicts a half-life. These three ask whether
the *link* is correctly specified. Two return negative results.

## Test 1 — is $V_d$ predictable from tissue binding?

The model treats $V_d$ as an independent input. Classical pharmacokinetics
makes it a function of the same binding. The derivation is a mass balance plus
one equilibrium assumption.

$V_d$ is *defined* as the volume that would hold the whole body burden at the
plasma concentration:

$$V_d \equiv \frac{A_{\text{total}}}{C_{\text{plasma}}}$$

Split the burden into plasma and tissues, $A_{\text{total}} = V_p C_p +
\sum_t V_t C_t$, so

$$V_d = V_p + \sum_t V_t \frac{C_t}{C_p}$$

Now the only physiological assumption: at steady state the *unbound*
concentration equilibrates across the membrane, $C_p f_{u,p} = C_t f_{u,t}$,
since only unbound ligand crosses. Rearranging, $C_t/C_p = f_{u,p}/f_{u,t}$, and

$$\boxed{\;V_d = V_{\text{plasma}} + \sum_t V_t\,\frac{f_{u,\text{plasma}}}{f_{u,t}}\;}\tag{11}$$

Two things follow. First, binding enters the half-life **twice** — explicitly
through $f_u$ in (2), and implicitly through $V_d$ in (3) — while the model
treats it once. Second, the equation is a sum over *all* tissues, so a partial
sum is a lower bound on $V_d$; the test below has values for five tissues
covering about 10% of body volume, which is the structural reason it fails.

## Test 2 — is albumin the only plasma binder?

This is (1) rewritten, not a new model. Equation (1) says
$f_u = 1/(1 + n[\mathrm{Alb}]K_a)$, where $n[\mathrm{Alb}]K_a$ is the bound/free
ratio contributed by albumin. A partition coefficient expresses that same ratio
without naming sites: $D = C_{\text{bound per kg protein}}/C_{\text{free}}$, so
the bound/free ratio is $10^{\log D}\,C_{\text{protein}}$ with $C$ in kg protein
per L. Substituting one capacity term for the other gives (1) back exactly.

The gain is that **capacity terms add**. Each binder contributes its own
bound/free ratio to the same denominator, so a second protein is one more term:

$$\boxed{\;f_u = \frac{1}{1 + 10^{\log D_{\text{alb}}}C_{\text{alb}}
                        + 10^{\log D_{\text{glob}}}C_{\text{glob}}}\;}\tag{12}$$

with $C$ in kg protein per L plasma and $\log D$ the protein–water partition
coefficient in L water per kg protein. No $n$ appears, which matters because
(10) showed $n$ is unidentifiable anyway — so this form drops a parameter we
could never have recovered rather than hiding it.

## Test 3 — the loading regime

Published constants were measured anywhere from $5\times10^{-4}$ to 150
ligands per albumin, median 2; environmental exposure is near
$4\times10^{-8}$. Fitting **within compound**, so that a loading effect cannot
be a chain-length effect in disguise:

$$\log_{10} K = \alpha + \beta \log_{10}(\text{loading})\tag{13}$$

**Nothing below beats a null model unless stated.** A fold error is
uninterpretable without the error you get by predicting a constant."""),
co(PRELUDE),
co('''# ---- Test 1 inputs: Ryu's tissue unbound fractions, ICRP tissue volumes
V_PLASMA = 43.0
V_TISSUE = {"liver": 24.7, "kidney": 4.2, "brain": 19.9, "heart": 4.5, "lung": 6.8}
V_BODY = 1000.0
V_UNMEASURED = V_BODY - V_PLASMA - sum(V_TISSUE.values())

# one unbound fraction per compound per tissue, for the five we have volumes for
_t = in_scope(pd.read_csv(DATA / "tissue_fu_human.csv"))
_t = _t[_t["tissue"].isin(V_TISSUE)]
tis = {c: dict(zip(g["tissue"], g["fu_tissue"]))
       for c, g in _t.groupby("chemical")}

print("unmeasured body volume: %.0f of %.0f mL/kg = %.0f%%"
      % (V_UNMEASURED, V_BODY, 100*V_UNMEASURED/V_BODY))
print()
print("%-8s %9s %10s %9s %10s %7s" % ("cmpd","f_u plas","f_u tis","ratio","V_d strict","V_d obs"))
t1 = []
for c in sorted(HUM.index, key=lambda x: HUM.loc[x, "n_carbons"]):
    t = tis.get(c)
    if not t or len(t) < len(V_TISSUE): continue
    fup = SMELTZ.get(c) or HUM.loc[c, "fu_ryu"]
    gm_t = gmean([t[k] for k in V_TISSUE])
    strict = V_PLASMA + sum(V_TISSUE[k]*(fup/t[k]) for k in V_TISSUE)
    ext = strict + V_UNMEASURED*(fup/gm_t)
    t1.append(dict(c=c, nc=HUM.loc[c, "n_carbons"], fup=fup, fut=gm_t, ratio=fup/gm_t,
                   strict=strict, ext=ext, obs=HUM.loc[c, "vd_mL_kg"]))
    print("%-8s %9.5f %10.5f %9.3f %10.1f %7.0f"
          % (c, fup, gm_t, fup/gm_t, strict, HUM.loc[c, "vd_mL_kg"]))

obs = [r["obs"] for r in t1]
null = gmean(obs)
for lab, key in (("strict (5 tissues)","strict"), ("extended","ext")):
    f = sorted(fold(r[key], r["obs"]) for r in t1)
    print("%-20s median %5.1fx  worst %5.1fx" % (lab, f[len(f)//2], f[-1]))
fn = sorted(fold(null, o) for o in obs)
print("%-20s median %5.1fx  worst %5.1fx   <-- NULL: predict the mean (%.0f mL/kg)"
      % ("null model", fn[len(fn)//2], fn[-1], null))
print()
print("V_d spans only %.1f-fold across these %d compounds, so there is little to predict."
      % (max(obs)/min(obs), len(obs)))'''),
co('''fig, ax = plt.subplots(figsize=(5.8, 5.2))
# Job: compare predictions against an identity AND against a null -> scatter
# with a 1:1 line plus a horizontal null line.
lo, hi = 30, 2000
ax.plot([lo, hi], [lo, hi], color=MUTED, lw=1.2, zorder=1)
ax.annotate("exact", (300, 300), xytext=(-2, 9), textcoords="offset points",
            color=MUTED, fontsize=9, rotation=45)
ax.axhline(null, color=INK, lw=1.3, dashes=(5, 3), zorder=2)
ax.annotate("null: mean $V_d$ = %.0f" % null, (hi, null), xytext=(-6, 7),
            textcoords="offset points", color=INK, fontsize=9, ha="right")
for lab, key, col in (("5 measured tissues","strict",BLUE),
                      ("extended to whole body","ext",ORANGE)):
    xs = [r["obs"] for r in t1]; ys = [r[key] for r in t1]
    ax.scatter(xs, ys, s=42, color=col, edgecolor="white", linewidth=0.9,
               zorder=3, label=lab)
    j = xs.index(max(xs))
    label_right(ax, xs[j], ys[j], lab.split()[0], col)
ax.set(xscale="log", yscale="log", xlim=(lo, hi), ylim=(lo, hi),
       xlabel="measured $V_d$  (mL/kg)", ylabel="predicted $V_d$  (mL/kg)",
       title="Test 1: equation (11) against the null")
ax.legend(loc="upper left", fontsize=9)
plt.tight_layout(); plt.show()'''),
md("""**Neither variant beats the null.** As a predictor of $V_d$ this has no value
on these data. What survives is the *direction* — the correlation below has the
sign equation (11) requires, so the coupling is demonstrable but not
quantitative."""),
co('''xs = [math.log10(r["ratio"]) for r in t1]
ys = [math.log10(r["obs"]) for r in t1]
n = len(xs); mx, my = sum(xs)/n, sum(ys)/n
sxy = sum((x-mx)*(y-my) for x, y in zip(xs, ys))
sxx = sum((x-mx)**2 for x in xs); syy = sum((y-my)**2 for y in ys)
print("r(log f_u,plasma/f_u,tissue , log V_d) = %+.3f  over %d compounds"
      % (sxy/math.sqrt(sxx*syy), n))
print("equation (11) requires a POSITIVE association, and that is the sign.")'''),
co('''# ---- Test 2: albumin alone vs albumin + gamma-globulin, equation (12)
# WITHIN METHOD ONLY. Three studies report albumin on the logD basis
# (Fischer 28 compounds, Muensterman 82, Bischel 1) but only Fischer reports
# globulin. Pooling albumin across studies while globulin comes from one of
# them manufactures a false crossover, because Muensterman's albumin runs
# lower than Fischer's on the long chains. Fischer measured BOTH, so the
# paired comparison uses Fischer alone.
PAIRED = "Fischer et al."
_d = in_scope(pd.read_csv(DATA / "binding_logd_human.csv"))
_d = _d[_d["study"] == PAIRED]
_d = _d.replace({"protein": {"gamma-globulin": "globulin", "L-FABP": "lfabp"}})
logd = {c: g.groupby("protein")["logD"].mean().to_dict()
        for c, g in _d.groupby("chemical")}
print("%d compounds from %s, proteins: %s"
      % (len(logd), PAIRED, ", ".join(sorted(set(_d["protein"])))))

print("%-8s %4s %10s %10s %9s %10s %10s %8s"
      % ("cmpd","nC","logD alb","logD glob","f_u meas","alb only","alb+glob","glob %"))
t2 = []
for c in sorted(HUM.index, key=lambda x: HUM.loc[x, "n_carbons"]):
    d = logd.get(c, {})
    if "albumin" not in d: continue
    cap_a = 10**d["albumin"] * C_ALB_KG_L
    cap_g = 10**d["globulin"] * C_GLOB_KG_L if "globulin" in d else 0.0
    o = SMELTZ.get(c) or HUM.loc[c, "fu_ryu"]
    fa, fg = 1/(1+cap_a), 1/(1+cap_a+cap_g)
    share = 100*cap_g/(cap_a+cap_g) if cap_a+cap_g else 0
    t2.append(dict(c=c, nc=HUM.loc[c, "n_carbons"], alb=d["albumin"],
                   glob=d.get("globulin"), obs=o, fa=fa, fg=fg, share=share))
    print("%-8s %4d %10.2f %10s %9.5f %10.5f %10.5f %7.0f%%"
          % (c, HUM.loc[c, "n_carbons"], d["albumin"],
             ("%.2f" % d["globulin"]) if "globulin" in d else "-",
             o, fa, fg, share))

for lab, key in (("albumin only","fa"), ("albumin + globulin","fg")):
    f = sorted(fold(r[key], r["obs"]) for r in t2)
    print("%-22s median %5.1fx  worst %5.1fx" % (lab, f[len(f)//2], f[-1]))
nf = gmean([r["obs"] for r in t2])
fn = sorted(fold(nf, r["obs"]) for r in t2)
print("%-22s median %5.1fx  worst %5.1fx   <-- NULL: mean f_u"
      % ("null model", fn[len(fn)//2], fn[-1]))
moved = [r["c"] for r in t2 if abs(r["fg"]/r["fa"] - 1) > 0.05]
print()
print("compounds whose prediction moves by more than 5%%: %s" % (moved or "none"))'''),
co('''fig, ax = plt.subplots(figsize=(7.2, 4.3))
# Job: compare two magnitudes within each compound -> PAIRED DOTS, one column
# per compound. A line against chain length would be wrong here: PFOA and PFOS
# share nC = 8, and a line through duplicate x values draws a vertical jump
# that encodes nothing.
sub = [r for r in t2 if r["glob"] is not None]
sub.sort(key=lambda r: (r["nc"], r["c"]))
xs = list(range(len(sub)))
for x, r in zip(xs, sub):
    ax.plot([x, x], [r["glob"], r["alb"]], color=GRID, lw=2.5, zorder=1)
ax.scatter(xs, [r["alb"] for r in sub], s=46, color=BLUE, zorder=3,
           label="albumin")
ax.scatter(xs, [r["glob"] for r in sub], s=46, color=ORANGE, zorder=3,
           label="gamma-globulin")
# direct labels on the FIRST column: in the last column the two dots are
# 0.24 apart and the labels would collide with each other and read as a
# second legend
label_right(ax, xs[0], sub[0]["alb"], "albumin", BLUE)
label_right(ax, xs[0], sub[0]["glob"], "globulin", ORANGE)
ax.set_xticks(xs)
ax.set_xticklabels(["%s\\nC%d" % (r["c"], r["nc"]) for r in sub], fontsize=8.5)
ax.set_xlim(-0.75, len(sub) - 0.35)
cross = [r for r in sub if r["glob"] > r["alb"]]
if cross:
    r0 = cross[0]
    ax.annotate("globulin overtakes\\nalbumin from %s" % r0["c"],
                (r0["nc"], r0["glob"]), xytext=(-10, 26),
                textcoords="offset points", color=INK, fontsize=9, ha="right",
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.9))
else:
    j = min(range(len(sub)), key=lambda i: sub[i]["alb"] - sub[i]["glob"])
    r0 = sub[j]
    ax.annotate("closest approach: %s,\\nstill %.2f log units apart"
                % (r0["c"], r0["alb"] - r0["glob"]),
                xy=(j, (r0["alb"] + r0["glob"]) / 2),
                xytext=(0.03, 0.97), textcoords="axes fraction",
                color=INK, fontsize=9, ha="left", va="top")
ax.set(xlabel="", ylabel="$\\\\log D$  (L water / kg protein)",
       title="Test 2: within Fischer, albumin stays the stronger binder")
ax.legend(loc="center right", fontsize=9)
plt.tight_layout(); plt.show()'''),
co('''# ---- Test 3: the loading regime, equation (13)
# Source: the curated albumin partition table, which records the ligand:protein
# ratio each constant was MEASURED at. Earlier versions of this test used a
# ratio-max column from a different table and could only fit 3 compounds.
_l = in_scope(pd.read_csv(DATA / "albumin_logk_loading.csv"))
_l = _l[(_l["species"] == "human") & _l["logK"].notna()
        & _l["ligand_per_albumin"].notna()]
# the workbook warns that quenching rows use a fitted exponent, not a site count
_l = _l[~_l["route"].str.contains("quenching", case=False, na=False)]
load = {c: list(zip(g["ligand_per_albumin"], g["logK"]))
        for c, g in _l.groupby("chemical")}

def ols(xs, ys):
    n=len(xs); mx,my=sum(xs)/n,sum(ys)/n
    sxx=sum((x-mx)**2 for x in xs)
    b=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sxx
    return my-b*mx, b

# A slope needs at least 3 distinct loadings for the SAME compound. Fitting
# within compound is what makes this a loading effect and not a chain-length
# effect wearing a disguise.
usable = {c: v for c, v in load.items()
          if len({x for x, _ in v}) >= 3}
print("%d human compounds carry a loading-paired logK; %d have >= 3 distinct"
      % (len(load), len(usable)))
print("loadings and can be fitted within compound.")
print()
print("%-10s %4s %18s %9s" % ("cmpd", "n", "loading range", "slope"))
slopes, t3 = [], {}
for c, v in sorted(usable.items()):
    a, b = ols([math.log10(x) for x, _ in v], [y for _, y in v])
    slopes.append(b)
    t3[c] = (v, a, b)
    print("%-10s %4d %8.2g to %-8.2g %+9.3f"
          % (c, len(v), min(x for x, _ in v), max(x for x, _ in v), b))

slopes.sort()
sl = slopes[len(slopes) // 2]                    # median, not mean
neg = sum(1 for b in slopes if b < 0)
assay = sorted(x for v in usable.values() for x, _ in v)
assay_med = assay[len(assay) // 2]
env = (10e-9 / 414) / 6.0e-4      # 10 ng/mL PFOA against 0.6 mM albumin
dec = math.log10(assay_med / env)
print()
print("median within-compound slope %+.3f per decade (%d of %d negative)"
      % (sl, neg, len(slopes)))
print("slopes span %+.2f to %+.2f" % (slopes[0], slopes[-1]))
print()
print("median assay loading %.3g, spanning %.1e to %.1e across studies"
      % (assay_med, assay[0], assay[-1]))
print("environmental %.2e -> %.1f decades of extrapolation" % (env, dec))
print("extrapolating raises log K by %.2f, i.e. K by %.0f-fold."
      % (-sl*dec, 10**(-sl*dec)))
print()
print("THAT CANNOT BE APPLIED. It would lengthen every predicted half-life by")
print("the same factor, making PFOA %.0f-fold too long instead of about 2-fold."
      % 10**(-sl*dec))'''),
co(r'''fig, ax = plt.subplots(figsize=(7.4, 4.6))
# Job: show that MANY compounds share one slope, then show how far the
# extrapolation reaches. 24 series cannot take 24 hues, so the ensemble is a
# recessive grey and three well-sampled compounds carry the categorical hues.
# Only the MEDIAN slope is extrapolated, once: drawing 24 extrapolations lets
# a single outlier (HFPO-DA, -2.23) set the y-axis and hide everything else.
env_x = math.log10(env)
HILITE = [c for c in ("PFOA", "PFOS", "PFNA") if c in t3]
assert len(HILITE) <= len(CAT), "more highlighted series than validated hues"

ys_meas = [y for v, _, _ in t3.values() for _, y in v]
for c, (v, a, b) in sorted(t3.items()):
    if c in HILITE:
        continue
    xs = [math.log10(x) for x, _ in v]
    ax.plot([min(xs), max(xs)], [a + b*min(xs), a + b*max(xs)],
            color=GRID, lw=1.6, zorder=1)

for i, c in enumerate(HILITE):
    v, a, b = t3[c]
    xs = [math.log10(x) for x, _ in v]
    lo, hi = min(xs), max(xs)
    ax.scatter(xs, [y for _, y in v], s=32, color=CAT[i], edgecolor="white",
               linewidth=0.8, zorder=4, label="%s  (%+.2f)" % (c, b))
    ax.plot([lo, hi], [a + b*lo, a + b*hi], color=CAT[i], lw=2.2, zorder=3)

# the one extrapolation: median slope, anchored at the median measured point
anchor_x = math.log10(assay_med)
anchor_y = sorted(ys_meas)[len(ys_meas)//2]
ax.plot([env_x, anchor_x], [anchor_y + sl*(env_x - anchor_x), anchor_y],
        color=INK, lw=1.8, ls=(0, (4, 3)), zorder=5)
ax.annotate("median slope %+.2f,\nextrapolated %.1f decades" % (sl, dec),
            (env_x, anchor_y + sl*(env_x - anchor_x)), xytext=(8, -4),
            textcoords="offset points", color=INK, fontsize=9, va="top")

ax.axvspan(env_x - 0.5, min(math.log10(x) for v, _, _ in t3.values() for x, _ in v),
           color=GRID, alpha=0.45, zorder=0)
ax.axvline(env_x, color=MUTED, lw=1.2, ls=":", zorder=2)
ax.set_ylim(min(ys_meas) - 0.6, anchor_y + sl*(env_x - anchor_x) + 1.2)
ax.set_xlim(env_x - 0.5, None)
ax.annotate("environmental exposure", (env_x, ax.get_ylim()[1]), xytext=(5, -58),
            textcoords="offset points", color=MUTED, fontsize=9, rotation=90,
            va="top")
ax.annotate("no measurement in this region", (env_x + 0.45, ax.get_ylim()[1]),
            xytext=(0, -12), textcoords="offset points", color=MUTED, fontsize=9,
            va="top")
ax.set(xlabel=r"$\log_{10}$ (ligand : albumin loading)",
       ylabel=r"$\log_{10} K$",
       title="Test 3: %d compounds share one slope across %d decades of loading"
             % (len(t3), math.ceil(math.log10(assay[-1]/assay[0]))))
ax.legend(loc="upper right", fontsize=9, title="fitted slope")
plt.tight_layout(); plt.show()'''),
md(r"""## Test 3 and equation (1) are the same assumption, from two ends

Equation (1) in notebook 1 was derived by assuming the ligand never depletes
the binding sites, $[P]_{\text{free}} \approx n[\mathrm{Alb}]$. That assumption
has a loading at which it is true and a loading at which it is false, and it is
worth asking which side the published constants sit on.

**The exact relation.** Work per albumin molecule. At loading $L$ (mol ligand
per mol albumin) let $b$ be the bound ligands per albumin and $n$ the sites, so
the free ligand concentration is $[L_{\text{free}}] = (L-b)[\mathrm{Alb}]$ and
Langmuir binding gives

$$b = \frac{n K [L_{\text{free}}]}{1 + K[L_{\text{free}}]}$$

Now put yourself in the experimenter's place. They measure
$f_u = (L-b)/L$ and report a single-site constant by inverting (1):
$n[\mathrm{Alb}]K_{\text{app}} = (1-f_u)/f_u = b/(L-b)$, so

$$K_{\text{app}} = \frac{b}{n[\mathrm{Alb}](L-b)}
\qquad\text{while}\qquad
K_{\text{true}} = \frac{b}{(n-b)(L-b)[\mathrm{Alb}]}$$

Dividing, everything cancels but the site count:

$$\boxed{\;K_{\text{app}} = K_{\text{true}}\,(1-\theta),
\qquad \theta \equiv b/n \;=\; \text{fractional site occupancy}\;}\tag{14}$$

No approximation was made. **A published constant is the true one scaled by the
fraction of sites still free at the loading it was measured at.** At $\theta\to0$
they coincide, which is exactly the limit (1) assumes; at $\theta\to1$ the
reported constant collapses toward zero however strong the binding.

So Test 3's negative slope is not a separate empirical nuisance — it is what
(1)'s assumption failing *looks like* when you vary loading. The cell below
computes $\theta$ for each study at its own loading, and asks how much of the
gap (14) actually accounts for."""),
co(r'''NINE = sorted(HUM.index)
N_SITES = 2
L_ASSAY = 4.0            # median ligand:albumin in the published measurements
L_ENVT = 4.03e-8         # 10 ng/mL PFOA against 0.6 mM albumin


def occupancy(K, L, n=N_SITES):
    """Solve the Langmuir balance for fractional site occupancy theta."""
    lo, hi = 0.0, min(L, n)          # b is bounded by ligand and by sites
    for _ in range(200):             # bisection; b - nKc/(1+Kc) is monotone
        b = (lo + hi) / 2
        c = max((L - b) * ALBUMIN_M, 0.0)
        if n * K * c / (1 + K * c) > b:
            lo = b
        else:
            hi = b
    return (lo + hi) / 2 / n


# Loading is a property of the STUDY, not of "the literature": across these
# measurements it spans 5e-4 to 150 ligands per albumin. So theta is computed
# per study, at that study's own median loading, on a reference constant.
by_study = (_l.groupby("study")["ligand_per_albumin"].median()
            .sort_values())
K_ref = gmean([KA[c] for c in NINE if c in KA])

print("reference K_a = %.3g M^-1 (geometric mean over the nine compounds)"
      % K_ref)
print()
print("%-20s %14s %10s %14s"
      % ("study", "median loading", "theta", "K_true/K_app"))
for s, L in by_study.items():
    th = occupancy(K_ref, L)
    print("%-20s %14.4g %9.1f%% %13.1fx" % (s, L, 100*th, 1/(1 - th)))

print()
print("environmental        %14.2g %9.2g%% %13.3fx"
      % (L_ENVT, 100*occupancy(K_ref, L_ENVT), 1/(1 - occupancy(K_ref, L_ENVT))))
print()
print("So (1)'s free-site assumption is EXACT for the low-loading studies")
print("(Fischer, Bischel, Allendorf, Li) and badly violated for the")
print("high-loading ones. It is not a blanket flaw in the literature: it is a")
print("study-by-study bias, and the studies nearest the environmental regime")
print("are the ones whose constants need no correction at all.")

# the bias that remains when constants are pooled across studies, as KA is
ratios = [1 / (1 - occupancy(K_ref, L)) for L in by_study]'''),
md(r"""### How much of the gap does this explain?

Test 3 extrapolated an empirical slope across the measured range and found $K$
rising by $10^{3.5}$, a correction it refused to apply. Equation (14) now
supplies a *mechanistic* part of that rise, with no fitting at all — and the
comparison below is the point of this section."""),
co(r'''site_depletion = gmean(ratios)                 # from (14), no fitting
empirical = 10 ** (-sl * dec)                   # Test 3's own extrapolation

print("empirical extrapolation (Test 3)      %8.0fx   = %.2f log units"
      % (empirical, math.log10(empirical)))
print("site depletion alone, equation (14)   %8.0fx   = %.2f log units"
      % (site_depletion, math.log10(site_depletion)))
print("unexplained remainder                 %8.0fx   = %.2f log units"
      % (empirical/site_depletion,
         math.log10(empirical) - math.log10(site_depletion)))
print()
print("So roughly %.0f%% of the loading dependence, in log units, is equation (1)"
      % (100*math.log10(site_depletion)/math.log10(empirical)))
print("failing on its own terms. The rest is not explained by site depletion,")
print("and single-site Langmuir binding cannot produce it: it needs multiple")
print("site classes, cooperativity, or a different binding model entirely.")'''),

md("""## What the three tests establish

1. **$V_d$ from tissue binding fails against the null.** The coupling is
   demonstrable in sign ($r = +0.55$) but not quantitative, so $V_d$ stays a
   measured input.
2. **Globulin matters above C11 and nowhere else** — it is 15% of PFDoDA's
   binding capacity and improves that one prediction 2.2× → 1.9×, while every
   other compound moves by under 3%. Within Fischer's paired design it never
   overtakes albumin; the closest approach is PFDoDA, still 0.24 log units
   below. An earlier version of this analysis reported a crossover above C11,
   which was an artefact of pairing Muensterman's albumin against Fischer's
   globulin. Note L-FABP belongs in *neither* term: it is intracellular, and
   the tissue values are whole-homogenate so already contain it.
3. **The loading gap cannot be closed.** 23 of 24 compounds show $K$ falling
   with loading, median slope $-0.46$ per decade, consistent across six decades
   of measurement — but the extrapolation to environmental loading is
   self-defeating. Equation (14) explains about 38% of it mechanically; the
   rest needs a binding model this work does not have.

**None of the three moves the limiting term.** Swapping a measured $f_u$ for a
binding-derived one moves the prediction 2.2× → 2.1×; supplying a tubular factor
moves it 62× → 2×."""),
])

for name, n in (("01_attempt1_binding_only", nb1),
                ("02_attempt2_fitted_regression", nb2),
                ("03_attempt3_mechanistic", nb3),
                ("04_gap_tests", nb4)):
    p = OUT / f"{name}.ipynb"
    nbf.write(n, str(p))
    print(f"wrote notebooks/{name}.ipynb  ({len(n.cells)} cells)")
