#!/usr/bin/env python3
"""Build the two-model starter notebook.

    /usr/bin/python3 -I scripts/build_two_model_notebook.py

Writes notebooks/00_TWO_MODELS.ipynb.

WHY THESE TWO. They are the SIMPLEST pair, not the best pair. Model 1 fits
nothing at all; Model 2 fits exactly one number. Everything else in this
project -- the regressions, the QSARs, the chain-length tubular factor -- adds
parameters on top of Model 2, so this is the rung to stand on before climbing.

They also happen to isolate the project's central finding: the step from one
to the other is worth about 250-fold, and it is bought by the kidney rather
than by the chemistry.

The notebook reads only ../../Data and nothing else.
"""
import pathlib

import nbformat as nbf

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / "notebooks" / "00_TWO_MODELS.ipynb"


def md(t):
    return nbf.v4.new_markdown_cell(t)


def co(t):
    return nbf.v4.new_code_cell(t)


SETUP = '''# ---------------------------------------------------------------- setup
# Everything comes from ../../Data. Three files are enough for both models.
import math
import pathlib
import pandas as pd
import matplotlib.pyplot as plt

DATA = pathlib.Path("../../Data")
assert DATA.is_dir(), f"expected the data folder at {DATA.resolve()}"

LN2 = math.log(2.0)
GFR_HUMAN = 2570.0       # mL/day/kg, the volunteer in Abraham 2024
ALBUMIN_M = 6.0e-4       # mol/L plasma albumin

BLUE, ORANGE, AQUA, GREY = "#2a78d6", "#eb6834", "#1baf7a", "#6b6b6b"
plt.rcParams.update({"figure.dpi": 120, "font.size": 10,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "figure.facecolor": "white"})


def gmean(v):
    """Geometric mean -- the right average for something read as a fold."""
    v = list(v)
    return 10 ** (sum(math.log10(x) for x in v) / len(v))


def fold(pred, obs):
    """Fold error, always >= 1. Direction discarded."""
    return max(pred / obs, obs / pred)


# --- the three inputs ------------------------------------------------------
# 1. what we are predicting, plus the two physiological inputs
HUM = pd.read_csv(DATA / "human_tk.csv").set_index("chemical")

# 2. albumin binding constants, one geometric mean per compound
_ka = pd.read_csv(DATA / "albumin_ka.csv")
_ka = _ka[_ka["species"] == "human"]
KA = _ka.groupby("chemical")["ka_M"].apply(gmean).to_dict()

# 3. how much of each compound leaves in URINE rather than by the gut.
# We model the kidney, so the kidney's share of clearance is what we want.
# Abraham Table 4 measured the split for four compounds; for the other five
# elimination was urinary in full, so their share is 1.
_rt = pd.read_csv(DATA / "abraham2024_clearance_routes.csv")
URINARY_SHARE = dict(zip(_rt["chemical"],
                         _rt["cl_urinary_mL_min"] / _rt["cl_total_mL_min"]))


def cl_urinary(chem):
    """Renal clearance, mL/d/kg. Equals total clearance where no gut loss."""
    return HUM.loc[chem, "cl_mL_d_kg"] * URINARY_SHARE.get(chem, 1.0)

CS = sorted(HUM.index, key=lambda c: (HUM.loc[c, "n_carbons"], c))
print("%d compounds: %s" % (len(CS), ", ".join(CS)))
print("scope: straight-chain PFCA/PFSA, 4 to 12 carbons")'''

M1_CODE = '''# ---- Model 1: binding only. Nothing is fitted. ----------------------------
def model1(chem, n_sites=2):
    """Equation (4): t_half from a binding constant and a volume."""
    ka = KA[chem]
    fu = 1.0 / (1.0 + n_sites * ALBUMIN_M * ka)          # equation (1)
    vd = HUM.loc[chem, "vd_mL_kg"]
    return LN2 * vd / (fu * GFR_HUMAN)                   # equations (2),(3)


print("%-8s %4s %10s %10s %9s" % ("PFAS", "nC", "measured", "Model 1", "fold"))
f1 = {}
for c in CS:
    obs = HUM.loc[c, "t_half_d"]
    pred = model1(c)
    f1[c] = fold(pred, obs)
    print("%-8s %4d %10.0f %10.2f %8.0fx"
          % (c, HUM.loc[c, "n_carbons"], obs, pred, f1[c]))

print()
print("geometric mean   predicted %.2f days   measured %.0f days"
      % (gmean(model1(c) for c in CS), gmean(HUM["t_half_d"])))
print("median fold error %.0fx" % sorted(f1.values())[len(f1) // 2])'''

M2_CODE = '''# ---- Model 2: the same chain, with ONE fitted number ----------------------
# T is the share of the filtered load that actually leaves in urine. We do not
# know it from first principles, so we fit a single constant for all nine --
# LEAVE-ONE-OUT, so each compound is predicted from a T-hat that excluded it.

def tubular_factor(chem):
    """T for one compound, from its own measured clearance. Equation (9)."""
    return cl_urinary(chem) / (HUM.loc[chem, "fu_ryu"] * GFR_HUMAN)


T = {c: tubular_factor(c) for c in CS}


def model2(chem):
    """Equation (8) with a measured f_u and one fitted T."""
    t_hat = gmean(T[x] for x in CS if x != chem)     # leave-one-out
    fu = HUM.loc[chem, "fu_ryu"]
    vd = HUM.loc[chem, "vd_mL_kg"]
    return LN2 * vd / (fu * GFR_HUMAN * t_hat)


print("T-hat, the one fitted number = %.4f" % gmean(T.values()))
print("  (T < 1 means the kidney reabsorbs most of what it filters)")
print()
print("%-8s %4s %10s %10s %9s" % ("PFAS", "nC", "measured", "Model 2", "fold"))
f2 = {}
for c in CS:
    obs = HUM.loc[c, "t_half_d"]
    pred = model2(c)
    f2[c] = fold(pred, obs)
    print("%-8s %4d %10.0f %10.0f %8.1fx"
          % (c, HUM.loc[c, "n_carbons"], obs, pred, f2[c]))

print()
print("median fold error %.1fx" % sorted(f2.values())[len(f2) // 2])'''

M2A_CODE = '''# ---- Model 2a: keep the binding f_u, fit T anyway --------------------------
# Model 2 changed TWO things at once -- it fitted T *and* swapped in a measured
# f_u. This rung changes only the first, so we can see which one actually paid.

def fu_from_ka(chem, n_sites=2):
    return 1.0 / (1.0 + n_sites * ALBUMIN_M * KA[chem])       # equation (1)


# equation (9) again, but with the binding-derived f_u in the denominator
Ta = {c: cl_urinary(c) / (fu_from_ka(c) * GFR_HUMAN) for c in CS}


def model2a(chem):
    t_hat = gmean(Ta[x] for x in CS if x != chem)             # leave-one-out
    return (LN2 * HUM.loc[chem, "vd_mL_kg"]
            / (fu_from_ka(chem) * GFR_HUMAN * t_hat))


print("T-hat with binding-derived f_u = %.5f" % gmean(Ta.values()))
print("T-hat with measured f_u        = %.5f" % gmean(T.values()))
print("the %.0fx gap is the f_u offset, which T-hat simply absorbs"
      % (gmean(T.values()) / gmean(Ta.values())))
print()
print("%-8s %10s %10s %9s" % ("PFAS", "measured", "Model 2a", "fold"))
f2a = {}
for c in CS:
    obs = HUM.loc[c, "t_half_d"]
    pred = model2a(c)
    f2a[c] = fold(pred, obs)
    print("%-8s %10.0f %10.0f %8.1fx" % (c, obs, pred, f2a[c]))

# ---- but does it carry any compound-to-compound signal? Three checks. -----
null = {c: gmean(HUM.loc[x, "t_half_d"] for x in CS if x != c) for c in CS}
fa = sorted(f2a.values())
fn = sorted(fold(null[c], HUM.loc[c, "t_half_d"]) for c in CS)
print()
print("%-34s %9s %9s" % ("", "median", "worst"))
print("%-34s %8.1fx %8.1fx" % ("Model 2a", fa[len(fa) // 2], fa[-1]))
print("%-34s %8.1fx %8.1fx" % ("NULL (same number for all)",
                               fn[len(fn) // 2], fn[-1]))

pred = [model2a(c) for c in CS]
meas = [HUM.loc[c, "t_half_d"] for c in CS]
print()
print("predictions span %5.0f-fold" % (max(pred) / min(pred)))
print("measurements span %4.0f-fold   <- 2a barely moves" % (max(meas) / min(meas)))


def spearman(a, b):
    def rank(x):
        order = sorted(range(len(x)), key=lambda i: x[i])
        r = [0] * len(x)
        for pos, i in enumerate(order):
            r[i] = pos
        return r
    ra, rb = rank(a), rank(b)
    m = (len(a) - 1) / 2
    return (sum((x - m) * (y - m) for x, y in zip(ra, rb))
            / math.sqrt(sum((x - m) ** 2 for x in ra)
                        * sum((y - m) ** 2 for y in rb)))


print("rank correlation with measurement: %+.2f   <- essentially zero"
      % spearman(pred, meas))'''


M3_CODE = '''# ---- Model 3: abandon the mechanism, fit a line ---------------------------
# Two parameters, an intercept and a slope, on a single predictor. No V_d, no
# GFR, no T -- just "bigger K_a, longer half-life" calibrated on these nine.

def ols(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    b = (sum((x - mx) * (y - my) for x, y in zip(xs, ys))
         / sum((x - mx) ** 2 for x in xs))
    return my - b * mx, b


X = [math.log10(KA[c]) for c in CS]
Y = [math.log10(HUM.loc[c, "t_half_d"]) for c in CS]
a_all, b_all = ols(X, Y)
print("fitted on all nine:  log t_half = %.2f + %.2f * log K_a"
      % (a_all, b_all))
print("the mechanism requires a slope of +1 -- see the note below")
print()

print("%-8s %4s %10s %10s %9s" % ("PFAS", "nC", "measured", "Model 3", "fold"))
f3 = {}
for i, c in enumerate(CS):
    a, b = ols([X[j] for j in range(len(X)) if j != i],   # leave-one-out
               [Y[j] for j in range(len(Y)) if j != i])
    pred = 10 ** (a + b * X[i])
    f3[c] = fold(pred, HUM.loc[c, "t_half_d"])
    print("%-8s %4d %10.0f %10.0f %8.1fx"
          % (c, HUM.loc[c, "n_carbons"], HUM.loc[c, "t_half_d"], pred, f3[c]))

m3 = sorted(f3.values())
print()
print("median fold error %.1fx   worst %.1fx" % (m3[len(m3) // 2], m3[-1]))'''

FIG_CODE = '''# Job: compare four predictions against an identity -> scatter, 1:1 line.
# Models 1 and 2a share an f_u source, so they share a hue: 2a is the OPEN
# marker. That keeps the panel to the three validated hues rather than
# inventing a fourth, and the pairing is the point being made.
fig, ax = plt.subplots(figsize=(5.8, 5.4))
lo, hi = 0.05, 1e5
ax.plot([lo, hi], [lo, hi], color=GREY, lw=1.1, zorder=1)
# low on the diagonal, where no series has points, so it cannot collide
ax.annotate("exact agreement", (0.4, 0.4), xytext=(-4, 7),
            textcoords="offset points", color=GREY, fontsize=9, rotation=45)

obs = [HUM.loc[c, "t_half_d"] for c in CS]
m3pred = []
for i, c in enumerate(CS):
    a, b = ols([X[j] for j in range(len(X)) if j != i],
               [Y[j] for j in range(len(Y)) if j != i])
    m3pred.append(10 ** (a + b * X[i]))

ax.scatter(obs, [model1(c) for c in CS], s=42, color=ORANGE,
           edgecolor="white", linewidth=0.8, zorder=3, label="Model 1")
ax.scatter(obs, [model2a(c) for c in CS], s=44, facecolors="none",
           edgecolors=ORANGE, linewidth=1.5, zorder=3, label="Model 2a")
ax.scatter(obs, [model2(c) for c in CS], s=42, color=BLUE,
           edgecolor="white", linewidth=0.8, zorder=3, label="Model 2b")
ax.scatter(obs, m3pred, s=42, color=AQUA,
           edgecolor="white", linewidth=0.8, zorder=3, label="Model 3")

# direct labels, so identity never rests on colour alone
ax.annotate("Model 1\\nbinding only", (obs[-1], model1(CS[-1])),
            xytext=(10, -4), textcoords="offset points", color=ORANGE,
            fontsize=9)
ax.annotate("Model 2b\\n+ measured $f_u$", (obs[-1], model2(CS[-1])),
            xytext=(10, -4), textcoords="offset points", color=BLUE,
            fontsize=9)
# 2a is a nearly flat band. Its own markers sit along y ~ 1e2-2e3, so the
# label goes into the empty upper-left block below the legend, offset from
# 2a's lowest point.
ax.annotate("Model 2a\\nbinding $f_u$,\\nfitted T", (obs[0], model2a(CS[0])),
            xytext=(-46, 34), textcoords="offset points", color=ORANGE,
            fontsize=9, ha="left")
# anchored on Model 3's LOWEST point, where the panel is empty; anchoring it
# on PFDoDA like the others puts it straight through the central cluster
ax.annotate("Model 3\\nfitted line", (obs[0], m3pred[0]),
            xytext=(14, -22), textcoords="offset points", color=AQUA,
            fontsize=9)

ax.set(xscale="log", yscale="log", xlim=(lo, hi), ylim=(lo, hi),
       xlabel="measured $t_{1/2}$  (days)",
       ylabel="predicted $t_{1/2}$  (days)",
       title="Four rungs from the same chain")
ax.grid(True, color="#e4e4e4", lw=0.6)
ax.set_axisbelow(True)
ax.legend(loc="upper left", fontsize=9)
plt.tight_layout()
plt.show()'''

CMP_CODE = '''# ---- all four side by side ------------------------------------------------
m1 = sorted(f1.values())
ma = sorted(f2a.values())
m2 = sorted(f2.values())
m3 = sorted(f3.values())
row = "%-26s %9s %9s %9s %9s"
print(row % ("", "Model 1", "Model 2a", "Model 2b", "Model 3"))
print(row % ("fitted parameters", "0", "1", "1", "2"))
print(row % ("f_u comes from", "K_a", "K_a", "measured", "not used"))
print(row % ("tubular factor T", "=1", "fitted", "fitted", "not used"))
print("%-26s %8.0fx %8.1fx %8.1fx %8.1fx" % (
    "median fold error", m1[len(m1) // 2], ma[len(ma) // 2],
    m2[len(m2) // 2], m3[len(m3) // 2]))
print("%-26s %8.0fx %8.1fx %8.1fx %8.1fx" % (
    "worst fold error", m1[-1], ma[-1], m2[-1], m3[-1]))
print()
worst = max(f2, key=f2.get)
print("Model 2's worst compound is %s at %.0fx, and it is informative:"
      % (worst, f2[worst]))
print("its own T is %.2f, the only one above 1 -- the kidney SECRETES it"
      % T[worst])
print("rather than reabsorbing it, so a single shared T-hat cannot fit it.")'''


def main():
    nb = nbf.v4.new_notebook()
    nb.cells = [
        md(r"""# Four models for a PFAS half-life

**The simplest rungs, in order of what they add.** Model 1 fits nothing.
Models 2a and 2b fit one number each — the same number, differing only in
where $f_u$ comes from. Model 3 fits two and throws the mechanism away.

| | Model 1 | Model 2a | Model 2b | Model 3 |
|---|---|---|---|---|
| fitted parameters | **0** | **1** | **1** | **2** |
| $f_u$ from | $K_a$ | $K_a$ | measured | — |
| tubular factor $T$ | assumed 1 | fitted | fitted | — |
| what it needs | $K_a$, $V_d$ | $K_a$, $V_d$ | $f_u$, $V_d$ | $K_a$ + past $t_{1/2}$ |

Models 1, 2a and 2b rest on the same two equations, so those comparisons are
clean — one change at a time. 1 → 2a fits $T$ and changes nothing else;
2a → 2b swaps the $f_u$ source and changes nothing else. Model 3 shares
nothing with them except the data.

**Scope.** Straight-chain PFCA/PFSA with 4 to 12 carbons, the nine with human
toxicokinetic data. Reads three files from `../../Data`."""),
        co(SETUP),
        md(r"""## The shared chain

Two standard results, then one assumption each.

**Half-life from clearance.** With amount $A = V_d C$ cleared in proportion to
concentration, $\frac{dA}{dt} = -CL\cdot C$ integrates to $C = C_0e^{-kt}$ with
$k = CL/V_d$, so

$$t_{1/2} = \frac{\ln 2 \cdot V_d}{CL}\tag{3}$$

**Clearance from filtration.** Only unbound ligand crosses the glomerulus, so
the filtered load is $\mathrm{GFR}\cdot f_u C$. Let $T$ be the share of it that
actually leaves in urine. Clearance is excretion per unit plasma concentration,
so $C$ divides out:

$$CL_R = f_u \cdot \mathrm{GFR} \cdot T\tag{2}$$

$T=1$ is pure filtration, $T<1$ net reabsorption, $T>1$ net secretion. **$T$ is
a residual**: everything the glomerular picture leaves out lands in it."""),
        md(r"""## Model 1 — binding only, nothing fitted

Take $f_u$ from the binding constant. With $n$ equivalent sites per albumin and
the ligand vastly outnumbered by them,

$$f_u = \frac{1}{1 + n[\mathrm{Alb}]K_a}\tag{1}$$

Set $T = 1$ — filtration alone, nothing reabsorbed — and substitute (1) into
(2) into (3):

$$\boxed{\;t_{1/2} = \frac{\ln 2 \cdot V_d\,(1 + n[\mathrm{Alb}]K_a)}{\mathrm{GFR}}\;}\tag{4}$$

Nothing on the right is fitted. Everything is measured or physiological."""),
        co(M1_CODE),
        md(r"""**About one day, against a measured nine months.**

A reasonable prior before looking is "a few days" — albumin binding is strong,
so the compound is mostly bound, so filtration is slow. That prior is *right*,
and that is the problem: the measurements are in years.

Worth knowing: the albumin literature disagrees about $K_a$ by roughly 700-fold
across studies, which moves this answer between 0.05 and 36 days. **Every value
in that range is still in days.** Being wrong 700-fold about the chemistry
barely matters when the prediction is wrong 2000-fold."""),
        md(r"""## Model 2 — the same chain, with one fitted number

Keep (2) and (3). Change two things:

1. use the **measured** $f_u$ instead of the binding-derived one;
2. stop assuming $T = 1$ and fit **one** $\hat{T}$ shared by all nine.

$$\boxed{\;t_{1/2} = \frac{\ln 2 \cdot V_d}{f_u \cdot \mathrm{GFR} \cdot \hat{T}}\;}\tag{8}$$

$\hat{T}$ is the geometric mean of the per-compound tubular factors, each
computed from that compound's own measured clearance with the faecal share
removed first:

$$T_i = \frac{CL_{\mathrm{urinary},i}}{f_{u,i}\cdot \mathrm{GFR}}\tag{9}$$

**Urinary, not total.** $T$ describes the kidney, so clearance that left by the
gut must not be counted as filtrate that survived. Abraham measured the split
for four compounds (PFOA 83% urinary, PFNA 42%, PFDA 39%, PFDoDA 40%); for the
other five, elimination was urinary in full.

The geometric mean, because $T$ enters multiplicatively and the thing being
scored is a *fold* error. Scoring is **leave-one-out**: each compound is
predicted from a $\hat{T}$ that excluded it, so the one parameter is not
fitted on the answer."""),
        co(M2_CODE),
        md(r"""## Model 2a — which of Model 2's two changes paid?

Model 2 changed **two** things relative to Model 1: it fitted $\hat{T}$, *and*
it swapped the binding-derived $f_u$ for a measured one. That is a confound —
the 250-fold gain cannot be attributed to either change.

So hold $f_u$ fixed at the binding-derived value and fit $\hat{T}$ anyway.
Everything else is identical to Model 2.

There is an exact identity hiding here. Since $t_{1/2}=\ln2\,V_d/CL$, equation
(9) with the binding-derived $f_u$ reduces to

$$T_i = \frac{CL_{\mathrm{urinary},i}}{f_{u,i}\,\mathrm{GFR}}
      = \underbrace{\frac{t^{\,\mathrm{M1}}_{1/2,i}}{t^{\,\mathrm{obs}}_{1/2,i}}}_{\text{Model 1's fold bias}}\times\;(\text{urinary share})_i$$

so **fitting $\hat{T}$ is arithmetically the same as recentring Model 1 on its
own geometric-mean bias.** It can remove an offset. It cannot add information.
Whether that is enough is an empirical question — and the cell below answers
it three ways: against the null, by how far the predictions spread, and by
rank correlation."""),
        co(M2A_CODE),
        md(r"""**It does not work, and the way it fails is the lesson.**

The fold errors look respectable — median 5.2×, worst 23×, far better than
Model 1's 500×. But the three diagnostics say that is an illusion:

- the **null model** (predict one number for everything) has a *better* median;
- the predictions span 21-fold where the measurements span 481-fold;
- the **rank correlation is +0.03** — essentially no ability to order the
  compounds at all.

A predictor that never leaves the middle of the range cannot be badly wrong,
and cannot be right for a reason. The good worst-case is under-dispersion,
not accuracy.

**Why.** Binding-derived $f_u$ spans 10-fold across these nine compounds;
measured $f_u$ spans 2181-fold. Equation (1) fed with literature $K_a$ cannot
generate the range that exists. Worse, the discrepancy is not constant — it
runs from 1× for PFBA to 226× for PFDoDA, a monotone trend with chain length.
A single $\hat{T}$ removes offsets, never trends.

**The finding:** literature albumin binding constants cannot substitute for a
measured unbound fraction here. Not because they are biased — a fitted
constant removes bias — but because they compress the very range the model
needs, and compress it systematically."""),
        md(r"""## Model 3 — abandon the mechanism, fit a line

Both models above are built from physiology. This one is not. Regress the
half-life directly on the binding constant:

$$\boxed{\;\log_{10} t_{1/2} = a + b\,\log_{10} K_a\;}\tag{6}$$

Two parameters, no $V_d$, no GFR, no $T$. Scored leave-one-out, so each
compound is predicted from a line fitted without it.

**The slope is a diagnostic, and the mechanism fixes its value.** In the
tight-binding limit $f_u \approx 1/(n[\mathrm{Alb}]K_a)$, so equation (4)
becomes $t_{1/2} \propto K_a$. If $V_d$, GFR and $T$ do not themselves track
$K_a$, taking logs gives

$$\log_{10} t_{1/2} = \text{const} + \underbrace{1}_{b}\cdot\log_{10}K_a
\qquad\Longrightarrow\qquad b = +1\tag{7}$$

So the fitted slope is testable against a prediction. Watch what it comes
out as."""),
        co(M3_CODE),
        md(r"""**The fit works and the slope refutes it.** $b = +2.17$, not
$+1$ — more than twice the mechanistic value. The line is not reporting
binding; it is absorbing chain length, which happens to correlate with both
$K_a$ and the half-life. That is why it predicts well here and would not
transfer to a compound outside this series, or to another species.

Note also what it costs: Model 3 needs a measured half-life for every
compound it was fitted on. It cannot be carried to a new compound the way a
mechanism can."""),
        co(FIG_CODE),
        co(CMP_CODE),
        md(r"""## What this says, and where to go next

**One fitted number is worth about 250-fold.** Not better chemistry — the
kidney. $\hat{T} \approx 0.035$ means roughly 97% of what is filtered comes
back, and nothing in the binding data could have told you that.

**Model 1 is not rescued by better $K_a$.** The gap is three orders of
magnitude; the entire disagreement in the albumin literature is less than one.

**Model 2's failure is the interesting part.** PFDoDA is the one compound whose
$T$ exceeds 1 — the kidney *secretes* it — so a single shared $\hat{T}$ cannot
fit it, and it misses by ~140-fold. That is a real limit of a one-parameter
model, not noise.

### The next rungs, in order of what they add

1. **Let $T$ vary with chain length** instead of being one constant. Two
   parameters. Fixes the trend, still fails PFDoDA.
2. **Take $f_u$ from $K_a$ again, now that $T$ is fitted** — this is the test
   of whether binding can replace a measurement. It can, nearly: the two give
   almost the same answer.
3. **Drop the mechanism entirely** and regress $\log t_{1/2}$ on $\log K_a$, or
   on chain length. More accurate on these nine, and it explains nothing.

Each is a small step from here. The companion document
`report/ALBUMIN_TK_TWO_MODELS.pdf` states these two models and what they
establish; `ALBUMIN_TK_DERIVATIONS.pdf` has all sixteen equations when you want
the rest."""),
    ]
    nb.metadata = {
        "kernelspec": {"display_name": "Python 3", "language": "python",
                       "name": "python3"},
        "language_info": {"name": "python"},
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    nbf.write(nb, str(OUT))
    print("wrote notebooks/%s  (%d cells)" % (OUT.name, len(nb.cells)))


if __name__ == "__main__":
    main()
