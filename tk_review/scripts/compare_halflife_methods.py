#!/usr/bin/env python3
"""Every half-life method in this project, compared compound by compound.

    python3 -I scripts/compare_halflife_methods.py

Writes db/halflife_method_comparison.csv and two figures:
    figures/halflife_method_heatmap.png     fold error, compound x method
    figures/halflife_method_scatter.png     predicted vs measured, per method

WHY THIS EXISTS. The project tested the methods one at a time, each in its own
stage, each scored by a median over compounds. A median hides the thing a risk
assessor actually needs: whether a method that is good on average is good on
THIS compound. PFOA and PFHxS are not interchangeable rows in a table.

SCORING IS COMPARABLE BY CONSTRUCTION.
  * Methods with a fitted parameter are scored LEAVE-ONE-OUT -- each compound
    is predicted from a fit that excluded it. Taken from stage 30, which
    already does this, or computed the same way here.
  * Methods with no fitted parameter need no LOO and get none.
  * A NULL is included. Predicting the geometric mean half-life uses no
    chemistry at all, and any method that cannot beat it has earned nothing.
    This is not decoration: it reversed the verdict on Test 1 earlier in this
    project.

THE SCOPE is the nine human compounds, PFCA/PFSA with 4-12 carbons.
"""
import csv
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                   # noqa: E402
import numpy as np                                                # noqa: E402

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DB = os.path.join(HERE, "db")
DATA = os.path.join(os.path.dirname(HERE), "Data")
FIGS = os.path.join(HERE, "figures")

LN2, GFR, ALB = math.log(2.0), 2570.0, 6.0e-4

# Sequential blue ramp, light -> dark, from the design system. One hue: this
# is a magnitude, not an identity, so it must not be a categorical palette.
RAMP = ["#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced",
        "#338ced", "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96"]
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, GRID = "#1a1a1a", "#6b6b6b", "#e4e4e4"

plt.rcParams.update({
    "figure.dpi": 130, "savefig.dpi": 130, "font.size": 9,
    "axes.edgecolor": MUTED, "axes.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "text.color": INK, "axes.labelcolor": INK,
    "legend.frameon": False, "figure.facecolor": "white",
})


def rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))


def gmean(v):
    v = list(v)
    return 10 ** (sum(math.log10(x) for x in v) / len(v))


def ols(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    return my - b * mx, b


# ------------------------------------------------------------------ inputs
HUM = {}
for r in rows(os.path.join(DATA, "human_tk.csv")):
    HUM[r["chemical"]] = dict(
        nc=int(r["n_carbons"]), t=float(r["t_half_d"]),
        vd=float(r["vd_mL_kg"]), cl=float(r["cl_mL_d_kg"]),
        fu=float(r["fu_ryu"]))

ka_acc = {}
for r in rows(os.path.join(DATA, "albumin_ka.csv")):
    if r["species"] == "human":
        ka_acc.setdefault(r["chemical"], []).append(float(r["ka_M"]))
KA = {c: gmean(v) for c, v in ka_acc.items()}

CS = sorted(HUM, key=lambda c: (HUM[c]["nc"], c))

# ------------------------------------------------------- methods, in order
# Each entry: label, short name, dict {compound: predicted days}.
pred = {}

# 1. equation (4): f_u from K_a, T = 1. Nothing fitted. The crudest step.
pred["(4) binding only"] = {
    c: LN2 * HUM[c]["vd"] * (1 + 2 * ALB * KA[c]) / GFR
    for c in CS if c in KA}

# 2. M1a: measured f_u, T = 1. Nothing fitted.
pred["M1a  measured f_u, T=1"] = {
    c: LN2 * HUM[c]["vd"] / (HUM[c]["fu"] * GFR) for c in CS}

# 3-6. M1b, M1c, M1d and the QSAR, taken from stage 30, which fits them
#      leave-one-out on the same nine compounds.
STAGE30 = {
    "M1b: T = fitted constant": "M1b  measured f_u, T fitted",
    "M1c: log T = a + b*nC": "M1c  T from chain length",
    "M1d: f_u from albumin K_a (n=2), T fitted": "M1d  K_a f_u, T fitted",
    "QSAR log t½ ~ nC": "QSAR  nC",
    "QSAR log t½ ~ nC + nC^2": "QSAR  nC+nC²",
    "QSAR log t½ ~ nC + nC^2 + head": "QSAR  nC+nC²+head",
}
for r in rows(os.path.join(DB, "stage30_models.csv")):
    if r["stratum"] != "all 9 (f_u mixed)":
        continue
    lab = STAGE30.get(r["model"])
    if lab:
        pred.setdefault(lab, {})[r["chemical"]] = float(r["t_half_predicted_d"])

# 7. Attempt 2: log t-half ~ log K_a, fitted here, leave-one-out.
fit_cs = [c for c in CS if c in KA]
xs = [math.log10(KA[c]) for c in fit_cs]
ys = [math.log10(HUM[c]["t"]) for c in fit_cs]
loo = {}
for i, c in enumerate(fit_cs):
    a, b = ols([xs[j] for j in range(len(xs)) if j != i],
               [ys[j] for j in range(len(ys)) if j != i])
    loo[c] = 10 ** (a + b * xs[i])
pred["(6) regression on log K_a"] = loo

# 8. NULL: the geometric mean half-life, leave-one-out. No chemistry at all.
null = {}
for c in CS:
    others = [HUM[x]["t"] for x in CS if x != c]
    null[c] = gmean(others)
pred["NULL  geometric mean"] = null

ORDER = ["(4) binding only", "M1a  measured f_u, T=1",
         "(6) regression on log K_a",
         "QSAR  nC", "QSAR  nC+nC²", "QSAR  nC+nC²+head",
         "M1c  T from chain length", "M1b  measured f_u, T fitted",
         "M1d  K_a f_u, T fitted", "NULL  geometric mean"]

# What each method must be GIVEN before it can predict at all. For a compound
# with no measurements this decides the choice more than fold error does:
# only the QSARs can produce a number from structure alone.
SHORT = {
    "(4) binding only": "(4)",
    "M1a  measured f_u, T=1": "M1a",
    "(6) regression on log K_a": "(6)",
    "QSAR  nC": "Q:nC",
    "QSAR  nC+nC²": "Q:nC²",
    "QSAR  nC+nC²+head": "Q:+head",
    "M1c  T from chain length": "M1c",
    "M1b  measured f_u, T fitted": "M1b",
    "M1d  K_a f_u, T fitted": "M1d",
    "NULL  geometric mean": "NULL",
}

NEEDS = {
    "(4) binding only": "K_a + V_d",
    "M1a  measured f_u, T=1": "f_u + V_d",
    "(6) regression on log K_a": "K_a",
    "QSAR  nC": "structure",
    "QSAR  nC+nC²": "structure",
    "QSAR  nC+nC²+head": "structure",
    "M1c  T from chain length": "f_u + V_d",
    "M1b  measured f_u, T fitted": "f_u + V_d + T",
    "M1d  K_a f_u, T fitted": "K_a + V_d + T",
    "NULL  geometric mean": "nothing",
}
ORDER = [m for m in ORDER if m in pred]


def fold(p, o):
    return max(p / o, o / p)


# ------------------------------------------------------------------ table
print("FOLD ERROR BY COMPOUND AND METHOD  (leave-one-out wherever fitted)")
print()
head = "%-8s %4s %9s" % ("PFAS", "nC", "measured")
for m in ORDER:
    head += " %12s" % SHORT[m]
print(head)
print("-" * len(head))

table = []
for c in CS:
    line = "%-8s %4d %9.0f" % (c, HUM[c]["nc"], HUM[c]["t"])
    rec = {"chemical": c, "n_carbons": HUM[c]["nc"],
           "t_half_measured_d": HUM[c]["t"]}
    for m in ORDER:
        p = pred[m].get(c)
        if p is None:
            line += " %12s" % "-"
            continue
        f = fold(p, HUM[c]["t"])
        line += " %11.1fx" % f
        rec[m + " | predicted_d"] = round(p, 3)
        rec[m + " | fold_error"] = round(f, 3)
    table.append(rec)
    print(line)

print("-" * len(head))
med = "%-8s %4s %9s" % ("median", "", "")
for m in ORDER:
    fs = sorted(fold(pred[m][c], HUM[c]["t"]) for c in CS if c in pred[m])
    med += " %11.1fx" % fs[len(fs) // 2]
print(med)
wor = "%-8s %4s %9s" % ("worst", "", "")
for m in ORDER:
    fs = sorted(fold(pred[m][c], HUM[c]["t"]) for c in CS if c in pred[m])
    wor += " %11.1fx" % fs[-1]
print(wor)

inp = "%-8s %4s %9s" % ("needs", "", "")
for m in ORDER:
    inp += " %12s" % NEEDS[m]
print(inp)

print()
nullmed = sorted(fold(null[c], HUM[c]["t"]) for c in CS)
nullmed = nullmed[len(nullmed) // 2]
beat = [m for m in ORDER if m != "NULL  geometric mean"
        and sorted(fold(pred[m][c], HUM[c]["t"])
                   for c in CS if c in pred[m])[
            len([c for c in CS if c in pred[m]]) // 2] < nullmed]
print("Methods that beat the null on median (%.1fx): %s"
      % (nullmed, ", ".join(SHORT[m] for m in beat) or "NONE"))

out = os.path.join(DB, "halflife_method_comparison.csv")
keys = ["chemical", "n_carbons", "t_half_measured_d"]
for m in ORDER:
    keys += [m + " | predicted_d", m + " | fold_error"]
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=keys)
    w.writeheader()
    for rec in table:
        w.writerow(rec)
print("\nwrote db/halflife_method_comparison.csv  (%d rows)" % len(table))


# --------------------------------------------------------------- figure A
# Job: one magnitude across two categories -> heatmap on a SEQUENTIAL ramp.
# Fold error is a magnitude, so it takes one hue light-to-dark, never a
# categorical palette and never a rainbow.
def shade(f):
    # log-spaced: 1x is the lightest step, 1000x the darkest
    t = min(max(math.log10(max(f, 1.0)) / 3.0, 0.0), 1.0)
    return RAMP[min(int(t * len(RAMP)), len(RAMP) - 1)]


fig, ax = plt.subplots(figsize=(9.6, 4.6))
for j, c in enumerate(CS):
    for i, m in enumerate(ORDER):
        p = pred[m].get(c)
        if p is None:
            continue
        f = fold(p, HUM[c]["t"])
        ax.add_patch(plt.Rectangle((i, j), 1, 1, facecolor=shade(f),
                                   edgecolor="white", linewidth=1.4))
        # text ink, never the series colour; flip to white on the dark steps
        dark = math.log10(max(f, 1.0)) / 3.0 > 0.55
        ax.text(i + 0.5, j + 0.5, ("%.0f" % f) if f >= 10 else ("%.1f" % f),
                ha="center", va="center", fontsize=8.5,
                color="white" if dark else INK)
ax.set_xlim(0, len(ORDER))
ax.set_ylim(0, len(CS))
ax.set_xticks([i + 0.5 for i in range(len(ORDER))])
ax.set_xticklabels([SHORT[m] for m in ORDER], fontsize=8.5)
ax.set_yticks([j + 0.5 for j in range(len(CS))])
ax.set_yticklabels(["%s  C%d" % (c, HUM[c]["nc"]) for c in CS], fontsize=9)
ax.invert_yaxis()
for s in ax.spines.values():
    s.set_visible(False)
ax.tick_params(length=0)
ax.set_title("Fold error by compound and method  (lighter is better; "
             "leave-one-out wherever fitted)", fontsize=10.5, pad=12)
fig.text(0.5, 0.015, "nothing fitted  →  one fitted parameter  →  no "
         "chemistry at all", ha="center", color=MUTED, fontsize=9)
plt.tight_layout(rect=(0, 0.04, 1, 1))
pa = os.path.join(FIGS, "halflife_method_heatmap.png")
plt.savefig(pa, bbox_inches="tight")
plt.close()
print("wrote figures/halflife_method_heatmap.png")

# --------------------------------------------------------------- figure B
# Job: compare a prediction against an identity, for several methods ->
# small multiples with a 1:1 line. One panel per method keeps every series to
# a single colour, so no categorical palette is needed at all.
n = len(ORDER)
ncol = 4
nrow = (n + ncol - 1) // ncol
fig, axes = plt.subplots(nrow, ncol, figsize=(11.0, 3.0 * nrow),
                         sharex=True, sharey=True)
axes = np.atleast_1d(axes).ravel()
lo, hi = 0.05, 2e4
for k, m in enumerate(ORDER):
    ax = axes[k]
    ax.plot([lo, hi], [lo, hi], color=MUTED, lw=1.0, zorder=1)
    for c in CS:
        p = pred[m].get(c)
        if p is None:
            continue
        ax.scatter(HUM[c]["t"], p, s=30, color=BLUE, edgecolor="white",
                   linewidth=0.7, zorder=3)
    fs = sorted(fold(pred[m][c], HUM[c]["t"]) for c in CS if c in pred[m])
    ax.set(xscale="log", yscale="log", xlim=(lo, hi), ylim=(lo, hi))
    ax.set_title("%s\nmedian %.1f×" % (m, fs[len(fs) // 2]), fontsize=9.5)
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
for k in range(n, len(axes)):
    axes[k].set_visible(False)
for ax in axes[-ncol:]:
    if ax.get_visible():
        ax.set_xlabel("measured $t_{1/2}$ (d)")
for r in range(nrow):
    axes[r * ncol].set_ylabel("predicted (d)")
fig.suptitle("Predicted against measured, one panel per method "
             "(the line is exact agreement)", fontsize=11, y=1.00)
plt.tight_layout()
pb = os.path.join(FIGS, "halflife_method_scatter.png")
plt.savefig(pb, bbox_inches="tight")
plt.close()
print("wrote figures/halflife_method_scatter.png")
