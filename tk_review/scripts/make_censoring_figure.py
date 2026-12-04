"""Assay conditions in the human albumin-binding literature.

Job: show that reported binding constants come from assays run at albumin
concentrations spanning 600-fold, and that the concentration sets a hard
ceiling on the constant the assay can resolve.

Form: scatter, two continuous variables plus a reference curve. Two
categories (within / above ceiling), so a legend is present and both are
direct-labelled by colour AND marker shape (secondary encoding).
"""
import csv, math, pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MW = 66463.0
BLUE, ORANGE, GREY = "#2a78d6", "#eb6834", "#6b6b6b"
INK, GRID = "#1a1a1a", "#e4e4e4"

src = pathlib.Path(__file__).resolve().parents[2] / "Data" / "albumin_logk_loading.csv"
pts = []
for r in csv.DictReader(open(src)):
    if r["species"] != "human" or not (r.get("protein_uM") and r.get("logK")):
        continue
    try:
        a, k = float(r["protein_uM"]), float(r["logK"])
    except ValueError:
        continue
    pts.append((a, k, r["study"], r["chemical"]))

def ceiling(a_uM, fu_min=0.01):
    """Max logK an assay at this albumin can resolve, if it can measure
    down to fu_min free. f_u = 1/(1+K*A) = fu_min  ->  K = (1/fu_min - 1)/A."""
    A = a_uM * 1e-6 * MW / 1000.0          # uM -> kg albumin / L
    return math.log10((1.0 / fu_min - 1.0) / A)

ok  = [(a, k) for a, k, _, _ in pts if k <= ceiling(a)]
over = [(a, k, s, c) for a, k, s, c in pts if k > ceiling(a)]

fig, ax = plt.subplots(figsize=(7.0, 4.8))
xs = [10 ** (i / 40.0) for i in range(-10, 120)]
xs = [x for x in xs if 0.5 <= x <= 1200]
ax.plot(xs, [ceiling(x) for x in xs], color=GREY, lw=2, zorder=2)
ax.annotate("resolvability ceiling\n(1% free detectable)", (3.0, ceiling(3.0)),
            xytext=(0, -42), textcoords="offset points", color=GREY,
            fontsize=9, ha="left", linespacing=1.3)

ax.scatter([a for a, _ in ok], [k for _, k in ok], s=46, color=BLUE,
           edgecolor="white", linewidth=0.8, zorder=3,
           label="within the assay's ceiling  (n=%d)" % len(ok))
ax.scatter([a for a, _, _, _ in over], [k for _, k, _, _ in over], s=95,
           color=ORANGE, marker="^", edgecolor="white", linewidth=0.9, zorder=4,
           label="above it — unresolvable  (n=%d)" % len(over))
for a, k, s, c in over:
    ax.annotate("%s, %s" % (c, s.split()[0]), (a, k), xytext=(-8, 9),
                textcoords="offset points", fontsize=8, color=INK, ha="right")

ax.set_xscale("log")
ax.set(xlim=(0.6, 1100), ylim=(0.3, 6.4),
       xlabel="albumin concentration in the assay  (µM)",
       ylabel="reported $\\log K$  (human albumin)",
       title="Binding constants are measured 600-fold apart in albumin")
ax.grid(True, color=GRID, lw=0.6)
ax.set_axisbelow(True)
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
ax.legend(loc="lower left", fontsize=9, frameon=False)
fig.text(0.012, 0.015,
         "Each point is one compound in one study, %d in all. The ceiling is where the free fraction "
         "falls below 1%%\nand can no longer be resolved; it falls as albumin rises. "
         "Assays at 1 µM and at 600 µM are not measuring on one scale." % len(pts),
         fontsize=8, color=GREY, linespacing=1.4)
fig.tight_layout(rect=(0, 0.075, 1, 1))
out = pathlib.Path(__file__).resolve().parents[1] / "figures" / "assay_conditions.png"
fig.savefig(out, dpi=200, bbox_inches="tight")
print("wrote", out, "| points:", len(pts), "| over ceiling:", len(over))
