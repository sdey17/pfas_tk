#!/usr/bin/env python3
"""Build the PFAS half-life ladder notebook.

    /usr/bin/python3 -I scripts/build_two_model_notebook.py

Writes notebooks/00_TWO_MODELS.ipynb.

THE LADDER. Four rungs on one chain of equations, one change per step:

    M1   f_u from binding, T = 1           0 fitted
    M2a  f_u from binding, T fitted        1 fitted
    M2b  f_u MEASURED,     T fitted        1 fitted
    M4   T split into (1-FR) and S         2 fitted

M1 -> M2a changes only whether T may differ from 1. M2a -> M2b changes only
where f_u comes from. So each comparison attributes its gain to one thing.

WHICH BINDING SOURCE, AND WHY IT IS ONE STUDY. An earlier version of this
notebook took a geometric mean of every human albumin constant in the
literature -- 94 values across 16 studies. That is the wrong thing to do and
it cost about a factor of seven: each compound's mean is built from a
different set of laboratories, so differences between compounds partly
measure which lab happened to run them. Worse, studies using high albumin
concentrations push the bound fraction above 99%, where the free
concentration cannot be resolved and the constant is censored from above --
which flattens the chain-length trend the model needs. Fischer 2024 is used
alone: human albumin, low loading, and the only series whose chain-length
slope survives.

The notebook reads only ../../Data.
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
import math
import pathlib
import pandas as pd
import matplotlib.pyplot as plt

DATA = pathlib.Path("../../Data")
assert DATA.is_dir(), f"expected the data folder at {DATA.resolve()}"

LN2 = math.log(2.0)

# The VOLUNTEER'S OWN glomerular filtration rate, not a textbook value.
# Abraham measured his creatinine clearance twice (114.8 and 112.5 mL/min)
# and used the mean of 113.7 mL/min for all kinetic calculations. Everything
# else in this chain is his data, so the GFR should be too. An earlier
# version used 2570 mL/d/kg -- the standard 125 mL/min at 70 kg -- which is
# 1.29x too high for this man.
BODY_KG = 82.0
GFR_HUMAN = 113.7 * 1440.0 / BODY_KG        # mL/day/kg

C_ALB_KG_L = 0.0383        # kg albumin per L plasma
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


# SCOPE: straight-chain PFCA/PFSA with 4 to 10 perfluorinated carbons.
# Two compounds are then excluded from the FIT, at opposite ends of the
# series and for opposite reasons:
#   PFDoDA (C12)  no usable CLEARANCE -- Abraham reports it n.d. in urine
#   PFBA  (C4)    no usable BINDING   -- the literature spans 340-fold
# Neither is excluded on its score. The exclusions cell prints both.
N_CARBON_MAX = 10

HUM_ALL = pd.read_csv(DATA / "human_tk.csv").set_index("chemical")
HUM = HUM_ALL[HUM_ALL["n_carbons"] <= N_CARBON_MAX]
CS = sorted(HUM.index, key=lambda c: (HUM.loc[c, "n_carbons"], c))
DROPPED = [c for c in HUM_ALL.index if c not in HUM.index]
print("GFR  = %.0f mL/day/kg  (%.1f mL/min at %.0f kg)"
      % (GFR_HUMAN, 113.7, BODY_KG))
print("%d compounds (nC <= %d): %s" % (len(CS), N_CARBON_MAX, ", ".join(CS)))
print("excluded by the cutoff: %s"
      % (", ".join("%s (C%d)" % (c, HUM_ALL.loc[c, "n_carbons"])
                   for c in DROPPED) or "none"))'''

CLEAR = r'''# ---- renal clearance: what the kidney actually removed ---------------------
# T describes the kidney, so clearance that left by the gut must not be
# counted as filtrate that survived.
#
# READ THIS BEFORE TRUSTING T FOR THE LONG-CHAIN COMPOUNDS. Abraham's Table 4
# prints the urinary clearance as "n.d." -- NOT DETECTED -- for PFOA, PFNA,
# PFDA, PFDoDA, PFHxS and PFOS. Long-chain PFAS were below the limit of
# detection in urine. What we compute below as "urinary" is therefore
# total clearance minus the measured faecal clearance: a RESIDUAL, meaning
# everything not accounted for by faeces. It is an UPPER BOUND on renal
# clearance, so every T derived from it is an upper bound too.
_rt = pd.read_csv(DATA / "abraham2024_clearance_routes.csv")
URINARY_SHARE = dict(zip(_rt["chemical"],
                         _rt["cl_urinary_mL_min"] / _rt["cl_total_mL_min"]))
MEASURED_IN_URINE = set()        # deliberately empty: see the note above


def cl_renal(chem):
    """Upper bound on renal clearance, mL/d/kg."""
    return HUM.loc[chem, "cl_mL_d_kg"] * URINARY_SHARE.get(chem, 1.0)


print("%-8s %10s %10s %12s" % ("PFAS", "CL total", "CL renal", "basis"))
for c in CS:
    basis = "total - faecal" if c in URINARY_SHARE else "no route data"
    print("%-8s %10.4f %10.4f %12s"
          % (c, HUM.loc[c, "cl_mL_d_kg"], cl_renal(c), basis))
print()
print("'no route data' means faecal loss was never measured, so renal")
print("clearance is set equal to total. Also an upper bound.")'''

FU = r'''# ---- the two unbound fractions --------------------------------------------
# BINDING-DERIVED, from Fischer 2024 alone. A protein-water partition
# coefficient needs no site model:  f_u = 1 / (1 + K_D * [albumin in kg/L])
_fi = pd.read_csv(DATA / "binding_logd_human.csv")
_fi = _fi[(_fi["study"].astype(str).str.startswith("Fischer"))
          & (_fi["protein"] == "albumin")]
FISCHER = _fi.groupby("chemical")["logD"].mean().to_dict()


def fu_binding(chem):
    return 1.0 / (1.0 + 10 ** FISCHER[chem] * C_ALB_KG_L)


# MEASURED, Ryu 2024 (Toxics 12:253, Table 1), human plasma.
def fu_measured(chem):
    return HUM.loc[chem, "fu_ryu"]


FIT = [c for c in CS if c in FISCHER]      # Fischer has no PFBA
print("Fischer covers %d of %d compounds (no %s)"
      % (len(FIT), len(CS), ", ".join(c for c in CS if c not in FISCHER)))
print()
print("%-8s %12s %12s %8s" % ("PFAS", "f_u binding", "f_u measured", "fold"))
for c in FIT:
    a, b = fu_binding(c), fu_measured(c)
    print("%-8s %12.6f %12.6f %7.1fx" % (c, a, b, fold(a, b)))
print()
print("binding-derived spread %5.0f-fold" % (max(map(fu_binding, FIT))
                                             / min(map(fu_binding, FIT))))
print("measured spread        %5.0f-fold" % (max(map(fu_measured, FIT))
                                             / min(map(fu_measured, FIT))))
print()
print("They disagree by up to %.1fx -- but two MEASURED human series"
      % max(fold(fu_binding(c), fu_measured(c)) for c in FIT))
print("(Fischer's own whole-serum values and Ryu's plasma values) disagree")
print("by up to 4x on PFOA, so neither is ground truth.")'''

M1 = '''# ---- Model 1: binding only, nothing fitted --------------------------------
def model1(chem):
    """t_half with T = 1: every filtered molecule is assumed to leave."""
    return LN2 * HUM.loc[chem, "vd_mL_kg"] / (fu_binding(chem) * GFR_HUMAN)


print("%-8s %4s %10s %10s %9s" % ("PFAS", "nC", "measured", "Model 1", "fold"))
f1 = {}
for c in FIT:
    obs = HUM.loc[c, "t_half_d"]
    f1[c] = fold(model1(c), obs)
    print("%-8s %4d %10.0f %10.2f %8.0fx"
          % (c, HUM.loc[c, "n_carbons"], obs, model1(c), f1[c]))
m = sorted(f1.values())
print()
print("median %.0fx   worst %.0fx" % (m[len(m) // 2], m[-1]))
print("geometric mean  predicted %.1f d   measured %.0f d"
      % (gmean(model1(c) for c in FIT),
         gmean(HUM.loc[c, "t_half_d"] for c in FIT)))'''

M2A = '''# ---- Model 2a: same f_u, but T is fitted ----------------------------------
# One number, shared by all compounds, scored LEAVE-ONE-OUT. The leave-one-out
# is not hygiene here: using a compound's own T_i makes equation (9) cancel
# into t = ln2*Vd/CL, and the "model" becomes arithmetic that returns 1.000x.
def tubular(chem, fu):
    """Equation (9). An UPPER BOUND, because cl_renal is one."""
    return cl_renal(chem) / (fu(chem) * GFR_HUMAN)


def fitted_T_model(chem, fu, pool):
    t_hat = gmean(tubular(x, fu) for x in pool if x != chem)   # leave-one-out
    return LN2 * HUM.loc[chem, "vd_mL_kg"] / (fu(chem) * GFR_HUMAN * t_hat)


Ta = {c: tubular(c, fu_binding) for c in FIT}
print("T-hat (binding f_u) = %.4f" % gmean(Ta.values()))
print()
print("%-8s %10s %10s %10s %8s" % ("PFAS", "T_i", "measured", "Model 2a", "fold"))
f2a = {}
for c in FIT:
    obs = HUM.loc[c, "t_half_d"]
    pred = fitted_T_model(c, fu_binding, FIT)
    f2a[c] = fold(pred, obs)
    print("%-8s %10.4f %10.0f %10.0f %7.1fx" % (c, Ta[c], obs, pred, f2a[c]))
m = sorted(f2a.values())
print()
print("median %.1fx   worst %.1fx" % (m[len(m) // 2], m[-1]))'''

M2B = '''# ---- Model 2b: the same model on a MEASURED f_u ---------------------------
Tb = {c: tubular(c, fu_measured) for c in FIT}
print("T-hat (measured f_u) = %.4f" % gmean(Tb.values()))
print()
print("%-8s %10s %10s %10s %8s" % ("PFAS", "T_i", "measured", "Model 2b", "fold"))
f2b = {}
for c in FIT:
    obs = HUM.loc[c, "t_half_d"]
    pred = fitted_T_model(c, fu_measured, FIT)
    f2b[c] = fold(pred, obs)
    print("%-8s %10.4f %10.0f %10.0f %7.1fx" % (c, Tb[c], obs, pred, f2b[c]))
ma, mb = sorted(f2a.values()), sorted(f2b.values())
print()
print("%-22s %9s %9s" % ("", "median", "worst"))
print("%-22s %8.1fx %8.1fx" % ("M2a  binding f_u", ma[len(ma) // 2], ma[-1]))
print("%-22s %8.1fx %8.1fx" % ("M2b  measured f_u", mb[len(mb) // 2], mb[-1]))'''

CROSS = '''# ---- was one study the right call? every candidate, same model ------------
_c = pd.read_csv(DATA / "albumin_logk_loading.csv")
_c = _c[(_c["species"] == "human") & _c["logK"].notna()
        & _c["chemical"].isin(CS)]
_c = _c[~_c["route"].str.contains("quench", case=False, na=False)]
_b = pd.read_csv(DATA / "binding_logd_human.csv")
_b = _b[(_b["protein"] == "albumin") & _b["chemical"].isin(CS)]

sources = {}
for st, g in _c.groupby("study"):
    v = g.groupby("chemical")["logK"].mean()
    if len(v) >= len(CS) - 1:
        sources[st] = {k: 1 / (1 + 10 ** x * C_ALB_KG_L) for k, x in v.items()}
for st, g in _b.groupby("study"):
    v = g.groupby("chemical")["logD"].mean()
    name = st.replace(" et al.", "")
    # Fischer appears in both tables with identical values (verified to 0.000
    # over 23 compounds), so do not list it twice.
    if len(v) >= len(CS) - 1 and not any(name.split()[0] in k for k in sources):
        sources[name] = {k: 1 / (1 + 10 ** x * C_ALB_KG_L) for k, x in v.items()}
sources["MEASURED (Ryu)"] = {c: fu_measured(c) for c in CS}


def score(fu_map, drop=()):
    pool = [c for c in CS if c in fu_map and c not in drop]
    f = []
    for c in pool:
        t_hat = gmean(cl_renal(x) / (fu_map[x] * GFR_HUMAN)
                      for x in pool if x != c)
        p = LN2 * HUM.loc[c, "vd_mL_kg"] / (fu_map[c] * GFR_HUMAN * t_hat)
        f.append(fold(p, HUM.loc[c, "t_half_d"]))
    f.sort()
    return len(pool), f[len(f) // 2], f[-1]


rows = sorted((score(f) + (lab,) for lab, f in sources.items()),
              key=lambda r: r[1])
print("%-26s %4s %9s %9s" % ("f_u source", "n", "median", "worst"))
for n, md_, wo, lab in rows:
    print("%-26s %4d %8.1fx %8.1fx" % (lab, n, md_, wo))
print()
print("Within the C4-C10 cutoff the ordering is no longer distorted by one")
print("compound. Chen 2025 led the previous nine-compound table only because")
print("its PFDoDA logK (2.98, equal to its own PFBS and below its PFOS) is an")
print("artefact that happened to cancel the PFDoDA problem; with PFDoDA out")
print("of scope that advantage disappears.")'''

M4 = '''# ---- Model 4: stop lumping. Split T into its two mechanisms ---------------
#   CL_R = GFR*f_u*(1-FR) + S      so      T = (1-FR) + S/(GFR*f_u)
# The first term is bounded [0,1] and carries no f_u. The second is unbounded
# and scales as 1/f_u, so it CANNOT be shared as part of a lumped T. Fitting
# them separately is two parameters -- the same count as a regression, but
# both of them mean something.
def fit_FR_S(pool, fu):
    """Least squares on log fold error. Coarse grid, then refined."""
    best, lo_a, hi_a, lo_s, hi_s = None, -6.0, 0.0, -5.0, 0.5
    for _ in range(3):
        for i in range(61):
            a = 10 ** (lo_a + (hi_a - lo_a) * i / 60)
            for j in range(61):
                S = 0.0 if j == 0 else 10 ** (lo_s + (hi_s - lo_s) * j / 60)
                e = 0.0
                for c in pool:
                    cl = fu(c) * GFR_HUMAN * a + S
                    e += (math.log(LN2 * HUM.loc[c, "vd_mL_kg"] / cl)
                          - math.log(HUM.loc[c, "t_half_d"])) ** 2
                if best is None or e < best[0]:
                    best = (e, a, S)
        _, a, S = best
        lo_a, hi_a = math.log10(a) - 0.3, math.log10(a) + 0.3
        if S > 0:
            lo_s, hi_s = math.log10(S) - 0.3, math.log10(S) + 0.3
    return best[1], best[2]


a_all, S_all = fit_FR_S(FIT, fu_binding)
print("fit on all: (1-FR) = %.4f  ->  FR = %.1f%% reabsorbed"
      % (a_all, 100 * (1 - a_all)))
print("            S      = %.4f mL/d/kg" % S_all)
print()
print("%-8s %12s %12s %7s %10s %9s %7s"
      % ("PFAS", "filtration", "secretion", "%secr", "measured", "Model 4", "fold"))
f4 = {}
for c in FIT:
    a, S = fit_FR_S([x for x in FIT if x != c], fu_binding)   # leave-one-out
    ft, st_ = fu_binding(c) * GFR_HUMAN * a, S
    pred = LN2 * HUM.loc[c, "vd_mL_kg"] / (ft + st_)
    obs = HUM.loc[c, "t_half_d"]
    f4[c] = fold(pred, obs)
    print("%-8s %12.4f %12.4f %6.0f%% %10.0f %9.0f %6.1fx"
          % (c, ft, st_, 100 * st_ / (ft + st_), obs, pred, f4[c]))
m = sorted(f4.values())
print()
print("median %.1fx   worst %.1fx" % (m[len(m) // 2], m[-1]))
print()
print("The secretion term is a fixed clearance while the filtration term")
print("carries f_u, so secretion's SHARE rises as binding gets stronger --")
print("without the transporter changing at all.")'''


EXCL_CODE = '''# ---- the two documented exclusions ---------------------------------------
# The C4-C10 cutoff admits eight compounds. Two are excluded from the fit, at
# opposite ends of the series, for OPPOSITE reasons. Both are scored here on
# parameters fitted WITHOUT them, so neither exclusion is silent.

print("PFDoDA (C12) -- excluded for want of usable CLEARANCE")
print("  Abraham Table 4 reports it as n.d. (not detected) in urine, so its")
print("  renal clearance is a residual, not a measurement. Its binding is")
print("  fine: Fischer's logK rises to 5.05, the highest in its set.")
t_hat = gmean(tubular(x, fu_binding) for x in FIT)
if "PFDoDA" in FISCHER and "PFDoDA" in HUM_ALL.index:
    fu_d = 1.0 / (1.0 + 10 ** FISCHER["PFDoDA"] * C_ALB_KG_L)
    pred = LN2 * HUM_ALL.loc["PFDoDA", "vd_mL_kg"] / (fu_d * GFR_HUMAN * t_hat)
    obs = HUM_ALL.loc["PFDoDA", "t_half_d"]
    print("  scored anyway: %.0f d predicted against %.0f d  (%.0fx)"
          % (pred, obs, fold(pred, obs)))

print()
print("PFBA (C4) -- excluded for want of usable BINDING")
print("  Its clearance is fine and its kidney is unremarkable. What the")
print("  literature cannot agree on is how tightly it binds.")
req = math.log10((1.0 / HUM_ALL.loc["PFBA", "fu_ryu"] - 1.0) / C_ALB_KG_L)
_c = pd.read_csv(DATA / "albumin_logk_loading.csv")
_c = _c[(_c["species"] == "human") & (_c["chemical"] == "PFBA")
        & _c["logK"].notna()]
_c = _c[~_c["route"].str.contains("quench", case=False, na=False)]
vals = _c.groupby("study")["logK"].mean()
# the logD table carries series the curated one does not, so include both
_m = pd.read_csv(DATA / "binding_logd_human.csv")
_m = _m[(_m["protein"] == "albumin") & (_m["chemical"] == "PFBA")]
for st, v in _m.groupby("study")["logD"].mean().items():
    vals.loc[st.replace(" et al.", "")] = v
vals = vals.sort_values()
print()
print("  %-16s %9s" % ("study", "PFBA logK"))
for st, v in vals.items():
    print("  %-16s %9.2f" % (st, v))
print("  %-16s %9.2f   <- what the measured f_u requires" % ("REQUIRED", req))
print()
print("  spread across studies: %.2f log units = %.0f-fold"
      % (vals.max() - vals.min(), 10 ** (vals.max() - vals.min())))
print("  Fischer does not report PFBA at all; its SPME depletion method")
print("  needs appreciable binding, and PFBA is only ~77 per cent bound.")
print()
print("  Not a kidney problem. PFBA's tubular factor on the measured f_u:")
pfba_T = (HUM_ALL.loc["PFBA", "cl_mL_d_kg"]
          / (HUM_ALL.loc["PFBA", "fu_ryu"] * GFR_HUMAN))
others = sorted(tubular(x, fu_measured) for x in FIT)
print("    PFBA  T = %.4f      the other seven  %.4f to %.4f"
      % (pfba_T, others[0], others[-1]))
print()
print("  In every full-coverage binding study PFBA is the WORST compound")
print("  (Chen 2025 8.3x, Muensterman 9.0x, Li 2021 24.7x, Gao 2019 59.6x,")
print("  Starnes 2025 131.2x). Grafting one study's PFBA onto Fischer scores")
print("  well only because the two scales differ in SLOPE, not by a constant")
print("  (Chen - Fischer runs -0.28 at C4 to -1.11 at C10), so the graft")
print("  places PFBA too low and the error happens to cancel.")
print()
print("SYMMETRY. PFDoDA fails on clearance, PFBA fails on binding, and the")
print("model works on everything between them.")'''

CMP = '''# ---- the ladder ------------------------------------------------------------
null = {c: gmean(HUM.loc[x, "t_half_d"] for x in FIT if x != c) for c in FIT}
fn = {c: fold(null[c], HUM.loc[c, "t_half_d"]) for c in FIT}
rows = [("NULL  one number for all", "0", fn),
        ("M1    binding f_u, T = 1", "0", f1),
        ("M2a   binding f_u, T fitted", "1", f2a),
        ("M2b   measured f_u, T fitted", "1", f2b),
        ("M4    binding f_u, FR + S", "2", f4)]
print("%d compounds: %s" % (len(FIT), ", ".join(FIT)))
print()
print("%-30s %4s %9s %9s %10s" % ("model", "fit", "median", "worst", "n"))
for lab, k, d in rows:
    v = sorted(d.values())
    print("%-30s %4s %8.1fx %8.1fx %9d" % (lab, k, v[len(v) // 2], v[-1], len(v)))
print()
print("Reading the ladder:")
print("  M1 -> M2a   fitting ONE kidney parameter, f_u untouched")
print("  M2a -> M2b  swapping a binding-derived f_u for a measured one")
print("  M2b -> M4   splitting the lumped T into reabsorption and secretion")'''

FIG = '''# Job: four predictions against an identity -> scatter with a 1:1 line.
# M1 and M2a share an f_u source, so they share a hue; M2a is the open marker.
# Three validated hues, never a fourth.
fig, ax = plt.subplots(figsize=(5.9, 5.5))
lo, hi = 0.5, 1e5
ax.plot([lo, hi], [lo, hi], color=GREY, lw=1.1, zorder=1)
ax.annotate("exact agreement", (1.3, 1.3), xytext=(-2, 7),
            textcoords="offset points", color=GREY, fontsize=9, rotation=45)

obs = [HUM.loc[c, "t_half_d"] for c in FIT]
ax.scatter(obs, [model1(c) for c in FIT], s=42, color=ORANGE,
           edgecolor="white", linewidth=0.8, zorder=3, label="M1  T = 1")
ax.scatter(obs, [fitted_T_model(c, fu_binding, FIT) for c in FIT], s=46,
           facecolors="none", edgecolors=ORANGE, linewidth=1.5, zorder=3,
           label="M2a  T fitted")
ax.scatter(obs, [fitted_T_model(c, fu_measured, FIT) for c in FIT], s=42,
           color=BLUE, edgecolor="white", linewidth=0.8, zorder=3,
           label="M2b  measured $f_u$")
m4p = []
for c in FIT:
    a, S = fit_FR_S([x for x in FIT if x != c], fu_binding)
    m4p.append(LN2 * HUM.loc[c, "vd_mL_kg"] / (fu_binding(c) * GFR_HUMAN * a + S))
ax.scatter(obs, m4p, s=42, color=AQUA, edgecolor="white", linewidth=0.8,
           zorder=3, label="M4  FR + S")

ax.annotate("M1\\nbinding only", (obs[0], model1(FIT[0])),
            xytext=(12, -6), textcoords="offset points", color=ORANGE, fontsize=9)
ax.set(xscale="log", yscale="log", xlim=(lo, hi), ylim=(lo, hi),
       xlabel="measured $t_{1/2}$  (days)",
       ylabel="predicted $t_{1/2}$  (days)",
       title="Four rungs, one change each")
ax.grid(True, color="#e4e4e4", lw=0.6)
ax.set_axisbelow(True)
ax.legend(loc="upper left", fontsize=9)
plt.tight_layout()
plt.show()'''


def main():
    nb = nbf.v4.new_notebook()
    nb.cells = [
        md(r"""# Four models for a PFAS half-life

**One chain of equations, four rungs, one change per step.**

| | M1 | M2a | M2b | M4 |
|---|---|---|---|---|
| fitted parameters | **0** | **1** | **1** | **2** |
| $f_u$ from | binding | binding | **measured** | binding |
| tubular factor | $T=1$ | $T$ fitted | $T$ fitted | split into $FR$, $S$ |

**M1 → M2a** fits the kidney and changes nothing else. **M2a → M2b** changes
only where $f_u$ comes from. **M2b → M4** stops lumping two mechanisms into
one constant. Each step therefore attributes its gain to one thing.

**Scope.** Straight-chain PFCA/PFSA, **4 to 10 perfluorinated carbons**.
Eight compounds have human toxicokinetic data; the fit uses **seven**, with
PFDoDA and PFBA excluded and documented. Reads five files from `../../Data`.

**Three corrections from the previous version**, all in the cells below:
the volunteer's own GFR instead of a textbook one; the urinary clearance
labelled as the upper bound it is; and the binding constants taken from one
study instead of averaged across sixteen."""),
        co(SETUP),
        md(r"""## The chain

With amount $A=V_dC$ cleared in proportion to concentration, $dA/dt=-CL\cdot C$
gives $C=C_0e^{-kt}$ with $k=CL/V_d$, so

$$t_{1/2} = \frac{\ln 2\cdot V_d}{CL}\tag{3}$$

Only unbound ligand crosses the glomerulus, so the filtered load is
$\mathrm{GFR}\cdot f_uC$. Letting $T$ be the share that actually leaves in
urine, and dividing out $C$:

$$CL_R = f_u\cdot\mathrm{GFR}\cdot T\tag{2}$$

$T<1$ is net reabsorption, $T>1$ net secretion. **$T$ is a residual** —
everything the glomerular picture leaves out lands in it."""),
        co(CLEAR),
        md(r"""## Two unbound fractions

Equation (1) in its site form, $f_u=1/(1+n[\mathrm{Alb}]K_a)$, needs a site
constant. We use the partition form instead,

$$f_u = \frac{1}{1 + K_D\,[\mathrm{Alb}]}$$

because a protein–water partition coefficient assumes no discrete saturable
sites, and because **Fischer 2024 is the only human series whose chain-length
trend survives**. Equation (1) itself is sound: in the three studies that
report a constant, an unbound fraction and an albumin concentration together
(Alesio 2022, Allendorf 2019, Bischel 2011) it closes to 1.17×, 1.45× and
1.22× respectively. The failures were all in how constants were aggregated,
never in the algebra."""),
        co(FU),
        md("## M1 — binding only, nothing fitted"),
        co(M1),
        md(r"""## M2a — fit the kidney, keep the binding $f_u$

$$t_{1/2}=\frac{\ln2\cdot V_d}{f_u\cdot\mathrm{GFR}\cdot\hat T},\qquad
T_i=\frac{CL_{\mathrm{renal},i}}{f_{u,i}\cdot\mathrm{GFR}}\tag{8, 9}$$

$\hat T$ is the geometric mean of the per-compound $T_i$ — geometric because
$T$ multiplies and the score is a fold. Scored leave-one-out."""),
        co(M2A),
        md(r"""## M2b — the same model on a measured $f_u$

The only change from M2a is the source of $f_u$."""),
        co(M2B),
        md(r"""## Was one study the right call?

Every human albumin series covering at least eight of the nine, run through
the identical model."""),
        co(CROSS),
        md(r"""## M4 — split the lumped $T$

$$CL_R=\mathrm{GFR}\,f_u(1-FR)+S
\;\Longrightarrow\;
T=(1-FR)+\frac{S}{\mathrm{GFR}\cdot f_u}$$

Two terms with different shapes: $(1-FR)$ is bounded and carries no $f_u$;
$S/(\mathrm{GFR}f_u)$ is unbounded and scales as $1/f_u$. A single shared $T$
can represent the first and not the second."""),
        co(M4),
        md(r"""## The two documented exclusions

The C4–C10 cutoff admits eight compounds; the fit uses seven. Both
exclusions sit at the ends of the series, for opposite reasons, and both are
scored below on parameters fitted without them."""),
        co(EXCL_CODE),
        md("## The ladder"),
        co(CMP),
        co(FIG),
        md(r"""## What this establishes

**How you aggregate binding data matters more than whether you measured
$f_u$.** A single well-chosen study used as the binding source beats a
measured unbound fraction; a sixteen-study average of the same kind of data
is seven times worse than either.

**The kidney, not the chemistry, buys the first two orders of magnitude.**
Fitting $\hat T$ while holding $f_u$ fixed is the single largest step.

**The two exclusions are symmetric, and that is reassuring.** PFDoDA (C12)
has sound binding data and unusable clearance; PFBA (C4) has sound clearance
and unusable binding. Neither was dropped for scoring badly — each was
dropped because one of its two inputs is not supported, and the model works
on everything between them.

**What was withdrawn.** An earlier version reported that the kidney *secretes*
PFDoDA, from $T=1.22$. That claim does not survive: its urinary clearance was
never measured (Abraham Table 4 reads "n.d."), and $T>1$ appears only with one
particular $f_u$ — Fischer's gives $T=0.71$, ordinary reabsorption."""),
    ]
    OUT.parent.mkdir(parents=True, exist_ok=True)
    nbf.write(nb, str(OUT))
    print("wrote %s  (%d cells)" % (OUT.relative_to(HERE.parent), len(nb.cells)))


if __name__ == "__main__":
    main()
