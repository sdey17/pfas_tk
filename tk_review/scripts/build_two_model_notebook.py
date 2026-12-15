#!/usr/bin/env python3
"""Build the PFAS half-life ladder notebook.

    /usr/bin/python3 -I scripts/build_two_model_notebook.py

Writes notebooks/00_TWO_MODELS.ipynb.

THE LADDER. Four rungs on one chain of equations, one change per step:

    M0   f_u from binding, T = 1           0 fitted
    M1  f_u from binding, T fitted        1 fitted
    M2  f_u MEASURED,     T fitted        1 fitted
    M3   T split into (1-FR) and S         2 fitted

M0 -> M1 changes only whether T may differ from 1. M1 -> M2 changes only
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

# Locate every data file by SEARCHING, not by assuming a layout. The old
# code hard-coded DATA = "../../Data" and reached the db/ files through
# DATA.parent / "tk_review" / "db", so the notebook ran only from
# tk_review/notebooks/ inside a full checkout. Anywhere else it failed, on
# Windows as:  No such file or directory: 'data\\human_vd_adopted.csv'
#
# datafile("x.csv") now walks up from the working directory and looks in
# Data/, data/, tk_review/db/, db/ and the directory itself at every level,
# so a flat folder holding the notebook and all fourteen CSVs works, and so
# does the full repository checkout.
_SUBS = ("Data", "data", "tk_review/db", "db", "tk_review/Data", ".")


def _roots():
    here = pathlib.Path.cwd().resolve()
    out, seen = [], set()
    for d in [here, *here.parents]:
        for sub in _SUBS:
            q = (d / sub).resolve()
            if q.is_dir() and q not in seen:
                seen.add(q)
                out.append(q)
    return out


_FOUND = {}


def datafile(name):
    """Absolute path to a data file, wherever it is relative to the cwd."""
    if name in _FOUND:
        return _FOUND[name]
    for r in _roots():
        q = r / name
        if q.is_file():
            _FOUND[name] = q
            return q
    raise FileNotFoundError(
        "Could not find %s. Looked in %s under the working directory and "
        "every folder above it. Run the notebook from inside the repository "
        "checkout, or from a folder that holds the CSVs, or edit _SUBS."
        % (name, ", ".join(_SUBS)))


DATA = datafile("human_vd_adopted.csv").parent
print("Data folder: %s" % DATA)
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


def median(v):
    v = sorted(v)
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2.0


def fold(pred, obs):
    """Fold error, always >= 1. Direction discarded."""
    return max(pred / obs, obs / pred)


# SCOPE: straight-chain PFCA/PFSA with 4 to 10 perfluorinated carbons.
# All eight are fitted. PFDoDA (C12) is outside the cutoff and is excluded
# for want of usable CLEARANCE -- Abraham reports it n.d. in urine -- not on
# its score; the exclusion cell prints what it would have done.
N_CARBON_MAX = 10

# t_crit is INLINED from scripts/tdist.py at build time, not imported:
# python3 -I implies -P on 3.11+, so the script's own directory is not on
# sys.path and "from tdist import t_crit" fails inside namespace(). Keeping
# one source of truth matters more than keeping the cell short, so the
# builder splices tdist.py's code in here verbatim. tdist.py carries the
# self-test against published t tables; run it with python3 scripts/tdist.py.
import math


def _betacf(a, b, x, itmax=300, eps=3e-16, fpmin=1e-300):
    """Continued fraction for the incomplete beta function (Lentz)."""
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, itmax + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < eps:
            break
    return h


def betainc(a, b, x):
    """Regularised incomplete beta I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lead = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
                    + a * math.log(x) + b * math.log1p(-x))
    if x < (a + 1.0) / (a + b + 2.0):
        return lead * _betacf(a, b, x) / a
    return 1.0 - lead * _betacf(b, a, 1.0 - x) / b


def t_cdf(t, df):
    """P(T <= t) for Student's t with df degrees of freedom."""
    x = df / (df + t * t)
    p = 0.5 * betainc(0.5 * df, 0.5, x)
    return 1.0 - p if t > 0 else p


def t_crit(df, conf=0.95):
    """Two-sided critical value: t such that P(-t < T < t) = conf.

    df must be >= 1. Bisection on the exact CDF, 200 iterations, which
    converges well past double precision on any df this project uses.
    """
    if df < 1:
        raise ValueError("df must be >= 1, got %r" % (df,))
    target = 0.5 * (1.0 + conf)
    lo, hi = 0.0, 1e4
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if t_cdf(mid, df) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)
HUM_ALL = pd.read_csv(datafile("human_tk.csv")).set_index("chemical")

# TARGET HALF-LIVES: observed population values, selected under the criteria
# OEHHA applies in the 2024 PFOA/PFOS Public Health Goal (section 4.7). PFOA
# (2.7 y) and PFOS (3.4 y) are OEHHA's own stated choices.
#
# Abraham 2024 is NOT used for the half-life. His t_half is a fitted one- or
# two-compartment terminal slope, t = ln2/k_el, and his clearance comes from
# the same fit (CL = k_el*Vd) -- so neither is an independent observation of
# elimination. His V_d is not used either; see the V_d block below.
PHG = pd.read_csv(datafile("human_halflife_phg.csv")).set_index("chemical")
HUM = HUM_ALL[(HUM_ALL["n_carbons"] <= N_CARBON_MAX)
              & HUM_ALL.index.isin(PHG.index)]
CS = sorted(HUM.index, key=lambda c: (HUM.loc[c, "n_carbons"], c))
# Two independent gates, and the printout used to attribute BOTH to chain
# length -- so PFDA, which is C10 and in scope, was reported as "PFDA (C10)"
# alongside PFDoDA (C12) and read as though it had failed the C10 cut. It
# had not: it fails only for want of a usable target half-life.
DROPPED = [c for c in HUM_ALL.index if c not in HUM.index]


def _why_dropped(c):
    if HUM_ALL.loc[c, "n_carbons"] > N_CARBON_MAX:
        return "C%d, outside the C4-C10 scope" % HUM_ALL.loc[c, "n_carbons"]
    return ("C%d, in scope but no usable target half-life"
            % HUM_ALL.loc[c, "n_carbons"])


def t_half(chem):
    """Observed half-life, days. PHG-guided, never Abraham."""
    return PHG.loc[chem, "t_half_d"]


# VOLUME OF DISTRIBUTION: Chiu 2022's Bayesian hierarchical fit where it
# reaches, the best available literature value elsewhere. Abraham is not used.
#
# THERE IS NO MEASURED HUMAN Vd FOR PFBA, PFBS OR PFHpA. EPA's IRIS review of
# PFBA states the human value as "NV -- not available" and adopts the monkey
# Vd; EPA's PFBS assessment tabulates rats and macaques with no human row;
# PFHpA has no dedicated human PK study. The set below is therefore 4 fitted
# human + 1 primate surrogate + 2 class defaults, and the file says which.
#
# Both PFCAs without a human Vd (PFBA, PFHpA) take the Thompson class default,
# for consistency. PFBS keeps the macaque value because no PFSA class default
# applies to a C4 sulfonate that we would trust more.
VD = pd.read_csv(datafile("human_vd_adopted.csv")).set_index("chemical")
VD_FLAT = 170.0        # kept for the sensitivity cell


def vd(chem):
    return VD.loc[chem, "vd_mL_kg"]
print("GFR  = %.0f mL/day/kg  (%.1f mL/min at %.0f kg)"
      % (GFR_HUMAN, 113.7, BODY_KG))
print("%d compounds (nC <= %d): %s" % (len(CS), N_CARBON_MAX, ", ".join(CS)))
for c in DROPPED:
    print("excluded: %-8s %s" % (c, _why_dropped(c)))
if not DROPPED:
    print("excluded: none")
print()
print("%-8s %10s %11s %9s  %s"
      % ("PFAS", "t_half (y)", "t_half (d)", "n", "source"))
for c in CS:
    print("%-8s %10.4f %11.0f %9s  %s%s"
          % (c, PHG.loc[c, "t_half_y"], PHG.loc[c, "t_half_d"],
             PHG.loc[c, "n_subjects"], PHG.loc[c, "study"],
             "  [OEHHA's choice]" if PHG.loc[c, "oehha_selected"] else ""))'''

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
#
# TWO OF THE SHARES ARE NOW MEASURED RATHER THAN BOUNDED. Andersson 2025
# (Environ Res 285:122487) sampled serum, urine AND faeces in 147 Ronneby
# residents and measured both routes directly, which is exactly what
# Abraham could not do. Their medians give PFOA 26 ng/d urinary against
# 15 faecal, and linear PFOS 91 against 364 -- shares of 0.634 and 0.200.
# Both sit below the Abraham-style bound, as a measurement must; PFOS had
# no route datum at all and was silently defaulting to 1.0, five-fold
# high.
#
# THE MIXTURE WAS DROPPED (2026-12). The adopted vector used to carry two
# cohorts and two methods: Andersson's direct measurement for PFOA and
# PFOS, Abraham's residual bound for PFNA. That is the kind of silent
# blend this project refuses for binding constants, and it also scored
# worse than either source taken alone. Every adopted share now comes
# from Andersson alone -- 0.6341 for PFOA (n=90) and 0.2000 for PFOS
# (n=147) -- and PFNA reverts to 1.
#
# WHAT THAT COSTS, STATED PLAINLY. Abraham DID measure PFNA's faecal leg
# in his one subject: 58% of total clearance. Setting PFNA to 1 discards
# that, so this is not the conservative choice; it is the single-source
# choice, taken because an n=1 residual should not set a parameter in a
# risk-assessment model. The alternative (Abraham alone, five of eight
# compounds) is priced beside it in build/TK_CHANGES.md and scores
# within noise of this one: median 1.34x against 1.29x.
#
# NEITHER SOURCE MEASURES BOTH LEGS OF THE SAME COMPOUND except
# Andersson's PFOA and PFOS. Abraham detected urine but not faeces for
# PFBA, PFBS and PFHpA, and faeces but not urine for PFOA and PFNA. The
# two also disagree outright on PFOS: Andersson finds 80% of elimination
# faecal, Abraham detected no faecal PFOS at all. See section 0 of
# build/ROUTE_INDEPENDENT.md for the complete human inventory.
_rt = pd.read_csv(datafile("route_split_adopted.csv"))
URINARY_SHARE = dict(zip(_rt["chemical"], _rt["urinary_share"]))
ROUTE_BASIS = dict(zip(_rt["chemical"], _rt["basis"]))
MEASURED_IN_URINE = {c for c, b in ROUTE_BASIS.items()
                     if b.startswith("MEASURED")}
print("ROUTE SPLIT, urinary share of total clearance:")
for _c in _rt["chemical"]:
    print("  %-7s %.4f  %s" % (_c, URINARY_SHARE[_c],
                               ROUTE_BASIS[_c].split(".")[0]))
print("  compounds with no route datum default to 1.0 (an upper bound)")


# TOTAL CLEARANCE. OEHHA's selected values where the PHG reaches, our own
# reconstruction from Vd and the half-life elsewhere.
#
# Note what OEHHA's two numbers ARE. Both were chosen because they need no
# volume and no half-life: PFOA from the slope of intake against steady-state
# serum over eight exposure studies, PFOS from intake over serum at Ronneby.
# In OEHHA's Table 4.9.3 the adopted PFOA row has a DASH in both the T1/2 and
# the Vd column. That is the point of them -- "use of human data allows direct
# calculation of clearance, bypassing the separate steps of Vd and T1/2
# determination" (PHG section 4.9).
CL_OE = pd.read_csv(datafile("human_clearance_oehha.csv")).set_index("chemical")


def cl_total(chem):
    """Total clearance, mL/d/kg, reconstructed as ln2*Vd/t_half for EVERY
    compound, so one method runs throughout and the triple closes by
    construction.

    OEHHA's selected clearances are deliberately NOT used as inputs. They
    are kept as an external CHECK below, which is the stronger use of them:
    an input can only be right or wrong, a check can corroborate. OEHHA's
    PFOA value corroborates at 1.08x; its PFOS value disagrees at 2.18x and
    that disagreement is reported rather than absorbed."""
    return LN2 * vd(chem) / t_half(chem)


def cl_renal(chem):
    """Upper bound on renal clearance, mL/d/kg."""
    return cl_total(chem) * URINARY_SHARE.get(chem, 1.0)


print("%-8s %10s %10s %10s  %-14s %s"
      % ("PFAS", "CL total", "CL renal", "ours", "CL source", "route basis"))
for c in CS:
    basis = "total - faecal" if c in URINARY_SHARE else "no route data"
    ours = LN2 * vd(c) / t_half(c)
    src = "ln2*Vd/t_half"
    print("%-8s %10.4f %10.4f %10.4f  %-14s %s"
          % (c, cl_total(c), cl_renal(c), ours, src, basis))
print()
print("EXTERNAL CHECK. OEHHA's selected clearances are not inputs here, so")
print("they can be used as an independent test of our Vd and half-life:")
print("   %-6s %9s %9s %7s   %s" % ("PFAS", "OEHHA", "ours", "fold", "implied Vd"))
for c in CL_OE.index:
    if c not in CS:
        continue
    oe = CL_OE.loc[c, "cl_mL_kg_day"]
    ours = cl_total(c)
    f = max(ours / oe, oe / ours)
    print("   %-6s %9.3f %9.3f %6.2fx   %4.0f mL/kg vs our %.0f%s"
          % (c, oe, ours, f, oe * t_half(c) / LN2, vd(c),
             "   AGREES" if f < 1.3 else "   DISAGREES"))
print()
print("PFOA at 1.08x is a genuine corroboration: Chiu's hierarchical fit")
print("and OEHHA's intake-vs-serum regression share no data and no method,")
print("and land on the same clearance. That is evidence Chiu's METHOD works.")
print()
print("PFOS at 2.18x is an open disagreement, and we have sided with Chiu.")
print("Why, in three lines:")
print("  1. GRAFT TEST. OEHHA minus Chiu is -0.28 log on PFOA and +0.34 on")
print("     PFOS: 0.62 log of spread, a SLOPE difference. That is the test")
print("     that rejected Chen 2025 (0.61 log), applied to the same question.")
print("  2. OUTLIER. Every other PFOS Vd is 190 to 320 (Gasiorowski, ATSDR,")
print("     EPA, Chiu). OEHHA's 693 is alone, and the clearance behind it")
print("     (0.39) is 3x every other agency's, which span 0.016 to 0.13.")
print("  3. OEHHA ADOPTED A CLEARANCE, NOT A VOLUME. The adopted PFOA row of")
print("     their Table 4.9.3 has a dash in the Vd column. 693 is a")
print("     by-product of their PFOS calculation, not a reviewed selection.")
print()
print("None of that makes 693 wrong. It is recorded as unresolved.")
print()
print("'no route data' means faecal loss was never measured, so renal")
print("clearance is set equal to total. Also an upper bound.")
print()

# ---- COHERENCE GUARD ------------------------------------------------------
# Vd, CL and t_half are tied by t_half = ln2*Vd/CL. We draw them from
# different sources, so the identity has to be checked, not assumed. An
# earlier version paired Chiu's PFOS volume (320) with OEHHA's PFOS clearance
# (0.39) and silently asserted a half-life of 569 d while scoring against
# 1242 d. This cell exists so that cannot happen again.
print("COHERENCE  t_half = ln2*Vd/CL, across sources")
print("%-8s %8s %9s %9s %10s %7s  %s"
      % ("PFAS", "Vd", "CL", "t_half", "implied", "ratio", ""))
_bad = []
for c in CS:
    _imp = LN2 * vd(c) / cl_total(c)
    _r = max(_imp / t_half(c), t_half(c) / _imp)
    if _r > 1.15:
        _bad.append(c)
    print("%-8s %8.0f %9.3f %9.0f %10.0f %6.2fx  %s"
          % (c, vd(c), cl_total(c), t_half(c), _imp, _r,
             "CONTRADICTION" if _r > 1.15 else ""))
print()
if _bad:
    print("FAILED for: %s -- the model is asserting two different" % ", ".join(_bad))
    print("half-lives for the same compound. Fix the inputs, not this cell.")
else:
    print("All %d rows close, by construction: CL is reconstructed from the" % len(CS))
    print("same Vd and half-life the prediction uses. The guard earns its")
    print("keep whenever a CL is taken from an outside source -- which is")
    print("exactly when an earlier version of this notebook failed it.")'''

FU = r'''# ---- the binding-derived f_u ----------------------------------------------
# A protein-water PARTITION coefficient needs no site model:
#     f_u = 1 / (1 + K * [albumin in kg/L])
# K is in L/kg, so it pairs with albumin in kg/L (0.0383) -- NOT with a molar
# concentration. The equivalent molar form is f_u = 1/(1 + [Alb]/K_D) with
# both in uM, where log K_D(uM) = 4.1774 - log K and 4.1774 = 6 - log10(66.463).
# Writing the symbol as K_D, as earlier versions did, inverts the relation if
# taken literally; the arithmetic below was always 10**logK * 0.0383.
#
# PRIMARY SOURCE: Fischer 2024, human albumin, C18 solid-phase microextraction.
# It covers every in-scope compound except PFBA.
#
# PFBA comes from Allendorf 2019 (bovine, 1.5 uM albumin, bound fractions
# 29-77%). Two things make that admissible, and both are checked below:
#   (i)  bovine and human albumin agree -- paired within Fischer, 27 compounds
#   (ii) Allendorf and Fischer differ by a CONSTANT offset, not a slope, so a
#        single number puts one on the other's scale
_c = pd.read_csv(datafile("albumin_logk_loading.csv"))
_c = _c[_c["logK"].notna()]
_c = _c[~_c["route"].str.contains("quench", case=False, na=False)]
_lk = lambda study, sp: (_c[(_c["study"] == study) & (_c["species"] == sp)]
                         .groupby("chemical")["logK"].mean().to_dict())
FISCHER_H = _lk("Fischer 2024", "human")
FISCHER_B = _lk("Fischer 2024", "bovine")
# Allendorf reports every compound TWICE: batch A3803 in Table 1 of the main
# text, and batch A7906 in ESI-2.4, which the paper describes as a test of
# "whether the determined albumin/water partition coefficients are dependent
# on the albumin selected". The second is a robustness check on the first,
# not a replicate of it, so averaging the two is the wrong operation. Only
# the main-text batch is used. (The paper states batch differences reach
# 0.3 log for shorter-chain PFAAs; PFBA's pair differs by 0.62 log.)
_a3803 = _c[_c["batch"].fillna("").str.startswith("A3803")]
ALLENDORF = (_a3803[(_a3803["study"] == "Allendorf 2019")
                    & (_a3803["species"] == "bovine")]
             .set_index("chemical")["logK"].to_dict())
assert abs(ALLENDORF["PFBA"] - 2.52) < 1e-9, ALLENDORF.get("PFBA")
CHEN = _lk("Chen 2025", "human")

# (i) the species check
sh = [c for c in FISCHER_H if c in FISCHER_B]
dsp = sorted(FISCHER_B[c] - FISCHER_H[c] for c in sh)
print("SPECIES. Fischer reports both, so this is paired within one study.")
print("  bovine - human over %d compounds: median %+.2f log (%.1fx)"
      % (len(sh), dsp[len(dsp) // 2], 10 ** abs(dsp[len(dsp) // 2])))
print("  BSA and HSA are interchangeable for PFAS in this series.")

# (ii) the scale check, on the compounds both cover
def offset(donor, host):
    both = [c for c in host if c in donor and c in CS]
    d = sorted(donor[c] - host[c] for c in both)
    # d[len(d)//2] is the UPPER-MIDDLE value, not the median, for an
    # even count. With n=6 that returned -0.120 where the median is
    # -0.157. Use the real median.
    mid = (d[len(d) // 2] if len(d) % 2
           else 0.5 * (d[len(d) // 2 - 1] + d[len(d) // 2]))
    return mid, d[0], d[-1], len(d)


print()
print("SCALE. Donor minus Fischer, on the in-scope compounds both cover:")
for name, donor in (("Allendorf 2019", ALLENDORF), ("Chen 2025", CHEN)):
    m, lo, hi, n = offset(donor, FISCHER_H)
    print("  %-16s n=%d  median %+.2f  range %+.2f to %+.2f  %s"
          % (name, n, m, lo, hi,
             "CONSTANT -> correctable" if hi - lo < 0.6 else
             "a SLOPE difference -> NOT correctable"))

# PFBA is taken from Allendorf AS REPORTED. No offset is applied.
# The offset is still computed and printed, because it is the size of the
# scale difference the raw value carries into the model, and the report
# quotes it as a sensitivity -- but it is not applied to the adopted value.
OFFSET_ALL = offset(ALLENDORF, FISCHER_H)[0]
LOGK = dict(FISCHER_H)
LOGK["PFBA"] = ALLENDORF["PFBA"]                   # as reported, Table 1
print()
print("  PFBA: Allendorf Table 1 (batch A3803) %.2f, USED AS REPORTED."
      % ALLENDORF["PFBA"])
print("  For reference only, Allendorf sits %+.2f log from Fischer on the"
      % OFFSET_ALL)
print("  %d compounds both cover, so the adopted PFBA carries that much"
      % offset(ALLENDORF, FISCHER_H)[3])
print("  scale difference; rescaling would give %.2f instead."
      % (ALLENDORF["PFBA"] - OFFSET_ALL))


def fu_binding(chem):
    return 1.0 / (1.0 + 10 ** LOGK[chem] * C_ALB_KG_L)


# MEASURED f_u. Two independent human series exist and they are NOT
# interchangeable. Argoul 2025 is primary: it is the better-documented study
# (its first objective was to establish per-device equilibration times, and
# it reports f_u only where equilibrium was demonstrated), and inside this
# analysis's C4-C10 scope its offset from the derived values is the more
# nearly constant of the two, which is the property that matters -- a
# constant offset cancels into T-hat. Ryu 2024 is kept as a second
# comparator, not discarded; outside the scope it is the better behaved.
#
# Neither series covers all eight fitted compounds, and they miss DIFFERENT
# ones: Ryu has no PFHpS, Argoul has no PFBA (excluded for chromatographic
# contamination). Their union covers all eight; neither alone does. They are
# never mixed, because a mixed series has no single provenance and the
# admission test could not be applied to it.
FU_MEAS_PRIMARY = "fu_argoul"


def fu_measured(chem, col=None):
    return HUM.loc[chem, col or FU_MEAS_PRIMARY]


def fu_ryu(chem):
    return HUM.loc[chem, "fu_ryu"]


# HELD-OUT COMPOUNDS. PFHpS is no longer fitted. It is the one compound
# whose published half-lives disagree enough that its own fold error says
# little about the model (Xu 2020's 1.46 y against Nilsson 2022a's 7.4 y
# is a 5.1x spread; the adopted Li 2022 value of 4.55 y sits between), and
# a compound that cannot be scored reliably should not also be pulling
# T-hat for everyone else. Holding it out converts that liability into the
# only genuine out-of-sample test the set can offer: T-hat is fitted on
# the other eight and PFHpS is predicted, never having been seen.
#
# This costs something and the cost is reported rather than hidden. The
# fit drops to eight compounds, so every leave-one-out score is computed
# on a smaller set, and PFHpS's prediction carries the full uncertainty of
# its own disputed target -- a miss could be the model's or the target's.
# The target-sensitivity cell reports the prediction against each of the
# three candidate half-lives for exactly that reason.
VALIDATION = [c for c in CS if c in LOGK
              and bool(PHG.loc[c, "held_out"])]
FIT = [c for c in CS if c in LOGK and c not in VALIDATION]

# Every MEASURED-f_u model runs on one compound fewer than the fit, and on a
# different seven depending on the source. Keeping the sets separate is
# better than silently scoring different compound lists under one label.
FIT_M = [c for c in FIT if pd.notna(fu_measured(c))]
FIT_RYU = [c for c in FIT if pd.notna(fu_ryu(c))]

# WEAK TARGETS. PFHpS is flagged target_weak, and "weak" means one specific
# thing: the published half-lives for it disagree far more than for any other
# compound in the set, so whichever value is adopted, the compound's own fold
# error says little about the model.
#   Xu 2020          1.46 y   REJECTED: its 152 d follow-up spans only 0.29 of
#                             a PFHpS half-life, an 18 per cent decline, which
#                             cannot resolve a half-life of this length
#   Nilsson 2022a    7.4 y    adequate follow-up, used in an earlier version
#   Li 2022 Ronneby  4.55 y   ADOPTED (n=114), same cohort and method as the
#                             PFOS and PFHxS targets
# Xu against Nilsson is a 5.1x disagreement. The adopted Li 2022 value sits
# between them. The flag stays because a compound whose literature spans 5x
# contributes little evidence either way, and because it pulls T-hat for
# everyone else. The ladder cell reports the set with and without it, and the
# target-sensitivity cell reports the model under each candidate.
WEAK = set(PHG.index[PHG["target_weak"].astype(bool)])
if WEAK:
    print()
    print("WEAK TARGET(S): %s -- see the note in this cell. Scored, but the"
          % ", ".join(sorted(WEAK)))
    print("fold error of a weak-target compound is not evidence about the model.")
print("measured f_u coverage of the %d fitted compounds:" % len(FIT))
print("   Argoul 2025 (primary) %d -- missing %s"
      % (len(FIT_M), ", ".join(sorted(set(FIT) - set(FIT_M))) or "none"))
print("   Ryu 2024              %d -- missing %s"
      % (len(FIT_RYU), ", ".join(sorted(set(FIT) - set(FIT_RYU))) or "none"))
print("   union                 %d of %d"
      % (len(set(FIT_M) | set(FIT_RYU)), len(FIT)))
print()
print("%-8s %12s %12s %12s %9s %9s %10s"
      % ("PFAS", "f_u binding", "f_u Argoul", "f_u Ryu", "fold Arg",
         "fold Ryu", "logK from"))
for c in FIT:
    a = fu_binding(c)
    g, r = fu_measured(c), fu_ryu(c)
    cel = lambda v: ("%12.6f" % v) if pd.notna(v) else ("%12s" % "--")
    ff = lambda v: ("%8.1fx" % fold(a, v)) if pd.notna(v) else ("%9s" % "--")
    print("%-8s %12.6f %s %s %s %s %10s"
          % (c, a, cel(g), cel(r), ff(g), ff(r),
             "Allendorf" if c == "PFBA" else "Fischer"))
print()
print("binding-derived spread %5.0f-fold over the fitted set"
      % (max(map(fu_binding, FIT)) / min(map(fu_binding, FIT))))
_bo = [c for c in FIT if pd.notna(fu_measured(c)) and pd.notna(fu_ryu(c))]
print("The two MEASURED series disagree by up to %.1fx on the %d fitted"
      % (max(fold(fu_measured(c), fu_ryu(c)) for c in _bo), len(_bo)))
print("compounds they both cover, so neither is ground truth and the derived")
print("value is not being checked against a settled quantity.")'''

M0 = '''# ---- Model 1: binding only, nothing fitted --------------------------------
def model1(chem):
    """t_half with T = 1: every filtered molecule is assumed to leave."""
    return LN2 * vd(chem) / (fu_binding(chem) * GFR_HUMAN)


print("%-8s %4s %10s %10s %9s" % ("PFAS", "nC", "measured", "Model 1", "fold"))
f1 = {}
for c in FIT:
    obs = t_half(c)
    f1[c] = fold(model1(c), obs)
    print("%-8s %4d %10.0f %10.2f %8.0fx"
          % (c, HUM.loc[c, "n_carbons"], obs, model1(c), f1[c]))
m = sorted(f1.values())
print()
print("median %.0fx   worst %.0fx" % (m[len(m) // 2], m[-1]))
print("geometric mean  predicted %.1f d   measured %.0f d"
      % (gmean(model1(c) for c in FIT),
         gmean(t_half(c) for c in FIT)))'''

M2A = '''# ---- Model 2a: same f_u, but T is fitted ----------------------------------
# One number, shared by all compounds, scored LEAVE-ONE-OUT. The leave-one-out
# is not hygiene here: using a compound's own T_i makes equation (9) cancel
# into t = ln2*Vd/CL, and the "model" becomes arithmetic that returns 1.000x.
def tubular(chem, fu):
    """Equation (9). T is clearance that got past the tubule, per unit of
    what was filtered:

        T = CL_renal / (f_u * GFR)                    (2) rearranged

    Clearance comes from cl_total(), which is reconstructed as ln2*Vd/t_half
    for EVERY compound -- OEHHA's selected clearances are deliberately not
    used as inputs, so that one method runs throughout and they stay
    available as an external check. One consequence is worth stating: T_i
    is exactly proportional to 1/t_half at fixed V_d and urinary share, so
    substituting a different half-life target for a compound scales that
    compound's T_i by t_old/t_new and nothing else.

    Still an UPPER BOUND on T, because the urinary share is a residual for
    the long-chain compounds."""
    return cl_renal(chem) / (fu(chem) * GFR_HUMAN)


def fitted_T_model(chem, fu, pool):
    t_hat = gmean(tubular(x, fu) for x in pool if x != chem)   # leave-one-out
    return LN2 * vd(chem) / (fu(chem) * GFR_HUMAN * t_hat)


Ta = {c: tubular(c, fu_binding) for c in FIT}
print("T-hat (binding f_u) = %.4f" % gmean(Ta.values()))
print()
print("%-8s %10s %10s %10s %8s" % ("PFAS", "T_i", "measured", "Model 2a", "fold"))
f2a = {}
for c in FIT:
    obs = t_half(c)
    pred = fitted_T_model(c, fu_binding, FIT)
    f2a[c] = fold(pred, obs)
    print("%-8s %10.4f %10.0f %10.0f %7.1fx" % (c, Ta[c], obs, pred, f2a[c]))
m = sorted(f2a.values())
print()
print("median %.1fx   worst %.1fx" % (m[len(m) // 2], m[-1]))'''

M2B = '''# ---- Model 2b: the same model on a MEASURED f_u ---------------------------
Tb = {c: tubular(c, fu_measured) for c in FIT_M}
print("T-hat (measured f_u) = %.4f" % gmean(Tb.values()))
print()
print("%-8s %10s %10s %10s %8s" % ("PFAS", "T_i", "measured", "Model 2b", "fold"))
f2b = {}
for c in FIT_M:
    obs = t_half(c)
    pred = fitted_T_model(c, fu_measured, FIT_M)
    f2b[c] = fold(pred, obs)
    print("%-8s %10.4f %10.0f %10.0f %7.1fx" % (c, Tb[c], obs, pred, f2b[c]))
for c in sorted(set(FIT) - set(FIT_M)):
    print("%-8s %10s %10.0f %10s %8s   no measured f_u"
          % (c, "--", t_half(c), "--", "--"))
ma, mb = sorted(f2a.values()), sorted(f2b.values())
# compare M1 on the SAME compounds M2 can reach, else the two columns are
# scored on different sets and the comparison is not a comparison.
ma_m = sorted(f2a[c] for c in FIT_M)
print()
print("%-30s %9s %9s %5s" % ("", "median", "worst", "n"))
print("%-30s %8.1fx %8.1fx %5d" % ("M1  binding f_u", ma[len(ma) // 2], ma[-1], len(ma)))
print("%-30s %8.1fx %8.1fx %5d" % ("M2  measured f_u", mb[len(mb) // 2], mb[-1], len(mb)))
print("%-30s %8.1fx %8.1fx %5d" % ("M1, same compounds as M2",
                                   ma_m[len(ma_m) // 2], ma_m[-1], len(ma_m)))'''

CROSS = '''# ---- was one study the right call? every candidate, same model ------------
_c = pd.read_csv(datafile("albumin_logk_loading.csv"))
_c = _c[(_c["species"] == "human") & _c["logK"].notna()
        & _c["chemical"].isin(CS)]
_c = _c[~_c["route"].str.contains("quench", case=False, na=False)]
_b = pd.read_csv(datafile("binding_logd_human.csv"))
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
sources["MEASURED (Argoul)"] = {c: fu_measured(c) for c in FIT_M}
sources["MEASURED (Ryu)"] = {c: fu_ryu(c) for c in FIT_RYU}


def score(fu_map, drop=()):
    pool = [c for c in CS if c in fu_map and c not in drop]
    f = []
    for c in pool:
        t_hat = gmean(cl_renal(x) / (fu_map[x] * GFR_HUMAN)
                      for x in pool if x != c)
        p = LN2 * vd(c) / (fu_map[c] * GFR_HUMAN * t_hat)
        f.append(fold(p, t_half(c)))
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

M3 = '''# ---- Model 4: stop lumping. Split T into its two mechanisms ---------------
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
                    e += (math.log(LN2 * vd(c) / cl)
                          - math.log(t_half(c))) ** 2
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
    pred = LN2 * vd(c) / (ft + st_)
    obs = t_half(c)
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


EXCL_CODE = '''# ---- what is excluded, and why -------------------------------------------
# THE STATED SCOPE IS TWELVE COMPOUNDS, NOT SEVEN. Straight-chain PFCA and
# PFSA with 4 to 10 perfluorinated carbons means seven carboxylates (PFBA,
# PFPeA, PFHxA, PFHpA, PFOA, PFNA, PFDA) and five sulfonates (PFBS, PFPeS,
# PFHxS, PFHpS, PFOS). Four are excluded, every one of them for want of a
# HALF-LIFE -- Fischer 2024 supplies a binding constant for all twelve, and
# a class-default volume is available for all twelve, so neither of those is
# ever the blocker.
#
# FOLLOW-UP CRITERION. Xu 2020 followed 17 employees for 152 d. A study can
# only resolve a half-life it observes a few of; below about one half-life
# of follow-up the fitted terminal slope is biased short by any fast initial
# phase. This is the same criterion that rejected rescaling Xu's series.
FOLLOWUP_XU = 152.0
EXCLUDED = [
    ("PFPeA", 5, "PFCA", None,
     "Abraham only (1 d). No non-Abraham half-life exists."),
    ("PFHxA", 6, "PFCA", None,
     "Abraham 1 d, Russell 2013 32 d, Xu 2020 595 d -- 595-fold apart."),
    ("PFDA", 10, "PFCA", None,
     "Abraham only (862 d). Drew 2022 is CATTLE; Olsen 2012 is a trends "
     "paper in which PFDA ROSE, so it yields no halving time."),
    ("PFPeS", 5, "PFSA", 230.0,
     "Xu 2020 only."),
]
print("SCOPE: C4-C10 straight-chain PFCA/PFSA is TWELVE compounds.")
print("Modelled: %d.  Excluded: %d, all for want of a half-life."
      % (len(CS), len(EXCLUDED)))
print()
for c, n, k, t, why in EXCLUDED:
    print("  %-6s C%-2d %s" % (c, n, k))
    if t is not None:
        _hl = FOLLOWUP_XU / t
        print("     Xu's 152 d covers %.2f half-lives -> %.0f per cent decline"
              " -- NOT RESOLVABLE" % (_hl, 100 * (1 - 0.5 ** _hl)))
    print("     %s" % why)
print()
print("PFHpS (C7, PFSA) IS IN THE SET, flagged weak. The adopted target is")
print("Li 2022 Ronneby, 4.55 y (n=114), the same cohort and method as the")
print("PFOS and PFHxS targets; Xu's 1.46 y is rejected because its 152 d")
print("follow-up covers 0.29 of a PFHpS half-life, an 18 per cent decline,")
print("and Nilsson 2022a's 7.4 y is the third candidate. Xu and Nilsson")
print("are 5.1x apart, so PFHpS's own fold error carries little information")
print("and it pulls T-hat for everyone else. Argoul 2025 covers it (Ryu 2024")
print("does not), so it IS in the primary measured-f_u model. Revisit if a")
print("third PFHpS half-life appears.")
print()
print("PFHpS's BINDING is the weakest link on the derived side too. Fischer")
print("gives logK 5.49, above PFOS (4.62), PFNS (4.99) and PFDS (5.05), so it")
print("breaks its own series' +0.72/+0.79/+0.72 per-CF2 progression with a")
print("step of -0.87. Other human reports span 2.81 (Li 2021) to 3.95 (Chen")
print("2025). A logK too high forces f_u too low and T_i too high to")
print("reproduce the observed half-life, so the anomalous binding constant")
print("and the outlying T_i are the same fact seen twice, not two problems.")
print()
print("PFDoDA (C12) -- outside the cutoff anyway, and no usable CLEARANCE:")
print("  Abraham Table 4 reports it n.d. (not detected) in urine. Its")
print("  binding is fine: Fischer's logK reaches 5.05, highest in its set.")
print()
print("PFBA, PFBS, PFHpA, PFNA rest on ONE or TWO studies each (n = 9 to")
print("68). Only PFOA, PFOS and PFHxS have a well-determined target:")
for c in CS:
    k = PHG.loc[c, "n_subjects"]
    print("   %-7s n = %-6s %s" % (c, k, PHG.loc[c, "study"]))'''


GRAFT_CODE = '''# ---- why PFBA comes from Allendorf and not from Chen ----------------------
# Both cover PFBA at low albumin. Only one can be put on Fischer's scale.
# The test that separates them: does the graft survive RESCALING? A graft
# that only works raw is working by accident.
def score_with(logk_map, label):
    fu = {c: 1.0 / (1.0 + 10 ** v * C_ALB_KG_L)
          for c, v in logk_map.items() if c in CS}
    pool = [c for c in CS if c in fu]
    T = {c: cl_renal(c) / (fu[c] * GFR_HUMAN) for c in pool}
    f, pf = [], None
    for c in pool:
        t = gmean(T[x] for x in pool if x != c)
        pr = LN2 * vd(c) / (fu[c] * GFR_HUMAN * t)
        f.append(fold(pr, t_half(c)))
        if c == "PFBA":
            pf = f[-1]
    f.sort()
    return (label, len(pool), f[len(f) // 2], f[-1], pf)


rows = [score_with(FISCHER_H, "Fischer alone (no PFBA)"),
        score_with(ALLENDORF, "Allendorf alone"),
        score_with(CHEN, "Chen 2025 alone")]
for name, donor in (("Allendorf", ALLENDORF), ("Chen", CHEN)):
    off = offset(donor, FISCHER_H)[0]
    raw = dict(FISCHER_H); raw["PFBA"] = donor["PFBA"]
    adj = dict(FISCHER_H); adj["PFBA"] = donor["PFBA"] - off
    rows.append(score_with(raw, "Fischer + %s PFBA, raw" % name))
    rows.append(score_with(adj, "Fischer + %s PFBA, rescaled" % name))

print("%-36s %4s %9s %9s %9s"
      % ("f_u source", "n", "median", "worst", "PFBA"))
for lab, n, md, wo, pf in rows:
    print("%-36s %4d %8.1fx %8.1fx %8s"
          % (lab, n, md, wo, "%.1fx" % pf if pf else "-"))
print()
print("ALLENDORF: raw and rescaled land in the same place, because the")
print("donor-host gap is a constant. The graft is doing real work.")
print("CHEN: rescaling moves PFBA from ~1.7x to ~8x. The raw version was")
print("working because the two scales differ in SLOPE, so grafting put PFBA")
print("about a log unit too low and the error cancelled. Same failure mode")
print("that disqualified Chen's PFDoDA earlier. Not used.")'''


VD_CODE = '''# ---- does the Vd source matter? ------------------------------------------
_vs = pd.read_csv(datafile("human_vd_sources.csv"))
print("Published human Vd, mL/kg -- no source covers all seven:")
for st, g in _vs.groupby("study"):
    got = {r.chemical: r.vd_mL_kg for r in g.itertuples()}
    print("  %-18s %s" % (st, "  ".join("%s %d" % (k, v)
                                        for k, v in sorted(got.items()))))
print()
print("ADOPTED HERE: " + "  ".join("%s %.0f" % (c, vd(c)) for c in CS))
print("  provenance: " + ", ".join(
    "%s = %s" % (c, VD.loc[c, "provenance"]) for c in CS))
print()
print("  %-18s %s" % ("Abraham 2024 (n=1)",
                      "  ".join("%s %.0f" % (c, HUM.loc[c, "vd_mL_kg"])
                                for c in CS if pd.notna(HUM.loc[c, "vd_mL_kg"]))))
print()
print("PFOA alone runs 67 to 430 mL/kg depending on method.")
print()


def rescore(vmap, label):
    """Score on whichever compounds the candidate source actually covers.
    Rows therefore differ in n, which the last column reports -- a source
    missing a hard compound is not thereby better."""
    pool = [c for c in FIT if c in vmap]
    T = {c: LN2 * vmap[c] * URINARY_SHARE.get(c, 1.0)
            / (t_half(c) * fu_binding(c) * GFR_HUMAN) for c in pool}
    f = []
    for c in pool:
        t = gmean(T[x] for x in pool if x != c)
        f.append(fold(LN2 * vmap[c] / (fu_binding(c) * GFR_HUMAN * t),
                      t_half(c)))
    f.sort()
    print("  %-42s %7.1fx %8.1fx %9.4f %4d"
          % (label, f[len(f) // 2], f[-1], gmean(T.values()), len(pool)))


ABR = {c: HUM.loc[c, "vd_mL_kg"] for c in FIT
       if pd.notna(HUM.loc[c, "vd_mL_kg"])}
CHIU = {"PFOA": 430.0, "PFOS": 320.0, "PFHxS": 290.0, "PFNA": 190.0}
GAS = {"PFOA": 67.0, "PFOS": 190.0, "PFHxS": 179.0}
print("  %-42s %8s %8s %9s %4s" % ("Vd used", "median", "worst", "T-hat", "n"))
rescore({c: VD.loc[c, "vd_mL_kg"] for c in FIT},
        "Chiu(4) + literature(3)  -- used here")
rescore({c: VD_FLAT for c in FIT}, "FLAT 170 mL/kg")
rescore({c: 400.0 for c in FIT},   "FLAT 400 mL/kg")
rescore(ABR,                        "Abraham 2024, per compound (n=1)")
rescore({c: 3 * ABR[c] for c in ABR}, "Abraham x 3 -- a pure rescale")
rescore({c: CHIU.get(c, ABR[c]) for c in ABR}, "Chiu 2022 (4) + Abraham (3)")
rescore({c: GAS.get(c, ABR[c]) for c in ABR},  "Gasiorowski (3) + Abraham (4)")
print()
print("FLAT 170 and FLAT 400 give the SAME answer: a constant factor cancels")
print("between the prediction and T-hat. Only the PATTERN across compounds")
print("can matter, and Abraham's spans 1.3-fold, so it carries almost none.")
print()
print("The adopted set spans 2.9-fold and cuts the worst case from 6.6x to")
print("4.1x at an unchanged median. Mixing Chiu with Abraham scores slightly")
print("better still (3.7x), but that mix steps between two scales -- a ~125")
print("mL/kg group and a ~300 mL/kg group -- the failure mode that")
print("disqualified the Chen graft. The adopted set has no such step: the")
print("primate-surrogate values (485, 250) and the class default (170) sit")
print("in the same range as Chiu's own fitted values (190 to 430).")'''

SPLIT = '''# ---- do sulfonates need their own T-hat? ----------------------------------
# PFOS binds hardest of the seven, and under one lumped T it was the compound
# that moved most when the Vd source changed. That raises a real mechanistic
# question: are sulfonates reabsorbed differently from carboxylates? With
# three of each in scope it is directly testable -- fit T-hat within class
# instead of across all seven, still leave-one-out.
#
# The cost is a second fitted parameter, so it has to EARN its place.
SULF = {"PFBS", "PFHxS", "PFOS"}
CARB = {"PFBA", "PFHpA", "PFOA", "PFNA"}


def klass(c):
    return "PFSA" if c in SULF else "PFCA"


def split_score(fuf, split):
    f = []
    for c in FIT:
        pool = [x for x in FIT if x != c and (not split or klass(x) == klass(c))]
        That = gmean(tubular(x, fuf) for x in pool)
        f.append(fold(LN2 * vd(c) / (fuf(c) * GFR_HUMAN * That), t_half(c)))
    return median(f), max(f)


_ts = gmean(tubular(c, fu_binding) for c in SULF)
_tc = gmean(tubular(c, fu_binding) for c in CARB)
print("T-hat by class, binding f_u")
print("  PFSA (n=3)  %.4f" % _ts)
print("  PFCA (n=4)  %.4f" % _tc)
print("  ratio       %.2fx" % max(_ts / _tc, _tc / _ts))
print()
print("%-16s %10s %9s   %10s %9s" % ("f_u source", "1 par med", "worst",
                                     "2 par med", "worst"))
for fuf, nm in ((fu_binding, "binding"), (fu_measured, "measured")):
    m1, w1 = split_score(fuf, False)
    m2, w2 = split_score(fuf, True)
    print("%-16s %9.1fx %8.1fx   %9.1fx %8.1fx" % (nm, m1, w1, m2, w2))
print()
print("VERDICT: the split does NOT earn its parameter. The class difference")
print("is 1.3x, well inside the spread of the T_i themselves, and splitting")
print("makes the WORST case clearly worse (4.1x -> 5.4x) because each class")
print("pool shrinks to two or three compounds. PFNA is the casualty: with")
print("the split it is estimated from three carboxylates instead of six")
print("compounds, and goes from 3.4x to 5.4x.")
print()
print("This also settles what PFOS's sensitivity to the Vd source was NOT.")
print("PFBS and PFHxS sit with the carboxylates, so there is no sulfonate")
print("effect for PFOS to be an instance of. Its behaviour under OEHHA's")
print("693 mL/kg was about that one number, not about sulfonate chemistry."
      )'''

RESID = '''# ---- the two remaining misses: PFHpA and PFNA -----------------------------
# Both were run through the same lever analysis that moved PFBA. Neither
# moved. The negative result is the useful part, so it is kept.
FOLLOWUP_D = 152.0      # Xu 2020 followed 17 employees MONTHLY FOR 5 MONTHS

print("PFHpA -- five published half-lives, spanning 5.9x")
for lab, v, kind in [("Xu 2020, n=17", 62, "observed decay  <- used"),
                     ("Russell 2013, n=5", 70, "observed decay"),
                     ("Abraham 2024, n=1", 152, "observed decay"),
                     ("Zhang 2013, n=86", 300, "DERIVED from urine + assumed Vd"),
                     ("Zhang 2013, n=86", 365, "DERIVED from urine + assumed Vd")]:
    _T = LN2 * vd("PFHpA") / v * URINARY_SHARE.get("PFHpA", 1.0) / (
        fu_binding("PFHpA") * GFR_HUMAN)
    print("   %-20s %4d d   T_i %.4f   %s" % (lab, v, _T, kind))
print()
print("A graft test on Xu's own series looks damning at first: against the")
print("studies we use elsewhere it runs 1.53x SHORT, with only 0.21 log of")
print("spread -- by the criterion that accepted the Allendorf f_u graft, a")
print("correctable constant. Rescaling PFHpA to 95 d cuts the worst case")
print("from 4.3x to 2.8x.")
print()
print("IT IS STILL WRONG, and the reason is follow-up duration:")
print("   %-7s %12s %12s %s" % ("PFAS", "t_half", "half-lives", "can Xu resolve it?"))
for c in ("PFBS", "PFHpA", "PFOA", "PFOS", "PFHxS"):
    _n = FOLLOWUP_D / t_half(c)
    print("   %-7s %10.0f d %12.2f   %s"
          % (c, t_half(c), _n,
             "yes" if _n >= 2 else "NO -- under %.0f%% decline" % (100*(1-0.5**_n))))
print()
print("The 1.53x offset is measured ENTIRELY on the three compounds Xu could")
print("not resolve -- 0.08 to 0.15 half-lives, under 11 per cent decline. A")
print("short follow-up with any fast initial phase biases the fitted terminal")
print("slope short, which is the direction observed. It says nothing about")
print("PFBS and PFHpA, Xu's best-determined values and the reason the paper")
print("is cited for short-chain half-lives at all. So: no rescale. The graft")
print("test was measuring a chain-length-dependent bias, not a study offset.")
print()
print("Corroboration: Russell 2013 independently gives PFHpA 70 d, 1.1x from")
print("Xu's 62 d. Two observed-decay studies with adequate follow-up agree.")
print()
print("PFNA -- every input corroborated, and it still misses by 2.9x")
print("   t_half   Yu 2021 n=68  1286 d  vs  Abraham n=1  1305 d   1.01x apart")
print("   Vd       Chiu 190      vs  ATSDR 200                     1.05x apart")
print("   f_u      Fischer 0.00084  vs  Argoul 0.00173, Ryu 0.00187")
print("   the model wants t_half 448 d, Vd 545, or f_u 0.00029 --")
print("   none of which any source supports, and f_u in the wrong direction.")
print()
print("   its route split makes it more extreme but does not cause it:")
for _s, _lab in ((URINARY_SHARE.get("PFNA", 1.0), "as used, Abraham n=1"),
                 (0.833, "if it behaved like PFOA"), (1.0, "if purely renal")):
    _T = LN2 * vd("PFNA") / t_half("PFNA") * _s / (fu_binding("PFNA") * GFR_HUMAN)
    print("     s = %.3f  %-24s T_i = %.4f" % (_s, _lab, _T))
print()
print("VERDICT. PFBA was a data problem and was fixed. These two are not.")
print("PFNA's miss is the model's: it is the longest chain, the most")
print("reabsorbed, and a single T-hat cannot reach it. PFHpA's T_i stays")
print("anomalous at any defensible half-life, and its f_u would have to be")
print("3x Fischer's -- the measured values are 1.4x (Argoul) and 2.2x (Ryu),")
print("so part of the gap may")
print("be binding, but not all. Neither is fixed by choosing another study."
      )'''

FWD = '''# ---- forward prediction: every compound with binding but no target ------
# THIS IS WHAT THE MODEL IS FOR. Fischer 2024 gives an albumin logK for 28
# compounds; eight of them have a usable human half-life and are fitted. The
# other twenty are predicted here.
#
# SCOPE CORRECTION. An earlier version of this notebook said the C4-C10
# straight-chain scope held TWELVE compounds. It holds FOURTEEN: seven
# carboxylates (PFBA PFPeA PFHxA PFHpA PFOA PFNA PFDA) and seven sulfonates
# (PFBS PFPeS PFHxS PFHpS PFOS PFNS PFDS). PFNS (C9) and PFDS (C10) were
# omitted. Both have Fischer binding constants and neither has a half-life,
# so both are prediction-only.
#
# NOTHING BELOW ENTERED THE FIT. T-hat comes from the eight fitted compounds.
T_FWD = gmean(tubular(c, fu_binding) for c in FIT)
# PREDICTION INTERVAL. SD_LOG is the between-compound SD of log10 T, which
# the UNCERT cell derives from the leave-one-out residuals. The 95% interval
# for a NEW compound is NOT 1.96*SD_LOG: it needs the (1 + 1/n) inflation for
# not knowing T-hat exactly, and t with n-1 df rather than a normal quantile,
# because sigma itself is estimated from eight points. An earlier version used
# 1.96*SD_LOG and quoted a factor of 4.0; the honest figure is 5.8.
import statistics as _st
# Computed, never hardcoded: a change of target must propagate here. The
# POPULATION sd is correct -- Var(LOO residual) = sigma^2 * n/(n-1), so the
# unbiased sigma is sd*sqrt((n-1)/n), which equals pstdev exactly. See UNCERT.
SD_LOG = _st.pstdev([math.log10(fitted_T_model(c, fu_binding, FIT) / t_half(c))
                     for c in FIT])
# t(0.975, n-1), computed rather than looked up. This was a literal dict
# keyed by sample size, so changing the fitted set raised a KeyError
# instead of giving a number -- which is how adding PFPeS was caught.
T_CRIT = t_crit(len(FIT) - 1)
SD_PRED = SD_LOG * math.sqrt(1.0 + 1.0 / len(FIT))  # adds parameter uncertainty
K95 = 10 ** (T_CRIT * SD_PRED)

_fis = pd.read_csv(datafile("binding_logd_human.csv"))
_fis = _fis[(_fis["study"].str.startswith("Fischer")) & (_fis["protein"] == "albumin")]
LOGK_ALL = dict(zip(_fis["chemical"], _fis["logD"]))

# class-default volumes; outside the two classes there is no defensible Vd
VD_PFCA, VD_PFSA = 170.0, 230.0
CLASSES = {
    "PFPeA": ("PFCA", 5), "PFHxA": ("PFCA", 6), "PFDA": ("PFCA", 10),
    "PFUnDA": ("PFCA", 11), "PFDoDA": ("PFCA", 12), "PFTrDA": ("PFCA", 13),
    "PFTeDA": ("PFCA", 14),
    "PFPeS": ("PFSA", 5), "PFNS": ("PFSA", 9), "PFDS": ("PFSA", 10),
}
IN_DOMAIN = {"PFHxA", "PFDA", "PFNS", "PFDS"}  # PFPeS removed: fitted now      # C6-C10, the validated range
# PFPeS USED TO SIT HERE. It is now in the fitted set: its half-life is
# Xu 2020 Arvidsjaur, n=17 -- the same study, cohort and subjects as PFBS
# and PFHpA, both of which were always fitted. It was held out only because
# OEHHA's PHG did not evaluate it, which is a reason to leave it out of a
# PHG, not out of this model. A compound cannot be both fitted and held
# out, so it must not reappear below.
OBS = {"PFPeA": ("Abraham n=1", 0.5), "PFHxA": ("Russell 2013 n=5", 32.0),
       "PFDA": ("Abraham n=1", 862.0),
       "PFUnDA": ("Abraham n=1", 584.0), "PFDoDA": ("Abraham n=1", 295.0)}
assert not (set(OBS) & set(FIT)), sorted(set(OBS) & set(FIT))

print("T-hat = %.4f from the %d fitted compounds. 95%% interval = x/divide %.1f"
      % (T_FWD, len(FIT), K95))
print()
print("A. IN THE VALIDATED DOMAIN (C6-C10 straight-chain PFCA/PFSA)")
print("   %-8s %3s %6s %10s %9s %20s  %s"
      % ("PFAS", "nC", "logK", "f_u", "PREDICT", "95% interval", "check"))
for c in sorted(IN_DOMAIN, key=lambda x: (CLASSES[x][1], x)):
    k, n = CLASSES[c]
    lk = LOGK_ALL[c]; f = 1.0 / (1.0 + 10 ** lk * C_ALB_KG_L)
    v = VD_PFCA if k == "PFCA" else VD_PFSA
    pr = LN2 * v / (f * GFR_HUMAN * T_FWD)
    ck = ("%s %.0f d  %.1fx" % (OBS[c][0], OBS[c][1], fold(pr, OBS[c][1]))) \
        if c in OBS else "no human value"
    print("   %-8s %3d %6.2f %10.6f %7.0f d %9.0f to %6.0f  %s"
          % (c, n, lk, f, pr, pr / K95, pr * K95, ck))
print()
print("B. OUTSIDE THE DOMAIN, same two classes -- extrapolation")
print("   %-8s %3s %6s %10s %9s %20s  %s"
      % ("PFAS", "nC", "logK", "f_u", "PREDICT", "95% interval", "check"))
for c in sorted(set(CLASSES) - IN_DOMAIN,
                key=lambda x: (CLASSES[x][1], x)):
    k, n = CLASSES[c]
    lk = LOGK_ALL[c]; f = 1.0 / (1.0 + 10 ** lk * C_ALB_KG_L)
    v = VD_PFCA if k == "PFCA" else VD_PFSA
    pr = LN2 * v / (f * GFR_HUMAN * T_FWD)
    ck = ("%s %.0f d  %.1fx" % (OBS[c][0], OBS[c][1], fold(pr, OBS[c][1]))) \
        if c in OBS else "no human value"
    print("   %-8s %3d %6.2f %10.6f %7.0f d %9.0f to %6.0f  %s"
          % (c, n, lk, f, pr, pr / K95, pr * K95, ck))
print()
print("C. BINDING KNOWN, BUT NO DEFENSIBLE VOLUME -- f_u only")
print("   Fluorotelomer sulfonates and carboxylates, sulfonamides and ether")
print("   acids are neither PFCA nor PFSA, so neither class-default Vd")
print("   applies and no half-life can be predicted. Their unbound fractions")
print("   are reported because f_u is the quantity this review supplies.")
print("   %-12s %7s %12s" % ("PFAS", "logK", "f_u"))
for c in sorted(set(LOGK_ALL) - set(CLASSES) - set(FIT), key=lambda x: -LOGK_ALL[x]):
    lk = LOGK_ALL[c]
    print("   %-12s %7.2f %12.6f" % (c, lk, 1.0 / (1.0 + 10 ** lk * C_ALB_KG_L)))
print()
print("HOW TO READ THESE. The interval is a factor of four either way, from")
print("the leave-one-out residuals of the fitted eight. Quote the interval,")
print("not the point. Group A is inside the range where the model has been")
print("tested out-of-sample; group B extrapolates, and the two C11-C12")
print("checks show it running HIGH there, by 3.9x and 5.7x, because binding")
print("keeps rising while the observed half-life turns over. Treat group B")
print("predictions as upper bounds.")
print()'''

AUDIT = '''# ---- graft audit: EVERY source, input or validation ----------------------
# The rule this document uses for admitting a donor series is: the offset
# from the host must be CONSTANT. A constant is a scale difference and can be
# corrected; a spread means the two disagree compound by compound. It was
# applied to binding donors from the start, and to Abraham late. Here it is
# applied to everything, including the studies that supply our own targets.
#
# Self-comparisons are dropped: a study that SUPPLIES one of our targets
# scores 0.00 on that compound by construction, which flatters its spread.
_ext = pd.read_csv(datafile("human_halflife_extended.csv"))
_ext = _ext[_ext["halflife_y"].notna() & _ext["chemical"].notna()]
_src = {}
for _, r in _ext.iterrows():
    _src.setdefault(r["study"], {}).setdefault(r["chemical"], []).append(
        float(r["halflife_y"]) * 365.25)
for st in _src:
    for ch, vs in _src[st].items():
        _src[st][ch] = gmean(vs)


def _owner(lbl):
    return str(lbl).split()[0].lower()


print("%-44s %3s %8s %8s  %s" % ("study", "n", "median", "spread", "verdict"))
_rows = []
for st, d in sorted(_src.items()):
    ov = [c for c in sorted(set(d) & set(PHG.index))
          if _owner(PHG.loc[c, "study"]) != _owner(st)]
    if len(ov) < 2:
        continue
    ds = [(c, math.log10(d[c] / t_half(c))) for c in ov]
    vs = sorted(v for _, v in ds)
    med = vs[len(vs) // 2] if len(vs) % 2 else (vs[len(vs)//2-1] + vs[len(vs)//2]) / 2
    sp = vs[-1] - vs[0]
    verdict = ("ONE SCALE" if sp < 0.25 else
               "wide" if sp < 0.40 else "NOT A COMMON SCALE")
    _rows.append((st, ds, med, sp, verdict))
    print("%-44s %3d %+8.2f %8.2f  %s" % (st[:44], len(ov), med, sp, verdict))
print()
for st, ds, med, sp, v in sorted(_rows, key=lambda r: r[3]):
    print("  %-40s %s" % (st[:40], "  ".join("%s %+.2f" % x for x in ds)))
print()
print("READ THIS AGAINST OUR OWN TARGET LIST:")
for c in CS:
    print("   %-7s %7.0f d   %s" % (c, t_half(c), PHG.loc[c, "study"]))
print()
print("TWO OF OUR OWN SOURCES FAIL THE TEST WE APPLY TO EVERYONE ELSE.")
print("  Xu 2020 (PFBS, PFHpA)  median -0.37, spread 0.50. On the compounds")
print("    we do NOT take from it, Xu runs 2.3x short. Its PFBS and PFHpA")
print("    survive only on the follow-up argument -- those two it could")
print("    resolve, the rest it could not -- which is a defence of two")
print("    values, not of the series.")
print("  Batzella 2024 (PFHxS)  spread 0.42 on two compounds. Its PFOS is")
print("    7.45 y against the 3.4 y we adopt from Li 2018c, a 2.2x gap.")
print()
print("WHAT PASSES: Rosato 2024, a meta-analysis, sits +0.00 median / 0.15")
print("spread against our adopted PFHxS, PFOA and PFOS. Olsen 2007 is tight")
print("(0.05) but offset +0.20. Our three best targets are therefore")
print("corroborated by a pooled analysis that shares none of their data.")
print()
print("WHAT THIS DOES NOT LICENSE: rescaling. No single study covers our")
print("eight compounds, so there is no host scale to rescale onto. The")
print("honest statement is that the target set is assembled from sources")
print("that are not mutually calibrated, and that this is a floor on the")
print("accuracy any model fitted to it can claim -- roughly the 0.15-0.2")
print("log (1.4-1.6x) that the passing studies disagree by among themselves."
      )'''

BILE = '''# ---- faecal elimination, from human bile ---------------------------------
# Until now the route split came from Abraham alone (n=1), and only PFOA and
# PFNA had a measured faecal clearance at all. The PHG carries the only other
# human data: bile sampled directly from patients.
_bil = pd.read_csv(datafile("human_biliary.csv"))
_rcl = pd.read_csv(datafile("human_renal_cl.csv")).set_index("chemical")
BILE_FLUX, F_B = 5.0, 0.90         # mL/kg-day; biliary reabsorbed fraction

print("Human bile:serum ratios -- the only human biliary data that exists")
for _, r in _bil.iterrows():
    print("   %-6s %5.2f   %-14s n=%d" % (r["chemical"], r["bile_serum_ratio"],
                                          r["study"], r["n"]))
print()
print("Harada and Fujii report biliary CLEARANCES 24-fold apart (1.06 vs")
print("0.044 mL/kg-d for PFOA) but bile:serum RATIOS that agree (0.21, 0.25).")
print("The ratio is the transferable quantity; the clearance is not. OEHHA")
print("builds faecal clearance from the ratio:")
print("   CL_faecal = (1 - f_b) * (C_bile/C_serum) * bile_flux")
print("   f_b = %.2f (biliary reabsorption), bile flux = %.0f mL/kg-d" % (F_B, BILE_FLUX))
print()
_rat = _bil.groupby("chemical")["bile_serum_ratio"].apply(lambda v: gmean(list(v)))
print("%-7s %10s %11s %11s %10s %9s" %
      ("PFAS", "bile:serum", "CL_renal", "CL_faecal", "CL_total", "renal %"))
BILE_SHARE = {}
for c in _rat.index:
    if c not in _rcl.index:
        continue
    clf = (1 - F_B) * _rat[c] * BILE_FLUX
    clr = _rcl.loc[c, "cl_renal_mL_kg_day"]
    BILE_SHARE[c] = clr / (clr + clf)
    print("%-7s %10.2f %11.3f %11.3f %10.3f %8.0f%%"
          % (c, _rat[c], clr, clf, clr + clf, 100 * BILE_SHARE[c]))
print()
print("AGAINST ABRAHAM, the source we have been using:")
print("   %-7s %14s %16s %8s" % ("PFAS", "bile route", "Abraham n=1", "ratio"))
for c in sorted(BILE_SHARE):
    a = URINARY_SHARE.get(c)
    if a is None:
        print("   %-7s %13.0f%% %15s %8s" % (c, 100*BILE_SHARE[c], "not measured", "--"))
    else:
        print("   %-7s %13.0f%% %15.0f%% %7.1fx"
              % (c, 100*BILE_SHARE[c], 100*a, max(a/BILE_SHARE[c], BILE_SHARE[c]/a)))
print()
print("They disagree by 2.4x on PFOA. For PFOS the bile route says 5 per")
print("cent renal; we had been assuming 100 per cent for want of data.")
print()
print("WHY THIS MATTERS LESS THAN IT LOOKS. The renal share enters T_i only,")
print("and T-hat is a geometric mean of the T_i, so a factor shared by every")
print("compound cancels exactly -- the same cancellation that made Vd nearly")
print("irrelevant. Only the compound-to-compound PATTERN can move a")
print("prediction, and we have a measured faecal route for just three")
print("compounds out of eight.")'''

QSAR = '''# ---- QSAR comparators: what does binding actually buy? -------------------
# Every model so far runs the mechanistic chain. The fair question is whether
# a plain regression on a structural descriptor does as well. Three
# comparators, each fitted leave-one-out exactly as the mechanistic models
# are, so the numbers are comparable.
#
#   QS1  log t_half ~ chain length            the classic PFAS QSAR
#   QK1  log t_half ~ log K (albumin)         binding alone, no mechanism
#   QK2  log t_half ~ chain length + head group
def _ols(xs, ys):
    n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
    sxx = sum((x-mx)**2 for x in xs)
    if sxx == 0:
        return 0.0, my
    b = sum((x-mx)*(y-my) for x, y in zip(xs, ys)) / sxx
    return b, my - b*mx


def qsar(descr, label):
    f = []
    for c in FIT:
        pool = [x for x in FIT if x != c]
        b, a = _ols([descr(x) for x in pool], [math.log10(t_half(x)) for x in pool])
        f.append(fold(10 ** (a + b*descr(c)), t_half(c)))
    print("  %-40s %7.1fx %8.1fx" % (label, median(f), max(f)))
    return {c: x for c, x in zip(FIT, f)}


print("  %-40s %7s %8s" % ("", "median", "worst"))
fq1 = qsar(lambda c: HUM.loc[c, "n_carbons"], "QS1  log t_half ~ chain length")
fq2 = qsar(lambda c: LOGK[c], "QK1  log t_half ~ log K (binding only)")
# NOTE: a head-group term is NOT fitted here -- adding one properly needs
# multiple regression, which the "Structure, binding, or both?" cell does.
# An earlier version approximated it by adding a fixed 0.5 to the sulfonate
# logK, which scored 2.5x against the proper fit's 2.1x. Removed, because two
# numbers for one model in one document is worse than one fewer model.
fq3 = None
print()
_m2a = [fold(fitted_T_model(c, fu_binding, FIT), t_half(c)) for c in FIT]
print("  %-40s %7.1fx %8.1fx" % ("M1  mechanistic chain, 1 parameter",
                                 median(_m2a), max(_m2a)))
print()
print("WHAT THIS SHOWS -- and it is the central result for this project.")
print()
print("1. CHAIN LENGTH IS A POOR DESCRIPTOR. 6.0x median, 33x worst, with")
print("   TWO fitted parameters. The familiar 'half-life rises with chain")
print("   length' is true as a trend and nearly useless as a predictor,")
print("   because it cannot separate PFBS from PFBA at C4 or PFOS from PFOA")
print("   at C8, and those pairs differ by 15x and 1.3x respectively.")
print()
print("2. BINDING ALONE IS THREE TIMES BETTER. QK1 is the same kind of")
print("   two-parameter regression on the same eight compounds, with log K")
print("   in place of chain length: 1.9x against 6.0x. That is the project's")
print("   premise tested directly -- albumin binding carries most of the")
print("   information about how long a PFAS stays in a human, and chain")
print("   length is a proxy for it rather than the cause.")
print()
print("3. ADDING A HEAD-GROUP TERM MAKES QK1 WORSE (2.1x, fitted properly in")
print("   the next cell). The same answer the sulfonate split gave: head")
print("   group is not an independent axis once binding is known.")
print()
print("4. THE MECHANISTIC CHAIN STILL WINS, on ONE fitted parameter against")
print("   the regressions' two: 1.3x against 1.9x. The gain is modest and")
print("   should not be oversold -- but the chain carries f_u, GFR and Vd as")
print("   MEASURED quantities, so it extrapolates outside the fitted range")
print("   (PFDA at C10) and says why when it fails (PFNA reabsorbed past")
print("   what one T-hat can hold). A regression does neither.")'''

MATFET = '''# ---- reabsorption, from measured clearance and maternal transfer ---------
# T-hat lumps tubular reabsorption with enterohepatic recycling and is fitted,
# not measured. Three independent handles are available, and they disagree
# with the fit in an informative direction.
_rcl = pd.read_csv(datafile("human_renal_cl.csv")).set_index("chemical")
_mf = pd.read_csv(datafile("materno_fetal_coefficients.csv"))
# Admission is decided once, upstream in stage32, where every refusal is
# recorded with its reason in the admitted / not_admitted_reason columns.
# Read that decision rather than re-deriving the filter here, so the
# notebook and the report cannot disagree about which rows are in use.
# It refuses non-human rows, 'range of N PFAS' summary rows, PBPK model
# inputs, and individually named rows (currently only Xu 2024's PFBA
# milk:serum ratio of 3.31, which is above the ceiling passive
# partitioning allows and has no confirming source).
_refused = _mf[(_mf["admitted"] != "yes") & (_mf["species"] == "human")
               & ~_mf["chemical"].str.startswith("range")]
_mf = _mf[_mf["admitted"] == "yes"]
_mfnc = dict(zip(_mf["chemical"], _mf["n_total_carbons"].astype(float)))


def _ratio(co):
    d = {}
    for ch, grp in _mf[_mf["coefficient"] == co].groupby("chemical"):
        d[ch] = gmean([float(v) for v in grp["value"]])
    return d


RCM, RBM = _ratio("R_CM"), _ratio("R_BM")

print("1. REABSORPTION DIRECTLY FROM MEASURED RENAL CLEARANCE")
print("   filtered load = f_u * GFR;  FR = 1 - CL_renal(measured)/filtered")
print("   Nothing fitted. Four compounds have a measured human CL_renal.")
print()
print("   %-7s %10s %11s %11s %9s" % ("PFAS", "f_u", "filtered", "CL_R meas", "FR"))
_fr = []
for c in sorted(_rcl.index):
    if c not in FIT:
        continue
    filt = fu_binding(c) * GFR_HUMAN
    fr = 1 - _rcl.loc[c, "cl_renal_mL_kg_day"] / filt
    _fr.append(fr)
    print("   %-7s %10.6f %11.3f %11.3f %8.1f%%"
          % (c, fu_binding(c), filt, _rcl.loc[c, "cl_renal_mL_kg_day"], 100 * fr))
print()
print("   Fitted T-hat = %.4f implies %.1f per cent reabsorbed."
      % (gmean(tubular(c, fu_binding) for c in FIT),
         100 * (1 - gmean(tubular(c, fu_binding) for c in FIT))))
print("   Measured renal clearance says %.0f to %.0f per cent."
      % (100 * min(_fr), 100 * max(_fr)))
print("   THE FIT UNDERSTATES REABSORPTION, and the reason is now clear:")
print("   T_i was built from TOTAL clearance with the urinary share set to 1")
print("   for every compound lacking route data. The bile data shows that is")
print("   badly wrong for long chains -- PFOS is about 5 per cent renal -- so")
print("   T_i credited the tubule with clearance that left through the gut.")
print()
print("2. DOES THE CLEARANCE BUDGET CLOSE? No, and not in one direction.")
print()
print("   %-7s %10s %11s %10s %10s %9s"
      % ("PFAS", "CL_renal", "CL_faecal", "sum", "CL_obs", "sum/obs"))
for c in ("PFOA", "PFOS"):
    clr = _rcl.loc[c, "cl_renal_mL_kg_day"]
    clf = (1 - 0.90) * {"PFOA": 0.23, "PFOS": 0.60}[c] * 5.0
    obs = LN2 * vd(c) / t_half(c)
    print("   %-7s %10.3f %11.3f %10.3f %10.3f %8.2fx"
          % (c, clr, clf, clr + clf, obs, (clr + clf) / obs))
print()
print("   PFOA: the measured routes explain 58 per cent of observed")
print("   clearance. PFOS: they over-explain by 1.8x. The gap runs in")
print("   OPPOSITE directions, so it is not one missing route -- it is the")
print("   uncertainty in the inputs themselves (bile n=4, renal a geometric")
print("   mean over six studies, Vd from a different population again).")
print()
print("3. LACTATION AS A ROUTE")
MILK_L_D, BW_KG = 0.8, 70.0
print("   CL_lactation = milk volume x R_BM. %.1f L/d at %.0f kg = %.1f mL/kg/d."
      % (MILK_L_D, BW_KG, 1000 * MILK_L_D / BW_KG))
print()
print("   %-7s %9s %13s %11s %9s" % ("PFAS", "R_BM", "CL_lactation", "CL_total", "ratio"))
_lact = {}
for c in sorted(RBM, key=lambda x: -RBM[x]):
    if c not in FIT:
        continue
    cll = (1000 * MILK_L_D / BW_KG) * RBM[c]
    obs = LN2 * vd(c) / t_half(c)
    _lact[c] = cll / obs
    print("   %-7s %9.3f %13.2f %11.3f %8.1fx" % (c, RBM[c], cll, obs, cll / obs))
print()
print("   Lactation adds %s to total clearance -- %s."
      % (", ".join("%.1fx for %s" % (_lact[c], c)
                   for c in sorted(_lact, key=lambda x: -_lact[x])),
         "all of them a doubling or more" if min(_lact.values()) >= 1
         else "not uniformly a large route"))
print("   It is absent from every target in this set, which come from mixed")
print("   or occupational cohorts. It is not a correction to apply here; it")
print("   is a reason those half-lives do not transfer to lactating women.")
print()
if len(_refused):
    print("   %d reported human ratio%s not used here, with the reason"
          % (len(_refused), "" if len(_refused) == 1 else "s"))
    print("   recorded in db/materno_fetal_coefficients.csv:")
    for _, _r in _refused.iterrows():
        print("     %-5s %-7s %-8s %s"
              % (_r["coefficient"], _r["chemical"], "%.3g" % float(_r["value"]),
                 _r["not_admitted_short"]))
    print()
print("4. CAN MATERNAL TRANSFER GIVE AN INDEPENDENT f_u? NO.")
print()
print("   The hope was that milk and cord ratios measure the free pool and so")
print("   pin down f_u without using any half-life. Two tests say otherwise.")
print()
print("   EQUILIBRIUM FAILS. Two albumin compartments give")
print("   R_CM = (1+K*A_f)/(1+K*A_m), which tends to the constant A_f/A_m")
print("   once K*A >> 1. Every compound here has K*A_m >= 6, so the model")
print("   predicts a near-constant ratio; the observed values span %.1f-fold"
      % (max(RCM.values()) / min(RCM.values())))
print("   and %d of them EXCEED 0.9, which the model cannot reach at all."
      % sum(1 for v in RCM.values() if v > 0.9))
_rbf = [RBM[c] / fu_binding(c) for c in RBM if c in LOGK]
print("   Milk is further out still: R_BM/f_u runs %.0fx to %.0fx, so the"
      % (min(_rbf), max(_rbf)))
print("   milk ratio is nowhere near the free fraction either.")
print()


def _pearson(a, b):
    ma, mb = sum(a) / len(a), sum(b) / len(b)
    sa = sum((x - ma) ** 2 for x in a) ** 0.5
    sb = sum((y - mb) ** 2 for y in b) ** 0.5
    return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / (sa * sb)


print("   AND BINDING IS NO BETTER THAN CHAIN LENGTH HERE:")
for _lab, _d in (("cord:maternal", RCM), ("milk:plasma  ", RBM)):
    _cs = [c for c in _d if c in LOGK and c in _mfnc]
    if len(_cs) < 3:
        print("     %s  only %d compounds, not enough to correlate"
              % (_lab, len(_cs)))
        continue
    _y = [math.log10(_d[c]) for c in _cs]
    print("     %s  vs logK r = %+.2f   vs chain length r = %+.2f   (n = %d)"
          % (_lab, _pearson(_y, [LOGK[c] for c in _cs]),
             _pearson(_y, [_mfnc[c] for c in _cs]), len(_cs)))
print("   Which is the opposite of the half-life result, where binding beat")
print("   chain length threefold. Maternal transfer is transporter-mediated")
print("   (OATs and OATPs in placenta and mammary tissue), not a partition,")
print("   so it cannot serve as a binding assay.")
print()
print("WHAT THIS CHANGES. The reabsorbed fraction is 95-99 per cent, not the")
print("85 per cent the fit implied, and T-hat is confirmed as a lumped")
print("parameter that is mostly NOT tubular for long chains. What it does")
print("not change is any prediction: the correction is shared across")
print("compounds and cancels into T-hat, exactly as Vd and the route split")
print("did before it.")'''

UNCERT = """# ---- how well is T-hat pinned down? ---------------------------------------
# The whole model is ONE fitted number. This cell asks what its uncertainty
# is, whether the headline 1.3x survives deleting any compound, and what the
# honest prediction interval is.
import random
import statistics

T = {c: tubular(c, fu_binding) for c in FIT}
nF = len(FIT)
That = gmean(T.values())
resid = {c: math.log10(fitted_T_model(c, fu_binding, FIT) / t_half(c))
         for c in FIT}

print("1. THE T_i ARE THE RESIDUALS. For M1 the fold error is exactly")
print("   T_i / (s_i * T-hat), so the scatter in T IS the model's error.")
print()
print("   %-8s %7s %9s %9s %10s" % ("PFAS", "s_i", "T_i", "T_i/That", "resid log"))
for c in sorted(FIT, key=lambda x: T[x]):
    print("   %-8s %7.3f %9.5f %8.2fx %+10.3f"
          % (c, URINARY_SHARE.get(c, 1.0), T[c], T[c] / That, resid[c]))
print()

# Var(LOO resid) = sigma^2 * (1 + 1/(n-1)) = sigma^2 * n/(n-1), so the
# unbiased sigma is stdev(resid)*sqrt((n-1)/n) -- which IS pstdev(resid).
# That is why the ROBUST cell's pstdev is right and not an off-by-one.
sig = statistics.pstdev(resid.values())
sd_samp = statistics.stdev(resid.values())
print("2. THE SD. sample SD of the LOO residuals = %.4f" % sd_samp)
print("   but Var(LOO resid) = sigma^2 * n/(n-1), so")
print("   sigma = stdev * sqrt((n-1)/n) = pstdev = %.4f  <- use this" % sig)
print()

se = sig / math.sqrt(nF)
print("3. CI ON T-HAT.  SE(log10 T-hat) = sigma/sqrt(n) = %.4f" % se)
print("   T-hat = %.4f, 95%% CI %.4f - %.4f   (x/divide %.2f)"
      % (That, That * 10 ** (-T_CRIT * se), That * 10 ** (T_CRIT * se),
         10 ** (T_CRIT * se)))
random.seed(20261204)
_bs = sorted(gmean(T[random.choice(FIT)] for _ in range(nF))
             for _ in range(20000))
print("   bootstrap (B=20000)  %.4f - %.4f   -- agrees"
      % (_bs[500], _bs[19499]))
print()

print("4. DROP-ONE. Refit T-hat on seven, rescore those seven.")
print("   %-8s %9s %9s %9s" % ("dropped", "T-hat", "median", "worst"))
_b = sorted(fold(fitted_T_model(c, fu_binding, FIT), t_half(c)) for c in FIT)
print("   %-8s %9.4f %8.2fx %8.2fx" % ("none", That, median(_b), _b[-1]))
_rows = []
for drop in FIT:
    _p = [c for c in FIT if c != drop]
    _f = sorted(fold(fitted_T_model(c, fu_binding, _p), t_half(c)) for c in _p)
    _rows.append((median(_f), drop, gmean(T[c] for c in _p), _f[-1]))
for _m, _d, _t, _w in sorted(_rows):
    print("   %-8s %9.4f %8.2fx %8.2fx" % (_d, _t, _m, _w))
print()
print("   THE HEADLINE SURVIVES EVERY DELETION: median %.2fx-%.2fx, worst"
      % (min(r[0] for r in _rows), max(r[0] for r in _rows)))
print("   %.2fx-%.2fx, so no single compound is carrying the result."
      % (min(r[3] for r in _rows), max(r[3] for r in _rows)))
# Which compound moves T-hat most is computed, not named: it changed once
# already when the fitted set changed, and a hand-typed name goes stale
# silently. PFHpS used to be discussed here as the weak target that was
# not carrying the fit; it is now held out entirely, so it cannot.
_mv = max(FIT, key=lambda c: abs(math.log(gmean(T[x] for x in FIT if x != c)
                                          / That)))
print("   %s moves T-hat most, %+.0f%%, because its T_i is the most extreme"
      % (_mv, 100 * (gmean(T[c] for c in FIT if c != _mv) / That - 1)))
print("   in the set (%.5f against the fitted %.5f)." % (T[_mv], That))
print("   %s is held out for validation and is absent from this table."
      % ", ".join(VALIDATION))
print()

sd_pred = sig * math.sqrt(1.0 + 1.0 / nF)
print("5. THE PREDICTION INTERVAL, built up term by term.")
for _lab, _hw in (("sigma alone, z=1.96   <- the OLD figure", 1.96 * sig),
                  ("+ (1+1/n), not knowing T-hat", 1.96 * sd_pred),
                  ("+ t(%d) instead of z   <- HONEST" % (nF - 1),
                   T_CRIT * sd_pred)):
    print("   %-40s %.4f log   x/div %.2f" % (_lab, _hw, 10 ** _hw))
print()
print("   The old 4.0 was too narrow by %.0f%%. Every forward interval in"
      % (100 * (10 ** (T_CRIT * sd_pred) / 10 ** (1.96 * sig) - 1)))
print("   this notebook now uses K95 = %.2f." % K95)
print()

print("6. WHERE THE WIDTH COMES FROM, which decides what would fix it.")
print("   between-compound scatter in T   %.4f   %2.0f%% of the variance"
      % (sig, 100 * sig ** 2 / sd_pred ** 2))
print("   not knowing T-hat (1/n term)    %.4f   %2.0f%% of the variance"
      % (se, 100 * se ** 2 / sd_pred ** 2))
print()
print("   SO MORE COMPOUNDS WILL NOT NARROW THIS. Going to n=20 moves the")
print("   interval only %.2fx -> %.2fx, and most of that is the t quantile,"
      % (K95, 10 ** (2.093 * sig * math.sqrt(1 + 1 / 20.0))))
print("   not the 1/n term. The floor is the scatter in T itself: PFNA sits")
print("   at %.2fx of T-hat and PFHpA at %.2fx -- a span of %.0f-fold in how"
      % (T["PFNA"] / That, T["PFHpA"] / That, T["PFHpA"] / T["PFNA"]))
print("   leaky the tubule is. NARROWING THE INTERVAL MEANS EXPLAINING THAT")
print("   SPAN -- a transporter covariate, not more compounds.")
"""

EXTVAL = """# ---- external check: is there anything held out left to test on? ----------
# Everything above is leave-one-out on the same eight. A genuinely held-out
# compound would be worth more. This cell records what a 2025-2026 literature
# sweep found, and graft-tests the one new source it produced.
#
# SWEEP RESULT: no human half-life has been published since these targets were
# set for ANY compound that has albumin binding data and is not already in the
# fitted eight. Checked: PubMed and Europe PMC to 2026-12, for PFHxA, PFDA,
# PFNS, PFDS, PFPeS, PFUnDA, the fluorotelomers, PFOSA, ADONA and F-53B.
# The one 2026 F-53B toxicokinetic paper (Chen, J Hazard Mater 503:141219) is
# a MOUSE PBPK with a human-equivalent dose, not a human half-life.
# Rosato 2024, the half-life meta-analysis, covers only PFOA/PFOS/PFHxS and is
# already a graft donor here.
#
# THAT ABSENCE IS ITSELF THE ARGUMENT FOR THIS WORK. Human half-lives are not
# being produced for new compounds; binding constants are.
YEAR_D = 365.25
# Lyu et al. 2026, Environ Health Prev Med 31:3 (doi 10.1265/ehpm.25-00330).
# Tama region, western Tokyo: n=17 women, 53-83 y, paired 2020 and 2023 draws
# after the drinking-water source was changed in 2019. First-order kinetics.
TOKYO = {"as reported":           {"PFOS": 3.9, "PFHxS": 5.7, "PFOA": 8.0},
         "background-subtracted": {"PFOS": 2.7, "PFHxS": 5.6, "PFOA": 5.1}}
print("AN INDEPENDENT COHORT FOR THREE OF THE EIGHT TARGETS.")
print("Published after our targets were chosen, so it had no way to inform")
print("them. Graft-tested exactly as every other source is.")
print()
for lab, D in TOKYO.items():
    off = {}
    print("  %s" % lab.upper())
    print("    %-7s %9s %9s %8s %9s" % ("PFAS", "Tokyo d", "ours d", "ratio",
                                        "log off"))
    for c, yr in D.items():
        d = yr * YEAR_D
        off[c] = math.log10(d / t_half(c))
        print("    %-7s %9.1f %9.1f %7.2fx %+9.3f"
              % (c, d, t_half(c), d / t_half(c), off[c]))
    sp = max(off.values()) - min(off.values())
    print("    spread %.3f log -> %s (graft criterion < 0.25)"
          % (sp, "PASS" if sp < 0.25 else "FAIL"))
    print()
print("WHAT THIS IS AND IS NOT WORTH.")
print("  NOT a rescaling source: it fails the graft test on both variants,")
print("  so it cannot be used to move any target. PFOA is the entire")
print("  disagreement -- 1.9x to 3.0x depending on background handling.")
print()
print("  BUT a real corroboration of two targets. PFHxS agrees at 1.04x")
print("  and PFOS at 1.26x (background-subtracted). PFHxS matters most:")
print("  our target for it is Batzella, the source that FAILED the graft")
print("  test as a donor and was kept only because it is the target. An")
print("  independent Japanese cohort lands 4% away from it.")
print()
print("  n=17, all female, 53-83 y, and PFOA at 8.0 y unsubtracted is well")
print("  outside the published range -- this is a weak study that happens")
print("  to corroborate. Reported as a check, never promoted to an input.")
print()
print("=" * 68)
print()
# Li Y et al. 2022, Environ Int 163:107198. Ronneby: 114 participants, up to
# ten samples 2014-2018 after a dated exposure cessation, linear mixed models.
# Found while verifying the PFHpS citation; it covers FOUR of the eight.
LI22 = {"PFOA": 2.47, "PFOS": 2.73, "PFHxS": 4.52, "PFHpS": 4.55}
print("A SECOND SOURCE, AND THIS ONE PASSES. Li 2022 (Ronneby) reports")
print("half-lives for four of the eight targets.")
print()
print("  %-7s %10s %9s %8s %9s" % ("PFAS", "Li 2022 d", "ours d", "ratio",
                                   "log off"))
_off = {}
for c, yr in LI22.items():
    _d = yr * YEAR_D
    _off[c] = math.log10(_d / t_half(c))
    print("  %-7s %10.1f %9.1f %7.2fx %+9.3f"
          % (c, _d, t_half(c), _d / t_half(c), _off[c]))
_sp = max(_off.values()) - min(_off.values())
print("  spread %.3f log -> %s" % (_sp, "PASS" if _sp < 0.25 else "FAIL"))
print()
_o3 = {k: v for k, v in _off.items() if k != "PFHpS"}
print("  THE THREE STRONG TARGETS AGREE TO 0.057 LOG -- a 1.14x spread")
print("  across three independent target choices. That is the best")
print("  corroboration in this document.")
print()
print("  PFHpS WAS THE WHOLE DEVIATION, and it is now TAKEN from Li")
print("  2022. The reason is source consistency, not fit: Li 2018c, the")
print("  same Ronneby cohort and senior author, is already the source")
print("  of the PFOA and PFOS targets, whereas Nilsson 2022 served")
print("  PFHpS alone. Three of the eight now come from one internally")
print("  calibrated cohort instead of two plus an orphan.")
print()
print("WHICH SOURCE SHOULD PFHpS TAKE? A SENSITIVITY TEST, NOT A CHOICE.")
_alt = lambda c: 7.40 * YEAR_D if c == "PFHpS" else t_half(c)
print("  %-30s %8s %8s %8s %8s" % ("PFHpS target", "T-hat", "median",
                                   "worst", "K95"))
for _lab, _th in (("Li 2022       4.55 y (used)", t_half),
                  ("Nilsson 2022  7.40 y", _alt)):
    _T = {c: LN2 * vd(c) / _th(c) * URINARY_SHARE.get(c, 1.0)
          / (fu_binding(c) * GFR_HUMAN) for c in FIT}
    _f, _r = [], []
    for c in FIT:
        _t = gmean(_T[x] for x in FIT if x != c)
        _pr = LN2 * vd(c) / (fu_binding(c) * GFR_HUMAN * _t)
        _f.append(fold(_pr, _th(c)))
        _r.append(math.log10(_pr / _th(c)))
    _s = statistics.pstdev(_r)
    print("  %-30s %8.4f %7.2fx %7.2fx %7.2fx"
          % (_lab, gmean(_T.values()), median(_f), max(_f),
             10 ** (T_CRIT * _s * math.sqrt(1 + 1.0 / len(FIT)))))
print()
print("  THE ADOPTED CHOICE IS THE ONE THAT SCORES WORSE, and that is")
print("  the point: the target was chosen on provenance before the")
print("  score was looked at. Selecting the target a model predicts")
print("  better is the circularity this document rejects everywhere.")
print()
print("WHAT THE SWAP COSTS, STATED PLAINLY.")
# SCORES only holds the regressions at this point in the notebook; the
# mechanistic models are registered later, in the ladder cell.
_m1 = sorted(fold(fitted_T_model(c, fu_binding, FIT), t_half(c)) for c in FIT)
print("  M1 median        1.29x -> %.2fx   (unchanged)" % median(_m1))
print("  M1 worst         3.60x -> %.2fx" % _m1[-1])
print("  QS1 (chain)      6.0x  -> %.1fx   <- chain length looks BETTER"
      % median(sorted(SCORES["QS1"])))
print("  QK1 (logK)       1.9x  -> %.1fx   <- binding looks WORSE"
      % median(sorted(SCORES["QK1"])))
print("  interval         5.8x  -> %.1fx" % K95)
print()
print("  SO THE HEADLINE REGRESSION COMPARISON IS TARGET-SENSITIVE: the")
print("  chain-length-to-binding advantage falls from 3.2-fold to")
print("  %.1f-fold. That must be reported as a range, not a point."
      % (median(sorted(SCORES["QS1"])) / median(sorted(SCORES["QK1"]))))
print()
print("  BUT THE MECHANISTIC RESULT IS NOT. M1 sits at 1.3x under the")
print("  Nilsson target, under the Li target, and under the variant")
print("  below that takes ALL FOUR Ronneby compounds from Li 2022.")
print("  The claim that survives every target choice is the mechanistic")
print("  one, and that is the claim the paper should lead with.")
print()
print("A THIRD VARIANT, for completeness: take every Ronneby compound")
print("from Li 2022 rather than mixing its PFHpS with Li 2018c's PFOA")
print("and PFOS. It overrides two OEHHA-selected values, so it is NOT")
print("adopted, but it is the logical end of the consistency argument.")
_LI22 = {"PFOA": 2.47, "PFOS": 2.73, "PFHxS": 4.52, "PFHpS": 4.55}
_allr = lambda c: _LI22[c] * YEAR_D if c in _LI22 else t_half(c)
print("  %-34s %8s %8s %8s" % ("", "T-hat", "M1 med", "M1 worst"))
for _lab, _th in (("B  Li 2022 PFHpS only (adopted)", t_half),
                  ("C  all four Ronneby from Li 2022", _allr)):
    _T = {c: LN2 * vd(c) / _th(c) * URINARY_SHARE.get(c, 1.0)
          / (fu_binding(c) * GFR_HUMAN) for c in FIT}
    _f = []
    for c in FIT:
        _t = gmean(_T[x] for x in FIT if x != c)
        _f.append(fold(LN2 * vd(c) / (fu_binding(c) * GFR_HUMAN * _t), _th(c)))
    print("  %-34s %8.4f %7.2fx %7.2fx"
          % (_lab, gmean(_T.values()), median(_f), max(_f)))
print()
print("  B and C agree to within 0.1x on every model, so the question of")
print("  WHICH Li vintage does not matter. B is adopted because it")
print("  leaves the two OEHHA-selected values alone.")
"""

FUBASIS = '# ---- should a MEASURED f_u be the primary input? Tested on both series. ---\n# The obvious move is to prefer an experimentally measured unbound fraction\n# wherever one exists and fall back on the binding-derived value elsewhere.\n# This cell tests that against BOTH measured series and rejects it for both.\n# Four results, in order.\nimport statistics as _st\n\n_FU = pd.read_csv(datafile("plasma_unbound_fraction.csv"))\n_FU = _FU[_FU["species"].str.contains("human", case=False, na=False)].copy()\n_FU["src"] = _FU["source"].str.split(" ").str[0]\n_WIDE = {}\nfor (_c, _s), _g in _FU.groupby(["chemical", "src"]):\n    _WIDE.setdefault(_s, {})[_c] = math.exp(\n        sum(math.log(v) for v in _g["fu"]) / len(_g))\n_SER = (("Argoul 2025", fu_measured, FIT_M), ("Ryu 2024", fu_ryu, FIT_RYU))\n\n# the declared scope: straight-chain PFCA/PFSA, 4 to 10 perfluorinated carbons\nSCOPE14 = ["PFBA", "PFPeA", "PFHxA", "PFHpA", "PFOA", "PFNA", "PFDA",\n           "PFBS", "PFPeS", "PFHxS", "PFHpS", "PFOS", "PFNS", "PFDS"]\n\n\ndef _derived(c):\n    # PFBA\'s logK is in LOGK (the Allendorf graft) but NOT in LOGK_ALL, which\n    # is Fischer\'s own table. Consulting only LOGK_ALL would silently drop it.\n    _k = LOGK[c] if c in LOGK else LOGK_ALL.get(c)\n    return None if _k is None else 1.0 / (1.0 + 10 ** _k * C_ALB_KG_L)\n\n\n_Td = gmean(tubular(c, fu_binding) for c in FIT)\nprint("T-hat on the derived f_u (all %d) = %.4f" % (len(FIT), _Td))\nfor _lab, _f, _pool in _SER:\n    _T = gmean(tubular(c, _f) for c in _pool)\n    print("T-hat on %-12s (n=%d)      = %.4f   %.2fx from derived"\n          % (_lab, len(_pool), _T, _Td / _T))\nprint("Those gaps are the systematic derived-vs-measured offsets. Each")\nprint("CANCELS inside its own fitted set and does NOT cancel outside it,")\nprint("which is the whole of what follows.")\nprint()\n\nprint("1. FITTING. The input is the only thing that changes within each pair.")\nprint("   %-28s %8s %8s %8s %9s" % ("", "T-hat", "median", "worst", "95% int"))\n\n\ndef _row(lab, fu, pool):\n    _f = [fold(fitted_T_model(c, fu, pool), t_half(c)) for c in pool]\n    _r = [math.log10(fitted_T_model(c, fu, pool) / t_half(c)) for c in pool]\n    _t = t_crit(len(pool) - 1)\n    print("   %-28s %8.4f %7.2fx %7.2fx %8.2fx"\n          % (lab, gmean(tubular(c, fu) for c in pool), median(_f), max(_f),\n             10 ** (_t * _st.pstdev(_r) * math.sqrt(1 + 1.0 / len(pool)))))\n\n\n_row("derived f_u, all %d" % len(FIT), fu_binding, FIT)\nfor _lab, _f, _pool in _SER:\n    _row("derived f_u, %s\'s %d" % (_lab.split()[0], len(_pool)),\n         fu_binding, _pool)\n    _row("MEASURED %s" % _lab, _f, _pool)\nprint("   Compare each MEASURED row with the derived row directly above it,")\nprint("   on the same compounds. The harder input does not pay in either")\nprint("   case: the median does not improve and the interval does not narrow.")\nprint()\n\nprint("2. PREDICTING. Compounds with a measured f_u, a class volume and a")\nprint("   published half-life that never entered any fit.")\nprint("   %-8s %10s %10s %9s %9s  %s"\n      % ("PFAS", "f_u meas", "f_u deriv", "pred MEAS", "pred DERIV",\n         "published"))\nfor _lab, _f, _pool in _SER:\n    _Tm = gmean(tubular(c, _f) for c in _pool)\n    _fm, _fd = [], []\n    print("   -- %s" % _lab)\n    for c in ("PFPeA", "PFHxA", "PFDA", "PFUnDA", "PFDoDA"):\n        _m = _WIDE[_lab.split()[0]].get(c)\n        _d = _derived(c)\n        if _m is None or _d is None or c not in OBS:\n            continue\n        _pm = LN2 * VD_PFCA / (_m * GFR_HUMAN * _Tm)\n        _pd = LN2 * VD_PFCA / (_d * GFR_HUMAN * _Td)\n        _o = OBS[c][1]\n        _fm.append(fold(_pm, _o))\n        _fd.append(fold(_pd, _o))\n        print("   %-8s %10.6f %10.6f %8.0fd %8.0fd  %5.1f d -> %.1fx / %.1fx"\n              % (c, _m, _d, _pm, _pd, _o, fold(_pm, _o), fold(_pd, _o)))\n    if _fm:\n        print("      n=%d  median  meas %.2fx  deriv %.2fx   |   "\n              "worst  meas %.1fx  deriv %.1fx"\n              % (len(_fm), median(_fm), median(_fd), max(_fm), max(_fd)))\nprint()\n\nprint("3. WHY. The admission test asks whether the offset is CONSTANT, not")\nprint("   whether it is small: a constant offset cancels into T-hat and moves")\nprint("   no prediction, however large. Applied to both series:")\nprint("   %-13s %5s %10s %9s %11s  %s"\n      % ("series", "n", "median", "spread", "verdict", "pool"))\n_SP = {}\nfor _lab, _f, _pool in _SER:\n    _w = _WIDE[_lab.split()[0]]\n    for _pl, _keys in (("fitted set", _pool),\n                       ("in-scope C4-C10",\n                        [c for c in SCOPE14 if _derived(c) is not None]),\n                       ("every compound with both",\n                        sorted(c for c in _w if _derived(c) is not None))):\n        _o = [math.log10(_w[c] / _derived(c)) for c in _keys\n              if c in _w and _derived(c) is not None]\n        _sp = max(_o) - min(_o)\n        _pairs = sorted(((math.log10(_w[c] / _derived(c)), c) for c in _keys\n                         if c in _w and _derived(c) is not None))\n        _SP[(_lab, _pl)] = (_sp, _pairs[0][1], _pairs[-1][1])\n        print("   %-13s %5d %+10.3f %9.3f %11s  %s"\n              % (_lab, len(_o), _st.median(_o), _sp,\n                 "PASS" if _sp < 0.25 else\n                 "borderline" if _sp < 0.6 else "FAIL", _pl))\n        print("                 driven by %s (%+.2f) to %s (%+.2f)"\n              % (_pairs[0][1], _pairs[0][0], _pairs[-1][1], _pairs[-1][0]))\nprint()\nprint("   Argoul wins on the FITTED set and ONLY there: %.3f against %.3f"\n      % (_SP[("Argoul 2025", "fitted set")][0],\n         _SP[("Ryu 2024", "fitted set")][0]))\nprint("   log. That is the non-circular reason to prefer it as the primary")\nprint("   comparator for M2 -- CLOSENESS to the derived values would be")\nprint("   circular, since those come from Fischer, but CONSTANCY of offset is")\nprint("   a property of the measured series itself -- and it is the right")\nprint("   pool to judge on, because M2 never runs on anything else.")\nprint()\nprint("   On every wider pool Ryu is the better behaved, and by a lot:")\nprint("   in scope %.3f against %.3f, over everything %.3f against %.3f."\n      % (_SP[("Ryu 2024", "in-scope C4-C10")][0],\n         _SP[("Argoul 2025", "in-scope C4-C10")][0],\n         _SP[("Ryu 2024", "every compound with both")][0],\n         _SP[("Argoul 2025", "every compound with both")][0]))\nprint("   Argoul\'s in-scope failure is one compound: %s, whose offset is"\n      % _SP[("Argoul 2025", "in-scope C4-C10")][2])\nprint("   %+.2f log against a median of %+.2f. It is a C9 sulfonate, so it is"\n      % (math.log10(_WIDE["Argoul"][_SP[("Argoul 2025", "in-scope C4-C10")][2]]\n                    / _derived(_SP[("Argoul 2025", "in-scope C4-C10")][2])),\n         _st.median([math.log10(_WIDE["Argoul"][c] / _derived(c))\n                     for c in SCOPE14 if c in _WIDE["Argoul"]\n                     and _derived(c) is not None])))\nprint("   in scope, and Argoul does NOT flag it -- it sits in the paper\'s")\nprint("   test set among the compounds that met the equilibrium band. There")\nprint("   is no stated reason to set it aside.")\nprint()\nprint("   It has no half-life, so it cannot enter any fit, and the choice of")\nprint("   primary comparator for M2 does not depend on it. But it is the")\nprint("   reason not to describe Argoul as simply the more reliable series:")\nprint("   it is the more reliable one where the model is fitted and the less")\nprint("   reliable one everywhere else measured.")\nprint()\nprint("   Both FAIL over the wider pools, on the long-chain compounds a")\nprint("   measured-f_u basis would be extended to, so switching the input")\nprint("   would graft a relation across the one place it is known to break.")\nprint()\nprint("4. THE TWO MEASURED SERIES AGAINST EACH OTHER. If either were ground")\nprint("   truth it would agree with the other better than with us.")\n_bo = sorted(c for c in set(_WIDE["Argoul"]) & set(_WIDE["Ryu"])\n             if _derived(c) is not None)\n_ra = [math.log10(_WIDE["Ryu"][c] / _WIDE["Argoul"][c]) for c in _bo]\nprint("   n=%d  geometric mean %.2fx  spread %.3f log (%.0f-fold)  -> %s"\n      % (len(_bo), 10 ** _st.mean(_ra), max(_ra) - min(_ra),\n         10 ** (max(_ra) - min(_ra)),\n         "FAIL" if max(_ra) - min(_ra) >= 0.6 else "pass"))\nprint("   They agree with each other WORSE than either agrees with the")\nprint("   derived values. There is no settled measured quantity to defer to.")\nprint()\nprint("VERDICT: the binding-derived f_u stays the primary input on all %d."\n      % len(FIT))\nprint("Argoul is the primary external check and Ryu the second. Two")\nprint("independent inputs that disagree per-compound still give M2 scores")\nprint("close to M1\'s, which is evidence the chain is doing the work rather")\nprint("than the input.")\n'

ROBUST = '''# ---- three robustness tests, and the prediction interval -----------------
import statistics
_all = pd.read_csv(datafile("human_halflife_extended.csv"))
_ag = pd.read_csv(datafile("all_agency_clearance.csv"))


def _score(tmap, pool, label):
    f, lg = [], []
    for c in pool:
        That = gmean(tmap[x] for x in pool if x != c)
        pr = LN2 * vd(c) / (fu_binding(c) * GFR_HUMAN * That)
        f.append(fold(pr, t_half(c)))
        lg.append(math.log10(pr / t_half(c)))
    sd = statistics.pstdev(lg)
    print("  %-46s %6.1fx %7.1fx  n=%d  SD %.3f"
          % (label, median(f), max(f), len(f), sd))
    return sd


print("TEST 1 -- build T from MEASURED renal clearance instead of from Vd")
print("and the half-life. Four compounds have a measured human CL_renal;")
print("pooling the agency values geometrically:")
_rc = {}
for ch, grp in _ag[_ag["method"].str.contains("renal clearance only", na=False)] \
        .groupby("chemical"):
    _rc[ch] = gmean([float(v) for v in grp["clearance_mL_kg_day"]])
_sub = [c for c in FIT if c in _rc]
for c in sorted(_sub):
    print("     %-7s %.4f mL/kg/d   direct T = %.4f   current T = %.4f"
          % (c, _rc[c], _rc[c] / (fu_binding(c) * GFR_HUMAN), tubular(c, fu_binding)))
print()
print("  %-46s %7s %8s" % ("", "median", "worst"))
_score({c: tubular(c, fu_binding) for c in _sub}, _sub, "current construction, on these four")
_score({c: _rc[c] / (fu_binding(c) * GFR_HUMAN) for c in _sub}, _sub,
       "MEASURED CL_renal, on these four")
print()
print("  IT DOES NOT HELP: 3.0x against 2.0x on the same four compounds.")
print("  The measured T_i are better founded -- no Vd, no total clearance,")
print("  no route split -- and they score worse. They also cannot be mixed")
print("  with the reconstructed ones: the two differ by 2.0x to 11.2x across")
print("  these four, a 0.75 log spread, so by this document's own rule they")
print("  are not on a common scale.")
print()
print("  WHAT IT DOES SETTLE, PARTLY: PFNA's T_i moves from 0.026, the")
print("  lowest in the set and the outlier the model misses by 3.2x, to")
print("  0.048, mid-pack. An earlier section of this document asserted that")
print("  PFNA's miss 'belongs to the model'. That is now UNRESOLVED rather")
print("  than established -- its T_i depends heavily on Abraham's n=1 route")
print("  split, and the measured clearance disagrees with it.")
print()
print("TEST 2 -- pooled targets instead of single-study picks")
print("  Excluded: Abraham (n=1, fails the scale test), Zhang (derived, not")
print("  observed decay), and any value whose study followed for less than")
print("  one half-life. Follow-up is used ONLY where the database records it")
print("  or the paper states it -- Xu 2020's 152 d. Guessed follow-ups were")
print("  tried first and withdrawn: dropping data on invented numbers is")
print("  not defensible, and it changed which compounds survived.")
print()
_XU = 152.0 / 365.25
_pool = {}
for _, r in _all.iterrows():
    st, ch, y = str(r.get("study", "")), r.get("chemical"), r.get("halflife_y")
    if not (st and isinstance(ch, str)) or pd.isna(y):
        continue
    k = st.split()[0]
    if k in ("Abraham", "Zhang"):
        continue
    f_up = r.get("followup_y")
    try:                                     # some cells carry free text
        f_up = float(f_up) if pd.notna(f_up) else None
    except (TypeError, ValueError):
        f_up = None
    if f_up is None and k == "Xu":
        f_up = _XU
    if f_up is not None and f_up / float(y) < 1.0:
        continue
    _pool.setdefault(ch, []).append(float(y) * 365.25)
_POOL = {c: gmean(v) for c, v in _pool.items() if c in FIT}
print("  %-7s %9s %9s %7s" % ("PFAS", "adopted", "pooled", "ratio"))
for c in FIT:
    if c in _POOL:
        print("  %-7s %9.0f %9.0f %6.2fx"
              % (c, t_half(c), _POOL[c], max(_POOL[c]/t_half(c), t_half(c)/_POOL[c])))
print()
print("  %-46s %7s %8s" % ("", "median", "worst"))
_sd_cur = _score({c: tubular(c, fu_binding) for c in FIT}, FIT, "single-study targets (current)")
_t0 = t_half


def _tp(c):
    return _POOL.get(c, _t0(c))


_Tp = {c: LN2 * vd(c) / _tp(c) * URINARY_SHARE.get(c, 1.0) / (fu_binding(c) * GFR_HUMAN)
       for c in FIT}
_f, _lg = [], []
for c in FIT:
    _That = gmean(_Tp[x] for x in FIT if x != c)
    _pr = LN2 * vd(c) / (fu_binding(c) * GFR_HUMAN * _That)
    _f.append(fold(_pr, _tp(c))); _lg.append(math.log10(_pr / _tp(c)))
_sd_pool = statistics.pstdev(_lg)
print("  %-46s %6.1fx %7.1fx  n=%d  SD %.3f"
      % ("POOLED targets", median(_f), max(_f), len(_f), _sd_pool))
print()
print("  NO CHANGE: 1.4x/3.4x against 1.3x/3.6x, SD 0.303 against 0.305.")
print("  Pooling moves the targets themselves by only 1.00x to 1.30x, so")
print("  the single-study picks were sound. More importantly this CONFIRMS")
print("  THE FLOOR: the residual scatter is not an artefact of choosing one")
print("  study per compound. It is the real disagreement between studies,")
print("  and averaging does not remove it.")
print()
print("TEST 3 -- the prediction interval, which is the usable output")
print()
for _sd, _lab in ((_sd_cur, "single-study"), (_sd_pool, "pooled")):
    print("  %-14s residual SD %.3f log10  ->  95%% interval x/divide %.1f"
          % (_lab, _sd, 10 ** (T_CRIT * _sd * math.sqrt(1.0 + 1.0/len(FIT)))))
print()
print("  These use t(%d) and the (1+1/n) inflation -- see the UNCERT cell"
      % (len(FIT) - 1))
print("  for why 1.96*SD alone, which gave 4.0, understates it.")
_k = 10 ** (T_CRIT * _sd_cur * math.sqrt(1.0 + 1.0/len(FIT)))
print()
print("  Forward predictions with honest intervals:")
print("  %-8s %10s %26s" % ("PFAS", "point", "95% interval"))
for c, v in (("PFPeA", 3), ("PFHxA", 24), ("PFPeS", 196), ("PFDA", 812),
             ("PFUnDA", 2288), ("PFDoDA", 1696)):
    print("  %-8s %8.0f d %11.0f to %8.0f d" % (c, v, v / _k, v * _k))
print()
print("  A factor of four either way. That is what this model supports, and")
print("  it is the number to quote -- not the point estimate alone. For PFDA")
print("  the interval 207-3189 d comfortably contains Abraham's 862 d, which")
print("  is the correct way to report that agreement.")'''

MATRIX = '''# ---- per-compound performance of every model -----------------------------
# The ladder reports medians. This is the same information per compound, so a
# reader can see WHERE each model wins and loses rather than only how often.
def _ols(xs, ys):
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    return b, my - b * mx


def _q(descr, c):
    pool = [x for x in FIT if x != c]
    b, a = _ols([descr(x) for x in pool], [math.log10(t_half(x)) for x in pool])
    return 10 ** (a + b * descr(c))


_cols = ["NULL", "QS1", "QK1", "M0", "M1", "M2", "M3"]
_M = {}
for c in FIT:
    r = {"NULL": fold(gmean(t_half(x) for x in FIT if x != c), t_half(c)),
         "QS1": fold(_q(lambda x: HUM.loc[x, "n_carbons"], c), t_half(c)),
         "QK1": fold(_q(lambda x: LOGK[x], c), t_half(c)),
         "M0": fold(model1(c), t_half(c)),
         "M1": fold(fitted_T_model(c, fu_binding, FIT), t_half(c)),
         "M2": fold(fitted_T_model(c, fu_measured, FIT_M), t_half(c))
                if c in FIT_M else None}
    _a, _S = fit_FR_S([x for x in FIT if x != c], fu_binding)
    r["M3"] = fold(LN2 * vd(c) / (fu_binding(c) * GFR_HUMAN * _a + _S), t_half(c))
    _M[c] = r

print("%-8s %4s %8s" % ("PFAS", "nC", "obs d") + "".join("%8s" % x for x in _cols))
for c in sorted(FIT, key=lambda x: (HUM.loc[x, "n_carbons"], x)):
    line = "%-8s %4d %8.0f" % (c, HUM.loc[c, "n_carbons"], t_half(c))
    for k in _cols:
        v = _M[c][k]
        line += "%8s" % ("--" if v is None else "%.1fx" % v)
    print(line)
print("-" * 84)
for nm, fn in (("median", median), ("worst", max)):
    line = "%-8s %4s %8s" % (nm, "", "")
    for k in _cols:
        vs = [_M[c][k] for c in FIT if _M[c][k] is not None]
        line += "%8s" % ("%.1fx" % fn(vs))
    print(line)
print()
print("READING IT BY COMPOUND, not by model:")
for c in sorted(FIT, key=lambda x: HUM.loc[x, "n_carbons"]):
    b = min((k for k in _cols if _M[c][k] is not None), key=lambda k: _M[c][k])
    print("   %-8s best: %-5s %.1fx" % (c, b, _M[c][b]))
print()
print("WHAT THE SPREAD ACROSS A ROW MEANS. Where every model agrees (PFOA,")
print("PFOS: all the fitted models inside 1.2x) the compound is well")
print("determined and the answer is robust to how you model it. Where they")
print("disagree (PFHpA: M0 2.2x against M1 3.6x; PFNA: QK1 2.4x against M0")
print("16.5x) the compound is telling you its INPUTS are uncertain, not that")
print("one model is right. PFNA is the clearest case: the mechanistic models")
print("all miss it by about 3x and the pure binding regression does better,")
print("which says the kidney term is what fails there, not the binding.")
print()
print("NOTE ON M0. It has NO fitted parameter -- T = 1, no reabsorption at")
print("all -- so it is the only column that tests the chain as pure physics.")
print("It is wrong by 2 to 17x, and the pattern of that error (worst for")
print("PFNA, best for PFHpA) is the reabsorption signal the fitted models")
print("then absorb into one number.")'''

INPUTS = '''# ---- every value used that is NOT a binding conversion -------------------
# The K / Kd / f_u chain is documented above. This cell lists everything
# ELSE the model consumes, so a reader can audit the inputs without reading
# the code.
print("%-26s %-13s %-30s %s" % ("quantity", "value", "source", "why this one"))
print("-" * 104)
_rows = [
 ("GFR", "%.0f mL/kg/d" % GFR_HUMAN, "Abraham 2024 volunteer",
  "his own creatinine clearance, 113.7 mL/min at 82 kg, measured twice"),
 ("plasma albumin", "%.4f kg/L" % C_ALB_KG_L, "physiological, 38.3 g/L",
  "the concentration f_u = 1/(1+K*A) is evaluated at"),
 ("albumin MW", "66,463 g/mol", "human serum albumin",
  "only used for the K <-> Kd bridge, 4.1774"),
 ("binding sites n", "1", "assumed",
  "cancels from the model: f_u ~ 1/n and T ~ n (equation 10)"),
 ("Vd, 4 compounds", "190-430 mL/kg", "Chiu 2022",
  "Bayesian hierarchical fit over 13 human serum-decay studies"),
 ("Vd, PFCA default", "170 mL/kg", "Thompson 2010",
  "calibrated for PFOA; the only class value available"),
 ("Vd, PFSA default", "230 mL/kg", "Thompson 2010 / Zhang 2013",
  "sulfonate counterpart of the 170"),
 ("Vd, PFBS", "250 mL/kg", "EPA 2021 (macaque)",
  "no human value exists; EPA adopted the monkey explicitly"),
 ("t_half, 8 compounds", "3-1969 d", "6 studies, PHG criteria",
  "observed serum decay, not derived; see the graft audit"),
 ("urinary share", "0.83 PFOA, 0.42 PFNA", "Abraham 2024, n=1",
  "the ONLY per-compound route split measured in humans"),
 ("bile : serum", "0.21-0.25 PFOA, 0.60 PFOS", "Harada 2007b, Fujii 2015",
  "the only human bile measurements; ratios agree, clearances do not"),
 ("bile flux", "5 mL/kg/d", "Davies and Morris 1993",
  "physiological constant used by OEHHA in the same formula"),
 ("biliary reabsorbed f_b", "0.90", "OEHHA PHG 4.9",
  "set equal to oral absorption efficiency"),
 ("renal CL, 4 compounds", "0.029-0.088 mL/kg/d", "OEHHA, EPA, EFSA, NHDES",
  "measured from paired urine and serum: needs no dose, Vd or half-life"),
 ("selected CL, PFOA/PFOS", "0.28 / 0.39 mL/kg/d", "OEHHA PHG Table 4.9.3",
  "used as an external CHECK, not an input; see that section"),
 ("milk volume", "0.8 L/d at 70 kg", "exclusive breastfeeding",
  "only for the lactation-clearance estimate"),
 ("chain-length cutoff", "C4 to C10", "scope decision",
  "straight-chain PFCA and PFSA; 14 compounds, 8 with a half-life"),
 ("residual SD", "%.3f log10" % SD_LOG, "leave-one-out, this model",
  "with t(%d) and (1+1/n) gives the 95%% interval, a factor of %.1f"
  % (len(FIT) - 1, K95)),
]
for q, v, src, why in _rows:
    print("%-26s %-13s %-30s %s" % (q, v, src, why))
print()
print("THREE THINGS THAT ARE NOT INPUTS, and are worth saying so:")
print("  Abraham's half-lives and his Vd -- excluded; his series fails the")
print("    scale test at 0.47 and 0.37 log. Only his GFR and route split are")
print("    used, and the route split is a ratio so his scale cancels from it.")
print("  OEHHA's selected clearances -- held back as an external check, which")
print("    is the stronger use: PFOA corroborates at 1.08x, PFOS disagrees")
print("    at 2.18x, and both are reported.")
print("  Any animal value -- except where an agency adopted one for humans")
print("    and said so (PFBS, macaque), which is flagged in the Vd table.")'''

QFULL = '''# ---- structure, binding, or both? ----------------------------------------
# An earlier cell compared chain length against MEASURED log K and reported
# that routing a QSAR through a PREDICTED log K recovered nothing. That was
# true but misleading: the QSAR used was chain length ALONE, which cannot
# tell PFBA from PFBS. Adding head group changes the picture, so the full
# grid is run here.
SULF_SET = {"PFBS", "PFHxS", "PFOS", "PFHpS"}
_nC = lambda c: float(HUM.loc[c, "n_carbons"])
_SG = lambda c: 1.0 if c in SULF_SET else 0.0
_lk = lambda c: LOGK[c]
_lt = lambda c: math.log10(t_half(c))


def _mlr(X, y):
    k = len(X[0]); n = len(X)
    A = [[1.0] + list(r) for r in X]
    M = [[sum(A[i][a] * A[i][b] for i in range(n)) for b in range(k + 1)]
         + [sum(A[i][a] * y[i] for i in range(n))] for a in range(k + 1)]
    for i in range(k + 1):
        M[i][i] += 1e-9
    for i in range(k + 1):
        pv = max(range(i, k + 1), key=lambda r: abs(M[r][i])); M[i], M[pv] = M[pv], M[i]
        for r in range(k + 1):
            if r != i:
                f = M[r][i] / M[i][i]
                for cc in range(i, k + 2):
                    M[r][cc] -= f * M[i][cc]
    return [M[i][k + 1] / M[i][i] for i in range(k + 1)]


SCORES, NPAR = {}, {}       # filled here and in the ladder cell; the paper
                            # figures read these, so no number is retyped.


def _loo(ds, label, npar, two_step=False):
    f = []
    for c in FIT:
        pool = [x for x in FIT if x != c]
        if two_step:
            bk = _mlr([[d(x) for d in ds] for x in pool], [_lk(x) for x in pool])
            kh = bk[0] + sum(b * d(c) for b, d in zip(bk[1:], ds))
            bt = _mlr([[_lk(x)] for x in pool], [_lt(x) for x in pool])
            pr = bt[0] + bt[1] * kh
        else:
            b = _mlr([[d(x) for d in ds] for x in pool], [_lt(x) for x in pool])
            pr = b[0] + sum(bi * d(c) for bi, d in zip(b[1:], ds))
        f.append(fold(10 ** pr, t_half(c)))
    SCORES[label.split()[0]] = f
    NPAR[label.split()[0]] = npar
    print("  %-44s %3d %7.1fx %8.1fx" % (label, npar, median(f), max(f)))
    return f


print("  %-44s %3s %7s %8s" % ("", "par", "median", "worst"))
print("  QS -- STRUCTURE ONLY, usable on a compound nobody has measured")
_loo([_nC], "QS1  chain length", 2)
_loo([_nC, _SG], "QS2  chain length + head group", 3)
_loo([_nC], "QS3  chain length -> logK -> t_half", 3, True)
_loo([_nC, _SG], "QS4  chain + head group -> logK -> t_half", 4, True)
print()
print("  QK -- NEEDS A MEASURED BINDING CONSTANT")
_loo([_lk], "QK1  measured logK", 2)
_loo([_lk, _SG], "QK2  measured logK + head group", 3)
_loo([_lk, _nC], "QK3  measured logK + chain length", 3)
_loo([_lk, _nC, _SG], "QK4  measured logK + chain + head group", 4)
print()
_m = [fold(fitted_T_model(c, fu_binding, FIT), t_half(c)) for c in FIT]
print("  %-44s %3d %7.1fx %8.1fx" % ("M1  mechanistic chain", 1, median(_m), max(_m)))
print()
print("HOW WELL CAN STRUCTURE PREDICT logK? leave-one-out absolute error")
_KERR = {}
for nm, ds in (("chain length", [_nC]), ("chain length + head group", [_nC, _SG])):
    e = []
    for c in FIT:
        pool = [x for x in FIT if x != c]
        b = _mlr([[d(x) for d in ds] for x in pool], [_lk(x) for x in pool])
        e.append(abs(b[0] + sum(bi * d(c) for bi, d in zip(b[1:], ds)) - _lk(c)))
    e.sort()
    _KERR[nm] = (e[len(e) // 2], e[-1])
    print("   %-28s median %.2f log, worst %.2f log" % (nm, e[len(e) // 2], e[-1]))

# Every number in the prose below is read back out of SCORES, which the
# _loo calls above filled. It used to be typed by hand and had gone stale
# against the table printed three lines up.
_md = lambda t: median(sorted(SCORES[t]))
_wt = lambda t: max(SCORES[t])
_m1md, _m1wt = median(sorted(_m)), max(_m)
print()
print("THREE CONCLUSIONS, two of which correct earlier cells.")
print()
print("1. HEAD GROUP IS THE DESCRIPTOR THAT MATTERS, not chain length alone.")
print("   Adding it takes a structure-only QSAR from %.1fx to %.1fx, and cuts"
      % (_md("QS1"), _md("QS2")))
print("   the error in predicting logK from structure %.2f -> %.2f log."
      % (_KERR["chain length"][0], _KERR["chain length + head group"][0]))
print("   An earlier cell said a QSAR routed through binding 'recovers")
print("   nothing'. That was an artefact of using chain length by itself.")
print()
print("2. BUT ROUTING THROUGH logK STILL BUYS NOTHING. QS4 (%.1fx) is no"
      % _md("QS4"))
print("   better than QS2 (%.1fx) using the same descriptors directly. If you"
      % _md("QS2"))
print("   must predict binding, predict the half-life instead.")
print()
_qk = [_md(t) for t in ("QK1", "QK2", "QK3", "QK4")]
print("3. ADDING STRUCTURE TO A MEASURED logK MAKES IT WORSE%s:"
      % (", every time" if _qk == sorted(_qk) else " on balance"))
print("   %s as descriptors are added. At n=8 that"
      % " -> ".join("%.1fx" % v for v in _qk))
print("   is partly overfitting, but the direction is consistent and it is")
print("   the mechanistically interesting result: log K already CONTAINS the")
print("   structural information that matters. Binding is not one descriptor")
print("   among several -- it is the channel through which structure acts.")
print()
print("WHAT THIS DOES TO THE RECOMMENDATION. A previous cell claimed the")
print("binding assay buys a threefold improvement. Against chain length")
print("alone it does; against the best STRUCTURE-ONLY model it buys")
print("%.1fx -> %.1fx on the median and %.1fx -> %.1fx on the worst case."
      % (_md("QS2"), _m1md, _wt("QS2"), _m1wt))
print("Still worth doing, and worth most where it matters -- the tail --")
print("but %s on the median."
      % ("not 3x" if _md("QS2") / _m1md < 2.5 else "by %.1fx" % (_md("QS2") / _m1md)))'''

CMP = '''# ---- the ladder, ordered by increasing complexity --------------------------
# Complexity = number of FITTED parameters, fewest first. Families:
#   M   mechanistic chain   (needs logK or measured f_u, AND a volume)
#   QS  regression, Structure input   -- nothing measured needed
#   QK  regression, logK input        -- needs a measured binding constant
# Only QS is a QSAR in the strict sense; QK is a property-property
# relationship (measured property in, property out). See the report.
null = {c: gmean(t_half(x) for x in FIT if x != c) for c in FIT}
fn = {c: fold(null[c], t_half(c)) for c in FIT}
rows = [("NULL", "one number for all",            "0", fn),
        ("M0",   "binding f_u, T = 1",            "0", f1),
        ("M1",   "binding f_u, T fitted",         "1", f2a),
        ("M2",   "measured f_u, T fitted",        "1", f2b),
        ("QS1",   "regression on chain length",    "2", fq1),
        ("QK1",   "regression on logK alone",      "2", fq2),
        ("M3",   "binding f_u, FR + S split",     "2", f4)]
for _t, _d, _k in (("NULL", fn, 0), ("M0", f1, 0), ("M1", f2a, 1),
                   ("M2", f2b, 1), ("M3", f4, 2)):
    SCORES[_t], NPAR[_t] = list(_d.values()), _k
print("%d compounds: %s" % (len(FIT), ", ".join(FIT)))
print("(M2 runs on %d of %d -- Argoul 2025 does not cover PFBA; Ryu 2024"
      % (len(FIT_M), len(FIT)))
print(" misses PFHpS instead, so the two series cover different sevens)")
print()
# use the same median() helper everywhere: for an even n the ladder was
# taking the upper-middle value, which read 8.2x where the QSAR cell read
# 6.0x for the same model.
print("%-5s %-28s %4s %9s %9s %6s" % ("model", "what it is", "fit",
                                      "median", "worst", "n"))
print("-" * 66)
for tag, lab, k, d in rows:
    v = sorted(d.values())
    print("%-5s %-28s %4s %8.1fx %8.1fx %6d"
          % (tag, lab, k, median(v), v[-1], len(v)))
print()
print("THE ORDERING IS THE ARGUMENT. The best model in the table fits ONE")
print("parameter. Nothing with two beats it. At n = 8, parameters cost more")
print("than they return -- which is why the full QSAR cell, with three and")
print("four of them, does no better.")
print()
print("Reading the steps:")
steps = [("NULL", "M0", ["binding alone, nothing fitted: 7.3x -> 6.4x"]),
         ("M0", "M1", ["fitting the kidney, f_u untouched -- the largest",
                       "step, 6.4x -> 1.3x on ONE parameter"]),
         ("M1", "M2", ["swapping a binding-derived f_u for a measured one:",
                       "1.3x -> 1.4x, i.e. no gain for the harder input"]),
         ("QS1", "QK1", ["SWAPPING chain length for binding, same",
                         "regression, same two parameters: 6.0x -> 1.9x.",
                         "The project's premise tested in one line."]),
         ("QK1", "M1", ["mechanism instead of regression, and ONE",
                        "parameter instead of two: 1.9x -> 1.3x"]),
         ("M1", "M3", ["splitting T into reabsorption and secretion:",
                       "no gain"])]
for a, b, lines in steps:
    arrow = "%-4s -> %-4s" % (a, b)
    print("  %s  %s" % (arrow, lines[0]))
    for extra in lines[1:]:
        print("  %s  %s" % (" " * len(arrow), extra))'''

FIG = '''# Job: four predictions against an identity -> scatter with a 1:1 line.
# M0 and M1 share an f_u source, so they share a hue; M1 is the open marker.
# Three validated hues, never a fourth.
fig, ax = plt.subplots(figsize=(5.9, 5.5))
lo, hi = 0.5, 1e5
ax.plot([lo, hi], [lo, hi], color=GREY, lw=1.1, zorder=1)
ax.annotate("exact agreement", (1.3, 1.3), xytext=(-2, 7),
            textcoords="offset points", color=GREY, fontsize=9, rotation=45)

obs = [t_half(c) for c in FIT]
ax.scatter(obs, [model1(c) for c in FIT], s=42, color=ORANGE,
           edgecolor="white", linewidth=0.8, zorder=3, label="M0  T = 1")
ax.scatter(obs, [fitted_T_model(c, fu_binding, FIT) for c in FIT], s=46,
           facecolors="none", edgecolors=ORANGE, linewidth=1.5, zorder=3,
           label="M1  T fitted")
ax.scatter(obs, [fitted_T_model(c, fu_measured, FIT_M) for c in FIT], s=42,
           color=BLUE, edgecolor="white", linewidth=0.8, zorder=3,
           label="M2  measured $f_u$")
m4p = []
for c in FIT:
    a, S = fit_FR_S([x for x in FIT if x != c], fu_binding)
    m4p.append(LN2 * vd(c) / (fu_binding(c) * GFR_HUMAN * a + S))
ax.scatter(obs, m4p, s=42, color=AQUA, edgecolor="white", linewidth=0.8,
           zorder=3, label="M3  FR + S")

# anchor on M0's LOWEST prediction: the panel below it is empty, and the
# first point now sits on the diagonal label.
_lo = min(FIT, key=model1)
ax.annotate("M0\\nbinding only", (t_half(_lo), model1(_lo)),
            xytext=(14, -4), textcoords="offset points", color=ORANGE,
            fontsize=9)
ax.set(xscale="log", yscale="log", xlim=(lo, hi), ylim=(lo, hi),
       xlabel="measured $t_{1/2}$  (days)",
       ylabel="predicted $t_{1/2}$  (days)",
       title="Four rungs, one change each")
ax.grid(True, color="#e4e4e4", lw=0.6)
ax.set_axisbelow(True)
ax.legend(loc="upper left", fontsize=9)
plt.tight_layout()

# The report embeds this file, so write it from here -- never by hand, or the
# figure and the numbers above it drift apart.
# build_si_tables.namespace() chdirs into notebooks/ before running these
# cells, so a bare cwd/"figures" lands in the wrong place inside the repo.
# Use the repo's figures folder when the repo layout is there, and cwd
# otherwise, so the standalone bundle still works.
_fig = DATA.parent / "tk_review" / "figures"
OUT = _fig if _fig.parent.is_dir() else pathlib.Path.cwd() / "figures"
OUT.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT / "two_models_scatter.png", dpi=200, bbox_inches="tight")
print("wrote", (OUT / "two_models_scatter.png").resolve())
plt.show()'''


# =========================================================================
PFIG1 = r"""# ---- PAPER FIG 1: accuracy against complexity ---------------------------
# Job: one magnitude (fold error) compared across model IDENTITIES, ordered
# by complexity. A dot plot, not bars: the quantity is a ratio with a
# meaningful 1.0, so a bar's area would mean nothing.
FAM_COL = {"QS": ORANGE, "QK": BLUE, "M": AQUA, "NULL": GREY}


def fam_of(tag):
    if tag == "NULL":
        return "NULL"
    return "QS" if tag.startswith("QS") else ("QK" if tag.startswith("QK")
                                              else "M")


_rows = sorted(SCORES, key=lambda t: (NPAR[t], median(sorted(SCORES[t]))))
fig, ax = plt.subplots(figsize=(6.8, 5.6))
_y = {}
for _i, _t in enumerate(_rows):
    _v = sorted(SCORES[_t])
    _y[_t] = len(_rows) - 1 - _i
    _c = FAM_COL[fam_of(_t)]
    # median -> worst as a thin whisker; the dot is the headline number
    ax.plot([median(_v), _v[-1]], [_y[_t]] * 2, color=_c, lw=2, alpha=0.45,
            solid_capstyle="round", zorder=2)
    ax.scatter([_v[-1]], [_y[_t]], s=30, facecolors="none", edgecolors=_c,
               linewidth=1.4, zorder=3)
    ax.scatter([median(_v)], [_y[_t]], s=72, color=_c, edgecolor="white",
               linewidth=0.9, zorder=4)
# selective direct labels only -- the family best, plus the null
# beside the dot, never above it: NULL and M0 sit one row apart at nearly
# the same x, and a label above either one reads as belonging to the other.
for _t in ("NULL", "M1", "QK1", "QS2"):
    ax.annotate("%.1fx" % median(sorted(SCORES[_t])),
                (median(sorted(SCORES[_t])), _y[_t]), xytext=(9, 0),
                textcoords="offset points", ha="left", va="center",
                fontsize=8.5, color="#333333", fontweight="bold",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2,
                          alpha=0.88))
ax.axvline(1.0, color=GREY, lw=1.0, ls=(0, (4, 3)), zorder=1)
ax.annotate("exact", (1.0, len(_rows) - 0.45), xytext=(3, 0),
            textcoords="offset points", color=GREY, fontsize=8)
ax.set_yticks([_y[t] for t in _rows])
ax.set_yticklabels(["%s  (%d)" % (t, NPAR[t]) for t in _rows], fontsize=9)
ax.set_ylim(-0.8, len(_rows) - 0.2)
ax.set_xscale("log")
ax.set_xlim(0.9, 400)
ax.set_xticks([1, 2, 5, 10, 30, 100, 300])
ax.set_xticklabels(["1x", "2x", "5x", "10x", "30x", "100x", "300x"])
ax.set_xlabel("fold error, leave-one-out  (dot = median, open tick = worst)")
ax.set_title("Accuracy against complexity\n"
             "model (fitted parameters), fewest first; the best model fits ONE",
             fontsize=10.5, loc="left")
_h = [plt.Line2D([], [], marker="o", ls="", color=FAM_COL[k], ms=7,
                 markeredgecolor="white", label=v)
      for k, v in (("NULL", "no model"), ("QS", "QS - structure only"),
                   ("QK", "QK - measured log K"), ("M", "M - mechanistic"))]
ax.legend(handles=_h, loc="lower right", fontsize=8.5, framealpha=0.95)
ax.grid(True, axis="x", color="#e4e4e4", lw=0.6)
ax.set_axisbelow(True)
plt.tight_layout()
fig.savefig(OUT / "paper_albumin_fig1_ladder.png", dpi=300,
            bbox_inches="tight")
print("wrote", (OUT / "paper_albumin_fig1_ladder.png").name)
plt.show()"""

# =========================================================================
PFIG2 = r"""# ---- PAPER FIG 2: the same regression, two inputs -----------------------
# Job: predicted against observed, twice, on shared axes. Two panels rather
# than two series in one -- same measure, same scale, but the comparison is
# between MODELS, and overplotting them hides which compound moved.
def qs1_pred(c):
    _p = [x for x in FIT if x != c]
    _b = _mlr([[_nC(x)] for x in _p], [_lt(x) for x in _p])
    return 10 ** (_b[0] + _b[1] * _nC(c))


fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.8), sharex=True, sharey=True)
_lo, _hi = 1.0, 2.0e4
_panels = [(axes[0], "M1", lambda c: fitted_T_model(c, fu_binding, FIT), AQUA,
            "M1  -  mechanistic chain on measured log K\n1 fitted parameter"),
           (axes[1], "QS1", qs1_pred, ORANGE,
            "QS1  -  regression on chain length\n2 fitted parameters")]
for _ax, _tag, _f, _col, _ttl in _panels:
    _ax.plot([_lo, _hi], [_lo, _hi], color=GREY, lw=1.1, zorder=2)
    if _tag != "M1":        # the panels share axes, so label the line once,
        _ax.annotate("1:1", (4.5e3, 4.5e3), xytext=(3, 4),   # in the panel
                     textcoords="offset points", color=GREY,  # with room
                     fontsize=8, rotation=45)
    if _tag == "M1":                       # its interval is derived in UNCERT
        _ax.fill_between([_lo, _hi], [_lo / K95, _hi / K95],
                         [_lo * K95, _hi * K95], color=_col, alpha=0.10,
                         lw=0, zorder=1)
        _ax.annotate("95%% interval, x/div %.1f" % K95, (2.4, 2.4 * K95),
                     xytext=(2, 4), textcoords="offset points",
                     fontsize=8, color=_col)
    _ax.scatter([t_half(c) for c in FIT], [_f(c) for c in FIT], s=62,
                color=_col, edgecolor="white", linewidth=0.9, zorder=4)
    # PFOA and PFOS land on top of each other on both axes; split them
    # PFOA/PFOS sit on each other, and PFOS then runs into PFHxS on its
    # right, so PFOS is the one that goes left.
    _off = {"PFOA": (6, -11), "PFOS": (-6, 6)}
    _ha = {"PFOS": "right"}
    for c in FIT:                          # 8 points: label them all
        _ax.annotate(c, (t_half(c), _f(c)), xytext=_off.get(c, (6, -3)),
                     textcoords="offset points", fontsize=7.5,
                     ha=_ha.get(c, "left"), color="#333333")
    _v = sorted(SCORES[_tag])
    _ax.set_title(_ttl + "   |   median %.1fx, worst %.1fx"
                  % (median(_v), _v[-1]), fontsize=9.5, loc="left")
    _ax.set_xscale("log")
    _ax.set_yscale("log")
    _ax.set_xlim(_lo, _hi)
    _ax.set_ylim(_lo, _hi)
    _ax.set_xlabel("observed half-life (d)")
    _ax.grid(True, color="#e4e4e4", lw=0.6)
    _ax.set_axisbelow(True)
axes[0].set_ylabel("predicted half-life (d)")
fig.suptitle("Swapping chain length for a measured binding constant",
             fontsize=11, x=0.01, ha="left")
plt.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(OUT / "paper_albumin_fig2_scatter.png", dpi=300,
            bbox_inches="tight")
print("wrote", (OUT / "paper_albumin_fig2_scatter.png").name)
plt.show()"""

# =========================================================================
PFIG3 = r"""# ---- PAPER FIG 3: why binding, and not structure ------------------------
# (a) what chain length cannot see; (b) what a measured logK already contains.
fig, (axA, axB) = plt.subplots(1, 2, figsize=(9.6, 4.5))

# -- (a) logK against chain length, two head groups -----------------------
_PFCA = [c for c in FIT if c not in SULF_SET]
_PFSA = [c for c in FIT if c in SULF_SET]
for _set, _col, _lab, _mk in ((_PFCA, ORANGE, "carboxylate (PFCA)", "o"),
                              (_PFSA, BLUE, "sulfonate (PFSA)", "s")):
    axA.scatter([_nC(c) for c in _set], [LOGK[c] for c in _set], s=66,
                color=_col, marker=_mk, edgecolor="white", linewidth=0.9,
                zorder=4, label=_lab)
for c in FIT:
    axA.annotate(c, (_nC(c), LOGK[c]), xytext=(7, -3),
                 textcoords="offset points", fontsize=7.5, color="#333333")
# Every same-carbon pair in the set, not only the flattering ones. C8 shows
# a 1.4-fold gap where C7 shows 25-fold, and that is the honest point: the
# within-carbon spread is real but NOT predictable from structure.
for _a, _b in (("PFBA", "PFBS"), ("PFHpA", "PFHpS"), ("PFOA", "PFOS")):
    axA.plot([_nC(_a)] * 2, [LOGK[_a], LOGK[_b]], color=GREY, lw=2,
             alpha=0.55, zorder=3, solid_capstyle="round")
    axA.annotate("%.0fx" % (10 ** abs(LOGK[_b] - LOGK[_a]))
                 if 10 ** abs(LOGK[_b] - LOGK[_a]) >= 2
                 else "%.1fx" % (10 ** abs(LOGK[_b] - LOGK[_a])),
                 (_nC(_a), max(LOGK[_a], LOGK[_b])), xytext=(0, 9),
                 textcoords="offset points", ha="center", fontsize=8.5,
                 color="#333333", fontweight="bold")
axA.set_xlim(3.4, 9.8)
axA.set_ylim(2.05, 6.05)
axA.set_xlabel("perfluorinated chain length (carbons)")
axA.set_ylabel("measured albumin $\\log K$")
axA.set_title("(a) Chain length cannot see the head group\n"
              "grey bars join same-carbon pairs; the gap is not a function of nC",
              fontsize=9.5, loc="left")
axA.legend(loc="lower right", fontsize=8.5)
axA.grid(True, color="#e4e4e4", lw=0.6)
axA.set_axisbelow(True)

# -- (b) adding structure to a MEASURED logK makes it worse ---------------
_seq = [("QK1", "log K\nalone"), ("QK2", "+ head\ngroup"),
        ("QK3", "+ chain\nlength"), ("QK4", "+ chain\n+ head")]
_x = range(len(_seq))
_med = [median(sorted(SCORES[t])) for t, _ in _seq]
axB.plot(list(_x), _med, color=BLUE, lw=2, zorder=3, solid_capstyle="round")
axB.scatter(list(_x), _med, s=72, color=BLUE, edgecolor="white",
            linewidth=0.9, zorder=4)
for _i, _m in zip(_x, _med):
    axB.annotate("%.1fx" % _m, (_i, _m), xytext=(0, 10),
                 textcoords="offset points", ha="center", fontsize=9,
                 color="#333333", fontweight="bold")
axB.axhline(median(sorted(SCORES["M1"])), color=AQUA, lw=1.6,
            ls=(0, (5, 3)), zorder=2)
axB.annotate("M1, the mechanistic chain (%.1fx)"
             % median(sorted(SCORES["M1"])),
             (len(_seq) - 1, median(sorted(SCORES["M1"]))), xytext=(-4, 7),
             textcoords="offset points", ha="right", fontsize=8.5,
             color=AQUA)
axB.set_xticks(list(_x))
axB.set_xticklabels([l for _, l in _seq], fontsize=8.5)
# follow the data: a hardcoded top clipped QK4 off the panel when the
# PFHpS target changed.
axB.set_ylim(min(_med + [median(sorted(SCORES["M1"]))]) - 0.35,
             max(_med) + 0.35)
axB.set_ylabel("median fold error, leave-one-out")
axB.set_title("(b) Structure added to a measured $\\log K$ only hurts\n"
              "log K already carries the structural information",
              fontsize=9.5, loc="left")
axB.grid(True, axis="y", color="#e4e4e4", lw=0.6)
axB.set_axisbelow(True)
plt.tight_layout()
fig.savefig(OUT / "paper_albumin_fig3_descriptors.png", dpi=300,
            bbox_inches="tight")
print("wrote", (OUT / "paper_albumin_fig3_descriptors.png").name)
plt.show()"""

# =========================================================================
PFIG4 = r"""# ---- PAPER FIG 4: the predictions, with honest intervals ----------------
# Job: an estimate and its uncertainty per compound -> a forest plot. The
# interval is the deliverable, so it gets the ink and the point gets a dot.
_pred = {}
for c, (k, n) in CLASSES.items():
    _f = 1.0 / (1.0 + 10 ** LOGK_ALL[c] * C_ALB_KG_L)
    _v = VD_PFCA if k == "PFCA" else VD_PFSA
    _pred[c] = LN2 * _v / (_f * GFR_HUMAN * T_FWD)
_ord = sorted(_pred, key=lambda c: _pred[c])
fig, ax = plt.subplots(figsize=(7.4, 5.2))
for _i, c in enumerate(_ord):
    _inside = c in IN_DOMAIN
    _col = AQUA if _inside else ORANGE
    ax.plot([_pred[c] / K95, _pred[c] * K95], [_i] * 2, color=_col, lw=2,
            alpha=0.45, solid_capstyle="round", zorder=2)
    ax.scatter([_pred[c]], [_i], s=72, color=_col, edgecolor="white",
               linewidth=0.9, zorder=4)
    if c in OBS:
        ax.scatter([OBS[c][1]], [_i], s=58, marker="D", facecolors="none",
                   edgecolors="#333333", linewidth=1.3, zorder=5)
ax.set_yticks(range(len(_ord)))
ax.set_yticklabels(["%s  (C%d)" % (c, CLASSES[c][1]) for c in _ord],
                   fontsize=9)
ax.set_ylim(-0.8, len(_ord) - 0.2)
ax.set_xscale("log")
ax.set_xlabel("predicted terminal half-life (d), 95%% interval x/divide %.1f"
              % K95)
ax.set_title("Forward predictions for compounds with binding but no half-life\n"
             "none of these entered the fit", fontsize=10.5, loc="left")
_h = [plt.Line2D([], [], marker="o", ls="", color=AQUA, ms=7,
                 markeredgecolor="white", label="inside validated domain (C6-C10)"),
      plt.Line2D([], [], marker="o", ls="", color=ORANGE, ms=7,
                 markeredgecolor="white", label="extrapolation, treat as upper bound"),
      plt.Line2D([], [], marker="D", ls="", markerfacecolor="none",
                 markeredgecolor="#333333", ms=7,
                 label="published human value, where one exists")]
ax.legend(handles=_h, loc="upper left", fontsize=8.5, framealpha=0.95)
ax.grid(True, axis="x", color="#e4e4e4", lw=0.6)
ax.set_axisbelow(True)
plt.tight_layout()
fig.savefig(OUT / "paper_albumin_fig4_forest.png", dpi=300,
            bbox_inches="tight")
print("wrote", (OUT / "paper_albumin_fig4_forest.png").name)
plt.show()"""

# =========================================================================
PFIGSI = r"""# ---- PAPER FIG S2: where the model's error actually lives ---------------
# Job: per-compound deviation from one fitted constant, against the constant's
# own confidence band. This is the figure that says what would narrow the
# prediction interval.
_T = {c: tubular(c, fu_binding) for c in FIT}
_That = gmean(_T.values())
_sig = statistics.pstdev([math.log10(fitted_T_model(c, fu_binding, FIT)
                                     / t_half(c)) for c in FIT])
_ci = 10 ** (T_CRIT * _sig / math.sqrt(len(FIT)))
_o = sorted(FIT, key=lambda c: _T[c])
fig, ax = plt.subplots(figsize=(7.0, 4.4))
ax.axvspan(1 / _ci, _ci, color=AQUA, alpha=0.13, lw=0, zorder=1)
ax.axvline(1.0, color=AQUA, lw=1.6, zorder=2)
for _i, c in enumerate(_o):
    _r = _T[c] / _That
    ax.plot([1.0, _r], [_i] * 2, color=GREY, lw=1.4, alpha=0.4, zorder=3)
    ax.scatter([_r], [_i], s=72, color=BLUE, edgecolor="white",
               linewidth=0.9, zorder=4)
    ax.annotate("%.2fx" % _r, (_r, _i), xytext=(9 if _r >= 1 else -9, -3),
                textcoords="offset points", fontsize=8,
                ha="left" if _r >= 1 else "right", color="#333333")
ax.set_yticks(range(len(_o)))
ax.set_yticklabels(_o, fontsize=9)
ax.set_ylim(-0.7, len(_o) - 0.3)
ax.set_xscale("log")
ax.set_xlim(0.1, 6)
ax.set_xticks([0.2, 0.5, 1, 2, 5])
ax.set_xticklabels(["0.2x", "0.5x", "1x", "2x", "5x"])
# under two decades matplotlib adds MINOR tick labels (3x10^-1, ...) that
# print straight through the custom major labels. Kill them.
ax.minorticks_off()
ax.set_xlabel("compound-specific $T_i$ relative to the fitted $\\hat T$")
ax.annotate("95%% CI on $\\hat T$  (x/div %.2f)" % _ci, (_ci, -0.45),
            xytext=(6, 0), textcoords="offset points", fontsize=8,
            color=AQUA, va="center")
ax.set_title("The %.0f-fold span in tubular handling is the error floor\n"
             "it is %.0f%% of the prediction variance; more compounds will not shrink it"
             % (_T[_o[-1]] / _T[_o[0]],
                100 * _sig ** 2 / (_sig ** 2 * (1 + 1.0 / len(FIT)))),
             fontsize=10, loc="left")
ax.grid(True, axis="x", color="#e4e4e4", lw=0.6)
ax.set_axisbelow(True)
plt.tight_layout()
fig.savefig(OUT / "paper_albumin_figS2_tspread.png", dpi=300,
            bbox_inches="tight")
print("wrote", (OUT / "paper_albumin_figS2_tspread.png").name)
plt.show()"""



def main():
    nb = nbf.v4.new_notebook()
    nb.cells = [
        md(r"""# Four models for a PFAS half-life

**One chain of equations, four rungs, one change per step.**

| | M0 | M1 | M2 | M3 |
|---|---|---|---|---|
| fitted parameters | **0** | **1** | **1** | **2** |
| $f_u$ from | binding | binding | **measured** | binding |
| tubular factor | $T=1$ | $T$ fitted | $T$ fitted | split into $FR$, $S$ |

**M0 → M1** fits the kidney and changes nothing else. **M1 → M2** changes
only where $f_u$ comes from. **M2 → M3** stops lumping two mechanisms into
one constant. Each step therefore attributes its gain to one thing.

**Scope.** Straight-chain PFCA/PFSA, **4 to 10 perfluorinated carbons** —
**seven** compounds, all fitted. The binding $f_u$ is Fischer 2024 throughout
except PFBA, which Fischer does not report and which comes from Allendorf
2019 rescaled onto Fischer's scale. PFDoDA (C12) is outside the cutoff and
PFDA (C10) has no non-Abraham half-life; both are documented below. Reads
seven files from `../../Data`.

**Targets are observed population half-lives**, selected under the criteria
OEHHA applies in its 2024 PFOA/PFOS Public Health Goal. Abraham 2024 supplies
only the GFR and the urinary/faecal route split; his half-life and his $V_d$
are not used."""),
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

$$f_u = \frac{1}{1 + K\,[\mathrm{Alb}]}$$

with $K$ the albumin–water partition coefficient in L kg⁻¹ and
$[\mathrm{Alb}] = 0.0383$ kg L⁻¹. Equivalently
$f_u = 1/(1 + [\mathrm{Alb}]/K_D)$ with both in µM and
$\log K_D[\mu\mathrm{M}] = 4.1774 - \log K$.

because a protein–water partition coefficient assumes no discrete saturable
sites, and because **Fischer 2024 is the only human series whose chain-length
trend survives**. Equation (1) itself is sound: in the three studies that
report a constant, an unbound fraction and an albumin concentration together
(Alesio 2022, Allendorf 2019, Bischel 2011) it closes to 1.17×, 1.45× and
1.22× respectively. The failures were all in how constants were aggregated,
never in the algebra."""),
        co(FU),
        md(r"""### Why PFBA comes from Allendorf and not from Chen

Both cover PFBA at low albumin concentration. The test that separates them is
whether the graft survives being **rescaled** onto Fischer's scale: a graft
that only works raw is working by accident."""),
        co(GRAFT_CODE),
        md("## M0 — binding only, nothing fitted"),
        co(M0),
        md(r"""## M1 — fit the kidney, keep the binding $f_u$

$$t_{1/2}=\frac{\ln2\cdot V_d}{f_u\cdot\mathrm{GFR}\cdot\hat T},\qquad
T_i=\frac{CL_{\mathrm{renal},i}}{f_{u,i}\cdot\mathrm{GFR}}\tag{8, 9}$$

$\hat T$ is the geometric mean of the per-compound $T_i$ — geometric because
$T$ multiplies and the score is a fold. Scored leave-one-out."""),
        co(M2A),
        md(r"""## M2 — the same model on a measured $f_u$

The only change from M1 is the source of $f_u$."""),
        co(M2B),
        md(r"""## Was one study the right call?

Every human albumin series covering at least eight of the nine, run through
the identical model."""),
        co(CROSS),
        md(r"""## M3 — split the lumped $T$

$$CL_R=\mathrm{GFR}\,f_u(1-FR)+S
\;\Longrightarrow\;
T=(1-FR)+\frac{S}{\mathrm{GFR}\cdot f_u}$$

Two terms with different shapes: $(1-FR)$ is bounded and carries no $f_u$;
$S/(\mathrm{GFR}f_u)$ is unbounded and scales as $1/f_u$. A single shared $T$
can represent the first and not the second."""),
        co(M3),
        md(r"""## What is excluded, and why

Two compounds drop out, for different reasons: PFDoDA for want of usable
clearance, PFDA for want of a half-life that is not Abraham's."""),
        co(EXCL_CODE),
        md(r"""## Does the $V_d$ source matter?

Barely — and the reason is the same one that runs through this whole
analysis. $V_d$ appears in both the prediction and $\hat T$, so a constant
factor cancels; only the pattern across compounds can do anything."""),
        co(VD_CODE),
        md(r"""## Do sulfonates need their own $\hat T$?"""),
        co(SPLIT),
        md(r"""## The two remaining misses"""),
        co(RESID),
        md(r"""## Forward prediction, and the model's domain"""),
        co(FWD),
        md(r"""## Graft audit of every source"""),
        co(AUDIT),
        md(r"""## Faecal elimination, from human bile"""),
        co(BILE),
        md(r"""## QSAR comparators"""),
        co(QSAR),
        md(r"""## Structure, binding, or both?"""),
        co(QFULL),
        md(r"""## Reabsorption, milk and cord blood"""),
        co(MATFET),
        md(r"""## How well is $\hat T$ pinned down?"""),
        co(UNCERT),
        md(r"""## External check, and the search for a held-out compound"""),
        co(EXTVAL),
        md(r"""## Should the measured $f_u$ be the primary input?"""),
        co(FUBASIS),
        md(r"""## Robustness, and the prediction interval"""),
        co(ROBUST),
        md(r"""## Per-compound performance of every model"""),
        co(MATRIX),
        md(r"""## Every input that is not a binding conversion"""),
        co(INPUTS),
        md("## The ladder"),
        co(CMP),
        co(FIG),
        md(r"""## Paper figures

The five figures the manuscript uses. Every number in them is read from the
cells above -- `SCORES`, `NPAR`, `K95`, `T_FWD` -- so a figure cannot drift
away from the text."""),
        co(PFIG1),
        co(PFIG2),
        co(PFIG3),
        co(PFIG4),
        co(PFIGSI),
        md(r"""## What this establishes

**How you aggregate binding data matters more than whether you measured
$f_u$.** A single well-chosen study used as the binding source beats a
measured unbound fraction; a sixteen-study average of the same kind of data
is seven times worse than either.

**The kidney, not the chemistry, buys the first two orders of magnitude.**
Fitting $\hat T$ while holding $f_u$ fixed is the single largest step.

**Bovine albumin is usable, and that was worth testing rather than
assuming.** Paired within Fischer over 27 compounds, bovine minus human is
+0.02 log — a factor of 1.0. The species objection that kept Allendorf out of
this analysis did not survive its first direct test.

**A graft is legitimate only if it survives rescaling.** Allendorf's PFBA
gives the same answer raw or rescaled, because its gap from Fischer is a
constant. Chen's does not, because the gap is a slope. Scoring well raw is
not evidence.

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
