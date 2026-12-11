"""Is T a tubular factor, or is it absorbing a non-renal route?

The report's primary reading of T-hat stands: it is the fraction of the
filtered load that escapes reabsorption, and at T-hat around 0.16 that
means roughly five sixths of what the glomerulus filters comes back. This
file does NOT overturn that. It states the competing reading as a bounded
hypothesis and prices it, because four independent human datasets now bear
on it and three of them were not available when the section was written.

The competing reading: the renal chain carries only a share phi of total
clearance, the rest leaves by the gut, and the fitted T-hat silently
absorbs the difference. Under it the true tubular factor is phi * T-hat.

Writes three blocks into build/:

    ROUTE_EVIDENCE.md    the four lines of evidence, each with its bound
    ROUTE_SPLIT_TABLE.md what adopting Andersson's measured s_i does
    ARGOUL_RECONCILE.md  our T against Argoul 2026's published T

Run from tk_review/ :  python3 -I scripts/build_route_evidence.py
"""
import csv
import math
import pathlib
import statistics
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
BUILD = HERE.parent / "build"
DB = HERE.parent / "db"

# GFR Argoul 2026 assume (O'Flaherty 1981), against this report's value.
GFR_A = 2600.0


def _argoul():
    """Argoul 2026 Table 1, read from db rather than retyped here.

    Returns {compound: (f_u %, total clearance, net reabsorption as % of
    filtration clearance, measured renal clearance or None)} for the rows
    that carry both a clearance and a reabsorption figure. PFBS and PFHxA
    are the only two with a separately reported renal clearance; for the
    rest Argoul assume renal equals total, which is what the last field
    being None means downstream.
    """
    out = {}
    for r in csv.DictReader(open(DB / "argoul2026_reabsorption.csv")):
        if not (r["net_reabs_pct_clfg"] and r["cl_total_mL_kg_d"]):
            continue
        out[r["compound"]] = (float(r["fu_pct"]),
                              float(r["cl_total_mL_kg_d"]),
                              float(r["net_reabs_pct_clfg"]),
                              float(r["cl_renal_mL_kg_d"])
                              if r["cl_renal_mL_kg_d"] else None)
    return out

# Batzella 2024 Table S2, PFOA half-life by eGFR stratum.
EGFR = {"hi": (2.35, 2.29, 2.42, 5129), "lo": (2.44, 2.34, 2.56, 640)}
DGFR = 0.20                       # fractional GFR contrast assumed, >=90 vs <90

# Andersson 2025 (Environ Int 204:109794) Table 2, urinary excretion ratio
# under probenecid, days 4-8.
PROB = {"PFHxS": (0.88, 0.78, 0.99), "PFOS": (0.79, 0.63, 1.00),
        "PFOA": (1.08, 0.9, 1.3)}

# Renal share implied by the PHG bile route, from the report's own
# "Faecal elimination, from human bile" table.
BILE = {"PFOA": 0.34, "PFOS": 0.05}


def _andersson():
    out = {}
    for r in csv.DictReader(open(DB / "andersson2025b_routes_vd.csv")):
        if r["urinary_share"]:
            out[r["compound"]] = float(r["urinary_share"])
    return out


def _papp():
    return {r["compound"]: float(r["papp_1e6_cm_s"])
            for r in csv.DictReader(open(DB / "ryu2024b_permeability.csv"))}


def _pearson(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    sy = math.sqrt(sum((y - my) ** 2 for y in ys))
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / (sx * sy)


def _phi(ratio):
    """Filtration-coupled share implied by an observed half-life ratio."""
    if ratio <= 1.0:
        return None
    return (1 - 1 / ratio) / DGFR


def score(g, urs):
    """Median fold, worst fold, T-hat and sigma for a given urinary share."""
    FIT, LN2, GFR = g["FIT"], g["LN2"], g["GFR_HUMAN"]
    t_half, fu_binding, vd = g["t_half"], g["fu_binding"], g["vd"]
    fold, gmean, median = g["fold"], g["gmean"], g["median"]
    T = {c: LN2 * vd(c) * urs.get(c, 1.0)
            / (t_half(c) * fu_binding(c) * GFR) for c in FIT}
    f, res = [], []
    for c in FIT:
        t = gmean(T[x] for x in FIT if x != c)
        p = LN2 * vd(c) / (fu_binding(c) * GFR * t)
        f.append(fold(p, t_half(c)))
        res.append(math.log10(p / t_half(c)))
    return (median(sorted(f)), max(f), gmean(T.values()),
            statistics.pstdev(res), T)


def main():
    from build_si_tables import namespace
    g = namespace()
    FIT, LN2, GFR = g["FIT"], g["LN2"], g["GFR_HUMAN"]
    t_half, fu_binding, vd = g["t_half"], g["fu_binding"], g["vd"]
    URS0 = dict(g["URINARY_SHARE"])
    That = g["That"]
    AND = _andersson()
    ARGOUL = {c: v for c, v in _argoul().items() if c in FIT}
    BUILD.mkdir(exist_ok=True)

    # ---------------- 1. the four lines of evidence --------------------
    L = ["# Is $T$ tubular? Four human datasets, and a bounded hypothesis\n",
         "The reading used throughout this report is the direct one: "
         "$T_i$ is the fraction of the filtered load that escapes "
         "reabsorption, and $\\hat T = %.4f$ says that about %.0f%% of "
         "what the glomerulus filters is returned to the blood. That "
         "reading is retained. What follows prices a competing one, "
         "because four human datasets bear on it and none of them is "
         "decisive alone.\n"
         % (That, 100 * (1 - That)),
         "**The competing reading.** Suppose only a share $\\phi$ of total "
         "clearance is coupled to glomerular filtration and the rest "
         "leaves by the gut. The chain still fits, because $\\hat T$ is "
         "whatever makes $f_u\\,\\mathrm{GFR}\\,\\hat T$ equal the total "
         "clearance; it simply is no longer a tubular quantity. The true "
         "tubular factor would be $\\phi\\hat T$, and at $\\phi$ of a "
         "fifth that is %.3f rather than %.3f.\n"
         % (0.2 * That, That),
         "Each line below is reported with the bound it actually "
         "supports, not the point estimate it suggests.\n"]

    # -- (a) eGFR stratification
    hi, lo = EGFR["hi"], EGFR["lo"]
    r_pt, r_hi, r_lo = lo[0] / hi[0], lo[2] / hi[1], lo[1] / hi[2]
    L += ["### (a) Halving kidney function barely moves the half-life\n",
          "The chain makes $t_{1/2}$ inversely proportional to GFR at "
          "fixed $V_d$, $f_u$ and $T$. Batzella 2024 stratifies 5,769 "
          "Veneto residents by eGFR, which tests that proportionality "
          "directly.\n",
          "| eGFR stratum | $n$ | PFOA $t_{1/2}$ (y) |",
          "|---|---|---|",
          "| $\\geq 90$ | %d | %.2f (%.2f, %.2f) |" % (hi[3], hi[0], hi[1],
                                                       hi[2]),
          "| $< 90$ | %d | %.2f (%.2f, %.2f) |" % (lo[3], lo[0], lo[1],
                                                   lo[2]),
          "",
          "The observed ratio is %.3f. At a %.0f%% GFR contrast the chain "
          "predicts %.3f. Reading it as a mixture, $t_{1/2}$ ratio "
          "$= 1/(1-\\Delta G\\,\\phi)$, gives $\\phi = %.2f$ at the point "
          "estimate and $\\phi \\leq %.2f$ at the upper confidence limit; "
          "the lower limit is consistent with no GFR coupling at all.\n"
          % (r_pt, 100 * DGFR, 1 / (1 - DGFR), _phi(r_pt) or 0.0,
             _phi(r_hi) or 0.0),
          "**What it supports.** A bound, not an estimate: Batzella's own "
          "$p$ for the eGFR interaction is 0.112, and the GFR contrast "
          "between the strata is assumed rather than measured. It is "
          "evidence against $\\phi = 1$, which is what the renal-only "
          "chain assumes, and nothing sharper.\n"]

    # -- (b) probenecid
    L += ["### (b) Blocking every OAT barely moves the urine\n",
          "Probenecid inhibits the secretory OATs (1 and 3) and the "
          "reabsorptive ones (OAT4, URAT1) together. Andersson 2025's "
          "crossover trial measured urinary excretion with and without "
          "it.\n",
          "| | urinary excretion ratio, days 4–8 |", "|---|---|"]
    for c in ("PFHxS", "PFOS", "PFOA"):
        v, a, b = PROB[c]
        L.append("| %s | %.2f (%.2f, %.2f) |" % (c, v, a, b))
    L += ["",
          "Blocking the entire OAT system changes urinary excretion by "
          "%.0f–%.0f%% for the two sulfonates and not at all for PFOA. "
          "This is the human counterpart of M3's result that the fitted "
          "secretion term goes to zero.\n"
          % (min(100 * (1 - PROB[c][0]) for c in ("PFOS", "PFHxS")),
             max(100 * (1 - PROB[c][0]) for c in ("PFOS", "PFHxS"))),
          "**What it supports.** That OAT-mediated secretion is a minor "
          "net contributor to urinary excretion. $n$ is 12, and the "
          "design cannot separate secretion from reabsorption — a null "
          "is also consistent with the two cancelling.\n"]

    # -- (c) permeability
    P = _papp()
    cov = [c for c in FIT if c in P]
    lp = [math.log10(P[c]) for c in cov]
    lT = [math.log10(g["T"][c]) for c in cov]
    sul = [c for c in cov if c.endswith("S")]
    car = [c for c in cov if c.endswith("A")]
    sp = lambda s, d: max(d[c] for c in s) / min(d[c] for c in s)
    L += ["### (c) Reabsorption does not track passive permeability\n",
          "If the returning flux were passive diffusion, $T_i$ would fall "
          "as permeability rises. Ryu 2024b measured $P_{app}$ in MDCKII "
          "monolayers for 14 PFAS, covering %d of the %d fitted "
          "compounds, over a %.1f-fold span against $T_i$'s %.1f-fold — "
          "a well matched descriptor.\n"
          % (len(cov), len(FIT), sp(cov, P), sp(cov, g["T"])),
          "Overall $r(\\log T_i, \\log P_{app}) = %+.3f$: the right sign, "
          "but it survives neither control. Split by head group:\n"
          % _pearson(lT, lp),
          "| series | $P_{app}$ span | $T_i$ span |", "|---|---|---|",
          "| sulfonates (%s) | %.1f× | **%.2f×** |"
          % (", ".join(sul), sp(sul, P), sp(sul, g["T"])),
          "| carboxylates (%s) | %.1f× | %.1f× |"
          % (", ".join(car), sp(car, P), sp(car, g["T"])),
          "",
          "PFBS and PFOS differ %.1f-fold in permeability and %.0f%% in "
          "$T_i$. Within either homologous series the relationship is "
          "absent; the overall correlation is manufactured by the gap "
          "between the two series.\n"
          % (P["PFOS"] / P["PFBS"],
             100 * abs(g["T"]["PFOS"] / g["T"]["PFBS"] - 1)),
          "**What it supports.** That whatever sets $T_i$, it is not "
          "passive membrane permeability. This is the one line here that "
          "argues the returning flux is carrier-mediated rather than "
          "that it is small.\n"]

    # -- (d) measured route split
    L += ["### (d) The route split, measured rather than assumed\n",
          "The urinary shares used in this report come from Abraham "
          "2024, where urinary clearance was *not detected* for the "
          "long-chain compounds, so $s_i$ is computed as total minus "
          "faecal — a residual, and therefore an upper bound. Andersson "
          "2025 (*Environ Res* 285:122487) measured both routes directly "
          "in 147 people.\n",
          "| | $s_i$ here (upper bound) | Andersson, measured |",
          "|---|---|---|"]
    for c in ("PFOA", "PFOS"):
        a = AND.get("L-PFOS" if c == "PFOS" else c)
        L.append("| %s | %.3f | **%.3f** |" % (c, URS0.get(c, 1.0), a))
    L += ["",
          "Both measurements sit below the bound, as they must. PFOS is "
          "the striking one: the model carries no route datum for it at "
          "all, so it defaults to $s = 1$, and the measurement is "
          "%.1f-fold lower. A default was doing real work.\n"
          % (1.0 / AND["L-PFOS"]),
          "It also adjudicates a disagreement this analysis could not "
          "previously settle. Two indirect routes to the same quantity "
          "exist — the residual (total minus faecal) and a bile-flux "
          "calculation from measured bile:serum ratios — and they "
          "differ %.0f-fold on PFOS:\n"
          % (1.0 / BILE["PFOS"]),
          "| | residual (Abraham / default) | bile route (PHG) | "
          "**measured (Andersson)** |", "|---|---|---|---|"]
    for c in ("PFOA", "PFOS"):
        a = AND.get("L-PFOS" if c == "PFOS" else c)
        L.append("| %s renal share | %.0f%% | %.0f%% | **%.0f%%** |"
                 % (c, 100 * URS0.get(c, 1.0), 100 * BILE[c], 100 * a))
    L += ["",
          "The measurement lands between the two for both compounds — "
          "nearer the bile route for PFOS, nearer the residual for "
          "PFOA. The bile calculation put PFOS at %.0f%% renal; the "
          "measured value is %.0f%%, %.0f-fold higher. The qualitative "
          "claim survives intact either way: most of PFOS leaves by the "
          "gut.\n"
          % (100 * BILE["PFOS"], 100 * AND["L-PFOS"],
             AND["L-PFOS"] / BILE["PFOS"]),
          "**What it supports.** Directly, that PFOS leaves mostly by "
          "the gut: %.0f%% of its elimination is faecal against PFOA's "
          "%.0f%%. Coverage is two compounds of nine, from one cohort, "
          "on spot rather than 24-hour samples — the authors flag that "
          "this may underestimate daily elimination.\n"
          % (100 * (1 - AND["L-PFOS"]), 100 * (1 - AND["PFOA"]))]

    # -- how independent are the four, really?
    L += ["### How independent are these four?\n",
          "Not as independent as four datasets sounds, and the "
          "convergence should be discounted accordingly.\n",
          "**(b) and (d) are the same cohort and the same group.** Both "
          "are Ronneby. The observational route-split study drew 147 "
          "people from the Ronneby Biomarker cohort; the intervention "
          "trial sent invitation letters to 20–45 year olds who had "
          "attended *that same cohort* or the Ronneby COVID-19 "
          "vaccination cohort, so its 12 participants are drawn from "
          "the same frame and some are likely the same people. The two "
          "papers share a first author and most of their authorship, "
          "appeared the same year, and rest on one exposure source — "
          "firefighting foam in one Swedish municipality's drinking "
          "water. They are two measurements on one population, not two "
          "populations agreeing.\n",
          "That leaves **two genuinely independent lines**: Batzella's "
          "Veneto cohort, which is a different country, a different "
          "exposure route and a different group, and Ryu's in vitro "
          "permeability, which is not a human study at all. Each is "
          "individually weak — one null at $p = 0.112$, one negative "
          "correlation that dies under control.\n",
          "So the honest summary is two weak independent lines plus one "
          "well-measured population studied twice. That is enough to "
          "say the renal-only chain's $\\phi = 1$ is unlikely; it is "
          "not enough to replace $\\hat T$'s tubular reading, which is "
          "why this section prices the alternative rather than adopting "
          "it.\n"]

    (BUILD / "ROUTE_EVIDENCE.md").write_text("\n".join(L) + "\n")

    # ---------------- 2. what adopting the split does ------------------
    rows = [("as used: Abraham residual (upper bound)", URS0),
            ("+ Andersson PFOS %.3f" % AND["L-PFOS"],
             dict(URS0, PFOS=AND["L-PFOS"])),
            ("+ Andersson PFOA %.3f" % AND["PFOA"],
             dict(URS0, PFOA=AND["PFOA"])),
            ("+ Andersson both", dict(URS0, PFOA=AND["PFOA"],
                                      PFOS=AND["L-PFOS"])),
            ("all-urinary $s_i = 1$ (the naive default)",
             {c: 1.0 for c in FIT})]
    M = ["# Adopting the measured route split\n",
         "$T_i$ is linear in $s_i$, so a measured share moves the "
         "compound's own $T_i$ and, through $\\hat T$, every other "
         "compound's prediction. The swap is not a free improvement.\n",
         "| urinary share used | median | worst | $\\hat T$ | $\\sigma$ |",
         "|---|---|---|---|---|"]
    out = {}
    for lab, urs in rows:
        md, wr, th, sg, T = score(g, urs)
        out[lab] = (md, wr, th, sg)
        M.append("| %s | %.2f× | %.2f× | %.4f | %.4f |"
                 % (lab, md, wr, th, sg))
    base = out[rows[0][0]]
    both = out[rows[3][0]]
    naive = out[rows[4][0]]
    M += ["",
          "**The measured split is a trade, not a win.** It improves the "
          "typical compound from %.2f× to %.2f× and worsens the hardest "
          "from %.2f× to %.2f×, leaving $\\sigma$ — and so the prediction "
          "interval — essentially where it was (%.4f against %.4f). The "
          "naive $s_i = 1$ has the best tail of the three and the worst "
          "median.\n"
          % (base[0], both[0], base[1], both[1], both[3], base[3]),
          "There is also a provenance objection to the middle rows: "
          "mixing Andersson's two measured shares with Abraham's "
          "residuals puts two cohorts and two methods in one vector, "
          "which is the kind of silent blend this project exists to "
          "catch. The honest options are all-Abraham, or Andersson for "
          "the two it covers with the bound retained elsewhere and the "
          "mixture declared.\n"]
    (BUILD / "ROUTE_SPLIT_TABLE.md").write_text("\n".join(M) + "\n")

    # ---------------- 3. Argoul reconciliation -------------------------
    R = ["# An independent computation of $T$, and why it differs\n",
         "Argoul 2026 computes this report's quantity from different "
         "inputs: net tubular reabsorption as a percentage of filtration "
         "clearance, which is $1 - T$. Their values run 97.3 to 99.0%% "
         "for every compound but PFHxA. Ours run %.0f to %.0f%%. The "
         "gap is large and it is entirely provenance.\n"
         % (100 * (1 - max(g["T"][c] for c in ARGOUL)),
            100 * (1 - min(g["T"][c] for c in ARGOUL))),
         "They use GFR = %.0f mL/kg/d (O'Flaherty 1981) against our "
         "%.0f, their own $f_u$, Abraham 2024's clearances, and — for "
         "every compound where renal clearance was not reported — the "
         "assumption that renal clearance *equals* total clearance, "
         "i.e. $s_i = 1$.\n" % (GFR_A, GFR),
         "| | $T$ here | $T$ Argoul | ratio | product of the four input "
         "ratios |", "|---|---|---|---|---|"]
    for c, (fup, cl_a, reabs, cl_r) in ARGOUL.items():
        cl_o = LN2 * vd(c) / t_half(c)
        T_o = cl_o * URS0.get(c, 1.0) / (fu_binding(c) * GFR)
        T_a = 1 - reabs / 100.0
        use = cl_r if cl_r is not None else cl_a
        pred = ((use / cl_o) * (fu_binding(c) / (fup / 100))
                * (GFR / GFR_A) * (1.0 / URS0.get(c, 1.0)))
        R.append("| %s | %.4f | %.4f | %.2f | %.2f |"
                 % (c, T_o, T_a, T_a / T_o, pred))
    R += ["",
          "The last two columns agree to the printed precision for all "
          "five. Nothing physiological separates the two calculations: "
          "clearance, $f_u$, GFR and the urinary share account for the "
          "whole of it, and the largest single term differs by compound "
          "— clearance for PFBS, PFHxS and PFOA, the urinary share for "
          "PFNA, $f_u$ for PFOS.\n",
          "This is the report's thesis applied to someone else's "
          "arithmetic. Two groups using the same equation on the same "
          "compounds differ %.1f-fold in the headline quantity (geometric "
          "mean over the five), and the disagreement is about which "
          "inputs were measured and which were assumed.\n"
          % math.exp(sum(math.log(g["T"][c] / (1 - ARGOUL[c][2] / 100))
                         for c in ARGOUL) / len(ARGOUL)),
          "Note also which direction it runs. Argoul's assumption "
          "$s_i = 1$ is the same default this report carries for PFOS, "
          "and Andersson's measurement says it is %.1f-fold wrong. "
          "Correcting it would push their reabsorption fractions higher "
          "still, not lower.\n" % (1.0 / AND["L-PFOS"])]
    (BUILD / "ARGOUL_RECONCILE.md").write_text("\n".join(R) + "\n")

    for f in ("ROUTE_EVIDENCE.md", "ROUTE_SPLIT_TABLE.md",
              "ARGOUL_RECONCILE.md"):
        print("wrote build/%s" % f)


if __name__ == "__main__":
    main()
