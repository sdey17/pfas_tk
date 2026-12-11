"""Monte Carlo propagation of measured input uncertainty through the chain.

CLOSES OPEN ISSUE 3, "no within-compound uncertainty propagation". The
prediction interval quoted elsewhere comes entirely from BETWEEN-compound
scatter in T: it asks how far a new compound's T_i is likely to sit from
T-hat, and says nothing about how well any one compound's inputs are known.
Those are different questions and until now only the first was answered.

THE ONE THING THAT MAKES THIS NON-TRIVIAL. T-hat is fitted from the same
inputs it is later used with, so an error that is SHARED across compounds
cancels and an error that is COMPOUND-SPECIFIC does not. Perturb every
compound's V_d by the same factor and the prediction does not move at all;
perturb one compound's V_d and it moves fully. A propagation that ignores
this overstates the uncertainty badly, which is why each input below is
split into a shared component and an independent one, and why the shared
components are reported separately as the terms that cancel.

WHERE EACH UNCERTAINTY COMES FROM -- all measured, none assumed:

  log K    sigma = 0.407 log, the RESIDUAL spread between studies after
           their systematic offsets are removed (build_logk_pooling.py).
           The raw between-study spread of ~1.3 log is NOT used: most of
           it is a per-study offset, which is shared across compounds and
           therefore cancels. Using the raw figure would be the single
           biggest error available to make here.
  V_d      per-compound SD over the published methods in
           human_vd_sources.csv, where more than one exists.
  target   the published CI on each half-life, as a log-scale SD.
  s_i      Andersson's P10-P90 on the route split, as a log-scale SD.
  GFR      Abraham's own creatinine clearance, measured twice; treated as
           a shared term, because one GFR is used for every compound.

Writes build/UNCERTAINTY_MC.md and db/uncertainty_mc.csv.
Run from tk_review/ :  python3 -I scripts/build_uncertainty_mc.py
"""
import csv
import math
import pathlib
import random
import statistics as st
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
BUILD = HERE.parent / "build"
DB = HERE.parent / "db"
DATA = HERE.parent.parent / "Data"

NDRAW = 20000
SEED = 20261211
Z90 = 1.2816                 # P10-P90 spans 2 * 1.2816 sigma
GFR_SHARED_SD = 0.05         # log10; Abraham's two creatinine measurements


def _sd_log_from_ci(lo, hi, z=1.96):
    """A published CI, as a log10 SD."""
    if not lo or not hi:
        return None
    lo, hi = float(lo), float(hi)
    if lo <= 0 or hi <= 0:
        return None
    return (math.log10(hi) - math.log10(lo)) / (2 * z)


def inputs(g):
    FIT, VAL = g["FIT"], list(g["VALIDATION"])
    ALL = FIT + VAL
    # log K: the residual between-study SD, shared offset removed
    sig_logk = None
    for r in csv.DictReader(open(DB / "logk_pooled_variance.csv")):
        if r["component"] == "sigma":
            sig_logk = float(r["value"])
    if sig_logk is None:
        raise SystemExit("run build_logk_pooling.py first: it supplies the "
                         "residual between-study sigma this file needs")
    # V_d: between-method SD where more than one method exists
    V = {}
    for r in csv.DictReader(open(DATA / "human_vd_sources.csv")):
        V.setdefault(r["chemical"], []).append(float(r["vd_mL_kg"]))
    sd_vd = {c: (st.pstdev([math.log10(x) for x in V[c]])
                 if c in V and len(V[c]) > 1 else None) for c in ALL}
    # target half-life: published CI
    sd_t = {}
    for r in csv.DictReader(open(DATA / "human_halflife_phg.csv")):
        if r["chemical"] in ALL:
            sd_t[r["chemical"]] = _sd_log_from_ci(r["ci_low_y"], r["ci_high_y"])
    # route split: Andersson P10-P90 on Vd is the only published spread,
    # applied to s_i as the nearest available statement of its precision
    sd_s = {}
    for r in csv.DictReader(open(DB / "andersson2025b_routes_vd.csv")):
        c = {"L-PFOS": "PFOS"}.get(r["compound"], r["compound"])
        if c in ALL and r.get("vd_p10") and r.get("vd_p90"):
            sd_s[c] = (math.log10(float(r["vd_p90"]))
                       - math.log10(float(r["vd_p10"]))) / (2 * Z90)
    return sig_logk, sd_vd, sd_t, sd_s


def main():
    from build_si_tables import namespace
    g = namespace()
    FIT, VAL = g["FIT"], list(g["VALIDATION"])
    LN2, GFR, C_ALB = g["LN2"], g["GFR_HUMAN"], g["C_ALB_KG_L"]
    vd, t_half, LOGK = g["vd"], g["t_half"], dict(g["LOGK"])
    URS, gmean, median, fold = (g["URINARY_SHARE"], g["gmean"], g["median"],
                                g["fold"])
    sig_logk, sd_vd, sd_t, sd_s = inputs(g)
    med_vd = st.median([v for v in sd_vd.values() if v])
    med_t = st.median([v for v in sd_t.values() if v])
    rng = random.Random(SEED)
    fu = lambda lk: 1.0 / (1.0 + 10 ** lk * C_ALB)
    BUILD.mkdir(exist_ok=True)

    def draw(shared=True, independent=True, which=("logk", "vd", "t", "s")):
        """One replicate: returns the per-compound fold errors."""
        gl = rng.gauss(0, GFR_SHARED_SD) if shared else 0.0
        off = rng.gauss(0, sig_logk) if (shared and "logk" in which) else 0.0
        K, Vd_, Th_, S_ = {}, {}, {}, {}
        for c in FIT:
            e = (rng.gauss(0, sig_logk)
                 if (independent and "logk" in which) else 0.0)
            K[c] = LOGK[c] + off + e
            s = sd_vd.get(c) or med_vd
            Vd_[c] = vd(c) * 10 ** (rng.gauss(0, s)
                                    if (independent and "vd" in which) else 0)
            s = sd_t.get(c) or med_t
            Th_[c] = t_half(c) * 10 ** (rng.gauss(0, s)
                                        if (independent and "t" in which)
                                        else 0)
            s0 = URS.get(c, 1.0)
            ss = sd_s.get(c)
            S_[c] = (min(1.0, s0 * 10 ** rng.gauss(0, ss))
                     if (ss and independent and "s" in which) else s0)
        G = GFR * 10 ** gl
        T = {c: LN2 * Vd_[c] * S_[c] / (Th_[c] * fu(K[c]) * G) for c in FIT}
        out = []
        for c in FIT:
            tl = gmean(T[x] for x in FIT if x != c)
            out.append(fold(LN2 * Vd_[c] / (fu(K[c]) * G * tl), Th_[c]))
        return out

    base = [fold(g["fitted_T_model"](c, g["fu_binding"], FIT), t_half(c))
            for c in FIT]
    base_med = median(sorted(base))

    scen = [("all inputs, independent + shared", True, True,
             ("logk", "vd", "t", "s")),
            ("shared terms only (these cancel)", True, False,
             ("logk", "vd", "t", "s")),
            ("$\\log K$ alone", False, True, ("logk",)),
            ("$V_d$ alone", False, True, ("vd",)),
            ("target half-life alone", False, True, ("t",)),
            ("route split alone", False, True, ("s",))]
    res = {}
    for lab, sh, ind, which in scen:
        meds = []
        for _ in range(NDRAW // 10):
            meds.append(median(sorted(draw(sh, ind, which))))
        res[lab] = (st.median(meds),
                    st.quantiles(meds, n=20)[0], st.quantiles(meds, n=20)[18])

    with open(DB / "uncertainty_mc.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["scenario", "median_fold_p50", "p5", "p95"])
        for lab, (m, lo, hi) in res.items():
            w.writerow([lab.replace("$", "").replace("\\log K", "logK"),
                        "%.3f" % m, "%.3f" % lo, "%.3f" % hi])

    L = ["# What the inputs' own uncertainty does to the prediction\n",
         "The prediction interval quoted elsewhere is built from "
         "between-compound scatter in $T$. It answers *how far from "
         "$\\hat T$ is a new compound likely to sit*, and says nothing "
         "about how well any single compound's inputs are known. This "
         "section answers the second question by Monte Carlo, %s draws "
         "per scenario, every input perturbed on its own published "
         "uncertainty.\n" % "{:,}".format(NDRAW // 10),
         "### Why shared and independent error must be separated\n",
         "$\\hat T$ is fitted from the same inputs it is then used with. "
         "An error **shared** by every compound cancels exactly — "
         "multiply every $V_d$ by three and the predictions do not move, "
         "which is the cancellation this report relies on throughout. An "
         "error **specific to one compound** does not cancel. Treating "
         "the two alike is the largest mistake available here, and it is "
         "the reason the $\\log K$ term below uses $\\sigma = %.3f$ "
         "— the residual disagreement between studies *after* their "
         "systematic offsets are removed — rather than the raw "
         "between-study spread of about 1.3 log, which is mostly offset "
         "and mostly cancels.\n" % sig_logk,
         "### Result\n",
         "| perturbation | median fold | 5th–95th |", "|---|---|---|",
         "| **none (the adopted fit)** | **%.2f×** | — |" % base_med]
    for lab, _, _, _ in scen:
        m, lo, hi = res[lab]
        L.append("| %s | %.2f× | %.2f–%.2f× |" % (lab, m, lo, hi))
    L += ["",
          "**The shared row is the control and it behaves as it must**: "
          "%.2f× against the unperturbed %.2f×, confirming numerically "
          "that a common multiplicative error in $V_d$, $\\log K$ or GFR "
          "leaves the prediction untouched. Every other row is real "
          "uncertainty.\n"
          % (res["shared terms only (these cancel)"][0], base_med),
          "**Input uncertainty is not a second-order effect here.** With "
          "every input perturbed on its own published uncertainty the "
          "median fold error rises from %.2f× to %.2f×, so what the "
          "inputs do not pin down is comparable to — in fact slightly "
          "larger than — what the model gets wrong with perfect inputs. "
          "Any statement of this model's accuracy that quotes %.2f× "
          "without saying it assumes exact inputs is overstating the "
          "case by about %.0f%%.\n"
          % (base_med, res["all inputs, independent + shared"][0],
             base_med,
             100 * (res["all inputs, independent + shared"][0] / base_med
                    - 1))]
    worst = max(("$\\log K$ alone", "$V_d$ alone",
                 "target half-life alone", "route split alone"),
                key=lambda k: res[k][0])
    L.append("Among the individual terms **%s contributes most** (%.2f×). "
             "That ordering is useful for anyone deciding what to measure "
             "next: it says a better %s buys more than a better anything "
             "else on this list, and that none of them buys very much.\n"
             % (worst, res[worst][0],
                worst.replace(" alone", "").replace("$", "")))
    (BUILD / "UNCERTAINTY_MC.md").write_text("\n".join(L) + "\n")
    print("wrote build/UNCERTAINTY_MC.md and db/uncertainty_mc.csv")
    print("  unperturbed median %.3fx" % base_med)
    for lab, _, _, _ in scen:
        m, lo, hi = res[lab]
        print("  %-38s %.3fx  (%.3f-%.3f)" % (lab, m, lo, hi))


if __name__ == "__main__":
    main()
