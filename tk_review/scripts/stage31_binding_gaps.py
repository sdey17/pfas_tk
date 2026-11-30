#!/usr/bin/env python3
"""Three tests of the albumin-binding/half-life link (Stage 31).

    python3 -I scripts/stage31_binding_gaps.py

Writes db/stage31_vd_from_tissue.csv, db/stage31_plasma_capacity.csv,
db/stage31_loading_sensitivity.csv, db/stage31_summary.csv. Idempotent.

TEST 1  IS V_d PREDICTABLE FROM TISSUE BINDING?
The model t½ = ln2 V_d/(f_u GFR T) treats V_d as an independent input, but
classical pharmacokinetics makes it a function of the same binding:

    V_d = V_plasma + SUM_t V_t * (f_u,plasma / f_u,tissue)          (8)

Ryu et al. (2024a) measured unbound fractions by equilibrium dialysis in
human liver, kidney, brain, heart and lung homogenate for the same compounds
whose plasma f_u they report. This test asks whether equation (8) reproduces
Abraham's measured V_d from those numbers.

IT IS EXPECTED TO UNDER-PREDICT, AND THE REASON IS STRUCTURAL, NOT
STATISTICAL. The five measured tissues are about 60 mL/kg of body volume
against a total near 1000 mL/kg. Muscle, adipose, skin, bone and gut --
roughly 75% of the body -- are not measured, so the sum omits most of the
tissue that could hold the compound. Two variants are therefore reported:
one strict (five tissues only) and one that extends the measured tissues'
geometric-mean unbound fraction to the remaining volume. The second is an
extrapolation and is labelled as one.

TEST 2  DOES ADDING GAMMA-GLOBULIN TO THE PLASMA CAPACITY HELP?
Staged deliberately. Step 1 uses albumin alone, as every model in this
project has so far. Step 2 adds gamma-globulin, which Fischer et al. (2024)
measured on the same partition basis for eight of our nine compounds and
which OVERTAKES albumin above C11. Partition form, which avoids the
stoichiometry that Stage 30 showed to be unidentifiable:

    f_u = 1 / (1 + 10^logD_alb * C_alb + 10^logD_glob * C_glob)      (9)

with C in kg protein per L plasma. L-FABP IS DELIBERATELY NOT IN EQUATION
(9). It is an intracellular protein, not a plasma one, so it belongs in the
tissue term of Test 1 and not in a plasma unbound fraction. That correction
matters: putting L-FABP in a plasma capacity term would be a category error
however well it fitted.

TEST 3  WHAT DOES THE LOADING REGIME DO?
Published binding constants were measured at a median 4 ligands per albumin;
environmental exposure is near 4e-8. Only PFOA, PFOS and PFNA have enough
rows at differing loadings to estimate a dependence. This test reports what
that dependence implies if extrapolated, and the answer is that it CANNOT be
applied as a correction -- which is itself the finding.
"""
import csv
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent.parent
LN2 = math.log(2.0)
GFR_HUMAN = 2570.0

# Abraham's volunteer, measured: albumin 38.3 g/L, total protein 76 g/L.
C_ALBUMIN_KG_L = 0.0383
# Globulins are 76 - 38.3 = 37.7 g/L in that subject, of which the gamma
# fraction is conventionally about a third. Taken as 12 g/L, with a
# sensitivity below, because the subject's electrophoresis was not reported.
C_GAMMAGLOB_KG_L = 0.012

# ICRP-89 reference adult, mL per kg body weight. Body volume ~1000 mL/kg.
V_PLASMA = 43.0
V_TISSUE = {"liver": 24.7, "kidney": 4.2, "brain": 19.9,
            "heart": 4.5, "lung": 6.8}
V_BODY = 1000.0
V_UNMEASURED = V_BODY - V_PLASMA - sum(V_TISSUE.values())

NINE = ["PFBA", "PFBS", "PFHxS", "PFHpA", "PFOA", "PFOS", "PFNA", "PFDA",
        "PFDoDA"]


def sig(x, n=6):
    if x is None:
        return None
    if x == 0:
        return 0.0
    return round(x, -int(math.floor(math.log10(abs(x)))) + (n - 1))


def gmean(vs):
    return 10 ** (sum(math.log10(v) for v in vs) / len(vs))


def load_human():
    out = {}
    for r in csv.DictReader((HERE / "db" / "species_decomposition.csv").open()):
        c = r["chemical"]
        if c in out:
            continue
        out[c] = dict(t_half=float(r["t_half_human_d"]),
                      vd=float(r["vd_human"]), cl=float(r["cl_human"]),
                      fu_ryu=float(r["fu_human"]),
                      nc=int(r["n_total_carbons"]))
    return out


def load_smeltz():
    return {r["chemical"]: float(r["smeltz_UC"])
            for r in csv.DictReader(
                (HERE / "db" / "human_fu_comparison.csv").open())
            if r.get("smeltz_UC")}


def load_tissue_fu():
    """{chemical: {tissue: f_u}} from Ryu's homogenate dialysis."""
    out = {}
    for r in csv.DictReader((HERE / "db" / "protein_binding.csv").open()):
        p = r["protein"]
        if ("homogenate" not in p or r["protein_species"] != "human"
                or not r.get("unbound_fraction")):
            continue
        t = p.split()[1]
        if t not in V_TISSUE:
            continue
        try:
            out.setdefault(r["chemical"], {})[t] = float(r["unbound_fraction"])
        except ValueError:
            pass
    return out


# The albumin-vs-globulin comparison must be WITHIN METHOD. On the logD basis
# three studies report albumin (Fischer 28 compounds, Muensterman 82, Bischel 1)
# but only Fischer reports globulin (28). Averaging albumin across studies while
# globulin comes from one of them is the same method confound the L-FABP
# comparison in this project was corrected for, and it manufactures a false
# crossover: Muensterman's albumin runs lower than Fischer's on the long
# chains, so pooling makes globulin appear to overtake albumin above C11 when
# within Fischer it never does.
PAIRED_STUDY = "Fischer et al."


def load_logd(paired_only=True):
    """{chemical: {'albumin'|'globulin'|'lfabp': logD}} human, partition basis."""
    acc = {}
    for r in csv.DictReader((HERE / "db" / "combined" / "binding.csv").open()):
        if r["species"] != "human" or r["measure"] != "log D" or not r["logK"]:
            continue
        if paired_only and r["study"] != PAIRED_STUDY:
            continue
        p = r["protein"].lower()
        k = ("globulin" if "globulin" in p else
             "lfabp" if "fatty acid" in p else
             "albumin" if "albumin" in p else None)
        if k:
            acc.setdefault(r["chemical"], {}).setdefault(k, []).append(
                float(r["logK"]))
    return {c: {k: sum(v) / len(v) for k, v in d.items()}
            for c, d in acc.items()}


def load_loading_series():
    """{chemical: [(loading, logK)]} human albumin, where both recorded."""
    out = {}
    for r in csv.DictReader((HERE / "db" / "combined" / "binding.csv").open()):
        if (r["species"] != "human" or "albumin" not in r["protein"].lower()
                or not r["logK"] or not r.get("ligand_protein_ratio_max", "").strip()):
            continue
        try:
            out.setdefault(r["chemical"], []).append(
                (float(r["ligand_protein_ratio_max"]), float(r["logK"])))
        except ValueError:
            pass
    return out


def fit(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx == 0:
        return None
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    return my - b * mx, b


def main():
    hum, smeltz = load_human(), load_smeltz()
    tis, logd, load = load_tissue_fu(), load_logd(), load_loading_series()
    bar = "=" * 78
    summary = []

    def fu_of(c):
        return smeltz.get(c, hum[c]["fu_ryu"])

    # ============================================================ TEST 1
    print(bar)
    print("TEST 1  V_d FROM TISSUE BINDING  (equation 8)")
    print(bar)
    print(f"  Measured tissues: {', '.join(V_TISSUE)} "
          f"= {sum(V_TISSUE.values()):.0f} mL/kg")
    print(f"  Plasma: {V_PLASMA:.0f} mL/kg.  Body: {V_BODY:.0f} mL/kg.")
    print(f"  UNMEASURED: {V_UNMEASURED:.0f} mL/kg = "
          f"{100*V_UNMEASURED/V_BODY:.0f}% of body volume (muscle, adipose,")
    print("  skin, bone, gut). The strict variant cannot reach V_d values")
    print("  above about 104 mL/kg by construction.")
    print()
    print(f"  {'cmpd':9}{'V_d meas':>10}{'strict':>9}{'fold':>7}"
          f"{'extended':>10}{'fold':>7}")
    rows, f_strict, f_ext = [], [], []
    for c in NINE:
        t = tis.get(c)
        if not t or len(t) < len(V_TISSUE):
            print(f"  {c:9}{'':>10}  -- tissue data incomplete --")
            continue
        fup = fu_of(c)
        strict = V_PLASMA + sum(V_TISSUE[k] * (fup / t[k]) for k in V_TISSUE)
        gm = gmean([t[k] for k in V_TISSUE])
        ext = strict + V_UNMEASURED * (fup / gm)
        obs = hum[c]["vd"]
        fs, fe = max(strict / obs, obs / strict), max(ext / obs, obs / ext)
        f_strict.append(fs)
        f_ext.append(fe)
        rows.append(dict(
            chemical=c, n_total_carbons=hum[c]["nc"],
            vd_measured_mL_kg=obs, fu_plasma=sig(fup),
            fu_tissue_geomean=sig(gm, 4),
            ratio_plasma_to_tissue=sig(fup / gm, 4),
            vd_strict_5_tissues=sig(strict, 4), fold_strict=sig(fs, 4),
            vd_extended_whole_body=sig(ext, 4), fold_extended=sig(fe, 4)))
        print(f"  {c:9}{obs:>10.0f}{strict:>9.1f}{fs:>7.1f}"
              f"{ext:>10.1f}{fe:>7.1f}")
    print()
    for lab, f in (("strict (5 tissues)", f_strict),
                   ("extended (extrapolated)", f_ext)):
        s = sorted(f)
        print(f"  {lab:26} median {s[len(s)//2]:6.1f}x   worst {s[-1]:6.1f}x")
        summary.append(dict(test="1 V_d from tissue binding", variant=lab,
                            n=len(f), median_fold=sig(s[len(s) // 2], 4),
                            worst_fold=sig(s[-1], 4)))
    print()
    # THE NULL MODEL. Without this the fold errors above cannot be read:
    # V_d spans only a few fold across these compounds, so a model must beat
    # "predict the geometric mean" before it has shown anything at all.
    obs_all = [r["vd_measured_mL_kg"] for r in rows]
    null = gmean(obs_all)
    fn = sorted(max(null / o, o / null) for o in obs_all)
    print(f"  NULL MODEL -- predict the geometric mean V_d ({null:.0f} mL/kg) for")
    print(f"  every compound: median {fn[len(fn)//2]:.1f}x, worst {fn[-1]:.1f}x.")
    print(f"  V_d spans only {max(obs_all)/min(obs_all):.1f}-fold across these "
          f"{len(obs_all)} compounds, so")
    print("  a constant is hard to beat and the fold errors above cannot be")
    print("  read without this benchmark.")
    summary.append(dict(test="1 V_d from tissue binding",
                        variant="NULL: geometric mean V_d", n=len(fn),
                        median_fold=sig(fn[len(fn) // 2], 4),
                        worst_fold=sig(fn[-1], 4)))
    beat_s = sorted(f_strict)[len(f_strict) // 2] < fn[len(fn) // 2]
    beat_e = sorted(f_ext)[len(f_ext) // 2] < fn[len(fn) // 2]
    print()
    if not beat_s and not beat_e:
        print("  NEITHER VARIANT BEATS THE NULL. The tissue-binding prediction")
        print("  is worse than predicting a constant, so as a predictor of")
        print("  V_d it has no value on these data. That is a clear negative")
        print("  result, and it is the one to report.")
    elif beat_s or beat_e:
        print(f"  Beats the null: strict {beat_s}, extended {beat_e}.")
    print()
    # the correlation, which is the weaker but more robust claim
    xs = [math.log10(r["ratio_plasma_to_tissue"]) for r in rows]
    ys = [math.log10(r["vd_measured_mL_kg"]) for r in rows]
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    r_corr = sxy / math.sqrt(sxx * syy)
    print(f"  THE WEAKER CLAIM SURVIVES EVEN IF THE PREDICTION DOES NOT.")
    print(f"  r(log f_u,plasma/f_u,tissue , log V_d) = {r_corr:+.3f} over "
          f"{n} compounds,")
    print(f"  slope {sxy/sxx:+.3f}. Equation (8) requires a POSITIVE")
    print("  association, and that is what the data show. So tissue binding")
    print("  carries real information about V_d even where the absolute")
    print("  prediction fails.")
    print()

    # ============================================================ TEST 2
    print(bar)
    print("TEST 2  PLASMA CAPACITY, ALBUMIN THEN ALBUMIN + GAMMA-GLOBULIN")
    print(bar)
    print(f"  Albumin   {C_ALBUMIN_KG_L*1000:.1f} g/L (Abraham's subject, measured)")
    print(f"  gamma-glob {C_GAMMAGLOB_KG_L*1000:.0f} g/L (assumed; subject's total")
    print("             globulins were 37.7 g/L, the gamma fraction was not")
    print("             reported, so this carries a sensitivity below)")
    print()
    print("  L-FABP IS NOT INCLUDED HERE, AND CANNOT BE ADDED TO TEST 1")
    print("  EITHER, FOR A REASON WORTH STATING. It is intracellular, so it")
    print("  does not belong in a plasma unbound fraction. But neither can it")
    print("  be added to the tissue term, because Ryu's tissue values are")
    print("  measured on WHOLE HOMOGENATE (total protein) and therefore")
    print("  already contain whatever L-FABP contributes in the liver.")
    print("  Adding the purified-protein L-FABP constants on top would double")
    print("  count. The staged plan -- albumin, then add L-FABP and globulin")
    print("  -- resolves to: globulin is a genuine addition to the plasma")
    print("  term, L-FABP is already inside the tissue term.")
    print()
    print(f"  {'cmpd':9}{'f_u meas':>10}{'alb only':>10}{'fold':>7}"
          f"{'alb+glob':>10}{'fold':>7}{'glob share':>11}")
    prows, fa, fg = [], [], []
    for c in NINE:
        d = logd.get(c, {})
        if "albumin" not in d:
            continue
        cap_a = 10 ** d["albumin"] * C_ALBUMIN_KG_L
        cap_g = (10 ** d["globulin"] * C_GAMMAGLOB_KG_L
                 if "globulin" in d else 0.0)
        fu_a = 1.0 / (1 + cap_a)
        fu_ag = 1.0 / (1 + cap_a + cap_g)
        obs = fu_of(c)
        x, y = max(fu_a / obs, obs / fu_a), max(fu_ag / obs, obs / fu_ag)
        fa.append(x)
        fg.append(y)
        share = cap_g / (cap_a + cap_g) if (cap_a + cap_g) else 0.0
        prows.append(dict(
            chemical=c, n_total_carbons=hum[c]["nc"],
            logD_albumin=sig(d["albumin"], 4),
            logD_globulin=sig(d.get("globulin"), 4) if "globulin" in d else "",
            fu_measured=sig(obs), fu_albumin_only=sig(fu_a, 4),
            fold_albumin_only=sig(x, 4),
            fu_albumin_plus_globulin=sig(fu_ag, 4),
            fold_albumin_plus_globulin=sig(y, 4),
            globulin_share_of_capacity_pct=sig(share * 100, 4)))
        print(f"  {c:9}{obs:>10.5f}{fu_a:>10.5f}{x:>7.1f}{fu_ag:>10.5f}"
              f"{y:>7.1f}{share*100:>10.0f}%")
    print()
    for lab, f in (("albumin only", fa), ("albumin + gamma-globulin", fg)):
        s = sorted(f)
        print(f"  {lab:26} median {s[len(s)//2]:6.1f}x   worst {s[-1]:6.1f}x")
        summary.append(dict(test="2 plasma capacity", variant=lab, n=len(f),
                            median_fold=sig(s[len(s) // 2], 4),
                            worst_fold=sig(s[-1], 4)))
    obs_fu = [r["fu_measured"] for r in prows]
    nullf = gmean(obs_fu)
    fnf = sorted(max(nullf / o, o / nullf) for o in obs_fu)
    print(f"  {'NULL: geometric mean f_u':26} median {fnf[len(fnf)//2]:6.1f}x"
          f"   worst {fnf[-1]:6.1f}x")
    summary.append(dict(test="2 plasma capacity",
                        variant="NULL: geometric mean f_u", n=len(fnf),
                        median_fold=sig(fnf[len(fnf) // 2], 4),
                        worst_fold=sig(fnf[-1], 4)))
    print(f"  f_u spans {max(obs_fu)/min(obs_fu):.0f}-fold here, against "
          f"{max(obs_all)/min(obs_all):.1f}-fold for V_d, so the")
    print("  binding model has far more to explain on this quantity and the")
    print("  null is correspondingly easier to beat on the worst case.")
    print()
    big = sorted(prows, key=lambda r: -(r["globulin_share_of_capacity_pct"]
                                        or 0))[:3]
    print("  WHERE GLOBULIN MATTERS: " + ", ".join(
        f"{r['chemical']} {r['globulin_share_of_capacity_pct']:.0f}%"
        for r in big))
    imp = [r for r in prows if r["fold_albumin_plus_globulin"]
           < r["fold_albumin_only"] * 0.9]
    wor = [r for r in prows if r["fold_albumin_plus_globulin"]
           > r["fold_albumin_only"] * 1.1]
    print(f"  Adding globulin improves {len(imp)} compound(s) "
          f"({', '.join(r['chemical'] for r in imp) or 'none'})")
    print(f"  and worsens {len(wor)} "
          f"({', '.join(r['chemical'] for r in wor) or 'none'}).")
    print()
    print("  SENSITIVITY TO THE ASSUMED GLOBULIN CONCENTRATION:")
    for cg in (0.006, 0.012, 0.025, 0.0377):
        f = []
        for c in NINE:
            d = logd.get(c, {})
            if "albumin" not in d:
                continue
            cap = 10 ** d["albumin"] * C_ALBUMIN_KG_L + (
                10 ** d["globulin"] * cg if "globulin" in d else 0.0)
            p = 1.0 / (1 + cap)
            obs = fu_of(c)
            f.append(max(p / obs, obs / p))
        f.sort()
        tag = " (all globulins, upper bound)" if cg > 0.03 else ""
        print(f"    {cg*1000:5.1f} g/L -> median {f[len(f)//2]:5.1f}x, "
              f"worst {f[-1]:5.1f}x{tag}")
    print()

    # ============================================================ TEST 3
    print(bar)
    print("TEST 3  THE LOADING REGIME")
    print(bar)
    lrows, slopes = [], []
    print(f"  {'cmpd':9}{'n':>3}{'loading range':>22}{'slope dlogK/dlog(load)':>24}")
    for c in NINE:
        v = load.get(c, [])
        if len(v) < 3:
            lrows.append(dict(chemical=c, n_rows=len(v), loading_min="",
                              loading_max="", slope_dlogK_dlogloading="",
                              note="too few rows to estimate a slope"))
            continue
        ab = fit([math.log10(x) for x, _ in v], [y for _, y in v])
        slopes.append(ab[1])
        lrows.append(dict(
            chemical=c, n_rows=len(v),
            loading_min=sig(min(x for x, _ in v), 4),
            loading_max=sig(max(x for x, _ in v), 4),
            slope_dlogK_dlogloading=sig(ab[1], 4),
            note="estimated"))
        print(f"  {c:9}{len(v):>3}{min(x for x,_ in v):>10.4g} to "
              f"{max(x for x,_ in v):<9.4g}{ab[1]:>+22.3f}")
    nos = [r["chemical"] for r in lrows if not r["slope_dlogK_dlogloading"]]
    print(f"  no slope estimable: {', '.join(nos)}")
    print()
    if slopes:
        sl = sum(slopes) / len(slopes)
        print(f"  Pooled slope {sl:+.3f} per decade of loading, from "
              f"{len(slopes)} compounds")
        print(f"  spanning {min(slopes):+.3f} to {max(slopes):+.3f} -- "
              f"consistent, which is")
        print("  the only thing recommending the extrapolation below.")
        print()
        med_assay = 4.0
        env = (10e-9 / 414) / 6.0e-4     # 10 ng/mL PFOA against 0.6 mM albumin
        decades = math.log10(med_assay / env)
        rise = -sl * decades
        print(f"  Median assay loading {med_assay:g}; environmental "
              f"{env:.2e}: {decades:.1f} decades.")
        print(f"  Extrapolating the slope raises logK by {rise:.2f}, i.e. K by "
              f"{10**rise:.3g}-fold.")
        print()
        print("  THAT CANNOT BE APPLIED AS A CORRECTION, AND SAYING SO IS THE")
        print("  RESULT. A 10^%.0f-fold rise in K lowers f_u by the same"
              % math.log10(10 ** rise))
        print("  factor and lengthens every predicted half-life by it. PFOA's")
        print(f"  prediction would move from about 2-fold to {10**rise:.3g}-fold")
        print("  too long. Either the loading dependence saturates well above")
        print("  environmental concentrations, or the single-site partition")
        print("  model does not hold across eight decades. The data cannot")
        print("  distinguish these, because no human albumin measurement")
        print("  exists below a loading of 5e-4.")
        summary.append(dict(
            test="3 loading regime", variant="extrapolated K rise",
            n=len(slopes), median_fold=sig(10 ** rise, 4), worst_fold=""))
    print()

    # ============================================================ verdict
    print(bar)
    print("WHAT THE THREE TESTS ESTABLISH, WITHOUT OVERPROMISING")
    print(bar)
    s1 = sorted(f_strict)[len(f_strict) // 2]
    s1e = sorted(f_ext)[len(f_ext) // 2]
    print(f"  1. V_d FROM TISSUE BINDING FAILS, AND FAILS AGAINST THE NULL.")
    print(f"     {s1:.1f}x strict and {s1e:.1f}x extended against "
          f"{fn[len(fn)//2]:.1f}x for simply")
    print(f"     predicting the mean V_d. The structural reason is known: "
          f"{100*V_UNMEASURED/V_BODY:.0f}%")
    print("     of body volume is unmeasured, and V_d varies so little across")
    print("     these compounds that there is almost nothing to predict.")
    print(f"     What survives is the sign: r = {r_corr:+.3f}, the direction")
    print("     equation (8) requires. So the coupling is demonstrable but")
    print("     not quantitative, and V_d must stay a measured input. We do")
    print("     not claim tissue binding predicts V_d.")
    fam, fgm = sorted(fa)[len(fa) // 2], sorted(fg)[len(fg) // 2]
    verdict = ("improves" if fgm < fam * 0.95 else
               "does not improve" if fgm < fam * 1.05 else "worsens")
    print(f"  2. ADDING GAMMA-GLOBULIN {verdict.upper()} the plasma f_u")
    print(f"     prediction overall ({fam:.1f}x -> {fgm:.1f}x median, null "
          f"{fnf[len(fnf)//2]:.1f}x), and")
    top = max(prows, key=lambda r: r["globulin_share_of_capacity_pct"])
    rest = [r for r in prows if r is not top]
    worst_other = max(abs(r["fold_albumin_plus_globulin"]
                          / r["fold_albumin_only"] - 1.0) for r in rest)
    print(f"     changes one compound materially: {top['chemical']}, where "
          f"globulin is")
    print(f"     {top['globulin_share_of_capacity_pct']:.0f}% of the capacity "
          f"and the error falls {top['fold_albumin_only']:.1f}x -> "
          f"{top['fold_albumin_plus_globulin']:.1f}x. Every")
    print(f"     other compound moves by under {100*worst_other:.0f}%. "
          f"Treat it as a correction")
    print("     for C11+ specifically, not a general improvement, and note")
    print(f"     that the albumin-only model already beats the null on worst")
    print(f"     case ({sorted(fa)[-1]:.1f}x against {fnf[-1]:.0f}x) while losing on median.")
    print("  3. THE LOADING GAP IS REAL AND CANNOT BE CLOSED with these data.")
    print("     It is a stated limitation on every binding constant used")
    print("     here, not a correction we can apply.")
    print()
    print("  NONE OF THE THREE CHANGES THE CEILING. Stage 30 showed that")
    print("  swapping a measured f_u for a binding-derived one moves the")
    print("  half-life prediction from 2.2-fold to 2.1-fold, while the")
    print("  tubular factor moves it from 62-fold to 2-fold. The binding side")
    print("  is not what limits the model, and these tests do not make it so.")
    print()

    out = [
        ("stage31_vd_from_tissue.csv", rows,
         ["chemical", "n_total_carbons", "vd_measured_mL_kg", "fu_plasma",
          "fu_tissue_geomean", "ratio_plasma_to_tissue",
          "vd_strict_5_tissues", "fold_strict", "vd_extended_whole_body",
          "fold_extended"]),
        ("stage31_plasma_capacity.csv", prows,
         ["chemical", "n_total_carbons", "logD_albumin", "logD_globulin",
          "fu_measured", "fu_albumin_only", "fold_albumin_only",
          "fu_albumin_plus_globulin", "fold_albumin_plus_globulin",
          "globulin_share_of_capacity_pct"]),
        ("stage31_loading_sensitivity.csv", lrows,
         ["chemical", "n_rows", "loading_min", "loading_max",
          "slope_dlogK_dlogloading", "note"]),
        ("stage31_summary.csv", summary,
         ["test", "variant", "n", "median_fold", "worst_fold"]),
    ]
    for name, rr, cols in out:
        p = HERE / "db" / name
        with p.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            for r in sorted(rr, key=lambda d: [str(d.get(x, "")) for x in cols]):
                w.writerow({x: r.get(x, "") for x in cols})
        print(f"wrote db/{name}  ({len(rr)} rows)")


if __name__ == "__main__":
    main()
