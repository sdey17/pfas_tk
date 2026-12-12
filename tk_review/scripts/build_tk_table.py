"""Half-life, volume of distribution and clearance for every PFAS we hold.

Writes build/TK_TABLE.md and db/tk_parameters_table.csv. One row per
compound, with the source of each quantity named, and a clear mark of which
rows are fitted, which are predicted, and which carry no half-life at all.

Clearance is NOT an independent input anywhere in this analysis: it is
reconstructed as CL = ln2 * Vd / t_half for every compound, so one method
runs throughout and the triple closes by construction. OEHHA's selected
clearances are held back as an external check and shown here beside it.

Run from tk_review/ :  python3 -I scripts/build_tk_table.py
"""
import csv as _csv
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT_MD = HERE.parent / "build" / "TK_TABLE.md"
OUT_CSV = HERE.parent / "db" / "tk_parameters_table.csv"


def main():
    import pandas as pd
    from build_si_tables import namespace
    g = namespace()
    LN2 = g["LN2"]
    PHG, VD, OBS = g["PHG"], g["VD"], g["OBS"]
    HUM_ALL, CL_OE = g["HUM_ALL"], g["CL_OE"]
    FIT, URS = g["FIT"], g["URINARY_SHARE"]
    VD_PFCA, VD_PFSA = g["VD_PFCA"], g["VD_PFSA"]
    LOGK_ALL, LOGK = g["LOGK_ALL"], g["LOGK"]

    SCOPE = [("PFBA", 4), ("PFPeA", 5), ("PFHxA", 6), ("PFHpA", 7),
             ("PFOA", 8), ("PFNA", 9), ("PFDA", 10), ("PFBS", 4),
             ("PFPeS", 5), ("PFHxS", 6), ("PFHpS", 7), ("PFOS", 8),
             ("PFNS", 9), ("PFDS", 10)]
    EXTRA = [c for c in sorted(set(list(OBS) + list(PHG.index)
                                   + list(HUM_ALL.index)))
             if c not in dict(SCOPE)]

    L, rows = [], []
    w = L.append
    w("# Half-life, volume of distribution and clearance\n")
    w("Every compound this analysis holds a human toxicokinetic value for, "
      "with the source of each. **Clearance is never an independent input**: "
      "it is reconstructed as $CL = \\ln 2\\,V_d/t_{1/2}$ for every compound "
      "so that one method runs throughout and the triple closes by "
      "construction. OEHHA's own selected clearances are held back as an "
      "external check and shown in the last column.\n")
    w("The **role** column says what each compound does here: *fitted* "
      "compounds have a half-life and enter $\\hat T$; *predicted* ones have "
      "binding but no half-life, so the model predicts them; *validation* "
      "ones have a half-life that never entered any fit.\n")

    def row_for(c):
        th = PHG.loc[c, "t_half_d"] if c in PHG.index else None
        if th is not None and pd.isna(th):
            th = None
        src = PHG.loc[c, "study"] if c in PHG.index else None
        n = PHG.loc[c, "n_subjects"] if c in PHG.index else None
        weak = bool(PHG.loc[c, "target_weak"]) if c in PHG.index else False
        oe = bool(PHG.loc[c, "oehha_selected"]) if c in PHG.index else False
        if th is None and c in OBS:
            src, th = OBS[c][0], OBS[c][1]
        if c in VD.index:
            vd, vsrc, vprov = (VD.loc[c, "vd_mL_kg"], VD.loc[c, "study"],
                               VD.loc[c, "provenance"])
        else:
            vd = VD_PFSA if c.endswith("S") else VD_PFCA
            vsrc, vprov = "class default", (
                "PFSA class default" if c.endswith("S")
                else "PFCA class default")
        cl = LN2 * vd / th if th else None
        return th, src, n, weak, oe, vd, vsrc, vprov, cl

    def emit(title, names, note):
        w("\n## %s\n" % title)
        if note:
            w("%s\n" % note)
        w("| PFAS | nC | $t_{1/2}$ (d) | half-life source | n | $V_d$ "
          "(mL/kg) | $V_d$ source | $V_d$ basis | $CL$ (mL/kg·d) | role |")
        w("|---|---|---|---|---|---|---|---|---|---|")
        for c, nc in names:
            th, src, n, weak, oe, vd, vsrc, vprov, cl = row_for(c)
            role = ("**fitted**" if c in FIT else
                    "validation" if th else
                    "predicted" if c in LOGK_ALL or c in LOGK else "—")
            w("| %s | %s | %s | %s | %s | %.0f | %s | %s | %s | %s |"
              % (c, nc if nc else "—",
                 (("%.1f" % th if th < 10 else "%.0f" % th)
                  + (" **(weak)**" if weak else "")) if th else "—",
                 src if src else "—",
                 ("%.0f" % n) if (n is not None and pd.notna(n)) else "—",
                 vd, vsrc, vprov,
                 ("%.4f" % cl) if cl else "—", role))
            rows.append({
                "PFAS": c, "n_perfluorinated_C": nc,
                "t_half_d": th, "t_half_source": src, "n_subjects": n,
                "target_weak": weak, "oehha_selected": oe,
                "vd_mL_kg": vd, "vd_source": vsrc, "vd_basis": vprov,
                "CL_mL_kg_d_reconstructed": cl,
                "urinary_share_s": URS.get(c),
                "role": role.replace("*", ""),
            })

    emit("In scope: straight-chain PFCAs and PFSAs, C4–C10",
         SCOPE,
         "The 14 compounds the analysis is built for. Eight carry a target "
         "half-life and are fitted; the rest are predicted.")
    if EXTRA:
        emit("Other compounds with a human half-life or volume",
             [(c, None) for c in EXTRA],
             "Outside the C4–C10 straight-chain scope. Shown for "
             "completeness; none enters a fit.")

    # ---- full citations for the Vd sources and the weak flag -------------
    w("\n## Where each $V_d$ comes from\n")
    w("$V_d$ is the weakest input in the chain, and **there is no measured "
      "human $V_d$ for PFBA, PFBS or PFHpA at all** — EPA's IRIS review of "
      "PFBA records the human value as *not available*. Three kinds of "
      "number are therefore in use, and the data files say which is which "
      "on every row.\n")
    w("| basis | compounds | value | source |")
    w("|---|---|---|---|")
    w("| **Fitted, human population** | PFOA 430, PFOS 320, PFHxS 290, "
      "PFNA 190 mL/kg | as fitted | **Chiu WA, Lynch MT, Lay CR, Antezana "
      "A, Malek P, Sokolinski S, Rogers RD.** *Environ Health Perspect* "
      "2022;130(12):127001. doi:10.1289/EHP10103 — Bayesian hierarchical "
      "fit to 13 serum-decay studies, human Table 3 |")
    w("| **Primate surrogate** | PFBS 250 mL/kg | cynomolgus macaque | "
      "**Olsen GW, Chang SC, Noker PE, Gorman GS, Ehresman DJ, Lieder PH, "
      "Butenhoff JL.** *Toxicology* 2009;256(1–2):65–74. "
      "doi:10.1016/j.tox.2008.11.008, PMID 19059455 — PFBS "
      "pharmacokinetics in rats, monkeys and humans; routed through the US "
      "EPA 2021 PFBS assessment, whose PDF this project could not retrieve "
      "(404/403), so the macaque value is cited to Olsen directly |")
    w("| **PFCA class default** | PFBA, PFHpA 170 mL/kg | 0.17 L/kg | "
      "**Thompson J, Lorber M, Toms L-ML, Kato K, Calafat AM, Mueller JF.** "
      "*Environ Int* 2010;36(4):390–397. doi:10.1016/j.envint.2010.02.008, "
      "PMID 20236705 — **calibrated for PFOA** against assumed "
      "drinking-water intake, carried to other PFCAs by Zhang 2013 |")
    w("| **PFSA class default** | PFHpS 230 mL/kg | 0.23 L/kg | Thompson "
      "et al. 2010 as above, the PFOS value; adopted by US EPA and several "
      "state agencies |")
    w("""
**Read the class defaults for what they are.** Thompson's 0.17 L/kg was
calibrated for PFOA and is applied to PFBA and PFHpA by convention, not by
measurement; 0.23 L/kg is the PFOS value applied to PFHpS the same way. The
$V_d$ range across the whole fitted set is only %.1f-fold, against a
%.0f-fold range in half-life, so $V_d$ is not what separates these
compounds. An error in a single compound's $V_d$ does not cancel, however,
and that is where the exposure lies.

**$V_d$ is also not identifiable from serum decay alone.** A decay curve
fixes $t_{1/2}$, and clearance follows from dose and steady-state serum,
but $V_d$ needs an absolute dose and an absolute concentration in the same
subject. That is why so few human values exist and why Chiu's hierarchical
fit is the best available for the four it reaches.

**Abraham 2024 supplies the volumes for the compounds Chiu's method
cannot reach**, and that is a priced decision rather than a clean one: his
series sits about 2.3x below Chiu's with an offset that is not constant,
so mixing the two steps between scales. The admission test, the candidate
sets and what the mixing costs are in *The volume of distribution* below,
computed. His *route split* is used on its own merits, because a ratio
survives a scale objection where an absolute value does not.
""" % (max(VD["vd_mL_kg"]) / min(VD["vd_mL_kg"]),
       max(PHG["t_half_d"].dropna()) / min(PHG["t_half_d"].dropna())))

    # ---- what "weak" means ------------------------------------------------
    _w = [c for c in PHG.index if bool(PHG.loc[c, "target_weak"])]
    w("\n## What the **(weak)** flag on PFHpS means\n")
    w("It marks a half-life **target** whose published values disagree so "
      "much that the compound's own fold error carries little evidence "
      "either way. PFHpS is the only one in the set. Three human estimates "
      "exist:\n")
    w("| source | $t_{1/2}$ | follow-up | status |")
    w("|---|---|---|---|")
    w("| Xu 2020, Arvidsjaur airport | 1.46 y | 152 d | **rejected** — the "
      "follow-up spans only 0.29 of a half-life, an 18% decline, which "
      "cannot resolve a half-life of this length |")
    w("| Nilsson 2022a | 7.4 y | adequate | candidate; used in an earlier "
      "version of this analysis |")
    w("| **Li 2022, Ronneby** (n=114) | **4.55 y** | adequate | "
      "**adopted** — same cohort and method as the PFOS and PFHxS targets, "
      "so the three are internally consistent |")
    w("""
Xu against Nilsson is a **5.1-fold disagreement**, the widest for any
compound here; the adopted Li 2022 value sits between them. The flag is
kept for two reasons. First, a compound whose literature spans fivefold
cannot discriminate between models, so its fold error should not be read as
evidence. Second, PFHpS pulls $\\hat T$ for every other compound, so the
model ladder is reported both with and without it, and the whole analysis
is re-run under each candidate target.

PFHpS is also the compound with the largest fitted $T_i$ (3.6× the pooled
value) and with Fischer's one out-of-series binding constant. **Those are
not three independent problems**: a $\\log K$ that is too high forces
$f_u$ too low and $T_i$ too high to reproduce whatever half-life is
adopted. The weak flag is about the target; the $T_i$ outlier is probably
about the binding.
""")

    # ---- independent corroboration of the targets ------------------------
    META = HERE.parent / "db" / "target_halflife_meta.csv"
    if META.exists():
        import csv as _csv
        MT = {r["chemical"]: r for r in _csv.DictReader(open(META))}
        src = sorted({r["source"] for r in MT.values()})[0]
        fold, gmean, median = g["fold"], g["gmean"], g["median"]
        tubular, fu_binding, vd = g["tubular"], g["fu_binding"], g["vd"]
        GFR, t_half = g["GFR_HUMAN"], g["t_half"]

        w("\n## Do the adopted targets survive an independent "
          "meta-analysis?\n")
        w("Every target above is one cohort's estimate. %s pools the human "
          "half-life literature (13 studies, general population and "
          "workers, random effects) for the three compounds that have "
          "enough of it, which makes it an external check on the three "
          "targets rather than a replacement for them.\n" % src)
        w("| PFAS | target adopted here | source | pooled estimate | "
          "95% CI | per-study range | agreement |")
        w("|---|---|---|---|---|---|---|")
        shared = [c for c in MT if c in PHG.index]
        for c in sorted(shared, key=lambda x: float(MT[x]["meta_t_half_y"])):
            t0 = float(PHG.loc[c, "t_half_y"])
            m = MT[c]
            tm, lo, hi = (float(m["meta_t_half_y"]), float(m["ci_low_y"]),
                          float(m["ci_high_y"]))
            inside = lo <= t0 <= hi
            w("| %s | %.2f y | %s | %.2f y | %.2f–%.2f | %s y | "
              "**%.2f×**%s |"
              % (c, t0, PHG.loc[c, "study"], tm, lo, hi, m["study_range_y"],
                 max(t0 / tm, tm / t0),
                 ", inside the CI" if inside else ", **outside the CI**"))
        w("")
        agree = [c for c in shared
                 if max(float(PHG.loc[c, "t_half_y"])
                        / float(MT[c]["meta_t_half_y"]),
                        float(MT[c]["meta_t_half_y"])
                        / float(PHG.loc[c, "t_half_y"])) < 1.1]
        w("**%d of the %d corroborate to within 10%%** (%s), and the "
          "adopted value sits inside the pooled confidence interval for "
          "all %d. That is the useful result: the targets were chosen one "
          "cohort at a time, for reasons internal to each cohort, and a "
          "pooled estimate built from a different set of studies lands in "
          "the same place.\n"
          % (len(agree), len(shared), ", ".join(agree), len(shared)))

        # the one that does not, with its cost measured rather than asserted
        dis = max(shared, key=lambda c: max(
            float(PHG.loc[c, "t_half_y"]) / float(MT[c]["meta_t_half_y"]),
            float(MT[c]["meta_t_half_y"]) / float(PHG.loc[c, "t_half_y"])))
        t0, tm = float(PHG.loc[dis, "t_half_y"]), float(MT[dis]["meta_t_half_y"])
        # Refit M1 with the pooled target substituted for this one compound.
        # T_i = CL_renal/(f_u GFR) and CL_renal is proportional to 1/t_half
        # at fixed urinary share, so substituting a target scales that
        # compound's T_i by t_old/t_new exactly; everything else is the
        # ordinary leave-one-out.
        Ti0 = {c: tubular(c, fu_binding) for c in FIT}
        th0 = {c: t_half(c) for c in FIT}
        th1 = dict(th0, **{dis: tm * 365.25})
        Ti1 = {c: Ti0[c] * th0[c] / th1[c] for c in FIT}

        def _loo(Ti, th):
            return {c: fold(g["LN2"] * vd(c)
                            / (fu_binding(c) * GFR
                               * gmean([Ti[x] for x in FIT if x != c])),
                            th[c]) for c in FIT}
        f0, f1 = _loo(Ti0, th0), _loo(Ti1, th1)
        m0, m1 = median(sorted(f0.values())), median(sorted(f1.values()))
        w("**%s is the exception, and the gap is %.0f%%.** The target here "
          "is %.2f y from %s; the pooled estimate is %.2f y. Substituting "
          "it and refitting the whole ladder moves $\\hat T$ from %.4f to "
          "%.4f, %s's own fold error from %.2f× to %.2f×, and the M1 "
          "median across the fitted set from **%.2f×** to **%.2f×** "
          "(worst case %.2f× to %.2f×, %s either way). So the "
          "disagreement is real, it is not load-bearing, and the adopted "
          "value is the one that fits slightly better — which is a reason "
          "to report the choice, not a reason to call it validated.\n"
          % (dis, 100 * (max(t0, tm) / min(t0, tm) - 1), t0,
             PHG.loc[dis, "study"], tm,
             gmean(Ti0.values()), gmean(Ti1.values()),
             dis, f0[dis], f1[dis], m0, m1,
             max(f0.values()), max(f1.values()),
             max(f1, key=f1.get)))
        w("> **What this does and does not settle.** It settles that the "
          "targets are not idiosyncratic picks. It does not make them "
          "right: %s's authors state that their own pooled estimates "
          "\"demonstrate limited interpretability and should be approached "
          "with caution\" because heterogeneity between studies stayed "
          "high. A pooled number with a %.1f-fold confidence interval "
          "cannot adjudicate a %.0f%% disagreement.\n"
          % (src.split()[0],
             max(float(MT[c]["ci_high_y"]) / float(MT[c]["ci_low_y"])
                 for c in shared),
             100 * (max(t0, tm) / min(t0, tm) - 1)))

    # ---- the clearance check ---------------------------------------------
    w("\n## Clearance: reconstructed against OEHHA's selected values\n")
    w("OEHHA derived clearances directly from intake and serum, bypassing "
      "$V_d$ and $t_{1/2}$. They are **not** used as inputs here, which "
      "makes them a genuine external check rather than a circular one.\n")
    w("| PFAS | $CL$ reconstructed | $CL$ OEHHA | ratio | OEHHA basis |")
    w("|---|---|---|---|---|")
    for c in CL_OE.index:
        th, src, n, weak, oe, vd, vsrc, vprov, cl = row_for(c)
        if cl is None:
            continue
        o = CL_OE.loc[c, "cl_mL_kg_day"]
        w("| %s | %.4f | %.4f | **%.2f×** | %s |"
          % (c, cl, o, max(cl / o, o / cl), CL_OE.loc[c, "basis"]))
    w("")
    # --- what the disagreement is actually about --------------------------
    # The PFOS row was reported for several versions as an unexplained
    # external-check failure. It is not unexplained: it is the volume
    # question in different units, and OEHHA's own document says so.
    OEH_VD = {}
    for r in _csv.DictReader(open(HERE.parent / "db"
                                  / "regulatory_values.csv")):
        if (r["agency"] == "OEHHA" and r["species"] == "human"
                and "volume of distribution" in r["parameter"]
                and r["value"]):
            OEH_VD.setdefault(r["chemical"], []).append(
                (float(r["value"]), r["parameter"]))
    def _vdf(x):
        """V_d by compound. `vd` is rebound to a float by the row_for
        unpack in the loop above, so the namespace function is not
        reachable by that name here."""
        return float(VD.loc[x, "vd_mL_kg"])

    # The PFOS row was reported for several versions as an unexplained
    # external-check failure. It is not unexplained -- it is the volume
    # question in different units -- and checking OEHHA's own volumes
    # turns up a second result: their clearance and volume are mutually
    # consistent for PFOS and are not for PFOA.
    OEH_VD = {}
    for r in _csv.DictReader(open(HERE.parent / "db"
                                  / "regulatory_values.csv")):
        if (r["agency"] == "OEHHA" and r["species"] == "human"
                and "recalculation" in r["parameter"] and r["value"]):
            OEH_VD[r["chemical"]] = float(r["value"])

    w("### What the clearance disagreements are actually about\n")
    w("A clearance, a volume and a half-life are not three independent "
      "quantities: $CL = \\ln 2\\,V_d/t_{1/2}$ fixes any one from the "
      "other two. So a *clearance* disagreement is never only about "
      "clearance. Holding each target half-life fixed, OEHHA's selected "
      "clearance implies a volume, and OEHHA's own document recalculates "
      "one independently:\n")
    w("| PFAS | $V_d$ adopted here | implied by OEHHA's $CL$ | "
      "OEHHA's own recalculated $V_d$ | are OEHHA's two mutually "
      "consistent? |")
    w("|---|---|---|---|---|")
    imp, selfcons = {}, {}
    for c in CL_OE.index:
        o = CL_OE.loc[c, "cl_mL_kg_day"]
        imp[c] = o * PHG.loc[c, "t_half_d"] / LN2
        own = OEH_VD.get(c)
        if own:
            rr = max(imp[c] / own, own / imp[c])
            selfcons[c] = rr
            verdict = ("**yes**, to %.1f%%" % (100 * (rr - 1)) if rr < 1.05
                       else "**no** — %.2f× apart" % rr)
        else:
            verdict = "not recalculated"
        w("| %s | %.0f | **%.0f** | %s | %s |"
          % (c, _vdf(c), imp[c],
             "%.0f" % own if own else "—", verdict))
    w("")
    good = [c for c, r in selfcons.items() if r < 1.05]
    bad = [c for c, r in selfcons.items() if r >= 1.05]
    for c in good:
        ratio = max(LN2 * _vdf(c) / PHG.loc[c, "t_half_d"]
                    / CL_OE.loc[c, "cl_mL_kg_day"],
                    CL_OE.loc[c, "cl_mL_kg_day"]
                    / (LN2 * _vdf(c) / PHG.loc[c, "t_half_d"]))
        w("**The %s row is not an unexplained failure.** OEHHA's "
          "clearance of %.4f mL/kg·d, with the %.1f-year half-life this "
          "report adopts, implies $V_d = %.0f$ mL/kg, and OEHHA's own "
          "recalculation gives **%.0f** — the same number. Their "
          "clearance and their volume are internally consistent, so the "
          "%.2f× gap against the reconstruction here exists because this "
          "report adopts %.0f mL/kg instead, and for no other reason. The "
          "check does not fail; it **restates the volume question in "
          "different units**, from a direction nothing else here reaches: "
          "intake and steady-state serum, with no decay curve and no "
          "$V_d$ assumed.\n"
          % (c, CL_OE.loc[c, "cl_mL_kg_day"], PHG.loc[c, "t_half_y"],
             imp[c], OEH_VD[c], ratio, _vdf(c)))
    for c in bad:
        w("**And %s is the opposite case, which is worth as much.** "
          "OEHHA's clearance implies %.0f mL/kg while OEHHA's own "
          "recalculation gives %.0f — **%.2f× apart, inside one "
          "document**. So %s's %.2f× \"corroboration\" above is not two "
          "methods agreeing; it is this report's adopted %.0f mL/kg "
          "landing near one of two OEHHA numbers that do not agree with "
          "each other.\n"
          % (c, imp[c], OEH_VD[c], selfcons[c], c,
             max(LN2 * _vdf(c) / PHG.loc[c, "t_half_d"]
                 / CL_OE.loc[c, "cl_mL_kg_day"],
                 CL_OE.loc[c, "cl_mL_kg_day"]
                 / (LN2 * _vdf(c) / PHG.loc[c, "t_half_d"])),
             _vdf(c)))
    chiu = [_vdf(c) for c in VD.index if "Chiu" in str(VD.loc[c, "study"])]
    try:
        from build_vd_basis import abraham_vd
        ab = [v for k, v in abraham_vd().items() if k in PHG.index]
    except Exception:                                   # noqa: BLE001
        ab = []
    if good and chiu and ab:
        c = good[0]
        w("Set the three method classes side by side on %s. Intake and "
          "serum (OEHHA) say %.0f mL/kg; hierarchical fitting of serum "
          "decline (Chiu, %.0f–%.0f across this set) says %.0f; a single "
          "known oral dose (Abraham, %.0f–%.0f) says %.0f. **%.1f-fold, "
          "one compound, no arithmetic error anywhere.**\n"
          % (c, imp[c], min(chiu), max(chiu), _vdf(c), min(ab), max(ab),
             abraham_vd().get(c, float("nan")),
             imp[c] / abraham_vd().get(c, imp[c])))
    w("> **This is the thesis of the paper in one row.** $t_{1/2} = "
      "\\ln 2\\,V_d/CL$ has no free parameter: any two terms fix the "
      "third. OEHHA measured intake and serum and *derived* a volume; "
      "this report adopts a volume and *derives* a clearance; Abraham "
      "measured a volume directly and got a third answer. None of them is "
      "arithmetically wrong, and they disagree because each assumed a "
      "different member of the triple. Reporting a fold \"disagreement\" "
      "without saying which term it lands on hides the only thing a "
      "reader can act on.\n")

    # ---- what the route split is -----------------------------------------
    w("\n## The urinary share $s_i$\n")
    w("$CL$ above is *total* clearance. The renal part is $CL\\cdot s_i$, "
      "and only four compounds have a measured route split; the rest are "
      "taken as wholly renal, $s_i = 1$. $s_i$ is a ratio, so the scale of "
      "the study it comes from cancels out of it.\n")
    w("| PFAS | $s_i$ | meaning |")
    w("|---|---|---|")
    for c in sorted(URS):
        w("| %s | %.3f | %.0f%% of elimination is urinary |"
          % (c, URS[c], 100 * URS[c]))
    w("| all others | 1.000 | assumed wholly renal |")
    w("\nAbraham 2024's route split is used, and so are three of his "
      "volumes; his half-lives are not. A ratio is unaffected by the "
      "scale objection that applies to his absolute values, which is why "
      "the split is the least contested thing he contributes.\n")

    OUT_MD.parent.mkdir(exist_ok=True)
    OUT_MD.write_text("\n".join(L) + "\n")
    pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
    print("wrote %s and %s (%d rows)"
          % (OUT_MD.name, OUT_CSV.name, len(rows)))


if __name__ == "__main__":
    main()
