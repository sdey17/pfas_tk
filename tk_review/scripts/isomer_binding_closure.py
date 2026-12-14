"""Isomer-resolved binding against isomer-resolved renal clearance.

Every other test in this project compares compounds, where chain length,
head group and binding all move together. PFOS isomers hold all of that
fixed: same formula, same molecular weight, same head group, same cohort.
Only the branch position moves. That makes them the one place the binding
mechanism can be tested without the chain-length confound.

The chain closes on the renal leg alone, with no half-life and no volume:

    CL_renal = f_u * GFR * T

so if T is the same for two isomers of one compound,

    CL_renal(branched) / CL_renal(linear) = f_u(branched) / f_u(linear)

Both sides are measured. The left by Zhang 2013 and Gao 2015 in paired
serum and urine; the right by Beesoon & Martin 2015 and Li 2021 on human
serum albumin. The two binding studies disagree by three orders of
magnitude about the ratio, so the clearance data referees between them.

Writes build/ISOMER_CLOSURE.md.

Run from tk_review/ :  python3 -I scripts/isomer_binding_closure.py
"""
import math
import pathlib
import statistics
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
BUILD = HERE.parent / "build"

# ---------------------------------------------------------------------
# BINDING, isomer-resolved, human serum albumin. Both rows are already in
# db/protein_binding.csv; they are restated here with their conditions
# because the conditions are the whole story.
# ---------------------------------------------------------------------
# Beesoon S, Martin JW. Environ Sci Technol 2015;49:5722-31.
# doi:10.1021/es505399w  -- ultrafiltration, 6 uM HSA, 37 C, but in
# HPLC-grade WATER at pH 6.4 with 2-10% residual methanol, NOT a pH 7.4
# buffer. Kd in M.
BEESOON = {"PFOS": {"linear": 8e-8, "branched": (8e-5, 4e-4)},
           "PFOA": {"linear": 1e-4, "branched": (3e-4, 4e-4)}}

# Li Y et al. Toxics 2021;9:63. doi:10.3390/toxics9030063 -- equilibrium
# dialysis, 600 uM HSA, PBS pH 7.4, 37 C, 108 h. log Ka in log M^-1.
LI = {"PFOS": {"linear": 4.744, "branched": 4.528}}

# ---------------------------------------------------------------------
# RENAL CLEARANCE, isomer-resolved, mL/day/kg, geometric means.
# ---------------------------------------------------------------------
# Zhang Y, Beesoon S, Zhu L, Martin JW. Environ Sci Technol
# 2013;47:10619-27. doi:10.1021/es401905e -- Table 2, both groups, with
# the number of blood-urine pairs behind each value.
ZHANG = {
    "young female": {
        "PFOS": {"n-": (0.037, 20), "iso-": (0.047, 20), "1m-": (0.013, 13),
                 "4m-": (0.048, 20), "3+5m-": (0.062, 20),
                 "m2-": (0.064, 16)},
        "PFOA": {"n-": (0.15, 20), "iso-": (0.30, 15), "4m-": (0.59, 12),
                 "5m-": (0.83, 15)}},
    "male and older female": {
        "PFOS": {"n-": (0.020, 66), "iso-": (0.028, 66), "1m-": (0.0078, 53),
                 "4m-": (0.027, 64), "3+5m-": (0.032, 66),
                 "m2-": (0.044, 62)},
        "PFOA": {"n-": (0.26, 66), "iso-": (0.21, 47), "4m-": (0.61, 49),
                 "5m-": (0.50, 48)}},
}

# Gao Y et al. Environ Sci Technol 2015;49:6953-62.
# doi:10.1021/acs.est.5b00778 -- Table 2, 36 occupational workers,
# geometric means with the valid-n behind each.
GAO = {
    "PFOS": {"n-": (0.01, 61), "1m-": (0.11, 4), "3+5m-": (0.02, 28),
             "4m-": (0.03, 7), "iso-": (0.04, 52), "m2-": (0.10, 12)},
    "PFOA": {"n-": (0.09, 61), "3m-": (0.07, 8), "4m-": (1.19, 13),
             "5m-": (0.38, 12), "iso-": (0.19, 23)},
    "PFHxS": {"n-": (0.04, 57), "br-": (0.18, 56)},
}

NMIN = 10          # drop an isomer measured in fewer than this many pairs


def gm(xs):
    return math.exp(sum(math.log(x) for x in xs) / len(xs))


def ratios(d, nmin=NMIN):
    """Branched-over-linear clearance ratios, dropping thin isomers."""
    lin = d["n-"][0]
    out = {}
    for k, (v, n) in d.items():
        if k == "n-":
            continue
        if n >= nmin:
            out[k] = (v / lin, n)
    return out


def main():
    from build_si_tables import namespace
    g = namespace()
    CALB = g["C_ALB_KG_L"]
    fu_model = g["fu_binding"]

    def fu(logK):
        return 1.0 / (1.0 + 10 ** logK * CALB)

    L = []
    w = L.append
    w("# PFOS isomers: binding against clearance, chain length held fixed\n")
    w("\nThe renal leg closes without a half-life or a volume. "
      "$CL_{renal} = f_u\\,GFR\\,T$, so for two isomers of one compound "
      "sharing a tubule and its transporters, "
      "$CL_{br}/CL_{lin} = f_{u,br}/f_{u,lin}$. Both sides are measured "
      "independently.\n")

    # ---- 1. the two binding studies ------------------------------------
    w("\n## 1. Two measured sources, three orders of magnitude apart\n")
    adopted = math.log10((1 / fu_model("PFOS") - 1) / CALB)
    b = BEESOON["PFOS"]
    bl = math.log10(1 / b["linear"])
    bb = [math.log10(1 / k) for k in b["branched"]]
    w("| source | conditions | linear log $K$ | branched log $K$ | "
      "$K_{lin}/K_{br}$ |")
    w("|---|---|---|---|---|")
    w("| Beesoon & Martin 2015 | ultrafiltration, HSA, **pH 6.4 water, "
      "2-10%% methanol** | %.2f | %.2f to %.2f | **%.0f to %.0fx** |"
      % (bl, max(bb), min(bb), 10 ** (bl - max(bb)), 10 ** (bl - min(bb))))
    w("| Li et al. 2021 | equilibrium dialysis, HSA, PBS pH 7.4, 108 h | "
      "%.3f | %.3f | **%.2fx** |"
      % (LI["PFOS"]["linear"], LI["PFOS"]["branched"],
         10 ** (LI["PFOS"]["linear"] - LI["PFOS"]["branched"])))
    w("\nThis report adopts log $K$ = %.2f for PFOS. Li's linear isomer "
      "sits %+.2f log units from that; Beesoon's sits %+.2f, a factor of "
      "%.0f in $K$. A $K_d$ of %.0e M for an anion on albumin is far "
      "outside everything else in the binding database, and the "
      "conditions say why: an unbuffered pH 6.4 aqueous system at low "
      "ionic strength is not plasma, and it favours binding of an anion "
      "to albumin."
      % (adopted, LI["PFOS"]["linear"] - adopted, bl - adopted,
         10 ** (bl - adopted), b["linear"]))

    # ---- 2. what each predicts -----------------------------------------
    w("\n## 2. What each binding source predicts for the clearance ratio\n")
    pred = {}
    pred["Beesoon & Martin 2015"] = (fu(max(bb)) / fu(bl),
                                     fu(min(bb)) / fu(bl))
    pl = fu(LI["PFOS"]["branched"]) / fu(LI["PFOS"]["linear"])
    pred["Li et al. 2021"] = (pl, pl)
    w("| source | $f_u$ linear | $f_u$ branched | predicted "
      "$CL_{br}/CL_{lin}$ |")
    w("|---|---|---|---|")
    w("| Beesoon & Martin | %.2e | %.2e to %.2e | **%.0f to %.0fx** |"
      % (fu(bl), fu(max(bb)), fu(min(bb)),
         pred["Beesoon & Martin 2015"][0], pred["Beesoon & Martin 2015"][1]))
    w("| Li et al. | %.2e | %.2e | **%.2fx** |"
      % (fu(LI["PFOS"]["linear"]), fu(LI["PFOS"]["branched"]), pl))

    # ---- 3. what the two cohorts measured ------------------------------
    w("\n## 3. What the two human cohorts measured\n")
    w("\nIsomers measured in fewer than %d blood-urine pairs are dropped: "
      "Gao's 1m-PFOS rests on 4 pairs and its 4m-PFOS on 7, against 53 "
      "and 64 in Zhang.\n" % NMIN)
    w("\n| cohort | compound | branched/linear, per isomer | geometric "
      "mean | n per isomer |")
    w("|---|---|---|---|---|")
    obs = {}
    for grp, comps in ZHANG.items():
        for comp, d in comps.items():
            rr = ratios(d)
            gmr = gm([v for v, _ in rr.values()])
            obs[("Zhang 2013, " + grp, comp)] = gmr
            w("| Zhang 2013, %s | %s | %s | **%.2fx** | %s |"
              % (grp, comp,
                 ", ".join("%s %.2f" % (k, v) for k, (v, _) in rr.items()),
                 gmr, "-".join(str(x) for x in
                               (min(n for _, n in rr.values()),
                                max(n for _, n in rr.values())))))
    for comp, d in GAO.items():
        rr = ratios(d)
        if not rr:
            continue
        gmr = gm([v for v, _ in rr.values()])
        obs[("Gao 2015, occupational", comp)] = gmr
        w("| Gao 2015, occupational | %s | %s | **%.2fx** | %s |"
          % (comp, ", ".join("%s %.2f" % (k, v) for k, (v, _) in rr.items()),
             gmr, "-".join(str(x) for x in
                           (min(n for _, n in rr.values()),
                            max(n for _, n in rr.values())))))

    w("\n**1m-PFOS runs the other way in Zhang**, in both groups: %.2f and "
      "%.2f times the linear isomer, on 53 and 13 pairs. Gao put it at "
      "%.1f on 4 pairs. The branch nearest the head group is the one "
      "isomer the two cohorts disagree about, and it is also the one "
      "Beesoon reported as crossing the placenta most readily."
      % (ZHANG["male and older female"]["PFOS"]["1m-"][0]
         / ZHANG["male and older female"]["PFOS"]["n-"][0],
         ZHANG["young female"]["PFOS"]["1m-"][0]
         / ZHANG["young female"]["PFOS"]["n-"][0],
         GAO["PFOS"]["1m-"][0] / GAO["PFOS"]["n-"][0]))

    # ---- 4. the referee -------------------------------------------------
    w("\n## 4. The clearance data referees between the binding studies\n")
    zp = [v for (src, comp), v in obs.items()
          if src.startswith("Zhang") and comp == "PFOS"]
    zg = gm(zp)
    gg = obs.get(("Gao 2015, occupational", "PFOS"))
    w("| | predicted or observed $CL_{br}/CL_{lin}$ | against Zhang's "
      "%.2fx |" % zg)
    w("|---|---|---|")
    w("| Beesoon & Martin 2015 predicts | %.0f to %.0fx | **over by %.0f "
      "to %.0f-fold** |"
      % (pred["Beesoon & Martin 2015"][0], pred["Beesoon & Martin 2015"][1],
         pred["Beesoon & Martin 2015"][0] / zg,
         pred["Beesoon & Martin 2015"][1] / zg))
    w("| Li et al. 2021 predicts | %.2fx | **%.2f-fold** |"
      % (pl, max(pl / zg, zg / pl)))
    w("| Zhang 2013 measured, both groups | %.2fx | - |" % zg)
    w("| Gao 2015 measured, occupational | %.2fx | %.1f-fold apart |"
      % (gg, gg / zg))
    _np = [ZHANG[gp]["PFOS"][k][1] + ZHANG["young female"]["PFOS"][k][1]
           for gp in ("male and older female",)
           for k in ZHANG[gp]["PFOS"] if k != "n-"
           and ZHANG[gp]["PFOS"][k][1] >= NMIN]
    w("\nLi's prediction of %.2f-fold sits a factor of %.2f from Zhang's "
      "measured %.2f-fold, across %d to %d blood-urine pairs per isomer "
      "once both of Zhang's groups are counted, on a comparison where "
      "chain length, head group and molecular weight are all held "
      "constant. Beesoon's is wrong by two to three orders of magnitude. "
      "That is a clean referee, and it points the same way as the "
      "conditions: pH 7.4 buffered equilibrium dialysis agrees with human "
      "clearance, unbuffered pH 6.4 water does not."
      % (pl, max(pl / zg, zg / pl), zg, min(_np), max(_np)))
    w("\nGao's occupational cohort sits %.1f-fold above Zhang's. Its "
      "linear value, %.2f mL/day/kg, is half Zhang's and close to the "
      "reported minimum, so the discrepancy is in the denominator. "
      "Zhang is the better-powered of the two and is preferred here."
      % (gg / zg, GAO["PFOS"]["n-"][0]))

    # ---- 5. what this does not do ---------------------------------------
    w("\n## 5. What this does and does not establish\n")
    w("\n- It closes the renal leg for one compound with chain length "
      "held fixed, which no other comparison in this project can do.")
    w("- It does **not** give an isomer-resolved half-life. Zhang's own "
      "isomer half-lives assume $CL_{total} = CL_{renal}$ and a borrowed "
      "volume, so they cannot be used to test the full chain without "
      "reintroducing the circularity.")
    w("- It assumes $T$ is the same for two isomers of one compound. That "
      "is the assumption doing the work here, and it is untested: if the "
      "branch changes affinity for OAT1, OAT3 or OAT4 as well as for "
      "albumin, part of the clearance ratio belongs to $T$ and not to "
      "$f_u$. The agreement with Li is evidence that the $T$ term does "
      "not dominate, not proof that it is absent.")
    w("- James et al. 2026 (*Chem Res Toxicol*, doi:10.1021/acs."
      "chemrestox.5c00432) is the newest isomer work and does **not** "
      "supply a constant for this test: its affinities are MM-PBSA "
      "energies against FadL, a bacterial outer-membrane fatty-acid "
      "transporter used because no human structure exists, not measured "
      "albumin binding. Its one empirical result, HEK293T uptake, "
      "enriches the linear isomer %.2f-fold over the exposure standard, "
      "which is cellular accumulation rather than renal clearance and "
      "points the opposite way to both cohorts here."
      % ((88.80 / 11.20) / (85.31 / 14.68)))
    w("\nThe experiment that would close the whole chain is unchanged: "
      "$K$ and $t_{1/2}$ for linear and branched PFOS in the same "
      "people. Binding now exists in two versions and clearance in two "
      "cohorts; only the half-life is missing.")

    BUILD.mkdir(exist_ok=True)
    (BUILD / "ISOMER_CLOSURE.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
