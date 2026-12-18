"""The three in vivo studies that test this project's premise directly.

Two knockouts and a mass-balance study, all found in the 2026 sweep, none
previously extracted.

  Kaye 2025      delete ALBUMIN      -> plasma PFOS down, liver PFOS up
  Modaresi 2025  delete L/I-FABP     -> nothing changes
  Juhasz 2025    rat oral vs IV      -> bioavailability and urinary excretion

The first two are the strongest causal evidence available for the premise
the whole project rests on: that albumin binding governs PFAS plasma
retention. Everything else here is correlational -- binding constants
beside half-lives. These remove a protein and watch what happens.

Modaresi also delivers something the rodent models have been waiting for:
a mouse PFOS urine/faeces comparison over 65 days. It does not agree with
the rat value, and the disagreement is recorded rather than averaged away.

And both Modaresi and Fan 2026 independently report DOSE-DEPENDENT
half-lives in rodents, which is a caveat on every single-dose half-life
this project uses.

Writes db/knockout_and_massbalance.csv.

Run from tk_review/ :  python3 -I scripts/add_knockout_studies.py
"""
import csv
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / "db" / "knockout_and_massbalance.csv"

ROWS = []


def add(**kw):
    ROWS.append(kw)


# ---------------------------------------------------------------------------
# Kaye EM, Becanova J, Vojta S, Lohmann R, Fischer FC, Slitt A (2025)
# Chem Res Toxicol 38(7):1183-1191.  PMID 40492927.
# doi:10.1021/acs.chemrestox.4c00508
# Adult male C57BL/6J Alb+/+ vs Alb-/-, daily oral gavage 7 d, 0.5 or
# 10 mg/kg PFOS.  Direction-only from the abstract; the primary is open
# access (PMC12422536) but its tables were not retrieved in this session.
# ---------------------------------------------------------------------------
add(study="Kaye et al.", year=2025, pmid="40492927",
    doi="10.1021/acs.chemrestox.4c00508", species="mouse",
    strain="C57BL/6J", genotype="Alb-/- vs Alb+/+", chemical="PFOS",
    design="daily oral gavage 7 d, 0.5 or 10 mg/kg", endpoint="plasma PFOS",
    result="significantly LOWER in Alb-/-", value="", units="direction only",
    bears_on="THE CAUSAL TEST OF THE PROJECT'S PREMISE. Removing albumin "
             "collapses the plasma reservoir, which is what an "
             "albumin-binding model predicts and what no rival mechanism "
             "predicts as cleanly.")
add(study="Kaye et al.", year=2025, pmid="40492927",
    doi="10.1021/acs.chemrestox.4c00508", species="mouse",
    strain="C57BL/6J", genotype="Alb-/- vs Alb+/+", chemical="PFOS",
    design="daily oral gavage 7 d, 0.5 or 10 mg/kg", endpoint="liver PFOS",
    result="significantly HIGHER in Alb-/-", value="", units="direction only",
    bears_on="The mass has to go somewhere. Plasma down and liver up is "
             "redistribution, not enhanced elimination, and it is the "
             "signature of losing a plasma carrier.")
add(study="Kaye et al.", year=2025, pmid="40492927",
    doi="10.1021/acs.chemrestox.4c00508", species="mouse",
    strain="C57BL/6J", genotype="Alb-/- vs Alb+/+", chemical="PFOS",
    design="binding experiments alongside the in vivo arm",
    endpoint="authors' conclusion",
    result="'PFOS toxicokinetics are driven by plasma and tissue binding'",
    value="", units="quote",
    bears_on="The authors state the project's own thesis as their "
             "conclusion, from an intervention rather than a correlation.")

# ---------------------------------------------------------------------------
# Modaresi SMS, Becanova J, Vojta S, Ryu S, Kaye EM, Agudelo J, Diolintzi A,
# Skende O, Storch J, Fischer FC, Slitt A (2025)
# Chem Res Toxicol 38(9):1576-1584.  PMID 40828089.  PMC12442221, open.
# doi:10.1021/acs.chemrestox.5c00199
# Table 1, verbatim: single oral PFOS, blood/urine/faeces to 65 d.
# ---------------------------------------------------------------------------
# (dose, genotype, t12_d, t12_sd, Vd_mL_kg, Vd_sd, CL_mL_kg_d, CL_sd)
MOD = [
    (5.0, "wild-type (L-FABP fl/fl)", 36, 8, 571, 112, 11.1, 2.7),
    (5.0, "L-FABP liv-/-", 35, 5, 457, 15, 9.2, 1.5),
    (5.0, "L-FABP int-/-", 43, 6, 489, 10, 8.0, 0.9),
    (0.5, "wild-type", 47, 11, 740, 22, 11.3, 2.9),
    (0.5, "L-FABP-/-", 50, 13, 545, 44, 7.9, 1.9),
    (0.5, "I-FABP-/-", 49, 16, 769, 107, 11.4, 2.2),
    (0.1, "wild-type", 75, 44, 662, 163, 8.8, 6.5),
    (0.1, "L-FABP-/-", 72, 22, 560, 49, 5.7, 1.5),
    (0.1, "I-FABP-/-", 84, 31, 802, 196, 7.6, 3.7),
]
for dose, geno, t12, t12sd, vd, vdsd, cl, clsd in MOD:
    add(study="Modaresi et al.", year=2025, pmid="40828089",
        doi="10.1021/acs.chemrestox.5c00199", species="mouse",
        strain="C57BL/6J", genotype=geno, chemical="PFOS",
        design=f"single oral gavage {dose} mg/kg, blood to 65 d",
        endpoint="t1/2 (d) | Vd/F (mL/kg) | CL/F (mL/kg/d)",
        result=f"{t12} +/- {t12sd} | {vd} +/- {vdsd} | {cl} +/- {clsd}",
        value=f"{t12};{vd};{cl}", units="d;mL/kg;mL/kg/d",
        bears_on="Table 1. Vd/F and CL/F are APPARENT (divided by "
                 "bioavailability F), so they are not directly comparable "
                 "with the IV-derived values the rodent models use.")

add(study="Modaresi et al.", year=2025, pmid="40828089",
    doi="10.1021/acs.chemrestox.5c00199", species="mouse",
    strain="C57BL/6J", genotype="all genotypes", chemical="PFOS",
    design="single oral gavage, 65 d", endpoint="FABP deletion effect",
    result="NO significant difference in t1/2, Vd, CL, tissue distribution "
           "or excretion across any genotype at any of three doses",
    value="", units="null result",
    bears_on="KILLS THE MAIN RIVAL TO ALBUMIN. L-FABP is up to 5% of liver "
             "cytosolic protein and binds PFAS at Kd 38-879 uM, and in "
             "vitro work made it the leading candidate for hepatic "
             "retention. Deleting it changes nothing in vivo.")

add(study="Modaresi et al.", year=2025, pmid="40828089",
    doi="10.1021/acs.chemrestox.5c00199", species="mouse",
    strain="C57BL/6J", genotype="all", chemical="PFOS",
    design="single oral gavage 5 and 0.5 mg/kg, urine and faeces to 65 d",
    endpoint="faeces:urine ratio",
    result="faeces 4-5x higher than urine; authors cite ~5 for rat and "
           "3.65 for human",
    value="4.5", units="faeces/urine ratio -> implied s ~ 0.18",
    bears_on="CONFLICTS WITH CHANG 2012. Chang's rat IV arm gives urine "
             "30.2% against faeces 12.6%, i.e. s = 0.71 and a faeces:urine "
             "ratio of 0.42 -- twelve-fold the other way. Modaresi is ORAL. "
             "See db/rodent_route_split.csv and the note below; this is "
             "recorded as a conflict, not averaged.")

add(study="Modaresi et al.", year=2025, pmid="40828089",
    doi="10.1021/acs.chemrestox.5c00199", species="mouse",
    strain="C57BL/6J", genotype="wild-type", chemical="PFOS",
    design="0.1 vs 0.5 vs 5 mg/kg", endpoint="DOSE-DEPENDENT half-life",
    result="t1/2 36 d at 5 mg/kg, 47 d at 0.5, 75 d at 0.1 -- half-life "
           "roughly DOUBLES as dose falls 50-fold",
    value="36;47;75", units="d at 5;0.5;0.1 mg/kg",
    bears_on="A CAVEAT ON EVERY SINGLE-DOSE HALF-LIFE THIS PROJECT USES. "
             "Fan 2026 reports the same phenomenon for rat PFBA with an "
             "explicit Michaelis-Menten term. If rodent half-lives are "
             "dose-dependent, a half-life is not a compound property and "
             "the dose it was measured at belongs beside it.")

add(study="Modaresi et al.", year=2025, pmid="40828089",
    doi="10.1021/acs.chemrestox.5c00199", species="mouse",
    strain="C57BL/6J", genotype="L-FABP-/- vs wild-type", chemical="19 PFAS",
    design="C18 SPME liver partition coefficients",
    endpoint="K_liver, knockout vs wild-type",
    result="within 20% for 15 of 19 PFAS; PFDS +32%, PFNS +55%, "
           "10:2 FTS +26%, FOSA -21%",
    value="", units="% difference",
    bears_on="The four exceptions all carry sulfonate or sulfonamide head "
             "groups -- the same structural class the sweep found is "
             "N-glucuronidated (Dukes 2024). Sulfonamides are anomalous in "
             "two independent ways.")

# ---------------------------------------------------------------------------
# Juhasz AL et al. (2025) Environ Int 195:109232.  PMID 39721568.
# doi:10.1016/j.envint.2024.109232
# Sprague-Dawley rat, single gavage 0.2-2000 ug/kg, blood/organs/excreta
# to 120 h, with matched IV arm at ~20 ug/kg.
# ---------------------------------------------------------------------------
JUH = [
    ("PFOA", "AUC", "100.3 +/- 23.4"),
    ("PFOA", "urinary excretion", "94.7 +/- 26.6"),
    ("PFOS", "liver accumulation", "102.9 +/- 15.6"),
    ("PFHxS", "AUC", "88.3 +/- 15.1"),
    ("PFHxS", "urinary excretion", "90.9 +/- 7.3"),
]
for cmpd, basis, val in JUH:
    add(study="Juhasz et al.", year=2025, pmid="39721568",
        doi="10.1016/j.envint.2024.109232", species="rat",
        strain="Sprague-Dawley", genotype="wild-type", chemical=cmpd,
        design="oral gavage vs IV, ~20 ug/kg, excreta to 120 h",
        endpoint=f"absolute oral bioavailability, by {basis}",
        result=f"{val} %", value=val.split()[0], units="% bioavailability",
        bears_on="ABSORPTION IS ESSENTIALLY COMPLETE. This matters more "
                 "than it looks: if oral bioavailability is ~100%, then "
                 "faecal PFAS after an oral dose is biliary rather than "
                 "unabsorbed, which removes the standard explanation for "
                 "why oral and IV mass balances disagree.")

add(study="Juhasz et al.", year=2025, pmid="39721568",
    doi="10.1016/j.envint.2024.109232", species="rat",
    strain="Sprague-Dawley", genotype="wild-type", chemical="PFOA, PFHxS",
    design="single gavage 0.2-2000 ug/kg", endpoint="dose-linearity",
    result="linear dose response for AUC (PFOA, PFHxS), liver accumulation "
           "(PFOS) and urinary excretion (PFOA, PFHxS) over 4 orders of "
           "magnitude",
    value="", units="qualitative",
    bears_on="COUNTERWEIGHT TO THE DOSE-DEPENDENCE ABOVE. Juhasz find "
             "linearity in rat to 120 h where Modaresi find dose-dependent "
             "half-lives in mouse to 65 d. Different species, different "
             "windows, different endpoints -- but the two should not be "
             "cited together without noting they disagree.")

OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(ROWS[0].keys()))
    w.writeheader()
    w.writerows(ROWS)

print(f"wrote {OUT}  ({len(ROWS)} rows)")
for s in ("Kaye et al.", "Modaresi et al.", "Juhasz et al."):
    print(f"  {s:18s} {sum(1 for r in ROWS if r['study'] == s)} rows")
print()
print("HEADLINES:")
print("  albumin KO  -> plasma PFOS DOWN, liver UP        (premise supported)")
print("  FABP KO     -> nothing changes, 3 doses, 4 lines (rival eliminated)")
print("  mouse PFOS  -> faeces 4-5x urine, s ~ 0.18       (CONFLICTS with")
print("                 Chang 2012 rat IV, s = 0.71)")
print("  dose        -> mouse PFOS t1/2 36 d @5 mg/kg -> 75 d @0.1 mg/kg")
