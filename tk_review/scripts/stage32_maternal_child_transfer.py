#!/usr/bin/env python3
"""Maternal-child PFAS transfer: distribution coefficients and mechanism
(Stage 32).

    python3 -I scripts/stage32_maternal_child_transfer.py

Writes db/materno_fetal_coefficients.csv, db/materno_fetal_summary.csv,
db/materno_fetal_mechanism.csv. Idempotent.

WHAT THIS COMPILES. Two distribution coefficients, read from the primary
literature and kept separate because they are not the same quantity:

    R_CM  cord serum : maternal serum      ("transplacental transfer
                                            efficiency", TTE / PTE / C:T3)
    R_BM  breast milk : maternal serum     ("breastfeeding transfer
                                            efficiency", M:T3 / M/P ratio)

EVERY VALUE IS A CONCENTRATION RATIO BETWEEN TWO MATRICES SAMPLED ONCE,
not a transfer rate and not a clearance. A ratio above 1 does not mean the
fetus receives more than the mother has; it means the fetal compartment has
concentrated the compound relative to maternal serum at the moment of
sampling. Several studies report values above 1, so this distinction is not
academic.

THREE RESERVATIONS THAT APPLY TO THE WHOLE TABLE.
1. The denominators differ. Some studies use third-trimester maternal
   serum, some serum at delivery. Maternal PFAS fall through pregnancy by
   roughly 15-21% (Nielsen 2020), so a third-trimester denominator gives a
   systematically different ratio from a delivery denominator.
2. Whole blood and serum are not interchangeable, and at least one study
   (Liu 2024) reports cord WHOLE BLOOD.
3. Milk ratios depend on when in lactation milk was taken; colostrum is not
   mature milk, and PFAS in milk decline over the lactation period (EFSA
   2020).

WHY THE SHAPE MATTERS MORE THAN ANY SINGLE NUMBER. The compiled values are
curvilinear in chain length -- short and long chains transfer better than
intermediate ones -- and this U shape is the one thing reported
consistently across cohorts in China, Korea, Sweden, Norway and Spain.
Gao et al. 2019 measured dissociation constants of serum protein-PFAS
complexes in the same subjects and found them correlated with transfer
efficiency at r = 0.92 (albumin), 0.89 (whole serum protein) and 0.86
(L-FABP), which makes binding the leading candidate explanation and ties
this compartment to the albumin work in this project.
"""
import csv
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent.parent

# ---------------------------------------------------------------- data
# Each row read from the cited primary source. stat says what the number is.
# nC is total carbons. Values are dimensionless concentration ratios.
COEFF = [
    # ---- R_CM, cord serum : maternal serum ----------------------------
    # Xu 2024, Shanghai Maternal-Child Pairs, 988 cord/maternal pairs.
    # Denominator is THIRD-TRIMESTER serum (30-34 wk), stated in the paper.
    ("R_CM", "PFOA", 8, "carboxylate", 0.75, "median", "human", 988,
     "Xu 2024 (Shanghai)", "10.1016/j.eehl.2024.04.007",
     "C:T3; third-trimester denominator"),
    ("R_CM", "PFBA", 4, "carboxylate", 1.00, "median (approx, text)",
     "human", 988, "Xu 2024 (Shanghai)", "10.1016/j.eehl.2024.04.007",
     "reported as 'close to 1.00'"),
    # Gao 2019, Beijing, 132 pairs. Short-chain PTEs first reported here.
    ("R_CM", "PFBA", 4, "carboxylate", 1.46, "mean", "human", 132,
     "Gao 2019 (Beijing)", "10.1021/acs.est.9b00715", "PTE 146%"),
    ("R_CM", "PFPeA", 5, "carboxylate", 1.18, "mean", "human", 132,
     "Gao 2019 (Beijing)", "10.1021/acs.est.9b00715", "PTE 118%"),
    ("R_CM", "PFHxA", 6, "carboxylate", 1.10, "mean", "human", 132,
     "Gao 2019 (Beijing)", "10.1021/acs.est.9b00715", "PTE 110%"),
    ("R_CM", "PFBS", 4, "sulfonate", 0.97, "mean", "human", 132,
     "Gao 2019 (Beijing)", "10.1021/acs.est.9b00715", "PTE 97%"),
    # Kang 2021, Korean parent-infant triads, 62 pairs.
    ("R_CM", "PFOA", 8, "carboxylate", 0.32, "mean", "human", 62,
     "Kang 2021 (Korea)", "10.3390/toxics9070168", ""),
    ("R_CM", "PFHxS", 6, "sulfonate", 0.36, "mean", "human", 62,
     "Kang 2021 (Korea)", "10.3390/toxics9070168", ""),
    ("R_CM", "PFOS", 8, "sulfonate", 0.12, "mean", "human", 62,
     "Kang 2021 (Korea)", "10.3390/toxics9070168", ""),
    # Noren 2025, Ronneby Mother-Child Cohort, 200 dyads, high exposure.
    ("R_CM", "PFHxS", 6, "sulfonate", 0.68, "median", "human", 200,
     "Noren 2025 (Ronneby)", "10.1038/s41370-025-00758-2",
     "highest TTE in that cohort; contaminated drinking water"),
    ("R_CM", "PFOS", 8, "sulfonate", 0.33, "median", "human", 200,
     "Noren 2025 (Ronneby)", "10.1038/s41370-025-00758-2",
     "n-PFOS (linear) isomer; lowest in that cohort"),
    # Yang 2016, Beijing Prenatal Exposure Study, 157 pairs.
    ("R_CM", "PFOA", 8, "carboxylate", 0.65, "median", "human", 157,
     "Yang 2016 (Beijing)", "10.1038/srep21699", "highest of the set"),
    ("R_CM", "PFDA", 10, "carboxylate", 0.25, "median", "human", 157,
     "Yang 2016 (Beijing)", "10.1038/srep21699", "lowest of the set"),

    # ---- R_BM, breast milk : maternal serum ---------------------------
    # Xu 2024, 551 milk samples, same cohort as the R_CM rows above.
    ("R_BM", "PFBA", 4, "carboxylate", 3.31, "median", "human", 551,
     "Xu 2024 (Shanghai)", "10.1016/j.eehl.2024.04.007",
     "EXCEEDS its own R_CM; the only compound that does"),
    ("R_BM", "PFHxS", 6, "sulfonate", 0.26, "median", "human", 551,
     "Xu 2024 (Shanghai)", "10.1016/j.eehl.2024.04.007", ""),
    ("R_BM", "PFOS", 8, "sulfonate", 0.07, "median", "human", 551,
     "Xu 2024 (Shanghai)", "10.1016/j.eehl.2024.04.007", ""),
    # Karrman 2007, Sweden, 12 matched milk/serum pairs. BOTH sulfonates
    # were measured in every pair; only PFOS was entered here originally.
    # Table 3: PFOS serum mean 20.7, milk mean 0.201 ng/mL; PFHxS serum
    # mean 4.7, milk mean 0.085 ng/mL. The paper rounds the ratios to
    # 0.01:1 and 0.02:1 and notes the PFHxS regression slope is steeper.
    ("R_BM", "PFOS", 8, "sulfonate", 0.01, "mean", "human", 12,
     "Karrman 2007 (Sweden)", "10.1289/ehp.9491",
     "milk ~1% of serum; strong serum-milk correlation r2=0.7"),
    ("R_BM", "PFHxS", 6, "sulfonate", 0.0181, "mean (0.085/4.7 ng/mL)",
     "human", 12, "Karrman 2007 (Sweden)", "10.1289/ehp.9491",
     "paper reports M:S 0.02:1; medians give 0.070/4.0 = 0.0175; "
     "serum-milk regression r2 = 0.8, detected in all 12 pairs"),
    # Zheng 2022, 60 matched triads. PFBS is the exception noted in text.
    ("R_BM", "PFBS", 4, "sulfonate", 0.86, "median", "human", 60,
     "Zheng 2022", "10.1016/j.scitotenv.2021.152446",
     "high by BOTH routes: R_CM 0.89 and R_BM 0.86"),
    # EFSA 2020: the values actually USED as PBPK parameters, not measured.
    ("R_BM", "PFOS", 8, "sulfonate", 0.015, "PBPK parameter", "human", 0,
     "EFSA 2020 CONTAM", "10.2903/j.efsa.2020.6223",
     "model input for PFHxS and PFOS; derived from median of literature"),
    ("R_BM", "PFOA", 8, "carboxylate", 0.03, "PBPK parameter", "human", 0,
     "EFSA 2020 CONTAM", "10.2903/j.efsa.2020.6223",
     "model input for PFOA and PFNA"),
    # Blomberg 2023, Ronneby, 126 mothers, matched serum/colostrum/milk.
    # Reports a RANGE of medians across 7 PFAS rather than per-compound
    # values in the abstract, so the bounds are entered, flagged as such.
    ("R_BM", "range of 7 PFAS", 0, "mixed", 0.009, "median, lower bound",
     "human", 126, "Blomberg 2023 (Ronneby)", "10.1289/EHP11000",
     "TE 0.9%; higher for carboxylic acids than sulfonates"),
    ("R_BM", "range of 7 PFAS", 0, "mixed", 0.043, "median, upper bound",
     "human", 126, "Blomberg 2023 (Ronneby)", "10.1289/EHP11000",
     "TE 4.3%; same cohort as Noren 2025's R_CM values"),
    # Zhang 2024, 76 women, milk at 0.5, 1 and 3 months.
    ("R_BM", "range of 31 PFAS", 0, "mixed", 0.002, "median, lower bound",
     "human", 76, "Zhang 2024", "10.1021/acs.est.3c09538",
     "TE 0.20% at 0.5 months"),
    ("R_BM", "range of 31 PFAS", 0, "mixed", 0.169, "median, upper bound",
     "human", 76, "Zhang 2024", "10.1021/acs.est.3c09538",
     "TE 16.9% at 0.5 months"),
    # Eick 2025, Thailand farmworkers, milk at 9.5 and 11.5 months.
    ("R_BM", "PFOS", 8, "sulfonate", 0.0703, "mean", "human", 46,
     "Eick 2025 (Thailand)", "10.1016/j.ijheh.2024.114492",
     "7.03% at 9.5 months; 5.83% at 11.5 months"),
    # Fujii 2020, MOUSE, milk drawn directly with a milking device.
    ("R_BM", "PFOA", 8, "carboxylate", 0.32, "observed M/P", "mouse", 0,
     "Fujii 2020 (mouse)", "10.3390/toxics8020023", "C8"),
    ("R_BM", "PFNA", 9, "carboxylate", 0.30, "observed M/P", "mouse", 0,
     "Fujii 2020 (mouse)", "10.3390/toxics8020023", "C9"),
    ("R_BM", "PFDA", 10, "carboxylate", 0.17, "observed M/P", "mouse", 0,
     "Fujii 2020 (mouse)", "10.3390/toxics8020023", "C10, minimum"),
    ("R_BM", "PFUnDA", 11, "carboxylate", 0.21, "observed M/P", "mouse", 0,
     "Fujii 2020 (mouse)", "10.3390/toxics8020023", "C11"),
    ("R_BM", "PFDoDA", 12, "carboxylate", 0.32, "observed M/P", "mouse", 0,
     "Fujii 2020 (mouse)", "10.3390/toxics8020023", "C12"),
    ("R_BM", "PFTriDA", 13, "carboxylate", 0.49, "observed M/P", "mouse", 0,
     "Fujii 2020 (mouse)", "10.3390/toxics8020023", "C13, maximum"),
]

# ------------------------------------------------------------------ admission
# Which rows may be used as a measured human coefficient, and why not.
#
# Three classes are refused by RULE, because of what the row is:
#   - species other than human
#   - a "range of N PFAS" summary row, which has no single compound
#   - statistic "PBPK parameter", which is a model INPUT, not a measurement
#
# Everything else is admitted unless it is named below, with its reason.
# The reasons are stated here and printed, rather than being applied
# silently in the consumer script, so that a reader can disagree with one.
NOT_ADMITTED = {
    ("R_BM", "PFBA", "Xu 2024 (Shanghai)"): (
        "above the physical ceiling for passive partitioning, and "
        "unconfirmed",
        "A milk:serum ratio of 3.31 is above the ceiling that passive "
        "partitioning allows. Milk carries roughly 0.4 g/L serum albumin "
        "against 38 g/L in serum (Lonnerdal 1976), and PFBA is the weakest "
        "albumin binder in this set, so the two limiting cases both bound "
        "the ratio near or below 1: an albumin-partitioning solute tracks "
        "the albumin ratio (~0.01), an unbound one tracks the water "
        "fractions (~0.9). A value of 3.3 requires milk to concentrate "
        "PFBA against serum, and no transporter has been proposed that "
        "would. It also exceeds its own cord:maternal ratio (1.0-1.46), "
        "which is a partition into a matrix with near-maternal albumin and "
        "so should be the larger of the two. Separately, PFBA is the "
        "hardest PFAS to quantify in milk: Hill 2022 reports a method "
        "detection limit of 144 ng/L for PFBA against 0.8-22 ng/L for the "
        "other 26 analytes, and PFBA is the most frequently detected PFAS "
        "in blanks and in retail and bovine milk. With a 3-day half-life "
        "the serum denominator is also near its own limit, so the quotient "
        "is two poorly determined numbers with a one-sided bias. No second "
        "source reports a human PFBA milk:serum ratio."),
}


def admission(row):
    """Return (admitted, short reason, full reason) for one coefficient row.

    admitted is 'yes' or 'no'; both reasons are '' when admitted.
    """
    if row["species"] != "human":
        return "no", "not human", "not human: %s" % row["species"]
    if str(row["chemical"]).startswith("range"):
        return ("no", "summary row",
                "summary row spanning several PFAS, no single compound")
    if row["statistic"] == "PBPK parameter":
        return ("no", "a PBPK model input, not a measurement",
                "a PBPK model input, not a measurement; retained for "
                "comparison with what was measured")
    key = (row["coefficient"], row["chemical"], row["source"])
    if key in NOT_ADMITTED:
        return ("no",) + NOT_ADMITTED[key]
    return "yes", "", ""


# Mechanism rows: what is claimed, by whom, and how strong the evidence is.
MECH = [
    ("placenta", "OAT4 (SLC22A11)", "basal, fetal-facing syncytiotrophoblast",
     "Kummu 2015: OAT4 protein correlated NEGATIVELY with the transfer index "
     "of PFOA and PFOS in ex vivo dual-recirculating human placental "
     "perfusion", "n = 4 placentas; correlation only",
     "10.1016/j.placenta.2015.07.119",
     "DIRECTION IS UNRESOLVED: the assigned localisation implies transfer "
     "toward the fetus, the measured correlation implies OAT4 limits it"),
    ("placenta", "OAT4 (SLC22A11)", "syncytiotrophoblast",
     "Xu 2024 interpretation: stronger PFAS-OAT4 binding restricts "
     "fetal-to-maternal return, raising placental tissue concentrations",
     "molecular docking, not measurement",
     "10.1016/j.eehl.2024.04.007",
     "opposite sign to Kummu's empirical correlation; both are weak evidence"),
    ("placenta", "P-glycoprotein", "apical",
     "Xu 2024: P-gp acts as an efflux pump moving PFAS from placenta back "
     "to maternal blood", "molecular docking plus literature",
     "10.1016/j.eehl.2024.04.007", ""),
    ("placenta", "MRP2", "brush border membrane",
     "Li 2020: MRP2 mRNA positively associated with TTE of linear and "
     "branched PFOS in full-term delivery, non-significant and negative in "
     "preterm", "mRNA expression association, n = 187 term / 86 preterm",
     "10.1021/acs.est.0c00829",
     "association reverses sign between preterm and term"),
    ("placenta", "BCRP", "apical",
     "Kummu 2015: BCRP appears independent of PFOA and PFOS transfer",
     "ex vivo perfusion", "10.1016/j.placenta.2015.07.119", ""),
    ("maternal kidney", "OAT4 (SLC22A11)", "proximal tubule, apical",
     "Nielsen 2020: tubular reabsorption of PFAS in humans is extremely "
     "effective and is the critical determinant of renal clearance; it is "
     "active and governed by OAT4, whose activity may change in pregnancy",
     "review statement, mechanism established elsewhere",
     "10.1186/s12940-020-00626-6",
     "THIS is reabsorption in the strict sense. OAT4 is absent from the rat "
     "and mouse genomes (Thakur 2024), so rodents cannot model it"),
    ("fetus", "amniotic fluid recirculation", "fetal kidney to gut",
     "Hudson 2023: compounds renally excreted by the fetus recirculate "
     "through amniotic fluid and are reabsorbed by fetal swallowing. PFOS "
     "is measurable in human amniotic fluid (median 1.1 ng/mL, Jensen 2012)",
     "mechanism established for drugs; amniotic:maternal RATIOS now measured "
     "in humans (Zhang 2026, Chengdu, 47 pairs, 24 PFAS) but the FLUX around "
     "the loop still not quantified", "10.3389/fphar.2023.1111601",
     "pregnancy PBPK models (Loccisano 2013, Verner 2015) carry an amniotic "
     "fluid compartment. Zhang 2026 measured maternal serum, cord serum, "
     "amniotic fluid, maternal urine, infant urine and milk in the same 47 "
     "pairs, with OBS dominant in amniotic fluid - so the compartment is no "
     "longer unmeasured, only the recirculation rate is"),
    ("infant kidney", "immature renal clearance", "proximal tubule",
     "Yao 2023: estimated infant half-lives of long-chain PFCAs (>C8) are "
     "3- to 8-fold longer than adult values; infant PFOA renal clearance "
     "median 0.049 mL/kg/day against 0.061-0.180 in adult studies",
     "paired cord blood and urine, single time point, V_d borrowed from "
     "rodents", "10.1289/EHP11403",
     "the authors flag that assuming renal = total clearance overestimates "
     "half-life, and that rodent V_d may not transfer"),
    ("infant", "postnatal GFR maturation", "whole body",
     "Kim 2026: two-compartment PBPK with postnatal GFR maturation; "
     "immature renal clearance substantially prolongs infant internal "
     "PFAS half-lives", "model", "10.1021/acs.est.6c05230", ""),
    ("maternal serum", "albumin and GFR", "not applicable",
     "Pan 2017: cord serum albumin positively associated with transfer "
     "(+1.1 to +4.1% per g/L), maternal serum albumin negatively "
     "(-2.4 to -4.3% per g/L); lower maternal GFR associated with higher "
     "transfer", "linear regression, 100 paired samples",
     "10.1021/acs.est.6b04590",
     "NOT REPLICATED: Campbell 2026 found no association between transfer "
     "efficiency and maternal albumin or eGFR, and no confounding by them "
     "in g-formula models"),
    ("breast milk", "milk protein binding", "alpha-lactalbumin",
     "Wilson 2026: PFDA alters the structure of alpha-lactalbumin, a major "
     "globular milk protein, and impairs its ability to bind a "
     "physiologically crucial cofactor",
     "in vitro structural study, one compound (PFDA)",
     "10.1021/acs.chemrestox.5c00547",
     "FOUND ONLY BY CITATION CHASING. Raises the possibility that the milk "
     "partition has its own binding determinant, as serum does with albumin, "
     "rather than being simple passive diffusion. No transfer coefficient is "
     "measured, so this bears on mechanism only"),
    ("maternal serum", "protein binding affinity", "not applicable",
     "Gao 2019: dissociation constants of HSA-PFAS, whole-serum-protein-"
     "PFAS and L-FABP-PFAS complexes all correlated with placental transfer "
     "efficiency; r = 0.92, 0.89 and 0.86 respectively (p < 0.01)",
     "21 PFAS, 132 paired sera, binding measured in the same study",
     "10.1021/acs.est.9b00715",
     "the strongest quantitative link between binding and transfer in this "
     "literature, and the one that connects to the albumin work here"),
]


def sig(x, n=6):
    if x is None or x == 0:
        return x
    return round(x, -int(math.floor(math.log10(abs(x)))) + (n - 1))


def gmean(vs):
    return 10 ** (sum(math.log10(v) for v in vs) / len(vs))


def main():
    bar = "=" * 78
    rows = [dict(coefficient=c, chemical=ch, n_total_carbons=nc,
                 head_group=hg, value=v, statistic=st, species=sp,
                 n_pairs=(n or ""), source=src, doi=doi, note=note)
            for c, ch, nc, hg, v, st, sp, n, src, doi, note in COEFF]
    for r in rows:
        (r["admitted"], r["not_admitted_short"],
         r["not_admitted_reason"]) = admission(r)

    print(bar)
    print("MATERNAL-CHILD PFAS TRANSFER: THE TWO DISTRIBUTION COEFFICIENTS")
    print(bar)
    print("  R_CM = cord serum : maternal serum   (transplacental)")
    print("  R_BM = breast milk : maternal serum  (lactational)")
    print()
    print("  Both are CONCENTRATION RATIOS between two matrices sampled once.")
    print("  Neither is a rate or a clearance, and a value above 1 means the")
    print("  fetal or milk compartment has concentrated the compound, not")
    print("  that more was delivered than the mother held.")
    print()

    for coef, label in (("R_CM", "TRANSPLACENTAL"), ("R_BM", "LACTATIONAL")):
        sub = [r for r in rows if r["coefficient"] == coef]
        hum = [r for r in sub if r["admitted"] == "yes"]
        print(bar)
        print(f"{label}  ({coef}): {len(sub)} values, "
              f"{len({r['source'] for r in sub})} sources")
        print(bar)
        print(f"  {'cmpd':9}{'nC':>3}{'value':>8} use {'statistic':22}"
              f"{'species':8}{'n':>6}  source")
        for r in sorted(sub, key=lambda x: (x["n_total_carbons"],
                                            x["chemical"], x["source"])):
            print(f"  {r['chemical']:9}{r['n_total_carbons']:>3}"
                  f"{r['value']:>8.3f} {'  +' if r['admitted'] == 'yes' else '  -'}"
                  f" {r['statistic']:22}"
                  f"{r['species']:8}{str(r['n_pairs']):>6}  {r['source']}")
        v = [r["value"] for r in hum]
        if v:
            print()
            print(f"  admitted human values span {min(v):.3f} to {max(v):.2f} "
                  f"({max(v)/min(v):.0f}-fold), geometric mean {gmean(v):.3f}")
        print()

    # ---- what is refused, and why
    print(bar)
    print("ROWS NOT ADMITTED AS A MEASURED HUMAN COEFFICIENT")
    print(bar)
    import textwrap
    refused = [r for r in rows if r["admitted"] == "no"]
    byrule = [r for r in refused
              if r["not_admitted_short"] in ("not human", "summary row")]
    print(f"  {len(refused)} of {len(rows)} rows are not admitted. "
          f"{len(byrule)} are refused by rule")
    print("  (non-human species, or a summary row spanning several PFAS).")
    print("  The rest are named individually:")
    print()
    for r in refused:
        if r in byrule:
            continue
        print(f"  {r['coefficient']} {r['chemical']} = {r['value']:g}  "
              f"({r['source']})")
        for line in textwrap.wrap(r["not_admitted_reason"], 72):
            print(f"      {line}")
        print()

    # ---- the disagreements, which are the point
    print(bar)
    print("WHERE THE SOURCES DISAGREE, AND BY HOW MUCH")
    print(bar)
    import collections
    byc = collections.defaultdict(list)
    for r in rows:
        if r["admitted"] == "yes":
            byc[(r["coefficient"], r["chemical"])].append(
                (r["value"], r["source"]))
    disag = []
    for (coef, ch), vs in sorted(byc.items()):
        if len(vs) < 2:
            continue
        lo, hi = min(vs), max(vs)
        disag.append(dict(coefficient=coef, chemical=ch, n_sources=len(vs),
                          lowest=lo[0], highest=hi[0],
                          spread_fold=sig(hi[0] / lo[0], 4),
                          sources=" | ".join(f"{v:g} {s}" for v, s in sorted(vs))))
        print(f"  {coef} {ch}: {lo[0]:g} to {hi[0]:g}  "
              f"({hi[0]/lo[0]:.1f}-fold across {len(vs)} cohorts)")
        for v, s in sorted(vs):
            print(f"      {v:>6.3f}   {s}")
    print()
    print("  These are not measurement errors. The cohorts differ in exposure")
    print("  level, in whether the denominator is third-trimester or delivery")
    print("  serum, and in gestational age at sampling. A single 'transfer")
    print("  coefficient' per compound is therefore not supportable from this")
    print("  literature; a range is.")
    print()

    # ---- the one structural regularity
    print(bar)
    print("THE ONE REGULARITY THAT SURVIVES EVERY COHORT: A U IN CHAIN LENGTH")
    print(bar)
    print("  Reported as curvilinear or U-shaped in: Gao 2019 (complete C4-C13")
    print("  for carboxylates), Pan 2017, Xu 2024 (minimum at PFUnDA, C11),")
    print("  Appel 2022 meta-analysis (39 studies, 20 PFAS), and the")
    print("  McAdam 2023 determinants review. Short AND long chains transfer")
    print("  better than intermediate ones.")
    print()
    print("  Xu 2024 adds the detail that makes it mechanistically readable:")
    print("  the MINIMUM of transfer and the MAXIMUM of binding affinity to")
    print("  L-FABP and P-gp fall at the same compound, PFUnDA. Transfer is")
    print("  lowest exactly where binding is tightest.")
    print()
    print("  AND THE SAME SHAPE IS NOT SEEN IN EVERY ARM. Kim 2011 reports")
    print("  transfer falling 70% per added CF2 across the carboxylates with")
    print("  no upturn, and Hanssen 2013 reports maternal-cord ratios RISING")
    print("  with chain length. So the U is the modal finding, not a law.")
    print()

    # ---- the species gap in the milk arm
    print(bar)
    print("THE MOUSE IS NOT A MODEL FOR HUMAN LACTATIONAL TRANSFER")
    print(bar)
    mm = {r["chemical"]: r["value"] for r in rows
          if r["coefficient"] == "R_BM" and r["species"] == "mouse"}
    hh = {}
    for r in rows:
        if r["coefficient"] == "R_BM" and r["species"] == "human":
            hh.setdefault(r["chemical"], []).append(r["value"])
    shared = sorted(set(mm) & set(hh))
    print(f"  {'cmpd':9}{'mouse M/P':>11}{'human R_BM':>12}{'ratio':>8}"
          f"   human source")
    gaps = []
    for c in shared:
        h = gmean(hh[c])
        gaps.append(mm[c] / h)
        src = "; ".join(sorted({r["source"] for r in rows
                                if r["coefficient"] == "R_BM"
                                and r["species"] == "human"
                                and r["chemical"] == c}))
        print(f"  {c:9}{mm[c]:>11.3f}{h:>12.3f}{mm[c]/h:>8.1f}x   {src}")
    if gaps:
        print()
        if len(gaps) == 1:
            print(f"  ONLY ONE COMPOUND IS MEASURED IN BOTH, and on it the "
                  f"mouse transfers")
            print(f"  PFAS into milk {gaps[0]:.0f}-fold more efficiently than "
                  f"the human. That single")
            print("  comparison is too thin to carry a species claim on its")
            print("  own, and it is weaker still because the human side is")
            print("  EFSA's PBPK model parameter rather than a measurement.")
        else:
            print(f"  The mouse transfers PFAS into milk {min(gaps):.0f}- to "
                  f"{max(gaps):.0f}-fold more efficiently")
            print("  than the human on the compounds measured in both.")
        print()
        print("  THE WIDER COMPARISON IS THE DEFENSIBLE ONE. Every mouse M/P")
        print(f"  ratio Fujii measured ({min(mm.values()):.2f} to "
              f"{max(mm.values()):.2f}, C8 to C13) lies above every")
        print(f"  human R_BM reported here for a long-chain compound "
              f"({min(v for c,vs in hh.items() for v in vs if c in ('PFOA','PFOS')):.3f} to "
              f"{max(v for c,vs in hh.items() for v in vs if c in ('PFOA','PFOS')):.3f}).")
        print("  Fujii drew mouse milk directly with a milking device, so the")
        print("  gap is not a sampling artefact on the animal side.")
    print()
    print("  AND THE MOUSE CHAIN-LENGTH PATTERN IS ITS OWN. Across C8 to C13")
    print(f"  the mouse M/P ratios run "
          f"{', '.join(f'{mm[c]:.2f}' for c in sorted(mm, key=lambda x: [r['n_total_carbons'] for r in rows if r['chemical']==x and r['species']=='mouse'][0]))},")
    print("  a shallow U with its minimum at C10 and a span of only")
    print(f"  {max(mm.values())/min(mm.values()):.1f}-fold. Fujii's own conclusion is that the")
    print("  M/P ratio is NOT related to lipophilicity. Meanwhile the")
    print("  relative daily intake delivered to the pups rose monotonically")
    print("  with chain length, 4.16 to 10.49, because the long chains are")
    print("  cleared more slowly, not because more of them enter the milk.")
    print()
    print("  SO TWO QUANTITIES THAT ARE EASY TO CONFLATE MOVE IN DIFFERENT")
    print("  DIRECTIONS: what fraction of maternal serum reaches the milk")
    print("  (flat, ~0.2-0.5 in mouse) and what dose the pup accumulates")
    print("  (rising with chain length). Only the second tracks chain length.")
    print()

    # ---- mechanism
    mrows = [dict(compartment=c, mechanism=m, localisation=loc, claim=cl,
                  evidence=ev, doi=doi, caveat=cav)
             for c, m, loc, cl, ev, doi, cav in MECH]
    print(bar)
    print("THE WORD 'REABSORPTION' COVERS THREE DIFFERENT PROCESSES HERE")
    print(bar)
    print("  They are worth separating because only one of them is")
    print("  reabsorption in the renal sense.")
    print()
    print("  1. MATERNAL RENAL TUBULAR REABSORPTION, via OAT4. This is the")
    print("     strict sense, and it is the process this project has already")
    print("     quantified: human tubular factors of 0.0066 to 0.093, i.e.")
    print("     98-99.5% of the filtered load returned to blood. OAT4 is")
    print("     absent from the rat and mouse genomes. Pregnancy raises GFR")
    print("     by about 50% by the third trimester, and Nielsen 2020 notes")
    print("     OAT4 activity may itself change, so the maternal tubular")
    print("     factor is not necessarily the non-pregnant one.")
    print()
    print("  2. FETAL AMNIOTIC RECIRCULATION. The fetus excretes into")
    print("     amniotic fluid, swallows it, and reabsorbs solute through the")
    print("     gut. PFOS is measurable in human amniotic fluid (median")
    print("     1.1 ng/mL, Jensen 2012) and pregnancy PBPK models carry an")
    print("     amniotic compartment, but the loop has never been quantified")
    print("     for PFAS. This is a genuine gap rather than a settled")
    print("     mechanism.")
    print()
    print("  3. INFANT INTESTINAL AND RENAL HANDLING. Milk PFAS are nearly")
    print("     completely absorbed, and infant renal clearance is immature:")
    print("     Yao 2023 estimates long-chain PFCA half-lives 3- to 8-fold")
    print("     longer than adult. So the same milk concentration delivers a")
    print("     larger internal dose to an infant than to an adult.")
    print()
    print(f"  {'compartment':16}{'mechanism':22}evidence strength")
    for r in mrows:
        print(f"  {r['compartment']:16}{r['mechanism'][:22]:22}"
              f"{r['evidence'][:40]}")
    print()
    print("  THE PLACENTAL DIRECTION IS UNRESOLVED AND SHOULD NOT BE STATED")
    print("  AS SETTLED. Kummu 2015 measured OAT4 protein against transfer")
    print("  index in ex vivo perfused human placenta and found a NEGATIVE")
    print("  correlation, i.e. OAT4 limiting fetal transfer -- on n = 4.")
    print("  Xu 2024 argues from docking that OAT4 restricts the return leg")
    print("  instead. These have opposite signs and both rest on weak")
    print("  evidence. Placental OAT4 is therefore NOT a straightforward")
    print("  analogue of renal reabsorption, and this compilation does not")
    print("  treat it as one.")
    print()

    # ---- the link to this project
    print(bar)
    print("WHAT THIS ADDS TO THE WORK ALREADY IN HAND")
    print(bar)
    print("  Gao 2019 is the result that connects the two. In 132 paired")
    print("  sera, with binding measured in the same study, the dissociation")
    print("  constants of PFAS complexes correlated with placental transfer")
    print("  efficiency at r = 0.92 (albumin), 0.89 (whole serum protein) and")
    print("  0.86 (L-FABP). That is a far stronger binding-outcome")
    print("  association than anything in the renal arm, where binding")
    print("  carries 3-8% of the rat/human half-life ratio.")
    print()
    print("  SO THE TWO COMPARTMENTS BEHAVE DIFFERENTLY, AND THAT IS")
    print("  INTERESTING RATHER THAN CONTRADICTORY. Placental transfer is a")
    print("  partition across a barrier, where the unbound fraction is")
    print("  directly the thing that moves, so binding should dominate.")
    print("  Renal elimination adds an active tubular step that binding does")
    print("  not touch, which is why binding is a minority there. The same")
    print("  albumin data predict one well and the other badly, for a")
    print("  reason.")
    print()
    print("  AND OAT4 APPEARS IN BOTH, WHICH BEARS ON THE PAPER'S CENTRAL")
    print("  CLAIM. The transporter that carries six of the measured human")
    print("  renal clearances, and that is absent from both rodent genomes,")
    print("  is also expressed in human placenta. If placental handling of")
    print("  PFAS depends on it to any degree, then rodent studies are")
    print("  mechanistically uninformative about human maternal-fetal")
    print("  transfer for the same genomic reason they are uninformative")
    print("  about human renal reabsorption. That is an extension of the")
    print("  argument, not a new argument -- and it is currently supported")
    print("  by n = 4.")
    print()

    out = [
        ("materno_fetal_coefficients.csv", rows,
         ["coefficient", "chemical", "n_total_carbons", "head_group", "value",
          "statistic", "species", "n_pairs", "source", "doi", "note",
          "admitted", "not_admitted_short", "not_admitted_reason"]),
        ("materno_fetal_summary.csv", disag,
         ["coefficient", "chemical", "n_sources", "lowest", "highest",
          "spread_fold", "sources"]),
        ("materno_fetal_mechanism.csv", mrows,
         ["compartment", "mechanism", "localisation", "claim", "evidence",
          "doi", "caveat"]),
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
