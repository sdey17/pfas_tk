#!/usr/bin/env python3
"""Export the minimal tidy dataset the albumin-TK notebooks need.

    python3 -I scripts/export_notebook_data.py

Writes six CSVs into ../Data (repo root), so that a notebook sitting in
tk_review/notebooks/ reaches them at ../../Data. Idempotent.

WHY THIS EXISTS. The notebooks used to read db/ directly, which meant each
one carried unit-conversion and filtering logic before it could do any
science. All of that is done once here instead, so the notebooks open a CSV
and start. Every filter applied is named in Data/PROVENANCE.md.

Nothing here is new data. Each output is a projection of a db/ table, and
two tables the notebooks used to read (human_tubular_factor.csv,
human_tk_models.csv) are deliberately NOT exported: they are pipeline
outputs, and the notebooks now recompute them from these sources, which is
the point of a derivation.
"""
import csv
import math
import pathlib

import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent.parent      # tk_review/
DB = HERE / "db"
OUT = HERE.parent / "Data"                                 # repo-root/Data


def rows(path):
    with (DB / path).open() as fh:
        return list(csv.DictReader(fh))


def write(name, header, data):
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / name).open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(data)
    print("wrote Data/%-28s %4d rows" % (name, len(data)))


def gmean(v):
    return 10 ** (sum(math.log10(x) for x in v) / len(v))


# ---------------------------------------------------------------- human TK
# Source: db/species_decomposition.csv (Stage 15). Human columns only; that
# table repeats each compound once per animal comparison, so dedupe on first.
seen, tk = set(), []
for r in rows("species_decomposition.csv"):
    c = r["chemical"]
    if c in seen:
        continue
    seen.add(c)
    tk.append([c, r["n_total_carbons"], r["t_half_human_d"], r["vd_human"],
               r["cl_human"], r["fu_human"]])
# PFHpS is not in species_decomposition.csv (no animal comparison exists
# for it), so it is added here. Only n_carbons and fu_ryu are read from this
# table now; the half-life, volume and clearance all come from the adopted
# tables below. Ryu 2024 does NOT cover PFHpS, so fu_ryu is blank and PFHpS
# is absent from every measured-f_u model.
tk.append(["PFHpS", "7", "", "", "", ""])
write("human_tk.csv",
      ["chemical", "n_carbons", "t_half_d", "vd_mL_kg", "cl_mL_d_kg", "fu_ryu"],
      sorted(tk))

# ------------------------------------------------------------- human f_u
# Source: db/human_fu_comparison.csv (Stage 9). The four independent human
# binding datasets, one column each; blank where that study lacks the compound.
fu = [[r["chemical"], r["n_carbons"], r["smeltz_UC"], r["ryu"], r["argoul"],
       r["fischer_derived"]] for r in rows("human_fu_comparison.csv")]
write("human_fu_sources.csv",
      ["chemical", "n_carbons", "smeltz", "ryu", "argoul", "fischer"],
      sorted(fu))


# ----------------------------------------------------------- albumin K_a
# Source: db/protein_binding.csv. Human serum albumin rows only. Units differ
# by study (log K_a, M^-1, or a K_d in uM/mM/M), so they are normalised to
# M^-1 here, once, instead of in every notebook.
def ka_in_M(r):
    u_ka = (r["ka_units"] or "").lower()
    u_kd = (r["kd_units"] or "").lower()
    if r["ka"]:
        try:
            v = float(r["ka"])
        except ValueError:
            return None
        if u_ka.startswith("log"):
            return 10 ** v
        if u_ka.startswith("m^-1"):
            return v
        return None
    if r["kd"]:
        try:
            v = float(r["kd"])
        except ValueError:
            return None
        f = {"um": 1e-6, "mm": 1e-3, "m": 1.0}.get(u_kd)
        return 1.0 / (v * f) if f and v else None
    return None


# Human AND rat: notebook 2 fits both species, and the rat arm is the result
# there (one paper's two methods give slopes of opposite sign).
ka = []
for r in rows("protein_binding.csv"):
    if "ALBUMIN" not in r["protein"].upper():
        continue
    if r["protein_species"] not in ("human", "rat"):
        continue
    k = ka_in_M(r)
    if k and k > 0:
        ka.append([r["chemical"], r["protein_species"], r["study"], r["year"],
                   r["method"], "%.6g" % k])
write("albumin_ka.csv",
      ["chemical", "species", "study", "year", "method", "ka_M"], sorted(ka))

# ------------------------------------------------------------ rat half-life
# Source: db/species_decomposition.csv, the human/rat rows. One study per
# compound, male, lowest dose; the study is named so the join can be checked.
rat = [[r["chemical"], r["t_half_animal_d"], r["animal_source"]]
       for r in rows("species_decomposition.csv")
       if r["comparison"] == "human/rat"]
write("rat_half_life.csv", ["chemical", "t_half_d", "source"], sorted(rat))

# ------------------------------------------------ protein-water partition
# Source: db/combined/binding.csv, measure == "log D", human. Carries albumin
# AND gamma-globulin, which is what makes the within-study comparison in
# Test 2 possible. The study column is kept precisely so that comparison can
# be held within one study.
logd = []
for r in rows("combined/binding.csv"):
    if r["species"] != "human" or r["measure"] != "log D" or not r["logK"]:
        continue
    p = r["protein"].lower()
    name = ("gamma-globulin" if "globulin" in p else
            "L-FABP" if "fatty acid" in p else
            "albumin" if "albumin" in p else None)
    if name:
        logd.append([r["chemical"], name, r["study"], r["year"], r["logK"]])
write("binding_logd_human.csv",
      ["chemical", "protein", "study", "year", "logD"], sorted(logd))

# --------------------------------------------------------- tissue binding
# Source: db/protein_binding.csv, human tissue-homogenate rows (Ryu 2024).
# These are WHOLE-HOMOGENATE unbound fractions -- total tissue protein, so
# they already contain L-FABP and everything else. Input to Test 1.
tis = []
for r in rows("protein_binding.csv"):
    if "homogenate" not in r["protein"] or r["protein_species"] != "human":
        continue
    if not r.get("unbound_fraction"):
        continue
    try:
        fu = float(r["unbound_fraction"])
    except ValueError:
        continue
    tis.append([r["chemical"], r["protein"].split()[1], r["study"], fu])
write("tissue_fu_human.csv",
      ["chemical", "tissue", "study", "fu_tissue"], sorted(tis))

# ------------------------------------------- albumin logK with its loading
# Source: db/albumin_logK_Kd.xlsx, the curated albumin partition-coefficient
# table (288 rows, 20 studies, human and bovine). This supersedes the loading
# column taken from db/combined/binding.csv, which carried a ligand:protein
# ratio (MAX) rather than the ratio each constant was actually measured at.
#
# The workbook's own Notes sheet states the conversion used:
#     log K = log10(1e9 / M) + log n - log Kd(uM),  M = 66,463 g/mol
# and warns that fluorescence-quenching rows use the paper's fitted exponent,
# which is not a counted binding site. The `route` column preserves that
# distinction so quenching rows can be excluded.
import openpyxl                                     # noqa: F401  (engine)
xl = pd.read_excel(HERE / "db" / "albumin_logK_Kd.xlsx", sheet_name="Coefficients")
xl = xl.loc[:, ~xl.columns.astype(str).str.startswith("Column")].dropna(how="all")
xl = xl.rename(columns={
    "PFAS": "chemical", "Species": "species", "Kd (uM)": "kd_uM",
    "n used": "n_used", "log K (L water / kg protein)": "logK",
    "Route": "route", "Source": "study",
    "PFAS conc (uM)": "pfas_uM", "Protein conc (uM)": "protein_uM",
    "ligand:protein ratio": "ligand_per_albumin", "f_bound (%)": "f_bound_pct"})
cols = ["chemical", "species", "study", "route", "logK", "kd_uM", "n_used",
        "pfas_uM", "protein_uM", "ligand_per_albumin", "f_bound_pct"]
xl = xl[cols].sort_values(["chemical", "species", "study"])
OUT.mkdir(parents=True, exist_ok=True)
xl.to_csv(OUT / "albumin_logk_loading.csv", index=False)
print("wrote Data/%-28s %4d rows" % ("albumin_logk_loading.csv", len(xl)))


# ------------------------------------------------------ clearance by route
# Source: Abraham K et al. (2024) Environ Int 193:109047, Table 4.
#
# WARNING ON THE "URINARY" COLUMN. Table 4 prints CL_Uri as "n.d." -- NOT
# DETECTED -- for all four of these compounds; long-chain PFAS were below the
# limit of detection in urine (paper section 4.5: "We ourselves were not able
# to detect long-chain PFAS in urine with the reported methods"). The values
# below are NOT transcribed from that column. They are total minus measured
# faecal: a RESIDUAL, meaning everything not accounted for by faeces. Any
# renal clearance or tubular factor derived from them is an UPPER BOUND.
# The total and faecal columns ARE as published; total was cross-checked
# against human_tk.csv at 82.9 kg and agrees to 1.4%.
ABRAHAM_T4 = [
    # chemical, urinary, total, faecal      (mL/min, as published)
    # chemical, urinary (= total - faecal, a RESIDUAL), total, faecal
    ("PFOA",   0.0020, 0.0024, 0.0004),
    ("PFNA",   0.0016, 0.0038, 0.0022),
    ("PFDA",   0.0033, 0.0084, 0.0051),
    ("PFDoDA", 0.0188, 0.0474, 0.0286),
]
write("abraham2024_clearance_routes.csv",
      ["chemical", "cl_urinary_mL_min", "cl_total_mL_min", "cl_faecal_mL_min"],
      [[c, u, t, f] for c, u, t, f in ABRAHAM_T4])


# ------------------------------------------------ PHG-guided human half-lives
# TARGET HALF-LIVES, selected under the criteria OEHHA applies in the 2024
# PFOA/PFOS Public Health Goal, section 4.7:
#   * serum-decay studies in populations whose exposure has CEASED
#   * NOT derived through an assumed Vd or a kinetic model (the PHG rejects
#     Worley 2017b, Zhang 2013b, Fu 2016, Gomis 2017 and Dourson 2019 on
#     exactly this ground)
#   * prefer large N and documented drinking-water decline
#
# PFOA and PFOS are OEHHA's own stated choices (2.7 and 3.4 years, Li 2017e /
# Li 2018c). The PHG covers no other compound, so the remaining five are
# picked from db/human_halflife_extended.csv by the same criteria.
#
# Abraham 2024 is EXCLUDED throughout. Its half-life is a fitted one- or
# two-compartment terminal slope (t = ln2/k_el) and its clearance is derived
# from that same fit (CL = k_el*Vd), so neither is an independent observation
# of elimination in a population.
PHG_HALFLIFE = [
    # chemical, t_half_y, ci_low_y, ci_high_y, n_subjects, study, oehha_selected
    ("PFBA",  0.0082, 0.0049, 0.0115,    9, "Chang 2008 PFBA workers", False),
    ("PFBS",  0.1200, 0.1000, 0.1500,   17, "Xu 2020 Arvidsjaur airport", False),
    ("PFHpA", 0.1700, 0.1400, 0.2200,   17, "Xu 2020 Arvidsjaur airport", False),
    ("PFHxS", 5.3900, 5.2800, 5.5100, 5757, "Batzella 2024 Veneto", False),
    ("PFOA",  2.7000, 2.5000, 2.9000,  455, "Li 2017e / Li 2018c", True),
    ("PFOS",  3.4000, None,   None,     106, "Li 2018c", True),
    ("PFNA",  3.5200, None,   None,      68, "Yu 2021 New Jersey", False),
]
# PFHpS: added at the user's direction and FLAGGED WEAK. Its two available
# half-lives are 5.1x apart -- Xu 2020 1.46 y against Nilsson 2022a 7.4 y --
# and Xu's is rejected because its 152 d follow-up covers only 0.29 of a
# PFHpS half-life (18 per cent decline). Nilsson is independent of Xu with
# adequate follow-up, so it is used, but a target uncertain by 5.1x cannot
# test a model aiming at 2x. PFHpS's own fold error is not evidence.
WEAK_TARGET = {"PFHpS"}
PHG_HALFLIFE.append(
    ("PFHpS", 7.4, None, None, "NR",
     "Nilsson 2022a Australian firefighters", False))
write("human_halflife_phg.csv",
      ["chemical", "t_half_y", "t_half_d", "ci_low_y", "ci_high_y",
       "n_subjects", "study", "oehha_selected", "target_weak"],
      [[c, y, round(y * 365.25, 1), lo, hi, n, st, sel, c in WEAK_TARGET]
       for c, y, lo, hi, n, st, sel in PHG_HALFLIFE])


# --------------------------------------------------- human Vd, every source
# No independent source covers all seven in-scope compounds. The estimates
# also disagree enormously -- PFOA runs from 67 to 780 mL/kg across methods.
# This table carries them so the choice can be made in the open and tested.
#
# It turns out barely to matter: Vd enters BOTH the prediction and T-hat, so
# a constant factor cancels exactly and only the compound-to-compound PATTERN
# has any effect. Abraham's pattern spans 1.3-fold across C4-C9, so a single
# flat value does as well as his fitted per-compound ones.
VD_SOURCES = [
    # chemical, vd_mL_kg, study, basis
    ("PFOA", 430, "Chiu 2022",        "FITTED, Bayesian hierarchical, 13 serum-decay studies"),
    ("PFOS", 320, "Chiu 2022",        "FITTED, Bayesian hierarchical"),
    ("PFHxS", 290, "Chiu 2022",       "FITTED, Bayesian hierarchical"),
    ("PFNA", 190, "Chiu 2022",        "FITTED, Bayesian hierarchical"),
    ("PFOA", 67,  "Gasiorowski 2022", "mass balance from plasma donation (derived by this review)"),
    ("PFOS", 190, "Gasiorowski 2022", "mass balance from plasma donation (derived by this review)"),
    ("PFHxS", 179,"Gasiorowski 2022", "mass balance from plasma donation (derived by this review)"),
    ("PFOA", 225, "OEHHA 2024",       "COMPUTED, Thompson method on C8 Science Panel serum"),
    ("PFOS", 693, "OEHHA 2024",       "COMPUTED, Ronneby drinking-water cohort"),
    ("PFOA", 170, "US EPA 2016/2024", "ASSUMED, inherited; the value OEHHA cites"),
    ("PFOS", 230, "US EPA 2016/2024", "ASSUMED, inherited"),
    ("PFOA", 200, "ATSDR 2021",       "ASSUMED from monkey non-compartmental Vd"),
    ("PFOS", 200, "ATSDR 2021",       "ASSUMED from monkey non-compartmental Vd"),
    ("PFHxS", 287,"ATSDR 2021",       "ASSUMED from male monkey non-compartmental Vd"),
    ("PFNA", 200, "ATSDR 2021",       "ASSUMED equal to PFOA"),
]
VD_SOURCES += [
    ("PFBA", 485, "EPA IRIS 2022",  "monkey Vd (Chang 2008) ADOPTED for humans; IRIS Table 3-2 lists the human value as NV"),
    ("PFBS", 250, "EPA 2021",       "cynomolgus macaque Vd 0.25 L/kg (Olsen 2009); no human value in the EPA table"),
    ("PFHpA", 170, "Thompson 2010 via Zhang 2013", "CALIBRATED for PFOA against assumed drinking-water intake; carried to other PFCAs"),
]
write("human_vd_sources.csv",
      ["chemical", "vd_mL_kg", "study", "basis"],
      [list(r) for r in VD_SOURCES])

# ------------------------------------------------------ the Vd actually used
# Chiu 2022's Bayesian hierarchical fit where it reaches, and the best
# available literature value elsewhere.
#
# THERE IS NO MEASURED HUMAN Vd FOR PFBA, PFBS OR PFHpA. EPA's IRIS review of
# PFBA states the human value outright as "NV -- not available" and adopts the
# monkey Vd instead; EPA's PFBS assessment tabulates rats and macaques with no
# human row; PFHpA has no dedicated human PK study at all. Abraham 2024 is the
# only human-derived number for these three, and it rests on one volunteer.
# The values below are therefore 4 fitted human + 2 agency-adopted primate +
# 1 blanket class default, and each row says which it is.
VD_ADOPTED = [
    # 170, the Thompson PFCA class default, NOT EPA's monkey 485. The reason
    # is internal consistency, not the score: PFBA and PFHpA are both PFCAs
    # with no human Vd, and applying the class default to one while taking a
    # monkey value for the other cannot be defended. Abraham's human 132
    # scores better still, but his Vd series fails this document's graft test
    # (0.37 log spread against Chiu) and rests on one subject.
    #
    # CAVEAT, stated because it is real: Thompson calibrated 170 for PFOA, a
    # C8. Carrying it to PFHpA (C7) is a short step; carrying it to PFBA (C4)
    # is a long one. It is defensible only as a class default, and the C4 end
    # of this model is weak for that reason among others.
    ("PFBA",  170, "Thompson 2010",  "PFCA class default (C8-calibrated)"),
    ("PFBS",  250, "EPA 2021",       "primate surrogate"),
    ("PFHxS", 290, "Chiu 2022",      "fitted, human population"),
    # NOT a measurement and NOT a PFHpA value. Thompson 2010 CALIBRATED 170
    # mL/kg for PFOA -- the value that makes a one-compartment model reproduce
    # observed serum in two US drinking-water communities given an ASSUMED
    # intake -- and set PFOS's 230 "based on adjustment of the PFOA value".
    # Zhang 2013 carried it over to the other PFCAs. Nobody measured PFHpA.
    ("PFHpA", 170, "Thompson 2010",  "calibrated for PFOA, applied to PFHpA by convention"),
    ("PFOA",  430, "Chiu 2022",      "fitted, human population"),
    # 320 (Chiu), NOT OEHHA's 693, after applying this document's own graft
    # test. OEHHA's Vd series sits -0.28 log from Chiu on PFOA and +0.34 on
    # PFOS: a 0.62 log spread, so a SLOPE difference, not a correctable
    # offset. That is the same failure mode, at almost the same magnitude,
    # that disqualified Chen 2025 (0.61 log). OEHHA's 693 is also alone --
    # Gasiorowski 190, ATSDR 200, EPA 230, Chiu 320 -- and the clearance it
    # rests on (0.39) is 3x every other agency's (0.016 to 0.13, n=11).
    # OEHHA themselves adopted a CLEARANCE and declined to adopt a Vd at all.
    ("PFOS",  320, "Chiu 2022",      "fitted, human population"),
    ("PFNA",  190, "Chiu 2022",      "fitted, human population"),
    # PFSA class default, 0.23 L/kg (Thompson 2010 / Zhang 2013), the
    # sulfonate counterpart of the 0.17 L/kg used for PFBA and PFHpA.
    ("PFHpS", 230, "Thompson 2010",  "PFSA class default"),
]
# --------------------------------------------- biliary / faecal elimination
# HUMAN bile measurements, as compiled in the OEHHA PHG 2024 section 4.9.
# These are the only human biliary data for PFAS.
#
#   Harada 2007b   bile sampled from 4 elderly patients. Bile:serum 0.21
#                  (PFOA) and 0.60 (PFOS). Reported biliary clearances of
#                  1.06 and 2.98 mL/kg-day, which the authors themselves note
#                  exceed total plasma clearance -- hence their conclusion
#                  that 0.89 (PFOA) and 0.97 (PFOS) of what enters bile is
#                  reabsorbed.
#   Fujii 2015     N=5, bile:serum 0.25 for PFOA, biliary clearance
#                  0.044 +/- 0.01 mL/kg-day.
#
# The two biliary CLEARANCES differ 24-fold while the two bile:serum RATIOS
# agree (0.21 vs 0.25), so the ratio is the transferable quantity and the
# clearance is not. OEHHA builds faecal clearance from the ratio:
#
#   CL_faecal = (1 - f_b) * (C_bile / C_serum) * bile_flux
#
# with bile flux 5 mL/kg-day (Davies and Morris 1993) and f_b >= 0.9, the
# biliary reabsorbed fraction, taken equal to oral absorption efficiency.
#
# NOTE ON A TYPO IN THE SOURCE. PHG p.~2214 reads "Harada et al. (2007)
# estimated the bile to serum ratio for PFOA was 0.60 (N=4)" immediately
# after giving Harada's PFOA ratio as 0.21. Section 4.9 uses 0.6 for PFOS,
# so 0.60 is the PFOS value and the sentence is a slip. We use 0.60 for PFOS.
BILE_FLUX_ML_KG_D = 5.0
F_BILIARY_REABSORBED = 0.90
BILIARY = [
    ("PFOA", 0.21, "Harada 2007b", 4, "bile from elderly patients"),
    ("PFOA", 0.25, "Fujii 2015", 5, "bile:serum ratio"),
    ("PFOS", 0.60, "Harada 2007b", 4, "bile from elderly patients"),
]
write("human_biliary.csv",
      ["chemical", "bile_serum_ratio", "study", "n", "basis"],
      [list(r) for r in BILIARY])

# Human RENAL clearance, PHG section 4.5: geometric mean over six human
# studies. Measured from paired urine and serum, so it needs no dose, no
# volume and no half-life -- the most directly observed quantity in the chain.
RENAL_CL = [
    ("PFOA", 0.060, "OEHHA PHG 4.5", "geometric mean of 6 human studies"),
    ("PFOS", 0.016, "OEHHA PHG 4.5", "geometric mean of 6 human studies"),
    ("PFHxS", 0.041, "US EPA IRIS 2025", "adopted; Zhang 2013b, Fu 2016, Li 2018/2022b"),
    ("PFNA", 0.0883, "NHDES 2019", "renal clearance only"),
]
write("human_renal_cl.csv",
      ["chemical", "cl_renal_mL_kg_day", "study", "basis"],
      [list(r) for r in RENAL_CL])


# ------------------------------------------------- clearance, where selected
# OEHHA 2024 PHG Table 4.9.3, the options OEHHA ADOPTED. Both were chosen
# precisely BECAUSE they need no Vd and no half-life:
#   PFOA, option A-3: the slope of a regression of intake on steady-state
#       serum across eight exposure studies. The T1/2 and Vd cells of that
#       row are blank dashes in OEHHA's own table.
#   PFOS, option S-2: intake over steady-state serum at Ronneby, Sweden.
#       "The method was the same as described in Section 4.8, except CL and
#        not Vd was estimated, OBVIATING THE NEED FOR A T1/2 ESTIMATE."
# OEHHA's stated reason for working this way: "use of human data allows
# direct calculation of clearance, bypassing the separate steps of Vd and
# T1/2 determination."
#
# The PHG is a PFOA/PFOS document, so it covers only these two.
CL_OEHHA = [
    ("PFOA", 0.28, "A-3", "regression of intake on serum, 8 exposure studies"),
    ("PFOS", 0.39, "S-2", "intake over steady-state serum, Ronneby Sweden"),
]
write("human_clearance_oehha.csv",
      ["chemical", "cl_mL_kg_day", "phg_option", "basis"],
      [list(r) for r in CL_OEHHA])

write("human_vd_adopted.csv",
      ["chemical", "vd_mL_kg", "study", "provenance"],
      [list(r) for r in VD_ADOPTED])

print()
print("Data/ is self-contained: the notebooks read nothing else.")
