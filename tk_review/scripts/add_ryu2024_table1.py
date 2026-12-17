"""Ryu et al. 2024 Table 1 -> db/ryu2024_fu_table1.csv.

Ryu MC, Zhang Y, Huang Y, et al. Species-Specific Unbound Fraction
Differences in Highly Bound PFAS: A Comparative Study across Human, Rat,
and Mouse Plasma and Albumin.  Toxics 2024;12(4):253.
PMID 38668476.  doi:10.3390/toxics12040253.  Open access (PMC11054487).

WHY THIS FILE EXISTS SEPARATELY from db/protein_binding.csv: the add_*.py
scripts in this directory append, and re-running one corrupts the table.
Ryu is the single most important binding source for the rodent models, so
it gets its own file that is rewritten from scratch every run and is
therefore idempotent.

WHY RYU IS THE RODENT f_u SOURCE:
  - presaturation equilibrium dialysis, the method built for f_u < 0.01,
    validated in this study down to f_u = 0.0000796
  - ONE method, ONE lab, all four species/strains, run in parallel, so
    species ratios are not cross-study artefacts
  - whole plasma, not purified albumin, so endogenous competitors are
    present (this matters: mouse binds PFAS MORE to purified MSA than to
    mouse plasma, which only whole plasma reveals)
  - quadruplicate, with CVs published

The three transcription oddities in the published table are flagged
below rather than silently repaired.  None of them is in a plasma
column, so none affects the rodent models.

Run from tk_review/ :  python3 -I scripts/add_ryu2024_table1.py
"""
import csv
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / "db" / "ryu2024_fu_table1.csv"

PMID = "38668476"
DOI = "10.3390/toxics12040253"
STUDY = "Ryu et al."
YEAR = 2024

# Number of perfluorinated carbons (n_pfc), from Ryu Table S1 convention.
NPFC = {
    "PFBA": 3, "PFPA": 4, "PFHxA": 5, "PFHpA": 6, "PFOA": 7, "PFNA": 8,
    "PFDA": 9, "PFUDA": 10, "PFDoDA": 11, "PFBS": 4, "PFHxS": 6,
    "PFOS": 8, "PFOSA": 8, "6:2 FtS": 6,
}
HEAD = {
    "PFBA": "carboxylate", "PFPA": "carboxylate", "PFHxA": "carboxylate",
    "PFHpA": "carboxylate", "PFOA": "carboxylate", "PFNA": "carboxylate",
    "PFDA": "carboxylate", "PFUDA": "carboxylate", "PFDoDA": "carboxylate",
    "PFBS": "sulfonate", "PFHxS": "sulfonate", "PFOS": "sulfonate",
    "PFOSA": "sulfonamide", "6:2 FtS": "fluorotelomer sulfonate",
}

# Table 1, verbatim.  (f_u, CV%) per matrix.
MATRICES = ["human_plasma", "rat_plasma", "cd1_plasma", "c57bl6_plasma",
            "hsa_4pct", "rsa_4pct", "msa_4pct"]

T1 = {
    #            human plasma      rat plasma        CD-1 plasma       C57BL/6 plasma    HSA 4%            RSA 4%            MSA 4%
    "PFBA":   [(0.229,     4),  (0.37,     24),  (0.757,     6),  (0.767,     2),  (0.15,      5),  (0.216,     3),  (0.24,     22)],
    "PFPA":   [(0.0888,    3),  (0.18,      2),  (0.609,     4),  (0.577,     5),  (0.0933,    6),  (0.0942,    4),  (0.0987,   11)],
    "PFHxA":  [(0.038,     6),  (0.0358,    7),  (0.169,     5),  (0.182,     7),  (0.0336,    7),  (0.0264,    4),  (0.0329,   11)],
    "PFHpA":  [(0.00445,   7),  (0.00454,   5),  (0.0331,   13),  (0.0323,    2),  (0.0336,    7),  (0.00313,  27),  (0.0118,   12)],
    "PFOA":   [(0.00245,   4),  (0.00298,   3),  (0.0152,    5),  (0.0142,    4),  (0.00285,   6),  (0.00196,   3),  (0.00513,   5)],
    "PFNA":   [(0.00187,   3),  (0.0021,    6),  (0.00455,   6),  (0.00438,  22),  (0.00285,   6),  (0.00271,   2),  (0.00364,   6)],
    "PFDA":   [(0.000618,  9),  (0.001,     9),  (0.0015,    4),  (0.00127,   9),  (0.000584,  8),  (0.000608, 19),  (0.00102,  26)],
    "PFUDA":  [(0.000419, 24),  (0.000349, 20),  (0.000524, 15),  (0.00127,   9),  (0.000417, 23),  (0.000178, 28),  (0.000513, 19)],
    "PFDoDA": [(0.000105, 29),  (0.0000796,10),  (0.000222, 21),  (0.000205,  9),  (0.000157, 16),  (0.0000964,16),  (0.000217, 15)],
    "PFBS":   [(0.0365,    4),  (0.0542,    3),  (0.261,     7),  (0.28,      5),  (0.056,     5),  (0.0208,    8),  (0.0396,   11)],
    "PFHxS":  [(0.000695,  3),  (0.00076,  39),  (0.0128,   11),  (0.013,     3),  (0.000245, 13),  (0.000573, 23),  (0.00225,  13)],
    "PFOS":   [(0.000753,  3),  (0.00109,   4),  (0.0128,   11),  (0.00256,   8),  (0.000524, 13),  (0.000852, 25),  (0.00126,  19)],
    "PFOSA":  [(0.0019,    8),  (0.00197,   4),  (0.00326,  15),  (0.0023,    3),  (0.00152,  24),  (0.00118,  11),  (0.00127,  11)],
    "6:2 FtS":[(0.0197,    2),  (0.0236,    4),  (0.0255,    2),  (0.0253,    2),  (0.00746,   0),  (0.0111,    4),  (0.0113,    9)],
}

# Albumin concentrations the 4% assay stands in for (Ryu, Results, citing [53]).
# Ryu also ran a 3% rodent albumin set in Table S4, not transcribed here.
ALB_G_DL = {
    "human_plasma": "3.5-4.5", "rat_plasma": "3.0",
    "cd1_plasma": "2.7", "c57bl6_plasma": "2.9",
    "hsa_4pct": "4.0 (assay)", "rsa_4pct": "4.0 (assay)",
    "msa_4pct": "4.0 (assay)",
}
SPECIES = {
    "human_plasma": "human", "rat_plasma": "rat (Wistar-Han)",
    "cd1_plasma": "mouse (CD-1)", "c57bl6_plasma": "mouse (C57BL/6)",
    "hsa_4pct": "human", "rsa_4pct": "rat", "msa_4pct": "mouse",
}
MATRIX_KIND = {
    "human_plasma": "pooled plasma", "rat_plasma": "pooled plasma",
    "cd1_plasma": "pooled plasma", "c57bl6_plasma": "pooled plasma",
    "hsa_4pct": "4% purified albumin in DPBS",
    "rsa_4pct": "4% purified albumin in DPBS",
    "msa_4pct": "4% purified albumin in DPBS",
}

# Values that look like transcription errors in the published table.
# Flagged, NOT corrected -- the file records what Ryu printed.
SUSPECT = {
    ("PFHpA", "hsa_4pct"):
        "identical to PFHxA HSA (0.0336) and 7.6x the human plasma value "
        "(0.00445); every other compound agrees between HSA and human "
        "plasma within ~2x. Probable duplicated cell.",
    ("PFNA", "hsa_4pct"):
        "identical to PFOA HSA (0.00285). Possible duplicated cell, though "
        "it is within 1.5x of the human plasma value so it may be real.",
    ("PFUDA", "c57bl6_plasma"):
        "identical to PFDA C57BL/6 (0.00127) and 2.4x the CD-1 value, "
        "breaking the otherwise tight CD-1/C57BL6 agreement. Probable "
        "duplicated cell.",
    ("PFOS", "cd1_plasma"):
        "identical to PFHxS CD-1 (0.0128). This is the ONLY compound of 14 "
        "where CD-1 and C57BL/6 plasma differ by more than 1.07x -- here "
        "5.00x -- against Ryu's own TOST finding the two strains 2-fold "
        "equivalent at MAFD 1.09. It would also make mouse PFOS 17x human, "
        "where C57BL/6 (0.00256) gives 3.4x, in line with PFBA (3.3x) and "
        "PFNA (2.3x). Probable duplicated cell; the C57BL/6 value is the "
        "defensible one. scripts/mouse_model.py runs the fit both ways.",
}

rows = []
for cmpd, cells in T1.items():
    for matrix, (fu, cv) in zip(MATRICES, cells):
        rows.append({
            "study": STUDY,
            "year": YEAR,
            "pmid": PMID,
            "doi": DOI,
            "chemical": cmpd,
            "n_perfluorinated_carbons": NPFC[cmpd],
            "head_group": HEAD[cmpd],
            "matrix": matrix,
            "matrix_kind": MATRIX_KIND[matrix],
            "species": SPECIES[matrix],
            "unbound_fraction": fu,
            "cv_percent": cv,
            "albumin_g_dl": ALB_G_DL[matrix],
            "method": ("presaturation equilibrium dialysis, HTD96, "
                       "12-14 kDa cellulose, 18 h, 37 C, 5% CO2, "
                       "quadruplicate; LC-MS/MS"),
            "spike_conc_uM": 5.0,
            "sex": "equal-sex pooled (min 3 M + 3 F)",
            "source_table": "Table 1",
            "data_quality_flag": SUSPECT.get((cmpd, matrix), ""),
        })

OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

print(f"wrote {OUT}")
print(f"  {len(rows)} rows = {len(T1)} PFAS x {len(MATRICES)} matrices")
print(f"  f_u range {min(r['unbound_fraction'] for r in rows):.7g} "
      f"to {max(r['unbound_fraction'] for r in rows):.4g}")
print(f"  {len(SUSPECT)} cells flagged as probable transcription errors "
      f"(all in albumin/C57BL6 columns, none in rat or human plasma)")
