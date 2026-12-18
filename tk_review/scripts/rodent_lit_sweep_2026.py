"""Systematic sweep for rodent PFAS toxicokinetics published after EFSA 2020.

WHY A SECOND SWEEP. db/efsa_appendix_c.csv is the backbone of the rodent
toxicokinetic data in this project, and EFSA's compilation closes around
2019. Anything published since is structurally absent, not merely
overlooked. That is a defined gap with a defined boundary, which makes it
searchable.

SEARCH STRATEGY, recorded so it can be re-run and criticised.

  Database : PubMed (NCBI E-utilities, via MCP), 2026-12-18
  Date     : 2019/01/01 onward
  Query    : Fluorocarbons[MeSH]
             AND (pharmacokinetics[MeSH Subheading]
                  OR Metabolic Clearance Rate[MeSH])
             AND (Rats[MeSH] OR Mice[MeSH])
             NOT (Ultrasonography[MeSH] OR Contrast Media[MeSH]
                  OR Microbubbles[MeSH] OR Nanoparticles[MeSH])
  Yield    : 72 before the NOT clause, 49 after

  THE NOT CLAUSE MATTERS. "Fluorocarbons"[MeSH] indexes perfluorocarbon
  ultrasound contrast agents and nanodroplets, which have nothing to do
  with PFAS but dominate a pharmacokinetics-filtered search. This is the
  same class of false positive as the earlier faeces sweep, where the LXR
  agonist T0901317 is indexed as a fluorinated hydrocarbon. Both are worth
  recording: the MeSH term is not a PFAS filter.

  Supplementary per-compound searches were run for the five Ryu compounds
  with no rodent toxicokinetics in this database (PFPeA, PFUnDA, PFDoDA,
  PFOSA, 6:2 FTS), and a Europe PMC sweep was run and discarded -- its
  relevance ranking returned general PFAS reviews rather than kinetic
  studies for the same queries.

  Inclusion: in vivo rat or mouse; reports a half-life, clearance, volume
  of distribution, or an excretion route; or bears directly on an
  assumption this project's chain makes.

THE HEADLINE IS A SUBTRACTION, NOT AN ADDITION. The previous turn proposed
adding PFOSA to the rat model from Ross 2012. **That was wrong and is
withdrawn here.** Dukes & McDonough 2024 show perfluoroalkyl sulfonamides
are N-glucuronidated in mice and excreted as conjugates, up to 33% of
total excreted FASAs. The chain in this project assumes PFAS are
eliminated unchanged; sulfonamides are not. PFOSA should be excluded from
both rodent models on principle, not pursued.

Writes build/RODENT_LIT_SWEEP.md.

Run from tk_review/ :  python3 -I scripts/rodent_lit_sweep_2026.py
"""
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / "build" / "RODENT_LIT_SWEEP.md"

# Each: (pmid, doi, short, year, journal, species, what it adds, verdict)
FINDS = [
    ("38923620", "10.1002/etc.5939", "Dukes & McDonough", 2024,
     "Environ Toxicol Chem 43:2274", "mouse (B6C3F1)",
     "Perfluoroalkyl sulfonamides (FASAs) are N-GLUCURONIDATED in mice and "
     "excreted in urine as conjugates -- up to 33% of total excreted FASAs. "
     "Chain-length dependent: C4 conjugates far faster than C8. Longer C7-C8 "
     "FASAs accumulate in liver and kidney without appearing in urine.",
     "EXCLUDES A COMPOUND. PFOSA violates the no-metabolism assumption this "
     "project's chain rests on. The previous turn's plan to add PFOSA to the "
     "rat model via Ross 2012 is withdrawn. This is the most consequential "
     "result of the sweep and it removes a compound rather than adding one."),

    ("39721568", "10.1016/j.envint.2024.109232", "Juhasz et al.", 2025,
     "Environ Int 195:109232", "rat (Sprague-Dawley)",
     "PFOA, PFOS and PFHxS, single gavage 0.2-2000 ug/kg, blood, organs AND "
     "EXCRETA to 120 h, with matched oral and intravenous arms. Absolute "
     "bioavailability PFOA 100.3 +/- 23.4%, PFOS 102.9 +/- 15.6% (liver), "
     "PFHxS 88.3 +/- 15.1%. Urinary excretion is a reported endpoint for "
     "PFOA (94.7 +/- 26.6%) and PFHxS (90.9 +/- 7.3%).",
     "HIGHEST PRIORITY TO EXTRACT. Rat PFHxS has no measured route split in "
     "this database and is one of the three still missing. The IV arm means "
     "the faecal leg would be biliary rather than unabsorbed dose, which is "
     "the distinction that made Chang 2012 usable and its oral arm not."),

    ("42190831", "10.1016/j.envpol.2026.128427", "Fan et al.", 2026,
     "Environ Pollut 403:128427", "rat (Sprague-Dawley), female",
     "PFBA, repeated oral 0.2 mg/kg/day for 16 d. Three-compartment model "
     "with PARALLEL FIRST-ORDER AND MICHAELIS-MENTEN elimination. Terminal "
     "half-life 68.7 h (2.86 d); central Vd 323 mL/kg.",
     "A 29x DISCREPANCY TO RESOLVE. Zurlinden's female rat PFBA half-life is "
     "0.098 d (2.35 h) and Rosato's clearance agrees with it. Fan's 2.86 d is "
     "29x longer. Repeated versus single dosing and a saturable elimination "
     "term are the obvious candidates, and if saturation is real at 0.2 "
     "mg/kg/day then the single-dose half-lives this project uses are "
     "dose-specific in a way it has not accounted for. Already in "
     "db/citations.csv but not extracted."),

    ("40828089", "10.1021/acs.chemrestox.5c00199", "Modaresi et al.", 2025,
     "Chem Res Toxicol 38:1576", "mouse (C57BL/6, L-FABP-/- and I-FABP-/-)",
     "PFOS in liver- and intestine-FABP knockout mice, single oral doses, "
     "blood and EXCRETA tracked for 65 days. 'Elimination half-lives, "
     "clearances, and volumes of distribution were consistent across "
     "genotypes.' Liver partition coefficients matched wild-type for 15 of "
     "19 PFAS.",
     "SUPPORTS THE THESIS BY ELIMINATION. FABP has been the main rival to "
     "albumin as the carrier explaining PFAS retention. Deleting it changes "
     "nothing. Same group as Ryu and Kaye. Also tracked excreta for 65 days, "
     "so a mouse PFOS route split may be extractable -- the single gap that "
     "scripts/rodent_route_sensitivity.py identifies as most valuable."),

    ("40492927", "10.1021/acs.chemrestox.4c00508", "Kaye et al.", 2025,
     "Chem Res Toxicol 38:1183", "mouse (albumin knockout)",
     "PFOS in Alb-/- mice: plasma PFOS significantly LOWER, liver PFOS "
     "significantly HIGHER than wild-type.",
     "THE CAUSAL TEST OF THE PROJECT'S THESIS. Remove albumin and the plasma "
     "reservoir collapses while tissue load rises -- exactly what an "
     "albumin-binding model predicts. Flagged in an earlier session and "
     "still not extracted. Pairs with Modaresi: delete FABP, nothing "
     "happens; delete albumin, everything moves."),

    ("41101165", "10.1016/j.jhazmat.2025.140138", "Liang et al.", 2025,
     "J Hazard Mater 499:140138", "rat (Sprague-Dawley) + NHANES",
     "High-fat diet and bile acid supplementation both REDUCE the AUC of "
     "most PFAS in rats. Bile acids compete with PFAS for the apical "
     "sodium-dependent bile acid transporter (ASBT) binding pocket; an ASBT "
     "inhibitor cut AUC by over 40% for nearly half the PFAS tested. NHANES "
     "cases with gallbladder surgery, gallstones or hypertriglyceridaemia "
     "show lower PFAS.",
     "BEARS ON THE ROUTE SPLIT MECHANISM. If ASBT mediates intestinal "
     "reabsorption of PFAS, the enterohepatic loop is transporter-driven and "
     "modifiable, which matters for the s parameter and for the colesevelam "
     "scenario already in this report."),

    ("39647509", "10.1016/j.taap.2024.117163", "oat fibre pilot", 2025,
     "Toxicol Appl Pharmacol", "mouse (C57BL/6J), male",
     "Dietary oat fibre intervention to reduce PFAS body burden.",
     "COMPANION TO Lykkebo 2024, which found soluble fibre raised faecal PFOS "
     "and lowered serum PFOS in rats. Two species, same direction, both "
     "consistent with an interruptible enterohepatic loop."),

    ("41592409", "10.1016/j.jhazmat.2026.141219", "Chen et al.", 2026,
     "J Hazard Mater 503:141219", "mouse, male",
     "6:2 Cl-PFESA (F-53B) PBPK: half-life up to 46.5 d, Vd 0.592-0.604 L/kg, "
     "bioavailability ~65%.",
     "NOT USABLE HERE. 6:2 Cl-PFESA is not 6:2 FTS and Ryu has no f_u for it. "
     "Recorded so the next sweep does not re-find it."),

    ("41638335", "10.1016/j.envres.2026.123933", "Pare et al.", 2026,
     "Environ Res 295:123933", "mouse, female, gestation and lactation",
     "Generic female mouse PBPK with gestation and lactation, parameterised "
     "for PFOA.",
     "PARAMETER SOURCE, NOT DATA. A model rather than a measurement, so it "
     "cannot enter a fit that is trying to test a model. Potentially useful "
     "for the maternal-transfer section."),
]

# What the sweep did NOT find, which is as informative.
NOT_FOUND = [
    ("PFPeA", "rat and mouse",
     "Choi 2020 (Arch Toxicol 94:1601, PMID 32170342) remains the only "
     "rodent PFPeA kinetic study, and its abstract gives only the "
     "female/male clearance RATIO (1.75x), not absolute values. No PMC "
     "record. Nothing newer."),
    ("PFUnDA, PFDoDA", "rat",
     "No rat kinetic study found for either. Fujii 2015 covers both in "
     "MOUSE and is already extracted."),
    ("6:2 FTS", "rat and mouse",
     "No rodent kinetic study found. The 2026 hits are 6:2 Cl-PFESA, a "
     "different compound."),
    ("route splits", "mouse, all compounds",
     "No new mouse mass-balance study. Modaresi 2025 and Juhasz 2025 both "
     "collected excreta and are the best candidates, but neither reports a "
     "split in its abstract."),
]

L = []
A = L.append

A("# Second systematic sweep: rodent PFAS toxicokinetics after EFSA 2020")
A("")
A("<!-- generated by scripts/rodent_lit_sweep_2026.py -- do not edit by hand -->")
A("")
A("## 1. Why there was a defined gap to search")
A("")
A("`db/efsa_appendix_c.csv` is the backbone of this project's rodent")
A("toxicokinetics, and EFSA's compilation closes around 2019. Anything")
A("published since is **structurally absent rather than overlooked**, which")
A("makes it a gap with a boundary, and therefore searchable.")
A("")
A("## 2. Search strategy")
A("")
A("```")
A("Database : PubMed (NCBI E-utilities), 2026-12-18")
A("Date     : 2019/01/01 onward")
A("Query    : Fluorocarbons[MeSH]")
A("           AND (pharmacokinetics[MeSH Subheading]")
A("                OR Metabolic Clearance Rate[MeSH])")
A("           AND (Rats[MeSH] OR Mice[MeSH])")
A("           NOT (Ultrasonography[MeSH] OR Contrast Media[MeSH]")
A("                OR Microbubbles[MeSH] OR Nanoparticles[MeSH])")
A("Yield    : 72 before the NOT clause, 49 after")
A("```")
A("")
A("**The NOT clause is the methodological point.** `Fluorocarbons[MeSH]`")
A("indexes perfluorocarbon ultrasound contrast agents and drug-delivery")
A("nanodroplets, which have nothing to do with PFAS but dominate a")
A("pharmacokinetics-filtered search -- nine of the first sixteen hits. This")
A("is the second time the same trap has appeared: the earlier faeces sweep")
A("was dominated by the LXR agonist T0901317, also indexed as a fluorinated")
A("hydrocarbon. **The MeSH term is not a PFAS filter**, and any sweep using")
A("it needs an exclusion clause or hand-screening.")
A("")
A("Supplementary per-compound searches covered the five Ryu compounds with no")
A("rodent toxicokinetics in this database. A Europe PMC sweep was run and")
A("discarded: for the same queries its relevance ranking returned general")
A("PFAS reviews rather than kinetic studies.")
A("")

A("## 3. The headline is a subtraction")
A("")
A("The previous turn proposed widening the rat set from 8 to 10 by adding")
A("PFPeA and PFOSA. **The PFOSA half of that is now withdrawn.**")
A("")
A("Dukes & McDonough 2024 (doi:10.1002/etc.5939) show perfluoroalkyl")
A("sulfonamides are **N-glucuronidated** in mice and excreted in urine as")
A("conjugates, accounting for up to 33% of total excreted FASAs, with")
A("conjugation strongly chain-length dependent (C4 far faster than C8).")
A("")
A("This project's chain assumes PFAS are eliminated unchanged -- it is why")
A("clearance can be read as a renal process at all. Sulfonamides are not.")
A("**PFOSA should be excluded from both rodent models on principle**, and the")
A("plan to chase Ross 2012 for it is dropped. A sweep that removes a compound")
A("is doing its job as much as one that adds one.")
A("")

A("## 4. What the sweep found")
A("")
for pmid, doi, short, yr, cite, sp, adds, verdict in FINDS:
    A(f"### {short} {yr} -- {sp}")
    A("")
    A(f"{cite}. PMID {pmid}, [DOI](https://doi.org/{doi}).")
    A("")
    A(f"{adds}")
    A("")
    A(f"**{verdict}**")
    A("")

A("## 5. What it did not find, which is also a result")
A("")
A("| target | species | finding |")
A("|---|---|---|")
for cmpd, sp, note in NOT_FOUND:
    A(f"| {cmpd} | {sp} | {note} |")
A("")
A("So the compound ceiling on the rodent models is **real and not an")
A("artefact of poor searching**. Of the five Ryu compounds with no rodent")
A("kinetics here, one (PFPeA) has a single study whose numbers are behind a")
A("paywall, one (PFOSA) should be excluded on metabolic grounds, and three")
A("(PFUnDA and PFDoDA in rat, 6:2 FTS in either) have no rodent kinetic study")
A("at all. The rat set stops at 9 and the mouse at 11 because that is where")
A("the literature stops.")
A("")

A("## 6. Two knockout studies that bracket the thesis")
A("")
A("The sweep turned up a pair from the same group that, read together, do")
A("more for this project than any amount of extra curve-fitting:")
A("")
A("| | intervention | result |")
A("|---|---|---|")
A("| Modaresi 2025 | delete liver- and intestine-FABP | half-life, clearance "
  "and Vd **unchanged** |")
A("| Kaye 2025 | delete albumin | plasma PFOS **down**, liver PFOS **up** |")
A("")
A("FABP has been the standing rival to albumin as the protein explaining PFAS")
A("retention, and in vitro work supported it. Delete it in vivo and nothing")
A("moves. Delete albumin and the plasma reservoir collapses while tissue load")
A("rises -- which is what an albumin-binding model predicts and what no other")
A("mechanism predicts as cleanly. **Neither study is extracted into this")
A("database, and together they are the strongest causal evidence available")
A("for the premise the whole project rests on.**")
A("")

A("## 7. Priority order for extraction")
A("")
A("| rank | study | why |")
A("|---|---|---|")
A("| 1 | Kaye 2025 + Modaresi 2025 | causal evidence for albumin, against "
  "FABP; both knockouts; same group |")
A("| 2 | Juhasz 2025 | rat PFHxS excreta with a matched IV arm -- fills one "
  "of the three remaining rat route splits |")
A("| 3 | Modaresi 2025 excreta | 65-day mouse PFOS mass balance, the gap "
  "rodent_route_sensitivity.py calls most valuable |")
A("| 4 | Fan 2026 | resolve the 29x PFBA discrepancy, and find out whether "
  "saturable elimination makes the single-dose half-lives dose-specific |")
A("| 5 | Liang 2025 | ASBT as the enterohepatic mechanism behind s |")
A("")
A("Ranks 1 and 2 are the ones that change conclusions rather than widen")
A("tables.")
A("")

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text("\n".join(L) + "\n")

print(f"wrote {OUT}")
print(f"  {len(FINDS)} studies included, {len(NOT_FOUND)} documented gaps")
print()
print("HEADLINE: PFOSA is WITHDRAWN from the expansion plan -- sulfonamides")
print("          are N-glucuronidated (Dukes 2024), violating the chain's")
print("          no-metabolism assumption.")
print()
print("Top extraction priorities:")
for i, (pmid, doi, short, yr, *_rest) in enumerate(
        [f for f in FINDS if f[0] in ("40492927", "40828089", "39721568")], 1):
    print(f"  {i}. {short} {yr}  PMID {pmid}")
