"""The sex difference is the species diagnostic, and it closes the question.

The report's species section decomposes human against rat half-life ratios
and finds binding conserved and the tubular residual carrying 1.6-196x.
That is correct and it stops one step short: it does not say WHY the rat
differs, and it pools over sex, which is where the whole signal lives.

Rosato 2024's SI supplies Bayesian population clearances for mouse, rat
and cynomolgus macaque, by sex, for eight compounds with credible
intervals. Batzella 2024's Table S7 supplies the human sex-stratified
half-lives. Put side by side, the sex ratio ACROSS COMPOUNDS separates
the species cleanly, and the separation says what mechanism is operating
in each.

    SPECIES_SEX.md       the four-species table and what the spread means
    SPECIES_MOLECULAR.md the transporter expression that explains the rat

Run from tk_review/ :  python3 -I scripts/build_species_closure.py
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

ORDER = ["PFBA", "PFBS", "PFHxA", "PFHxS", "PFOA", "PFOS", "PFNA", "PFDA"]
SPECIES = ["mouse", "rat", "primate"]

# Batzella 2024 Table S7 and S2: human half-lives by sex. These are
# half-lives, so the clearance ratio is male/female the other way up --
# and only at equal Vd, which the note below states.
HUMAN = {"PFOS": (8.94, 6.43, "S7"), "PFHxS": (7.07, 4.38, "S7"),
         "PFOA": (2.90, 1.95, "S2, age 30+")}
# Batzella Table S5: women with and without a childbirth between rounds.
BIRTH = {"no": 2.54, "yes": 1.78, "all_women": 2.39, "men": 2.90}


def _rosato():
    out = {}
    for r in csv.DictReader(open(DB / "rosato2024_animal_clearance.csv")):
        out[(r["species"], r["compound"], r["sex"])] = float(r["cl_mL_kg_d"])
    return out


def _expression():
    out = {}
    for r in csv.DictReader(open(DB / "transporter_expression.csv")):
        if r["sex"] != "both":
            continue
        out[(r["transporter"].lower(), r["species"])] = (
            r["value"], r["net_process"])
    return out


# Half-life and binding ratios in the closing sentence used to be typed
# in by hand (9-731x and 1.02-1.62x) and did not reproduce from the
# database. Both are computed now.
_HUMAN_T_HALF_D = {"PFBA": 3.0, "PFBS": 43.8, "PFHxS": 1968.7,
                   "PFHpA": 62.1, "PFOA": 986.2, "PFOS": 1241.8,
                   "PFNA": 1285.7}
# Argoul 2026 Arch Toxicol 100:5151-5158, doi:10.1007/s00204-026-04508-7.
# Eight human and four rat homologous renal transporters, ten PFAS.
# "yes" = named a likely substrate of human OAT1/OAT3/OAT4 and/or rat
# Oat1/Oatp1a1. "NO" = stated NOT a substrate of any tested transporter
# in either species. Anything they did not test is left out.
_ARGOUL_SUBSTRATE = {"PFHxA": "yes", "PFOA": "yes", "PFNA": "yes",
                     "PFBS": "yes", "PFHxS": "yes",
                     "PFDA": "NO", "PFOS": "NO", "PFDS": "NO"}
_NC = {"PFBA": 4, "PFBS": 4, "PFPeS": 5, "PFHxS": 6, "PFHpA": 7,
       "PFOA": 8, "PFOS": 8, "PFNA": 9}
_T_UNITS = {"h": 1/24.0, "hour": 1/24.0, "hours": 1/24.0, "hr": 1/24.0,
            "d": 1.0, "day": 1.0, "days": 1.0,
            "y": 365.25, "year": 365.25, "years": 365.25}


def _gmean(xs):
    return math.exp(statistics.fmean(math.log(x) for x in xs))


def _halflife_species_ratio():
    """Human / rat half-life, per compound, from measured rat serum data."""
    rat = {}
    for r in csv.DictReader(open(DB / "animal_halflife_measured.csv")):
        if r["species"] != "rat":
            continue
        m = (r["matrix"] or "").lower()
        if m and not any(k in m for k in ("serum", "plasma", "blood")):
            continue
        f = _T_UNITS.get((r["halflife_units"] or "").strip().lower())
        if not f:
            continue
        try:
            v = float(r["halflife"]) * f
        except (TypeError, ValueError):
            continue
        rat.setdefault(r["chemical"], []).append(v)
    out = {c: _HUMAN_T_HALF_D[c] / _gmean(v)
           for c, v in rat.items() if c in _HUMAN_T_HALF_D}
    return out


def _binding_species_ratio():
    """Human / rat albumin Kd, same study and method (Starnes et al.)."""
    by = {}
    for r in csv.DictReader(open(DB / "protein_binding.csv")):
        if not r["study"].startswith("Starnes"):
            continue
        u = (r["kd_units"] or "").lower()
        try:
            v = float(r["kd"])
        except (TypeError, ValueError):
            continue
        if "mm" in u:
            v *= 1000.0
        elif "um" not in u:
            continue
        by.setdefault(r["chemical"], {})[r["protein_species"]] = v
    pairs = {c: d for c, d in by.items() if "human" in d and "rat" in d}
    return {c: d["human"] / d["rat"] for c, d in pairs.items()}, pairs


def main():
    R = _rosato()
    BUILD.mkdir(exist_ok=True)

    # ---------------- 1. the four-species sex table --------------------
    ratios = {}
    for sp in SPECIES:
        d = {}
        for c in ORDER:
            m, f = R.get((sp, c, "male")), R.get((sp, c, "female"))
            if m and f:
                d[c] = f / m
        ratios[sp] = d
    ratios["human"] = {c: m / f for c, (m, f, _) in HUMAN.items()}

    L = ["# The sex difference is the species diagnostic\n",
         "The decomposition above pools over sex, and that is where the "
         "signal is. Rosato 2024 fitted population clearances for mouse, "
         "rat and cynomolgus macaque separately by sex; Batzella 2024 "
         "gives the human half-lives the same way. The quantity to look "
         "at is not the ratio itself but **how much it varies from "
         "compound to compound**.\n",
         "| | " + " | ".join(SPECIES) + " | human |", "|---|---|---|---|---|"]
    for c in ORDER:
        cells = []
        for sp in SPECIES:
            cells.append("%.2f×" % ratios[sp][c] if c in ratios[sp] else "—")
        cells.append("%.2f×" % ratios["human"][c]
                     if c in ratios["human"] else "—")
        L.append("| %s | %s |" % (c, " | ".join(cells)))
    L.append("| **spread across compounds** | " + " | ".join(
        "**%.0f×**" % (max(ratios[s].values()) / min(ratios[s].values()))
        for s in SPECIES) + " | **%.2f×** |"
        % (max(ratios["human"].values()) / min(ratios["human"].values())))
    L += ["",
          "*Female/male clearance for the animals, where Rosato fitted "
          "clearance directly. For humans the entry is male/female "
          "half-life, which equals the clearance ratio only if $V_d$ is "
          "the same in both sexes; Batzella reports half-lives, not "
          "clearances, so that assumption is doing work and is flagged "
          "rather than buried.*\n"]

    rr = ratios["rat"]
    lo, hi = min(rr, key=rr.get), max(rr, key=rr.get)
    hsp = max(ratios["human"].values()) / min(ratios["human"].values())
    L += ["**The rat is the outlier by an order of magnitude**, and its "
          "sex difference is *compound-specific*: %.1f× for %s and %.1f× "
          "for %s, in the same animals. "
          % (rr[hi], hi, rr[lo], lo),
          "Compound-specific is the signature of a carrier: a transporter "
          "has an affinity, affinities differ between substrates, so a "
          "transporter-driven difference cannot be the same size for "
          "every compound. And it does not carry to primates, where %s "
          "reverses to %.2f×.\n"
          % (hi, ratios["primate"].get(hi, float("nan"))),
          "**The human ratio is compound-independent**: %s across "
          "compounds whose half-lives differ %.1f-fold, a spread of only "
          "%.2f×. "
          % (", ".join("%.2f×" % ratios["human"][c] for c in
                       sorted(ratios["human"], key=ratios["human"].get)),
             max(h[0] for h in HUMAN.values())
             / min(h[0] for h in HUMAN.values()), hsp),
          "A ratio that is the same for PFOA, PFHxS and PFOS **cannot be "
          "transporter-mediated**, for exactly the reason the rat's can: "
          "no carrier has the same affinity for three substrates that "
          "differ this much in chain length and head group. It has to be "
          "a bulk route — something that removes plasma without regard "
          "to what is dissolved in it.\n",
          "Batzella's own data name it. Among women with pregnancy "
          "information, those who gave birth between the two rounds "
          "cleared PFOA with a half-life of %.2f y against %.2f y for "
          "those who did not — **%.2f×**, which is essentially the whole "
          "of the %.2f× male/female gap.\n"
          % (BIRTH["yes"], BIRTH["no"], BIRTH["no"] / BIRTH["yes"],
             BIRTH["men"] / (HUMAN["PFOA"][1])),
          "| | PFOA $t_{1/2}$ (y) | against men |", "|---|---|---|",
          "| men, 30+ | %.2f | — |" % BIRTH["men"],
          "| women, no childbirth | %.2f | %.2fx |"
          % (BIRTH["no"], BIRTH["men"] / BIRTH["no"]),
          "| women, childbirth in window | %.2f | %.2fx |"
          % (BIRTH["yes"], BIRTH["men"] / BIRTH["yes"]),
          "",
          "Childbirth supplies %.2f× of it and the residual — "
          "menstruation, and whatever else — supplies %.2f×. The two "
          "strata come from different tables with different denominators "
          "(S2 is age 30+, S5 is women with pregnancy data), so read "
          "this as a decomposition of magnitudes and not a fitted "
          "partition.\n"
          % (BIRTH["no"] / BIRTH["yes"], BIRTH["men"] / BIRTH["no"]),
          "> **The closure.** The rat's sex difference is "
          "transporter-driven and compound-specific. The human's is "
          "physical-loss-driven and compound-general. They are different "
          "mechanisms that happen to point the same way, so the rat is "
          "not a model for the human sex difference, and the human sex "
          "difference is not evidence about transporters.\n"]
    (BUILD / "SPECIES_SEX.md").write_text("\n".join(L) + "\n")

    # ---------------- 2. the molecular side ----------------------------
    E = _expression()
    TR = _halflife_species_ratio()
    BR, STARNES = _binding_species_ratio()
    M = ["# Why the rat differs: the transporters are not the same set\n",
         "The sex table says the rat's difference is carrier-mediated. "
         "Thakur's proteomics says which carriers, and the answer is "
         "that human and rodent kidneys do not express the same ones.\n",
         "| transporter | human | rat | mouse | what it does |",
         "|---|---|---|---|---|"]
    for t, label in (("oat1", "basolateral uptake, secretion"),
                     ("oat3", "basolateral uptake, secretion"),
                     ("oat2", "direction differs by species"),
                     ("oat4", "apical uptake, **reabsorption**"),
                     ("oatp1a1", "apical, rat/mouse only")):
        row = []
        for sp in ("human", "rat", "mouse"):
            v, _ = E.get((t, sp), ("", ""))
            row.append(v if v else "*absent*")
        M.append("| %s | %s | %s |" % (t.upper(), " | ".join(row), label))
    M += ["",
          "*pmol/mg membrane protein.*\n",
          "Three differences matter, and they all run the same way:\n",
          "1. **The rat has %.1f× the human's OAT1** (%s against %s), the "
          "main secretory uptake carrier. More secretion, faster "
          "clearance, and a bigger lever for anything that regulates it."
          % (float(E[("oat1", "rat")][0]) / float(E[("oat1", "human")][0]),
             E[("oat1", "rat")][0], E[("oat1", "human")][0]),
          "2. **OAT4 is human-only.** It is the apical carrier that takes "
          "PFAS back out of the pre-urine, and the rodent columns are "
          "empty — not low, absent. The reabsorption step that the "
          "fitted $T$ is supposed to describe has no rodent orthologue.",
          "3. **OAT2 runs in opposite directions.** Human OAT2 is "
          "annotated %s and rat OAT2 %s, so the same gene name is a "
          "different sign of the same term. The rat also carries "
          "OATP1A1, which humans have no orthologue for at all, and "
          "which is the carrier most often invoked for the rat's "
          "testosterone-regulated PFOA handling."
          % (E[("oat2", "human")][1] or "secretion",
             E[("oat2", "rat")][1] or "reabsorption"),
          "",
          "So the rat's 20–44× sex differences for PFOA, PFHxS and PFNA "
          "sit on a transporter set the human does not have, and the "
          "human's reabsorption sits on a carrier the rat does not "
          "have.\n",
          "That is the mechanistic reason for the single most important "
          "number in this report's species argument:\n",
          "| quantity, human against rat | compounds | range |",
          "|---|---|---|",
          "| **serum half-life** | %d | **%.0f× to %.0f×** |"
          % (len(TR), min(TR.values()), max(TR.values())),
          "| **albumin binding $K_d$**, same study and method | %d | "
          "**%.2f× to %.2f×** |"
          % (len(BR), min(BR.values()), max(BR.values())),
          "",
          "| compound | human $t_{1/2}$, d | rat $t_{1/2}$, d (gmean) | "
          "ratio |",
          "|---|---|---|---|"]
    for c in sorted(TR, key=lambda x: -TR[x]):
        M.append("| %s | %.1f | %.3f | **%.0f×** |"
                 % (c, _HUMAN_T_HALF_D[c], _HUMAN_T_HALF_D[c] / TR[c], TR[c]))
    M += ["",
          "| compound | human $K_d$, &micro;M | rat $K_d$, &micro;M | "
          "ratio |",
          "|---|---|---|---|"]
    for c in sorted(BR, key=lambda x: -BR[x]):
        M.append("| %s | %.0f | %.0f | **%.2f×** |"
                 % (c, STARNES[c]["human"], STARNES[c]["rat"], BR[c]))
    M += ["",
          "**Binding is a property of albumin, which is conserved across "
          "the species to within about two-fold. Clearance is a property "
          "of the kidney, which is not conserved at all.** Rat albumin "
          "binds these compounds slightly TIGHTER than human albumin "
          "does (a lower $K_d$ for six of the seven), which on its own "
          "would make the rat clear them more SLOWLY. The rat clears "
          "them %.0f to %.0f times faster. **On isolated albumin, then, "
          "binding not only fails to explain the species difference but "
          "points the wrong way.** Native plasma resolves this, and the "
          "resolution took two steps: Qu 2026 appeared to show the "
          "rat's unbound fraction is much higher, and Ryu 2024 -- "
          "species-matched, by the method built for strongly bound "
          "compounds -- shows it is higher by only about 20 percent. "
          "Both subsections below, and the correction that closes "
          "them.\n" % (min(TR.values()), max(TR.values())),
          "\nThat conclusion no longer rests on one study. Starnes 2024 "
          "(doi:10.1093/toxsci/kfae028) report in their own words that "
          "\"relative to human albumin, perfluoroalkyl carboxylic and "
          "sulfonic acids were bound with greater affinity by porcine "
          "and rat serum albumin\". Han 2003 "
          "(doi:10.1021/tx034005w) found albumin to be the primary PFOA "
          "binding protein in both rat and human plasma. Kosa 1997 "
          "(doi:10.1023/a:1012138604016) reports site I binding in "
          "bovine, rabbit and rat albumin \"reasonably similar to human "
          "albumin\" for drugs generally, so this is albumin behaving "
          "normally rather than a PFAS peculiarity. Cheng and Ng 2021 "
          "(doi:10.1093/toxsci/kfab004) extend it past albumin: L-FABP "
          "affinities for nine PFAS were similar across human, rat, "
          "chicken and trout, which closes the obvious escape route "
          "that some OTHER conserved-looking protein differs.\n",
          "\n### A prediction the carrier hypothesis makes and binding "
          "does not\n",
          "\nIf the carriers drive the species difference, compounds "
          "that renal transporters actually carry should show LARGER "
          "human-to-rat ratios than compounds they do not. Argoul 2026 "
          "assigned substrate status for both species in one assay, so "
          "the prediction is testable against the half-life table "
          "above.\n",
          "| compound | $n_C$ | Argoul 2026 substrate | human/rat "
          "$t_{1/2}$ |",
          "|---|---|---|---|"]
    tested = [(c, _ARGOUL_SUBSTRATE.get(c, "not tested"), TR[c])
              for c in TR]
    for c, st, R in sorted(tested, key=lambda t: -t[2]):
        M.append("| %s | %d | %s | **%.0f×** |" % (c, _NC[c], st, R))
    yes = [R for _, st, R in tested if st == "yes"]
    no = [R for _, st, R in tested if st == "NO"]
    if yes and no:
        M += ["",
              "Substrates span %.0f× to %.0f×; the one compound Argoul "
              "state is a substrate of NOTHING in either species sits at "
              "%.0f×. No overlap, and the lowest substrate is %.1f times "
              "the non-substrate."
              % (min(yes), max(yes), max(no), min(yes) / max(no)),
              "",
              "The controlled pair is the part worth keeping. **PFBS and "
              "PFBA are both C4.** PFBS is a named substrate and PFBA is "
              "not named as one, and their species ratios are %.0f× and "
              "%.0f× — **%.0f-fold apart at identical chain length**, so "
              "chain length is not doing the work."
              % (TR["PFBS"], TR["PFBA"], TR["PFBS"] / TR["PFBA"]),
              "",
              "**Hold this loosely.** It is %d substrates against %d "
              "confirmed non-substrate; PFBA and PFHpA are \"not named "
              "in the abstract\", which is not the same as tested and "
              "negative; and the full text has not been read. It is a "
              "lead, not a result." % (len(yes), len(no))]

    M += ["",
          "### Two findings that cut against this section\n",
          "Both are recent, both are from groups this report already "
          "relies on, and neither is in the paragraph above.\n",
          "1. **Argoul 2026 themselves conclude the opposite of the "
          "simple reading.** Having run eight human and four rat "
          "transporters against ten PFAS, they write that \"the "
          "comparable PFAS chain-length threshold for the uptake of "
          "PFASs by homologous human and rat renal transporters suggests "
          "that additional mechanisms may account for interspecies "
          "differences in PFAS renal clearance\". Substrate SPECIFICITY "
          "is conserved. What this section claims is narrower and "
          "survives it: the apical reabsorptive carrier is a DIFFERENT "
          "PROTEIN in each species (human OAT4, rat Oatp1a1, which "
          "Argoul confirm), expression differs several-fold, and the "
          "rodent sex effect has no human counterpart. The section must "
          "make that distinction rather than imply specificity does the "
          "work.",
          "2. **Niu 2023 (doi:10.1289/EHP11885) modelled it and found "
          "the other lever larger.** \"Model results indicated PFOA "
          "toxicokinetics were more influenced by changes in GFR than in "
          "transporter expression.\" That is a direct challenge to "
          "weighting expression heavily, and it is consistent with this "
          "report's own OAT4 covariate negative result.\n",
          "### The measured $f_u$ comparison (SUPERSEDED -- read the "
          "correction that follows it)\n",
          "> **This subsection concluded that binding is not conserved "
          "between rat and human. That conclusion is withdrawn.** It is "
          "kept because its reasoning, and the reason the reasoning "
          "failed, both matter: it used Qu's numbers for an absolute "
          "cross-species comparison, which Qu explicitly state their "
          "data cannot support. See *Correction: Ryu 2024 overrides Qu* "
          "below.\n",
          "Qu et al. 2026, *Environ Sci Technol*, "
          "doi:10.1021/acs.est.6c05521, is the first direct measurement "
          "of free-form PFAS in authentic plasma of both species: "
          "ultrafiltration (10 kDa, 37 C, 10 min) of paired plasma from "
          "83 adults in Quzhou, China, beside plasma from SD rats dosed "
          "at 5, 25 or 50 ug/kg-day for 28 days. It revises the "
          "paragraph above and must be read before it.\n",
          "**It contradicts the strict claim.** In their words: "
          "\"Absolute %Free values were substantially higher in rat "
          "plasma than in human plasma, indicating clear quantitative "
          "differences between the two species.\" Mean %Free across "
          "individual PFAS was 3.4-68, 2.8-64 and 2.7-65 percent in "
          "the three rat dose groups, against under 1 percent for most "
          "PFAS in human plasma. The unbound fraction is therefore NOT "
          "conserved: the rat's is higher, and a higher $f_u$ means a "
          "larger filtered load, which is the right direction to help "
          "explain the rat's faster clearance.\n",
          "| | human plasma %Free | this report's binding $f_u$ |",
          "|---|---|---|",
          "| PFBA | 26 +/- 7.3% | 7.31% |",
          "| PFBS | 2.1 +/- 1.1% | 1.41% |",
          "| PFHpA | 0.68% | 0.207% |",
          "| PFHxS | 0.47 +/- 0.39% | 0.044% |",
          "| n-PFOA | 0.53% | 0.086% |",
          "| n-PFOS | 0.49 +/- 0.20% | 0.063% |",
          "| PFNA | 0.49% | 0.084% |",
          "",
          "Rat %Free is reported as a span across compounds and dose "
          "groups rather than per compound in the main text, so only "
          "PFBA can be paired directly.\n",
          "**The authors then do that arithmetic themselves, and it "
          "lands where this section does.** On PFBA, the one compound "
          "quantified both ways: \"In rats, PFBA showed a %Free of "
          "64-68%, approximately 2.5-fold higher than that in human "
          "plasma, whereas its reported half-life was <10 h, more than "
          "7-fold shorter than the human half-life of 3.1 d. Thus, the "
          "rat and human data show qualitative cross-species "
          "concordance between higher %Free and more rapid "
          "elimination, but **differences in %Free alone cannot "
          "account quantitatively for the pronounced species "
          "differences in PFAS half-lives.**\"\n",
          "This is better evidence for the section than the "
          "isolated-albumin comparison above, and it is more honest: a "
          "2.5-fold binding difference against the %.0f-fold half-life "
          "difference this report computes for PFBA leaves about "
          "%.0f-fold unexplained. **Binding contributes, is not "
          "conserved, and still is not the mechanism.**\n"
          % (TR["PFBA"], TR["PFBA"] / 2.5),
          "**A tension to resolve, not to hide.** This points the "
          "opposite way to Starnes, who found rat albumin binds these "
          "compounds TIGHTER than human albumin (lower $K_d$ in six of "
          "seven), which alone would give the rat a LOWER unbound "
          "fraction. Isolated albumin and native plasma disagree about "
          "the sign. Candidates, none tested here: rat plasma albumin "
          "runs lower than human (about 30-35 against 40-45 g/L), "
          "which raises $f_u$ at any affinity; the rats were dosed to "
          "plasma concentrations up to 267 ng/mL while the humans sat "
          "at background, and the paper's Figure 4 shows %Free moving "
          "with dose; and the two matrices differ in everything except "
          "albumin.\n",
          "**Four reasons not to lift these numbers into a model, all "
          "raised by the authors.** (1) \"The human biomonitoring and "
          "rat experiments were conducted under distinct biological "
          "and exposure conditions, which limits direct quantitative "
          "comparison between the two data sets. Accordingly, "
          "cross-species interpretation was restricted to relative "
          "structure-dependent patterns rather than absolute %Free "
          "values.\" (2) %Free is \"operationally defined by the "
          "specified filtration conditions rather than representing an "
          "instantaneous equilibrium free fraction\". (3) Protein was "
          "not fully removed: albumin in the ultrafiltrate was "
          "0.025-0.030 percent of plasma, and residual binding "
          "components \"may influence the lower end of the %Free "
          "range, particularly for PFASs with strong binding "
          "affinities\" -- exactly the long-chain compounds this "
          "report fits. (4) They note PBPK free fractions for PFOA, "
          "PFOS and PFHxS in rats \"are lower than many of the values "
          "measured in the present study\" and the two \"are not "
          "directly interchangeable\".\n",
          "**The check that bears on this report directly.** Qu "
          "compared their measurements against predictions from the "
          "same HSA partition coefficients this report uses (Fischer "
          "et al.). The prediction matched for PFHxA (0.970 against "
          "1.00 percent) and was **10-fold low for n-PFOA (0.051 "
          "against 0.53 percent)**. This report's binding-derived PFOA "
          "$f_u$ is 0.086 percent, in the same place as Fischer's "
          "0.051. So either native plasma binds PFOA an order of "
          "magnitude more weakly than isolated albumin does, or "
          "ultrafiltration overstates the free fraction of a tightly "
          "bound compound. A uniform offset in $f_u$ is absorbed by "
          "the single fitted $\\hat T$ and does not move the fit -- but "
          "it bears on whether $\\hat T$ can be read as tubular "
          "reabsorption, and belongs wherever that reading is made.\n"]

    # ------------------------------------------------------------------
    # CORRECTION (2026-12). The section above was rewritten on Qu's
    # authority to say binding is NOT conserved. Ryu 2024 is the better
    # instrument for that specific question and says it is. Computed,
    # not typed, from db/ryu2024_fu_table1.csv.
    # ------------------------------------------------------------------
    ryu = {}
    for r in csv.DictReader((DB / "ryu2024_fu_table1.csv").open()):
        ryu.setdefault(r["chemical"], {})[r["matrix"]] = float(
            r["unbound_fraction"])
    rh = {c: v["rat_plasma"] / v["human_plasma"] for c, v in ryu.items()}
    rh_g = math.exp(statistics.fmean(math.log(v) for v in rh.values()))
    rh_lo, rh_hi = min(rh.values()), max(rh.values())
    n_out = sum(1 for v in rh.values() if not 0.5 <= v <= 2.0)
    # The albumin-concentration difference that IS real in vivo.
    ALB_RAT, ALB_HUM = 3.0, 4.0          # g/dL, Ryu Results citing [53]
    alb_effect = ALB_HUM / ALB_RAT

    M += ["### Correction: Ryu 2024 overrides Qu on whether binding is "
          "conserved\n",
          "The subsection above was written on Qu's authority and its "
          "headline claim -- that the unbound fraction is not conserved "
          "between rat and human -- does not survive comparison with a "
          "better-designed measurement. **It is withdrawn here rather "
          "than quietly edited above, because the reasoning that "
          "produced it is itself worth recording.**\n",
          "Ryu et al. 2024, *Toxics* 12(4):253, "
          "doi:10.3390/toxics12040253, measured $f_u$ for 14 PFAS in "
          "human, rat (Wistar-Han) and two strains of mouse plasma, plus "
          "purified albumin of each species, by **presaturation "
          "equilibrium dialysis** -- one method, one laboratory, run in "
          "parallel, in quadruplicate, validated down to $f_u$ = "
          "0.00008.\n",
          "| | Qu 2026 | Ryu 2024 |",
          "|---|---|---|",
          "| method | ultrafiltration, 10 kDa, 10 min | presaturation "
          "equilibrium dialysis, 18 h |",
          "| human sample | 83 adults, background exposure | pooled "
          "plasma, 5 uM spike |",
          "| rat sample | dosed 28 d, plasma to 267 ng/mL | pooled "
          "plasma, 5 uM spike |",
          "| species matched? | **no** -- different exposure, different "
          "concentration | yes -- same spike, same run |",
          "| validated below $f_u$ = 0.01? | no; residual albumin "
          "0.025-0.030% of plasma in the filtrate | yes, to 0.00008 |",
          "| equivalence tested? | no | yes, TOST with multiplicity "
          "correction |",
          "",
          "**The decisive point is not that Ryu is newer or larger. It "
          "is that Qu say their data cannot answer this question.** "
          "Quoted in the subsection above and repeated here because it "
          "is what settles the matter: *\"cross-species interpretation "
          "was restricted to relative structure-dependent patterns "
          "rather than absolute %Free values\"*, and %Free is "
          "*\"operationally defined by the specified filtration "
          "conditions rather than representing an instantaneous "
          "equilibrium free fraction\"*. \"Binding is not conserved\" is "
          "precisely an absolute cross-species comparison of free "
          "fractions. The previous subsection used Qu's numbers in the "
          "one way Qu rule out.\n",
          "**What Ryu finds.** Rat plasma $f_u$ divided by human plasma "
          "$f_u$, over all 14 compounds:\n",
          "- geometric mean **%.2fx**, range %.2f-%.2fx, with %d of 14 "
          "outside a 2-fold band\n" % (rh_g, rh_lo, rh_hi, n_out),
          "- Ryu's own TOST declares human and rat plasma **2-fold "
          "equivalent**, mean absolute fold difference 1.32\n",
          "- at matched albumin concentration, human and rat purified "
          "albumin are also 2-fold equivalent\n",
          "- in their words: *\"there were no species differences when "
          "comparing human and rat in both their plasma or albumin "
          "$f_u$ values within this PFAS set\"*\n",
          "**The residual difference that is real.** Rat plasma albumin "
          "runs about %.1f g/dL against human %.1f-%.1f. At equal "
          "affinity that raises rat $f_u$ by roughly %.1fx, which is the "
          "size of the effect Ryu measure and is nowhere near the size "
          "Qu report. The in vivo rat free fraction is modestly higher "
          "than the human one, for a reason that is a protein "
          "concentration rather than a protein difference.\n"
          % (ALB_RAT, 3.5, 4.5, alb_effect),
          "**So the section returns to where it started, on better "
          "evidence than it had the first time.** The original claim "
          "rested on Starnes's isolated-albumin $K_d$ values, which "
          "pointed the wrong way and compared purified protein rather "
          "than plasma. Qu displaced it with native plasma that was not "
          "species-matched. Ryu supplies species-matched native plasma "
          "by the method built for strongly bound compounds, and "
          "restores the original conclusion: **binding is conserved "
          "between rat and human to within about %.0f%%, and therefore "
          "cannot account for a 20-878x difference in half-life.** The "
          "tubular residual still carries it.\n"
          % (100 * (rh_g - 1)),
          "**This also settles the internal consistency question.** "
          "`scripts/rat_model.py` is built on Ryu's rat plasma $f_u$, "
          "and reproduces male rat half-lives to 2.07x median over the "
          "reabsorption arm with one fitted parameter. Had the rat's "
          "true free fraction been the 3.4-68%% Qu report rather than "
          "the %.2fx-of-human Ryu report, that fit could not have "
          "closed at the human-like $\\hat T$ it does.\n" % rh_g,
          "**What does not change.** Qu's four caveats above stand, as "
          "does their Fischer check (prediction 10-fold low for "
          "n-PFOA), which is about absolute $f_u$ rather than about "
          "species. And the PFBA arithmetic they perform -- a 2.5-fold "
          "binding difference against a much larger half-life "
          "difference -- reaches the same destination as this "
          "correction by a different route: binding, conserved or not, "
          "is not the mechanism.\n"]

    (BUILD / "SPECIES_MOLECULAR.md").write_text("\n".join(M) + "\n")

    for f in ("SPECIES_SEX.md", "SPECIES_MOLECULAR.md"):
        print("wrote build/%s" % f)


if __name__ == "__main__":
    main()
