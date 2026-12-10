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
import pathlib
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

    L = ["## The sex difference is the species diagnostic\n",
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
    M = ["## Why the rat differs: the transporters are not the same set\n",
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
          "annotated %s and rat Oat2 %s, so the same gene name is a "
          "different sign of the same term. The rat also carries "
          "Oatp1a1, which humans have no orthologue for at all, and "
          "which is the carrier most often invoked for the rat's "
          "testosterone-regulated PFOA handling."
          % (E[("oat2", "human")][1] or "secretion",
             E[("oat2", "rat")][1] or "reabsorption"),
          "",
          "So the rat's 20–44× sex differences for PFOA, PFHxS and PFNA "
          "sit on a transporter set the human does not have, and the "
          "human's reabsorption sits on a carrier the rat does not have. "
          "That is the mechanistic reason the half-life ratio between "
          "species is 9–731× while the binding ratio is 1.02–1.62×: "
          "**binding is a property of albumin, which is conserved; "
          "clearance is a property of the kidney's carrier set, which is "
          "not.**\n"]
    (BUILD / "SPECIES_MOLECULAR.md").write_text("\n".join(M) + "\n")

    for f in ("SPECIES_SEX.md", "SPECIES_MOLECULAR.md"):
        print("wrote build/%s" % f)


if __name__ == "__main__":
    main()
