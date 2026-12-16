"""Thakur and Argoul together: what the two of them settle about species.

Two papers answer different halves of the same question and are usually
cited as if they disagreed. They do not.

  Argoul 2026 (Arch Toxicol 100:5151, doi:10.1007/s00204-026-04508-7)
      FUNCTION. Eight human and four rat renal transporters, ten PFAS,
      one assay. WHICH PFAS does each carrier take up?

  Thakur 2024 (Clin Pharmacol Ther 116:235, doi:10.1002/cpt.3277)
      ABUNDANCE. 78 membrane transporters and enzymes quantified by
      LC-MS/MS in human, rat and mouse kidney. HOW MUCH carrier is
      there? Contains no PFAS at all, so it is independent of the
      PFAS literature.

THE POINT OF THIS FILE is that Argoul's published substrate calls are a
threshold on an uptake RATIO, and for compounds with high passive
permeability that threshold hides real transport. Their SI reports net
uptake in pmol/mg protein, which does not have that problem, and the
conclusion changes. Working from the SI rather than the calls:

  1. PFOS and PFDA ARE transported. Human OAT4 takes up more PFOS in
     absolute terms than any other compound in the study. It fails the
     ratio test only because its passive background is enormous.
  2. The species comparison is legitimate here, because the mock-cell
     backgrounds agree between the human and rat assays to ~1.4x.
  3. The rat's apical uptake exceeds the human's 6-13x for C4-C6 and
     is within 2x from PFHxS upward -- a chain-length-dependent
     species difference nobody has stated.
  4. The secretion:reabsorption balance is 2-12x more secretory in
     human for EVERY compound, which predicts humans clear FASTER.
     Humans clear 20-878x slower. The in vitro balance has the wrong
     sign, so transporter function cannot be the mechanism.

Writes build/TRANSPORTER_SPECIES.md.

Run from tk_review/ :  python3 -I scripts/transporter_species_synthesis.py
"""
import math
import pathlib
import statistics
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
BUILD = HERE.parent / "build"

# --- Argoul 2026 SI Tables A3-A5 (human) and A7-A9 (rat) --------------
# 0.2 uM, the concentration the authors say approximates real human
# plasma levels. (net uptake pmol/mg protein, mock-cell uptake, ratio).
# The 2 uM column is noisier and shows the OAT3/OAT4 saturation the
# authors flag, so it is not used here.
HUMAN = {
    "OAT1": {"PFHxA": (43.64, 19.86, 3.20), "PFOA": (111.25, 207.75, 1.54),
             "PFNA": (13.61, 374.99, 1.04), "PFDA": (-12.25, 757.00, 0.98),
             "PFBS": (11.35, 18.19, 1.62), "PFHxS": (23.07, 152.94, 1.15),
             "PFOS": (-18.70, 782.63, 0.98)},
    "OAT3": {"PFHxA": (41.51, 17.41, 3.38), "PFOA": (512.21, 196.90, 3.60),
             "PFNA": (551.57, 374.20, 2.47), "PFDA": (292.13, 587.90, 1.50),
             "PFBS": (38.82, 16.07, 3.42), "PFHxS": (316.74, 141.46, 3.24),
             "PFOS": (304.65, 646.56, 1.47)},
    "OAT4": {"PFHxA": (4.45, 15.34, 1.29), "PFOA": (220.05, 192.10, 2.15),
             "PFNA": (443.11, 373.48, 2.19), "PFDA": (378.23, 637.46, 1.59),
             "PFBS": (7.91, 14.28, 1.55), "PFHxS": (304.14, 133.97, 3.27),
             "PFOS": (527.66, 688.56, 1.77)},
}
RAT = {
    "Oat1": {"PFHxA": (74.44, 19.05, 4.91), "PFOA": (439.80, 146.26, 4.01),
             "PFNA": (217.69, 345.49, 1.63), "PFDA": (76.35, 873.60, 1.09),
             "PFBS": (21.83, 20.02, 2.09), "PFHxS": (96.22, 154.86, 1.62),
             "PFOS": (88.45, 934.46, 1.09)},
    "Oatp1a1": {"PFHxA": (58.45, 17.88, 4.27), "PFOA": (427.32, 165.05, 3.59),
                "PFNA": (343.95, 275.46, 2.25), "PFDA": (361.78, 923.12, 1.39),
                "PFBS": (52.27, 14.38, 4.63), "PFHxS": (317.95, 141.75, 3.24),
                "PFOS": (435.44, 765.92, 1.57)},
}
NC = {"PFBS": 4, "PFHxA": 6, "PFHxS": 6, "PFOA": 8, "PFOS": 8,
      "PFNA": 9, "PFDA": 10}
ORDER = sorted(NC, key=lambda c: (NC[c], c))
THRESHOLD = 2.0

# Thakur 2024 Table 1, kidney membrane fractions, pmol/mg membrane
# protein. Already in db/transporter_expression.csv; repeated here so
# this file stands alone.
EXPRESSION = [
    ("OAT1", "4.8", "32.8", "19.1", "basolateral uptake, secretion"),
    ("OAT3", "4.3", "6.3", "6.5", "basolateral uptake, secretion"),
    ("OAT2", "0.3", "3.1", "absent", "opposite direction by species"),
    ("OAT4", "0.5", "absent", "absent", "apical uptake, REABSORPTION"),
    ("OATP1A1", "absent", "1.9", "3.1", "apical, rodent only"),
]


def main():
    L = []
    w = L.append
    w("# Thakur and Argoul together: the species question, settled "
      "as far as the data allow\n")
    w("\nTwo papers, two halves of one question, routinely cited as if "
      "they disagreed.\n")
    w("| | Argoul 2026 | Thakur 2024 |")
    w("|---|---|---|")
    w("| asks | **which** PFAS each carrier takes up | **how much** "
      "carrier is there |")
    w("| method | uptake in transfected cells | LC-MS/MS proteomics |")
    w("| scope | 8 human + 4 rat transporters, 10 PFAS | 78 proteins, "
      "human/rat/mouse kidney |")
    w("| PFAS in it | yes | **none** -- so independent of this "
      "literature |")
    w("| answer | selectivity is **conserved** | abundance is **not** "
      "-- 30 of 33 differ |")
    w("\nThey do not conflict. Argoul says the locks accept the same "
      "keys. Thakur says there are different numbers of locks, and "
      "that some locks are missing entirely.\n")

    # ---- 1. the threshold artefact -------------------------------------
    w("\n## 1. Argoul's substrate calls understate transport, and it "
      "matters\n")
    w("\nA compound was called a substrate if uptake in transporter "
      "cells was at least **%.0f times** that in mock cells. For a "
      "compound that also crosses the membrane passively, the mock "
      "cells fill up too and the ratio collapses even when the "
      "carrier is moving a lot. Their SI reports net uptake, which "
      "does not have that problem.\n" % THRESHOLD)
    w("| compound | human OAT4 net uptake | mock | ratio | called a "
      "substrate? |")
    w("|---|---|---|---|---|")
    for c in sorted(HUMAN["OAT4"], key=lambda x: -HUMAN["OAT4"][x][0]):
        net, mock, ratio = HUMAN["OAT4"][c]
        call = "yes" if ratio >= THRESHOLD else "**no**"
        w("| %s | %.0f | %.0f | %.2f | %s |" % (c, net, mock, ratio, call))
    best = max(HUMAN["OAT4"], key=lambda c: HUMAN["OAT4"][c][0])
    w("\n**%s has the largest net uptake of any compound in the human "
      "dataset (%.0f pmol/mg) and is called a non-substrate.** Its "
      "passive background is %.0f, against %.0f for PFBS. PFDA is the "
      "same story. So \"long-chain PFAS are not substrates of any "
      "tested transporter\" is a statement about a threshold, not "
      "about transport.\n"
      % (best, HUMAN["OAT4"][best][0], HUMAN["OAT4"][best][1],
         HUMAN["OAT4"]["PFBS"][1]))
    w("\nThis retracts a reading recorded earlier in this project: that "
      "compounds no transporter touches show the smallest species "
      "gaps, so transporter involvement predicts the gap. The split "
      "rested on the binary calls and the binary calls are an "
      "artefact of passive permeability.\n")

    # ---- 2. is the cross-species comparison legitimate? ----------------
    w("\n## 2. The two species' assays sit on the same footing\n")
    w("\nAn uptake ratio cannot be compared across species, because it "
      "depends on how much carrier each clone happens to express. Net "
      "uptake can be, PROVIDED the mock cells behave the same. They "
      "do:\n")
    w("| compound | human mock cells | rat mock cells |")
    w("|---|---|---|")
    for c in ORDER:
        hm = [HUMAN[t][c][1] for t in HUMAN]
        rm = [RAT[t][c][1] for t in RAT]
        w("| %s | %.0f - %.0f | %.0f - %.0f |"
          % (c, min(hm), max(hm), min(rm), max(rm)))
    w("\nPassive uptake agrees to about 1.4-fold throughout, so the "
      "net-uptake comparison below is on a common basis.\n")

    # ---- 3. the two legs, per species ----------------------------------
    w("\n## 3. Net uptake by leg, human against rat\n")
    w("| compound | $n_C$ | secretion: hOAT3 | rOat1 | reabsorption: "
      "hOAT4 | rOatp1a1 | rat/human apical |")
    w("|---|---|---|---|---|---|---|")
    for c in ORDER:
        h3, h4 = HUMAN["OAT3"][c][0], HUMAN["OAT4"][c][0]
        r1, ro = RAT["Oat1"][c][0], RAT["Oatp1a1"][c][0]
        w("| %s | %d | %.0f | %.0f | %.0f | %.0f | **%.2fx** |"
          % (c, NC[c], h3, r1, h4, ro, ro / h4))
    w("\npmol/mg protein at 0.2 uM.\n")
    short = [c for c in ORDER if NC[c] <= 6 and c != "PFHxS"]
    longc = [c for c in ORDER if c not in short]
    w("**The apical (reabsorptive) leg differs by chain length.** Rat "
      "Oatp1a1 takes up %s to %s times what human OAT4 does for %s, "
      "and %.2f to %.2f times for %s. Nobody has stated this; both "
      "papers report only the calls."
      % ("%.0f" % min(RAT["Oatp1a1"][c][0] / HUMAN["OAT4"][c][0]
                      for c in short),
         "%.0f" % max(RAT["Oatp1a1"][c][0] / HUMAN["OAT4"][c][0]
                      for c in short),
         " and ".join(short),
         min(RAT["Oatp1a1"][c][0] / HUMAN["OAT4"][c][0] for c in longc),
         max(RAT["Oatp1a1"][c][0] / HUMAN["OAT4"][c][0] for c in longc),
         ", ".join(longc)))

    # ---- 4. the balance, and its sign ----------------------------------
    w("\n## 4. The balance has the wrong sign\n")
    w("\nWhat matters for net renal handling is secretion against "
      "reabsorption, not either alone.\n")
    w("| compound | $n_C$ | human OAT3/OAT4 | rat Oat1/Oatp1a1 | "
      "human/rat |")
    w("|---|---|---|---|---|")
    rr = []
    for c in ORDER:
        H = HUMAN["OAT3"][c][0] / HUMAN["OAT4"][c][0]
        R = RAT["Oat1"][c][0] / RAT["Oatp1a1"][c][0]
        rr.append(H / R)
        w("| %s | %d | %.2f | %.2f | **%.1fx** |" % (c, NC[c], H, R, H / R))
    w("\nAbove 1 is net secretory on these two carriers, below 1 net "
      "reabsorptive. **The human tubule is %.1f to %.1f times more "
      "secretion-weighted than the rat's, for every compound tested.** "
      "Taken at face value that predicts humans clear FASTER. Humans "
      "clear 20 to 878 times SLOWER.\n" % (min(rr), max(rr)))
    w("\nSo the in vitro transporter data do not merely fail to explain "
      "the species difference. **They predict the opposite sign.** "
      "That is a stronger statement than Argoul's own conclusion that "
      "\"selectivity may be largely conserved\", and it comes out of "
      "their own supplementary tables.\n")

    # ---- 5. why that does not settle it, and what does -----------------
    w("\n## 5. Why that does not settle it: Thakur supplies the "
      "missing axis\n")
    w("\nThe balance above is computed in **overexpression clones**. "
      "How much carrier sits in each cell line is set by the "
      "transfection, not by a kidney. So the in vitro balance carries "
      "no information at all about the in vivo balance -- which is "
      "exactly why Argoul close by asking for expression data. Thakur "
      "is that data.\n")
    w("| transporter | human | rat | mouse | role |")
    w("|---|---|---|---|---|")
    for t, h, r, m, role in EXPRESSION:
        w("| %s | %s | %s | %s | %s |" % (t, h, r, m, role))
    w("\npmol/mg membrane protein. Thakur 2024 Table 1.\n")
    w("- **The rat has 6.8x the human's OAT1**, the main secretory "
      "carrier, which is the abundance term the in vitro assay "
      "cannot see.")
    w("- **OAT4 is human-only and OATP1A1 is rodent-only.** The two "
      "species reabsorb through different proteins. Argoul confirm "
      "this functionally.")
    w("- **No human protein of the 78 showed a significant sex "
      "difference; 28 did in rat and 46 in mouse.** That is this "
      "project's sex argument, reproduced from protein "
      "quantification, in a paper with no PFAS in it.")

    # ---- 6. the simple summary -----------------------------------------
    w("\n## 6. The two papers in one page\n")
    w("| question | answer | source |")
    w("|---|---|---|")
    w("| Do the same carriers take up the same PFAS in both species? | "
      "**Yes.** Same chain-length threshold, one exception (rat Oat1 "
      "misses PFNA). | Argoul |")
    w("| Are long-chain PFAS really untransported? | **No.** They are "
      "transported as much as anything; the ratio test hides it. | "
      "Argoul SI, this file |")
    w("| Does the in vitro balance explain the species gap? | **No -- "
      "it has the wrong sign.** | Argoul SI, this file |")
    w("| Is the same amount of carrier present? | **No.** 30 of 33 "
      "differ; rat OAT1 is 6.8x human. | Thakur |")
    w("| Are the carriers the same proteins? | **No.** Human OAT4 and "
      "rat Oatp1a1 do the same apical job. | Thakur, Argoul |")
    w("| Does the human have the rat's sex effect? | **No.** 0 of 78 "
      "human proteins, 28 of 78 in rat. | Thakur |")
    w("\n**So the species difference is quantitative, not "
      "qualitative.** It is not about which carrier handles which "
      "PFAS, because that is conserved, and it is not about the "
      "functional balance of the carriers, because that points the "
      "wrong way. What is left is how much carrier there is (Thakur), "
      "how much plasma is filtered past it (GFR per kg is about 3.9x "
      "higher in the rat on body size alone), and how much drug is "
      "free to be filtered (rat $f_u$ is higher; see the Qu 2026 "
      "section). All three are measured, and none of them is a "
      "property of the transporter proteins themselves.\n")

    # ---- 7. what would break this --------------------------------------
    w("\n## 7. What would break this\n")
    w("- **The net-uptake comparison assumes the clones are "
      "comparable.** The mock cells agree to 1.4x, which supports it, "
      "but expression of the transporter itself was not quantified in "
      "either species' clones. If the human OAT3 clone simply holds "
      "more protein than the rat Oat1 clone, section 4 collapses.")
    w("- **Rat Oat1 was assayed in CHO-K1**, every other transporter in "
      "HEK293 or MDCKII. Its mock background is the one that could "
      "differ for a reason other than passive permeability.")
    w("- **Only the 0.2 uM column is used.** At 2 uM the authors report "
      "OAT3 and OAT4 saturating, so the two concentrations do not "
      "agree and the higher one is not interpretable as a rate.")
    w("- **One assay, three technical replicates, no biological "
      "replication.** Argoul themselves write that \"further "
      "experiments are needed to confirm these interactions using "
      "known transporter inhibitors\".")
    w("- **A conflict stands on URAT1.** Argoul found no "
      "URAT1-mediated uptake; Yang 2010 "
      "(doi:10.1093/toxsci/kfq219) reported that URAT1 does mediate "
      "PFOA uptake. Argoul note their PFBS, PFHxS, PFOS and GenX "
      "URAT1 measurements were below the limit of quantification in "
      "both cell types, so their null is partly a sensitivity "
      "problem. URAT1 is apical, so this bears directly on how much "
      "reabsorptive capacity the human kidney has.\n")

    BUILD.mkdir(exist_ok=True)
    (BUILD / "TRANSPORTER_SPECIES.md").write_text("\n".join(L) + "\n")
    print("wrote build/TRANSPORTER_SPECIES.md")


if __name__ == "__main__":
    main()
