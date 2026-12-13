"""Is there an apical efflux clearance for PFAS? Mostly no, and that is the point.

M4 failed because every clearance it used measures one half of a two-step
process. Secretion is basolateral uptake (OAT1, OAT3) THEN apical efflux;
reabsorption is apical uptake (OAT4, URAT1) THEN basolateral efflux. This
script asks what exists for the completing steps.

The short answer: for the secretory side, kinetics exist for two apical
pumps in one system and cannot be scaled; for the reabsorptive side, nothing
quantitative exists at all; and the principal apical organic-anion pump of
the human proximal tubule has never been tested with any PFAS.

Run from tk_review/ :  python3 -I scripts/apical_efflux_gap.py
"""
import collections
import csv
import pathlib
import statistics as st
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT = HERE.parent / "build" / "APICAL_EFFLUX.md"

# Niu et al. 2023 (EHP 131:076002, doi:10.1289/EHP11885) is the
# state-of-the-science review of PFAS x renal transporters. Its Table 1 lists
# what had been tested, Table 3 the untested candidates. Both were read for
# this script; the absences below are from those tables.
NIU_CONFIRMED_PFOA = ["OAT1", "OAT3", "OAT4", "URAT1", "OATP2B1"]
NIU_UNTESTED_APICAL = ["P-gp (ABCB1)", "BCRP (ABCG2)"]
ABSENT_FROM_REVIEW = [
    ("MRP4 / ABCC4", "apical", "the principal apical organic-anion efflux "
     "pump of the human proximal tubule (van Aubel 2002); carries tenofovir "
     "and adefovir, and is expressed ~5x higher than MRP2"),
    ("NPT1 / SLC17A1", "apical", "apical organic-anion efflux, urate"),
    ("NPT4 / SLC17A3", "apical", "apical organic-anion efflux, urate"),
]


def main():
    from build_si_tables import namespace
    g = namespace()
    rows = [r for r in csv.DictReader(
        open(HERE.parent / "db" / "transporter_clearance_stage3.csv"))
        if "human" in (r["species"] or "").lower()]
    L = []
    w = L.append
    w("# Apical efflux clearance for PFAS: what exists\n")

    # ---- 1. what the field says -----------------------------------------
    w("\n## 1. The field's own account of the gap\n")
    w("Niu et al. (2023) reviewed every renal transporter tested with PFAS. "
      "Five transporters are confirmed to carry PFOA: %s. **All five are "
      "uptake transporters.** Their Discussion names the gap in their own "
      "words: *\"Studies on additional transporters, particularly efflux "
      "transporters, and on more PFAS ... are needed.\"*\n"
      % ", ".join(NIU_CONFIRMED_PFOA))
    w("\nTheir Table 3, of untested candidates, lists %s on the apical "
      "membrane. So as of that review there was no apical efflux "
      "measurement for any PFAS.\n" % " and ".join(NIU_UNTESTED_APICAL))

    w("\n## 2. What has appeared since, and why it still cannot be used\n")
    eff = [r for r in rows if r["transporter"] in ("P-gp", "BCRP")
           and r["clint_uL_min_mg"]]
    w("Niu 2026 supplies exactly the missing measurement for two of those "
      "candidates, and it is already in `db/transporter_clearance_stage3.csv`:\n")
    w("| transporter | PFAS | $K_m$ (µM) | $V_{max}$ | $CL_{int}$ "
      "(µL/min/mg) | scaled to kidney? |")
    w("|---|---|---|---|---|---|")
    for r in sorted(eff, key=lambda x: (x["transporter"], x["chemical"])):
        w("| %s | %s | %s | %s | %s | **no** |"
          % (r["transporter"], r["chemical"], r["km_uM"],
             r["vmax_nmol_min_mg"], r["clint_uL_min_mg"]))
    w("\nThe blocker is in the file's own scaling note: *\"no REF or RAF "
      "published for P-gp ... a RAF would need a transporter-selective "
      "probe, which does not exist for it.\"* The OAT uptake clearances "
      "carry a relative expression factor and are scaled to human kidney; "
      "these do not and cannot be. A ratio of a scaled number to an "
      "unscaled one is not a balance.\n")

    # ---- 3. the bound we can still put on it -----------------------------
    w("\n## 3. The one comparison that is defensible, and what it bounds\n")
    per = collections.defaultdict(list)
    for r in rows:
        if r["clint_uL_min_mg"]:
            try:
                per[(r["chemical"], r["transporter"])].append(
                    float(r["clint_uL_min_mg"]))
            except ValueError:
                pass
    w("Both sets are reported as µL/min/mg, so the *raw* numbers can at "
      "least be put beside each other, before any scaling:\n")
    w("| PFAS | OAT1 uptake (raw) | OAT3 uptake (raw) | P-gp efflux | "
      "BCRP efflux | efflux / uptake |")
    w("|---|---|---|---|---|---|")
    ratios = {}
    for c in ("PFOA", "PFOS"):
        o1 = per.get((c, "OAT1")); o3 = per.get((c, "OAT3"))
        pg = per.get((c, "P-gp")); bc = per.get((c, "BCRP"))
        up = (st.mean(o1) if o1 else 0) + (st.mean(o3) if o3 else 0)
        dn = (st.mean(pg) if pg else 0) + (st.mean(bc) if bc else 0)
        ratios[c] = dn / up
        w("| %s | %s | %s | %s | %s | **%.1f×** |"
          % (c, "%.1f" % st.mean(o1) if o1 else "—",
             "%.1f" % st.mean(o3) if o3 else "—",
             "%.1f" % st.mean(pg) if pg else "—",
             "%.1f" % st.mean(bc) if bc else "—", dn / up))
    lo_c, hi_c = min(ratios, key=ratios.get), max(ratios, key=ratios.get)
    w("\nOn that raw basis apical efflux capacity exceeds basolateral "
      "uptake capacity by %.1f-fold for %s and %.1f-fold for %s, which "
      "would mean efflux is **not** rate-limiting and the secretory flux "
      "is set by uptake after all. If that survived scaling it would make "
      "the contradiction in section 4 of `ALBUMIN_UPTAKE.md` real rather "
      "than an artefact: the corrected balance would genuinely predict net "
      "secretion while the fitted $\\hat T$ requires net reabsorption.\n"
      % (ratios[lo_c], lo_c, ratios[hi_c], hi_c))
    w("\nIt almost certainly does not survive scaling, and the bias runs "
      "the wrong way. Inside-out vesicles are normalised per mg of vesicle "
      "protein, which is enriched in plasma membrane relative to the "
      "whole-cell protein the OAT assays are normalised to, so the same "
      "transport rate yields a larger number in vesicles. The comparison "
      "is therefore an upper bound on the efflux side and cannot establish "
      "that efflux is fast. What it does establish is the weaker and still "
      "useful claim that **apical efflux is not obviously negligible**, so "
      "treating basolateral uptake as secretory clearance is not a safe "
      "approximation in either direction.\n")

    # ---- 4. what is missing entirely -------------------------------------
    w("\n## 4. What is missing entirely\n")
    w("| transporter | membrane | why it matters | PFAS data |")
    w("|---|---|---|---|")
    for name, mem, why in ABSENT_FROM_REVIEW:
        w("| **%s** | %s | %s | none |" % (name, mem, why))
    w("| OST$\\alpha/\\beta$ | basolateral | completes reabsorption after "
      "OAT4 apical uptake | substrate calls only, no kinetics |")
    w("| MRP2 / ABCC2 | apical | apical anion efflux | substrate calls "
      "only (PFBS, PFHxS, PFOS), no kinetics |")
    w("\nThe most striking absence is MRP4. It is the established principal "
      "apical organic-anion efflux pump of the human proximal tubule, it is "
      "expressed about fivefold higher than MRP2 there, and it is the pump "
      "shown to carry tenofovir and adefovir out of the tubule cell. It "
      "appears nowhere in Niu's review: not among the tested transporters, "
      "not even among the untested candidates. No PFAS has been tested "
      "against it.\n")
    w("\nThe reabsorptive side is worse. $\\hat T$ describes net "
      "reabsorption, and reabsorption requires OAT4 apical uptake followed "
      "by basolateral efflux through OST$\\alpha/\\beta$. The only "
      "OST$\\alpha/\\beta$ data for PFAS are substrate/non-substrate calls "
      "in HEK293 cells with no kinetics, and the database records the "
      "direction itself as disputed. So the completing step of the process "
      "the model's one parameter is named after has never been quantified "
      "for any PFAS.\n")

    # ---- 5. what would settle it -----------------------------------------
    w("\n## 5. What would actually settle it\n")
    w("Two experiments, in order of value.\n")
    w("1. **MRP4 vesicle kinetics for the eight fitted compounds**, with a "
      "relative activity factor against a selective probe so the result can "
      "be scaled to kidney. This is the measurement whose absence makes the "
      "secretory leg unquantifiable, and it is a standard assay.\n")
    w("2. **Net transcellular flux in a polarised proximal-tubule "
      "monolayer** expressing the basolateral and apical carriers together, "
      "with 4%% albumin on the basolateral side only. That reproduces the "
      "in-vivo asymmetry directly and returns a net secretory or "
      "reabsorptive clearance rather than a half-reaction, which is what "
      "$T$ actually is. No such measurement exists for any PFAS.\n")
    w("\nUntil one of those exists, $T$ stays a fitted residual. That is "
      "not a modelling choice this report made; it is what the transporter "
      "literature currently permits.\n")

    OUT.write_text("\n".join(L) + "\n")
    print("\n".join(L))
    print("\nwrote %s" % OUT.relative_to(HERE.parent))


if __name__ == "__main__":
    main()
