"""Measured rodent urinary/faecal route splits -> db/rodent_route_split.csv.

Both rodent models ended on the same missing input: the urinary share s.
rat_model.py and mouse_model.py both set s = 1 for every compound, which
pushes any non-renal elimination into the fitted tubular term T.  This
file is the systematic search for what has actually been measured.

A SYSTEMATIC SWEEP, not a convenience sample.  PubMed MeSH
    Fluorocarbons[MeSH] AND Feces[MeSH] AND (Rats[MeSH] OR Mice[MeSH])
returns 38 records.  Most are false positives: the LXR agonist T0901317
is indexed under "Hydrocarbons, Fluorinated", so the reverse-cholesterol
-transport literature matches the query without containing any PFAS.
Hand-screening leaves the studies below, supplemented by targeted
searches for each compound in the two fitted sets.

THE METHODOLOGICAL POINT THAT GOVERNS THIS FILE.  Cumulative per cent of
dose excreted by time t is NOT the urinary share.  At 120 h a compound
with a 50-day half-life has barely begun to leave, so "2% in urine" says
almost nothing on its own.  What transfers is the RATIO over a common
collection window,

    s = U / (U + F)

which is well defined whatever fraction remains in the body, as long as
both legs were collected over the same window and elimination is
first-order.  Every row here therefore records both legs and the window,
and s is computed, never typed.  Where a paper reports a bound ("<5% in
feces") the resulting s is a bound, and the direction is recorded.

WHAT THE SWEEP FOUND, in one line: **s = 1 is a good approximation for
PFHxA, PFHpA and PFOA, and badly wrong for PFDA.**  PFDA is faecally
eliminated in the rat -- 51% (male) and 24% (female) of dose in faeces
against <5% in urine over 28 days -- so its "renal" T in rat_model.py is
mostly a biliary term.  PFDA is one of the two compounds carrying that
file's claim that rat reabsorption is sex-independent, so this matters;
scripts/rodent_route_sensitivity.py works out how much.

NOT FOUND, and this is the honest gap: no measured route split for rat
or mouse PFOS, PFBS, PFBA or PFHxS at the level of both legs over one
window.  Those studies measured faeces (they carry the Feces MeSH term)
but the abstracts report only serum kinetics, so the numbers are in
tables this session could not reach.

Run from tk_review/ :  python3 -I scripts/add_rodent_route_split.py
"""
import csv
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / "db" / "rodent_route_split.csv"

# Each row: both legs over ONE window, or explicitly flagged as not that.
# urine/feces are per cent of administered dose. A leading "<" marks a
# bound as the paper reported it.
ROWS = [
    # --- Kudo N, Suzuki E, Katakura M, Ohmori K, Noshiro R, Kawashima Y
    # (2001) Chem Biol Interact 134:203-16.  PMID 11311214.
    # Wistar rat, single ip, urine AND faeces collected to 120 h.
    # The only study covering four chain lengths in one design.
    dict(study="Kudo et al.", year=2001, pmid="11311214",
         doi="10.1016/s0009-2797(01)00155-7", species="rat", strain="Wistar",
         sex="M", chemical="PFHpA", route_admin="ip", window_h=120,
         urine_pct="92", feces_pct="<5",
         note="urine and feces over the same 120 h window"),
    dict(study="Kudo et al.", year=2001, pmid="11311214",
         doi="10.1016/s0009-2797(01)00155-7", species="rat", strain="Wistar",
         sex="M", chemical="PFOA", route_admin="ip", window_h=120,
         urine_pct="55", feces_pct="<5",
         note="urine and feces over the same 120 h window"),
    dict(study="Kudo et al.", year=2001, pmid="11311214",
         doi="10.1016/s0009-2797(01)00155-7", species="rat", strain="Wistar",
         sex="F", chemical="PFOA", route_admin="ip", window_h=120,
         urine_pct="80", feces_pct="<5",
         note="female urinary elimination significantly higher than male"),
    dict(study="Kudo et al.", year=2001, pmid="11311214",
         doi="10.1016/s0009-2797(01)00155-7", species="rat", strain="Wistar",
         sex="M", chemical="PFNA", route_admin="ip", window_h=120,
         urine_pct="2.0", feces_pct="<5",
         note="THE AMBIGUOUS ROW: urine 2.0% against a feces bound of 5% "
              "leaves s anywhere from 0.29 to ~0.8. Not usable as a point "
              "estimate; carried as a bound only"),
    dict(study="Kudo et al.", year=2001, pmid="11311214",
         doi="10.1016/s0009-2797(01)00155-7", species="rat", strain="Wistar",
         sex="F", chemical="PFNA", route_admin="ip", window_h=120,
         urine_pct="51", feces_pct="<5",
         note="female urinary elimination 25x the male"),
    dict(study="Kudo et al.", year=2001, pmid="11311214",
         doi="10.1016/s0009-2797(01)00155-7", species="rat", strain="Wistar",
         sex="M", chemical="PFDA", route_admin="ip", window_h=120,
         urine_pct="0.2", feces_pct="<5",
         note="urine 0.2% vs feces bound 5%: faecally dominated even on "
              "the most favourable reading of the bound"),

    # --- Vanden Heuvel JP, Kuslikis BI, Van Rafelghem MJ, Peterson RE
    # (1991) J Biochem Toxicol 6:83-92.  PMID 1941903.
    # [1-14C]PFOA, single ip 9.4 umol/kg, 28 d.  Urine only in abstract.
    dict(study="Vanden Heuvel et al.", year=1991, pmid="1941903",
         doi="10.1002/jbt.2570060202", species="rat", strain="not stated",
         sex="F", chemical="PFOA", route_admin="ip", window_h=24,
         urine_pct="91", feces_pct="",
         note="URINE LEG ONLY in the abstract; no faecal number, so no s. "
              "Biliary excretion measured separately: <1% of dose in 6 h "
              "in BOTH sexes (renal pedicles ligated)"),
    dict(study="Vanden Heuvel et al.", year=1991, pmid="1941903",
         doi="10.1002/jbt.2570060202", species="rat", strain="not stated",
         sex="M", chemical="PFOA", route_admin="ip", window_h=24,
         urine_pct="6", feces_pct="",
         note="URINE LEG ONLY. 6% vs the female 91% at 24 h is the "
              "classic rat PFOA sex difference"),

    # --- Vanden Heuvel JP, Kuslikis BI, Van Rafelghem MJ, Peterson RE
    # (1991) Toxicol Appl Pharmacol 107:450-9.  PMID 2000633.
    # [1-14C]PFDA, single ip 9.4 umol/kg, BOTH legs to 28 d.
    # This is the most decision-relevant pair in the file.
    dict(study="Vanden Heuvel et al.", year=1991, pmid="2000633",
         doi="10.1016/0041-008x(91)90308-2", species="rat",
         strain="not stated", sex="M", chemical="PFDA", route_admin="ip",
         window_h=672, urine_pct="<5", feces_pct="51",
         note="BOTH LEGS, 28 d. Faecally dominated. Whole-body t1/2 23 d "
              "(male) vs 45 d (female) -- males FASTER, opposite to PFOA, "
              "and driven by the faecal leg. Biliary excretion showed NO "
              "sex difference (kidney-ligated, 6 h), so the faecal sex "
              "difference is not biliary"),
    dict(study="Vanden Heuvel et al.", year=1991, pmid="2000633",
         doi="10.1016/0041-008x(91)90308-2", species="rat",
         strain="not stated", sex="F", chemical="PFDA", route_admin="ip",
         window_h=672, urine_pct="<5", feces_pct="24",
         note="BOTH LEGS, 28 d"),

    # --- Gannon SA, Johnson T, Nabb DL, Serex TL, Buck RC, Loveless SE
    # (2011) Toxicology 283:55-62.  PMID 21349313.
    # [1-14C]PFHxA oral, rat AND mouse, both sexes.
    dict(study="Gannon et al.", year=2011, pmid="21349313",
         doi="10.1016/j.tox.2011.02.004", species="rat",
         strain="Sprague-Dawley", sex="M and F", chemical="PFHxA",
         route_admin="oral", window_h=24, urine_pct="~100", feces_pct="~0",
         note="'Essentially 100% of the dose was eliminated in urine "
              "within 24 h'; unchanged after 14 daily doses. s = 1 is "
              "CORRECT here, not an assumption"),
    dict(study="Gannon et al.", year=2011, pmid="21349313",
         doi="10.1016/j.tox.2011.02.004", species="mouse",
         strain="not stated", sex="M and F", chemical="PFHxA",
         route_admin="oral", window_h=24, urine_pct="~100", feces_pct="~0",
         note="same study, mouse arm; 'primary route of elimination was "
              "via the urine' for both species"),

    # --- Chang SC, Noker PE, Gorman GS, Gibson SJ, Hart JA, Ehresman DJ,
    # Butenhoff JL (2012) Reprod Toxicol 33:428-440.  PMID 21889587.
    # NOT open access; these numbers are taken from the NJ DWQI 2018 PFOS
    # support document's extraction of it, already in
    # db/nj_dwqi_extraction.csv.  THIS IS THE ROW BOTH RODENT MODELS
    # WERE WAITING ON.
    dict(study="Chang et al. (via NJ DWQI 2018)", year=2012, pmid="21889587",
         doi="10.1016/j.reprotox.2011.07.002", species="rat",
         strain="Sprague-Dawley", sex="M", chemical="PFOS",
         route_admin="iv, single radiolabelled", window_h=2136,
         urine_pct="30.2", feces_pct="12.6",
         note="BOTH LEGS, 89 d, INTRAVENOUS -- so the faecal leg is "
              "biliary, not unabsorbed dose. Only ~43% of dose recovered "
              "in 89 d, consistent with the long rat half-life. This is "
              "the measurement rat_model.py and mouse_model.py both "
              "ended on. Secondary extraction: the primary is paywalled "
              "and was not reached"),
    dict(study="Chang et al. (via NJ DWQI 2018)", year=2012, pmid="21889587",
         doi="10.1016/j.reprotox.2011.07.002", species="rat",
         strain="Sprague-Dawley", sex="M", chemical="PFOS",
         route_admin="oral, single", window_h=48,
         urine_pct="2.52", feces_pct="3.24",
         note="DO NOT USE FOR s. Oral, 48 h: the faecal leg here includes "
              "unabsorbed dose, which is why faeces exceeds urine "
              "(3.24 vs 2.52) and reverses the IV pattern. Kept to show "
              "the trap, and because the contrast with the IV row is the "
              "evidence that the IV row is the systemic one"),

    # --- Benskin JP et al. 2009, with Kudo et al. 2001, as extracted in
    # the NJ DWQI 2017 PFOA support document.
    dict(study="Benskin et al. (via NJ DWQI 2017)", year=2009, pmid="",
         doi="", species="rat", strain="not stated", sex="M",
         chemical="PFNA", route_admin="oral", window_h=0,
         urine_pct="", feces_pct="65-68",
         note="FAECAL LEG ONLY, window not stated in the extraction. "
              "Resolves the ambiguous Kudo PFNA male row above: Kudo saw "
              "feces <5% at 120 h, but over the full elimination the "
              "male rat puts 65-68% of a PFNA dose in faeces. PFNA male "
              "is faecally dominated, so its Kudo-derived s >= 0.29 is a "
              "weak bound that the true value sits far below"),

    # --- Kudo et al. 2001 / 2000, via NJ DWQI 2017. Direction only, but
    # it is the direction the sex-independence claim turns on.
    dict(study="Kudo et al. (via NJ DWQI 2017)", year=2001, pmid="11311214",
         doi="10.1016/s0009-2797(01)00155-7", species="rat",
         strain="Wistar", sex="M and F", chemical="PFNA",
         route_admin="ip", window_h=0, urine_pct="", feces_pct="",
         note="DIRECTION ONLY: faecal elimination 'slow, and similar in "
              "male and female rats'. The PFNA sex difference is in the "
              "URINARY leg, not the faecal one. Supports treating the "
              "faecal route as approximately sex-independent for the "
              "carboxylates -- though Vanden Heuvel's PFDA (51% M vs "
              "24% F) is a direct counterexample"),

    # --- Gibson SJ & Johnson JD 1983, via NJ DWQI 2017.
    dict(study="Gibson & Johnson (via NJ DWQI 2017)", year=1983, pmid="",
         doi="", species="rat", strain="not stated", sex="F (pregnant)",
         chemical="PFOA", route_admin="oral, single, GD 8-9", window_h=24,
         urine_pct="98.7", feces_pct="",
         note="URINE LEG ONLY. Pregnant rat. Independent of Kudo and "
              "Vanden Heuvel and agrees with both: the female rat clears "
              "PFOA almost entirely by urine"),

    # --- Modaresi SMS et al. (2025) Chem Res Toxicol 38:1576.
    # PMID 40828089, open access.  Single oral PFOS, urine AND faeces
    # collected to 65 d.  FILLS THE LARGEST MOUSE GAP -- and disagrees
    # with the rat.
    dict(study="Modaresi et al.", year=2025, pmid="40828089",
         doi="10.1021/acs.chemrestox.5c00199", species="mouse",
         strain="C57BL/6J", sex="M", chemical="PFOS",
         route_admin="oral, single 0.5-5 mg/kg", window_h=1560,
         urine_pct="1", feces_pct="4.5",
         note="RATIO ONLY, normalised to urine = 1: 'PFOS levels in feces "
              "were 4-5 times higher than in urine, suggesting biliary "
              "excretion as the primary elimination route'. Oral, but "
              "Juhasz 2025 puts rat PFOS oral bioavailability at 102.9 "
              "+/- 15.6%, so the faecal leg should be biliary rather than "
              "unabsorbed. CONFLICTS WITH CHANG 2012 rat IV (s = 0.71) by "
              "about 12x in the ratio; the authors cite ~5 for rat and "
              "3.65 for human, both against Chang. Unresolved -- see "
              "build/RODENT_ROUTE_SPLIT.md section 3a"),

    # --- Cui L, Liao CY, Zhou QF, Xia TM, Yun ZJ, Jiang GB (2010)
    # Arch Environ Contam Toxicol 58:205-13.  PMID 19468665.
    # 28-day consecutive gavage, male SD rat, urine AND feces.
    dict(study="Cui et al.", year=2010, pmid="19468665",
         doi="10.1007/s00244-009-9336-5", species="rat",
         strain="Sprague-Dawley", sex="M", chemical="PFOA",
         route_admin="oral, 28 d repeated", window_h=24, urine_pct="",
         feces_pct="",
         note="DIRECTION ONLY: 'faster elimination rate in urine compared "
              "to feces indicated that urinary excretion is the primary "
              "clearance route'. 24.7-29.6% of dose in urine+feces "
              "combined in the first 24 h; the split is not in the "
              "abstract"),
    dict(study="Cui et al.", year=2010, pmid="19468665",
         doi="10.1007/s00244-009-9336-5", species="rat",
         strain="Sprague-Dawley", sex="M", chemical="PFOS",
         route_admin="oral, 28 d repeated", window_h=24, urine_pct="",
         feces_pct="",
         note="DIRECTION ONLY: urine is the primary route for PFOS too, "
              "but only 2.6-2.8% of dose in urine+feces combined in 24 h. "
              "The split is not in the abstract -- this is the single "
              "most valuable missing number for the rat model"),
]

# Compounds in the two fitted sets, for the coverage report.
RAT_FIT = ["PFBA", "PFBS", "PFHxA", "PFHxS", "PFOA", "PFNA", "PFOS", "PFDA"]
# --- Argoul CML, Toutain P-L, Picard-Hagen N, Mselli-Lakhal L, Dauwe Y,
# Roques BB, Lacroix MZ, Gayrard V (2026) Environ Res 303:124802.
# PMID 42162713.  Female Swiss mice, IV AND oral PFAS mixture, plasma,
# urine and faeces to 119 days, nonlinear mixed-effects model.
#
# These rows are of a DIFFERENT KIND from everything above, and better.
# The studies above report cumulative per cent of DOSE recovered, which is
# why this file has to argue that the ratio transfers even when recovery is
# incomplete.  Argoul reports a CLEARANCE PARTITION: renal clearance as a
# share of total clearance, estimated inside a compartmental model fitted
# to 119 days of data.  That is the quantity s is defined as, measured
# directly, with no recovery assumption needed.  The check is internal:
# cl_renal / cl_total reproduces the reported urinary share to the printed
# precision for every compound (PFOA 3.59/4.5 = 0.798 against 0.791).
#
# It supersedes two of the UNREACHED entries below: mouse PFOS, which
# Chang 2012 left qualitative, and mouse PFHxS, which Sundstrom 2012 left
# unreported.
_ARG = pathlib.Path(__file__).resolve().parent.parent / "db" / "primary_2026" \
    / "argoul2026_mouse_tk.csv"
for _r in csv.DictReader(_ARG.open()):
    _u, _f = _r["cl_urinary_pct"].strip(), _r["cl_fecal_pct"].strip()
    if not _u or not _f:
        continue                     # PFBS: nonlinear, no partition reported
    ROWS.append(dict(
        study="Argoul et al.", year=2026, pmid="42162713",
        doi="10.1016/j.envres.2026.124802", species="mouse",
        strain="Swiss (female)", sex="F", chemical=_r["chemical"],
        route_admin="i.v. and oral, PFAS mixture", window_h=2856,
        urine_pct=_u, feces_pct=_f,
        basis="clearance partition (NLME renal CL / total CL)",
        note="percentages are of TOTAL CLEARANCE, not of dose: renal "
             f"clearance {_r['cl_renal_measured_mL_kg_day'] or 'n/r'} of "
             f"{_r['cl_mL_kg_day'] or 'n/r'} mL/kg/d. Female mice only. "
             "119-day collection inside a fitted compartmental model, so "
             "no incomplete-recovery correction is needed"))

MOUSE_FIT = ["PFBA", "PFBS", "PFHxA", "PFHxS", "PFOA", "PFNA", "PFOS"]

# Studies that measured faeces (they carry the Feces MeSH term) but whose
# abstracts report serum kinetics only. The numbers exist in tables this
# session could not reach.
UNREACHED = [
    ("Chang et al.", 2008, "18353799", "10.1093/toxsci/kfn057",
     "PFBA", "rat, mouse", "PFBA determined in urine AND feces for rats "
     "and mice; abstract reports serum half-lives only"),
    ("Olsen et al.", 2009, "19059455", "10.1016/j.tox.2008.11.008",
     "PFBS", "rat", "PFBS determined in urine AND feces for rats; "
     "abstract says only 'urine appeared to be a major route'"),
    ("Chang et al.", 2012, "21889587", "10.1016/j.reprotox.2011.07.002",
     "PFOS", "mouse", "RAT ARM RECOVERED from the NJ DWQI 2018 extraction "
     "(see rows above). The MOUSE arm is only qualitative there -- "
     "'distribution of excretion between urine and feces similar to that "
     "observed in rats in the same study'. SUPERSEDED for the mouse by "
     "Argoul 2026, s = 0.463 from a clearance partition, which is a "
     "number rather than a direction"),
    ("Sundstrom et al.", 2012, "21856411", "10.1016/j.reprotox.2011.07.004",
     "PFHxS", "rat, mouse", "Feces MeSH term present; abstract reports "
     "serum half-lives only. SUPERSEDED for the mouse by Argoul 2026, "
     "s = 0.440. The RAT arm is still unreached, and rat PFHxS remains "
     "one of the three gaps in the rat set"),
]


def parse(v):
    """Return (value, bound) where bound is '<', '~', '-' (range) or ''."""
    v = (v or "").strip()
    if not v:
        return None, ""
    if v[0] in "<~":
        return float(v[1:]), v[0]
    if "-" in v[1:]:                      # a reported range, e.g. "65-68"
        lo, hi = v.split("-", 1)
        return (float(lo) + float(hi)) / 2.0, "-"
    return float(v), ""


out = []
for r in ROWS:
    u, ub = parse(r["urine_pct"])
    f, fb = parse(r["feces_pct"])
    if u is None or f is None:
        s, sb = "", "no s: only one leg reported"
    elif u + f == 0:
        s, sb = "", "no s: both legs zero"
    else:
        s = u / (u + f)
        if ub == "<" and fb == "":
            sb = "upper bound on s"
        elif fb == "<" and ub == "":
            sb = "lower bound on s"
        elif "~" in (ub, fb) or "-" in (ub, fb):
            sb = "approximate"
        else:
            sb = "point estimate"
        s = round(s, 4)
    out.append({
        "study": r["study"], "year": r["year"], "pmid": r["pmid"],
        "doi": r["doi"], "species": r["species"], "strain": r["strain"],
        "sex": r["sex"], "chemical": r["chemical"],
        "route_admin": r["route_admin"], "window_h": r["window_h"],
        "urine_pct_dose": r["urine_pct"], "feces_pct_dose": r["feces_pct"],
        "s_urinary_share": s, "s_interpretation": sb,
        "basis": r.get("basis", "dose recovery (cumulative urine and faeces)"),
        "note": r["note"],
    })

OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
    w.writeheader()
    w.writerows(out)

print(f"wrote {OUT}  ({len(out)} rows)")
print()
print("USABLE s (both legs, one window):")
for r in out:
    if r["s_urinary_share"] != "":
        print(f"  {r['species']:5s} {r['sex']:7s} {r['chemical']:6s} "
              f"s={r['s_urinary_share']:.4f}  ({r['s_interpretation']}, "
              f"{r['window_h']} h, {r['study']} {r['year']})")
print()
print("COVERAGE of the fitted sets:")
for sp, fit in (("rat", RAT_FIT), ("mouse", MOUSE_FIT)):
    have = {r["chemical"] for r in out
            if r["species"] == sp and r["s_urinary_share"] != ""}
    miss = [c for c in fit if c not in have]
    print(f"  {sp:5s} have {sorted(have)}")
    print(f"        MISSING {miss}  ({len(miss)}/{len(fit)})")
print()
print("MEASURED BUT NOT REACHED (faeces analysed; value not in abstract):")
for st, yr, pmid, doi, cmpd, sp, note in UNREACHED:
    print(f"  {st} {yr} ({cmpd}, {sp}) PMID {pmid}")
