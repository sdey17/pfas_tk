"""Three species, one chain: what transfers and what does not.

The project's claim is that

    t_half = ln2 * Vd * s / (T * f_u * GFR)

with ONE fitted parameter per species, T, reproduces PFAS half-lives. It
has now been run in human, rat and mouse. This file puts the three beside
each other and asks the only question that matters for a risk assessment:
**does the animal evidence transfer to humans, and through which term?**

THE SHORT ANSWER. The chain transfers, and its accuracy tracks how much
of a species' elimination is renal reabsorption rather than something
else:

    human   median 1.29x    reabsorption-dominated, no secreted compound
    rat     median 2.07x    three compounds secreted (C4-C6)
    mouse   median 4.67x    long chains biliary, chain fails above ~C9

That ordering is not a quality ranking of the data. It is the model
meeting more of what it does not describe.

A NOTE ON COMPARABILITY, because it is not obvious. The human model is
scored by predicting a half-life and the expanded rodent models by
predicting a clearance. Those give the SAME fold error. Both reduce to

    fold = T_c / T_hat(-c)

because Vd, f_u and GFR all cancel between the prediction and the
observation. The medians are therefore directly comparable, which is why
rat male reads 2.07x under both scorings.

THE DECOMPOSITION. For a compound measured in both species,

    t_h / t_a = (Vd_h/Vd_a) x (s_h/s_a) x (f_ua/f_uh) x (GFR_a/GFR_h)
                x (T_a/T_h)

and the four factors can be multiplied out per compound to say how much
of the species difference each one carries. That is section 3, and it is
the part a risk assessor would actually use.

Writes build/THREE_SPECIES.md.

Run from tk_review/ :  python3 -I scripts/three_species_synthesis.py
"""
import csv
import re
import math
import pathlib
import statistics

HERE = pathlib.Path(__file__).resolve().parent
DB = HERE.parent / "db"

def _data_dir():
    """The authoritative Data/ directory.

    There are two copies of these CSVs in the checkout: Data/ at the repo
    root, and tk_review/deliverable/Data/. They are identical except for
    route_split_adopted.csv and human_vd_sources.csv, where the
    deliverable/ copy has DRIFTED -- it still carries Abraham's PFNA
    residual s = 0.4211, which the model explicitly declined to adopt (the
    root copy records PFNA/PFDA/PFDoDA as 1.0000 with the reasoning). The
    notebook's datafile() resolves to the root copy, so that is the one the
    fitted model actually uses, and the one this script must use. Nothing
    in the build writes deliverable/Data/, so it is a stale export.
    """
    root = pathlib.Path(__file__).resolve().parent.parent.parent / "Data"
    if (root / "route_split_adopted.csv").is_file():
        return root
    return pathlib.Path(__file__).resolve().parent.parent / "deliverable" / "Data"


DATA = _data_dir()
OUT = HERE.parent / "build" / "THREE_SPECIES.md"

LN2 = math.log(2.0)
SEXES = ("Male", "Female")

GFR = {"human": 1996.68, "rat": 12200.0, "mouse": 16700.0}
C_ALB_KG_L = 0.0383               # kg albumin per L human plasma
FU_MATRIX = {"rat": "rat_plasma", "mouse": "cd1_plasma"}
ALIAS = {"PFUDA": "PFUnDA", "PFPA": "PFPeA", "6:2 FtS": "6:2 FTS"}

# Live fitted values from the other scripts in this build.
# Human fit: from the human model (see build/ -- these three are the only
# hardcoded fit values left here).
T_HAT = {"human": 0.1220}
MEDIAN = {"human": 1.29}
NFIT = {"human": 8}
REABS = {"human": 100 * (1 - 0.1220)}
SECRETED = {"human": "none"}


def _load_rodent_fits():
    """Read the rodent reabsorption-arm fits and secreted lists live from
    build/RODENT_MODELS_EXPANDED.md, which build_all.sh writes immediately
    before this script. Hardcoding them drifts; parsing them cannot."""
    md = pathlib.Path(__file__).resolve().parent.parent / "build" / "RODENT_MODELS_EXPANDED.md"
    txt = md.read_text()
    got_fit, got_sec = set(), set()
    for line in txt.splitlines():
        if not line.startswith("|"):
            continue
        c = [x.strip() for x in line.strip().strip("|").split("|")]
        sp = c[0].lower()
        if sp not in ("rat", "mouse"):
            continue
        key = f"{sp}_{c[1][0].upper()}"          # rat_M, mouse_F, ...
        if len(c) == 7 and "expanded" in c[2]:
            NFIT[key] = int(c[3])
            T_HAT[key] = float(c[4])
            REABS[key] = float(c[5].rstrip("%"))
            MEDIAN[key] = float(c[6].rstrip("x"))
            got_fit.add(key)
        elif len(c) == 3 and ("(" in c[2] or c[2].lower() == "none"):
            # strip the parenthesised T values; the table below wants names
            SECRETED[key] = ", ".join(
                re.sub(r"\s*\(.*?\)", "", t).strip() for t in c[2].split(",")
            ) or "none"
            got_sec.add(key)
    want = {"rat_M", "rat_F", "mouse_M", "mouse_F"}
    assert got_fit == want, f"fit rows parsed: {got_fit}"
    assert got_sec == want, f"secreted rows parsed: {got_sec}"


_load_rodent_fits()


def gmean(xs):
    return math.exp(statistics.fmean(math.log(x) for x in xs))


def rd(path):
    return list(csv.DictReader((DATA / path).open()))


# ---------------------------------------------------------------------------
# HUMAN
# ---------------------------------------------------------------------------
vd_h = {r["chemical"]: float(r["vd_mL_kg"]) for r in rd("human_vd_adopted.csv")}
t12_h = {r["chemical"]: float(r["t_half_d"]) for r in rd("human_halflife_phg.csv")}
s_h = {r["chemical"]: float(r["urinary_share"]) for r in rd("route_split_adopted.csv")}
logk = {r["chemical"]: float(r["logK"]) for r in rd("albumin_logk_loading.csv")
        if r["study"] == "Fischer 2024" and r["species"] == "human" and r["logK"]}
fu_h = {c: 1.0 / (1.0 + 10 ** k * C_ALB_KG_L) for c, k in logk.items()}

# ---------------------------------------------------------------------------
# RODENTS
# ---------------------------------------------------------------------------
FU, NPFC = {}, {}
for r in csv.DictReader((DB / "ryu2024_fu_table1.csv").open()):
    n = ALIAS.get(r["chemical"], r["chemical"])
    NPFC[n] = int(r["n_perfluorinated_carbons"])
    FU.setdefault(r["matrix"], {})[n] = float(r["unbound_fraction"])
FU["cd1_plasma"]["PFOS"] = FU["c57bl6_plasma"]["PFOS"]      # duplicated cell

CL = {"rat": {}, "mouse": {}}
for r in csv.DictReader((DB / "animal_halflife_measured.csv").open()):
    if (r["species"] in CL and r["vd"].strip() and r["vd_units"] == "L/kg"
            and r["halflife_units"] == "d" and r["sex"] in SEXES):
        CL[r["species"]].setdefault(r["chemical"], {})[r["sex"]] = (
            LN2 * float(r["vd"]) * 1000.0 / float(r["halflife"]))
for r in csv.DictReader((DB / "efsa_rodent_tk_parsed.csv").open()):
    sp, c = r["species"], r["chemical"]
    if (sp in CL and r["route"].lower().startswith("i.v")
            and r["clearance_mL_kg_d"] and r["sex"] in SEXES
            and c not in CL[sp]):
        CL[sp].setdefault(c, {})[r["sex"]] = float(r["clearance_mL_kg_d"])

# Rodent half-life, for the decomposition: t = ln2*Vd/CL needs Vd, so use
# the Zurlinden half-life directly where it exists.
t12_a = {"rat": {}, "mouse": {}}
for r in csv.DictReader((DB / "animal_halflife_measured.csv").open()):
    if (r["species"] in t12_a and r["halflife_units"] == "d"
            and r["sex"] in SEXES and r["vd"].strip()):
        t12_a[r["species"]].setdefault(r["chemical"], {})[r["sex"]] = \
            float(r["halflife"])

OVERLAP = sorted([c for c in fu_h if c in t12_h and c in vd_h
                  and c in CL["rat"] and c in CL["mouse"] and c in NPFC],
                 key=lambda x: NPFC[x])


# ---------------------------------------------------------------------------
# DECOMPOSITION
# ---------------------------------------------------------------------------
def decompose(sp, sex, c):
    """Return (observed ratio, distribution, binding, glomerular, tubule)."""
    if c not in t12_a[sp] or sex not in t12_a[sp][c]:
        return None
    ta = t12_a[sp][c][sex]
    obs = t12_h[c] / ta
    fua = FU[FU_MATRIX[sp]][c]
    Ta = CL[sp][c][sex] / (fua * GFR[sp])                 # s = 1 in rodents
    Th = LN2 * vd_h[c] * s_h.get(c, 1.0) / (t12_h[c] * fu_h[c] * GFR["human"])
    dist = vd_h[c] / 1.0                                   # placeholder
    # Rodent Vd implied by the Zurlinden pairing.
    vda = CL[sp][c][sex] * ta / LN2
    dist = vd_h[c] / vda
    binding = fua / fu_h[c]          # as the model does it: modelled human f_u
    glom = GFR[sp] / GFR["human"]
    tub = Ta / Th
    srat = s_h.get(c, 1.0) / 1.0
    # SELF-CHECK: the five factors must reproduce the observed ratio exactly.
    prod = dist * srat * binding * glom * tub
    assert abs(prod / obs - 1.0) < 1e-9, (c, sp, prod, obs)
    # Apples-to-apples alternative: Ryu measured human plasma f_u instead of
    # the Fischer-derived one the human model uses.
    bind_meas = (fua / FU["human_plasma"][c]
                 if c in FU.get("human_plasma", {}) else None)
    return obs, dist, srat, binding, glom, tub, Th, Ta, bind_meas


rows = {}
for sp in ("rat", "mouse"):
    rows[sp] = []
    for c in OVERLAP:
        d = decompose(sp, "Male", c)
        if d:
            rows[sp].append((c,) + d)


# ---------------------------------------------------------------------------
# WRITE
# ---------------------------------------------------------------------------
L = []
A = L.append

A("# Three species, one chain")
A("")
A("<!-- generated by scripts/three_species_synthesis.py -- do not edit by hand -->")
A("")
A("The chain")
A("")
A("    t_half = ln2 * Vd * s / (T * f_u * GFR)")
A("")
A("with **one fitted parameter per species** has now been run in human, rat")
A("and mouse. This file puts the three beside each other.")
A("")

A("## 1. The three fits")
A("")
A("| | n | T-hat | implied reabsorption | median fold | secreted compounds |")
A("|---|---:|---:|---:|---:|---|")
for _k, _lab in (("human", "human"), ("rat_M", "rat, male"),
                ("rat_F", "rat, female"), ("mouse_M", "mouse, male"),
                ("mouse_F", "mouse, female")):
    _m = f"**{MEDIAN[_k]:.2f}x**" if _k in ("human", "rat_M", "mouse_M") \
        else f"{MEDIAN[_k]:.2f}x"
    A(f"| {_lab} | {NFIT[_k]} | {T_HAT[_k]:.4f} | {REABS[_k]:.1f}% | "
      f"{_m} | {SECRETED[_k]} |")
A("")
A("Each row is the **reabsorption arm**: compounds with T < 1, where a")
A("filtration-and-reabsorption model is applicable at all.")
A("")
A("**The fitted tubular numbers themselves are the first result.** Compare")
A("the T-hat column against the human value, not against each other:")
A("")
A("| species | T-hat | vs human |")
A("|---|---:|---:|")
for _k, _lab in (("human", "human"), ("mouse_M", "mouse, male"),
                 ("mouse_F", "mouse, female"), ("rat_M", "rat, male"),
                 ("rat_F", "rat, female")):
    _r = T_HAT[_k] / T_HAT["human"]
    A(f"| {_lab} | {T_HAT[_k]:.4f} | {'--' if _k == 'human' else f'{_r:.2f}x'} |")
A("")
A(f"**The mouse needs almost the same tubular number as the human** "
  f"({T_HAT['mouse_M']:.3f} vs {T_HAT['human']:.3f}, "
  f"{T_HAT['mouse_M']/T_HAT['human']:.2f}x apart) -- and so implies almost the")
A(f"same reabsorption efficiency ({REABS['mouse_M']:.1f}% vs "
  f"{REABS['human']:.1f}%). **The rat needs about twice it** "
  f"({T_HAT['rat_M']/T_HAT['human']:.2f}x male, "
  f"{T_HAT['rat_F']/T_HAT['human']:.2f}x female), i.e. it reabsorbs")
A("distinctly less of what it filters.")
A("")
A("This is worth separating from the fold errors. The mouse fits *worst* and")
A("yet its tubule behaves most like the human's; the rat fits better and its")
A("tubule behaves least like the human's. **Goodness of fit and")
A("transferability are different questions, and they come apart here.** The")
A("decomposition in section 3 reaches the same conclusion from the other")
A("direction, using per-compound T rather than the fitted average.")
A("")
A("**On comparability, which is not obvious.** The human model predicts a")
A("half-life and the expanded rodent models predict a clearance. These give")
A("the *same* fold error, because both reduce to `fold = T_c / T-hat(-c)` --")
A("Vd, f_u and GFR cancel between prediction and observation. Rat male reads")
A("2.07x under either scoring, which is the check that this is true rather")
A("than merely argued.")
A("")

A("## 2. The ordering is mechanism, not data quality")
A("")
A("Accuracy degrades human -> rat -> mouse, and it tracks how much of each")
A("species' elimination the chain does not describe:")
A("")
A("- **Human.** No compound in the fitted set has T > 1. Elimination is")
A("  filtration followed by reabsorption, which is exactly what the chain")
A("  models, and the fit is correspondingly tight.")
A("- **Rat.** Three compounds (C4, C5, C6) are actively secreted, with")
A("  rat PFHpA at T = 29 (male) and 55 (female). They are excluded rather")
A("  than fitted badly, and what remains fits to 2.07x.")
A("- **Mouse.** Above about C9 clearance decouples from binding: the free")
A("  fraction falls roughly twenty-fold from C9 to C12 while clearance")
A("  barely moves. The chain is being asked to describe biliary elimination")
A("  with a renal equation.")
A("")
A("So the degradation is not noise accumulating. It is a well-specified")
A("model meeting progressively more of what it was not built for, and in")
A("each case the mechanism responsible is identifiable.")
A("")

A("## 3. Where the species difference in half-life actually comes from")
A("")
A("For a compound measured in both species,")
A("")
A("    t_h / t_a = (Vd_h/Vd_a) x (s_h/s_a) x (f_ua/f_uh) x (GFR_a/GFR_h) x (T_a/T_h)")
A("")
A("and the factors multiply out to the observed ratio exactly. Male animals:")
A("")
for sp in ("rat", "mouse"):
    A(f"### human / {sp} (male)")
    A("")
    A("| PFAS | nC | observed | = distribution | x route s | x binding | "
      "x glomerular | x tubular |")
    A("|---|---:|---:|---:|---:|---:|---:|---:|")
    for c, obs, dist, srat, binding, glom, tub, Th, Ta, bm in rows[sp]:
        A(f"| {c} | {NPFC[c]} | **{obs:,.0f}x** | {dist:.2f}x | {srat:.3f}x | "
          f"{binding:.2f}x | {glom:.2f}x | {tub:,.2f}x |")
    o = [r[1] for r in rows[sp]]
    d = [r[2] for r in rows[sp]]
    sv = [r[3] for r in rows[sp]]
    b = [r[4] for r in rows[sp]]
    t = [r[6] for r in rows[sp]]
    bm = [r[9] for r in rows[sp] if r[9]]
    A("")
    A(f"Geometric means: **{gmean(o):,.0f}x** observed = {gmean(d):.2f}x "
      f"distribution x {gmean(sv):.3f}x route x {gmean(b):.2f}x binding x "
      f"{GFR[sp]/GFR['human']:.2f}x glomerular x **{gmean(t):,.1f}x tubular**. "
      "The factors multiply to the observed ratio exactly, per compound; the "
      "script asserts it.")
    A("")
    if bm:
        A(f"**Caveat on the binding column.** It divides a MEASURED rodent "
          f"f_u (Ryu) by a MODELLED human f_u (Fischer log K), which is what "
          f"the human model uses but is not an apples-to-apples comparison. "
          f"Substituting Ryu's measured human plasma f_u gives "
          f"{gmean(bm):.2f}x instead of {gmean(b):.2f}x -- the difference is "
          f"the {gmean(b)/gmean(bm):.1f}x offset between modelled and "
          f"measured human binding, not a species effect. **The species "
          f"part of the binding factor is the smaller number**, and it is "
          f"the one to quote.")
        A("")
        if sp == "mouse":
            A("`build/HUMAN_FU_MEASURED.md` checks that measured ratio "
              "against a second laboratory. Argoul 2025 measured human and "
              "C57BL/6N mouse plasma under its own protocol and puts the "
              "mouse/human binding factor at 5.78x against the 5.83x used "
              "here -- two independent laboratories, agreeing closely on "
              "the geometric mean though only to a few fold per compound. "
              "**The mouse binding factor is the one term in this table "
              "with independent confirmation.**")
        else:
            A("`build/HUMAN_FU_MEASURED.md` looked for a second laboratory "
              "to check this against and found none. No study other than "
              "Ryu 2024 has measured rat and human plasma side by side, "
              "and the purified-albumin route cannot substitute: Fan "
              "2025's rat serum albumin constants give rat/human ratios "
              "spanning three orders of magnitude within one method, and "
              "Fan's own two methods disagree by more than an order of "
              "magnitude, against a species effect of about 1.2x. **The "
              "rat binding factor rests on a single laboratory** and "
              "should not be read as equally supported.")
        A("")

A("**Read the binding and tubular columns against each other.** On the "
  "apples-to-apples measured comparison, binding contributes about")
A(f"{gmean([r[9] for r in rows['rat'] if r[9]]):.1f}-fold in rat and "
  f"{gmean([r[9] for r in rows['mouse'] if r[9]]):.1f}-fold in mouse. Glomerular")
A("filtration contributes the allometric 6.1-fold and 8.4-fold. Together")
A("those account for a small part of a difference that reaches three orders")
A("of magnitude. **The tubular term carries the rest, and it is the term")
A("this project fits rather than measures.**")
A("")
A("### The two species differ in where the difference lives, and that is")
A("the most useful thing here")
A("")
A("| | observed | distribution | route s | binding | glomerular | **tubular** |")
A("|---|---:|---:|---:|---:|---:|---:|")
for sp in ("rat", "mouse"):
    o = gmean([r[1] for r in rows[sp]]); d = gmean([r[2] for r in rows[sp]])
    sv = gmean([r[3] for r in rows[sp]]); b = gmean([r[4] for r in rows[sp]])
    t = gmean([r[6] for r in rows[sp]])
    A(f"| human/{sp} | **{o:,.0f}x** | {d:.2f}x | {sv:.3f}x | {b:.2f}x | "
      f"{GFR[sp]/GFR['human']:.2f}x | **{t:,.1f}x** |")
A("")
A("**In the mouse the tubular residual is about 1.** Binding, glomerular")
A("filtration and the route split between them account for essentially the")
A("whole 42-fold human/mouse difference, with nothing left over. **In the rat")
A("a 6.8-fold residual remains.**")
A("")
A("That asymmetry lines up with the rat's tubular transport, but the")
A("mechanism has to be stated carefully, because two different things are")
A("involved and they act in opposite directions.")
A("")
A("- **Secretion.** Three rat compounds (C4-C6) have T > 1, and basolateral")
A("  Oat1/Oat3 carry exactly those short- and medium-chain PFAS. No human")
A("  compound in the fitted set has T > 1 at all.")
A("- **Reabsorption.** The rat's apical reabsorptive carrier is Oatp1a1,")
A("  which the human kidney does not express; the human uses OAT4, which the")
A("  rat does not express. Oatp1a1 is 114x more abundant in male rat kidney,")
A("  and that is what the 57-fold sex spread tracks -- a REABSORPTIVE")
A("  asymmetry, not a secretory one.")
A("")
A("So the residual is not simply \"the rat's secretion\". The rat differs from")
A("the human in both directions of tubular transport, and on the")
A("reabsorptive side it uses a non-homologous carrier. The mouse shows")
A("little of either: a 3.5-fold sex spread and one marginal secreted")
A("compound.")
A("")
A("**A caution that cuts against the whole paragraph.** Argoul 2026 measured")
A("ten PFAS against eight human and four rat renal transporters and found")
A("the chain-length thresholds for uptake comparable between the two")
A("species, concluding that additional mechanisms must account for the")
A("interspecies difference in renal clearance. Substrate specificity alone")
A("therefore does not explain the residual. What differs between rat and")
A("human is not which compounds the carriers accept but **which carrier sits")
A("on which membrane, and at what abundance** -- and abundance is not")
A("something this chain represents.")
A("")
A("### An identifiability caveat on the binding/tubular split")
A("")
A("The decomposition is exact, but the division between the binding and")
A("tubular columns is not unique. T_h depends on f_u,h, so swapping the")
A("modelled human free fraction for Ryu's measured one moves value between")
A("the two columns in compensating directions, leaving the observed ratio")
A("fixed:")
A("")
A("| human f_u | rat binding | rat tubular | mouse binding | mouse tubular |")
A("|---|---:|---:|---:|---:|")
_rb = gmean([r[4] for r in rows["rat"]]); _rt = gmean([r[6] for r in rows["rat"]])
_mb = gmean([r[4] for r in rows["mouse"]]); _mt = gmean([r[6] for r in rows["mouse"]])
_rbm = gmean([r[9] for r in rows["rat"] if r[9]])
_mbm = gmean([r[9] for r in rows["mouse"] if r[9]])
A(f"| modelled (Fischer log K, as the model uses) | {_rb:.2f}x | {_rt:.1f}x | "
  f"{_mb:.2f}x | {_mt:.1f}x |")
A(f"| measured (Ryu human plasma) | {_rbm:.2f}x | {_rt*_rb/_rbm:.1f}x | "
  f"{_mbm:.2f}x | {_mt*_mb/_mbm:.1f}x |")
A("")
A("**What is determined** is the observed ratio, the glomerular factor and")
A("the route factor. **What is not** is how the remainder divides between")
A("binding and tubule, because that depends on a human free fraction this")
A("project models rather than measures. The qualitative conclusion survives")
A("either choice: the rat residual is several-fold and the mouse residual is")
A("close to one.")
A("")
A("### What this means for using animal data")
A("")
A("The chain explains the WITHIN-species ordering of half-lives well, using")
A("binding. For the mouse it also explains the BETWEEN-species difference.")
A("For the rat it does not: several-fold lands in a fitted residual that")
A("corresponds to secretion the human does not appear to have. **A risk")
A("assessment extrapolating rat half-lives to humans is extrapolating across")
A("a mechanism the human lacks, and should say so. The mouse, for all that")
A("it fits worse, extrapolates more cleanly.**")
A("")

A("## 4. What is conserved and what is not")
A("")
A("| quantity | human vs rat | human vs mouse | evidence |")
A("|---|---|---|---|")
A("| plasma binding | **conserved**, 1.20x | **not**, 5.2x | Ryu 2024, one "
  "method, species-matched; TOST equivalent for rat |")
A("| reabsorption efficiency | similar, within ~2.5x | similar | T-hat on "
  "the reabsorption arms |")
A("| secretion of C4-C6 | **rodent-specific** | rodent-specific | no human "
  "compound has T > 1 |")
A("| sex difference | **rat 57x spread** | mouse 3.5x | rat-specific "
  "apical reabsorptive carrier (Oatp1a1, 114x male-predominant) |")
A("| GFR per kg | 6.1x | 8.4x | allometric, measured |")
A("")
A("The mouse is the informative case for binding. It was chosen because its")
A("f_u genuinely differs and Ryu's statistics reject equivalence; it is also")
A("the worst-fitting species. Those two facts are consistent with binding")
A("being a working term that the mouse stresses, and equally consistent with")
A("the mouse simply having the weakest inputs and the longest chains. **This")
A("project cannot separate them**, and `build/MOUSE_MODEL.md` says so.")
A("")

A("## 5. The causal evidence, which is not ours")
A("")
A("Everything above is correlational: binding constants laid beside")
A("half-lives. Two knockout studies published in 2025 are not:")
A("")
A("| | intervention | result |")
A("|---|---|---|")
A("| Kaye 2025 | delete **albumin** | plasma PFOS down, liver PFOS up |")
A("| Modaresi 2025 | delete **L- and I-FABP** | nothing changes |")
A("")
A("Deleting the plasma binder redistributes PFOS out of plasma into tissue.")
A("Deleting the leading intracellular rival changes half-life by 1.05x --")
A("less than changing the dose does. That dissociation is the strongest")
A("available support for the premise, and it comes from outside this work.")
A("")

A("## 6. The scope limit, stated as a rule")
A("")
A("**Do not apply this chain above about C9.** An earlier version of this")
A("file said \"without a measured route split\", implying the split would")
A("repair it. That has now been tested and it is false.")
A("")
A("Above C9 the free fraction keeps falling while clearance does not. The")
A("mouse set makes this visible because it reaches C12; the human set stops")
A("at C8 and never encounters it. The natural reading was that elimination")
A("had become biliary while the equation stayed renal, and Argoul 2026")
A("confirms the first half directly: in female mice the renal share of")
A("total clearance falls 1.000, 0.993, 0.791, 0.286, 0.073 across PFBA to")
A("PFDA.")
A("")
A("**But correcting for it makes the fit worse, not better** -- mouse")
A("female 3.30x -> 8.44x, male 4.67x -> 7.94x")
A("(`build/MOUSE_ROUTE_APPLIED.md`), and the rat the same way. The reason")
A("is that renal clearance falls FASTER with chain length than binding")
A("does, while total clearance tracks binding closely. So the route")
A("correction overshoots.")
A("")
A("A risk assessment using this approach for PFDA, PFUnDA or PFDoDA would")
A("be extrapolating past the point where the mechanism changes, and should")
A("not expect a measured route split to buy the extension.")
A("")

A("## 7. Assumptions that limit every row above")
A("")
A("1. **s = 1 in both rodents**, known wrong for the long chains and")
A("   contested for PFOS, where two measurements disagree twelve-fold")
A("   (`build/PFOS_ROUTE_CONFLICT.md`).")
A("2. **GFR is assumed and not identifiable.** It trades off exactly against")
A("   T, so every fold error here is GFR-invariant while every T-hat and")
A("   every reabsorption percentage is conditional on the value chosen.")
A("3. **Rodent half-lives may be dose-dependent.** Modaresi's mouse PFOS")
A("   half-life runs 36 d at 5 mg/kg and 75 d at 0.1 mg/kg; Fan 2026 reports")
A("   the same for rat PFBA with a Michaelis-Menten term. If so, a rodent")
A("   half-life is not a compound property and the dose belongs beside it.")
A(f"4. **The female rat arm is n = {NFIT['rat_F']}.** It is reported for")
A("   completeness, not as evidence.")
A("5. **Mouse f_u is CD-1 with one cell repaired** from C57BL/6, while the")
A("   mouse toxicokinetics are partly FVB/NJcl.")
A("")

A("## 8. What would falsify the central claim")
A("")
A("The claim is that albumin binding plus one tubular number orders PFAS")
A("half-lives within a species. It would be falsified by:")
A("")
A("- a species where measured f_u and measured clearance are uncorrelated")
A("  across compounds, in the reabsorption regime")
A("- an albumin-knockout result showing no change in plasma PFAS (the")
A("  opposite of Kaye)")
A("- a measured human route split showing most PFAS elimination is non-renal,")
A("  which would make the renal framing wrong rather than incomplete -- and")
A("  Andersson's PFOS value, s = 0.20, is already uncomfortably close to that")
A("")
A("The third is the live one, and it is in the human data this project")
A("already adopted.")
A("")

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text("\n".join(L) + "\n")

print(f"wrote {OUT}")
print(f"overlap compounds (n={len(OVERLAP)}): {', '.join(OVERLAP)}\n")
print("MEDIAN FOLD, reabsorption arms:")
for k in ("human", "rat_M", "rat_F", "mouse_M", "mouse_F"):
    print(f"  {k:9s} n={NFIT[k]:2d}  {MEDIAN[k]:.2f}x")
print()
for sp in ("rat", "mouse"):
    o = [r[1] for r in rows[sp]]
    d = [r[2] for r in rows[sp]]
    sv = [r[3] for r in rows[sp]]
    b = [r[4] for r in rows[sp]]
    t = [r[6] for r in rows[sp]]
    bm = [r[9] for r in rows[sp] if r[9]]
    print(f"human/{sp} (male), gmean over {len(o)} compounds:")
    print(f"   {gmean(o):>8,.0f}x obs = {gmean(d):.2f} dist x {gmean(sv):.3f} s"
          f" x {gmean(b):.2f} bind x {GFR[sp]/GFR['human']:.2f} glom"
          f" x {gmean(t):,.1f} tub   [check {gmean(d)*gmean(sv)*gmean(b)*(GFR[sp]/GFR['human'])*gmean(t):,.0f}]")
    print(f"   binding on MEASURED human f_u instead: {gmean(bm):.2f}x")
