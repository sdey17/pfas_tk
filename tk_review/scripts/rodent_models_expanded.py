"""The rodent models at full coverage: rat n=9, mouse n=11.

The earlier models fitted 8 rat and 7 mouse compounds because they drew
toxicokinetics from Zurlinden 2025 alone. db/efsa_rodent_tk_parsed.csv
adds intravenous clearances from the primary studies EFSA compiled, and
raises coverage to the ceiling the literature allows:

    rat    8 -> 9    adds PFHpA                      (Ohmori 2003)
    mouse  7 -> 11   adds PFHpA, PFDA, PFUnDA, PFDoDA (Fujii 2015)

SCORED ON CLEARANCE, NOT HALF-LIFE, and the choice matters enough to
justify. The tubular term needs only clearance:

    T = CL * s / (f_u * GFR)

Volume of distribution enters a half-life prediction and nowhere else.
Dropping to clearance buys three things. It removes Vd, the noisiest
rodent input. It removes the absorption term, since the added rows are
intravenous. And it admits PFUnDA male, whose Fujii Vd (33 +/- 60 mL/kg)
was excluded on inspection but whose clearance is sound. What it costs is
the ability to predict a half-life, which is not what this project is
testing.

For continuity, the Zurlinden compounds' clearances are derived as
ln2*Vd/t_half from the same posterior the earlier models used, so the base
set is unchanged in substance -- only the scoring endpoint differs.

THE SEAM, STATED. The added compounds come from different laboratories
than the base set. scripts/mouse_fujii_clean.py already showed that source
heterogeneity is NOT what limits these fits -- the single-laboratory
subset fitted worst of all -- so mixing sources is not the risk it looks
like. Each compound's source is carried in the output table regardless.

Writes build/RODENT_MODELS_EXPANDED.md.

Run from tk_review/ :  python3 -I scripts/rodent_models_expanded.py
"""
import csv
import math
import pathlib
import statistics

HERE = pathlib.Path(__file__).resolve().parent
DB = HERE.parent / "db"
OUT = HERE.parent / "build" / "RODENT_MODELS_EXPANDED.md"

LN2 = math.log(2.0)
SEXES = ("Male", "Female")
GFR = {"rat": 12200.0, "mouse": 16700.0}
GFR_ALT = {"rat": 7920.0, "mouse": 10000.0}
FU_MATRIX = {"rat": "rat_plasma", "mouse": "cd1_plasma"}
S_ASSUMED = 1.0

# Ryu writes PFUDA/PFPA where EFSA writes PFUnDA/PFPeA.
ALIAS = {"PFUDA": "PFUnDA", "PFPA": "PFPeA", "6:2 FtS": "6:2 FTS"}

# Ryu's CD-1 PFOS is bit-identical to CD-1 PFHxS and is near-certainly a
# duplicated cell; see scripts/mouse_model.py section 2. Repaired here the
# same way, from the C57BL/6 column.
REPAIR_MOUSE_PFOS = True

# Human comparator.
T_HAT_HUMAN, HUMAN_MED = 0.1220, 1.29


def gmean(xs):
    return math.exp(statistics.fmean(math.log(x) for x in xs))


# ---------------------------------------------------------------------------
# LOAD
# ---------------------------------------------------------------------------
FU, NPFC = {}, {}
for r in csv.DictReader((DB / "ryu2024_fu_table1.csv").open()):
    name = ALIAS.get(r["chemical"], r["chemical"])
    NPFC[name] = int(r["n_perfluorinated_carbons"])
    FU.setdefault(r["matrix"], {})[name] = float(r["unbound_fraction"])
if REPAIR_MOUSE_PFOS:
    FU["cd1_plasma"]["PFOS"] = FU["c57bl6_plasma"]["PFOS"]

# Base: Zurlinden Vd and half-life -> clearance.
CL = {"rat": {}, "mouse": {}}
SRC = {"rat": {}, "mouse": {}}
for r in csv.DictReader((DB / "animal_halflife_measured.csv").open()):
    if (r["species"] in CL and r["vd"].strip() and r["vd_units"] == "L/kg"
            and r["halflife_units"] == "d" and r["sex"] in SEXES):
        c = r["chemical"]
        CL[r["species"]].setdefault(c, {})[r["sex"]] = (
            LN2 * float(r["vd"]) * 1000.0 / float(r["halflife"]))
        SRC[r["species"]][c] = "Zurlinden 2025 (ln2*Vd/t-half)"
BASE = {sp: sorted(set(CL[sp]) & set(FU[FU_MATRIX[sp]])) for sp in CL}

# Added: EFSA intravenous clearances.
for r in csv.DictReader((DB / "efsa_rodent_tk_parsed.csv").open()):
    sp, c = r["species"], r["chemical"]
    if (sp not in CL or not r["route"].lower().startswith("i.v")
            or not r["clearance_mL_kg_d"] or r["sex"] not in SEXES
            or c not in FU[FU_MATRIX[sp]] or c in BASE[sp]):
        continue
    CL[sp].setdefault(c, {})[r["sex"]] = float(r["clearance_mL_kg_d"])
    SRC[sp][c] = r["reference"].replace(" et al.", "") + " (i.v., direct)"

FULL = {sp: sorted([c for c in CL[sp] if set(CL[sp][c]) == set(SEXES)
                    and c in FU[FU_MATRIX[sp]]], key=lambda x: NPFC[x])
        for sp in CL}
ADDED = {sp: [c for c in FULL[sp] if c not in BASE[sp]] for sp in CL}
for sp in CL:
    BASE[sp] = sorted([c for c in BASE[sp] if set(CL[sp][c]) == set(SEXES)],
                      key=lambda x: NPFC[x])


# ---------------------------------------------------------------------------
# CHAIN
# ---------------------------------------------------------------------------
def tvals(sp, sex, gfr):
    return {c: CL[sp][c][sex] * S_ASSUMED / (FU[FU_MATRIX[sp]][c] * gfr)
            for c in FULL[sp]}


def loo(T, subset):
    out = []
    for c in subset:
        tl = gmean([T[o] for o in subset if o != c])
        out.append({"cmpd": c, "T": T[c], "t_loo": tl,
                    "fold": max(T[c] / tl, tl / T[c])})
    return out


def summarise(T, subset):
    r = loo(T, subset)
    f = [x["fold"] for x in r]
    w = max(r, key=lambda x: x["fold"])
    ts = [T[c] for c in subset]
    return {"n": len(subset), "That": gmean(ts), "median": statistics.median(f),
            "worst": w["fold"], "worst_c": w["cmpd"],
            "spread": max(ts) / min(ts), "rows": r}


RES = {}
for sp in ("rat", "mouse"):
    RES[sp] = {}
    for sex in SEXES:
        T = tvals(sp, sex, GFR[sp])
        reabs_full = [c for c in FULL[sp] if T[c] < 1.0]
        reabs_base = [c for c in BASE[sp] if T[c] < 1.0]
        RES[sp][sex] = {
            "T": T,
            "base": summarise(T, BASE[sp]),
            "full": summarise(T, FULL[sp]),
            "base_reabs": summarise(T, reabs_base) if len(reabs_base) > 2 else None,
            "full_reabs": summarise(T, reabs_full) if len(reabs_full) > 2 else None,
            "secreted": [c for c in FULL[sp] if T[c] >= 1.0],
        }


# ---------------------------------------------------------------------------
# WRITE
# ---------------------------------------------------------------------------
L = []
A = L.append

A("# The rodent models at full coverage")
A("")
A("<!-- generated by scripts/rodent_models_expanded.py -- do not edit by hand -->")
A("")
for sp in ("rat", "mouse"):
    A(f"**{sp}: {len(BASE[sp])} -> {len(FULL[sp])}** "
      f"(adds {', '.join(ADDED[sp]) or 'nothing'})")
A("")
A("Scored on **clearance**, not half-life. `T = CL*s/(f_u*GFR)` needs only")
A("clearance; volume of distribution enters a half-life prediction and")
A("nowhere else. Dropping it removes the noisiest rodent input, removes the")
A("absorption term (the added rows are intravenous), and admits PFUnDA male,")
A("whose Fujii Vd of 33 +/- 60 mL/kg was excluded on inspection while its")
A("clearance is sound.")
A("")

A("## 1. Inputs, by compound")
A("")
for sp in ("rat", "mouse"):
    A(f"### {sp}")
    A("")
    A("| PFAS | nC | f_u | CL male | CL female | source | in base set? |")
    A("|---|---:|---:|---:|---:|---|---|")
    for c in FULL[sp]:
        A(f"| {c} | {NPFC[c]} | {FU[FU_MATRIX[sp]][c]:.5g} | "
          f"{CL[sp][c]['Male']:,.1f} | {CL[sp][c]['Female']:,.1f} | "
          f"{SRC[sp][c]} | {'yes' if c in BASE[sp] else '**ADDED**'} |")
    A("")

A("## 2. What the added compounds do to the fit")
A("")
A("| species | sex | set | n | T-hat | T spread | median fold | worst |")
A("|---|---|---|---:|---:|---:|---:|---|")
for sp in ("rat", "mouse"):
    for sex in SEXES:
        for lab in ("base", "full"):
            d = RES[sp][sex][lab]
            tag = "base" if lab == "base" else "**expanded**"
            A(f"| {sp} | {sex} | {tag} | {d['n']} | {d['That']:.4f} | "
              f"{d['spread']:,.0f}x | {d['median']:.2f}x | "
              f"{d['worst']:.2f}x ({d['worst_c']}) |")
A("")

A("## 3. Secretion membership at full coverage")
A("")
A("T > 1 means clearance exceeds filtration of the free fraction, which no")
A("amount of reabsorption can produce. The boundary is physical, not tuned,")
A("but which side a compound falls on depends on the assumed GFR.")
A("")
A("| species | sex | secreted (T > 1) |")
A("|---|---|---|")
for sp in ("rat", "mouse"):
    for sex in SEXES:
        s = RES[sp][sex]["secreted"]
        A(f"| {sp} | {sex} | {', '.join(f'{c} ({RES[sp][sex]['T'][c]:.1f})' for c in s) or 'none'} |")
A("")
A("**Rat PFHpA is the most strongly secreted compound in either species**, "
  f"at T = {RES['rat']['Male']['T']['PFHpA']:.0f} (male) and "
  f"{RES['rat']['Female']['T']['PFHpA']:.0f} (female). Ohmori measured its "
  "clearance at 1,604 and 3,070 mL/kg/day against a filtered load of only "
  f"{FU['rat_plasma']['PFHpA'] * GFR['rat']:.0f} mL/kg/day. That is not a "
  "marginal call.")
A("")
A("It also extends the rank result: PFHxA, PFBS and now PFHpA -- C5, C4 and")
A("C6 -- are the secretion-weighted compounds, and they are secreted in both")
A("species. The reabsorption regime is a long-chain phenomenon in rodents.")
A("")

A("## 4. The reabsorption arm, which is the comparable quantity")
A("")
A("| species | sex | set | n | T-hat | reabsorption | median fold |")
A("|---|---|---|---:|---:|---:|---:|")
for sp in ("rat", "mouse"):
    for sex in SEXES:
        for lab in ("base_reabs", "full_reabs"):
            d = RES[sp][sex][lab]
            if d is None:
                continue
            tag = "base" if lab.startswith("base") else "**expanded**"
            A(f"| {sp} | {sex} | {tag} | {d['n']} | {d['That']:.4f} | "
              f"{100*(1-d['That']):.1f}% | {d['median']:.2f}x |")
A(f"| human | both | -- | 8 | {T_HAT_HUMAN:.4f} | {100*(1-T_HAT_HUMAN):.1f}% | "
  f"{HUMAN_MED:.2f}x |")
A("")

A("## 5. Chain length is the structure, and it did not go away")
A("")
A("`scripts/mouse_fujii_clean.py` found T rising monotonically above C9 in")
A("the single-laboratory mouse subset, and attributed it to clearance")
A("decoupling from binding where elimination becomes biliary. The expanded")
A("set, which mixes sources, shows the same shape:")
A("")
A("| PFAS | nC | rat T (male) | mouse T (male) |")
A("|---|---:|---:|---:|")
allc = sorted(set(FULL["rat"]) | set(FULL["mouse"]), key=lambda x: NPFC[x])
for c in allc:
    rt = (f"{RES['rat']['Male']['T'][c]:.3f}" if c in FULL["rat"] else "--")
    mt = (f"{RES['mouse']['Male']['T'][c]:.3f}" if c in FULL["mouse"] else "--")
    A(f"| {c} | {NPFC[c]} | {rt} | {mt} |")
A("")
A("Read the mouse column from PFNA down: it rises through PFDA, PFUnDA and")
A("PFDoDA while the free fraction falls about twenty-fold. Adding four")
A("long-chain compounds therefore does not test the chain over a wider")
A("range so much as **extend it into the range where it is already known to")
A("fail**, which is why the expanded mouse fit is worse rather than better.")
A("")
A("That is not an argument against reporting it. It is the argument for the")
A("scope limit the Fujii analysis proposed: **the albumin chain should not be")
A("applied above about C9 without a measured route split**, and the expanded")
A("set makes the boundary visible rather than hiding it behind a smaller")
A("compound list.")
A("")

A("## 6. Assumptions carried unchanged")
A("")
A(f"1. **s = {S_ASSUMED:.1f}** for every compound. Known wrong for the long")
A("   chains, which is section 5's subject, and the PFOS value is itself")
A("   contested (`build/PFOS_ROUTE_CONFLICT.md`).")
A(f"2. **GFR assumed**: rat {GFR['rat']:,.0f}, mouse {GFR['mouse']:,.0f} "
  f"mL/kg/day. Not identifiable from these data -- it trades off exactly")
A("   against T, so every fold error here is GFR-invariant while every")
A("   T-hat and every reabsorption percentage is conditional on it.")
A("3. **Mouse f_u is CD-1 with the PFOS cell repaired** from C57BL/6; the")
A("   Fujii toxicokinetics are FVB/NJcl, a strain with no binding data.")
A("4. **Mixed sources.** Flagged per compound in section 1. The")
A("   single-laboratory test in `build/MOUSE_FUJII_CLEAN.md` found source")
A("   heterogeneity is not what limits these fits, so this is a disclosure")
A("   rather than a caveat.")
A("")

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text("\n".join(L) + "\n")

print(f"wrote {OUT}\n")
for sp in ("rat", "mouse"):
    print(f"{sp.upper()}: {len(BASE[sp])} -> {len(FULL[sp])}  (added {ADDED[sp]})")
    for sex in SEXES:
        b, f = RES[sp][sex]["base"], RES[sp][sex]["full"]
        print(f"  {sex:7s} base n={b['n']:2d} median={b['median']:5.2f}x  ->  "
              f"full n={f['n']:2d} median={f['median']:5.2f}x "
              f"(worst {f['worst']:.1f}x {f['worst_c']})")
        br, fr = RES[sp][sex]["base_reabs"], RES[sp][sex]["full_reabs"]
        if br and fr:
            print(f"          reabs arm: base n={br['n']} {br['median']:.2f}x "
                  f"-> full n={fr['n']} {fr['median']:.2f}x")
        print(f"          secreted: {RES[sp][sex]['secreted']}")
    print()
print(f"human comparator: n=8 median {HUMAN_MED:.2f}x, T-hat {T_HAT_HUMAN:.4f}")
