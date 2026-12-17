"""The rat model: the albumin chain closes in rats, but only half of it.

Same chain as the human model, nothing added:

    t_half = ln2 * Vd / (f_u * GFR * T)      with  T = CL / (f_u * GFR)

T is the tubular term -- observed renal clearance divided by what pure
glomerular filtration of the free fraction would deliver.  T < 1 is net
reabsorption, T > 1 is net SECRETION, and T = 1 is the no-tubule line.
T is the only free parameter, and it is fitted, not assumed.

WHY THE RAT IS THE RIGHT SECOND SPECIES:
  1. f_u is sex-independent (Ryu used equal-sex pooled plasma; Han 2003
     found PFOA-albumin binding does not differ by sex).
  2. GFR per kg is sex-independent within the noise.
  3. So the ENTIRE male/female difference is forced into T. The sex split
     reads the tubule with binding and filtration held fixed -- an
     experiment the human data cannot offer.

THE HEADLINE, which is not the one this file was written expecting:

  Fitted naively on all eight compounds, the rat model FAILS. Median fold
  3.5x in males and 9.2x in females, against 1.29x in humans, and the
  female T-hat comes out at 2.58 -- "minus 158% reabsorption", which is
  not a physiology, it is a model being asked the wrong question.

  The failure has one cause and it is legible. Five of the sixteen
  rat/sex combinations have T > 1: their clearance EXCEEDS filtration of
  the free fraction, so no amount of reabsorption can produce them. They
  are being actively secreted. A one-parameter filtration-and-reabsorption
  chain has no term for that, and averaging secretors together with
  reabsorbers destroys both.

  Split at T = 1 -- the physical boundary, not a tuned threshold -- and
  the reabsorption arm closes: median 2.07x in males (n=6) and 1.21x in
  females (n=3), with T-hat 0.25 and 0.31 against the human 0.12. The
  albumin chain works in the rat kidney wherever the rat kidney is doing
  what the human kidney does.

  The sex difference then looks like a secretion phenomenon: for the
  compounds reabsorbed in both sexes, T_male/T_female is 1.05 (PFDA) and
  1.23 (PFOS), suggesting rat reabsorption is sex-independent and what
  differs is how much the sexes SECRETE.

  HALF-RETRACTED, see section 6. A later search for measured route splits
  (scripts/rodent_route_sensitivity.py) found PFDA is faecally eliminated
  in the rat, with a strongly sex-dependent faecal leg -- 51% of dose in
  males against 24% in females. Correcting s moves PFDA's ratio from 1.05
  to ~0.54, so its apparent sex-identity here was an artefact of the s = 1
  assumption this file flags in section 7. The claim now rests on PFOS
  alone, which has no measured split, and is downgraded to a possibility.

  Alpha-2u-globulin is still excluded, but by argument 1 of section 9
  (A2U is reabsorbed at 60% against PFOA's 98%, so it can only speed male
  clearance up) rather than by the sex-difference argument, which the
  retraction weakens.

SOURCES, one per quantity, no stitching:
  f_u      Ryu 2024, rat plasma, presaturation equilibrium dialysis
  Vd, t12  Zurlinden 2025 (EPA Bayesian), both sexes, one model
  GFR      db/gfr_sensitivity.csv, three values, carried as a sensitivity

Writes build/RAT_MODEL.md.

Run from tk_review/ :  python3 -I scripts/rat_model.py
"""
import csv
import math
import pathlib
import statistics

HERE = pathlib.Path(__file__).resolve().parent
DB = HERE.parent / "db"
OUT = HERE.parent / "build" / "RAT_MODEL.md"

LN2 = math.log(2.0)

GFR_RAT = {"Ohmori/Shim": 7920.0, "Harada 2005": 12200.0, "OEHHA/Han": 14400.0}
GFR_DEFAULT = "Harada 2005"

T_HAT_HUMAN = 0.1220
GFR_HUMAN = 1996.68
HUMAN_MEDIAN_FOLD = 1.29

S_RAT = 1.0   # urinary share; see section 7

# Yang CH, Glover KP, Han X 2009, Toxicol Lett 190:163, doi:10.1016/j.toxlet.2009.07.011.
# Apparent inhibition constant for rat Oatp1a1, the APICAL (reabsorptive),
# MALE-PREDOMINANT carrier.  Lower Ki = stronger interaction.
# Values as quoted in db/transporter_direction.csv.
OATP1A1_KI_UM = {
    "PFBA": None,      # "no apparent inhibition at 1 mM"
    "PFHxA": 1857.8,
    "PFHpA": 398.9,
    "PFOA": 83.8,
    "PFNA": 44.6,
    "PFDA": 26.8,
}


def gmean(xs):
    return math.exp(statistics.fmean(math.log(x) for x in xs))


# ---------------------------------------------------------------------------
# LOAD
# ---------------------------------------------------------------------------
fu_rat, NPFC = {}, {}
for r in csv.DictReader((DB / "ryu2024_fu_table1.csv").open()):
    NPFC[r["chemical"]] = int(r["n_perfluorinated_carbons"])
    if r["matrix"] == "rat_plasma":
        fu_rat[r["chemical"]] = float(r["unbound_fraction"])

tk = {"Male": {}, "Female": {}}
for r in csv.DictReader((DB / "animal_halflife_measured.csv").open()):
    if (r["species"] != "rat" or not r["vd"].strip() or r["sex"] not in tk
            or r["vd_units"] != "L/kg" or r["halflife_units"] != "d"):
        continue
    tk[r["sex"]][r["chemical"]] = {
        "vd_ml_kg": float(r["vd"]) * 1000.0,
        "t12_d": float(r["halflife"]),
    }

FIT = sorted(set(tk["Male"]) & set(tk["Female"]) & set(fu_rat),
             key=lambda c: NPFC[c])
assert FIT, "no overlap between Ryu f_u and Zurlinden TK"
SEXES = ("Male", "Female")


# ---------------------------------------------------------------------------
# THE CHAIN
# ---------------------------------------------------------------------------
def build(sex, gfr):
    out = {}
    for c in FIT:
        d = tk[sex][c]
        cl = LN2 * d["vd_ml_kg"] / d["t12_d"]
        out[c] = {"cl": cl, "T": cl * S_RAT / (fu_rat[c] * gfr), **d}
    return out


def score(per, gfr, subset):
    """Leave-one-out within `subset`.  fold = T_c / T_hat(-c), exactly."""
    rows = []
    for c in subset:
        t_loo = gmean([per[o]["T"] for o in subset if o != c])
        pred = LN2 * per[c]["vd_ml_kg"] / (fu_rat[c] * gfr * t_loo)
        obs = per[c]["t12_d"]
        rows.append({"cmpd": c, "obs": obs, "pred": pred,
                     "fold": max(pred / obs, obs / pred), "T": per[c]["T"]})
    return rows


G = GFR_RAT[GFR_DEFAULT]
per = {s: build(s, G) for s in SEXES}
reabs = {s: [c for c in FIT if per[s][c]["T"] < 1.0] for s in SEXES}
secr = {s: [c for c in FIT if per[s][c]["T"] >= 1.0] for s in SEXES}

allfit = {s: score(per[s], G, FIT) for s in SEXES}
subfit = {s: score(per[s], G, reabs[s]) for s in SEXES}
That_all = {s: gmean([per[s][c]["T"] for c in FIT]) for s in SEXES}
That_sub = {s: gmean([per[s][c]["T"] for c in reabs[s]]) for s in SEXES}

BOTH = [c for c in FIT if c in reabs["Male"] and c in reabs["Female"]]
cl_ratio = {c: per["Female"][c]["cl"] / per["Male"][c]["cl"] for c in FIT}

gfr_rows = []
for name, g in GFR_RAT.items():
    row = {"name": name, "gfr": g}
    for s in SEXES:
        p = build(s, g)
        sub = [c for c in FIT if p[c]["T"] < 1.0]
        row[s] = gmean([p[c]["T"] for c in sub])
        row[s + "_med"] = statistics.median(r["fold"] for r in score(p, g, sub))
        row[s + "_n"] = len(sub)
    gfr_rows.append(row)


def med(rows):
    return statistics.median(r["fold"] for r in rows)


def worst(rows):
    w = max(rows, key=lambda x: x["fold"])
    return w["fold"], w["cmpd"]


# ---------------------------------------------------------------------------
# WRITE
# ---------------------------------------------------------------------------
L = []
A = L.append

A("# The rat model")
A("")
A("<!-- generated by scripts/rat_model.py -- do not edit by hand -->")
A("")
A(f"**n = {len(FIT)} compounds, both sexes, one free parameter per sex.** "
  f"{', '.join(FIT)}.")
A("")
A("The chain closes in the rat, but only over the compounds the rat kidney")
A("reabsorbs. Over the ones it secretes, a one-parameter reabsorption model")
A("is not wrong so much as inapplicable, and this file separates the two")
A("rather than averaging across them.")
A("")

A("## 1. Inputs")
A("")
A("| quantity | source | note |")
A("|---|---|---|")
A("| f_u | Ryu 2024 rat plasma, Table 1 | presaturation equilibrium dialysis; "
  "equal-sex pooled plasma, so ONE value serves both sexes |")
A("| Vd, t-half | Zurlinden 2025 (EPA Bayesian) | both from one hierarchical "
  "model, sex-specific |")
A(f"| GFR | db/gfr_sensitivity.csv | {G:,.0f} mL/kg/d default, "
  f"{min(GFR_RAT.values()):,.0f}-{max(GFR_RAT.values()):,.0f} carried |")
A(f"| urinary share s | set to {S_RAT:.1f} for all | the weakest assumption -- section 7 |")
A("")
A("A sex-pooled f_u is the design, not a compromise. Han 2003 measured PFOA")
A("binding to rat albumin in both sexes and found no difference, and rat GFR")
A("per kg is sex-independent within the noise, so every part of the")
A("male/female difference is forced into T.")
A("")

A("## 2. The chain, compound by compound")
A("")
for s in SEXES:
    A(f"### {s}")
    A("")
    A("| PFAS | nC | f_u | Vd (mL/kg) | t-half obs (d) | CL (mL/kg/d) | T_i | regime |")
    A("|---|---:|---:|---:|---:|---:|---:|---|")
    for c in FIT:
        p = per[s][c]
        reg = "reabsorption" if p["T"] < 1 else "**SECRETION**"
        A(f"| {c} | {NPFC[c]} | {fu_rat[c]:.5g} | {p['vd_ml_kg']:,.0f} | "
          f"{p['t12_d']:,.3g} | {p['cl']:,.3g} | {p['T']:.4f} | {reg} |")
    A("")

A("## 3. Fitted naively on all eight, the model fails")
A("")
A("| | male | female | human (for scale) |")
A("|---|---:|---:|---:|")
A(f"| T-hat | {That_all['Male']:.4f} | {That_all['Female']:.4f} | {T_HAT_HUMAN:.4f} |")
A(f"| implied reabsorption | {100*(1-That_all['Male']):.1f}% | "
  f"{100*(1-That_all['Female']):.1f}% | {100*(1-T_HAT_HUMAN):.1f}% |")
A(f"| median fold | {med(allfit['Male']):.2f}x | {med(allfit['Female']):.2f}x | "
  f"{HUMAN_MEDIAN_FOLD:.2f}x |")
A(f"| worst fold | {worst(allfit['Male'])[0]:.2f}x ({worst(allfit['Male'])[1]}) | "
  f"{worst(allfit['Female'])[0]:.2f}x ({worst(allfit['Female'])[1]}) | 4.55x (PFHpA) |")
A("")
A(f"The female row is the tell. A T-hat of {That_all['Female']:.2f} means")
A(f"\"{100*(1-That_all['Female']):.0f}% reabsorption\", which is not a quantity.")
A("It is the geometric mean of a set that contains both reabsorbed and secreted")
A("compounds, and it describes neither.")
A("")

A("## 4. Why: five of sixteen combinations are secreted")
A("")
A("T > 1 means measured clearance exceeds filtration of the free fraction. No")
A("amount of reabsorption can produce that -- reabsorption only removes from")
A("the filtered load. **T = 1 is therefore a physical boundary, not a tuned")
A("threshold**, and a compound above it is outside the model's domain rather")
A("than badly fitted by it.")
A("")
A("| | reabsorbed (T<1) | secreted (T>1) |")
A("|---|---|---|")
for s in SEXES:
    A(f"| {s} | {', '.join(reabs[s]) or '--'} | "
      f"{', '.join(f'{c} (T={per[s][c]['T']:.1f})' for c in secr[s]) or '--'} |")
A("")
A(f"Males secrete {len(secr['Male'])} of {len(FIT)}; females secrete "
  f"{len(secr['Female'])} of {len(FIT)}. Both short-chain compounds are")
A("secreted in both sexes. The three compounds that change regime between the")
A(f"sexes -- {', '.join(sorted(set(secr['Female']) - set(secr['Male'])))} -- are")
A("exactly the three with the large sex differences in section 6.")
A("")

A("## 5. Restricted to the reabsorption arm, the chain closes")
A("")
for s in SEXES:
    rows = subfit[s]
    A(f"### {s} (n = {len(reabs[s])})")
    A("")
    A("| PFAS | nC | t-half obs (d) | predicted (d) | fold |")
    A("|---|---:|---:|---:|---:|")
    for r in sorted(rows, key=lambda x: NPFC[x["cmpd"]]):
        A(f"| {r['cmpd']} | {NPFC[r['cmpd']]} | {r['obs']:,.3g} | "
          f"{r['pred']:,.3g} | {r['fold']:.2f}x |")
    A("")
    A(f"**T-hat = {That_sub[s]:.4f}** -> reabsorption {100*(1-That_sub[s]):.1f}%. "
      f"median **{med(rows):.2f}x**, worst **{worst(rows)[0]:.2f}x** ({worst(rows)[1]}).")
    A("")
A("| | male | female | human |")
A("|---|---:|---:|---:|")
A(f"| T-hat (reabsorption arm) | {That_sub['Male']:.4f} | {That_sub['Female']:.4f} | "
  f"{T_HAT_HUMAN:.4f} |")
A(f"| reabsorption | {100*(1-That_sub['Male']):.1f}% | "
  f"{100*(1-That_sub['Female']):.1f}% | {100*(1-T_HAT_HUMAN):.1f}% |")
A(f"| median fold | {med(subfit['Male']):.2f}x | {med(subfit['Female']):.2f}x | "
  f"{HUMAN_MEDIAN_FOLD:.2f}x |")
A("")
A(f"Rat and human T-hat differ by "
  f"{That_sub['Male']/T_HAT_HUMAN:.1f}x (male) and "
  f"{That_sub['Female']/T_HAT_HUMAN:.1f}x (female) -- on a quantity whose inputs")
A("span four orders of magnitude, and each conditioned on its own assumed GFR.")
A("**Rat and human tubules reabsorb PFAS to a similar degree.** The 20-878x")
A("species gap in half-life is not a gap in reabsorption efficiency.")
A("")
A(f"**The female arm is n = {len(reabs['Female'])}.** A median fold over three")
A("compounds is a description, not a test, and it should not be quoted beside")
A(f"the male n = {len(reabs['Male'])} or the human n = 8 as though the three were")
A("comparable evidence. The female number is reported because leaving it out")
A("would hide the regime split, not because it demonstrates anything on its own.")
A("")
A("**On selecting the subset by the outcome.** The T < 1 cut does use the data,")
A("and that has to be stated. Three things keep it from being a fishing")
A("expedition: the cut sits at the physical boundary with nothing to tune;")
A("it is applied per sex without reference to the fit; and it agrees with")
A("transporter measurements made independently of any half-life (section 6).")
A(f"It is also not where the improvement comes from -- dropping the "
  f"{len(secr['Male'])} highest-T compounds from the male set would improve any")
A("fit. What is not automatic is that the survivors land near the human value.")
A("")

A("## 6. The sex difference is secretion, not reabsorption")
A("")
A("| PFAS | nC | T male | T female | female/male CL | Oatp1a1 Ki (uM) |")
A("|---|---:|---:|---:|---:|---:|")
for c in FIT:
    ki = OATP1A1_KI_UM.get(c)
    kis = "no interaction" if c in OATP1A1_KI_UM and ki is None else (
        f"{ki:,.0f}" if ki else "not measured")
    A(f"| {c} | {NPFC[c]} | {per['Male'][c]['T']:.4f} | "
      f"{per['Female'][c]['T']:.4f} | {cl_ratio[c]:,.1f}x | {kis} |")
A("")
A(f"The female clearance advantage ranges "
  f"**{min(cl_ratio.values()):.1f}x to {max(cl_ratio.values()):.0f}x**, a spread of "
  f"{max(cl_ratio.values())/min(cl_ratio.values()):.0f}x across compounds. It is")
A("not one multiplicative factor.")
A("")
A("Now take only the compounds reabsorbed in **both** sexes:")
A("")
A("| PFAS | T male | T female | male/female |")
A("|---|---:|---:|---:|")
for c in BOTH:
    A(f"| {c} | {per['Male'][c]['T']:.4f} | {per['Female'][c]['T']:.4f} | "
      f"{per['Male'][c]['T']/per['Female'][c]['T']:.2f} |")
A("")
A("PFDA and PFOS look sex-identical to within a few percent, which suggests")
A("that where the rat kidney reabsorbs, it reabsorbs the same in both sexes,")
A("and that the male/female difference sits entirely in secretion.")
A("")
A("**That reading is now half retracted.** A later search for measured route")
A("splits (`build/RODENT_ROUTE_SPLIT.md`) found that PFDA is *faecally*")
A("eliminated in the rat -- 51% of dose in faeces in males against 24% in")
A("females over 28 days, urine below 5% in both (Vanden Heuvel 1991) -- and")
A("that the faecal leg is strongly sex-dependent. Correcting s moves PFDA's")
A("ratio from 1.05 to about 0.54. Its apparent sex-identity here was an")
A("artefact of folding a sex-dependent biliary route into a term labelled")
A("renal, exactly the failure section 7 warns about.")
A("")
A("So the sex-independence claim rests on **PFOS alone**, and rat PFOS has no")
A("measured route split at all. One compound is not enough to carry it. Treat")
A("it as a possibility consistent with the data, not a finding.")
A("")
A("Independent corroboration, from measurements that never saw a half-life:")
A("")
A("- **Oatp1a1 is apical, reabsorptive, and male-predominant** (Weaver 2010;")
A("  Yang 2009). Its affinity strengthens monotonically with chain length and")
A("  it has **no interaction at all below C6** -- which is why the short")
A("  chains show the small sex differences in the table above.")
A("- **Oat1 is basolateral and secretory**, with PFHxA, PFHpA and PFOA as")
A("  substrates (Weaver 2010) -- the compounds with T > 1 here.")
A("- **Oat2 is female-predominant but transports no PFCA** (Weaver 2010;")
A("  Nakagawa 2008, in both rat and human), so the long-standing")
A("  \"female-specific OAT2\" explanation of the sex difference has no")
A("  substrate behind it.")
A("")
A("Where the corroboration breaks: **PFDA has the strongest Oatp1a1 affinity")
A(f"in the set (Ki {OATP1A1_KI_UM['PFDA']:.0f} uM) and the smallest sex difference")
A(f"({cl_ratio['PFDA']:.1f}x).** The ordering is non-monotonic -- PFOA (Ki "
  f"{OATP1A1_KI_UM['PFOA']:.0f}) has the largest sex difference at "
  f"{cl_ratio['PFOA']:.0f}x. Section 7 gives the likeliest reason, and it is")
A("not a flattering one for the model.")
A("")

A("## 7. The assumption the model is weakest on, and where it bites")
A("")
A(f"**s = {S_RAT:.1f} for every compound**, i.e. all elimination is renal.")
A("")
A("In rats that is known to be wrong for the long chains: biliary secretion,")
A("faecal elimination and enterohepatic recirculation are all documented.")
A("Setting s = 1 pushes the non-renal route into T, so T is overstated")
A("wherever faecal output is real.")
A("")
A("This is almost certainly what is happening to PFOS and PFDA. They are the")
A("two compounds with (a) the largest known biliary component, (b) no sex")
A("difference, and (c) T values that sit together at "
  f"{per['Male']['PFOS']['T']:.2f}-{per['Male']['PFDA']['T']:.2f}. If their")
A("elimination is substantially faecal, then their \"renal\" T is partly a")
A("faecal term, and their sex-independence may say only that bile flow is")
A("sex-independent -- not that renal reabsorption is. **The cleanest evidence")
A("in section 6 is also the evidence most exposed to this assumption**, and")
A("that should be said plainly rather than left for a reviewer to find.")
A("")
A("Two reasons s = 1 is still the right starting point:")
A("")
A("1. A *uniform* error in s cancels exactly, as GFR does. Only")
A("   compound-to-compound variation costs anything.")
A("2. Inventing a split per compound would add a free parameter per compound")
A("   to a model that currently has one in total.")
A("")
A("**This has since been partly answered.** A systematic sweep")
A("(`build/RODENT_ROUTE_SPLIT.md`) found measured splits for 4 of the 8:")
A("PFHxA (s = 1, confirmed in both species and sexes), PFOA (s >= 0.92),")
A("PFNA (s >= 0.29 male, >= 0.91 female) and PFDA (s <= 0.09 male,")
A("<= 0.17 female). Applying them makes this fit **worse**, not better --")
A("male median 2.07x -> 4.38x, female 1.21x -> 2.92x -- so s = 1 was not the")
A("explanation for the residual scatter. It was, however, the explanation for")
A("the PFDA result in section 6.")
A("")
A("**Rat and mouse PFOS is now the highest-value missing measurement**, since")
A("PFOS alone carries what is left of the sex-independence claim.")
A("")

A("## 8. GFR sensitivity")
A("")
A("T absorbs GFR exactly: T = CL/(f_u*GFR), so scaling GFR divides every T_i")
A("by the same factor and leaves every ratio -- and every fold error --")
A("untouched. Shown rather than asserted.")
A("")
A("| GFR source | GFR (mL/kg/d) | T-hat male | T-hat female | median fold M | median fold F |")
A("|---|---:|---:|---:|---:|---:|")
for row in gfr_rows:
    A(f"| {row['name']} | {row['gfr']:,.0f} | {row['Male']:.4f} | "
      f"{row['Female']:.4f} | {row['Male_med']:.2f}x | {row['Female_med']:.2f}x |")
A("")
A("The fold columns are constant. **GFR is not identifiable from half-life")
A("data**: it trades off exactly against T. Every reabsorption percentage in")
A("this file is a statement about the GFR that was assumed alongside it.")
A("")
A("One caveat the invariance does not cover: the T < 1 membership can change")
A("with GFR, since the boundary is absolute. The n columns held at "
  f"{gfr_rows[0]['Male_n']}/{gfr_rows[0]['Female_n']} across all three values")
A("here, so it did not.")
A("")

A("## 9. Alpha-2u-globulin, ruled out twice")
A("")
A("Male rats carry a male-specific, freely-filtered, PFAS-binding protein that")
A("humans lack -- a standing threat to any sex-split rat model.")
A("")
A("1. **On its own terms** (`build/A2U_GLOBULIN.md`): rats reabsorb ~60% of")
A("   filtered alpha-2u-globulin and ~98% of filtered PFOA, so binding to it")
A("   can only *speed up* male clearance. Male rats are 67-360x slower. The")
A("   sign is wrong across the full 222x uncertainty in the binding constant.")
A("2. **From this model, more weakly than first written**: A2U-mediated")
A("   retrieval would be a *reabsorption* mechanism, and section 6 finds")
A("   little sex difference in the reabsorption arm. But that now rests on")
A("   PFOS alone, since PFDA's apparent sex-identity turned out to be a")
A("   faecal artefact. This is supporting evidence, not a second proof.")
A("")
A("Argument 1 is the one that carries the conclusion, and it is untouched by")
A("the route-split correction: it compares two measured reabsorption")
A("efficiencies (60% for A2U, 98% for PFOA) and never uses a sex comparison.")
A("")
A("No A2U term is included.")
A("")

A("## 10. Verdict")
A("")
A(f"- The albumin chain reproduces rat half-lives to **{med(subfit['Male']):.2f}x "
  f"(male) and {med(subfit['Female']):.2f}x (female)** median over the")
A("  compounds the rat kidney reabsorbs, with one fitted parameter per sex.")
A("- It does **not** apply to the compounds the rat secretes, and says so")
A("  through T > 1 rather than by fitting them badly.")
A(f"- Rat and human reabsorption arms agree within "
  f"{max(That_sub.values())/T_HAT_HUMAN:.1f}x. The species difference in")
A("  half-life is not a difference in how hard the tubule reabsorbs.")
A("- The rat sex difference is largely a secretion phenomenon, but the")
A("  evidence that reabsorption is sex-independent is weaker than this file")
A("  first claimed: it now rests on PFOS alone. See section 6.")
A("- The binding result transfers cleanly, which is what the second species")
A("  was for. What does not transfer is the assumption that renal clearance")
A("  is the whole story -- and in the rat, for the long chains, it is not.")
A("")

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text("\n".join(L) + "\n")

print(f"wrote {OUT}")
print(f"FIT n={len(FIT)}: {', '.join(FIT)}\n")
print("ALL EIGHT (naive):")
for s in SEXES:
    print(f"  {s:7s} T-hat={That_all[s]:7.4f}  median={med(allfit[s]):5.2f}x  "
          f"worst={worst(allfit[s])[0]:5.2f}x ({worst(allfit[s])[1]})")
print("\nREABSORPTION ARM (T<1):")
for s in SEXES:
    print(f"  {s:7s} n={len(reabs[s])}  T-hat={That_sub[s]:.4f}  "
          f"reabs={100*(1-That_sub[s]):4.1f}%  median={med(subfit[s]):.2f}x  "
          f"worst={worst(subfit[s])[0]:.2f}x ({worst(subfit[s])[1]})")
print(f"  human   n=8  T-hat={T_HAT_HUMAN:.4f}  reabs={100*(1-T_HAT_HUMAN):4.1f}%  "
      f"median={HUMAN_MEDIAN_FOLD:.2f}x")
print(f"\nSECRETED: male {secr['Male']}  female {secr['Female']}")
print(f"\nReabsorbed in BOTH sexes -> T_M/T_F:")
for c in BOTH:
    print(f"  {c:6s} {per['Male'][c]['T']/per['Female'][c]['T']:.2f}")
