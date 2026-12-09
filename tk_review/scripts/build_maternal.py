"""Maternal transfer: the lactation scenario, and why R_CM is not a descriptor.

Two results, one positive and one negative, from the cord-blood and
breast-milk data.

POSITIVE. Breastfeeding is a real elimination route and for the compounds
with a measured milk:plasma ratio it is the DOMINANT one. It is written as
a scenario layer on top of a fitted model, never as a term inside it,
because every target half-life in the fitted set comes from a mixed or
occupational cohort rather than a lactating one: folding the route into
the chain and then fitting T-hat against those targets would force T-hat
to absorb a route that was not operating in the people who were measured.

NEGATIVE. The cord:maternal ratio looks like a candidate descriptor -- it
is a measured property, like log K -- and it fails badly. Scored the same
way as QK1 and QS1 on the same compounds.

Writes build/MATERNAL.md, spliced into the working report.
Run from tk_review/ :  python3 -I scripts/build_maternal.py
"""
import collections
import csv
import math
import pathlib
import statistics as st
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT = HERE.parent / "build" / "MATERNAL.md"
COEF = HERE.parent / "db" / "materno_fetal_coefficients.csv"

V_MILK_L_D = 0.8        # L/d, mature milk, exclusive breastfeeding
BW_KG = 70.0


def gm(v):
    return math.exp(sum(math.log(x) for x in v) / len(v))


def load():
    """Human cord:maternal and milk:plasma ratios, per compound.

    Admission is decided upstream, in stage32, where each refusal is
    recorded with its reason in the `admitted` / `not_admitted_reason`
    columns. This reads that decision rather than re-deriving it, so a
    reader can see every refused row and its reason in one place. The
    refused rows are returned too, so they can be reported rather than
    silently dropped.
    """
    cm, bm = collections.defaultdict(list), collections.defaultdict(list)
    refused = []
    for r in csv.DictReader(open(COEF)):
        if not r["value"]:
            continue
        if r["admitted"] != "yes":
            if r["species"] == "human" and not r["chemical"].startswith("range"):
                refused.append((r["coefficient"], r["chemical"],
                                float(r["value"]), r["source"],
                                r["statistic"],
                                r["not_admitted_short"]))
            continue
        tgt = cm if r["coefficient"] == "R_CM" else bm
        tgt[r["chemical"]].append((float(r["value"]), r["statistic"],
                                   r["source"], r.get("n_pairs", "")))
    return dict(cm), dict(bm), refused


def main():
    from build_si_tables import namespace
    g = namespace()
    FIT, t_half, LOGK, HUM = g["FIT"], g["t_half"], g["LOGK"], g["HUM"]
    fold, median, gmean = g["fold"], g["median"], g["gmean"]
    fu_binding, vd = g["fu_binding"], g["vd"]
    GFR, LN2, tubular, _mlr = g["GFR_HUMAN"], g["LN2"], g["tubular"], g["_mlr"]

    CM, BM, REFUSED = load()
    CMg = {c: gm([x[0] for x in v]) for c, v in CM.items()}
    BMg = {c: gm([x[0] for x in v]) for c, v in BM.items()}
    That = gmean(tubular(c, fu_binding) for c in FIT)
    CL_MILK = V_MILK_L_D * 1000.0 / BW_KG          # mL/kg/d of milk

    L = []
    w = L.append
    w("# Maternal transfer: a lactation scenario, and a descriptor that "
      "fails\n")
    w("Cord blood and breast milk were examined for two different purposes. "
      "One works and one does not, and the one that fails is the more "
      "commonly attempted.\n")

    # ================= 1. lactation ======================================
    w("## Lactation is a real route, and for these compounds the dominant "
      "one\n")
    w("Milk carries PFAS out of the mother. At %.1f L/d and %.0f kg that is "
      "a clearance of\n" % (V_MILK_L_D, BW_KG))
    w("$$CL_{\\mathrm{lact}} = \\frac{V_{\\mathrm{milk}}}{BW}\\,R_{BM} "
      "= %.1f\\,R_{BM}\\ \\mathrm{mL\\,kg^{-1}d^{-1}}\\tag{10}$$\n"
      % CL_MILK)
    w("where $R_{BM}$ is the measured milk:plasma ratio. Set beside the "
      "renal route $CL_R = f_u\\,\\mathrm{GFR}\\,\\hat T$, with "
      "$\\hat T = %.4f$ from the fit:\n" % That)

    hv = [c for c in FIT if c in BMg]
    w("| PFAS | $R_{BM}$ | $CL_{renal}$ | $CL_{lact}$ | lactation share | "
      "$t_{1/2}$ as fitted | $t_{1/2}$ lactating | shortened by |")
    w("|---|---|---|---|---|---|---|---|")
    worst = None
    for c in hv:
        clr = fu_binding(c) * GFR * That
        cll = CL_MILK * BMg[c]
        t0, t1 = LN2 * vd(c) / clr, LN2 * vd(c) / (clr + cll)
        if worst is None or t0 / t1 > worst[1]:
            worst = (c, t0 / t1, cll / (clr + cll), t0, t1)
        w("| %s | %.3f | %.3f | %.3f | **%.0f%%** | %.0f d | **%.0f d** | "
          "%.1f× |" % (c, BMg[c], clr, cll, 100 * cll / (clr + cll),
                       t0, t1, t0 / t1))
    w("")
    shares = {c: CL_MILK * BMg[c] / (fu_binding(c) * GFR * That
                                     + CL_MILK * BMg[c]) for c in hv}
    n_dom = sum(1 for s in shares.values() if s > 0.5)
    w("**Breastfeeding is the larger of the two routes for %s** (%s). For "
      "%s it is %.0f%% of total clearance and shortens the half-life from "
      "%.1f years to about %.0f days — a **%.0f-fold** change.\n"
      % ("every compound here" if n_dom == len(hv)
         else "%d of the %d compounds here" % (n_dom, len(hv)),
         ", ".join("%s %.0f%%" % (c, 100 * shares[c])
                   for c in sorted(shares, key=shares.get, reverse=True)
                   if shares[c] > 0.5),
         worst[0], 100 * worst[2], worst[3] / 365.25, worst[4], worst[1]))

    w("### Why this is a scenario and not a model term\n")
    w("The temptation is to add $CL_{\\mathrm{lact}}$ to the chain and "
      "refit. That would be wrong, and not merely cautious. **Every target "
      "half-life in the fitted set comes from a mixed or occupational "
      "cohort**, not a lactating one. Fitting $\\hat T$ against those "
      "targets with a lactation term present would force $\\hat T$ to "
      "absorb a route that was not operating in the people who were "
      "measured, making the parameter meaningless and the fit worse. The "
      "correct form keeps the two separable:\n")
    w("$$t_{1/2}^{\\mathrm{lact}} = \\frac{\\ln 2 \\cdot V_d}"
      "{f_u\\,\\mathrm{GFR}\\,\\hat T + %.1f\\,R_{BM}}\\tag{11}$$\n"
      % CL_MILK)
    w("with $\\hat T$ taken unchanged from the non-lactating fit. This is "
      "how a PBPK model treats a route that switches on and off, and it is "
      "the only form in which the fitted parameter keeps its meaning.\n")

    w("### Four limits on the numbers above\n")
    miss = [c for c in FIT if c not in BMg]
    w("1. **Coverage is %d of the %d fitted compounds** (%s). Missing: %s.\n"
      % (len(hv), len(FIT), ", ".join(hv), ", ".join(miss)))

    sp = {c: (max(x[0] for x in BM[c]) / min(x[0] for x in BM[c]))
          for c in hv if len(BM[c]) > 1}
    if sp:
        wc = max(sp, key=sp.get)
        w("2. **The ratios disagree between cohorts, and on the compound "
          "that matters most.** %s spans **%.1f-fold** across %d studies "
          "(%s) — the widest disagreement anywhere in the maternal table, "
          "including the cord-blood side. %s is also the compound with the "
          "largest lactation effect above, so the %.1f-fold uncertainty "
          "lands squarely on the headline number: taking the low end "
          "instead of the geometric mean moves its lactating half-life "
          "from %.0f d to %.0f d. The geometric mean used in the table is "
          "a placeholder for a quantity this literature does not yet pin "
          "down.\n"
          % (wc, sp[wc], len(BM[wc]),
             "; ".join("%.4g %s" % (x[0], x[2].split()[0]) for x in BM[wc]),
             wc, sp[wc],
             LN2 * vd(wc) / (fu_binding(wc) * GFR * That
                             + CL_MILK * gm([x[0] for x in BM[wc]])),
             LN2 * vd(wc) / (fu_binding(wc) * GFR * That
                             + CL_MILK * min(x[0] for x in BM[wc]))))
        n_one = [c for c in hv if len(BM[c]) == 1]
        if n_one:
            w("   Measured once only, so their spread is unknown rather "
              "than zero: %s.\n"
              % ", ".join("%s (%s)" % (c, BM[c][0][2].split()[0])
                          for c in n_one))

    _n = {1: "One", 2: "Two", 3: "Three", 4: "Four", 5: "Five"}
    w("3. **%s reported human value%s refused, and the refusals are listed "
      "rather than applied silently.**\n"
      % (_n.get(len(REFUSED), str(len(REFUSED))),
         " was" if len(REFUSED) == 1 else "s were"))
    w("| coefficient | PFAS | reported | source | why it is not used |")
    w("|---|---|---|---|---|")
    for coef, ch, val, src, stat, why in REFUSED:
        w("| %s | %s | %.3g | %s | %s |" % (coef, ch, val, src, why))
    w("")
    pfba = [r for r in REFUSED if r[1] == "PFBA"]
    if pfba:
        w("   The %s refusal is the one that changes a published number, "
          "so the argument is given in full. $R_{BM} = %.2f$ would make "
          "milk %.1f× richer in PFBA than the serum it came from. Milk "
          "carries roughly 0.4 g/L serum albumin against 38 g/L in serum, "
          "and PFBA is the weakest albumin binder in this set, so both "
          "limiting cases bound the ratio at or below about 1: a solute "
          "that rides albumin tracks the albumin ratio, and an unbound one "
          "tracks the water fractions. A ratio of %.1f needs milk to "
          "*concentrate* PFBA against serum, and no transporter has been "
          "proposed that would. It also exceeds that compound's own "
          "cord:maternal ratio (%.2f), which is a partition into a matrix "
          "with near-maternal albumin and should therefore be the larger "
          "of the two.\n"
          % (pfba[0][1], pfba[0][2], pfba[0][2], pfba[0][2],
             CMg.get("PFBA", float("nan"))))
        w("   There is an analytical reading as well, and it points the "
          "same way. PFBA is the hardest PFAS to quantify in a milk "
          "matrix — Hill 2022 reports a method detection limit of 144 ng/L "
          "for PFBA against 0.8–22 ng/L for the other 26 analytes — and it "
          "is the most frequently detected PFAS both in procedural blanks "
          "and in retail and bovine milk. With a three-day half-life the "
          "serum denominator is near its own limit too, so the quotient is "
          "two poorly determined numbers with a one-sided bias. **No "
          "second source reports a human PFBA milk:serum ratio**, so there "
          "is nothing to check it against. The row is dropped from the "
          "table above rather than carried with a caveat.\n")

    w("4. **%.1f L/d is a point estimate.** Milk volume varies with the "
      "infant's age and with exclusive versus partial breastfeeding, and "
      "the clearance scales linearly with it.\n" % V_MILK_L_D)
    w("> **What this is for.** Not a correction to the half-lives in this "
      "report — those stand, for the cohorts they came from. It is a "
      "stated limit on *who they apply to*, and the direction is large "
      "enough to matter for any assessment that treats a body burden as "
      "fixed over a reproductive lifetime.\n")

    # ================= 2. R_CM as a descriptor ===========================
    w("## The cord:maternal ratio is not a usable descriptor\n")
    w("$R_{CM}$ is a measured property of a compound, like $\\log K$, so "
      "it is a fair candidate for the right-hand side of a regression. "
      "Call that model **QR1**: $\\log_{10} t_{1/2} = a + b\\log_{10} "
      "R_{CM}$, scored leave-one-out exactly as QK1 and QS1 are.\n")

    have = [c for c in FIT if c in CMg]
    _lt = lambda c: math.log10(t_half(c))

    def loo(desc, pool):
        f = {}
        for c in pool:
            o = [x for x in pool if x != c]
            b = _mlr([[desc(x)] for x in o], [_lt(x) for x in o])
            f[c] = fold(10 ** (b[0] + b[1] * desc(c)), t_half(c))
        return f

    mods = [("QR1 — $\\log R_{CM}$", loo(lambda c: math.log10(CMg[c]), have)),
            ("QK1 — $\\log K$", loo(lambda c: LOGK[c], have)),
            ("QS1 — $n_C$",
             loo(lambda c: float(HUM.loc[c, "n_carbons"]), have)),
            ("M1 — the chain",
             {c: fold(LN2 * vd(c) / (fu_binding(c) * GFR
                                     * gmean(tubular(x, fu_binding)
                                             for x in FIT if x != c)),
                      t_half(c)) for c in have})]
    w("All four run on the same %d compounds, the ones with an $R_{CM}$: "
      "%s.\n" % (len(have), ", ".join(have)))
    w("| PFAS | " + " | ".join(m[0].split(" —")[0] for m in mods) + " |")
    w("|---" * (len(mods) + 1) + "|")
    for c in have:
        w("| %s | %s |" % (c, " | ".join("%.1f×" % f[c] for _, f in mods)))
    for lab, fn in (("median", lambda v: median(sorted(v))),
                    ("worst", max)):
        w("| **%s** | %s |"
          % (lab, " | ".join("**%.1f×**" % fn(list(f.values()))
                             for _, f in mods)))
    w("")
    qr = mods[0][1]
    w("**QR1 is beaten by chain length**, which costs nothing to look up, "
      "and its worst case is %.0f×. Three reasons, and they compound:\n"
      % max(qr.values()))

    lo, hi = min(CMg[c] for c in have), max(CMg[c] for c in have)
    tl, th = min(t_half(c) for c in have), max(t_half(c) for c in have)
    w("1. **No dynamic range.** $R_{CM}$ spans %.1f-fold over these "
      "compounds (%.2f to %.2f) while their half-lives span %.0f-fold. A "
      "regression on a descriptor that flat needs an enormous slope, and "
      "the compound at the compressed end (%s) is thrown %.0f×.\n"
      % (hi / lo, lo, hi, th / tl, max(qr, key=qr.get), max(qr.values())))

    def pear(a, b):
        ma, mb = st.mean(a), st.mean(b)
        return (sum((x - ma) * (y - mb) for x, y in zip(a, b))
                / math.sqrt(sum((x - ma) ** 2 for x in a)
                            * sum((y - mb) ** 2 for y in b)))
    r_k = pear([math.log10(CMg[c]) for c in have], [LOGK[c] for c in have])
    w("2. **It is largely a noisy restatement of binding.** "
      "$r(\\log R_{CM}, \\log K) = %+.2f$ over these compounds, so it "
      "carries little that $\\log K$ does not already carry, and carries "
      "it worse.\n" % r_k)
    spc = {c: (max(x[0] for x in CM[c]) / min(x[0] for x in CM[c]))
           for c in CM if len(CM[c]) > 1}
    if spc:
        wc = max(spc, key=spc.get)
        w("3. **It disagrees with itself between cohorts.** %s reads %s — "
          "**%.1f-fold** on one compound. Several others are measured once "
          "only, so their spread is unknown rather than zero.\n"
          % (wc, " and ".join("%.2f (%s)" % (x[0], x[2].split()[0])
                              for x in CM[wc]), spc[wc]))
    w("> **This is a negative result worth reporting.** Equilibrium "
      "partitioning predicts a near-constant cord:maternal ratio once "
      "$K[\\mathrm{Alb}] \\gg 1$, and the observed ratios do not behave "
      "that way; placental transfer is carrier-mediated, through OATs and "
      "OATPs, so it does not measure the free pool. The regression test "
      "above reaches the same verdict from the other direction, without "
      "any mechanism assumed: a plausible alternative descriptor was tried "
      "on equal terms and lost to chain length.\n")

    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text("\n".join(L) + "\n")
    print("wrote %s  (%d lines)" % (OUT, len(L)))


if __name__ == "__main__":
    main()
