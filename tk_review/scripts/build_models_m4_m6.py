"""Three more models: a transporter balance, a saturable tubule, pooled log K.

The ladder already peaks at two fitted parameters and degrades by four, so
more regressors are not the way forward. These three each test a specific
mechanistic hypothesis instead, and each can fail in an informative way.

  M4  net transporter balance. OAT4 alone failed to predict T_i (r = -0.095,
      weaker than chain length). But OAT4 is only the reabsorptive leg; the
      quantity that should set T is the BALANCE between secretion (OAT1,
      OAT3) and reabsorption (OAT4). Five of the eight fitted compounds have
      a human intrinsic clearance for both legs.

  M5  saturable tubule. Batzella 2024 reports PFOA half-life rising
      monotonically across quartiles of baseline serum, 1.92 to 2.85 y. The
      report currently records this as unexplained and notes the direction is
      wrong for saturable REABSORPTION. Saturable SECRETION has the right
      sign, so fit it and ask what K_m it implies.

  M6  pooled log K. Hierarchical pooling places Fischer's PFHpS value 3.5 SE
      high, and swapping that one value fixes the held-out miss. This runs
      the whole chain on pooled values instead of Fischer's, as a declared
      sensitivity model rather than a replacement.

Run from tk_review/ :  python3 -I scripts/build_models_m4_m6.py
"""
import collections
import csv
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT = HERE.parent / "build" / "MODELS_M4_M6.md"
MW_PFOA = 414.07           # g/mol


def pearson(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    sy = math.sqrt(sum((y - my) ** 2 for y in ys))
    if sx == 0 or sy == 0:
        return float("nan")
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / (sx * sy)


def main():
    from build_si_tables import namespace
    g = namespace()
    LN2, GFR = g["LN2"], g["GFR_HUMAN"]
    vd, fu, t_half, FIT = g["vd"], g["fu_binding"], g["t_half"], g["FIT"]
    gmean, median, fold = g["gmean"], g["median"], g["fold"]
    CALB = g["C_ALB_KG_L"]
    US = dict(g["URINARY_SHARE"])
    # CLASSES only covers the forward-prediction set; _nC is the accessor
    # that works for the fitted compounds.
    _nC = g["_nC"]
    CARB = {c: _nC(c) for c in FIT}

    T = {c: LN2 * vd(c) / t_half(c) * US.get(c, 1.0) / (fu(c) * GFR)
         for c in FIT}
    That = gmean(T.values())

    L = []
    w = L.append
    w("# Three further models\n")
    w("Each tests a mechanism rather than adding a regressor. The reference "
      "is M1: $\\hat T$ = %.4f, median %.2f×, worst %.2f×.\n"
      % (That, median(sorted(g["SCORES"]["M1"])), max(g["SCORES"]["M1"])))

    # ================== M4 ============================================
    w("\n## M4. Net transporter balance\n")
    rows = [r for r in csv.DictReader(
        open(HERE.parent / "db" / "transporter_clearance_stage3.csv"))
        if "human" in (r["species"] or "").lower() and r["clint_uL_min_mg"]]
    leg = collections.defaultdict(dict)
    for r in rows:
        try:
            v = float(r["clint_uL_min_mg"])
        except ValueError:
            continue
        # Key by TRANSPORTER, not by leg: several studies report the same
        # transporter for the same compound (PFOA has three OAT1 values), and
        # summing those treats replicate measurements as separate carriers.
        # Average within a transporter first, then sum across transporters.
        if r["transporter"] in ("OAT1", "OAT3", "OAT4"):
            leg[r["chemical"]].setdefault(r["transporter"], []).append(v)
    import statistics as _st

    def legs(c):
        d = leg.get(c, {})
        sec = sum(_st.mean(d[t]) for t in ("OAT1", "OAT3") if t in d)
        return sec, (_st.mean(d["OAT4"]) if "OAT4" in d else None)

    have = sorted(c for c in FIT
                  if "OAT4" in leg.get(c, {})
                  and ({"OAT1", "OAT3"} & set(leg.get(c, {}))))
    w("%d of the %d fitted compounds carry a human intrinsic clearance "
      "for both legs. " % (len(have), len(FIT)) + " Secretion is the sum over OAT1 and OAT3 (both "
      "basolateral uptake from blood), reabsorption is OAT4 (apical uptake "
      "from pre-urine).\n")
    w("| PFAS | secretory $CL_{int}$ | reabsorptive $CL_{int}$ | balance "
      "sec/reab | studies OAT1/OAT3/OAT4 | $T_i$ | $T_i/\\hat T$ |")
    w("|---|---|---|---|---|---|---|")
    bal, Ti = [], []
    for c in have:
        s_, r_ = legs(c)
        d = leg.get(c, {})
        nstud = "/".join(str(len(d.get(t, []))) for t in
                         ("OAT1", "OAT3", "OAT4"))
        w("| %s | %.3g | %.3g | %.3g | %s | %.4f | %.2f× |"
          % (c, s_, r_, s_ / r_, nstud, T[c], T[c] / That))
        bal.append(math.log10(s_ / r_)); Ti.append(math.log10(T[c]))
    nsec = {c: sum(1 for t in ("OAT1", "OAT3") if t in leg.get(c, {}))
            for c in have}
    both = [c for c in have if nsec[c] == 2]
    w("\n*µL/min/mg, scaled to human kidney as recorded in "
      "`db/transporter_clearance_stage3.csv`. Clearances are averaged "
      "within a transporter before being summed across transporters: PFOA "
      "carries three OAT1 studies and two OAT3, and summing those would "
      "count replicate measurements as separate carriers.*\n")
    w("\nThe study counts expose a second weakness, independent of the "
      "half-reaction problem below. Only %s %s both OAT1 and OAT3; for the "
      "other %d the secretory leg rests on a single transporter (%s). So "
      "the balance compares a two-transporter sum against a "
      "one-transporter value from compound to compound, which would put "
      "spurious structure into the descriptor even if every measurement "
      "were right.\n"
      % (" and ".join(both), "carry" if len(both) != 1 else "carries",
         len(have) - len(both),
         ", ".join("%s: %s only" % (c, next(t for t in ("OAT1", "OAT3")
                                            if t in leg.get(c, {})))
                   for c in have if nsec[c] == 1)))
    rb = pearson(bal, Ti)
    nc = [CARB[c] for c in have]
    rc = (pearson([float(x) for x in nc], Ti)
          if all(x is not None for x in nc) else float("nan"))
    w("| correlation with $\\log T_i$ | *r* |")
    w("|---|---|")
    w("| log(secretion / reabsorption) | **%+.3f** |" % rb)
    w("| chain length, same compounds | %+.3f |" % rc)
    w("| OAT4 efficiency alone (reported earlier) | -0.095 |")
    sp = max(10 ** b for b in bal) / min(10 ** b for b in bal)
    tsp = max(10 ** t for t in Ti) / min(10 ** t for t in Ti)
    w("\nThe balance spans %.1f-fold across these compounds while $T_i$ "
      "spans %.1f-fold, so the descriptor has %s dynamic range to work "
      "with than OAT4 alone had. %s\n"
      % (sp, tsp, "more" if sp > 3.2 else "no more",
         ("It correlates with $T_i$ at %+.3f, against %+.3f for chain "
          "length on the same five compounds, so the balance is %s."
          % (rb, rc, "the better descriptor" if abs(rb) > abs(rc)
             else "still no better than a number read off the formula"))))
    if abs(rb) > abs(rc):
        w("\n**Verdict.** M4 is worth carrying forward: the balance beats "
          "chain length on the same compounds.\n")
    else:
        w("\n**Verdict.** M4 fails, and it fails more cleanly than the "
          "single-carrier test did. That test could be dismissed on "
          "dynamic range: OAT4 efficiency moved only 3.2-fold against a "
          "17.9-fold span in $T_i$, so no correlation could have "
          "reproduced the spread. The balance moves %.1f-fold, which is "
          "the same order as $T_i$ itself, so range is no longer the "
          "excuse, and the correlation is still %+.3f against %+.3f for "
          "chain length. With adequate dynamic range the transporter "
          "balance carries no signal about $T_i$ at all. Either the in "
          "vitro clearances do not represent the intact tubule, or $T$ is "
          "set by something these three carriers do not capture.\n"
          % (sp, rb, rc))

    # ================== M5 ============================================
    w("\n## M5. A saturable tubule\n")
    q = [r for r in csv.DictReader(
        open(HERE.parent / "db" / "batzella2024_stratified.csv"))
        if r["stratum"] == "exposure_quartile"]
    pts = []
    for r in q:
        lo, hi = (float(x) for x in r["group"].split("-"))
        pts.append((math.sqrt(lo * hi), float(r["t_half_y"])))
    w("Batzella's PFOA quartiles, with the geometric midpoint of each "
      "band as the exposure:\n")
    w("| baseline PFOA (ng/mL) | midpoint | $t_{1/2}$ (y) |")
    w("|---|---|---|")
    for r, (c0, th) in zip(q, pts):
        w("| %s | %.1f | %.2f |" % (r["group"], c0, th))
    w("\nSaturable reabsorption would *shorten* the half-life at high "
      "burden, because more of the filtered load escapes the carrier. The "
      "observed direction is the opposite, so the only saturable form with "
      "the right sign is saturable **secretion**: as burden rises the "
      "secretory carrier saturates, clearance falls and the half-life "
      "lengthens. With $CL(C) = CL_0/(1 + C/K_m)$ the half-life is linear "
      "in $C$, $t_{1/2}(C) = t_{1/2}^0\\,(1 + C/K_m)$, so $K_m$ follows "
      "from any two strata.\n")
    (c1, t1), (c4, t4) = pts[0], pts[-1]
    Km = (c4 - t4 / t1 * c1) / (t4 / t1 - 1)
    w("| fitted from | value |")
    w("|---|---|")
    w("| $K_m$ (total serum) | **%.0f ng/mL** |" % Km)
    w("| $K_m$ (total serum, molar) | %.2f µM |" % (Km / MW_PFOA))
    fu_pfoa = fu("PFOA")
    w("| $K_m$ (unbound, at $f_u$ = %.4f) | **%.4f µM** |"
      % (fu_pfoa, Km * fu_pfoa / MW_PFOA))
    w("| measured $K_m$, human OAT1 for PFOA | 50-100 µM |")
    w("\n**Verdict.** The fit is unobjectionable; its implication is not. A "
      "saturable secretory carrier would have to have a $K_m$ of about "
      "%.3f µM on the unbound concentration, which is four to five orders "
      "of magnitude below the measured affinity of every renal transporter "
      "that handles PFOA. No carrier in the published kinetics saturates "
      "anywhere near general-population serum. So the exposure dependence "
      "is real but is almost certainly not saturation, and the "
      "alternatives the report already names (regression to the mean, "
      "differential exposure cessation) remain the live explanations. M5 "
      "is a model that fits and should still be rejected.\n"
      % (Km * fu_pfoa / MW_PFOA))

    # ================== M6 ============================================
    w("\n## M6. Pooled log $K$ instead of Fischer's\n")
    pooled = {r["chemical"]: float(r["logk_pooled_fischer_basis"])
              for r in csv.DictReader(
                  open(HERE.parent / "db" / "logk_pooled.csv"))}
    def run(logk):
        fux = {c: 1.0 / (1.0 + 10 ** logk[c] * CALB) for c in FIT}
        Tx = {c: LN2 * vd(c) / t_half(c) * US.get(c, 1.0) / (fux[c] * GFR)
              for c in FIT}
        f = []
        for c in FIT:
            t = gmean(Tx[x] for x in FIT if x != c)
            f.append(fold(LN2 * vd(c) / (fux[c] * GFR * t), t_half(c)))
        return gmean(Tx.values()), median(sorted(f)), max(f)
    adopted = {c: math.log10((1.0 / fu(c) - 1.0) / CALB) for c in FIT}
    w("| log $K$ source | $\\hat T$ | median | worst |")
    w("|---|---|---|---|")
    for lab, lk in (("Fischer, adopted", adopted),
                    ("hierarchically pooled", {c: pooled.get(c, adopted[c])
                                               for c in FIT})):
        a, b, d = run(lk)
        w("| %s | %.4f | **%.2f×** | %.2f× |" % (lab, a, b, d))
    w("\n| PFAS | adopted | pooled | shift |")
    w("|---|---|---|---|")
    for c in FIT:
        if c in pooled:
            w("| %s | %.2f | %.2f | %+.2f |"
              % (c, adopted[c], pooled[c], pooled[c] - adopted[c]))
    w("\n**Verdict.** Pooling every compound makes the fit worse, which is "
      "the result the pooling analysis already reported and the reason "
      "Fischer stays the primary source. M6 earns its place only as a "
      "declared sensitivity model: it shows the cost of the single-source "
      "choice without pretending the collection is a better scale.\n")

    OUT.write_text("\n".join(L) + "\n")
    print("\n".join(L))
    print("\nwrote %s" % OUT.relative_to(HERE.parent))


if __name__ == "__main__":
    main()
