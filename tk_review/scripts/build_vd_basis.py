"""Which volumes are adopted, what the alternatives score, and what the
mixing costs. Generated, because the hand-written version contradicted the
database.

WHAT WENT WRONG. The report carried a hand-typed section that listed the
adopted volumes as Thompson's 170 for PFBA and PFHpA and EPA's macaque 250
for PFBS, and argued at length against the set "Chiu(4) + Abraham(3)" --
which is what the database now holds, after those three were switched to
Abraham's measured human values. The document therefore argued against its
own configuration, by name, with a worked test. It also said Abraham
"fails this document's scale test (0.37 log spread)", where 0.37 is
BORDERLINE by the thresholds that test actually uses (pass below 0.25,
borderline below 0.6, fail at or above 0.6).

Nothing here is typed, including the verdict: the admission test and the
candidate comparison are computed, so if the adopted set changes the
section follows it.

THE IRREDUCIBLE PROBLEM. There is no population-based, compound-specific
human V_d for PFBA, PFBS or PFHpA. Gasiorowski's blood-donor series covers
only PFOA, PFOS and PFHxS; EPA's Table B26 assigns rather than measures.
So every candidate for those three is weak in one of two ways: a class
default is population-based but borrowed from a different compound, and
Abraham's value is compound-specific but from one person. The choice is
which weakness to take, and this section's job is to price both.

Writes build/VD_BASIS.md, spliced into the working report.
Run from tk_review/ :  python3 -I scripts/build_vd_basis.py
"""
import csv
import math
import pathlib
import re
import statistics as st
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT = HERE.parent / "build" / "VD_BASIS.md"
EXT = HERE.parent / "db" / "human_halflife_extended.csv"

# The pre-session literature set, kept so the comparison can price the
# swap that was actually made. Both PFCAs without a human volume took the
# same class default; PFBS took a cynomolgus macaque value.
LITERATURE_3 = {"PFBA": (170.0, "Thompson 2010 PFCA class default"),
                "PFHpA": (170.0, "Thompson 2010 PFCA class default"),
                "PFBS": (250.0, "EPA 2021, cynomolgus macaque")}

# The graft thresholds this document applies to any donor series.
PASS, BORDERLINE = 0.25, 0.6


def abraham_vd():
    """Abraham 2024's V_d series, mL/kg, from the extended half-life table.

    The column stores a sentence, e.g. "0.132 (132 mL/kg bw; range
    128-136)", so the mL/kg figure is pulled out by pattern rather than
    parsed as a number.
    """
    out = {}
    for r in csv.DictReader(open(EXT)):
        if "Abraham" not in str(r.get("study", "")):
            continue
        m = re.search(r"(\d+(?:\.\d+)?)\s*mL/kg", str(r.get("vd_L_kg", "")))
        if m:
            out[r["chemical"]] = float(m.group(1))
    return out


def main():
    from build_si_tables import namespace
    from tdist import t_crit
    g = namespace()
    FIT, VD = g["FIT"], g["VD"]
    fu_binding, t_half = g["fu_binding"], g["t_half"]
    gmean, median, fold = g["gmean"], g["median"], g["fold"]
    GFR, LN2, URS = g["GFR_HUMAN"], g["LN2"], g["URINARY_SHARE"]
    ABR = abraham_vd()
    adopted = {c: float(VD.loc[c, "vd_mL_kg"]) for c in FIT}
    study = {c: str(VD.loc[c, "study"]) for c in FIT}
    chiu = {c: adopted[c] for c in FIT if "Chiu" in study[c]}
    tq = t_crit(len(FIT) - 1)
    infl = math.sqrt(1 + 1.0 / len(FIT))

    def score(vd):
        """T-hat, leave-one-out folds, T_i spread, sigma and interval."""
        Ti = {c: URS.get(c, 1.0) * LN2 * vd[c]
              / (t_half(c) * fu_binding(c) * GFR) for c in FIT}
        f, r = {}, []
        for c in FIT:
            Tl = gmean([Ti[x] for x in FIT if x != c])
            pr = LN2 * vd[c] / (fu_binding(c) * GFR * Tl)
            f[c] = fold(pr, t_half(c))
            r.append(math.log10(pr / t_half(c)))
        sg = st.pstdev(r)
        return dict(That=gmean(Ti.values()), med=median(sorted(f.values())),
                    worst=max(f.values()), span=max(Ti.values()) / min(Ti.values()),
                    sigma=sg, k95=10 ** (tq * sg * infl), Ti=Ti, f=f)

    L = []
    w = L.append
    w("# The volume of distribution: what is adopted, and what it costs\n")

    # ---- 1. the adopted set ---------------------------------------------
    w("## The adopted set\n")
    w("| PFAS | $V_d$ (mL/kg) | source | provenance |")
    w("|---|---|---|---|")
    for c in sorted(FIT, key=lambda x: adopted[x]):
        w("| %s | %.0f | %s | %s |"
          % (c, adopted[c], study[c], VD.loc[c, "provenance"]))
    w("")
    byst = {}
    for c in FIT:
        byst.setdefault(study[c], []).append(c)
    w("%s, spanning %.1f-fold (%.0f to %.0f mL/kg).\n"
      % ("; ".join("%d from %s (%s)" % (len(v), k, ", ".join(sorted(v)))
                   for k, v in sorted(byst.items(), key=lambda kv: -len(kv[1]))),
         max(adopted.values()) / min(adopted.values()),
         min(adopted.values()), max(adopted.values())))

    # ---- 2. the admission test ------------------------------------------
    w("## Does Abraham's series graft onto Chiu's?\n")
    w("This document admits a donor series only if its offset to the host "
      "is **constant**: a uniform offset cancels into $\\hat T$, a varying "
      "one distorts the shape, which is what actually moves a prediction. "
      "Abraham and Chiu overlap on %d compounds.\n"
      % len([c for c in chiu if c in ABR]))
    w("| PFAS | Chiu | Abraham | offset (log) | ratio |")
    w("|---|---|---|---|---|")
    offs = {}
    for c in sorted(chiu, key=lambda x: math.log10(chiu[x] / ABR[x])
                    if x in ABR else 0):
        if c not in ABR:
            continue
        offs[c] = math.log10(chiu[c] / ABR[c])
        w("| %s | %.0f | %.0f | %+.3f | %.2f× |"
          % (c, chiu[c], ABR[c], offs[c], 10 ** offs[c]))
    spread = max(offs.values()) - min(offs.values())
    verdict = ("PASS" if spread < PASS else
               "BORDERLINE" if spread < BORDERLINE else "FAIL")
    w("| **spread** | | | **%.3f** | **%s** |" % (spread, verdict))
    w("")
    w("Thresholds: pass below %.2f log, borderline below %.2f, fail at or "
      "above %.2f. The spread is **%.3f log**, so Abraham's series is "
      "**%s** — not a clean graft, and not a clean rejection either. The "
      "mean offset is %+.3f log, so Abraham sits about **%.1f× below** "
      "Chiu throughout.\n"
      % (PASS, BORDERLINE, BORDERLINE, spread, verdict,
         st.mean(offs.values()), 10 ** st.mean(offs.values())))
    w("> An earlier hand-written version of this section reported the same "
      "%.2f log spread as a **failure**. By the thresholds above it is "
      "borderline, and the distinction matters: a borderline donor is a "
      "cost to be priced, which is what the rest of this section does, "
      "rather than a candidate to be dismissed.\n" % spread)

    # ---- 3. the candidate sets ------------------------------------------
    w("## What each candidate set scores\n")
    mean_off = st.mean(offs.values())
    swapped = [c for c in LITERATURE_3 if c in FIT]

    # The two live candidates for the three compounds Chiu cannot reach.
    # Which one is adopted is read from the database, not assumed, so this
    # section stays correct whichever way the decision goes.
    LIT = dict(adopted, **{c: LITERATURE_3[c][0] for c in swapped})
    ABR3 = dict(adopted, **{c: ABR[c] for c in swapped})
    on_lit = all(abs(adopted[c] - LIT[c]) < 0.5 for c in swapped)
    on_abr = all(abs(adopted[c] - ABR3[c]) < 0.5 for c in swapped)
    assert on_lit != on_abr, "adopted set matches neither candidate"
    _who = ", ".join(sorted(swapped))
    LIT_LAB = "the class defaults and the primate surrogate"
    ABR_LAB = "Abraham's measured values"
    CAND = [
        ("%s for %s%s" % (LIT_LAB, _who, " — adopted" if on_lit else ""),
         LIT),
        ("%s for %s%s" % (ABR_LAB, _who, " — adopted" if on_abr else ""),
         ABR3),
        ("Abraham's three rescaled onto Chiu (+%.3f log)" % mean_off,
         dict(adopted, **{c: ABR[c] * 10 ** mean_off for c in swapped})),
        ("Abraham throughout — one scale, no step",
         dict(adopted, **{c: ABR[c] for c in FIT if c in ABR})),
        ("flat %.0f mL/kg — no pattern at all" % st.mean(adopted.values()),
         {c: st.mean(adopted.values()) for c in FIT}),
        # Same pattern, every value tripled: the cancellation, shown.
        ("adopted × 3 — a pure rescale of the adopted set",
         {c: 3 * adopted[c] for c in FIT}),
    ]
    w("| $V_d$ set | $\\hat T$ | median | worst | $T_i$ span | $\\sigma$ | "
      "95% interval |")
    w("|---|---|---|---|---|---|---|")
    res = []
    for lab, vd in CAND:
        s = score(vd)
        res.append((lab, s))
        em = "**" if lab.endswith("— adopted") else ""
        w("| %s%s%s | %.4f | %s%.2f×%s | %.2f× | %.0f× | %.4f | ×/÷ %.1f |"
          % (em, lab, em, s["That"], em, s["med"], em, s["worst"],
             s["span"], s["sigma"], s["k95"]))
    w("")

    lit, abr3, resc, allab, flat, x3 = [r[1] for r in res]
    cur = lit if on_lit else abr3
    other = abr3 if on_lit else lit
    w("**Three things this settles, and one it does not.**\n")
    w("1. **A constant factor cancels, as it must.** Tripling every "
      "adopted volume moves $\\hat T$ from %.4f to %.4f — exactly %.1f× — "
      "and leaves the median, the worst case, the $T_i$ span and the "
      "interval identical to %d decimal places, because $V_d$ sits in both "
      "the prediction and $\\hat T$. Only the compound-to-compound "
      "*pattern* can move a score, which is why the flat set below scores "
      "like a pattern-free input rather than like a wrong one.\n"
      % (cur["That"], x3["That"], x3["That"] / cur["That"],
         4 if abs(x3["med"] - cur["med"]) < 5e-5 else 2))
    w("2. **Rescaling Abraham onto Chiu does not rescue the set, it hurts "
      "it** — median %.2f× against %.2f×, interval ×/÷ %.1f against "
      "×/÷ %.1f. The earlier hand-written section predicted the opposite: "
      "that the raw mix scored well only because of the scale step, and "
      "that removing the step would erase the gain. On the current fitted "
      "set the step is not where the performance comes from.\n"
      % (resc["med"], cur["med"], resc["k95"], cur["k95"]))
    w("3. **One scale throughout is the worst option of all** (median "
      "%.2f×, interval ×/÷ %.1f). Abraham's series spans only %.1f-fold "
      "across these compounds against Chiu's %.1f-fold, so it carries "
      "almost no shape and scores like the flat set. Consistency of scale "
      "is not the thing worth having; information is.\n"
      % (allab["med"], allab["k95"],
         max(ABR[c] for c in FIT if c in ABR)
         / min(ABR[c] for c in FIT if c in ABR),
         max(chiu.values()) / min(chiu.values())))
    def _dir(a, b, lower_better=True):
        """Describe moving from a (pre-session) to b (adopted)."""
        if abs(b - a) < 0.02:
            return "unchanged"
        worse = (b > a) if lower_better else (b < a)
        return "%s, %.2f to %.2f" % ("worse" if worse else "better", a, b)
    w("4. **The adopted choice rests on provenance, not on score.** "
      "Moving %s to %s leaves the median %s, the worst case %s and the "
      "interval %s — so the adopted set is %s on score, by a margin too "
      "small to decide anything. What decides it is provenance, and the "
      "standard this document applies elsewhere: every other row in the "
      "adopted set comes from a population or whole-animal "
      "pharmacokinetic study, and Abraham's series is one 67-year-old "
      "man. A class default is borrowed from a different compound, which "
      "is a known and bounded error; a single subject is an unknown one. "
      "No population-based compound-specific human $V_d$ exists for %s to "
      "avoid the choice — Gasiorowski's blood-donor series reaches only "
      "PFOA, PFOS and PFHxS, and EPA's Table B26 assigns rather than "
      "measures.\n"
      % (ABR_LAB if on_lit else LIT_LAB,
         LIT_LAB if on_lit else ABR_LAB,
         _dir(other["med"], cur["med"]),
         _dir(other["worst"], cur["worst"]),
         _dir(other["k95"], cur["k95"]),
         "the better of the two" if cur["med"] <= other["med"]
         else "the weaker of the two",
         ", ".join(sorted(swapped))))

    # ---- 4. why Chiu cannot simply be extended --------------------------
    w("## Why Chiu's own method cannot supply the missing three\n")
    w("Chiu fits multi-year serum decline in drinking-water cohorts "
      "sampled roughly annually. Over one year the short-chain compounds "
      "are gone:\n")
    w("| PFAS | $t_{1/2}$ | decline in 1 year |")
    w("|---|---|---|")
    for c in sorted(FIT, key=t_half):
        dec = 1 - 0.5 ** (365.25 / t_half(c))
        w("| %s | %.0f d | %.1f%% |" % (c, t_half(c), 100 * dec))
    w("")
    short = [c for c in FIT if 1 - 0.5 ** (365.25 / t_half(c)) > 0.95]
    w("For %s there is no decline curve left to fit, so the gap is a "
      "property of the method rather than an oversight. The only cohorts "
      "reporting these at all are occupational studies with roughly "
      "five-month follow-up, a different design.\n" % ", ".join(short))

    # ---- 5. what V_d can buy --------------------------------------------
    w("> **What $V_d$ can and cannot buy.** Across every candidate above "
      "the median moves %.2f× to %.2f× and the interval ×/÷ %.1f to "
      "×/÷ %.1f. That is the whole range available from this input, and "
      "the ceiling is set by the cancellation rather than by finding "
      "better numbers. For PFOA and PFOS it is further out of half the "
      "model already, since a selected clearance is published for them "
      "and $V_d$ then drops out of $T_i$ entirely.\n"
      % (min(r[1]["med"] for r in res), max(r[1]["med"] for r in res),
         min(r[1]["k95"] for r in res), max(r[1]["k95"] for r in res)))

    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text("\n".join(L) + "\n")
    print("wrote %s  (%d lines)" % (OUT.name, len(L)))


if __name__ == "__main__":
    main()
