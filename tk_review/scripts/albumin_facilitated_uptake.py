"""Why in-vitro transporter clearances cannot predict the tubular term T.

M4 found that the secretion/reabsorption balance carries no signal about
T_i. The obvious objection is that the assays are wrong: OAT1/OAT3 uptake of
highly protein-bound anions is measured without albumin, and albumin is known
to amplify it. This script tests that objection and finds something worse.

Three steps.

  1. The albumin effect is ASYMMETRIC between the two legs. OAT1 and OAT3 are
     basolateral: in vivo they face plasma at 4% albumin. OAT4 and URAT1 are
     apical: they face glomerular filtrate, which is essentially albumin-free.
     So the correction applies to the secretory leg only, which biases the
     balance in one direction.

  2. The amplification scales with binding, so it can be extrapolated. Tan et
     al. (2024) measured it for eight substrates at constant unbound
     concentration, which is the design that makes the effect real rather
     than an artefact of free-drug depletion.

  3. Applying it does not rescue M4, and the corrected numbers contradict the
     in-vivo mass balance outright. That contradiction points at the actual
     problem, which is that every clearance in the database is a half-reaction.

Run from tk_review/ :  python3 -I scripts/albumin_facilitated_uptake.py
"""
import collections
import csv
import math
import pathlib
import statistics as st
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT = HERE.parent / "build" / "ALBUMIN_UPTAKE.md"

# Tan et al. 2024, Mol Pharm 21:4604, PMID 39166754, Tables 1 and 2.
# f_u in the incubation at 4% HSA against the fold increase in CLint,u,active.
# 4% HSA is physiological albumin, so f_u,inc-4% is comparable to plasma f_u.
TAN = {
    "OAT1": [(0.0020, 122.0), (0.029, 43.2), (0.079, 3.46), (0.977, 1.05)],
    "OAT3": [(0.0020, 28.1), (0.029, 12.8), (0.038, 21.1), (0.096, 10.0),
             (0.079, 3.85), (0.180, 2.68), (0.983, 0.95)],
}
# Filtrate albumin: filtered load ~3 g/day over a GFR of ~180 L/day.
FILT_ALB_G_L, PLASMA_ALB_G_L = 3.0 / 180.0, 40.0


def loglinfit(pts):
    xs = [math.log10(f) for f, _ in pts]
    ys = [math.log10(r) for _, r in pts]
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    b = (sum((x - mx) * (y - my) for x, y in zip(xs, ys))
         / sum((x - mx) ** 2 for x in xs))
    a = my - b * mx
    ss = sum((y - (a + b * x)) ** 2 for x, y in zip(xs, ys))
    tt = sum((y - my) ** 2 for y in ys)
    return a, b, 1 - ss / tt


def pearson(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    sy = math.sqrt(sum((y - my) ** 2 for y in ys))
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / (sx * sy)


def main():
    from build_si_tables import namespace
    g = namespace()
    LN2, GFR = g["LN2"], g["GFR_HUMAN"]
    vd, fu, t_half, FIT = g["vd"], g["fu_binding"], g["t_half"], g["FIT"]
    gmean, US, _nC = g["gmean"], dict(g["URINARY_SHARE"]), g["_nC"]
    T = {c: LN2 * vd(c) / t_half(c) * US.get(c, 1.0) / (fu(c) * GFR)
         for c in FIT}
    That = gmean(T.values())

    rows = [r for r in csv.DictReader(
        open(HERE.parent / "db" / "transporter_clearance_stage3.csv"))
        if "human" in (r["species"] or "").lower() and r["clint_uL_min_mg"]]
    per = collections.defaultdict(list)
    for r in rows:
        try:
            per[(r["chemical"], r["transporter"])].append(
                float(r["clint_uL_min_mg"]))
        except ValueError:
            pass

    L = []
    w = L.append
    w("# Albumin-facilitated uptake, and why M4 could not have worked\n")

    # ---- 1. the asymmetry ------------------------------------------------
    w("\n## 1. The correction applies to one leg only\n")
    w("| transporter | membrane | faces in vivo | albumin there | effect |")
    w("|---|---|---|---|---|")
    w("| OAT1, OAT3 | basolateral | plasma | %.0f g/L (4%%) | amplified |"
      % PLASMA_ALB_G_L)
    pct = lambda gl: gl / 10.0          # g/L -> % w/v
    w("| OAT4, URAT1 | apical | glomerular filtrate | %.3f g/L (%.4f%%) | "
      "none |" % (FILT_ALB_G_L, pct(FILT_ALB_G_L)))
    w("\nA filtered albumin load of about 3 g/day over a GFR of 180 L/day "
      "leaves roughly %.0f mg/L in the filtrate, which is %.0f-fold below "
      "plasma. Tan et al. saw large amplification already at 1%% HSA, so "
      "%.4f%% is far below anything that would matter. The apical "
      "assays are therefore measured under approximately the right "
      "conditions and the basolateral ones are not, which means the "
      "measured balance is biased against secretion by a compound-specific "
      "factor.\n"
      % (FILT_ALB_G_L * 1000, PLASMA_ALB_G_L / FILT_ALB_G_L,
         pct(FILT_ALB_G_L)))

    # ---- 2. the amplification law ----------------------------------------
    w("\n## 2. The amplification scales with binding\n")
    w("Tan et al. (2024) held the unbound concentration constant between "
      "the albumin-free and 4% HSA phases, which is what separates a real "
      "facilitation effect from free-drug depletion. Fitting "
      "$\\log_{10} R = a + b\\log_{10} f_u$ to their Tables 1 and 2:\n")
    w("| transporter | *n* substrates | *a* | *b* | $R^2$ |")
    w("|---|---|---|---|---|")
    P = {}
    for t, pts in TAN.items():
        a, b, r2 = loglinfit(pts)
        P[t] = (a, b)
        w("| %s | %d | %+.3f | **%+.3f** | %.3f |" % (t, len(pts), a, b, r2))
    w("\nThe exponent is close to $-1$ for OAT1, i.e. the amplification "
      "very nearly cancels the binding: a compound bound ten times more "
      "tightly is taken up roughly ten times better than its unbound "
      "concentration alone would predict. Extrapolating to the fitted "
      "compounds:\n")
    w("| PFAS | $f_u$ | $R$ OAT1 | $R$ OAT3 | $f_u$ vs olmesartan |")
    w("|---|---|---|---|---|")
    for c in FIT:
        f = fu(c)
        w("| %s | %.5f | %.0f | %.0f | %.2f× |"
          % (c, f, 10 ** (P["OAT1"][0] + P["OAT1"][1] * math.log10(f)),
             10 ** (P["OAT3"][0] + P["OAT3"][1] * math.log10(f)), 0.0020 / f))
    nmore = sum(1 for c in FIT if fu(c) < 0.0020)
    w("\nOlmesartan, the most highly bound substrate Tan tested, has "
      "$f_u$ = 0.0020. %d of the %d fitted compounds are more tightly bound "
      "than that, so this is extrapolation, by up to %.1f-fold in $f_u$.\n"
      % (nmore, len(FIT), 0.0020 / min(fu(c) for c in FIT)))

    # ---- 3. does it rescue M4 --------------------------------------------
    w("\n## 3. It does not rescue M4\n")
    have = [c for c in FIT if (c, "OAT4") in per
            and ((c, "OAT1") in per or (c, "OAT3") in per)]
    raw, corr, invfu, Ti, nc = [], [], [], [], []
    w("| PFAS | OAT1 | OAT3 | OAT4 | studies | raw balance | corrected |")
    w("|---|---|---|---|---|---|---|")
    for c in have:
        o1, o3 = per.get((c, "OAT1"), []), per.get((c, "OAT3"), [])
        re = per[(c, "OAT4")]
        m1 = st.mean(o1) if o1 else 0.0
        m3 = st.mean(o3) if o3 else 0.0
        mre = st.mean(re)
        f = fu(c)
        r1 = 10 ** (P["OAT1"][0] + P["OAT1"][1] * math.log10(f))
        r3 = 10 ** (P["OAT3"][0] + P["OAT3"][1] * math.log10(f))
        b_raw, b_cor = (m1 + m3) / mre, (m1 * r1 + m3 * r3) / mre
        w("| %s | %s | %s | %.1f | %d/%d/%d | %.3f | **%.1f** |"
          % (c, "%.1f" % m1 if o1 else "—", "%.1f" % m3 if o3 else "—",
             mre, len(o1), len(o3), len(re), b_raw, b_cor))
        raw.append(math.log10(b_raw)); corr.append(math.log10(b_cor))
        invfu.append(math.log10(1 / f)); Ti.append(math.log10(T[c]))
        nc.append(float(_nC(c)))
    w("\n*Means within each transporter, then summed across transporters. "
      "Only PFHpA and PFOA have both OAT1 and OAT3; the secretory leg is a "
      "single transporter for the other three.*\n")
    w("| descriptor | *r* with $\\log T_i$ |")
    w("|---|---|")
    w("| raw balance | %+.3f |" % pearson(raw, Ti))
    w("| albumin-corrected balance | %+.3f |" % pearson(corr, Ti))
    w("| $\\log(1/f_u)$ alone | %+.3f |" % pearson(invfu, Ti))
    w("| chain length | **%+.3f** |" % pearson(nc, Ti))
    w("\nThe correction moves the correlation from %+.3f to %+.3f, still "
      "nowhere near chain length. It is also not smuggling the binding term "
      "back in, which was the obvious worry: the corrected balance "
      "correlates with $\\log(1/f_u)$ at only %+.3f, because over these "
      "five compounds the amplification spans %.1f-fold while the raw "
      "balance spans %.1f-fold, so $f_u$ does not dominate the descriptor.\n"
      % (pearson(raw, Ti), pearson(corr, Ti), pearson(corr, invfu),
         max(10 ** (P["OAT1"][0] + P["OAT1"][1] * math.log10(fu(c)))
             for c in have)
         / min(10 ** (P["OAT1"][0] + P["OAT1"][1] * math.log10(fu(c)))
               for c in have),
         max(10 ** x for x in raw) / min(10 ** x for x in raw)))

    # ---- 4. the contradiction --------------------------------------------
    w("\n## 4. The corrected numbers contradict the in-vivo mass balance\n")
    w("Corrected, every one of these compounds is net **secretory** by a "
      "factor of %.0f to %.0f. The fitted $\\hat T$ = %.4f says the tubule "
      "is net **reabsorptive**, recovering %.0f%% of the filtered load. "
      "Both cannot be true, and the gap is three to four orders of "
      "magnitude rather than a calibration offset.\n"
      % (min(10 ** x for x in corr), max(10 ** x for x in corr), That,
         100 * (1 - That)))

    w("\n## 5. What is actually wrong: every clearance is a half-reaction\n")
    w("`db/transporter_localisation.csv` labels the steps, and the labels "
      "are the answer:\n")
    w("| direction | step 1 | step 2 | step 2 measured for PFAS? |")
    w("|---|---|---|---|")
    w("| secretion | OAT1, OAT3 (basolateral uptake) | P-gp, BCRP, MRP2 "
      "(apical efflux) | only in inside-out vesicles, unscaled |")
    w("| reabsorption | OAT4, URAT1 (apical uptake) | OST$\\alpha/\\beta$ "
      "(basolateral efflux) | no, and disputed for PFAS |")
    w("\nUptake into the proximal tubule cell is not secretion. A compound "
      "taken up across the basolateral membrane and not effluxed across the "
      "apical membrane simply returns to blood, so a basolateral uptake "
      "clearance is an upper bound on secretion and not an estimate of it. "
      "The same holds in reverse for OAT4: apical uptake is not "
      "reabsorption until the compound leaves the cell basolaterally. Every "
      "clearance M4 used measures one half of a two-step process, and for "
      "PFAS the completing step is either unmeasured or measured in a "
      "system (inside-out membrane vesicles) that cannot be combined with "
      "the cell-based uptake numbers.\n")
    w("So M4's failure is not a failure of the balance idea and not "
      "something the albumin correction can fix. It is that the database "
      "contains no estimate of either completing step, and the half-reaction "
      "that is measured is the one less likely to be rate-limiting. Adding "
      "more uptake measurements will not change this; what would is an "
      "apical efflux clearance for PFAS in the same system and scaling as "
      "the uptake data.\n")

    OUT.write_text("\n".join(L) + "\n")
    print("\n".join(L))
    print("\nwrote %s" % OUT.relative_to(HERE.parent))


if __name__ == "__main__":
    main()
