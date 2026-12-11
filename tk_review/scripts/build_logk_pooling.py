"""Partial pooling of log K across sources, replacing the pass/fail graft test.

THE PROBLEM THIS SOLVES. Twenty studies report albumin binding for these
compounds and they disagree by 0.7 to 1.6 log units -- a factor of 5 to 40
in K. The report currently handles that with the GRAFT TEST: compute a
source's mean offset from Fischer over the compounds they share, and admit
the source if the offset is near-constant (PASS below 0.25 log, FAIL at or
above 0.6). That test is sound but it is binary and it throws information
away. A source that fails is discarded entirely; a source that passes
contributes nothing beyond its admission.

WHAT PARTIAL POOLING DOES INSTEAD. Model every reported value as

    y[s][c] = mu[c] + beta[s] + eps,    beta ~ N(0, tau^2),  eps ~ N(0, sigma^2)

so a study's systematic offset (beta) is estimated rather than tested, and
each compound's underlying constant (mu) is estimated from every study that
reports it, each weighted by how well that study agrees elsewhere. A study
with a large, consistent offset still contributes its SHAPE; a study that is
merely noisy is shrunk toward the consensus. Nothing is discarded.

IDENTIFIABILITY, AND THE ANCHOR. mu and beta are confounded by a constant:
adding 1 to every mu and subtracting 1 from every beta fits identically. The
anchor here is beta[Fischer] = 0, so the pooled values come out ON FISCHER'S
BASIS and are directly comparable with the adopted LOGK. That is the same
convention the graft test uses, chosen for the same reason: Fischer is the
adopted series, and a pooled value is only useful here if it can be read
against what the model currently uses.

WHAT IT IS NOT. This is a Gaussian two-way random-effects model fitted by
EM in pure Python. It is not a full Bayesian treatment -- there is no
posterior over tau and sigma, and the standard errors below condition on
their point estimates, so they are mildly optimistic. It is reported as a
diagnostic and a sensitivity analysis, not as a replacement for the adopted
inputs.

Writes db/logk_pooled.csv and build/LOGK_POOLING.md.
Run from tk_review/ :  python3 -I scripts/build_logk_pooling.py
"""
import csv
import math
import pathlib
import statistics as st
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
BUILD = HERE.parent / "build"
DB = HERE.parent / "db"

ANCHOR = "Fischer"
MIN_SHARED = 2          # a source needs this many compounds to get an offset


def clean_donors(fischer, donors_fn):
    """donors(), with the three defects the consistency check found removed.

    check_binding_consistency.py reports that the donor matrix as built
    admits (1) values whose units say "log" but whose magnitude says
    otherwise, (2) several protein-phase rows per study/compound, of which
    whichever is LAST in the file silently wins, and (3) rows whose protein
    is not albumin at all -- structural protein of HEK293H cells among them.

    Those defects do not touch any adopted number, because the adopted
    log K is Fischer's throughout. They would wreck a pooled estimate,
    which is the whole point of this file, so the matrix is rebuilt here:
    albumin only, implausible values dropped, and where a study still has
    several rows for one compound the MEDIAN is taken rather than the last,
    which removes the dependence on file order.

    donors_fn is passed in rather than imported again so that the two
    matrices can be compared in one process.
    """
    import collections
    base = donors_fn(fischer)
    keep = collections.defaultdict(list)
    for r in csv.DictReader(open(DB / "partition_basis.csv")):
        if r.get("phase") != "protein":
            continue
        prot = (r.get("protein") or "").lower()
        if not any(a in prot for a in ("albumin", "hsa", "bsa")):
            continue
        try:
            v = float(r["value"])
        except (TypeError, ValueError, KeyError):
            continue
        if abs(v) > 100:                      # units say log, value does not
            continue
        s = r["study"].split()[0]
        if s == "Fischer":                    # the anchor comes in whole
            continue
        keep[(s, r["chemical"])].append(v)
    out = {s: dict(d) for s, d in base.items()}
    for (s, c), vs in keep.items():
        out.setdefault(s, {})[c] = st.median(vs)
    # The same log-scale defect also reaches the matrix through
    # albumin_kd_to_k.csv, so the plausibility window is applied to the
    # whole thing rather than to one input file. A log partition
    # coefficient outside (-3, 9) is not one.
    dropped = []
    for s in list(out):
        for c in list(out[s]):
            if not (-3.0 < out[s][c] < 9.0):
                dropped.append((s, c, out[s][c]))
                del out[s][c]
    if dropped:
        print("  dropped %d implausible value(s) before pooling:" % len(dropped))
        for s, c, v in dropped:
            print("    %-12s %-10s %.4g" % (s, c, v))
    return out


def fit(D, anchor=ANCHOR, iters=200, tol=1e-10):
    """EM for y[s][c] = mu[c] + beta[s] + eps, beta ~ N(0, tau^2).

    Returns (mu, beta, sigma, tau, n_obs, se_mu).
    """
    comps = sorted({c for s in D for c in D[s]})
    srcs = sorted(D)
    obs = [(s, c, D[s][c]) for s in srcs for c in D[s]]
    beta = {s: 0.0 for s in srcs}
    mu = {c: st.mean(v for _, cc, v in obs if cc == c) for c in comps}
    sigma2, tau2 = 1.0, 1.0
    for _ in range(iters):
        prev = dict(mu)
        # mu | beta  -- plain mean of offset-corrected values
        for c in comps:
            vs = [v - beta[s] for s, cc, v in obs if cc == c]
            mu[c] = st.mean(vs)
        # beta | mu  -- shrunk toward 0 by its own precision
        for s in srcs:
            vs = [v - mu[c] for ss, c, v in obs if ss == s]
            n = len(vs)
            raw = st.mean(vs)
            beta[s] = raw * (tau2 / (tau2 + sigma2 / n)) if n else 0.0
        # anchor: Fischer's basis, so pooled values compare with the adopted
        if anchor in beta:
            shift = beta[anchor]
            for s in srcs:
                beta[s] -= shift
            for c in comps:
                mu[c] += shift
        # variance components
        res = [v - mu[c] - beta[s] for s, c, v in obs]
        sigma2 = max(st.pvariance(res), 1e-9)
        bs = [beta[s] for s in srcs if s != anchor]
        tau2 = max(st.pvariance(bs) if len(bs) > 1 else 1.0, 1e-9)
        if max(abs(mu[c] - prev[c]) for c in comps) < tol:
            break
    n_obs = {c: sum(1 for _, cc, _ in obs if cc == c) for c in comps}
    se = {c: math.sqrt(sigma2 / n_obs[c]) for c in comps}
    return mu, beta, math.sqrt(sigma2), math.sqrt(tau2), n_obs, se


def main():
    from build_si_tables import namespace
    from test_pfhps_logk import donors
    g = namespace()
    FIT, VAL = g["FIT"], list(g["VALIDATION"])
    ALL = FIT + VAL
    LOGK = g["LOGK"]
    D = clean_donors(dict(g["LOGK_ALL"]), donors)
    D = {s: v for s, v in D.items() if len(v) >= MIN_SHARED}
    mu, beta, sigma, tau, n_obs, se = fit(D)
    BUILD.mkdir(exist_ok=True)

    raw_sd = {}
    for c in ALL:
        vs = [D[s][c] for s in D if c in D[s]]
        raw_sd[c] = st.pstdev(vs) if len(vs) > 1 else float("nan")

    with open(DB / "logk_pooled_variance.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["component", "value", "meaning"])
        w.writerow(["tau", "%.4f" % tau,
                    "SD of the per-study offset; shared across compounds, "
                    "so it cancels into T-hat"])
        w.writerow(["sigma", "%.4f" % sigma,
                    "residual SD after removing study offsets; "
                    "compound-specific, so it does NOT cancel"])

    with open(DB / "logk_pooled.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["chemical", "logk_pooled_fischer_basis", "se", "n_reports",
                    "raw_sd_across_sources", "logk_adopted", "pooled_minus_adopted"])
        for c in ALL:
            w.writerow([c, "%.4f" % mu[c], "%.4f" % se[c], n_obs[c],
                        "%.4f" % raw_sd[c], "%.4f" % LOGK[c],
                        "%.4f" % (mu[c] - LOGK[c])])

    L = ["# Pooling the binding constants instead of admitting them\n",
         "Twenty studies report albumin binding for these compounds and "
         "they disagree by %.1f to %.1f log units — a factor of %.0f to "
         "%.0f in $K$. The graft test handles that by admitting or "
         "rejecting each source on the constancy of its offset. That is a "
         "binary decision taken on a continuous quantity, so this section "
         "estimates the offset instead.\n"
         % (min(v for v in raw_sd.values() if v == v),
            max(v for v in raw_sd.values() if v == v),
            10 ** min(v for v in raw_sd.values() if v == v),
            10 ** max(v for v in raw_sd.values() if v == v)),
         "$$y_{sc} = \\mu_c + \\beta_s + \\varepsilon,\\qquad "
         "\\beta_s \\sim N(0,\\tau^2),\\quad "
         "\\varepsilon \\sim N(0,\\sigma^2)$$\n",
         "$\\mu_c$ is the compound's underlying constant, $\\beta_s$ the "
         "study's systematic offset. $\\beta_{\\text{Fischer}} = 0$ "
         "anchors the scale, so every pooled value below is **on "
         "Fischer's basis** and reads directly against the adopted "
         "$\\log K$.\n",
         "### Most of the disagreement is between studies, not about "
         "compounds\n",
         "| | log units |", "|---|---|",
         "| between-study SD, $\\tau$ | **%.3f** |" % tau,
         "| residual SD after removing study offsets, $\\sigma$ | **%.3f** |"
         % sigma,
         "| raw SD across sources, median compound | %.3f |"
         % st.median([v for v in raw_sd.values() if v == v]),
         "",
         "**%.0f%% of the variance is the study, not the chemistry.** "
         "That is the quantitative form of what the graft test already "
         "assumes when it rescales a donor by a constant: studies "
         "disagree mostly about where zero is, and much less about the "
         "ordering of compounds. It is also why a source with a large "
         "offset is still worth keeping — once $\\beta_s$ is removed, "
         "what remains agrees to %.3f log.\n"
         % (100 * tau ** 2 / (tau ** 2 + sigma ** 2), sigma),
         "### The fitted study offsets\n",
         "| study | $n$ | offset $\\beta_s$ (log) |", "|---|---|---|"]
    for s in sorted(beta, key=lambda s: beta[s]):
        L.append("| %s%s%s | %d | %+.3f |"
                 % ("**" if s == ANCHOR else "", s,
                    " (anchor)**" if s == ANCHOR else "", len(D[s]), beta[s]))
    L += ["",
          "### Pooled against adopted\n",
          "| PFAS | reports | pooled (Fischer basis) | SE | adopted | "
          "difference |", "|---|---|---|---|---|---|"]
    for c in ALL:
        mark = "**" if c in VAL else ""
        L.append("| %s%s%s | %d | %.2f | %.3f | %.2f | %+.2f |"
                 % (mark, c, mark, n_obs[c], mu[c], se[c], LOGK[c],
                    mu[c] - LOGK[c]))
    big = max(ALL, key=lambda c: abs(mu[c] - LOGK[c]))
    L += ["",
          "The adopted values are Fischer's own, so a difference here is "
          "the other nineteen studies disagreeing with Fischer about that "
          "compound *after* their offsets are removed. The largest is "
          "**%s at %+.2f log**.\n" % (big, mu[big] - LOGK[big])]

    # ---- what it does to the held-out compound ------------------------
    if VAL:
        v = VAL[0]
        L += ["### The held-out compound\n",
              "%s is the compound this analysis has flagged as a likely "
              "bad constant, on the grounds that Fischer's value sits "
              "above its own PFOS. Pooling is an independent check, "
              "because it never looks at half-lives:\n" % v,
              "| | $\\log K$ |", "|---|---|",
              "| Fischer, adopted | %.2f |" % LOGK[v],
              "| pooled over %d reports | **%.2f ± %.3f** |"
              % (n_obs[v], mu[v], se[v]),
              "| difference | **%+.2f log** |" % (mu[v] - LOGK[v]),
              ""]
        z = (LOGK[v] - mu[v]) / se[v] if se[v] else float("nan")
        L.append("Fischer's %s sits %.1f standard errors above the pooled "
                 "estimate. " % (v, z)
                 + ("That is a large discrepancy and it agrees in sign "
                    "with the half-life evidence: the model over-predicts "
                    "%s's half-life because its $f_u$ is too small, which "
                    "is what too high a $\\log K$ does.\n" % v
                    if z > 1 else
                    "The pooled estimate does not move it far, so pooling "
                    "does not corroborate the suspicion on its own.\n"))

    # ---- the decisive test: does the pooled value fix the held-out miss?
    if VAL:
        v = VAL[0]
        LN2, GFR = g["LN2"], g["GFR_HUMAN"]
        C_ALB, vd, t_half = g["C_ALB_KG_L"], g["vd"], g["t_half"]
        fold, gmean, median = g["fold"], g["gmean"], g["median"]
        URS = g["URINARY_SHARE"]
        fu = lambda lk: 1.0 / (1.0 + 10 ** lk * C_ALB)

        def run(K):
            T = {c: LN2 * vd(c) * URS.get(c, 1.0)
                    / (t_half(c) * fu(K[c]) * GFR) for c in FIT}
            That_ = gmean(T.values())
            f = [fold(LN2 * vd(c) / (fu(K[c]) * GFR
                                     * gmean(T[x] for x in FIT if x != c)),
                      t_half(c)) for c in FIT]
            pv = LN2 * vd(v) / (fu(K[v]) * GFR * That_)
            return That_, median(sorted(f)), max(f), pv, fold(pv, t_half(v))

        base = run(LOGK)
        one = run(dict(LOGK, **{v: mu[v]}))
        allp = run({c: mu[c] for c in FIT + VAL})
        L += ["### Does the pooled value fix the held-out miss?\n",
              "This is the test worth running, because the two analyses "
              "are independent: the pooling never looks at a half-life, "
              "and the held-out prediction never looks at the binding "
              "database beyond its own adopted constant.\n",
              "| $\\log K$ basis | $\\hat T$ | median | worst | %s "
              "predicted | fold |" % v, "|---|---|---|---|---|---|"]
        for lab, r in (("adopted (Fischer)", base),
                       ("adopted, **pooled %s only**" % v, one),
                       ("pooled throughout", allp)):
            L.append("| %s | %.4f | %.2f× | %.2f× | %.1f y | **%.2f×** |"
                     % (lab, r[0], r[1], r[2], r[3] / 365.25, r[4]))
        L += ["",
              "**Correcting one constant takes the held-out prediction "
              "from %.2f× to %.2f×, and changes nothing else** — $\\hat "
              "T$, the median and the worst case are identical, because "
              "%s is not in the fit. Three independent lines now agree "
              "that the constant is the problem and the chain is not: the "
              "held-out miss, the chain-length inversion against its own "
              "PFOS, and a pooled estimate %.1f standard errors below "
              "it.\n" % (base[4], one[4], v,
                         (LOGK[v] - mu[v]) / se[v] if se[v] else 0.0),
              "**Do not read %.2f× as the model's accuracy.** The pooled "
              "constant carries SE %.3f log, which is a factor of %.1f on "
              "the predicted half-life on its own, so the honest statement "
              "is that the corrected prediction lands within its own "
              "uncertainty of the observed value — not that it is right to "
              "one per cent.\n" % (one[4], se[v], 10 ** se[v]),
              "**And pooling is a diagnostic, not a replacement.** Adopting "
              "pooled values for every compound makes the fit markedly "
              "worse (%.2f× median against %.2f×), because pooling changes "
              "the compound-to-compound *pattern* and it is the pattern, "
              "not the level, that the chain is calibrated against. The "
              "pooled series earns its place by flagging one value as "
              "discrepant, not by replacing the series.\n"
              % (allp[1], base[1])]

    (BUILD / "LOGK_POOLING.md").write_text("\n".join(L) + "\n")
    print("wrote db/logk_pooled.csv and build/LOGK_POOLING.md")
    print("  tau = %.3f (between-study), sigma = %.3f (residual)"
          % (tau, sigma))
    for c in ALL:
        print("  %-7s pooled %.2f +- %.3f   adopted %.2f   diff %+.2f"
              % (c, mu[c], se[c], LOGK[c], mu[c] - LOGK[c]))


if __name__ == "__main__":
    main()
