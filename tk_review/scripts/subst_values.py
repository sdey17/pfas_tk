"""Keep numbers that live inside sentences from going stale.

A generated block fixes a table. It cannot fix an abstract, where the
numbers are woven into prose: "improved the median fold error from 4.2x to
2.3x" is a sentence, not a table, and that sentence in the manuscript was
two fitted compounds out of date.

So prose numbers are marked in place:

    the median fold error from <!--v:QS1_median-->3.90×<!--/v--> to
    <!--v:QK1_median-->2.03×<!--/v-->

This script replaces whatever sits between each pair of markers with the
current value. It is idempotent -- the markers survive, so the next build
substitutes again -- and the text stays readable and editable where it is,
with no separate source file to remember to edit.

The markers are HTML comments, so pandoc drops them from the PDF.

An unknown key is an error, not a silent skip: a typo in a marker would
otherwise freeze a number forever, which is the failure this exists to
prevent. Run it after assemble_report.py so generated blocks are current;
spans inside a generated block are left alone, since that block is
rewritten from scratch anyway.

Run from tk_review/ :  python3 -I scripts/subst_values.py
"""
import math
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
TARGETS = [HERE.parent / "report" / "PAPER_ALBUMIN_DRAFT.md",
           HERE.parent / "report" / "ALBUMIN_TK_TWO_MODELS.md"]

SPAN = re.compile(r"(<!--v:([A-Za-z0-9_]+)-->)(.*?)(<!--/v-->)", re.S)


def values(g):
    """Every named quantity the prose is allowed to quote."""
    from build_si_tables import sigma_logT
    from tdist import t_crit
    FIT, SCORES = g["FIT"], g["SCORES"]
    median, gmean, fold = g["median"], g["gmean"], g["fold"]
    tubular, fu_binding = g["tubular"], g["fu_binding"]
    vd, t_half = g["vd"], g["t_half"]
    GFR, LN2 = g["GFR_HUMAN"], g["LN2"]
    n = len(FIT)
    Ti = {c: tubular(c, fu_binding) for c in FIT}
    That = gmean(Ti.values())
    sigma, _ = sigma_logT(g)
    se = sigma / math.sqrt(n)
    tq = t_crit(n - 1)

    v = {}
    for m, lst in SCORES.items():
        v["%s_median" % m] = "%.2f×" % median(sorted(lst))
        v["%s_worst" % m] = "%.2f×" % max(lst)
        v["%s_n" % m] = "%d" % len(lst)
    v["n_fit"] = "%d" % n
    v["n_fit_word"] = {7: "seven", 8: "eight", 9: "nine", 10: "ten",
                       11: "eleven", 12: "twelve"}.get(n, str(n))
    v["fit_list"] = ", ".join(FIT)
    v["That"] = "%.4f" % That
    v["That_2dp"] = "%.2f" % That
    v["reabsorbed_pct"] = "%.0f%%" % (100 * (1 - That))
    v["sigma"] = "%.4f" % sigma
    v["sigma_3dp"] = "%.3f" % sigma
    v["se_That"] = "%.4f" % se
    v["t_quantile"] = "%.3f" % tq
    v["That_ci"] = ("%.3f–%.3f" % (That * 10 ** (-tq * se),
                                   That * 10 ** (tq * se)))
    v["pred_interval"] = "×/÷ %.1f" % g["K95"]
    v["K95"] = "%.1f" % g["K95"]

    # --- the outer bound, computed rather than typed -----------------------
    # The published interval propagates only the between-compound scatter in
    # T. Binding-measurement uncertainty is a second, comparable term. Both
    # legs were hand-typed in the prose (7.5 and 15, from a nine-compound
    # fit) and went stale the moment the fitted set changed; they are
    # computed here so a change of target propagates into every sentence
    # that quotes an interval.
    import statistics as _st
    import build_source_choice as _bsc
    import build_pooling_and_database as _pdb
    _rows = [(r["study"], r["PFAS"], r[_bsc.LCOL])
             for _, r in _bsc.load()[1].iterrows() if r["PFAS"] in _bsc.SCOPE]
    _sdk = math.sqrt(_st.pvariance(_pdb.decompose(_rows)[3]))
    _GOOD = {"Fischer 2024", "Chen 2025", "Li 2021"}
    _sdg = math.sqrt(_st.pvariance(
        _pdb.decompose([r for r in _rows if r[0] in _GOOD])[3]))
    _iv = lambda sd: 10 ** (tq * sd * math.sqrt(1.0 + 1.0 / n))
    v["sigma_logK"] = "%.3f" % _sdk
    v["sigma_logK_three"] = "%.3f" % _sdg
    v["K95_total"] = "%.1f" % _iv(math.sqrt(sigma ** 2 + _sdk ** 2))
    v["K95_total_three"] = "%.1f" % _iv(math.sqrt(sigma ** 2 + _sdg ** 2))
    v["n_logk_rows"] = "%d" % len(_rows)
    # what another decade of cohorts would buy: n = 8 -> n = 20
    v["K95_n20"] = "%.1f" % (10 ** (t_crit(19) * sigma
                                    * math.sqrt(1.0 + 1.0 / 20.0)))

    # --- PFHpS: the validation result rests on an ASSUMED volume ------------
    # PFHpS is the only held-out compound, and its V_d is not a measurement
    # of PFHpS at all: it is the Thompson 2010 PFSA class default, the same
    # 230 mL/kg given to PFPeS. The prediction is linear in V_d, so the
    # validation fold error is whatever the chosen volume makes it. These
    # keys let the paper say that with live numbers instead of typed ones.
    _vd, _th, _fu = g["vd"], g["t_half"], g["fu_binding"]
    _V = "PFHpS"
    _obs = _th(_V)
    _pred = g["LN2"] * _vd(_V) / (_fu(_V) * g["GFR_HUMAN"] * That)
    v["pfhps_vd"] = "%.0f" % _vd(_V)
    v["pfhps_pred_d"] = "%.0f" % _pred
    v["pfhps_obs_d"] = "%.0f" % _obs
    v["pfhps_fold"] = "%.2f×" % (_pred / _obs)
    # the volume that would make the model exactly right
    v["pfhps_vd_exact"] = "%.0f" % (_vd(_V) * _obs / _pred)
    # the span of the validation score across volumes this paper tabulates
    _alts = {"Andersson 2025 PFOS 10th percentile": 48,
             "Andersson 2025 PFOS median": 93,
             "Abraham 2024 PFHxS": 125,
             "Thompson 2010 PFSA class default": _vd(_V),
             "Chiu 2022 PFHxS": 290,
             "Chiu 2022 PFOS": 320,
             "OEHHA 2024 PFOS": 693}
    _folds = {}
    for _k, _vv in _alts.items():
        _pp = g["LN2"] * _vv / (_fu(_V) * g["GFR_HUMAN"] * That)
        _folds[_k] = max(_pp / _obs, _obs / _pp)
    _lo = min(_folds, key=_folds.get)
    _hi = max(_folds, key=_folds.get)
    v["pfhps_fold_lo"] = "%.2f×" % _folds[_lo]
    v["pfhps_fold_hi"] = "%.1f×" % _folds[_hi]
    v["pfhps_fold_lo_src"] = _lo
    v["pfhps_fold_hi_src"] = _hi
    v["pfhps_vd_lo"] = "%d" % _alts[_lo]
    v["pfhps_vd_hi"] = "%d" % _alts[_hi]

    # --- head-to-head gains, computed from the live scores ------------------
    # "roughly twofold" and "a fivefold improvement in the tail" were typed
    # against a nine-compound fit. Derive them instead.
    _qs = {m: median(sorted(SCORES[m])) for m in SCORES if m.startswith("QS")}
    _best = min(_qs, key=_qs.get)
    v["QS_best"] = _best
    v["QS_best_median"] = "%.2f×" % _qs[_best]
    v["QS_best_worst"] = "%.2f×" % max(SCORES[_best])
    for lab, a, b in (("QS1_QK1", "QS1", "QK1"),
                      ("QSbest_M1", _best, "M1")):
        v["gain_%s_median" % lab] = "%.1f-fold" % (
            median(sorted(SCORES[a])) / median(sorted(SCORES[b])))
        v["gain_%s_worst" % lab] = "%.1f-fold" % (
            max(SCORES[a]) / max(SCORES[b]))
    v["variance_share_scatter"] = "%.0f%%" % (100 * n / (n + 1.0))
    v["variance_share_That"] = "%.0f%%" % (100 / (n + 1.0))
    v["Ti_span"] = "%.0f-fold" % (max(Ti.values()) / min(Ti.values()))
    v["t_half_span"] = "%.0f-fold" % (max(t_half(c) for c in FIT)
                                      / min(t_half(c) for c in FIT))
    v["t_half_lo"] = "%.0f d" % min(t_half(c) for c in FIT)
    v["t_half_hi"] = "%.0f d" % max(t_half(c) for c in FIT)
    v["GFR"] = "%.0f" % GFR
    # M1 and M2 on the compounds they share, which is the only like-for-like
    # comparison of the two f_u routes.
    FITM = g["FIT_M"]
    f1m = {}
    for c in FITM:
        Tl = gmean([Ti[x] for x in FITM if x != c])
        f1m[c] = fold(LN2 * vd(c) / (fu_binding(c) * GFR * Tl), t_half(c))
    v["M1_median_on_M2_set"] = "%.2f×" % median(sorted(f1m.values()))
    v["M1_M2_median_gap"] = ("%.2f×" % abs(median(sorted(f1m.values()))
                                           - median(sorted(SCORES["M2"]))))
    return v


def main(argv):
    from build_si_tables import namespace
    g = namespace()
    v = values(g)
    files = [pathlib.Path(a) for a in argv] or TARGETS
    bad, total, changed = [], 0, 0

    print("=" * 78)
    print("PROSE VALUE SUBSTITUTION")
    print("=" * 78)
    print("  %d named values available" % len(v))
    for f in files:
        if not f.exists():
            print("  (missing: %s)" % f)
            continue
        text = f.read_text()
        hits = [0, 0]

        def repl(m):
            open_, key, old, close = m.groups()
            hits[0] += 1
            if key not in v:
                bad.append((f.name, key))
                return m.group(0)
            new = v[key]
            if old != new:
                hits[1] += 1
            return open_ + new + close

        text2 = SPAN.sub(repl, text)
        total += hits[0]
        changed += hits[1]
        if text2 != text:
            f.write_text(text2)
        print("  %-34s %3d spans, %3d updated" % (f.name, hits[0], hits[1]))
    if bad:
        print()
        for name, key in sorted(set(bad)):
            print("  FAIL  %s: unknown value name %r" % (name, key))
        print()
        print("  Known names: %s" % ", ".join(sorted(v)))
        return 1
    print("  OK    %d spans resolved, %d changed" % (total, changed))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
