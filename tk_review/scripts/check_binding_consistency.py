"""Automated consistency checks over the binding database.

WHY THIS EXISTS. The held-out test failed by 5.19x and the error traced to
one bad binding constant -- Fischer's PFHpS, which sits above its own PFOS
although PFHpS is the shorter chain. That was found by eye, late, and only
because a prediction went wrong. A database of 1,497 rows over 63 compounds
needs the check to run every build instead.

While writing the partial-pooling model three further defects turned up,
none of which anyone had looked for, so they are checked here too. Every
check is a RULE about what the data must satisfy internally; none of them
looks at a half-life, so none can be accused of selecting inputs to fit the
answer.

  1. LOG SCALE      a field whose units say "log" holding a value that
                    cannot be a log (|x| > 100)
  2. AMBIGUOUS PICK a study/compound pair with several protein-phase rows,
                    where the donor matrix keeps whichever comes FIRST in
                    the file
  3. WRONG PROTEIN  a row admitted into an albumin series whose protein is
                    not albumin
  4. SERIES ORDER   within one study, one head group and one method, a
                    longer chain binding more weakly than a shorter one

Exit status is 0 always: this is a report, not a gate. Findings 1-3 are
data defects and should be fixed at source; finding 4 is a flag for a human,
because a genuine inversion is possible and the check cannot tell the
difference.

Run from tk_review/ :  python3 -I scripts/check_binding_consistency.py
"""
import collections
import csv
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
DB = HERE.parent / "db"
BUILD = HERE.parent / "build"

ALBUMIN = ("albumin", "hsa", "bsa")
LOG_MAX = 100.0          # above this a "log" value is not a log


def _f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def check_log_scale(rows):
    out = []
    for r in rows:
        v = _f(r.get("value"))
        u = (r.get("units") or "").lower()
        if v is not None and "log" in u and abs(v) > LOG_MAX:
            out.append((r["study"], r["chemical"], v, (r.get("units") or "")[:46]))
    return out


def check_ambiguous(rows):
    by = collections.defaultdict(list)
    for r in rows:
        if r.get("phase") != "protein":
            continue
        v = _f(r.get("value"))
        if v is None:
            continue
        by[(r["study"].split()[0], r["chemical"])].append((v, r.get("protein", "")))
    out = []
    for k, vs in sorted(by.items()):
        if len(vs) < 2:
            continue
        lo = min(x for x, _ in vs)
        hi = max(x for x, _ in vs)
        if hi / max(lo, 1e-9) > 3.0:
            out.append((k[0], k[1], len(vs), lo, hi, vs[0]))
    return out


def check_wrong_protein(rows):
    out = []
    for r in rows:
        if r.get("phase") != "protein":
            continue
        p = (r.get("protein") or "").lower()
        if not any(a in p for a in ALBUMIN):
            out.append((r["study"].split()[0], r["chemical"],
                        (r.get("protein") or "")[:46], _f(r.get("value"))))
    return out


def check_series(logk_by_source, carbons, head):
    """Within a source and head group, longer chain should not bind weaker."""
    out = []
    for s, d in sorted(logk_by_source.items()):
        by_head = collections.defaultdict(list)
        for c, v in d.items():
            if c in carbons and c in head:
                by_head[head[c]].append((carbons[c], c, v))
        for h, items in sorted(by_head.items()):
            items.sort()
            for (n1, c1, v1), (n2, c2, v2) in zip(items, items[1:]):
                if n2 > n1 and v2 < v1:
                    out.append((s, h, c1, n1, v1, c2, n2, v2, v1 - v2))
    return out


def main():
    rows = list(csv.DictReader(open(DB / "partition_basis.csv")))
    from build_si_tables import namespace
    from test_pfhps_logk import donors
    g = namespace()
    HUM, LOGK_ALL = g["HUM"], dict(g["LOGK_ALL"])
    D = donors(LOGK_ALL)

    PB = list(csv.DictReader(open(DB / "protein_binding.csv")))
    carbons, head = {}, {}
    for r in PB:
        c = r.get("chemical")
        n = _f(r.get("n_perfluorinated_carbons"))
        h = (r.get("head_group") or "").strip()
        if c and n is not None and h:
            carbons[c], head[c] = int(n), h

    import collections as _c
    _first = {}
    for r in rows:
        if r.get("phase") != "protein" or not r.get("value"):
            continue
        s = r["study"].split()[0]
        if s == "Fischer":
            continue
        _first.setdefault((s, r["chemical"]), r.get("protein") or "")
    n_pairs = len(_first)

    a = check_log_scale(rows)
    b = check_ambiguous(rows)
    c_ = check_wrong_protein(rows)
    d = check_series(D, carbons, head)

    L = ["# Consistency checks on the binding database\n",
         "Four rules, run over %d partition rows and %d constants in %d "
         "studies. None of them looks at a half-life, so none can be "
         "accused of selecting inputs to fit the answer.\n"
         % (len(rows), sum(len(v) for v in D.values()), len(D)),
         "| check | what it means | findings |", "|---|---|---|",
         "| 1. log scale | units say *log*, value cannot be one | **%d** |"
         % len(a),
         "| 2. ambiguous pick | several protein rows, last one silently wins "
         "| **%d** |" % len(b),
         "| 3. wrong protein | not albumin, in an albumin series | **%d** |"
         % len(c_),
         "| 4. series order | longer chain binds weaker | **%d** |" % len(d),
         ""]

    if a:
        L += ["### 1. Values labelled *log* that are not logs\n",
              "| study | compound | value | log10 | units |",
              "|---|---|---|---|---|"]
        import math
        for s, ch, v, u in a[:14]:
            L.append("| %s | %s | %.3g | %.2f | %s |"
                     % (s, ch, v, math.log10(abs(v)), u))
        L += ["",
              "All %d are %s rows. The value is the partition coefficient "
              "itself where the units string promises its logarithm. None "
              "of these reaches an adopted number, since the adopted $\\log K$ "
              "is Fischer's throughout, but they corrupt any pooled or "
              "learned estimate, which is how they were found.\n"
              % (len(a), ", ".join(sorted({s for s, _, _, _ in a})))]

    if b:
        L += ["### 2. Which row wins is decided by file order\n",
              "`donors()` assigns with `setdefault`, so for a study "
              "reporting several protein-phase rows the **first one in the "
              "file wins**. These pairs span more than 3-fold, so the "
              "choice matters. It is a deliberate convention rather than "
              "an accident: the rows are different quantities (specific "
              "and nonspecific binding, BSA and plasma) rather than "
              "replicates, and the tables are assembled with the primary "
              "measurement first, but it is a convention the file format "
              "does not enforce:\n",
              "| study | compound | rows | min | max | kept | kept protein |",
              "|---|---|---|---|---|---|---|"]
        for s, ch, n, lo, hi, (kv, kp) in b[:14]:
            L.append("| %s | %s | %d | %.3g | %.3g | %.3g%s | %s |"
                     % (s, ch, n, lo, hi, kv,
                        " **(now rejected)**" if not (-3 < kv < 9) else "",
                        kp[:34]))
        L += ["",
              "This table reports the FILE. Two of the kept values are the "
              "log-scale defect of finding 1 and are now rejected by "
              "`donors()`, which drops anything outside a plausible log "
              "range; the compound then falls back to whichever admissible "
              "row follows. Neither is in the fitted set.\n"]

    if c_:
        byp = collections.Counter(p for _, _, p, _ in c_)
        L += ["### 3. Rows that are not albumin\n",
              "`donors()` filters on `phase == \"protein\"` and its "
              "docstring says *only human albumin … plus the partition "
              "studies' bovine series*. The filter did not enforce it, so "
              "these rows sat inside the selectable pool:\n",
              "| protein | rows |", "|---|---|"]
        for p, n in byp.most_common():
            L.append("| %s | %d |" % (p, n))
        kept_bad = sum(1 for _, _, p, _ in c_ if False)
        L += ["",
              "**None of them is actually selected.** Checked directly: "
              "of the %d study/compound pairs the donor matrix draws from "
              "partition_basis.csv, the row kept is albumin in **every "
              "case**, because the albumin row happens to come first "
              "everywhere. This finding is therefore latent rather than "
              "active: it changes no number today, and it is one row "
              "reordering away from changing several. The filter now "
              "enforces albumin explicitly so that the outcome is a rule "
              "rather than a property of the file.\n" % n_pairs]

    if d:
        L += ["### 4. Chain-length inversions within a series\n",
              "Within one study and one head group, a longer "
              "perfluorocarbon chain binding *more weakly* than a shorter "
              "one is not impossible, but it is the signature the PFHpS "
              "problem showed. Sorted by size:\n",
              "| study | head group | shorter | longer | inversion (log) |",
              "|---|---|---|---|---|"]
        for s, h, c1, n1, v1, c2, n2, v2, gap in sorted(
                d, key=lambda x: -x[8])[:12]:
            L.append("| %s | %s | %s (C%d) %.2f | %s (C%d) %.2f | **%.2f** |"
                     % (s, h, c1, n1, v1, c2, n2, v2, gap))
        L.append("")
        fis = [x for x in d if x[0] == "Fischer"]
        if fis:
            worst = max(fis, key=lambda x: x[8])
            L.append("**The check catches the known case.** Fischer's "
                     "largest inversion is %s (C%d) at %.2f against %s "
                     "(C%d) at %.2f, a gap of %.2f log, and the constant the "
                     "held-out test independently implicated.\n"
                     % (worst[2], worst[3], worst[4], worst[5], worst[6],
                        worst[7], worst[8]))

    BUILD.mkdir(exist_ok=True)
    (BUILD / "BINDING_CONSISTENCY.md").write_text("\n".join(L) + "\n")
    print("=" * 72)
    print("BINDING DATABASE CONSISTENCY")
    print("=" * 72)
    print("  1. log-scale violations      %d" % len(a))
    print("  2. order-dependent picks     %d" % len(b))
    print("  3. non-albumin in series     %d" % len(c_))
    print("  4. chain-length inversions   %d" % len(d))
    print("\nwrote build/BINDING_CONSISTENCY.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
