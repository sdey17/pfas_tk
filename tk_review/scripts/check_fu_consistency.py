"""Sanity checks on db/plasma_unbound_fraction.csv.

Written after three Argoul 2025 human values were silently corrupted by a
row/column slip into the adjacent mouse columns of a wide published table.
One of the three — PFOS human experiment 2, entered as 0.12 against its own
reported range of 0.14-0.19 — was detectable from the file alone. These
checks would have caught it.

Exit status is non-zero if any check fails, so build_all.sh stops.

Run from tk_review/ :  python3 -I scripts/check_fu_consistency.py
"""
import pathlib
import sys

import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
CSV = HERE.parent / "db" / "plasma_unbound_fraction.csv"


def main():
    d = pd.read_csv(CSV)
    bad = []

    # 1. the central value must lie inside its own reported range
    for _, r in d.iterrows():
        lo, hi, v = (r.get("range_low_percent"), r.get("range_high_percent"),
                     r.get("fu_percent"))
        if pd.isna(lo) or pd.isna(hi) or pd.isna(v):
            continue
        if not (min(lo, hi) - 1e-9 <= v <= max(lo, hi) + 1e-9):
            bad.append("%s %s exp %s: fu_percent %.4g is OUTSIDE its own "
                       "range %.4g-%.4g" % (r["chemical"], r["species"],
                                            r["experiment"], v, lo, hi))

    # 2. fu and fu_percent must agree
    for _, r in d.iterrows():
        if pd.isna(r.get("fu")) or pd.isna(r.get("fu_percent")):
            continue
        if abs(r["fu"] * 100.0 - r["fu_percent"]) > 1e-9:
            bad.append("%s %s exp %s: fu %.6g != fu_percent %.4g / 100"
                       % (r["chemical"], r["species"], r["experiment"],
                          r["fu"], r["fu_percent"]))

    # 3. a human value identical to that compound's mouse value in the same
    #    study and experiment is the signature of a row/column slip. It can
    #    be legitimate, so this warns rather than fails.
    warn = []
    for (ch, src, ex), g in d.groupby(["chemical", "source", "experiment"]):
        hu = g[g["species"].str.contains("human", case=False, na=False)]
        mo = g[~g["species"].str.contains("human", case=False, na=False)]
        if len(hu) == 1 and len(mo) == 1:
            a, b = hu["fu_percent"].iloc[0], mo["fu_percent"].iloc[0]
            if pd.notna(a) and pd.notna(b) and abs(a - b) < 1e-9:
                warn.append("%s exp %s: human and %s both %.4g %% (%s)"
                            % (ch, ex, mo["species"].iloc[0], a,
                               str(src).split(",")[0]))

    print("checked %d rows of %s" % (len(d), CSV.name))
    for w in warn:
        print("  WARN  possible row/column slip: %s" % w)
    if bad:
        print("  FAIL  %d problem(s):" % len(bad))
        for b in bad:
            print("        %s" % b)
        return 1
    print("  OK    every central value lies inside its reported range, and "
          "fu == fu_percent/100 throughout")
    return 0


if __name__ == "__main__":
    sys.exit(main())
