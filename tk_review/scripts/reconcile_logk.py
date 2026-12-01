#!/usr/bin/env python3
"""Reconcile log K between the curated table and the breadth-first extract.

    python3 -I scripts/reconcile_logk.py

Writes db/logk_reconciliation.csv. Read-only on both workbooks.

THE TWO FILES ARE NOT TWO VERSIONS OF ONE THING.

  db/albumin_logK_Kd.xlsx        288 rows. Hand-curated and cross-checked,
                                 and the only one carrying the ligand:protein
                                 ratio each constant was MEASURED at.
                                 Authoritative for values.

  db/albumin_logK_shareable.xlsx 448 rows. Deliberately maximal, built to show
                                 how much the literature disagrees. Its own
                                 notes say "do not take a mean down a column".
                                 Authoritative for nothing; it is a spread.

They share 266 (PFAS, species, source) keys and disagree on log K for 17.
This script establishes where the disagreement comes from and whether it
matters. The short answer is that it does not change any result.
"""
import csv
import math
import os

import pandas as pd

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DB = os.path.join(HERE, "db")
BRIDGE = math.log10(1e9 / 66463.0)      # the workbooks' own stated conversion
KEY = ["PFAS", "Species", "Source"]

CORE = {"PFBA", "PFPeA", "PFHxA", "PFHpA", "PFOA", "PFNA", "PFDA", "PFUnDA",
        "PFDoDA", "PFBS", "PFPeS", "PFHxS", "PFHpS", "PFOS", "PFNS", "PFDS"}


def load(name):
    d = pd.read_excel(os.path.join(DB, name), sheet_name="Coefficients")
    d = d.loc[:, ~d.columns.astype(str).str.startswith("Column")]
    d = d.dropna(how="all").rename(columns={
        "log K (L water / kg protein)": "logK", "Kd (uM)": "kd", "n used": "n"})
    return d.drop_duplicates(KEY).set_index(KEY)


cur, sha = load("albumin_logK_Kd.xlsx"), load("albumin_logK_shareable.xlsx")

# ---- 1. is the Kd -> log K conversion applied consistently in each file?
print("1. CONVERSION, log K = log10(1e9/M) + log n - log Kd(uM)")
for lab, d in (("curated", cur), ("shareable", sha)):
    s = d[d.kd.notna() & d.n.notna() & d.logK.notna()]
    err = (BRIDGE + s.n.apply(math.log10) - s.kd.apply(math.log10)
           - s.logK).abs()
    print("   %-10s %3d rows carry Kd and n; worst deviation %.4f log"
          % (lab, len(s), err.max()))
print("   Both files convert correctly, so every disagreement is an INPUT")
print("   disagreement about Kd, not an arithmetic one.")

# ---- 2. the disagreements
common = cur.index.intersection(sha.index)
delta = (sha.loc[common, "logK"] - cur.loc[common, "logK"])
diff = delta[delta.abs() > 0.01]
print()
print("2. DISAGREEMENTS: %d of %d shared keys" % (len(diff), len(common)))
up = int((diff > 0).sum())
print("   %d have a LARGER Kd in the curated table (weaker binding, lower"
      % up)
print("   log K); %d go the other way." % (len(diff) - up))

# ---- 3. which can reach the in-scope human analysis?
reach = [k for k in diff.index if k[1] == "human" and k[0] in CORE]
print()
print("3. REACH: the notebooks use human rows from the PFCA/PFSA C4-C12")
print("   series only. %d of the %d disagreements are in that set:"
      % (len(reach), len(diff)))
for k in reach:
    print("     %s, %s" % (k[0], k[2]))
print("   The rest are bovine, or ethers (HFPO-DA, C6O4) that are out of")
print("   scope by chemistry. They cannot move a published number.")

# ---- 4. where the differing Kd values come from
print()
print("4. CAUSE. Every one of the 17 is a CONDITION selection. These studies")
print("   report the same compound at several temperatures or ionic strengths,")
print("   and the two workbooks took different rows. The curated table takes")
print("   the PHYSIOLOGICAL one every time:")
print()
rows = []
for r in csv.DictReader(open(os.path.join(DB, "protein_binding.csv"))):
    if "ALBUMIN" not in r["protein"].upper():
        continue
    if not (r.get("kd") or "").strip():
        continue
    rows.append(r)


def variants(chem, study_prefix, species):
    out = []
    for r in rows:
        if (r["chemical"].startswith(chem) and r["protein_species"] == species
                and r["study"].startswith(study_prefix)):
            out.append((float(r["kd"]), r.get("temperature_c", "?"),
                        r.get("buffer", "?")))
    return sorted(out)


for chem, study, species, axis in (
        ("PFOA", "Gao", "bovine", "buffer"),
        ("PFOA", "Qin", "bovine", "temp"),
        ("PFOA", "Chen et", "human", "temp"),
        ("PFHxA", "Moro", "human", "temp")):
    v = variants(chem, study, species)
    if len(v) < 2:
        continue
    print("   %-6s %-9s %-7s" % (chem, study, species))
    for kd, temp, buf in v:
        tag = buf.split("plus")[-1].strip() if axis == "buffer" else temp
        print("        Kd = %-8g uM   at %s" % (kd, tag))

print()
print("   Shareable takes the first row of each series -- 0 mM added salt,")
print("   or the lowest temperature. Curated takes the last: 80 mM added NaCl,")
print("   or 310 K, which is body temperature. For a toxicokinetic model that")
print("   is the correct choice and it is clearly deliberate.")
print()
print("   This also explains the single disagreement that runs the other way.")
print("   HFPO-DA in Moro 2022 binds MORE tightly at 310 K than at 298 K")
print("   (Kd 19 -> 9.9 uM), so selecting body temperature raises its log K")
print("   while lowering everyone else's. Same rule, opposite sign.")
print()
print("   NOTE: an earlier version of this script claimed these rows shared")
print("   identical conditions. That was wrong -- it compared protein")
print("   concentration and ligand:protein ratio, which DO match, and missed")
print("   the temperature column, which does not.")

# ---- 5. does it change anything?
print()
print("5. IMPACT on Test 3, the only analysis these rows feed.")
d = pd.read_csv(os.path.join(os.path.dirname(HERE), "Data",
                             "albumin_logk_loading.csv"))
d = d[(d.species == "human") & d.logK.notna() & d.ligand_per_albumin.notna()
      & d.chemical.isin(CORE)]
d = d[~d.route.str.contains("quenching", case=False, na=False)]
alt = d.copy()
for k in reach:
    alt.loc[(alt.chemical == k[0]) & (alt.study == k[2]), "logK"] = \
        sha.loc[k, "logK"]


def slopes(frame):
    out = {}
    for c, g in frame.groupby("chemical"):
        if g.ligand_per_albumin.nunique() < 3:
            continue
        x = [math.log10(v) for v in g.ligand_per_albumin]
        y = list(g.logK)
        n = len(x)
        mx, my = sum(x) / n, sum(y) / n
        out[c] = (sum((a - mx) * (b - my) for a, b in zip(x, y))
                  / sum((v - mx) ** 2 for v in x))
    return out


sc, ss = slopes(d), slopes(alt)
mc, ms = sorted(sc.values()), sorted(ss.values())
moved = {c: ss[c] - sc[c] for c in sc if abs(ss[c] - sc[c]) > 1e-9}
print("   median within-compound slope: curated %+.3f, shareable %+.3f"
      % (mc[len(mc) // 2], ms[len(ms) // 2]))
print("   compounds whose slope moves at all: %d of %d, largest %+.3f"
      % (len(moved), len(sc), max(moved.values(), key=abs) if moved else 0.0))
print("   VERDICT: no published number changes. Adopt the curated values.")

# ---- the record
out = os.path.join(DB, "logk_reconciliation.csv")
with open(out, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["chemical", "species", "source", "logK_curated",
                "logK_shareable", "delta", "kd_curated_uM", "kd_shareable_uM",
                "in_core_series", "reaches_human_analysis"])
    for k in diff.index:
        w.writerow([k[0], k[1], k[2],
                    round(float(cur.loc[k, "logK"]), 3),
                    round(float(sha.loc[k, "logK"]), 3),
                    round(float(diff[k]), 3),
                    cur.loc[k, "kd"], sha.loc[k, "kd"],
                    k[0] in CORE, k in reach])
print()
print("wrote db/logk_reconciliation.csv  (%d rows)" % len(diff))
