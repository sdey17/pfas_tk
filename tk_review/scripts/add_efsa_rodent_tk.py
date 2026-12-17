"""EFSA 2020 Appendix C rodent toxicokinetics -> db/efsa_rodent_tk_parsed.csv.

WHY THIS FILE EXISTS. The rodent models were built on Zurlinden 2025 alone
and fitted 8 rat and 7 mouse compounds. db/efsa_appendix_c.csv -- already
in this repository -- holds 103 rodent rows from the primary studies EFSA
compiled, and was never used. Two reasons it was missed, both mine:

  1. The species column says "mice", not "mouse". Every filter written in
     this project for rodent work tested for "mouse", so 40 rows were
     invisible to all of them.
  2. The values are strings with units and dispersion baked in
     ("257 +/- 124", "3.1 +/- 0.3 h", "NR"), so nothing numeric could be
     read without a parser, and no parser had been written.

WHAT IT ADDS. Fujii et al. 2015 dosed ONE mouse strain (FVB/NJcl) by a
single intravenous route across seven perfluorocarboxylates, both sexes,
and reported clearance and volume of distribution for each. Five of those
seven have Ryu plasma f_u. Combined with the Zurlinden set that gives:

    mouse   7 -> 11 compounds   (adds PFHpA, PFDA, PFUnDA, PFDoDA)
    rat     8 ->  9 compounds   (adds PFHpA, from Ohmori 2003)

and the four new mouse compounds are all LONG CHAIN, which is where the
existing set was thinnest.

IT ALSO OFFERS SOMETHING BETTER THAN A BIGGER SET. Fujii alone is one
strain, one laboratory, one route, one design, both sexes, six compounds
with Ryu f_u (the five above plus PFOA). That is the only rodent subset in
this project with no stitching in it at all, and scripts/mouse_model.py
can therefore run a clean internal test against a pooled one.

PARSING. Values carry units and dispersion. This file converts hours to
days, strips "+/-" into a separate column, records "NR" as missing, and
flags what it cannot trust rather than guessing. Anomalies found and
flagged, not silently repaired:
  - PFUnDA male mouse Vd "33 +/- 60": an SD twice the mean, and 8x below
    the female value of 280. Probably 330 with a dropped digit.
  - PFBA male mouse CL "254 +/- 549": SD more than twice the mean.
  - PFUnDA female mouse CL "3.1C1.7": an OCR failure for "3.1 +/- 1.7".

Run from tk_review/ :  python3 -I scripts/add_efsa_rodent_tk.py
"""
import csv
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent
DB = HERE.parent / "db"
OUT = DB / "efsa_rodent_tk_parsed.csv"

SPECIES = {"rat": "rat", "mice": "mouse", "mouse": "mouse"}

# Values the parser must not treat as numbers.
MISSING = {"NR", "-", "\u2013", "", "NA"}

# Rows whose numbers are present but not trustworthy. Keyed by
# (species, chemical, sex, route, field).
SUSPECT = {
    ("mouse", "PFUnDA", "Male", "i.v.", "vd"):
        "SD (60) is twice the mean (33), and the female value is 280 -- an "
        "8x sex gap that no other Fujii compound shows. Probably 330 with "
        "a dropped digit. EXCLUDED from the fit.",
    ("mouse", "PFBA", "Male", "G", "cl"):
        "254 +/- 549: SD more than twice the mean. Kept but flagged.",
    ("mouse", "PFUnDA", "Female", "G", "cl"):
        "printed as '3.1C1.7' in the source table, an OCR failure for "
        "'3.1 +/- 1.7'. Read as 3.1.",
}
EXCLUDE = {k for k, v in SUSPECT.items() if "EXCLUDED" in v}


def parse_value(raw):
    """-> (value, sd, unit, note). None value when not usable."""
    if raw is None:
        return None, None, "", "empty"
    s = raw.strip()
    if s in MISSING:
        return None, None, "", "not reported"
    note = ""
    # OCR: "3.1C1.7" -> 3.1 +/- 1.7
    if re.fullmatch(r"[\d.]+C[\d.]+", s):
        note = "OCR 'C' read as +/-"
        s = s.replace("C", " +/- ")
    # Trailing footnote markers: "(a)", "(i)", "(k)", "(l)"
    s = re.sub(r"\([a-z]\)", "", s).strip()
    # Parenthetical ranges: "32.0(3-119) d" -> take the point value
    rng = re.match(r"^([\d.]+)\s*\(([\d.\u2013-]+)\)\s*(\w*)$", s)
    if rng:
        return float(rng.group(1)), None, rng.group(3), (
            note + "; range " + rng.group(2)).strip("; ")
    unit = ""
    m = re.search(r"\s(h|d|hours?|days?)$", s)
    if m:
        unit = "h" if m.group(1).startswith("h") else "d"
        s = s[: m.start()].strip()
    s = s.replace(",", "")
    pm = re.split(r"\s*(?:\+/-|\u00b1)\s*", s)
    try:
        val = float(pm[0])
    except ValueError:
        return None, None, unit, f"unparsed: {raw!r}"
    sd = None
    if len(pm) > 1:
        try:
            sd = float(pm[1])
        except ValueError:
            pass
    return val, sd, unit, note


rows_out = []
for r in csv.DictReader((DB / "efsa_appendix_c.csv").open()):
    sp = SPECIES.get((r.get("species") or "").strip())
    if sp is None:
        continue
    cmpd = (r.get("chemical") or "").strip()
    sex = (r.get("sex") or "").strip()
    route = (r.get("route") or "").strip()

    t12, t12_sd, t12_u, t12_note = parse_value(r.get("halflife"))
    if t12 is not None and t12_u == "h":
        t12, t12_sd = t12 / 24.0, (t12_sd / 24.0 if t12_sd else None)
        t12_note = (t12_note + "; converted from hours").strip("; ")
    cl, cl_sd, _, cl_note = parse_value(r.get("clearance_total_mL_kg_day"))
    vd, vd_sd, _, vd_note = parse_value(r.get("vd_mL_kg"))

    flags = []
    for field, val in (("cl", cl), ("vd", vd)):
        key = (sp, cmpd, sex, route, field)
        if key in SUSPECT:
            flags.append(f"{field}: {SUSPECT[key]}")
            if key in EXCLUDE:
                if field == "cl":
                    cl = None
                else:
                    vd = None

    rows_out.append({
        "species": sp, "chemical": cmpd, "sex": sex, "route": route,
        "dose_umol_kg": (r.get("dose_umol_kg") or "").strip(),
        "halflife_d": "" if t12 is None else round(t12, 5),
        "halflife_sd_d": "" if t12_sd is None else round(t12_sd, 5),
        "clearance_mL_kg_d": "" if cl is None else cl,
        "clearance_sd": "" if cl_sd is None else cl_sd,
        "vd_mL_kg": "" if vd is None else vd,
        "vd_sd": "" if vd_sd is None else vd_sd,
        "reference": (r.get("reference") or "").strip(),
        "parse_notes": "; ".join(x for x in (t12_note, cl_note, vd_note) if x),
        "data_quality_flag": " | ".join(flags),
    })

OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows_out[0].keys()))
    w.writeheader()
    w.writerows(rows_out)

ryu = {r["chemical"] for r in csv.DictReader((DB / "ryu2024_fu_table1.csv").open())}
ALIAS = {"PFPA": "PFPeA", "PFUDA": "PFUnDA", "6:2 FtS": "6:2 FTS"}
ryu_all = ryu | {ALIAS.get(c, c) for c in ryu}

print(f"wrote {OUT}  ({len(rows_out)} rows)")
for sp in ("rat", "mouse"):
    n = sum(1 for r in rows_out if r["species"] == sp)
    print(f"  {sp}: {n} rows")
print()
print("IV rows with BOTH clearance and Vd, and a Ryu f_u "
      "(the fittable set; IV avoids the absorption term):")
for sp in ("rat", "mouse"):
    ok = {}
    for r in rows_out:
        if (r["species"] == sp and r["route"].lower().startswith("i.v")
                and r["clearance_mL_kg_d"] != "" and r["vd_mL_kg"] != ""
                and r["chemical"] in ryu_all and r["sex"] in ("Male", "Female")):
            ok.setdefault(r["chemical"], set()).add(r["sex"])
    both = sorted(c for c, s in ok.items() if len(s) == 2)
    print(f"  {sp:5s} {len(both)}: {', '.join(both)}")
print()
fuj = sorted({r["chemical"] for r in rows_out
              if r["species"] == "mouse" and "Fujii" in r["reference"]
              and r["chemical"] in ryu_all})
print(f"Fujii 2015 single-strain mouse set with Ryu f_u ({len(fuj)}): {', '.join(fuj)}")
nflag = sum(1 for r in rows_out if r["data_quality_flag"])
print(f"\n{nflag} rows carry a data-quality flag")
