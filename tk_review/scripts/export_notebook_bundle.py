#!/usr/bin/env python3
"""Export the albumin working table as CSV for the Jupyter notebook.

The project's artifact is an .xlsx with two sheets.  A notebook wants a
plain CSV it can read with the standard library, so this writes one file
per sheet into tk_review/notebook/ and leaves the workbook untouched.

Run:  python3 -I tk_review/scripts/export_notebook_bundle.py
"""
import csv
import os

import openpyxl

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
# The albumin record is the reviewer's own workbook. The pipeline's
# pre-review output (albumin_logK_Kd_revised.xlsx, 292 rows) was
# deleted at their request; this reads their 288-row version.
# The curated table in db/ is the authority. tk_review/albumin_logK_Kd_FINAL.xlsx
# was the Nov-18 snapshot of the same curation; the db/ copy carries the same
# 288 rows plus loading ratios added for Starnes 2024, so it supersedes it.
SRC = os.path.join(ROOT, "db", "albumin_logK_Kd.xlsx")
OUT = os.path.join(ROOT, "notebook")

SHEETS = {"Coefficients": "albumin_logK_Kd_revised.csv",
          "Notes": "albumin_logK_Kd_revised_notes.csv"}


# The source workbook's Notes sheet holds ONE line, the conversion formula.
# The notes CSV in notebook/ holds eight more, written when an older workbook
# carried them: what the loading column means and when it is a BOUND ratio
# rather than a dosing quotient, the Wu 2024 and Beesoon 2015 holdouts, the
# human-and-bovine scope. No workbook holds them any more, so this file is
# their only copy, and they still describe this exact table.
#
# The notes sheet is therefore the UNION: the workbook's line, then every note
# already in the CSV that is not a duplicate. Overwriting it from the workbook
# alone would delete eight curation decisions. Coefficients are taken from the
# workbook alone and fully replaced.
KEEP_NOTES = os.path.join(OUT, "albumin_logK_Kd_revised_notes.csv")


def notes_from_workbook(wb):
    if "Notes" not in wb.sheetnames:
        return []
    out = []
    for row in wb["Notes"].iter_rows(values_only=True):
        cells = [c for c in row if c not in (None, "")]
        if cells:
            out.append([str(c) for c in cells])
    return out


def notes_already_kept():
    if not os.path.exists(KEEP_NOTES):
        return []
    with open(KEEP_NOTES, encoding="utf-8") as fh:
        return [r for r in csv.reader(fh) if r and r[0].strip()]


def main():
    os.makedirs(OUT, exist_ok=True)
    wb = openpyxl.load_workbook(SRC, data_only=True)
    for sheet, fn in SHEETS.items():
        if sheet == "Notes":
            rows = notes_from_workbook(wb)
            have = {r[0] for r in rows}
            carried = 0
            # The CSV's first note is an older wording of the same
            # conversion the workbook now states. Matching on exact text
            # would keep both, so this one restatement is dropped by prefix.
            formula = "log K = log10(1e9"
            seen_formula = any(r[0].startswith(formula) for r in rows)
            for r in notes_already_kept():
                if seen_formula and r[0].startswith(formula):
                    continue
                if r[0] not in have:
                    rows.append(r)
                    have.add(r[0])
                    carried += 1
            path = os.path.join(OUT, fn)
            with open(path, "w", newline="", encoding="utf-8") as fh:
                csv.writer(fh).writerows(rows)
            print(f"  wrote notebook/{fn}  ({len(rows)} notes, "
                  f"{carried} carried from the snapshot)")
            continue
        if sheet not in wb.sheetnames:
            print(f"  (no sheet {sheet!r}, skipped)")
            continue
        ws = wb[sheet]
        path = os.path.join(OUT, fn)
        n = 0
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            for row in ws.iter_rows(values_only=True):
                if all(c is None for c in row):
                    continue
                w.writerow(["" if c is None else c for c in row])
                n += 1
        print(f"  wrote notebook/{fn}  ({n - 1} rows)")


if __name__ == "__main__":
    main()
