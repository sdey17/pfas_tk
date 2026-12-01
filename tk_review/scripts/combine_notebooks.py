#!/usr/bin/env python3
"""Merge the project's notebooks into one runnable notebook.

    /usr/bin/python3 -I scripts/combine_notebooks.py

Writes tk_review/notebooks/00_ALL_combined.ipynb.

WHY A CHDIR CELL BEFORE EACH SECTION. The sources disagree about where they
are run from. notebooks/01-04 read "../../Data"; notebook/albumin_plots.ipynb
and notebook/pfas_tk_plots.ipynb read bare filenames that only resolve inside
tk_review/notebook/. Rewriting either set's paths would mean editing code the
notebooks also print and explain, so instead each section is preceded by a
cell that sets the working directory it was written for. ROOT is resolved once,
absolutely, from this file's location at build time.

The tk_learning/ series is NOT included. Those twelve notebooks are a separate
teaching sequence that simulates its own data and shares nothing with the
albumin work; folding them in would add 12 sections of unrelated material.
"""
import json
import os
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
TK = HERE.parent                      # tk_review/
ROOT = TK.parent                      # repository root
OUT = TK / "notebooks" / "00_ALL_combined.ipynb"

# (path, run-from directory, section title, one-line description)
SOURCES = [
    (TK / "notebooks" / "01_attempt1_binding_only.ipynb", TK / "notebooks",
     "Attempt 1 — binding alone, nothing fitted",
     "Equations (1)-(5). Can a binding constant alone give a half-life?"),
    (TK / "notebooks" / "02_attempt2_fitted_regression.ipynb", TK / "notebooks",
     "Attempt 2 — a fitted regression on the binding constant",
     "Equations (6)-(7). The slope the mechanism requires, against the fits."),
    (TK / "notebooks" / "03_attempt3_mechanistic.ipynb", TK / "notebooks",
     "Attempt 3 — binding-derived f_u inside the mechanistic model",
     "Equations (8)-(10b). One fitted parameter, and why n cancels."),
    (TK / "notebooks" / "04_gap_tests.ipynb", TK / "notebooks",
     "The three gap tests",
     "Equations (11)-(14). Is the binding/half-life link correctly specified?"),
    (TK / "notebook" / "albumin_plots.ipynb", TK / "notebook",
     "The albumin working table, plotted",
     "The curated 288-row table: spread, route and chain length."),
    (TK / "notebook" / "pfas_tk_plots.ipynb", TK / "notebook",
     "PFAS toxicokinetics, plotted",
     "Clearance, unbound fraction and half-life across the compilation."),
]


def md(text):
    return {"cell_type": "markdown", "metadata": {},
            "source": text.splitlines(keepends=True)}


def code(text):
    return {"cell_type": "code", "metadata": {}, "execution_count": None,
            "outputs": [], "source": text.splitlines(keepends=True)}


def main():
    present = [s for s in SOURCES if s[0].is_file()]
    missing = [s[0].name for s in SOURCES if not s[0].is_file()]

    contents = "\n".join(
        "%d. **%s** — %s" % (i + 1, title, blurb)
        for i, (_, _, title, blurb) in enumerate(present))

    cells = [md(
        "# PFAS albumin binding and toxicokinetics — combined analysis\n"
        "\n"
        "Every notebook in `tk_review/`, in one file, in the order the\n"
        "argument is built. Each section is self-contained: it re-imports\n"
        "what it needs and reloads its own data, so a section can be run on\n"
        "its own, and running the whole file top to bottom also works.\n"
        "\n"
        "## Contents\n"
        "\n" + contents + "\n"
        "\n"
        "**Generated** by `scripts/combine_notebooks.py` from the files named\n"
        "in each section heading. Edit those, or the generators behind them,\n"
        "not this file — it is overwritten on every build.\n"
        "\n"
        "**A note on the working directory.** The sections were written to run\n"
        "from different folders: sections 1-4 read `../../Data`, sections 5-6\n"
        "read bare filenames inside `tk_review/notebook/`. Each section is\n"
        "therefore preceded by a cell that sets its folder. That cell is the\n"
        "only thing added to the original code.\n")]

    for n, (path, cwd, title, blurb) in enumerate(present, 1):
        nb = json.loads(path.read_text())
        rel = path.relative_to(ROOT)
        cells.append(md(
            "---\n"
            "\n"
            "# %d. %s\n"
            "\n"
            "%s\n"
            "\n"
            "*Source: `%s` — %d cells.*\n" % (n, title, blurb, rel,
                                              len(nb["cells"]))))
        cells.append(code(
            "# Section %d runs from %s\n"
            "import os\n"
            "os.chdir(r\"%s\")\n"
            "print(\"cwd:\", os.getcwd())\n"
            % (n, cwd.relative_to(ROOT), cwd)))
        for c in nb["cells"]:
            c = dict(c)
            c.pop("id", None)
            if c.get("cell_type") == "code":
                c["outputs"] = []
                c["execution_count"] = None
            cells.append(c)

    out = {
        "cells": cells,
        "metadata": {
            "kernelspec": {"display_name": "Python 3", "language": "python",
                           "name": "python3"},
            "language_info": {"name": "python"},
        },
        "nbformat": 4, "nbformat_minor": 5,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=1))
    print("wrote %s" % OUT.relative_to(ROOT))
    print("  %d sections, %d cells" % (len(present), len(cells)))
    for p, _, title, _ in present:
        print("    %-38s %s" % (p.name, title[:40]))
    if missing:
        print("  NOT FOUND, skipped: %s" % ", ".join(missing))


if __name__ == "__main__":
    main()
