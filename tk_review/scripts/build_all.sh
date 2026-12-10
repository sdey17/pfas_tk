#!/bin/sh
# Rebuild everything, in dependency order. Run from tk_review/.
set -e
P="/usr/bin/python3 -I"
$P scripts/check_fu_consistency.py     # fails the build on a bad f_u row
$P scripts/build_two_model_notebook.py
$P scripts/reorder_report.py        # reading order first
$P scripts/assemble_report.py       # then splice the generated blocks
$P scripts/subst_values.py          # resolve <!--v:key--> spans in prose
$P scripts/check_report_counts.py   # fails the build on a stale count in prose
$P scripts/build_si_tables.py
$P scripts/md_to_pdf_math.py report/ALBUMIN_TK_TWO_MODELS.md \
                             report/ALBUMIN_TK_TWO_MODELS.pdf --toc
$P scripts/md_to_pdf_math.py report/PAPER_ALBUMIN_DRAFT.md \
                             report/PAPER_ALBUMIN_DRAFT.pdf
$P scripts/md_to_pdf_math.py report/PAPER_ALBUMIN_SI.md \
                             report/PAPER_ALBUMIN_SI.pdf
