#!/bin/sh
# Rebuild everything, in dependency order. Run from tk_review/.
#
# COMPLETION IS EXPLICIT, AND THAT IS THE POINT. The PDFs are the last
# thing written, so "the build looks finished" is not the same as "the
# build is finished". A commit staged on that guess once paired a current
# PAPER_ALBUMIN_DRAFT.md with the PDF from the build before it: the
# markdown said the 1/n term carries 10% of the variance and the PDF still
# said 11%.
#
# Checking for a running process is not a reliable test either. `pgrep -f
# build_all.sh` matches any shell whose own command line mentions this
# script, including the one doing the checking, so it can report a build
# that has finished and miss one that has not started.
#
# So this script states when it is done, three ways that all agree:
#
#   1. build/.build-complete is REMOVED at the start and written at the
#      end, with the UTC time and the git HEAD it was built from. Wait on
#      `test -f build/.build-complete`; never on a process table.
#   2. The last line of output is the BUILD_DONE sentinel below.
#   3. Each PDF is rendered to a temporary name and moved into place only
#      once pandoc has returned, so a half-written PDF never exists at the
#      path a commit would pick up. `mv` within a directory is atomic.
#
# A failed step leaves no stamp and no sentinel, because `set -e` stops
# before them -- so absence of the stamp means "not finished", whether the
# build is still going or broke.
#
# One build at a time: the lock below is a directory, because mkdir either
# creates it or fails, atomically. The lock records the PID that owns it,
# and that matters for two reasons learned the hard way:
#
#   * The trap used to remove the lock unconditionally. When a second
#     build was started with BUILD_FORCE=1 while the first was still
#     alive, the first one's exit trap deleted the SECOND one's lock, and
#     the two then ran concurrently -- one overwriting the other's stamp
#     and PDFs. Three committed PDFs came from the wrong run that way.
#     The trap now removes the lock only if this process still owns it.
#   * BUILD_FORCE=1 used to clear a live build's lock. It now refuses
#     unless the recorded owner is actually gone, which is the only case
#     it was meant for.
set -e

P="/usr/bin/python3 -I"
STAMP="build/.build-complete"
LOCK="build/.build-lock"
BUILD_DONE="BUILD COMPLETE -- every output written, safe to commit"

mkdir -p build

OWNER="$LOCK/owner"

if [ -n "$BUILD_FORCE" ] && [ -d "$LOCK" ]; then
    _o=$(cat "$OWNER" 2>/dev/null || true)
    if [ -n "$_o" ] && kill -0 "$_o" 2>/dev/null; then
        echo "REFUSING BUILD_FORCE: build $_o is still running." >&2
        echo "Wait for it, or kill $_o first. Forcing past a live build" >&2
        echo "lets two runs overwrite each other's stamp and PDFs." >&2
        exit 1
    fi
    rm -rf "$LOCK"
fi
if ! mkdir "$LOCK" 2>/dev/null; then
    _o=$(cat "$OWNER" 2>/dev/null || echo "unknown")
    echo "another build (pid $_o) holds $LOCK -- wait for it, or if" >&2
    echo "nothing is running it was killed: rerun with BUILD_FORCE=1" >&2
    exit 1
fi
echo $$ > "$OWNER"
sweep() {                           # drop any half-finished render
    rm -f report/*.partial.pdf 2>/dev/null || true
    rm -rf report/*.partial.build 2>/dev/null || true
}
# Only the owner releases the lock -- see the note at the top.
trap 'sweep; if [ "$(cat "$OWNER" 2>/dev/null)" = "$$" ]; then rm -rf "$LOCK"; fi' EXIT HUP INT TERM

rm -f "$STAMP"                      # no stamp while the outputs are stale
sweep                               # and nothing left from a killed run

pdf() {                             # pdf <in.md> <out.pdf> [--toc]
    _in=$1; _out=$2; shift 2
    _tmp="${_out%.pdf}.partial.pdf"
    rm -f "$_tmp"
    # md_to_pdf_math.py keeps its scratch files in <output stem>.build,
    # beside the output, and removes that directory when it finishes. An
    # interrupted render therefore leaves <name>.partial.build behind,
    # which sweep() above clears on entry and on exit.
    $P scripts/md_to_pdf_math.py "$_in" "$_tmp" "$@"
    mv -f "$_tmp" "$_out"           # atomic: nothing half-written is ever
}                                   # visible at the committed path

$P scripts/check_fu_consistency.py  # fails the build on a bad f_u row
$P scripts/build_two_model_notebook.py
$P scripts/reorder_report.py        # reading order first
$P scripts/build_references.py
$P scripts/build_logk_pooling.py          # supplies sigma to the MC
$P scripts/build_uncertainty_mc.py
$P scripts/check_binding_consistency.py
$P scripts/build_insilico_appraisal.py
$P scripts/build_species_closure.py
$P scripts/build_validation_and_covariates.py
$P scripts/build_route_evidence.py
$P scripts/assemble_report.py       # then splice the generated blocks
$P scripts/subst_values.py          # resolve <!--v:key--> spans in prose
$P scripts/check_report_counts.py   # fails the build on a stale count in prose
$P scripts/build_si_tables.py

# Standalone analyses. They feed no GENERATED block, but they run inside
# the gates so a traceback fails the build rather than leaving a stale
# build/*.md behind.
$P scripts/route_split_independent.py
$P scripts/vd_from_measured_clearance.py
$P scripts/vd_set_comparison.py
$P scripts/vd_albumin_space.py
$P scripts/build_vd_source_matrix.py
$P scripts/check_vd_derivations.py
$P scripts/proposed_tk_changes.py
$P scripts/isomer_binding_closure.py
$P scripts/transporter_species_synthesis.py

# Rodent models. add_ryu2024_table1.py REWRITES db/ryu2024_fu_table1.csv from
# scratch on every run, so unlike the other add_*.py scripts it is idempotent
# and safe inside the build. rat_model.py reads it, so order matters.
$P scripts/add_ryu2024_table1.py
$P scripts/a2u_globulin_check.py
$P scripts/add_efsa_rodent_tk.py
$P scripts/add_rodent_route_split.py
$P scripts/rat_model.py
$P scripts/mouse_model.py
$P scripts/rodent_route_sensitivity.py
$P scripts/mouse_fujii_clean.py
$P scripts/rodent_lit_sweep_2026.py
$P scripts/add_knockout_studies.py
$P scripts/fabp_in_the_chain.py
$P scripts/pfos_route_conflict.py
$P scripts/rodent_models_expanded.py
$P scripts/mouse_route_applied.py
$P scripts/human_route_applied.py
$P scripts/human_fu_measured_check.py
$P scripts/three_species_synthesis.py
$P scripts/cross_species_summary.py

pdf report/ALBUMIN_TK_TWO_MODELS.md report/ALBUMIN_TK_TWO_MODELS.pdf --toc
pdf report/PAPER_ALBUMIN_DRAFT.md   report/PAPER_ALBUMIN_DRAFT.pdf
pdf report/PAPER_ALBUMIN_SI.md      report/PAPER_ALBUMIN_SI.pdf

{
    date -u +"built %Y-%m-%dT%H:%M:%SZ"
    printf 'HEAD %s\n' "$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
} > "$STAMP"
echo "$BUILD_DONE"
