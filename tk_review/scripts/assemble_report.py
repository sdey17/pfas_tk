"""Assemble ALBUMIN_TK_TWO_MODELS.md from its body plus the generated blocks.

The four analyses that used to be standalone memos are generated into build/
and spliced into the working report at marked positions, so there is ONE
document and it cannot drift from the code.

Markers in the report look like:
    <!-- GENERATED:why_fischer -->      (start)
    <!-- /GENERATED:why_fischer -->     (end)
Everything between them is replaced on each run.

Run from tk_review/ :  python3 -I scripts/assemble_report.py
"""
import contextlib
import importlib
import io
import pathlib
import re
import sys
import traceback

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))           # the generators live beside this file

import build_si_tables as bst           # noqa: E402


def _guard():
    """Values a generator might mutate; used to detect namespace drift."""
    g = bst.namespace()
    return (round(g["LOGK"]["PFBA"], 6), round(g["LOGK"]["PFHpS"], 6),
            tuple(g["FIT"]))

BUILD = HERE.parent / "build"
REPORT = HERE.parent / "report" / "ALBUMIN_TK_TWO_MODELS.md"
PAPER = HERE.parent / "report" / "PAPER_ALBUMIN_DRAFT.md"
# Both documents are spliced. A block goes into whichever target carries
# its markers, and the same block may go into both -- the ladder table is
# in the report's Part I and in the manuscript's results.
TARGETS = [REPORT, PAPER]

BLOCKS = [("model_defs", "build_model_defs.py", "MODEL_DEFS.md"),
          ("fu_table", "build_fu_table.py", "FU_TABLE.md"),
          ("intro_table", "build_intro_table.py", "INTRO_TABLE.md"),
          ("tk_table", "build_tk_table.py", "TK_TABLE.md"),
          ("model_ladder", "build_model_ladder.py", "MODEL_LADDER.md"),
          ("model_ladder_m3", "build_model_ladder.py",
           "MODEL_LADDER_M3.md"),
          ("t_band", "build_model_ladder.py", "T_BAND.md"),
          ("inputs_table", "build_paper_tables.py", "INPUTS_TABLE.md"),
          ("vd_provenance", "build_paper_tables.py",
           "VD_PROVENANCE.md"),
          ("ladder_table", "build_paper_tables.py", "LADDER_TABLE.md"),
          ("dropone_table", "build_paper_tables.py", "DROPONE_TABLE.md"),
          ("variance_table", "build_paper_tables.py",
           "VARIANCE_TABLE.md"),
          ("forward_table", "build_paper_tables.py", "FORWARD_TABLE.md"),
          ("pfhps_target_table", "build_paper_tables.py",
           "PFHPS_TARGET_TABLE.md"),
          ("that_uncertainty", "build_that_uncertainty.py",
           "THAT_UNCERTAINTY.md"),
          ("vd_basis", "build_vd_basis.py", "VD_BASIS.md"),
          ("descriptor_route", "build_descriptors.py",
           "DESCRIPTOR_ROUTE.md"),
          ("descriptor_grid", "build_descriptors.py",
           "DESCRIPTOR_GRID.md"),
          ("percompound", "build_percompound.py", "PERCOMPOUND.md"),
          ("pfhps_logk", "test_pfhps_logk.py", "PFHPS_LOGK.md"),
          ("references", "build_references.py", "REFERENCES.md"),
          ("uncertainty_mc", "build_uncertainty_mc.py",
           "UNCERTAINTY_MC.md"),
          ("logk_pooling", "build_logk_pooling.py",
           "LOGK_POOLING.md"),
          ("binding_consistency", "check_binding_consistency.py",
           "BINDING_CONSISTENCY.md"),
          ("insilico_appraisal", "build_insilico_appraisal.py",
           "INSILICO_APPRAISAL.md"),
          ("held_out", "build_validation_and_covariates.py",
           "HELD_OUT.md"),
          ("oat4_covariate", "build_validation_and_covariates.py",
           "OAT4_COVARIATE.md"),
          ("colesevelam", "build_validation_and_covariates.py",
           "COLESEVELAM.md"),
          ("exposure_dependence", "build_validation_and_covariates.py",
           "EXPOSURE_DEPENDENCE.md"),
          ("species_sex", "build_species_closure.py",
           "SPECIES_SEX.md"),
          ("species_molecular", "build_species_closure.py",
           "SPECIES_MOLECULAR.md"),
          ("route_evidence", "build_route_evidence.py",
           "ROUTE_EVIDENCE.md"),
          ("route_split_table", "build_route_evidence.py",
           "ROUTE_SPLIT_TABLE.md"),
          ("argoul_reconcile", "build_route_evidence.py",
           "ARGOUL_RECONCILE.md"),
          ("mechanism_routes", "build_mechanism_routes.py",
           "MECHANISM_ROUTES.md"),
          ("maternal", "build_maternal.py", "MATERNAL.md"),
          ("fu_all_compounds", "build_fu_all_compounds.py",
           "FU_ALL_COMPOUNDS.md"),
          ("why_fischer", "build_source_choice.py", "WHY_FISCHER.md"),
          ("headtohead", "build_source_headtohead.py",
           "SOURCE_HEADTOHEAD.md"),
          ("pooling", "build_pooling_and_database.py",
           "POOLING_AND_DATABASE.md"),
          ("route_tested", "build_route_block.py", "ROUTE_TESTED.md")]


def demote(md):
    """Push every ATX heading down one level, and drop the block's own title.

    The report supplies its own section heading above each spliced block, so
    keeping the memo's '# Title' line would duplicate it.
    """
    lines = md.split("\n")
    if lines and lines[0].startswith("# "):
        lines = lines[1:]
        while lines and not lines[0].strip():
            lines = lines[1:]
    return "\n".join("#" + ln if re.match(r"^#{1,5} ", ln) else ln
                      for ln in lines)


BOLD = re.compile(r"\*\*(.+?)\*\*", re.S)
LABEL = re.compile(r"^(\s*>?\s*)(\*\*(?:Table|Figure|Fig\.)\s*[^*]*\*\*)")


def plain_prose(md):
    """Strip bold emphasis from a block's PROSE before it enters the paper.

    Toxicological Sciences runs its Results and Discussion as continuous
    prose; the generators emphasise their conclusions because the technical
    report is read by scanning. Measured on the manuscript, that habit put
    12 bold spans per 1000 words into the Discussion and 12 into the Results
    against roughly 4 elsewhere, which is emphasis doing work that sentence
    construction should do.

    The generators keep their emphasis -- the technical report still gets it
    -- and the manuscript gets plain prose, so neither document is written
    twice. Three things are left alone: table rows, where bold marks the
    adopted row rather than shouting; table and figure labels, where bold is
    the journal's own convention; and headings.
    """
    out = []
    for ln in md.split("\n"):
        st = ln.lstrip()
        if st.startswith("|") or st.startswith("#"):
            out.append(ln)
            continue
        m = LABEL.match(ln)
        if m:                                  # keep "**Table 3.**", strip rest
            head, rest = ln[:m.end()], ln[m.end():]
            out.append(head + BOLD.sub(r"\1", rest))
            continue
        out.append(BOLD.sub(r"\1", ln))
    return "\n".join(out)


def main():
    BUILD.mkdir(exist_ok=True)
    text = {t: t.read_text() for t in TARGETS}
    guard = _guard()
    for key, script, name in BLOCKS:
        # In-process, so the memoised notebook namespace is built once for
        # all ten generators instead of once each. Each is still an
        # ordinary script and still runs standalone.
        try:
            mod = importlib.import_module(script[:-3])
            with contextlib.redirect_stdout(io.StringIO()):
                mod.main()
        except Exception:                                 # noqa: BLE001
            print("FAILED %s:\n%s" % (script, traceback.format_exc()[-1500:]))
            return 1
        # A generator that mutated a shared object in the namespace would
        # silently corrupt every later block, so check the two values most
        # likely to be poked and rebuild if either moved.
        if guard != _guard():
            print("  %s left the namespace changed; rebuilding it" % script)
            bst.namespace(fresh=True)
            guard = _guard()
        body = demote((BUILD / name).read_text().rstrip())
        a, b = ("<!-- GENERATED:%s -->" % key,
                "<!-- /GENERATED:%s -->" % key)
        where = []
        for t in TARGETS:
            if a in text[t] and b in text[t]:
                i, j = text[t].index(a) + len(a), text[t].index(b)
                b2 = plain_prose(body) if t == PAPER else body
                text[t] = text[t][:i] + "\n\n" + b2 + "\n\n" + text[t][j:]
                where.append(t.stem.split("_")[0].lower())
        if not where:
            print("marker %s missing from both targets -- skipped" % key)
            continue
        print("spliced %-20s %5d lines  -> %s"
              % (key, body.count("\n") + 1, ", ".join(where)))
    for t in TARGETS:
        t.write_text(text[t])
        print("wrote %s (%d lines)" % (t.name, text[t].count("\n") + 1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
