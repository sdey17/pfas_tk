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
import pathlib
import re
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
BUILD = HERE.parent / "build"
REPORT = HERE.parent / "report" / "ALBUMIN_TK_TWO_MODELS.md"

BLOCKS = [("model_defs", "build_model_defs.py", "MODEL_DEFS.md"),
          ("fu_table", "build_fu_table.py", "FU_TABLE.md"),
          ("intro_table", "build_intro_table.py", "INTRO_TABLE.md"),
          ("tk_table", "build_tk_table.py", "TK_TABLE.md"),
          ("percompound", "build_percompound.py", "PERCOMPOUND.md"),
          ("pfhps_logk", "test_pfhps_logk.py", "PFHPS_LOGK.md"),
          ("fu_all_compounds", "build_fu_all_compounds.py",
           "FU_ALL_COMPOUNDS.md"),
          ("why_fischer", "build_source_choice.py", "WHY_FISCHER.md"),
          ("headtohead", "build_source_headtohead.py",
           "SOURCE_HEADTOHEAD.md"),
          ("pooling", "build_pooling_and_database.py",
           "POOLING_AND_DATABASE.md")]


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


def main():
    BUILD.mkdir(exist_ok=True)
    text = REPORT.read_text()
    for key, script, name in BLOCKS:
        r = subprocess.run([sys.executable, "-I", str(HERE / script)],
                           cwd=HERE.parent, capture_output=True, text=True)
        if r.returncode:
            print("FAILED %s:\n%s" % (script, r.stderr[-1500:]))
            return 1
        body = demote((BUILD / name).read_text().rstrip())
        a, b = ("<!-- GENERATED:%s -->" % key,
                "<!-- /GENERATED:%s -->" % key)
        if a not in text or b not in text:
            print("marker %s missing from the report -- skipped" % key)
            continue
        i, j = text.index(a) + len(a), text.index(b)
        text = text[:i] + "\n\n" + body + "\n\n" + text[j:]
        print("spliced %-18s %5d lines" % (key, body.count("\n") + 1))
    REPORT.write_text(text)
    print("wrote %s (%d lines)"
          % (REPORT.name, text.count("\n") + 1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
