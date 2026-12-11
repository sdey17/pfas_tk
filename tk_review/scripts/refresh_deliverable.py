"""Refresh deliverable/ from the current tree.

The handover bundle is a SNAPSHOT, not a build product: build_all.sh does
not touch it, which is why it sat four days stale carrying T-hat = 0.1589
while every live document had moved on. This script refreshes it from a
manifest, so the next refresh is one command rather than an archaeology
exercise, and prints what changed.

It copies only files the bundle already declares. Adding a file to the
bundle is a deliberate act: put it in MANIFEST below.

Run from tk_review/, AFTER a clean build:  python3 -I scripts/refresh_deliverable.py
"""
import filecmp
import hashlib
import pathlib
import shutil
import sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent                      # tk_review/
REPO = ROOT.parent                      # the checkout
DEL = ROOT / "deliverable"

# destination subdir -> (source directory, filenames)
MANIFEST = {
    "Data": (REPO / "Data", None),      # None = every file already there
    "db": (ROOT / "db", None),
    "figures": (ROOT / "figures", None),
    "notebooks": (ROOT / "notebooks", None),
    "report": (ROOT / "report", None),
    "scripts": (HERE, None),
}


def main():
    stamp = ROOT / "build" / ".build-complete"
    if not stamp.exists():
        print("REFUSING: build/.build-complete is absent, so the report and "
              "PDFs may be mid-write or stale.\nRun scripts/build_all.sh "
              "first.", file=sys.stderr)
        return 1
    changed, same, missing = [], [], []
    for sub, (src, _names) in MANIFEST.items():
        dst = DEL / sub
        if not dst.is_dir():
            continue
        for f in sorted(dst.iterdir()):
            if not f.is_file():
                continue
            s = src / f.name
            if not s.is_file():
                # a few bundled documents are written to build/ rather
                # than report/ -- FU_ALL_COMPOUNDS.md is one
                alt = ROOT / "build" / f.name
                if alt.is_file():
                    s = alt
                else:
                    missing.append("%s/%s" % (sub, f.name))
                    continue
            if filecmp.cmp(s, f, shallow=False):
                same.append("%s/%s" % (sub, f.name))
                continue
            shutil.copy2(s, f)
            changed.append("%s/%s" % (sub, f.name))
    print("=" * 70)
    print("DELIVERABLE REFRESH")
    print("=" * 70)
    print("  built: %s" % stamp.read_text().strip().replace("\n", " / "))
    print("  %d file(s) updated, %d already current" % (len(changed),
                                                        len(same)))
    for c in changed:
        print("    updated  %s" % c)
    for m in missing:
        print("    NO SOURCE %s  (left as it was)" % m)
    print()
    print("  The .zip is NOT rebuilt here: repackaging is a release step, "
          "and\n  whoever cuts the release should decide when the archive "
          "is replaced.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
