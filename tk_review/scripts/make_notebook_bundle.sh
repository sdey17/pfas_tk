#!/bin/sh
# Build the standalone notebook bundle: the notebook, its README and every
# CSV it reads, in a layout that runs anywhere.
#
# The notebook resolves its inputs with datafile(), which searches upward
# through Data/, data/, tk_review/db/, db/ and the working directory, so a
# flat Data/ folder beside the notebook is enough -- no repository needed.
#
# Run from tk_review/ :  sh scripts/make_notebook_bundle.sh
# Output: tk_review/pfas_tk_notebook.zip  (gitignored; every file in it is
# tracked individually, so the archive itself is a build product).

set -e
cd "$(dirname "$0")/.."                 # tk_review/
ROOT=$(cd .. && pwd)
OUT=$(pwd)/pfas_tk_notebook.zip
STAGE=$(mktemp -d)
B="$STAGE/pfas_tk_notebook"
trap 'rm -rf "$STAGE"' EXIT
mkdir -p "$B/Data"

# ten from the project's Data/
for f in abraham2024_clearance_routes albumin_logk_loading \
         binding_logd_human human_biliary human_clearance_oehha \
         human_halflife_phg human_renal_cl human_tk \
         human_vd_adopted human_vd_sources; do
    cp "$ROOT/Data/$f.csv" "$B/Data/"
done

# four from tk_review/db/
for f in all_agency_clearance human_halflife_extended \
         materno_fetal_coefficients plasma_unbound_fraction; do
    cp "db/$f.csv" "$B/Data/"
done

cp notebooks/00_TWO_MODELS.ipynb notebooks/README.md "$B/"
# the notebook imports this; it is a module, not a data file
cp scripts/tdist.py "$B/"

# Fail loudly if the notebook reads something the bundle does not carry.
/usr/bin/python3 -I - "$B" <<'PY'
import json, pathlib, re, sys
b = pathlib.Path(sys.argv[1])
src = "\n".join("".join(c["source"])
                for c in json.load(open(b / "00_TWO_MODELS.ipynb"))["cells"])
# strip comment lines first: the resolver's own docstring says
# datafile("x.csv"), which is prose, not a read.
code = "\n".join(l for l in src.splitlines()
                 if not l.lstrip().startswith("#"))
want = set(re.findall(r'datafile\("([^"]+)"\)', code))
have = {p.name for p in (b / "Data").iterdir()}
missing = sorted(want - have)
if missing:
    sys.exit("bundle is missing %d file(s) the notebook reads: %s"
             % (len(missing), ", ".join(missing)))
print("  %d files read by the notebook, all present" % len(want))
extra = sorted(have - want)
if extra:
    print("  (%d carried but unread: %s)" % (len(extra), ", ".join(extra)))
PY

rm -f "$OUT"
(cd "$STAGE" && zip -qr "$OUT" pfas_tk_notebook)
echo "wrote $OUT"
unzip -l "$OUT" | tail -3
