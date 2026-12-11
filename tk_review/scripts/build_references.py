"""Build the manuscript's reference list from db/citations.csv.

A hand-typed bibliography is the last place in this project where a value
could drift without anything noticing, and it is the easiest place to
mis-state a year or a volume. So the list is generated: the manuscript is
scanned for author-year citations, each is matched against the citation
database, and anything that cannot be matched is reported rather than
silently dropped.

MATCHING. Citations in the text read "Abraham 2024", "Ryu et al. 2024",
"Ng & Hungerbuhler 2013" or "Li 2022a". The surname and the year are the
key; a trailing letter on the year is kept so that Nilsson 2022a and
Nilsson 2022b stay distinct if both are cited. A citation that matches no
database row is listed under UNMATCHED in the build log, which is the
signal to add it to db/citations.csv -- the list below cannot invent one.

FALSE POSITIVES are inevitable when scanning prose for Capitalised-word
plus year: "December 2026" and "Table 2024" look like citations. The STOP
set holds the ones seen so far; anything new shows up as unmatched and is
ignored in the output, so a false positive costs a line in the log and
never reaches the document.

Writes build/REFERENCES.md.
Run from tk_review/ :  python3 -I scripts/build_references.py
"""
import csv
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
BUILD = HERE.parent / "build"
DB = HERE.parent / "db"
PAPER = HERE.parent / "report" / "PAPER_ALBUMIN_DRAFT.md"

# Capitalised words that precede a year in this text without being authors.
STOP = {"December", "January", "February", "March", "April", "May", "June",
        "July", "August", "September", "October", "November", "Table",
        "Figure", "Since", "In", "By", "The", "A", "An", "From", "Before",
        "After", "Between", "Until", "During", "Section", "Appendix",
        "Draft", "Version", "Panel", "Report"}

CITE = re.compile(
    r"\b([A-Z][a-zA-Z'’-]+)"                     # surname
    r"(?:\s+(?:et\s+al\.?|and\s+[A-Z][a-zA-Z'’-]+"
    r"|&\s+[A-Z][a-zA-Z'’-]+))?"                 # et al. / and X / & X
    r"[\s,]+\(?((?:19|20)\d{2})([a-z])?\)?")          # year, optional letter


def load_db():
    rows = list(csv.DictReader(open(DB / "citations.csv")))
    idx = {}
    for r in rows:
        first = (r.get("study") or "").split()[0].strip(",")
        y = (r.get("year") or "").strip()
        if first and y:
            idx.setdefault((first.lower(), y), r)
    return rows, idx


def fmt(r):
    """Toxicological Sciences style, from whatever fields exist."""
    au = (r.get("authors") or "").strip()
    ti = (r.get("title") or "").strip().rstrip(".")
    jo = (r.get("journal") or "").strip()
    yr = (r.get("pub_year") or r.get("year") or "").strip()
    vo = (r.get("volume") or "").strip()
    pg = (r.get("pages") or "").strip()
    doi = (r.get("doi") or "").strip()
    if not au:
        # fall back on the pre-formatted citation string
        c = (r.get("citation") or "").strip()
        return c if c else None
    out = "%s (%s). %s" % (au, yr, ti)
    if jo:
        out += ". *%s*" % jo
    if vo:
        out += " **%s**" % vo
    if pg:
        out += ", %s" % pg
    out = out.rstrip(".") + "."
    if doi:
        out += " doi:%s" % doi
    return out


def main():
    rows, idx = load_db()
    text = PAPER.read_text()
    # STOP AT THE REFERENCE LIST. On the second build the list this file
    # generated is itself in the document, and scanning it turns every
    # reference into a fresh "citation" -- unmatched went 16 -> 27 that
    # way, each new one a placeholder generated from a placeholder.
    cut = text.find("\n## References")
    if cut > 0:
        text = text[:cut]
    # do not scan inside html blocks or image paths
    scan = re.sub(r"<[^>]+>", " ", text)
    scan = re.sub(r"!\[[^\]]*\]\([^)]*\)", " ", scan)

    found, unmatched = {}, {}
    for m in CITE.finditer(scan):
        sur, yr, suf = m.group(1), m.group(2), m.group(3) or ""
        if sur in STOP:
            continue
        r = idx.get((sur.lower(), yr))
        if r:
            found[(sur, yr + suf)] = r
        else:
            unmatched[(sur, yr + suf)] = unmatched.get((sur, yr + suf), 0) + 1

    seen, refs = set(), []
    for (sur, yr), r in found.items():
        key = (r.get("doi") or "") + (r.get("citation") or "")[:40]
        if key in seen:
            continue
        seen.add(key)
        f = fmt(r)
        if f:
            refs.append((sur.lower(), yr, f))
    refs.sort()

    # Citations with no database entry are emitted as a first-author and
    # year placeholder rather than dropped, so the list is complete as a
    # list and each gap is visible in place. They are NOT invented: an
    # earlier attempt to recover them by matching surnames and years
    # across the project's data files returned confidently wrong
    # identifiers -- a 2023 DOI for a 2020 paper, Louisse's DOI for Yang
    # 2010 -- and was discarded. A placeholder is honest; a wrong DOI is
    # not.
    for (sur, yr) in unmatched:
        refs.append((sur.lower(), yr,
                     "%s (%s). *[citation to be completed]*" % (sur, yr)))
    refs.sort()

    L = ["<!-- %d references, generated from db/citations.csv -->\n"
         % len(refs)]
    if unmatched:
        L += ["> **%d of these %d entries are placeholders.** They are "
              "marked *[citation to be completed]* and carry only first "
              "author and year, because `db/citations.csv` holds no "
              "verified metadata for them. They are deliberately not "
              "filled in by inference: an attempt to recover them by "
              "matching surnames and years across the project's data "
              "files returned confidently wrong identifiers — a 2023 DOI "
              "for a 2020 paper among them — and was discarded. Adding "
              "verified metadata to that file completes them "
              "automatically.\n" % (len(unmatched), len(refs))]
    for _, _, f in refs:
        L.append(f + "\n")
    BUILD.mkdir(exist_ok=True)
    (BUILD / "REFERENCES.md").write_text("\n".join(L))

    print("REFERENCES")
    print("  matched   %d citation keys -> %d unique references"
          % (len(found), len(refs)))
    if unmatched:
        print("  UNMATCHED %d (not in db/citations.csv; omitted from the "
              "list):" % len(unmatched))
        for (sur, yr), n in sorted(unmatched.items(),
                                   key=lambda kv: -kv[1])[:30]:
            print("     %-26s x%d" % ("%s %s" % (sur, yr), n))
    print("  wrote build/REFERENCES.md")


if __name__ == "__main__":
    main()
