"""What the in-silico and machine-learning literature actually supports.

The obvious question about a one-parameter mechanistic model in 2026 is why
it is not a machine-learning model. db/insilico_models.csv answers that by
recording, for every in-silico PFAS model this project examined, the one
number such papers rarely put in their abstracts: how many compounds were
in the training set. This file turns that inventory into a section.

The argument is not that machine learning is unsuitable in principle. It is
that for this endpoint the training sets run from 11 to 57 compounds, the
field's best-resourced group has published a negative result on the standard
small-n remedy, and the ladder in this report shows accuracy already
degrading past two fitted parameters on eight compounds.

Writes build/INSILICO_APPRAISAL.md.
Run from tk_review/ :  python3 -I scripts/build_insilico_appraisal.py
"""
import csv
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
BUILD = HERE.parent / "build"
DB = HERE.parent / "db"


def _int(x):
    try:
        return int(float(str(x).strip()))
    except (TypeError, ValueError):
        return None


def main():
    from build_si_tables import namespace
    g = namespace()
    FIT = g["FIT"]
    S, NPAR = g["SCORES"], g["NPAR"]
    median = g["median"]
    rows = list(csv.DictReader(open(DB / "insilico_models.csv")))
    BUILD.mkdir(exist_ok=True)

    sized = [(r, _int(r.get("n_train") or r.get("n_compounds")))
             for r in rows]
    sized = [(r, n) for r, n in sized if n]
    sized.sort(key=lambda rn: rn[1])

    L = ["# Why this is not a machine-learning model\n",
         "The reasonable question about a chain with one fitted parameter "
         "is why it is not learned instead. This project examined %d "
         "in-silico and machine-learning models of PFAS binding, "
         "clearance and half-life, and recorded for each the number such "
         "papers rarely lead with: **how many compounds were in the "
         "training set.**\n" % len(rows),
         "| study | endpoint | model | $n$ train |", "|---|---|---|---|"]
    for r, n in sized:
        L.append("| %s %s | %s | %s | **%d** |"
                 % (r["study"], r["year"], (r.get("endpoint") or "")[:54],
                    (r.get("model") or "")[:46], n))
    L += ["",
          "The largest training set in the table is %d compounds. The "
          "smallest is %d.\n"
          % (sized[-1][1], sized[0][1])]

    # the two that matter most
    daw = next((r for r in rows if r["study"].startswith("Dawson")), None)
    sin = next((r for r in rows if r["study"].startswith("Sinclair")), None)

    if daw:
        L += ["### The state of the art on this exact endpoint\n",
              "%s %s is the closest comparator: a random forest for in "
              "vivo elimination half-life, the quantity this report "
              "predicts.\n" % (daw["study"], daw["year"]),
              "| | |", "|---|---|",
              "| training set | **%s compounds**, %s |"
              % (_int(daw.get("n_train")), "four species"),
              "| what it predicts | %s |" % (daw.get("endpoint") or ""),
              "| performance | %s |" % (daw.get("performance") or ""),
              "| applied to | 3,890 compounds |",
              "",
              "**It predicts a bin, not a number.** The four classes are "
              "under 12 hours, under a week, under two months, and over "
              "two months — boundaries an order of magnitude apart. That "
              "is not a criticism of the authors; it is what eleven "
              "training compounds support, and binning was the honest "
              "response to it. The mechanistic chain here predicts a "
              "half-life to a median %.2f-fold on the same kind of "
              "endpoint, because it spends its single parameter on the "
              "one quantity that cannot be measured and takes everything "
              "else from measurement.\n"
              % median(sorted(S["M1"]))]

    if sin:
        L += ["### The standard remedy for small $n$ has been tried, and "
              "it lost\n",
              "The algorithmic answer to a small training set is transfer "
              "learning: pretrain on a large, related corpus and "
              "fine-tune on the small target set. %s %s did exactly that "
              "for fraction unbound in human plasma — the quantity this "
              "report derives from binding — and compared it against the "
              "same group's earlier global random forest.\n"
              % (sin["study"], sin["year"]),
              "> %s\n" % (sin.get("performance") or ""),
              "The authors close by setting out which measurements would "
              "have to exist before the approach becomes viable for PFAS. "
              "This is not an argument from outside the field against "
              "machine learning; it is the field's best-resourced group "
              "reporting that the data are not yet there.\n"]

    # the ladder as the local empirical answer
    tags = [t for t in S if t in NPAR]
    byp = {}
    for t in tags:
        k = NPAR[t]
        m = median(sorted(S[t]))
        if k not in byp or m < byp[k][1]:
            byp[k] = (t, m)
    L += ["### And capacity is already past its optimum here\n",
          "The question can also be settled locally, without reference to "
          "anyone else's data: this report's own ladder scores models of "
          "increasing capacity on the same %d compounds under the same "
          "leave-one-out protocol.\n" % len(FIT),
          "| fitted parameters | best model at that size | median fold |",
          "|---|---|---|"]
    for k in sorted(byp):
        t, m = byp[k]
        L.append("| %d | %s | **%.2f×** |" % (k, t, m))
    best = min(byp, key=lambda k: byp[k][1])
    most = max(byp)
    L += ["",
          "Accuracy is best at %d fitted parameter%s and is worse by %d "
          "parameters (%.2f× against %.2f×). A neural network has "
          "thousands. On this dataset the binding constant is not a "
          "feature to be learned from — it **is** the model, and the "
          "remaining degree of freedom is one scalar describing the "
          "kidney.\n"
          % (best, "" if best == 1 else "s", most,
             byp[most][1], byp[best][1]),
          "> **The position this report takes.** Machine learning is not "
          "unsuitable for PFAS toxicokinetics in principle, and the "
          "models in the table above are not careless. The constraint is "
          "the one every entry shares: human half-lives exist for a "
          "handful of compounds, and no architecture manufactures data. "
          "The literature search reported elsewhere in this document "
          "found no human half-life published for any compound with "
          "binding data that is not already in the fitted set. Until that "
          "changes, mechanism is how one gets a number instead of a "
          "bin.\n"]
    (BUILD / "INSILICO_APPRAISAL.md").write_text("\n".join(L) + "\n")
    print("wrote build/INSILICO_APPRAISAL.md (%d models, n_train %d-%d)"
          % (len(rows), sized[0][1], sized[-1][1]))


if __name__ == "__main__":
    main()
