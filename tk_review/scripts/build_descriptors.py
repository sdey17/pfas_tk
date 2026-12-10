"""Descriptors: what actually predicts a PFAS half-life. Generated, because
three of this section's conclusions had inverted.

The section was hand-typed on the eight-compound fit and its headline
claims no longer followed from the scores:

  "Head group is the descriptor that matters"  -- QS2 (chain + head) beat
      QS1 (chain) 2.6x to 4.2x then. It now loses, 4.50x to 3.90x.
  "QS3 lands back on QS1"                      -- 4.1x against 4.2x then.
      QS3 is now the best structure-only model on the median, 3.26x.
  "adding any structural descriptor to a measured log K makes it worse"
      -- asserted then, but QK2 (2.1x) and QK3 (2.3x) actually BEAT QK1
      (2.3x) in those numbers. It is true on the current fit, where all
      three lose to QK1's 2.03x.

So the comparisons here are computed and the verdicts follow from them. A
claim that reverses when the fitted set changes should reverse in the text
too, and this is the only way that happens without someone noticing.

Two tables, from the same SCORES dict the ladder uses:

    DESCRIPTOR_ROUTE.md  does routing structure through a PREDICTED log K
                         recover what a measured one buys?
    DESCRIPTOR_GRID.md   the full structure-only vs needs-a-measurement
                         grid, with the mechanistic chain for reference

Writes both into build/, spliced into the working report.
Run from tk_review/ :  python3 -I scripts/build_descriptors.py
"""
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
BUILD = HERE.parent / "build"

LABEL = {
    "QS1": "chain length",
    "QS2": "chain length + head group",
    "QS3": "chain length $\\to \\log K \\to t_{1/2}$",
    "QS4": "chain + head group $\\to \\log K \\to t_{1/2}$",
    "QK1": "**measured** $\\log K$",
    "QK2": "measured $\\log K$ + head group",
    "QK3": "measured $\\log K$ + chain length",
    "QK4": "measured $\\log K$ + chain + head group",
    "M1": "the mechanistic chain",
}
STRUCT = ["QS1", "QS2", "QS3", "QS4"]
MEASURED = ["QK1", "QK2", "QK3", "QK4"]


def main():
    from build_si_tables import namespace
    g = namespace()
    S, NPAR, FIT = g["SCORES"], g["NPAR"], g["FIT"]
    median = g["median"]
    st = {m: (median(sorted(v)), max(v)) for m, v in S.items()}

    def row(m, bold=False):
        md, wr = st[m]
        e = "**" if bold else ""
        return "| %s%s%s — %s | %d | %s%.2f×%s | %.2f× |" % (
            e, m, e, LABEL[m], NPAR[m], e, md, e, wr)

    # ---- 1. routing through a predicted log K ---------------------------
    L = ["# Does routing structure through a predicted $\\log K$ help?\n",
         "The fair question is not whether chain length loses to a measured "
         "binding constant — it does — but what happens to a real QSAR: "
         "predict $\\log K$ from structure, then half-life from the "
         "*predicted* $\\log K$. That is QS3.\n",
         "| | fitted | median | worst |", "|---|---|---|---|"]
    best_s = min(STRUCT, key=lambda m: st[m][0])
    for m in ("QS1", "QK1", "QS3"):
        L.append(row(m, bold=(m == "QK1")))
    L.append("")
    q1, q3, k1 = st["QS1"][0], st["QS3"][0], st["QK1"][0]
    if abs(q3 - q1) < 0.3:
        L.append("**QS3 lands back on QS1** (%.2f× against %.2f×). Routing "
                 "through a predicted binding constant recovers nothing, "
                 "because the structure → $\\log K$ step is where the "
                 "information is lost.\n" % (q3, q1))
    else:
        L.append("**QS3 is the better of the two structure-only routes on "
                 "the median** (%.2f× against QS1's %.2f×) — but it buys "
                 "that with a third parameter and a far worse tail (%.2f× "
                 "against %.2f×). Routing through a *predicted* $\\log K$ "
                 "moves the typical compound closer and the hardest "
                 "compound much further away, which is the opposite of "
                 "what a risk assessment wants.\n"
                 % (q3, q1, st["QS3"][1], st["QS1"][1]))
    L.append("Either way it does not approach a **measured** $\\log K$: "
             "QK1 reaches %.2f× on two parameters, against %.2f× for the "
             "best structure-only model (%s). The gap is the measurement, "
             "not the functional form.\n"
             % (k1, st[best_s][0], best_s))
    (BUILD / "DESCRIPTOR_ROUTE.md").write_text("\n".join(L) + "\n")
    print("DESCRIPTOR_ROUTE.md  %d lines" % len(L))

    # ---- 2. the full grid ----------------------------------------------
    G = ["# The full descriptor grid\n",
         "All leave-one-out on the same %d compounds.\n" % len(FIT),
         "| | par | median | worst |", "|---|---|---|---|",
         "| **structure only — usable on an unmeasured compound** | | | |"]
    for m in sorted(STRUCT, key=lambda x: st[x][0]):
        G.append(row(m, bold=(m == best_s)))
    best_k = min(MEASURED, key=lambda m: st[m][0])
    G.append("| **needs a measured binding constant** | | | |")
    for m in sorted(MEASURED, key=lambda x: st[x][0]):
        G.append(row(m, bold=(m == best_k)))
    G.append(row("M1", bold=True))
    G.append("")

    # claim 1: does head group help, on either side?
    pairs = [("QS1", "QS2", "chain length"), ("QK1", "QK2", "measured $\\log K$")]
    G.append("**Does the head group earn a parameter?** ")
    bits = []
    for base, plus, what in pairs:
        d = st[plus][0] - st[base][0]
        bits.append("added to %s it makes the median %s (%.2f× → %.2f×) "
                    "and the worst case %s (%.2f× → %.2f×)"
                    % (what, "worse" if d > 0 else "better",
                       st[base][0], st[plus][0],
                       "worse" if st[plus][1] > st[base][1] else "better",
                       st[base][1], st[plus][1]))
    G.append("; ".join(bits) + ".\n")
    if st["QS2"][0] > st["QS1"][0]:
        G.append("So on the current fitted set the head group does **not** "
                 "pay on the median, on either side. An earlier version of "
                 "this section concluded the opposite — that head group was "
                 "\"the descriptor that matters\" — on a fit where QS2 beat "
                 "QS1 %.1f-fold. It no longer does, and the claim has been "
                 "withdrawn rather than restated.\n"
                 % (4.2 / 2.6))
    tail_wins = [(b, pl) for b, pl, _ in pairs if st[pl][1] < st[b][1]]
    if tail_wins:
        G.append("Where it buys anything it is a **shorter tail**, and only "
                 "on the structure-only side: %s. So a structure-only model "
                 "with a head-group term is worse typically and better in "
                 "the extreme — a real trade, not a free improvement — "
                 "while on a measured $\\log K$ it is worse on both counts "
                 "and there is no trade to weigh.\n"
                 % "; ".join("%s %.1f× → %s %.1f×"
                             % (b, st[b][1], pl, st[pl][1])
                             for b, pl in tail_wins))
    else:
        G.append("It buys nothing on either side: both the median and the "
                 "worst case get worse wherever the head group is added.\n")

    # claim 2: does any structural descriptor help a measured log K?
    worse = [m for m in MEASURED[1:] if st[m][0] > st["QK1"][0]]
    G.append("**Does any structural descriptor help a measured $\\log K$?** "
             "%s. %s\n"
             % ("No — %s all score worse than $\\log K$ alone (%s against "
                "%.2f×)" % (", ".join(worse),
                            ", ".join("%.2f×" % st[m][0] for m in worse),
                            st["QK1"][0])
                if len(worse) == len(MEASURED) - 1 else
                "Partly — %s beat $\\log K$ alone"
                % ", ".join(m for m in MEASURED[1:] if m not in worse),
                "That is the result this section was always claiming, and "
                "it is now actually true: on the previous fitted set QK2 "
                "and QK3 both beat QK1, so the claim was being made "
                "against the numbers rather than from them."
                if len(worse) == len(MEASURED) - 1 else
                "The claim made in earlier versions — that adding "
                "structure always hurts — is therefore too strong."))
    G.append("> **The ordering that matters.** Best structure-only %.2f× "
             "(%s, %d parameters); best with a measured binding constant "
             "%.2f× (%s, %d); the mechanistic chain %.2f× on **one**. "
             "Measuring $\\log K$ is worth more than any amount of "
             "structural detail, and putting it inside a mechanism is "
             "worth more again.\n"
             % (st[best_s][0], best_s, NPAR[best_s],
                st[best_k][0], best_k, NPAR[best_k], st["M1"][0]))
    (BUILD / "DESCRIPTOR_GRID.md").write_text("\n".join(G) + "\n")
    print("DESCRIPTOR_GRID.md   %d lines" % len(G))


if __name__ == "__main__":
    main()
