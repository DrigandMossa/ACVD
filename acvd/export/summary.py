"""Human-readable text summary of a design."""

from ..model import Design
from ..parts.species import REGULATORY, species_label
from ..parts.strategies import STRATEGIES


def to_summary(d: Design) -> str:
    lines = [d.name, "=" * len(d.name),
             "Species: %s    Vector: %s    Strategy: %s    Size: %s bp"
             % (species_label(d.species), d.vector, STRATEGIES[d.strategy]["name"],
                format(d.total, ",")),
             "", "%-8s %-14s %7s  %s" % ("id", "position", "bp", "element")]
    for f in d.features:
        # f.custom is set when the sequence came from the user, either as --seq/--target or as
        # an --override.  It used to be inferred from the absence of N, which quietly withheld
        # the credit from a pasted sequence that contained a single ambiguous base.
        note = "  (your sequence)" if f.custom else ""
        lines.append("%-8s %-14s %7d  %s%s" % (f.id, "%d..%d" % (f.start, f.end), f.length, f.name, note))
    lines += ["", "Design checks"] + ["  [%s] %s" % (lv, tx) for lv, tx in d.messages]
    if d.basis:
        lines += ["", "Design basis", d.basis]
    lines += ["", "Elements written as N have a typical length only. Supply verified sequences with",
              "--override ID=SEQUENCE (ids are in the first column) or --seq for the insert, and use",
              "sequences from your own species rather than the human orthologue.",
              "", "Regulatory", REGULATORY]
    return "\n".join(lines) + "\n"
