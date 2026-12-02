"""Text and TSV reports for the copy-number analysis, plus the synthetic example files."""

import os
import re
from typing import List

from ..model import AneuploidyResult, Recommendation
from ..parts.genome import (BUILDS, EXAMPLE_PARTIAL, EXAMPLE_UNIT_VALUES, n_units, unit_span,
                            units)
from ..parts.species import REGULATORY, default_build, species_label
from ..parts.strategies import STRATEGIES
from ..parts.tumors import TUMORS
from .advice import matching_tumors
from .analysis import aneuploidy_level


def unit_word(species: str, build: str = "", plural: bool = False) -> str:
    """What a scored unit is called for this species."""
    build = build or default_build(species)
    if BUILDS[species][build]["mode"] == "chromosome":
        return "whole chromosomes" if plural else "whole chromosome"
    return "arms" if plural else "arm"


def aneuploidy_report(res: AneuploidyResult, recs: List[Recommendation]) -> str:
    def units_with(call: str) -> str:
        return ", ".join(u.unit for u in res.units if u.call == call) or "none"

    label = species_label(res.species)
    word = unit_word(res.species, res.build, plural=True)
    title = "Copy-number analysis" + (": " + res.sample if res.sample else "")
    lines = [title, "=" * len(title),
             "Species: %s. Genome build %s. Input: %s; %s."
             % (label, BUILDS[res.species][res.build]["label"],
                "copy number" if res.value_type == "cn" else "log2 ratios", res.baseline_desc),
             "Scored units: %s (%d of them)." % (word, n_units(res.species, res.build)),
             "",
             "Aneuploidy score: %d of %d scorable %s (%d gains, %d losses). Level: %s "
             "(orientation only)."
             % (res.score, n_units(res.species, res.build), word, res.gains, res.losses,
                aneuploidy_level(res.score)),
             "Fraction of the covered genome gained or lost: %.0f%%." % res.fga,
             "Gained: " + units_with("gain"),
             "Lost: " + units_with("loss")]
    if res.whole_chromosomes:
        lines.append("Whole-chromosome events: " + ", ".join(res.whole_chromosomes))
    lines.append("Partly altered, not called (20 to 80%% of the %s): "
                 % unit_word(res.species, res.build) + units_with("partial"))
    lines.append("Not enough data (under 50%% of the %s covered): "
                 % unit_word(res.species, res.build) + units_with("no data"))
    if res.wgd_suspected:
        lines.append("The baseline copy number is 3 or more, which suggests whole-genome doubling.")
    lines += ["Note: " + n for n in res.notes]
    if res.findings:
        lines += ["", "What is known about these units in the %s" % label.lower()]
        lines += ["  - %s. %s" % f for f in res.findings]
    matches = matching_tumors(res)
    if matches:
        lines += ["", "Tumour types whose reported signature this sample partly matches"]
        for key, hit, total in matches:
            lines.append("  - %s: %d of %d reported changes present."
                         % (TUMORS[res.species][key]["label"], hit, total))
        lines.append("    A copy-number signature is weak evidence on its own, and the commonest "
                     "changes are shared by many tumours. Use it as a prompt, not a diagnosis.")
    lines += ["", "Recommended designs (use --design-from-cnv N, or the button in the window)"]
    for i, r in enumerate(recs, 1):
        lines += ["  %d. %s: %s [%s]" % (i, r.title, r.gene, STRATEGIES[r.strategy]["name"]),
                  "     " + r.reason]
    lines += ["", "Limits",
              "  - Calls from segments are a screen. Confirm with purity- and ploidy-corrected, "
              "allele-specific data.",
              "  - %s" % BUILDS[res.species][res.build].get("note", _karyotype_limit(res.species)),
              "  - The vector cannot sense aneuploidy. Selectivity comes from delivery and the "
              "promoter.",
              "  - Aneuploid cells also occur in some normal tissues. Test expression and killing "
              "in normal %s cells." % label.lower(),
              "  - Suggestions follow documented %s gene locations and published veterinary "
              "associations. They do not predict response." % label.lower(),
              "", "Regulatory", "  " + REGULATORY]
    return "\n".join(lines) + "\n"


def _karyotype_limit(species: str) -> str:
    if species == "dog":
        return ("Every canine autosome is acrocentric, so there is no short arm to score and a "
                "call here is a whole-chromosome call. Focal events inside a chromosome will not "
                "show up as a call.")
    return ("Feline F1 and F2 carry their centromere at the start of the assembly, so they have no "
            "scorable short arm and only their q arms are counted.")


def units_tsv(res: AneuploidyResult) -> str:
    rows = ["unit\tcoverage\tmean_log2_ratio\tfraction_gain\tfraction_loss\tcall"]
    rows += ["%s\t%.3f\t%.3f\t%.3f\t%.3f\t%s"
             % (u.unit, u.coverage, u.mean_lr, u.frac_gain, u.frac_loss, u.call)
             for u in res.units]
    return "\n".join(rows) + "\n"


def write_aneuploidy_files(res: AneuploidyResult, recs: List[Recommendation], outdir: str,
                           stem: str) -> List[str]:
    os.makedirs(outdir, exist_ok=True)
    stem = re.sub(r"[^\w.-]+", "_", stem).strip("_") or "sample"
    paths = []
    for suffix, text in (("_aneuploidy.txt", aneuploidy_report(res, recs)),
                         ("_units.tsv", units_tsv(res))):
        path = os.path.join(outdir, stem + suffix)
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        paths.append(path)
    return paths


def example_cnv_text(species: str = "dog", build: str = "") -> str:
    """A synthetic segment file for trying the analysis. It is not patient data.

    Each species' example encodes published signatures for that species, so the answer is
    known in advance: the dog file carries the canine urothelial-carcinoma pattern (gain of
    CFA13 and CFA36 with loss of CFA19) together with the recurrent lymphoma and mast cell
    tumour changes, and the cat file carries the feline mammary-carcinoma prognostic pattern.
    """
    build = build or default_build(species)
    values = EXAMPLE_UNIT_VALUES[species]
    partial = EXAMPLE_PARTIAL[species]
    lines = ["# Synthetic example for testing only. This is not patient data.",
             "# Species: %s, genome build %s." % (species_label(species),
                                                  BUILDS[species][build]["label"]),
             "chrom\tstart\tend\tlog2"]
    for unit in units(species, build):
        chrom, lo, hi = unit_span(species, build, unit)
        if unit == partial:                   # only 60% altered, so it stays uncalled
            cut = lo + int(0.6 * (hi - lo))
            lines += ["%s\t%d\t%d\t-0.50" % (chrom, lo, cut),
                      "%s\t%d\t%d\t0.02" % (chrom, cut, hi)]
        else:
            lines.append("%s\t%d\t%d\t%.2f" % (chrom, lo, hi, values.get(unit, 0.02)))
    return "\n".join(lines) + "\n"
