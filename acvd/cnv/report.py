"""Text and TSV reports for the copy-number analysis, plus the synthetic example files."""

import os
import re
from typing import List

from ..model import AneuploidyResult, Recommendation
from ..parts.genome import (BI_ARMED, BUILDS, EXAMPLE_PARTIAL, EXAMPLE_UNIT_VALUES, n_units,
                            unit_mode, unit_span, units)
from ..parts.species import REGULATORY, default_build, species_label
from ..parts.strategies import STRATEGIES
from ..parts.tumors import TUMORS
from ..seqops import count_noun
from .advice import gene_table_gap, matching_tumors
from .analysis import aneuploidy_level, level_basis


def unit_word(species: str, build: str = "", plural: bool = False) -> str:
    """What a scored unit is called for this species and build."""
    build = build or default_build(species)
    mode = unit_mode(species, build)
    if mode == "chromosome":
        return "whole chromosomes" if plural else "whole chromosome"
    if mode == "arm":
        return "arms" if plural else "arm"
    return "chromosomes and arms" if plural else "chromosome or arm"


def aneuploidy_report(res: AneuploidyResult, recs: List[Recommendation]) -> str:
    def units_with(call: str) -> str:
        return ", ".join(u.unit for u in res.units if u.call == call) or "none"

    label = species_label(res.species)
    word = unit_word(res.species, res.build, plural=True)
    scorable = n_units(res.species, res.build)
    title = "Copy-number analysis" + (": " + res.sample if res.sample else "")
    lines = [title, "=" * len(title),
             "Species: %s. Genome build %s. Input: %s; %s."
             % (label, BUILDS[res.species][res.build]["label"],
                "copy number" if res.value_type == "cn" else "log2 ratios", res.baseline_desc),
             "Scored units: %s (%d of them)." % (word, n_units(res.species, res.build)),
             "",
             "Aneuploidy score: %d of %d scorable %s, %.0f%% of the karyotype (%s, %s). "
             "Level: %s (orientation only; %s)."
             % (res.score, scorable, word, 100.0 * res.score / scorable if scorable else 0.0,
                count_noun(res.gains, "gain"), count_noun(res.losses, "loss", "losses"),
                aneuploidy_level(res.score, scorable), level_basis(scorable)),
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
    # The withheld-suggestion texts and the gene-table gap get sections of their own below, so
    # they are left out here rather than printed twice.
    said_elsewhere = set(res.gated) | {gene_table_gap(res.species)}
    lines += ["Note: " + n for n in res.notes if n not in said_elsewhere]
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
    if res.gated:
        lines += ["", "Suggestions withheld"]
        lines += ["  - " + text for text in res.gated]
    gap = gene_table_gap(res.species)
    if gap:
        lines += ["", "No gene-directed suggestion for the %s" % label.lower(), "  " + gap]
    lines += ["", "Recommended designs (use --design-from-cnv N, or the button in the window)"]
    for i, r in enumerate(recs, 1):
        lines += ["  %d. %s: %s [%s]" % (i, r.title, r.gene, STRATEGIES[r.strategy]["name"]),
                  "     " + r.reason]
    lines += ["", "Limits",
              "  - Calls from segments are a screen. Confirm with purity- and ploidy-corrected, "
              "allele-specific data.",
              "  - %s" % _karyotype_limit(res.species, res.build),
              "  - The score counts the units of this karyotype, and the three karyotypes do not "
              "have the same number of them (dog 38, cat 34, horse 31, against 39 human "
              "autosomal arms). The level above is read against cuts scaled to this karyotype; "
              "a raw score still should not be compared between species.",
              "  - The vector cannot sense aneuploidy. Selectivity comes from delivery and the "
              "promoter.",
              "  - Aneuploid cells also occur in some normal tissues. Test expression and killing "
              "in normal %s cells." % label.lower(),
              "  - Suggestions follow documented %s gene locations and published veterinary "
              "associations. They do not predict response." % label.lower(),
              "", "Regulatory", "  " + REGULATORY]
    return "\n".join(lines) + "\n"


def _karyotype_limit(species: str, build: str = "") -> str:
    build = build or default_build(species)
    bi = BI_ARMED.get(species, set())
    total = len(BUILDS[species][build]["chroms"])
    if not bi:
        return ("Every %s autosome is acrocentric, so there is no short arm to score and a call "
                "here is a whole-chromosome call. Focal events inside a chromosome will not show "
                "up as a call." % species_label(species).lower())
    if unit_mode(species, build) == "chromosome":
        return ("%d of the %d %s autosomes are bi-armed, but %s annotates no centromere "
                "positions, so every chromosome is scored whole. A change confined to one arm of "
                "a bi-armed chromosome will read as partial rather than as a gain or a loss."
                % (len(bi), total, species_label(species).lower(),
                   BUILDS[species][build]["label"]))
    missing = sorted(BUILDS[species][build]["no_p"], key=_sort_key)
    return ("%s %s carry their centromere at the start of the assembly, so they have no scorable "
            "short arm and only their q arms are counted."
            % (species_label(species), " and ".join(missing)))


def _sort_key(name: str):
    return (len(name), name)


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
    The horse file carries only the ECA25 Grey-locus gain, because that is the one equine
    copy-number change with a documented mechanism; its other values are padding.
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
