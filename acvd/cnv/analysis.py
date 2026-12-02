"""Chromosome-level and arm-level gain/loss calling, and the aneuploidy score.

The unit that gets scored is decided per chromosome rather than per species: a chromosome
the assembly gives a centromere for is split into arms, one it does not is scored whole.
That makes the dog whole-chromosome throughout, the cat arm-level throughout, and the horse
whole-chromosome because EquCab3.0 annotates no centromeres even though ECA1 to ECA13 have
two arms.  A build may also be a mixture of the two.  See parts/genome.py for the karyotypes.
"""

import math
from typing import Dict, List, Optional

from ..model import AneuploidyResult, Segment, UnitResult
from ..parts.genome import (BI_ARMED, BUILDS, UNIT_NOTES, n_units, unit_mode, unit_span, units,
                            units_of)
from ..parts.species import SPECIES, default_build, species_label
from ..seqops import pick
from .segments import weighted_median


def aneuploidy_level(score: int) -> str:
    """Rough orientation bins only; compare with the distribution for your tumour type.

    The bins are the ones used for the 39 scorable autosomal arms in human work.  The dog
    has 38 scorable units, the cat 34 and the horse 31, close enough that the same bins
    carry over, but they are an orientation and not a diagnosis.
    """
    return "low" if score <= 2 else ("intermediate" if score <= 9 else "high")


def _naming(species: str, build: str) -> str:
    """How this species names its autosomes, for the error below: '1 to 38', 'A1 to F2'."""
    names = list(BUILDS[species][build]["chroms"])
    return "%s to %s" % (names[0], names[-1])


def analyze_aneuploidy(segments: List[Segment], species: str = "dog", build: str = "",
                       value_type: str = "log2", ploidy: Optional[float] = None,
                       center: bool = True, gain: float = 0.2, loss: float = -0.2,
                       sample: str = "", notes: Optional[List[str]] = None) -> AneuploidyResult:
    """Call gains and losses per karyotype unit and compute an aneuploidy score.

    A unit is called gained or lost when at least 80% of its covered length changes in one
    direction, and neutral when at most 20% does.  The score is the number of gained or lost
    units.  The 80/20 rule follows the arm-level convention used in human pan-cancer work;
    what changes between species is the unit it is applied to.
    """
    species = pick(species, SPECIES, "species")
    build = pick(build or default_build(species), BUILDS[species],
                 "genome build for the %s" % species_label(species).lower())
    value_type = pick(value_type, ["cn", "log2"], "value type")
    if not (gain > 0 > loss):
        raise ValueError("The gain threshold must be above 0 and the loss threshold below 0.")
    spec = BUILDS[species][build]
    dims = spec["chroms"]
    notes = list(notes or [])
    by_chrom: Dict[str, List[Segment]] = {}
    for s in segments:
        if s.chrom in dims:
            a, b = max(0, s.start), min(dims[s.chrom][0], s.end)
            if b > a:
                by_chrom.setdefault(s.chrom, []).append(Segment(s.chrom, a, b, s.value))
    clipped = [s for segs in by_chrom.values() for s in segs]
    if not clipped:
        raise ValueError("No autosomal segments overlap the %s chromosomes of %s. Check the "
                         "species and the genome build, and check the chromosome names: this "
                         "species uses %s."
                         % (species_label(species).lower(), spec["label"], _naming(species, build)))

    weights = [(s.value, s.end - s.start) for s in clipped]
    if value_type == "cn":
        base = (float(ploidy) if ploidy is not None
                else float(max(1, round(weighted_median(weights)))))
        if base <= 0:
            raise ValueError("Ploidy must be above 0.")
        desc = "baseline copy number %g (%s)" % (base, "given" if ploidy else "genome-wide median")

        def to_lr(v: float) -> float:
            return math.log2(max(v, 0.1) / base)
    else:
        centre = weighted_median(weights) if center else 0.0
        desc = "log2 ratios centred on %+.3f" % centre if center else "log2 ratios, not centred"

        def to_lr(v: float) -> float:
            return v - centre
        base = 2.0
        notes.append("Log2 ratios cannot show absolute ploidy, so whole-genome doubling cannot be "
                     "called." + (" The --ploidy value is only used with copy-number input."
                                  if ploidy else ""))

    results: List[UnitResult] = []
    for unit in units(species, build):
        chrom, lo, hi = unit_span(species, build, unit)
        cov = g = l = 0
        weighted = 0.0
        for s in by_chrom.get(chrom, []):
            ov = min(s.end, hi) - max(s.start, lo)
            if ov <= 0:
                continue
            r = to_lr(s.value)
            cov += ov
            weighted += r * ov
            if r >= gain:
                g += ov
            elif r <= loss:
                l += ov
        cov_eff = min(cov, hi - lo)
        fg, fl = (min(g / cov, 1.0), min(l / cov, 1.0)) if cov else (0.0, 0.0)
        coverage = cov_eff / (hi - lo) if hi > lo else 0.0
        if coverage < 0.5:
            call = "no data"
        elif fg >= 0.8:
            call = "gain"
        elif fl >= 0.8:
            call = "loss"
        elif max(fg, fl) <= 0.2:
            call = "neutral"
        else:
            call = "partial"
        results.append(UnitResult(unit, coverage, weighted / cov if cov else 0.0, fg, fl, call))

    by_unit = {u.unit: u for u in results}
    whole: List[str] = []
    for chrom in dims:
        sides = [by_unit[u].call for u in units_of(species, build, chrom)]
        if len(sides) < 2:
            # Scored whole, or with no scorable p arm, so the single call stands alone and
            # reporting it again as a whole-chromosome event would just repeat it.
            continue
        for direction in ("gain", "loss"):
            if all(c == direction for c in sides):
                whole.append("%s %s" % (chrom, direction))
    gains = sum(u.call == "gain" for u in results)
    losses = sum(u.call == "loss" for u in results)
    covered = sum(s.end - s.start for s in clipped)
    altered = sum(s.end - s.start for s in clipped
                  if to_lr(s.value) >= gain or to_lr(s.value) <= loss)
    calls = {u.unit: u.call for u in results}
    findings = [("%s %s: %s" % (unit, direction, label), note)
                for unit, direction, label, note in UNIT_NOTES[species]
                if calls.get(unit) == direction]
    total_units = n_units(species, build)
    with_data = sum(u.call != "no data" for u in results)
    if with_data < max(10, total_units // 2):
        notes.append("Only %d of the %d scorable units had enough data, so the score is a lower "
                     "bound." % (with_data, total_units))
    if gains + losses < 3:
        notes.append("Few events were found. Check the baseline or ploidy before relying on the "
                     "aneuploidy-directed choices below.")
    mode = unit_mode(species, build)
    if mode == "chromosome":
        bi = BI_ARMED.get(species, set())
        if bi:
            notes.append("%d of the %d %s autosomes are bi-armed, but %s annotates no centromere "
                         "positions, so there are no coordinates to split them on and every unit "
                         "here is a whole chromosome. A change confined to one arm of a bi-armed "
                         "chromosome will show up as partial rather than as a call."
                         % (len(bi), len(dims), species_label(species).lower(), spec["label"]))
        else:
            notes.append("Every %s autosome is acrocentric, so each unit here is a whole "
                         "chromosome rather than an arm." % species_label(species).lower())
    elif mode == "mixed":
        notes.append("This karyotype is scored as a mixture: the chromosomes with a centromere "
                     "position are split into arms and the rest are scored whole.")
    return AneuploidyResult(sample, species, build, value_type, desc, results, whole, gains,
                            losses, 100.0 * altered / covered, value_type == "cn" and base >= 3,
                            findings, notes)
