import unittest

from acvd.cnv import analyze_aneuploidy, aneuploidy_level, example_cnv_text, parse_segments
from acvd.model import Segment
from acvd.parts import BUILDS, default_build, n_units, unit_span

DOG_CHR1 = BUILDS["dog"]["canFam3"]["chroms"]["1"][0]
CAT_A1_CEN = BUILDS["cat"]["felCat9"]["chroms"]["A1"][1]


def example(species="dog", **kwargs):
    segments, vtype, notes, sample = parse_segments(example_cnv_text(species), species=species)
    options = dict(species=species, value_type=vtype, center=True, sample=sample, notes=notes)
    options.update(kwargs)
    return analyze_aneuploidy(segments, **options)


def call_of(result, unit):
    return next(u.call for u in result.units if u.unit == unit)


class DogExample(unittest.TestCase):
    """The shipped dog example encodes a known answer, so it pins the whole pipeline."""

    @classmethod
    def setUpClass(cls):
        cls.res = example("dog")

    def test_species_and_build_are_recorded(self):
        self.assertEqual((self.res.species, self.res.build), ("dog", "canFam3"))

    def test_score_is_the_number_of_called_units(self):
        self.assertEqual((self.res.gains, self.res.losses), (2, 3))
        self.assertEqual(self.res.score, 5)

    def test_gained_and_lost_units_match_the_encoded_values(self):
        self.assertEqual([u.unit for u in self.res.units if u.call == "gain"], ["13", "36"])
        self.assertEqual([u.unit for u in self.res.units if u.call == "loss"], ["5", "12", "19"])

    def test_partly_altered_chromosome_is_not_called(self):
        self.assertEqual(call_of(self.res, "7"), "partial")

    def test_units_are_whole_chromosomes_so_there_is_no_separate_arm_event(self):
        self.assertEqual(self.res.whole_chromosomes, [])
        self.assertTrue(any("acrocentric" in n for n in self.res.notes))

    def test_every_chromosome_is_reported_exactly_once(self):
        got = [u.unit for u in self.res.units]
        self.assertEqual(len(got), 38)
        self.assertEqual(len(set(got)), 38)
        self.assertEqual(got, [str(i) for i in range(1, 39)])

    def test_findings_are_raised_for_altered_annotated_chromosomes(self):
        headlines = [f[0] for f in self.res.findings]
        self.assertIn("13 gain: MYC and KIT (CFA13)", headlines)
        self.assertIn("12 loss: DLA class I region (CFA12)", headlines)
        self.assertIn("5 loss: TP53 (CFA5)", headlines)
        self.assertFalse(any(h.startswith("31 gain") for h in headlines))

    def test_log2_input_cannot_claim_whole_genome_doubling(self):
        self.assertFalse(self.res.wgd_suspected)
        self.assertTrue(any("doubling" in n for n in self.res.notes))


class CatExample(unittest.TestCase):
    """The cat example encodes the reported feline mammary-carcinoma signature."""

    @classmethod
    def setUpClass(cls):
        cls.res = example("cat")

    def test_species_and_build_are_recorded(self):
        self.assertEqual((self.res.species, self.res.build), ("cat", "felCat9"))

    def test_score_is_the_number_of_called_arms(self):
        self.assertEqual((self.res.gains, self.res.losses), (3, 2))
        self.assertEqual(self.res.score, 5)

    def test_gained_and_lost_arms_match_the_encoded_values(self):
        self.assertEqual([u.unit for u in self.res.units if u.call == "gain"],
                         ["A1q", "B4p", "F2q"])
        self.assertEqual([u.unit for u in self.res.units if u.call == "loss"], ["B1p", "B2p"])

    def test_partly_altered_arm_is_not_called(self):
        self.assertEqual(call_of(self.res, "C1q"), "partial")

    def test_thirty_four_arms_are_scored_and_f1_f2_have_no_p_arm(self):
        got = [u.unit for u in self.res.units]
        self.assertEqual(len(got), 34)
        self.assertEqual(len(set(got)), 34)
        self.assertNotIn("F1p", got)
        self.assertNotIn("F2p", got)

    def test_findings_are_raised_for_the_prognostic_arms(self):
        headlines = [f[0] for f in self.res.findings]
        self.assertTrue(any(h.startswith("B1p loss") for h in headlines))
        self.assertTrue(any(h.startswith("B4p gain") for h in headlines))
        self.assertTrue(any(h.startswith("F2q gain") for h in headlines))

    def test_a_single_arm_change_is_not_a_whole_chromosome_event(self):
        self.assertNotIn("B1 loss", self.res.whole_chromosomes)

    def test_both_arms_altered_reports_a_whole_chromosome_event(self):
        length, cen = BUILDS["cat"]["felCat9"]["chroms"]["D2"]
        segments = [Segment("D2", 0, length, 0.5),
                    Segment("A1", 0, BUILDS["cat"]["felCat9"]["chroms"]["A1"][0], 0.0)]
        res = analyze_aneuploidy(segments, "cat", value_type="log2", center=False)
        self.assertEqual(res.whole_chromosomes, ["D2 gain"])
        self.assertGreater(cen, 0)

    def test_the_q_arm_of_an_acrocentric_cat_chromosome_stands_alone(self):
        length = BUILDS["cat"]["felCat9"]["chroms"]["F1"][0]
        segments = [Segment("F1", 0, length, 0.5),
                    Segment("A1", 0, BUILDS["cat"]["felCat9"]["chroms"]["A1"][0], 0.0)]
        res = analyze_aneuploidy(segments, "cat", value_type="log2", center=False)
        self.assertEqual(call_of(res, "F1q"), "gain")
        self.assertEqual(res.whole_chromosomes, [])


class CallRule(unittest.TestCase):
    """A unit is called at 80% of its covered length, neutral at 20% or less.

    The fractions are built out of exact hundredths of the unit, so the boundary cases are
    exactly 80% and exactly 20% rather than a rounded approximation of them.
    """

    def unit_with(self, species, unit, percent):
        chrom, lo, hi = unit_span(species, default_build(species), unit)
        step = (hi - lo) // 100
        cut, end = lo + percent * step, lo + 100 * step
        segments = [Segment(chrom, lo, cut, 0.5), Segment(chrom, cut, end, 0.0)]
        return call_of(analyze_aneuploidy(segments, species, value_type="log2", center=False),
                       unit)

    def dog_unit_with(self, percent):
        return self.unit_with("dog", "1", percent)

    def cat_arm_with(self, percent):
        return self.unit_with("cat", "A1p", percent)

    def test_exactly_eighty_percent_is_called(self):
        self.assertEqual(self.dog_unit_with(80), "gain")
        self.assertEqual(self.cat_arm_with(80), "gain")

    def test_just_under_eighty_percent_is_partial(self):
        self.assertEqual(self.dog_unit_with(79), "partial")
        self.assertEqual(self.cat_arm_with(79), "partial")

    def test_twenty_percent_or_less_is_neutral(self):
        self.assertEqual(self.dog_unit_with(20), "neutral")
        self.assertEqual(self.cat_arm_with(20), "neutral")

    def test_just_over_twenty_percent_is_partial(self):
        self.assertEqual(self.dog_unit_with(21), "partial")
        self.assertEqual(self.cat_arm_with(21), "partial")

    def test_thin_coverage_is_reported_as_no_data(self):
        segments = [Segment("1", 0, int(0.4 * DOG_CHR1), 0.5)]
        self.assertEqual(call_of(analyze_aneuploidy(segments, "dog", value_type="log2",
                                                    center=False), "1"), "no data")

    def test_a_cat_arm_is_scored_against_its_own_length_not_the_chromosome(self):
        # A segment covering only the p arm leaves the q arm with no data.
        segments = [Segment("A1", 0, CAT_A1_CEN, 0.5)]
        res = analyze_aneuploidy(segments, "cat", value_type="log2", center=False)
        self.assertEqual(call_of(res, "A1p"), "gain")
        self.assertEqual(call_of(res, "A1q"), "no data")


class Baselines(unittest.TestCase):
    def test_copy_number_input_centres_on_the_genome_median(self):
        # Three diploid chromosomes outweigh the one at four copies, so the median is 2.
        segments = [Segment("1", 0, DOG_CHR1, 4.0)] + [
            Segment(c, 0, BUILDS["dog"]["canFam3"]["chroms"][c][0], 2.0)
            for c in ("2", "3", "4")]
        result = analyze_aneuploidy(segments, "dog", value_type="cn")
        self.assertIn("median", result.baseline_desc)
        self.assertEqual(call_of(result, "1"), "gain")

    def test_explicit_ploidy_overrides_the_median(self):
        segments = [Segment("1", 0, DOG_CHR1, 4.0),
                    Segment("2", 0, BUILDS["dog"]["canFam3"]["chroms"]["2"][0], 4.0)]
        result = analyze_aneuploidy(segments, "dog", value_type="cn", ploidy=2.0)
        self.assertIn("given", result.baseline_desc)
        self.assertEqual(call_of(result, "1"), "gain")

    def test_high_baseline_copy_number_suspects_genome_doubling(self):
        segments = [Segment(c, 0, BUILDS["dog"]["canFam3"]["chroms"][c][0], 4.0)
                    for c in ("1", "2", "3")]
        self.assertTrue(analyze_aneuploidy(segments, "dog", value_type="cn").wgd_suspected)

    def test_centring_log2_ratios_can_change_the_calls(self):
        segments = [Segment("1", 0, DOG_CHR1, 0.5),
                    Segment("2", 0, BUILDS["dog"]["canFam3"]["chroms"]["2"][0], 0.5)]
        self.assertEqual(call_of(analyze_aneuploidy(segments, "dog", value_type="log2",
                                                    center=False), "1"), "gain")
        self.assertEqual(call_of(analyze_aneuploidy(segments, "dog", value_type="log2",
                                                    center=True), "1"), "neutral")

    def test_sparse_input_notes_that_the_score_is_a_lower_bound(self):
        result = analyze_aneuploidy([Segment("1", 0, DOG_CHR1, 0.5)], "dog", value_type="log2",
                                    center=False)
        self.assertTrue(any("lower bound" in n for n in result.notes))
        self.assertTrue(any(str(n_units("dog", "canFam3")) in n for n in result.notes))


class Validation(unittest.TestCase):
    def test_thresholds_must_straddle_zero(self):
        for gain, loss in ((0.2, 0.1), (-0.2, -0.3), (0.0, -0.2)):
            with self.assertRaises(ValueError):
                analyze_aneuploidy([Segment("1", 0, 1000, 0.0)], "dog", gain=gain, loss=loss)

    def test_unknown_build_is_rejected(self):
        with self.assertRaises(ValueError):
            analyze_aneuploidy([Segment("1", 0, 1000, 0.0)], "dog", build="canFam4")

    def test_a_build_from_the_other_species_is_rejected(self):
        with self.assertRaises(ValueError):
            analyze_aneuploidy([Segment("1", 0, 1000, 0.0)], "dog", build="felCat9")

    def test_unknown_species_is_rejected(self):
        with self.assertRaises(ValueError):
            analyze_aneuploidy([Segment("1", 0, 1000, 0.0)], "ferret")

    def test_ploidy_must_be_positive(self):
        for ploidy in (0, -1.0):
            with self.assertRaises(ValueError):
                analyze_aneuploidy([Segment("1", 0, DOG_CHR1, 2.0)], "dog", value_type="cn",
                                   ploidy=ploidy)

    def test_segments_outside_the_build_are_an_error_naming_both_karyotypes(self):
        with self.assertRaises(ValueError) as caught:
            analyze_aneuploidy([Segment("A1", 0, 1000, 0.5)], "dog")
        message = str(caught.exception)
        self.assertIn("1 to 38", message)
        self.assertIn("A1 to F2", message)

    def test_segment_coordinates_are_clipped_to_the_chromosome(self):
        segments = [Segment("38", 0, 10 ** 9, 0.5),
                    Segment("1", 0, DOG_CHR1, 0.0)]
        res = analyze_aneuploidy(segments, "dog", value_type="log2", center=False)
        unit = next(u for u in res.units if u.unit == "38")
        self.assertEqual(unit.call, "gain")
        self.assertAlmostEqual(unit.coverage, 1.0, places=6)


class Spans(unittest.TestCase):
    def test_dog_unit_spans_cover_the_chromosome_exactly_once(self):
        for chrom, (length, _cen) in BUILDS["dog"]["canFam3"]["chroms"].items():
            self.assertEqual(unit_span("dog", "canFam3", chrom), (chrom, 0, length))

    def test_cat_arm_spans_tile_each_chromosome(self):
        for chrom, (length, cen) in BUILDS["cat"]["felCat9"]["chroms"].items():
            if chrom in BUILDS["cat"]["felCat9"]["no_p"]:
                self.assertEqual(unit_span("cat", "felCat9", chrom + "q"), (chrom, cen, length))
                continue
            p = unit_span("cat", "felCat9", chrom + "p")
            q = unit_span("cat", "felCat9", chrom + "q")
            self.assertEqual(p[1], 0)
            self.assertEqual(p[2], q[1])
            self.assertEqual(q[2], length)


class Levels(unittest.TestCase):
    def test_bins(self):
        self.assertEqual(aneuploidy_level(0), "low")
        self.assertEqual(aneuploidy_level(2), "low")
        self.assertEqual(aneuploidy_level(3), "intermediate")
        self.assertEqual(aneuploidy_level(9), "intermediate")
        self.assertEqual(aneuploidy_level(10), "high")


if __name__ == "__main__":
    unittest.main()
