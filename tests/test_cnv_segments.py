import unittest

from acvd.cnv import norm_chrom, parse_segments, weighted_median

HORSE_HEADER = "chrom\tstart\tend\tlog2\nchr25\t1\t1000\t0.5\nchr14\t1\t1000\t-0.4\n"
HEADER = "chromosome\tloc.start\tloc.end\tseg.mean\nchr1\t1\t1000\t0.5\nchr2\t1\t1000\t-0.4\n"
CAT_HEADER = "chrom\tstart\tend\tlog2\nchrA1\t1\t1000\t0.5\nchrB2\t1\t1000\t-0.4\n"


class DogChromosomeNames(unittest.TestCase):
    def test_strips_chr_and_cfa_prefixes_case_insensitively(self):
        for name in ("chr7", "CHR7", "cfa7", "CFA 7", "CFA-7", " 7 "):
            self.assertEqual(norm_chrom(name, "dog"), "7", name)

    def test_all_thirty_eight_autosomes_are_accepted(self):
        for i in range(1, 39):
            self.assertEqual(norm_chrom("chr%d" % i, "dog"), str(i))

    def test_leading_zeros_are_dropped(self):
        self.assertEqual(norm_chrom("chr07", "dog"), "7")

    def test_sex_chromosome_aliases_follow_the_canine_numbering(self):
        # CFA39 is the X and CFA40 the Y, so a numbered file maps the same way.
        self.assertEqual(norm_chrom("39", "dog"), "X")
        self.assertEqual(norm_chrom("40", "dog"), "Y")
        self.assertEqual(norm_chrom("chrX", "dog"), "X")

    def test_beyond_the_dog_karyotype_and_unplaced_contigs_are_dropped(self):
        for name in ("chr41", "chr99", "chr0", "chrM", "MT", "chr1_random", "A1", ""):
            self.assertIsNone(norm_chrom(name, "dog"), name)


class CatChromosomeNames(unittest.TestCase):
    def test_letter_names_are_accepted_with_or_without_a_prefix(self):
        for name in ("chrA1", "FCA A1", "a1", "A1", "fca_a1"):
            self.assertEqual(norm_chrom(name, "cat"), "A1", name)

    def test_all_eighteen_autosomes_are_accepted(self):
        names = ["A1", "A2", "A3", "B1", "B2", "B3", "B4", "C1", "C2", "D1", "D2", "D3", "D4",
                 "E1", "E2", "E3", "F1", "F2"]
        for name in names:
            self.assertEqual(norm_chrom(name, "cat"), name)
        self.assertEqual(len(names), 18)

    def test_numbers_are_not_cat_chromosome_names(self):
        for name in ("1", "chr13", "A5", "G1", "chrM"):
            self.assertIsNone(norm_chrom(name, "cat"), name)

    def test_sex_chromosomes_are_recognised(self):
        self.assertEqual(norm_chrom("chrX", "cat"), "X")
        self.assertEqual(norm_chrom("Y", "cat"), "Y")

class HorseChromosomeNames(unittest.TestCase):
    def test_strips_chr_and_eca_prefixes_case_insensitively(self):
        for name in ("chr7", "CHR7", "eca7", "ECA 7", "ECA-7", " 7 "):
            self.assertEqual(norm_chrom(name, "horse"), "7", name)

    def test_all_thirty_one_autosomes_are_accepted(self):
        for i in range(1, 32):
            self.assertEqual(norm_chrom("chr%d" % i, "horse"), str(i))

    def test_sex_chromosome_aliases_follow_the_equine_numbering(self):
        # ECA32 is the X and ECA33 the Y, one past the 31 autosomes.
        self.assertEqual(norm_chrom("32", "horse"), "X")
        self.assertEqual(norm_chrom("33", "horse"), "Y")
        self.assertEqual(norm_chrom("chrX", "horse"), "X")

    def test_beyond_the_horse_karyotype_is_dropped(self):
        # 34 past the Y, and 38 is a dog chromosome that the horse does not have.
        for name in ("chr34", "chr38", "chr0", "chrM", "A1", ""):
            self.assertIsNone(norm_chrom(name, "horse"), name)

    def test_the_prefixes_of_the_other_species_are_still_stripped(self):
        # A file labelled with the wrong prefix but the right numbers is a mislabelled file,
        # not an unreadable one, so the number is taken and the species decides the range.
        self.assertEqual(norm_chrom("cfa7", "horse"), "7")
        self.assertEqual(norm_chrom("eca7", "dog"), "7")


class WhichProblemTheMessageBlames(unittest.TestCase):
    """A file that yields no segments can fail for two different reasons. Say which."""

    def test_zero_length_rows_are_not_blamed_on_the_chromosome_names(self):
        with self.assertRaises(ValueError) as caught:
            parse_segments("chrom\tstart\tend\tlog2\nchr1\t5\t5\t0.5\n", species="dog")
        message = str(caught.exception)
        self.assertIn("start equal to end", message)
        self.assertNotIn("chromosome names", message)
        self.assertNotIn("--species", message)

    def test_unknown_names_are_blamed_on_the_chromosome_names(self):
        with self.assertRaises(ValueError) as caught:
            parse_segments("chrom\tstart\tend\tlog2\nchrZZ\t0\t100\t0.5\n", species="dog")
        message = str(caught.exception)
        self.assertIn("chromosome names", message)
        self.assertIn("chrZZ", message)
        self.assertIn("--species", message)

    def test_a_mixed_file_reports_the_names_and_counts_the_empty_rows_separately(self):
        with self.assertRaises(ValueError) as caught:
            parse_segments("chrom\tstart\tend\tlog2\nchr1\t5\t5\t0.5\n"
                           "chrZZ\t0\t100\t0.5\n", species="dog")
        message = str(caught.exception)
        self.assertIn("chrZZ", message)
        self.assertNotIn("chr1", message)      # chr1 is a real dog chromosome; don't accuse it
        self.assertIn("zero-length", message)

    def test_the_naming_hint_covers_all_three_species_and_reads_as_a_sentence(self):
        with self.assertRaises(ValueError) as caught:
            parse_segments("chrom\tstart\tend\tlog2\nchrZZ\t0\t100\t0.5\n", species="dog")
        message = str(caught.exception)
        for naming in ("1 to 38", "1 to 31", "A1 to F2"):
            self.assertIn(naming, message)
        self.assertNotIn(". the ", message)    # the hint used to start a sentence lower-case


class SpeciesMismatch(unittest.TestCase):
    def test_an_unknown_species_is_rejected(self):
        with self.assertRaises(ValueError):
            norm_chrom("A1", "ferret")


class WeightedMedian(unittest.TestCase):
    def test_weights_dominate_the_value_order(self):
        self.assertEqual(weighted_median([(0.0, 1), (1.0, 100)]), 1.0)

    def test_equal_weights_give_the_middle_value(self):
        self.assertEqual(weighted_median([(1.0, 10), (2.0, 10), (3.0, 10)]), 2.0)

    def test_zero_weights_are_ignored_and_empty_is_zero(self):
        self.assertEqual(weighted_median([(5.0, 0)]), 0.0)
        self.assertEqual(weighted_median([]), 0.0)


class Headers(unittest.TestCase):
    def test_recognises_dnacopy_style_column_aliases(self):
        segments, vtype, _notes, sample = parse_segments(HEADER)
        self.assertEqual(vtype, "log2")
        self.assertEqual(sample, "")
        self.assertEqual([(s.chrom, s.start, s.end, s.value) for s in segments],
                         [("1", 1, 1000, 0.5), ("2", 1, 1000, -0.4)])

    def test_cat_names_are_kept_when_the_species_is_the_cat(self):
        segments, _vt, _n, _s = parse_segments(CAT_HEADER, species="cat")
        self.assertEqual([s.chrom for s in segments], ["A1", "B2"])

    def test_horse_names_are_kept_when_the_species_is_the_horse(self):
        segments, _vt, _n, _s = parse_segments(HORSE_HEADER, species="horse")
        self.assertEqual([s.chrom for s in segments], ["25", "14"])

    def test_a_horse_file_read_as_a_cat_file_is_an_error_and_not_an_empty_result(self):
        with self.assertRaises(ValueError) as caught:
            parse_segments(HORSE_HEADER, species="cat")
        self.assertIn("cat chromosomes", str(caught.exception))

    def test_cat_names_are_dropped_when_the_species_is_the_dog(self):
        with self.assertRaises(ValueError):
            parse_segments(CAT_HEADER, species="dog")

    def test_comma_separated_input(self):
        segments, _vt, _n, _s = parse_segments("chrom,start,end,log2\n1,1,500,0.3\n")
        self.assertEqual(len(segments), 1)

    def test_whitespace_separated_input(self):
        segments, _vt, _n, _s = parse_segments("chrom start end log2\n1 1 500 0.3\n")
        self.assertEqual(len(segments), 1)

    def test_comment_lines_are_skipped(self):
        segments, _vt, _n, _s = parse_segments("# a note\n" + HEADER)
        self.assertEqual(len(segments), 2)

    def test_copy_number_column_is_preferred_and_reported(self):
        _s, vtype, _n, _sample = parse_segments("chrom\tstart\tend\tcopy_number\n1\t1\t900\t3\n")
        self.assertEqual(vtype, "cn")

    def test_missing_position_columns_is_an_error_naming_the_header(self):
        with self.assertRaises(ValueError) as caught:
            parse_segments("name\tvalue\nfoo\t1\n")
        self.assertIn("name", str(caught.exception))

    def test_missing_value_column_is_an_error(self):
        with self.assertRaises(ValueError):
            parse_segments("chrom\tstart\tend\n1\t1\t900\n")

    def test_requested_value_type_that_is_absent_is_an_error(self):
        with self.assertRaises(ValueError):
            parse_segments("chrom\tstart\tend\tlog2\n1\t1\t900\t0.2\n", value_type="cn")


class Headerless(unittest.TestCase):
    def test_four_columns_are_chrom_start_end_value(self):
        segments, _vt, _n, _s = parse_segments("1\t1\t1000\t0.5\n")
        self.assertEqual((segments[0].chrom, segments[0].value), ("1", 0.5))

    def test_six_columns_are_read_as_dnacopy_output(self):
        text = "DOG-A\t1\t1\t1000\t42\t0.5\nDOG-A\t2\t1\t1000\t37\t-0.5\n"
        segments, vtype, _n, sample = parse_segments(text)
        self.assertEqual(sample, "DOG-A")
        self.assertEqual(vtype, "log2")
        self.assertEqual(len(segments), 2)

    def test_other_column_counts_are_rejected_with_guidance(self):
        with self.assertRaises(ValueError) as caught:
            parse_segments("1\t1\t1000\n")
        self.assertIn("header", str(caught.exception))


class Samples(unittest.TestCase):
    TWO = "sample\tchrom\tstart\tend\tlog2\nA\t1\t1\t900\t0.5\nB\t1\t1\t900\t-0.5\n"

    def test_several_samples_without_a_choice_is_an_error_listing_them(self):
        with self.assertRaises(ValueError) as caught:
            parse_segments(self.TWO)
        self.assertIn("A, B", str(caught.exception))

    def test_named_sample_is_selected(self):
        segments, _vt, _n, sample = parse_segments(self.TWO, sample="B")
        self.assertEqual(sample, "B")
        self.assertEqual(segments[0].value, -0.5)

    def test_unknown_sample_is_an_error(self):
        with self.assertRaises(ValueError):
            parse_segments(self.TWO, sample="C")


class Robustness(unittest.TestCase):
    def test_value_type_is_inferred_from_negative_values_and_noted(self):
        _s, vtype, notes, _sample = parse_segments("1\t1\t900\t-0.3\n")
        self.assertEqual(vtype, "log2")
        self.assertTrue(any("log2" in n for n in notes))

    def test_all_positive_values_are_read_as_copy_number(self):
        _s, vtype, _n, _sample = parse_segments("1\t1\t900\t3\n")
        self.assertEqual(vtype, "cn")

    def test_unreadable_rows_are_skipped_and_counted(self):
        _s, _vt, notes, _sample = parse_segments(HEADER + "chr3\tbad\t1000\t0.1\n")
        self.assertTrue(any("skipped" in n for n in notes))

    def test_reversed_coordinates_are_normalised(self):
        segments, _vt, _n, _s = parse_segments("1\t1000\t1\t0.5\n")
        self.assertEqual((segments[0].start, segments[0].end), (1, 1000))

    def test_zero_length_and_unknown_chromosomes_are_dropped(self):
        segments, _vt, _n, _s = parse_segments("1\t500\t500\t0.5\nchrM\t1\t900\t0.5\n"
                                               "2\t1\t900\t0.5\n")
        self.assertEqual([s.chrom for s in segments], ["2"])

    def test_empty_input_is_an_error(self):
        with self.assertRaises(ValueError):
            parse_segments("\n# only a comment\n")

    def test_no_usable_rows_is_an_error(self):
        with self.assertRaises(ValueError):
            parse_segments("chrom\tstart\tend\tlog2\nbad\trow\there\tx\n")

class HorseChromosomeNames(unittest.TestCase):
    def test_strips_chr_and_eca_prefixes_case_insensitively(self):
        for name in ("chr7", "CHR7", "eca7", "ECA 7", "ECA-7", " 7 "):
            self.assertEqual(norm_chrom(name, "horse"), "7", name)

    def test_all_thirty_one_autosomes_are_accepted(self):
        for i in range(1, 32):
            self.assertEqual(norm_chrom("chr%d" % i, "horse"), str(i))

    def test_sex_chromosome_aliases_follow_the_equine_numbering(self):
        # ECA32 is the X and ECA33 the Y, one past the 31 autosomes.
        self.assertEqual(norm_chrom("32", "horse"), "X")
        self.assertEqual(norm_chrom("33", "horse"), "Y")
        self.assertEqual(norm_chrom("chrX", "horse"), "X")

    def test_beyond_the_horse_karyotype_is_dropped(self):
        # 34 past the Y, and 38 is a dog chromosome that the horse does not have.
        for name in ("chr34", "chr38", "chr0", "chrM", "A1", ""):
            self.assertIsNone(norm_chrom(name, "horse"), name)

    def test_the_prefixes_of_the_other_species_are_still_stripped(self):
        # A file labelled with the wrong prefix but the right numbers is a mislabelled file,
        # not an unreadable one, so the number is taken and the species decides the range.
        self.assertEqual(norm_chrom("cfa7", "horse"), "7")
        self.assertEqual(norm_chrom("eca7", "dog"), "7")


class WhichProblemTheMessageBlames(unittest.TestCase):
    """A file that yields no segments can fail for two different reasons. Say which."""

    def test_zero_length_rows_are_not_blamed_on_the_chromosome_names(self):
        with self.assertRaises(ValueError) as caught:
            parse_segments("chrom\tstart\tend\tlog2\nchr1\t5\t5\t0.5\n", species="dog")
        message = str(caught.exception)
        self.assertIn("start equal to end", message)
        self.assertNotIn("chromosome names", message)
        self.assertNotIn("--species", message)

    def test_unknown_names_are_blamed_on_the_chromosome_names(self):
        with self.assertRaises(ValueError) as caught:
            parse_segments("chrom\tstart\tend\tlog2\nchrZZ\t0\t100\t0.5\n", species="dog")
        message = str(caught.exception)
        self.assertIn("chromosome names", message)
        self.assertIn("chrZZ", message)
        self.assertIn("--species", message)

    def test_a_mixed_file_reports_the_names_and_counts_the_empty_rows_separately(self):
        with self.assertRaises(ValueError) as caught:
            parse_segments("chrom\tstart\tend\tlog2\nchr1\t5\t5\t0.5\n"
                           "chrZZ\t0\t100\t0.5\n", species="dog")
        message = str(caught.exception)
        self.assertIn("chrZZ", message)
        self.assertNotIn("chr1", message)      # chr1 is a real dog chromosome; don't accuse it
        self.assertIn("zero-length", message)

    def test_the_naming_hint_covers_all_three_species_and_reads_as_a_sentence(self):
        with self.assertRaises(ValueError) as caught:
            parse_segments("chrom\tstart\tend\tlog2\nchrZZ\t0\t100\t0.5\n", species="dog")
        message = str(caught.exception)
        for naming in ("1 to 38", "1 to 31", "A1 to F2"):
            self.assertIn(naming, message)
        self.assertNotIn(". the ", message)    # the hint used to start a sentence lower-case


class SpeciesMismatch(unittest.TestCase):
    def test_an_unknown_species_is_rejected(self):
        with self.assertRaises(ValueError):
            parse_segments(HEADER, species="ferret")


if __name__ == "__main__":
    unittest.main()
