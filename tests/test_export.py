import os
import re
import tempfile
import unittest
import xml.etree.ElementTree as ET

from acvd.cnv import (analyze_aneuploidy, aneuploidy_report, example_cnv_text, parse_segments,
                      recommend, units_tsv, write_aneuploidy_files)
from acvd.design import build_design
from acvd.export import to_fasta, to_genbank, to_summary, to_svg, write_outputs
from acvd.model import Config
from acvd.parts import KINDS, SPECIES_ORDER, n_units

ORF = "ATG" + "GCG" * 10


def design(**kwargs):
    options = dict(gene="TP53", sequence=ORF, marker="EGFP")
    options.update(kwargs)
    return build_design(Config(**options))


class GenBank(unittest.TestCase):
    def setUp(self):
        self.d = design()
        self.text = to_genbank(self.d)

    def test_locus_line_reports_length_and_circular_dna(self):
        first = self.text.splitlines()[0]
        self.assertTrue(first.startswith("LOCUS"))
        self.assertIn("%d bp" % self.d.total, first)
        self.assertIn("circular", first)

    def test_locus_name_is_truncated_and_free_of_separators(self):
        long_name = to_genbank(design(name="a-very-long-vector-name-indeed"))
        locus = long_name.splitlines()[0].split()[1]
        self.assertLessEqual(len(locus), 16)
        self.assertNotIn(" ", locus)

    def test_the_organism_is_the_species_latin_name(self):
        self.assertIn("ORGANISM  Canis lupus familiaris", self.text)
        self.assertIn("ORGANISM  Felis catus", to_genbank(design(species="cat")))

    def test_the_definition_names_the_species(self):
        self.assertIn("for the dog", self.text)
        self.assertIn("for the cat", to_genbank(design(species="cat")))

    def test_every_feature_appears_with_its_label_and_span(self):
        for feature in self.d.features:
            self.assertIn('/label="%s"' % feature.name, self.text)
            self.assertIn("%d..%d" % (feature.start, feature.end), self.text)

    def test_feature_keys_come_from_the_kind_table(self):
        for feature in self.d.features:
            self.assertIn(KINDS[feature.kind][1], self.text)

    def test_origin_block_holds_the_whole_sequence_in_sixty_base_rows(self):
        body = self.text.split("ORIGIN\n")[1]
        rows = [r for r in body.splitlines() if r and not r.startswith("//")]
        self.assertEqual(len(rows), -(-self.d.total // 60))
        joined = "".join("".join(r.split()[1:]) for r in rows)
        self.assertEqual(joined, self.d.seq.lower())

    def test_record_is_terminated(self):
        self.assertTrue(self.text.rstrip().endswith("//"))

    def test_non_ascii_names_are_transliterated(self):
        self.assertNotIn("é", to_genbank(design(name="café vector")))


class Fasta(unittest.TestCase):
    def test_header_carries_the_name_and_length(self):
        d = design()
        header = to_fasta(d).splitlines()[0]
        self.assertTrue(header.startswith(">"))
        self.assertIn(str(d.total), header)

    def test_header_has_no_whitespace_in_the_identifier(self):
        self.assertNotIn(" ", to_fasta(design(name="my vector")).splitlines()[0].split()[0])

    def test_sequence_wraps_at_seventy_columns_and_round_trips(self):
        d = design()
        rows = to_fasta(d).splitlines()[1:]
        self.assertTrue(all(len(r) <= 70 for r in rows))
        self.assertEqual("".join(rows), d.seq)


class Svg(unittest.TestCase):
    def test_output_is_well_formed_xml(self):
        root = ET.fromstring(to_svg(design()))
        self.assertTrue(root.tag.endswith("svg"))

    def test_one_arc_per_feature(self):
        d = design()
        root = ET.fromstring(to_svg(d))
        paths = [e for e in root.iter() if e.tag.endswith("path")]
        self.assertEqual(len(paths), len(d.features))

    def test_the_species_is_drawn_in_the_middle(self):
        for species, label in (("dog", "Dog"), ("cat", "Cat")):
            texts = [e.text for e in ET.fromstring(to_svg(design(species=species))).iter()
                     if e.tag.endswith("text")]
            self.assertIn(label, texts, species)

    def test_feature_names_with_xml_characters_are_escaped(self):
        root = ET.fromstring(to_svg(design(gene="A&B <test>")))
        titles = [e.text for e in root.iter() if e.tag.endswith("title")]
        self.assertTrue(any("A&B <test>" in (t or "") for t in titles))

    def test_canvas_grows_with_the_legend(self):
        small = ET.fromstring(to_svg(design(vector="plasmid", marker="none")))
        large = ET.fromstring(to_svg(design(strategy="car", gene="CD20", marker="EGFP")))
        self.assertLess(int(small.get("height")), int(large.get("height")))

    def test_arc_colours_come_from_the_kind_table(self):
        svg = to_svg(design())
        for feature in design().features:
            self.assertIn(KINDS[feature.kind][0], svg)


class Summary(unittest.TestCase):
    def test_table_lists_every_element_id_position_and_length(self):
        d = design()
        text = to_summary(d)
        for feature in d.features:
            pattern = r"^%s\s+%d\.\.%d\s+%d\s" % (re.escape(feature.id), feature.start,
                                                  feature.end, feature.length)
            self.assertRegex(text, re.compile(pattern, re.M))

    def test_the_species_is_the_first_thing_on_the_summary_line(self):
        self.assertIn("Species: Dog", to_summary(design()))
        self.assertIn("Species: Cat", to_summary(design(species="cat")))

    def test_design_checks_are_included_with_their_levels(self):
        text = to_summary(design())
        for level, message in design().messages:
            self.assertIn("[%s] %s" % (level, message), text)

    def test_user_supplied_elements_are_flagged(self):
        self.assertIn("(your sequence)", to_summary(design()))

    def test_placeholder_only_design_is_not_flagged_as_user_supplied(self):
        self.assertNotIn("(your sequence)", to_summary(design(sequence="")))

    def test_design_basis_is_shown_when_present(self):
        self.assertIn("picked from the copy-number run",
                      to_summary(design(basis="picked from the copy-number run")))

    def test_summary_mentions_how_to_replace_placeholders_and_which_species_to_use(self):
        text = to_summary(design())
        self.assertIn("--override", text)
        self.assertIn("your own species", text)

    def test_summary_carries_the_regulatory_note(self):
        self.assertIn("Center for Veterinary", to_summary(design()))


class WriteOutputs(unittest.TestCase):
    def test_writes_four_files_named_from_a_sanitised_stem(self):
        d = design(name="pLV/My Vector*1")
        with tempfile.TemporaryDirectory() as folder:
            paths = write_outputs(d, folder)
            self.assertEqual([os.path.splitext(p)[1] for p in paths],
                             [".gb", ".fasta", ".svg", ".txt"])
            for path in paths:
                self.assertTrue(os.path.isfile(path))
                stem = os.path.basename(path)
                self.assertNotRegex(stem, r"[/*\s]")

    def test_creates_the_folder_if_missing(self):
        with tempfile.TemporaryDirectory() as folder:
            nested = os.path.join(folder, "a", "b")
            write_outputs(design(), nested)
            self.assertTrue(os.path.isdir(nested))

    def test_files_use_unix_line_endings(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write_outputs(design(), folder)[0]
            with open(path, "rb") as fh:
                self.assertNotIn(b"\r\n", fh.read())


class CopyNumberFiles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        segments, vtype, notes, sample = parse_segments(example_cnv_text("dog"), species="dog")
        cls.res = analyze_aneuploidy(segments, "dog", value_type=vtype, sample=sample, notes=notes)
        cls.recs = recommend(cls.res)

    def test_report_states_the_score_out_of_the_scorable_units(self):
        text = aneuploidy_report(self.res, self.recs)
        self.assertIn("Aneuploidy score: 5 of %d scorable whole chromosomes"
                      % n_units("dog", "canFam3"), text)

    def test_report_names_the_species_and_the_build(self):
        text = aneuploidy_report(self.res, self.recs)
        self.assertIn("Species: Dog", text)
        self.assertIn("CanFam3.1 (canFam3)", text)

    def test_report_lists_the_called_units(self):
        text = aneuploidy_report(self.res, self.recs)
        self.assertIn("Gained: 13, 36", text)
        self.assertIn("Lost: 5, 12, 19", text)

    def test_report_numbers_the_suggestions_for_design_from_cnv(self):
        text = aneuploidy_report(self.res, self.recs)
        for i, rec in enumerate(self.recs, 1):
            self.assertIn("%d. %s: %s" % (i, rec.title, rec.gene), text)

    def test_report_lists_the_partly_matching_tumour_types(self):
        self.assertIn("Urothelial (transitional cell) carcinoma: 3 of 3",
                      aneuploidy_report(self.res, self.recs))

    def test_report_always_carries_the_limits_and_regulatory_sections(self):
        text = aneuploidy_report(self.res, self.recs)
        self.assertIn("Limits", text)
        self.assertIn("Regulatory", text)

    def test_report_explains_the_karyotype_limit_per_species(self):
        self.assertIn("acrocentric", aneuploidy_report(self.res, self.recs))
        cat = self.analysis("cat")
        self.assertIn("F1 and F2", aneuploidy_report(cat, recommend(cat)))

    def test_report_states_the_horse_limitation_as_the_assemblys_and_not_the_karyotypes(self):
        horse = self.analysis("horse")
        text = aneuploidy_report(horse, recommend(horse))
        self.assertIn("13 of the 31 horse autosomes are bi-armed", text)
        self.assertIn("annotates no centromere positions", text)
        self.assertNotIn("acrocentric", text)

    def test_report_names_the_unit_each_species_is_scored_on(self):
        for species, word in (("dog", "whole chromosomes"), ("cat", "arms"),
                              ("horse", "whole chromosomes")):
            res = self.analysis(species)
            self.assertIn("Scored units: %s" % word,
                          aneuploidy_report(res, recommend(res)), species)

    def test_a_single_event_is_not_reported_as_plural(self):
        horse = self.analysis("horse")        # the horse example has exactly one loss
        self.assertEqual(horse.losses, 1)
        text = aneuploidy_report(horse, recommend(horse))
        self.assertIn("1 loss", text)
        self.assertNotIn("1 losses", text)
        self.assertIn("2 gains", text)

    def test_report_tells_a_horse_owner_to_check_the_passport(self):
        horse = self.analysis("horse")
        self.assertIn("passport", aneuploidy_report(horse, recommend(horse)))

    @staticmethod
    def analysis(species):
        segments, vtype, notes, sample = parse_segments(example_cnv_text(species),
                                                        species=species)
        return analyze_aneuploidy(segments, species, value_type=vtype, sample=sample,
                                  notes=notes)

    def test_units_tsv_has_a_header_and_one_row_per_unit(self):
        rows = units_tsv(self.res).strip().split("\n")
        self.assertEqual(rows[0].split("\t")[0], "unit")
        self.assertEqual(len(rows), len(self.res.units) + 1)
        self.assertTrue(all(len(r.split("\t")) == 6 for r in rows))

    def test_writes_report_and_table_with_a_sanitised_stem(self):
        with tempfile.TemporaryDirectory() as folder:
            paths = write_aneuploidy_files(self.res, self.recs, folder, "Patient/XX 01")
            self.assertEqual([os.path.basename(p) for p in paths],
                             ["Patient_XX_01_aneuploidy.txt", "Patient_XX_01_units.tsv"])

    def test_blank_stem_falls_back_to_sample(self):
        with tempfile.TemporaryDirectory() as folder:
            paths = write_aneuploidy_files(self.res, self.recs, folder, "***")
            self.assertTrue(os.path.basename(paths[0]).startswith("sample_"))


class WhoseSequenceIsIt(unittest.TestCase):
    """The summary credits the user's own sequence. It must do so because the sequence came
    from them, not because it happens to contain no ambiguous base."""

    @staticmethod
    def feature_line(design, fid):
        return next(l for l in to_summary(design).split("\n") if l.startswith(fid))

    def test_a_pasted_sequence_containing_an_n_is_still_credited(self):
        # This used to lose the credit, and then the closing paragraph told the reader to
        # supply a sequence they had already supplied.
        seq = "ATG" + "GCT" * 100 + "GCN" + "GCT" * 100 + "TAA"
        design = build_design(Config(species="dog", strategy="rep", gene="Custom",
                                     sequence=seq))
        self.assertIn("(your sequence)", self.feature_line(design, "goi"))

    def test_a_clean_pasted_sequence_is_credited(self):
        design = build_design(Config(species="dog", strategy="rep", gene="Custom",
                                     sequence="ATG" + "GCT" * 200 + "TAA"))
        self.assertIn("(your sequence)", self.feature_line(design, "goi"))

    def test_a_placeholder_is_not_credited(self):
        design = build_design(Config(species="dog", strategy="rep", gene="TP53"))
        self.assertNotIn("(your sequence)", self.feature_line(design, "goi"))

    def test_a_guide_is_credited_only_when_a_target_was_given(self):
        given = build_design(Config(species="dog", strategy="guide", gene="MYC",
                                    target="GTTGGAGCTGATGGCGTAGG"))
        self.assertIn("(your sequence)", self.feature_line(given, "guide"))
        blank = build_design(Config(species="dog", strategy="guide", gene="MYC"))
        self.assertNotIn("(your sequence)", self.feature_line(blank, "guide"))

    def test_an_override_is_credited_even_if_it_is_all_ambiguous(self):
        design = build_design(Config(species="dog", strategy="rep", gene="TP53",
                                     overrides={"pa": "N" * 60}))
        self.assertIn("(your sequence)", self.feature_line(design, "pa"))


class ExampleFiles(unittest.TestCase):
    def test_every_species_example_is_parseable_and_labelled_synthetic(self):
        for species in SPECIES_ORDER:
            text = example_cnv_text(species)
            self.assertIn("not patient data", text.splitlines()[0])
            self.assertIn(species, text.splitlines()[1].lower())
            segments, vtype, _notes, _sample = parse_segments(text, species=species)
            self.assertEqual(vtype, "log2", species)
            self.assertTrue(segments, species)

    def test_the_two_species_examples_differ(self):
        self.assertNotEqual(example_cnv_text("dog"), example_cnv_text("cat"))

    def test_a_species_example_does_not_parse_as_the_other_species(self):
        with self.assertRaises(ValueError):
            parse_segments(example_cnv_text("cat"), species="dog")


if __name__ == "__main__":
    unittest.main()
