import contextlib
import io
import os
import tempfile
import unittest

from acvd.cli import build_parser, config_from_args, print_catalog, read_seq_arg, resolve_species
from acvd.cli.run import main
from acvd.parts import SPECIES_ORDER, STRATEGIES, TUMORS, strategies_for

TARGET = "GTTGGAGCTGATGGCGTAGG"


def run(*argv):
    """Run the command line and return (status, stdout, stderr)."""
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        status = main(list(argv))
    return status, out.getvalue(), err.getvalue()


class Species(unittest.TestCase):
    def test_a_species_can_be_named_by_key_or_label(self):
        for value in ("dog", "Dog", " DOG "):
            self.assertEqual(resolve_species(value), "dog")
        self.assertEqual(resolve_species("Cat"), "cat")
        self.assertEqual(resolve_species("Horse"), "horse")

    def test_an_unknown_species_is_an_error_listing_the_options(self):
        with self.assertRaises(ValueError) as caught:
            resolve_species("ferret")
        self.assertIn("dog, cat, horse", str(caught.exception))

    def test_the_command_line_reports_an_unknown_species_rather_than_crashing(self):
        status, _out, err = run("--species", "ferret")
        self.assertEqual(status, 2)
        self.assertIn("ferret", err)

    def test_the_default_species_is_the_dog(self):
        args = build_parser().parse_args([])
        self.assertEqual(config_from_args(args).species, "dog")

    def test_the_species_reaches_the_config(self):
        for species in SPECIES_ORDER:
            args = build_parser().parse_args(["--species", species])
            self.assertEqual(config_from_args(args).species, species)


class Catalogue(unittest.TestCase):
    def catalogue(self, species):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            print_catalog(species)
        return out.getvalue()

    def test_the_catalogue_lists_the_species_karyotype_vectors_and_tumours(self):
        text = self.catalogue("dog")
        self.assertIn("Canis lupus familiaris", text)
        self.assertIn("38 pairs of autosomes", text)
        self.assertIn("Canine adenovirus 2", text)
        for key in TUMORS["dog"]:
            self.assertIn(key, text)

    def test_the_cat_catalogue_differs_and_omits_dog_only_entries(self):
        dog, cat = self.catalogue("dog"), self.catalogue("cat")
        self.assertNotEqual(dog, cat)
        self.assertIn("Felis catus", cat)
        self.assertNotIn("Canine adenovirus 2", cat)
        self.assertNotIn("Xenogeneic", cat)
        self.assertIn("not offered for the cat", cat)

    def test_the_horse_catalogue_names_its_own_karyotype_tumours_and_targets(self):
        text = self.catalogue("horse")
        self.assertIn("Equus caballus", text)
        self.assertIn("31 pairs of autosomes", text)
        self.assertIn("ECA1 to ECA13 are bi-armed", text)
        self.assertIn("31 scorable units", text)
        self.assertNotIn("Canine adenovirus 2", text)
        for key in TUMORS["horse"]:
            self.assertIn(key, text)
        self.assertIn("BPV-1 E5", text)

    def test_the_horse_catalogue_omits_car_and_keeps_xenogeneic(self):
        text = self.catalogue("horse")
        self.assertIn(STRATEGIES["xeno"]["name"], text)
        # Check the strategy is really absent, not just that some "not offered" line exists:
        # the promoter section prints one of those too, which made this pass for free.
        self.assertNotIn(STRATEGIES["car"]["name"], text)
        strategies = text.split("Strategies and their genes")[1]
        self.assertNotIn("car ", strategies)
        for key in strategies_for("horse"):
            self.assertIn(key, strategies, key)
        self.assertIn("not offered for the horse", text)      # the canine promoters

    def test_every_strategy_of_the_species_appears_with_its_genes(self):
        for species in SPECIES_ORDER:
            text = self.catalogue(species)
            for key in strategies_for(species):
                self.assertIn(key, text, (species, key))

    def test_the_list_mode_exits_cleanly_for_every_species(self):
        for species in SPECIES_ORDER:
            status, out, _err = run("--species", species, "--list")
            self.assertEqual(status, 0, species)
            self.assertIn("Species:", out)


class Version(unittest.TestCase):
    def test_version_exits_zero(self):
        with self.assertRaises(SystemExit) as caught:
            run("--version")
        self.assertEqual(caught.exception.code, 0)


class Design(unittest.TestCase):
    def test_a_default_run_writes_four_files(self):
        with tempfile.TemporaryDirectory() as folder:
            status, out, _err = run("--gene", "TP53", "--out", folder)
            self.assertEqual(status, 0)
            self.assertIn("pLV-dog-EF1a>TP53", out)
            self.assertEqual(len(os.listdir(folder)), 4)

    def test_the_species_changes_the_file_names(self):
        with tempfile.TemporaryDirectory() as folder:
            run("--species", "cat", "--gene", "TP53", "--out", folder)
            self.assertTrue(any("cat" in name for name in os.listdir(folder)))

    def test_canine_adenovirus_can_be_built_for_the_dog(self):
        with tempfile.TemporaryDirectory() as folder:
            status, out, _err = run("--vector", "cav2", "--gene", "TP53", "--out", folder)
            self.assertEqual(status, 0)
            self.assertIn("pCAV2", out)

    def test_canine_adenovirus_is_refused_for_the_cat(self):
        status, _out, err = run("--species", "cat", "--vector", "cav2", "--gene", "TP53")
        self.assertEqual(status, 2)
        self.assertIn("cav2", err)

    def test_a_dog_only_strategy_is_refused_for_the_cat(self):
        status, _out, err = run("--species", "cat", "--strategy", "xeno")
        self.assertEqual(status, 2)
        self.assertIn("xeno", err)

    def test_a_guide_run_builds_a_hairpin(self):
        with tempfile.TemporaryDirectory() as folder:
            status, out, _err = run("--strategy", "guide", "--gene", "MYC",
                                    "--target", TARGET, "--out", folder)
            self.assertEqual(status, 0)
            self.assertIn("MYC shRNA", out)

    def test_a_tumour_type_adds_its_guidance(self):
        with tempfile.TemporaryDirectory() as folder:
            status, out, _err = run("--tumor", "urothelial", "--strategy", "guide",
                                    "--gene", "BRAF", "--target", TARGET, "--out", folder)
            self.assertEqual(status, 0)
            self.assertIn("V595E", out)

    def test_overrides_need_an_equals_sign(self):
        status, _out, err = run("--override", "prom")
        self.assertEqual(status, 2)
        self.assertIn("ID=SEQUENCE", err)

    def test_an_override_replaces_an_element(self):
        with tempfile.TemporaryDirectory() as folder:
            status, out, _err = run("--gene", "TP53", "--override", "prom=ACGTACGTAC",
                                    "--out", folder)
            self.assertEqual(status, 0)
            self.assertIn("10 bp  EF1a promoter", out)

    def test_strict_fails_on_a_design_error(self):
        with tempfile.TemporaryDirectory() as folder:
            status, _out, _err = run("--vector", "aav", "--strategy", "xeno",
                                     "--gene", "Human CSPG4", "--strict", "--out", folder)
            self.assertEqual(status, 1)

    def test_without_strict_the_same_design_still_succeeds(self):
        with tempfile.TemporaryDirectory() as folder:
            status, _out, _err = run("--vector", "aav", "--strategy", "xeno",
                                     "--gene", "Human CSPG4", "--out", folder)
            self.assertEqual(status, 0)

    def test_an_unwritable_output_folder_is_reported(self):
        with tempfile.TemporaryDirectory() as folder:
            blocker = os.path.join(folder, "file")
            with open(blocker, "w") as fh:
                fh.write("not a folder")
            status, _out, err = run("--gene", "TP53", "--out", blocker)
            self.assertEqual(status, 2)
            self.assertTrue(err)


class CopyNumber(unittest.TestCase):
    def test_the_example_file_is_written_per_species_and_names_the_species(self):
        for species in SPECIES_ORDER:
            with tempfile.TemporaryDirectory() as folder:
                path = os.path.join(folder, "example.tsv")
                status, out, _err = run("--species", species, "--example-cnv", path)
                self.assertEqual(status, 0, species)
                self.assertIn("--species %s" % species, out)
                with open(path) as fh:
                    self.assertIn(species, fh.read().splitlines()[1].lower())

    def test_the_analysis_runs_and_writes_a_report_and_a_table(self):
        for species in SPECIES_ORDER:
            with tempfile.TemporaryDirectory() as folder:
                path = os.path.join(folder, "demo.tsv")
                run("--species", species, "--example-cnv", path)
                status, out, _err = run("--species", species, "--cnv", path, "--out", folder)
                self.assertEqual(status, 0, species)
                self.assertIn("Aneuploidy score", out)
                self.assertTrue(os.path.isfile(os.path.join(folder, "demo_aneuploidy.txt")))
                self.assertTrue(os.path.isfile(os.path.join(folder, "demo_units.tsv")))

    def test_a_file_for_the_wrong_species_is_reported_clearly(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "cat.tsv")
            run("--species", "cat", "--example-cnv", path)
            status, _out, err = run("--species", "dog", "--cnv", path, "--out", folder)
            self.assertEqual(status, 2)
            self.assertIn("A1 to F2", err)

    def test_design_from_cnv_builds_the_chosen_suggestion(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "demo.tsv")
            run("--example-cnv", path)
            status, out, _err = run("--cnv", path, "--design-from-cnv", "2", "--out", folder)
            self.assertEqual(status, 0)
            self.assertIn("Building the vector for suggestion 2", out)

    def test_design_from_cnv_out_of_range_is_an_error(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "demo.tsv")
            run("--example-cnv", path)
            status, _out, err = run("--cnv", path, "--design-from-cnv", "99", "--out", folder)
            self.assertEqual(status, 2)
            self.assertIn("between 1 and", err)

    def test_design_from_cnv_without_a_file_is_an_error(self):
        status, _out, err = run("--design-from-cnv", "1")
        self.assertEqual(status, 2)
        self.assertIn("--cnv", err)

    def test_a_missing_segment_file_is_reported(self):
        status, _out, err = run("--cnv", os.path.join("nowhere", "missing.tsv"))
        self.assertEqual(status, 2)
        self.assertTrue(err)

    def test_a_build_from_the_other_species_is_rejected(self):
        status, _out, err = run("--species", "dog", "--build", "felCat9")
        self.assertEqual(status, 2)
        self.assertIn("canFam3", err)

    def test_a_tumour_type_steers_the_suggestions(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "demo.tsv")
            run("--example-cnv", path)
            _status, out, _err = run("--cnv", path, "--tumor", "urothelial", "--out", folder)
            self.assertIn("Reported approach for urothelial", out)


class Ranking(unittest.TestCase):
    def test_rank_prints_a_table_and_writes_a_report(self):
        with tempfile.TemporaryDirectory() as folder:
            status, out, _err = run("--gene", "TP53", "--setting", "in vivo", "--rank",
                                    "--out", folder)
            self.assertEqual(status, 0)
            self.assertIn("Rank", out)
            self.assertTrue(os.path.isfile(os.path.join(folder,
                                                        "dog_TP53_rep_vector_options.txt")))

    def test_the_report_name_carries_the_species(self):
        with tempfile.TemporaryDirectory() as folder:
            run("--species", "cat", "--gene", "TP53", "--rank", "--out", folder)
            self.assertTrue(os.path.isfile(os.path.join(folder,
                                                        "cat_TP53_rep_vector_options.txt")))

    def test_explain_prints_the_reasoning(self):
        with tempfile.TemporaryDirectory() as folder:
            status, out, _err = run("--gene", "TP53", "--explain", "1", "--out", folder)
            self.assertEqual(status, 0)
            self.assertIn("WHY IT WAS SUGGESTED", out)

    def test_explain_all_covers_every_option(self):
        with tempfile.TemporaryDirectory() as folder:
            _status, out, _err = run("--gene", "TP53", "--explain", "all", "--out", folder)
            self.assertEqual(out.count("WHY IT WAS SUGGESTED"), 9)

    def test_explain_rejects_nonsense(self):
        status, _out, err = run("--gene", "TP53", "--explain", "nope")
        self.assertEqual(status, 2)
        self.assertIn("--explain", err)

    def test_use_option_builds_that_option(self):
        with tempfile.TemporaryDirectory() as folder:
            status, out, _err = run("--gene", "TP53", "--setting", "in vivo",
                                    "--use-option", "1", "--out", folder)
            self.assertEqual(status, 0)
            self.assertIn("Building the vector for option 1", out)
            self.assertTrue(any(name.startswith("pAAV-dog") for name in os.listdir(folder)))

    def test_use_option_out_of_range_is_an_error(self):
        status, _out, err = run("--gene", "TP53", "--use-option", "99")
        self.assertEqual(status, 2)
        self.assertIn("between 1 and", err)

    def test_export_options_writes_a_folder_per_option(self):
        with tempfile.TemporaryDirectory() as folder:
            run("--gene", "TP53", "--rank", "--export-options", "--out", folder)
            self.assertTrue(os.path.isdir(os.path.join(folder, "option1")))
            self.assertEqual(len(os.listdir(os.path.join(folder, "option1"))), 4)

    def test_no_optimize_ranks_the_plain_layouts(self):
        with tempfile.TemporaryDirectory() as folder:
            status, out, _err = run("--gene", "TP53", "--rank", "--no-optimize", "--out", folder)
            self.assertEqual(status, 0)
            self.assertIn("Rank", out)


class SequenceArguments(unittest.TestCase):
    def test_a_sequence_is_taken_literally(self):
        self.assertEqual(read_seq_arg("ACGT"), "ACGT")

    def test_a_path_is_read(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "insert.fa")
            with open(path, "w") as fh:
                fh.write(">x\nACGT\n")
            self.assertIn("ACGT", read_seq_arg(path))

    def test_empty_is_empty(self):
        self.assertEqual(read_seq_arg(""), "")
        self.assertEqual(read_seq_arg(None), "")


if __name__ == "__main__":
    unittest.main()
