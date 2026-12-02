"""The window, where a display is available.

Every test here is skipped when tkinter is missing or no display can be opened, which is the
normal state of a headless build machine.  The pure-logic helpers in the GUI module are
tested without a window.
"""

import unittest

try:
    import tkinter as tk
except ImportError:                                    # pragma: no cover - platform dependent
    tk = None

from acvd.design import build_design
from acvd.model import Config, Feature
from acvd.parts import SPECIES_ORDER, TUMORS, strategies_for, vectors_for


def display_available():
    if tk is None:
        return False
    try:
        root = tk.Tk()
    except Exception:                                  # pragma: no cover - platform dependent
        return False
    root.destroy()
    return True


HAVE_DISPLAY = display_available()
needs_display = unittest.skipUnless(HAVE_DISPLAY, "no tkinter display available")
needs_tkinter = unittest.skipUnless(tk is not None, "tkinter is not installed")


@needs_tkinter
class Helpers(unittest.TestCase):
    """element_note() is pure, so it needs the module to import but not a window."""

    def setUp(self):
        from acvd.gui.app import element_note
        self.note = element_note

    def test_a_custom_sequence_is_reported_as_the_users(self):
        f = Feature("prom", "EF1a promoter", "promoter", 8, "ACGTACGT", custom=True)
        self.assertEqual(self.note(f, False, False), "your sequence")

    def test_the_insert_follows_whether_a_sequence_was_pasted(self):
        f = Feature("goi", "TP53", "cds", 9, "N" * 9)
        self.assertEqual(self.note(f, True, False), "your sequence")
        self.assertEqual(self.note(f, False, False), "placeholder (N)")

    def test_the_guide_follows_whether_a_target_was_pasted(self):
        f = Feature("guide", "MYC shRNA", "guide", 9, "N" * 9)
        self.assertEqual(self.note(f, False, True), "your sequence")
        self.assertEqual(self.note(f, False, False), "placeholder (N)")

    def test_a_built_in_element_says_so(self):
        f = Feature("kozak", "Kozak", "reg", 6, "GCCACC")
        self.assertEqual(self.note(f, False, False), "built in")

    def test_anything_else_invites_a_paste(self):
        f = Feature("wpre", "WPRE", "reg", 589, "N" * 589)
        self.assertIn("double-click", self.note(f, False, False))


class LaunchWithoutTkinter(unittest.TestCase):
    @unittest.skipIf(tk is not None, "tkinter is installed")
    def test_launch_reports_the_missing_dependency_instead_of_raising(self):
        import contextlib
        import io

        from acvd.gui import launch_gui
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            self.assertEqual(launch_gui(), 2)
        self.assertIn("tkinter", err.getvalue())


@needs_display
class Window(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from acvd.gui.app import VectorDesignerApp
        cls.cls = VectorDesignerApp

    def setUp(self):
        self.root = tk.Tk()
        self.app = self.cls(self.root)
        self.app.refresh()

    def tearDown(self):
        self.root.destroy()

    def test_the_window_opens_on_the_dog_with_a_design_already_drawn(self):
        self.assertEqual(self.app.species(), "dog")
        self.assertIsNotNone(self.app.design)
        self.assertEqual(self.app.design.species, "dog")

    def test_the_element_table_has_one_row_per_feature(self):
        self.assertEqual(len(self.app.tree.get_children()), len(self.app.design.features))

    def test_the_options_tab_is_populated(self):
        self.assertIsNotNone(self.app.ranking)
        self.assertEqual(len(self.app.opt_tree.get_children()), len(self.app.ranking.options))

    def test_switching_species_rebuilds_the_vectors_strategies_and_tumours(self):
        self.app.var["species"].set("cat")
        self.app.on_species()
        self.app.refresh()
        self.assertEqual(self.app.design.species, "cat")
        labels = [c.cget("text") for c in self.app.vector_box.winfo_children()]
        self.assertNotIn("Canine adenovirus 2", labels)
        self.assertEqual(len(labels), len(vectors_for("cat")))
        self.assertEqual(len(self.app.strategy_combo["values"]), len(strategies_for("cat")))
        self.assertEqual(len(self.app.tumor_combo["values"]), len(TUMORS["cat"]) + 1)

    def test_switching_species_moves_a_vector_the_new_species_lacks(self):
        self.app.var["vector"].set("cav2")
        self.app.var["species"].set("cat")
        self.app.on_species()
        self.assertIn(self.app.var["vector"].get(), vectors_for("cat"))

    def test_switching_species_moves_a_strategy_the_new_species_lacks(self):
        from acvd.parts import STRATEGIES
        self.app.var["strategy"].set(STRATEGIES["xeno"]["name"])
        self.app.var["species"].set("cat")
        self.app.on_species()
        self.app.refresh()
        self.assertIn(self.app.strategy_key(), strategies_for("cat"))

    def test_switching_to_the_horse_drops_car_and_keeps_xenogeneic(self):
        from acvd.parts import STRATEGIES
        self.app.var["strategy"].set(STRATEGIES["car"]["name"])
        self.app.var["species"].set("horse")
        self.app.on_species()
        self.app.refresh()
        self.assertIn(self.app.strategy_key(), strategies_for("horse"))
        self.assertNotEqual(self.app.strategy_key(), "car")
        offered = list(self.app.strategy_combo["values"])
        self.assertIn(STRATEGIES["xeno"]["name"], offered)
        self.assertNotIn(STRATEGIES["car"]["name"], offered)

    def test_the_species_note_is_the_karyotype_note_of_the_chosen_species(self):
        from acvd.parts import SPECIES
        for species in SPECIES_ORDER:
            self.app.var["species"].set(species)
            self.app.on_species()
            self.assertEqual(self.app.species_note.cget("text"),
                             SPECIES[species]["karyotype_note"], species)

    def test_every_species_can_be_driven_through_every_strategy(self):
        from acvd.parts import STRATEGIES
        for species in SPECIES_ORDER:
            self.app.var["species"].set(species)
            self.app.on_species()
            for key in strategies_for(species):
                self.app.var["strategy"].set(STRATEGIES[key]["name"])
                self.app.on_strategy()
                self.app.refresh()
                self.assertEqual(self.app.strategy_key(), key, (species, key))
                self.assertIsNotNone(self.app.design)

    def test_choosing_a_tumour_sets_the_strategy_and_gene(self):
        self.app.var["tumor"].set(TUMORS["dog"]["urothelial"]["label"])
        self.app.on_tumor_chosen()
        self.app.refresh()
        self.assertEqual(self.app.strategy_key(), "guide")
        self.assertEqual(self.app.var["gene"].get(), "BRAF")
        self.assertEqual(self.app.var["variant"].get(), "V595E")
        self.assertEqual(self.app.tumor_key(), "urothelial")

    def test_the_tumour_key_is_empty_when_nothing_is_chosen(self):
        self.assertEqual(self.app.tumor_key(), "")

    def test_choosing_a_vector_adjusts_wpre_and_the_polya_signal(self):
        self.app.var["vector"].set("plasmid")
        self.app.on_vector()
        self.assertFalse(self.app.wpre.get())
        self.assertEqual(self.app.var["polya"].get(), "bGH")
        self.app.var["vector"].set("cav2")
        self.app.on_vector()
        self.assertFalse(self.app.wpre.get())
        self.assertEqual(self.app.var["polya"].get(), "SV40")
        self.app.var["vector"].set("aav")
        self.app.on_vector()
        self.assertTrue(self.app.wpre.get())

    def test_using_a_ranked_option_sets_the_designer_to_it(self):
        option = self.app.ranking.options[0]
        self.app.apply_option(option)
        self.app.refresh()
        self.assertEqual(self.app.var["vector"].get(), option.vector)
        self.assertIn("Vector option #%d" % option.rank, self.app.design.basis)

    def test_a_recommendation_from_the_analysis_sets_the_designer(self):
        from acvd.cnv import analyze_aneuploidy, basis_text, example_cnv_text, parse_segments, recommend
        segments, vtype, notes, sample = parse_segments(example_cnv_text("dog"), species="dog")
        res = analyze_aneuploidy(segments, "dog", value_type=vtype, sample=sample, notes=notes)
        rec = recommend(res)[0]
        self.app.apply_recommendation(rec, basis_text(res, rec))
        self.app.refresh()
        self.assertEqual(self.app.strategy_key(), rec.strategy)
        self.assertEqual(self.app.var["gene"].get(), rec.gene)
        self.assertIn("Copy-number analysis", self.app.design.basis)

    def test_an_override_reaches_the_design(self):
        self.app.overrides["prom"] = "ACGTACGTAC"
        self.app.refresh()
        prom = next(f for f in self.app.design.features if f.id == "prom")
        self.assertEqual(prom.length, 10)
        self.assertTrue(prom.custom)

    def test_a_bad_configuration_is_reported_in_the_status_line_not_raised(self):
        self.app.var["promoter"].set("not-a-promoter")
        self.app.refresh()
        self.assertIn("Error", self.app.status.get())


@needs_display
class CopyNumberWindow(unittest.TestCase):
    def setUp(self):
        from acvd.gui.app import VectorDesignerApp
        self.root = tk.Tk()
        self.app = VectorDesignerApp(self.root)
        self.app.refresh()

    def tearDown(self):
        self.root.destroy()

    def open_for(self, species):
        from acvd.gui.aneuploidy import AneuploidyWindow
        self.app.var["species"].set(species)
        self.app.on_species()
        return AneuploidyWindow(self.app)

    def test_the_window_follows_the_species(self):
        for species in SPECIES_ORDER:
            window = self.open_for(species)
            self.assertEqual(window.species, species)
            window.top.destroy()

    def test_the_analysis_fills_the_tables(self):
        import os
        import tempfile
        from acvd.cnv import example_cnv_text
        for species in SPECIES_ORDER:
            window = self.open_for(species)
            with tempfile.TemporaryDirectory() as folder:
                path = os.path.join(folder, "demo.tsv")
                with open(path, "w") as fh:
                    fh.write(example_cnv_text(species))
                window.v["path"].set(path)
                window.run()
            self.assertIsNotNone(window.result, species)
            self.assertEqual(len(window.unit_tree.get_children()),
                             len(window.result.units), species)
            self.assertTrue(window.rec_tree.get_children(), species)
            window.top.destroy()


class Drawing(unittest.TestCase):
    """draw_ring() is the only drawing helper with arithmetic worth checking."""

    @needs_display
    def test_every_feature_gets_an_arc(self):
        from acvd.gui.app import draw_ring
        root = tk.Tk()
        try:
            canvas = tk.Canvas(root, width=100, height=100)
            design = build_design(Config(gene="TP53"))
            items = draw_ring(canvas, design, 50, 50, 40, 10)
            self.assertEqual(len(items), len(design.features))
        finally:
            root.destroy()


if __name__ == "__main__":
    unittest.main()
