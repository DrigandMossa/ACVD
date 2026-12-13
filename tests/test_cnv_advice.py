import unittest

from acvd.cnv import (analyze_aneuploidy, basis_text, config_from_recommendation,
                      example_cnv_text, matching_tumors, parse_segments, preferred_vector,
                      recommend, signature_match)
from acvd.model import Config, Segment
from acvd.parts import (BUILDS, GENES, STRATEGIES, TUMORS,
                        strategies_for)


def analyse_example(species="dog", **kw):
    segments, vtype, notes, sample = parse_segments(example_cnv_text(species), species=species)
    return analyze_aneuploidy(segments, species, value_type=vtype, sample=sample, notes=notes,
                              **kw)


class DogSuggestions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.res = analyse_example("dog")
        cls.recs = recommend(cls.res)

    def pairs(self):
        return [(r.strategy, r.gene) for r in self.recs]

    def test_mhc_loss_puts_an_mhc_independent_payload_first(self):
        self.assertEqual(self.pairs()[0],
                         ("flag", "Bispecific T-cell engager (secreted)"))
        self.assertIn("CFA12", self.recs[0].reason)
        self.assertIn("MHC-I", self.recs[0].reason)

    def test_lost_chromosomes_suggest_replacing_their_tumour_suppressors(self):
        self.assertIn(("rep", "TP53"), self.pairs())
        self.assertIn("CFA5", dict((r.gene, r.reason) for r in self.recs)["TP53"])

    def test_gained_chromosomes_suggest_knocking_down_their_oncogenes(self):
        self.assertIn(("guide", "MYC"), self.pairs())
        self.assertIn(("guide", "KIT"), self.pairs())

    def test_the_cfa13_rule_explains_that_the_gain_is_not_specific(self):
        kit = next(r for r in self.recs if r.gene == "KIT")
        self.assertIn("most common recurrent chromosomal change", kit.reason)
        self.assertIn("exon 11", kit.reason)

    def test_the_xenogeneic_route_is_always_offered_for_the_dog(self):
        self.assertIn(("xeno", "HuDo-CSPG4 chimera"), self.pairs())

    def test_at_most_two_suppressors_and_two_annotated_oncogenes_are_offered(self):
        self.assertLessEqual(len([r for r in self.recs if r.strategy == "rep"]), 2)
        annotated = [r for r in self.recs if r.strategy == "guide" and r.gene in ("MYC", "BRAF")]
        self.assertLessEqual(len(annotated), 2)

    def test_no_duplicate_strategy_gene_pairs(self):
        self.assertEqual(len(self.pairs()), len(set(self.pairs())))

    def test_every_suggestion_names_a_strategy_and_gene_valid_for_the_species(self):
        for rec in self.recs:
            self.assertIn(rec.strategy, strategies_for("dog"), rec.gene)
            self.assertEqual(rec.promoter, STRATEGIES[rec.strategy]["promoter"]["dog"])
            self.assertTrue(rec.title and rec.reason, rec.gene)
            if rec.gene in GENES:
                self.assertIn("dog", GENES[rec.gene][2], rec.gene)

    def test_annotation_only_genes_are_never_suggested(self):
        for gene in ("MDM4", "MCL1"):
            self.assertNotIn(gene, [r.gene for r in self.recs])

    def test_oversized_suppressors_are_never_suggested_for_replacement(self):
        for rec in self.recs:
            if rec.strategy == "rep" and rec.gene in GENES:
                self.assertLessEqual(GENES[rec.gene][0], 3000, rec.gene)

    def test_a_quiet_genome_still_offers_the_species_defaults(self):
        quiet = analyze_aneuploidy(
            parse_segments("1\t1\t122000000\t0.0\n", species="dog")[0], "dog",
            value_type="log2", center=False)
        self.assertEqual([(r.strategy, r.gene) for r in recommend(quiet)],
                         [("xeno", "HuDo-CSPG4 chimera"), ("flag", "CALR")])

    def test_a_very_noisy_genome_adds_cytokine_support(self):
        from acvd.parts import BUILDS
        chroms = BUILDS["dog"]["canFam3"]["chroms"]
        rows = ["%s\t0\t%d\t0.6" % (c, chroms[c][0]) for c in [str(i) for i in range(1, 12)]]
        segments = parse_segments("\n".join(rows) + "\n", species="dog")[0]
        res = analyze_aneuploidy(segments, "dog", value_type="log2", center=False)
        self.assertGreaterEqual(res.score, 8)
        self.assertIn(("cyt", "IL-12 (single chain)"),
                      [(r.strategy, r.gene) for r in recommend(res)])


class CatSuggestions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.res = analyse_example("cat")
        cls.recs = recommend(cls.res)

    def pairs(self):
        return [(r.strategy, r.gene) for r in self.recs]

    def test_the_feline_prognostic_signature_argues_for_an_immune_approach(self):
        self.assertIn(("cyt", "IL-12 (single chain)"), self.pairs())

    def test_the_species_defaults_are_the_feline_ones(self):
        self.assertIn(("cyt", "GM-CSF"), self.pairs())
        self.assertIn(("rep", "TP53"), self.pairs())

    def test_dog_only_strategies_and_genes_are_never_suggested_for_a_cat(self):
        for rec in self.recs:
            self.assertIn(rec.strategy, strategies_for("cat"), rec.strategy)
            self.assertNotEqual(rec.strategy, "xeno")
            if rec.gene in GENES:
                self.assertIn("cat", GENES[rec.gene][2], rec.gene)

    def test_the_cat_has_no_gene_annotations_so_no_locus_rules_fire(self):
        titles = [r.title for r in self.recs]
        self.assertFalse(any(t.startswith("Replace PTEN") for t in titles))
        self.assertFalse(any(t.startswith("Knock down MYC") for t in titles))


class HorseSuggestions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # The Grey locus gate has to be open for the ECA25 suggestions to be offered at all:
        # the horse recorded as not grey, and a matched normal supplied to compare against.
        # TheGreyLocusGate below covers what happens when it is shut.
        cls.res = analyse_example("horse", grey="not grey", matched_normal=True)
        cls.recs = recommend(cls.res)

    def pairs(self):
        return [(r.strategy, r.gene) for r in self.recs]

    def test_the_grey_locus_gain_is_suggested_with_its_germline_caveat_first(self):
        first = self.recs[0]
        self.assertEqual((first.strategy, first.gene), ("guide", "STX17"))
        self.assertIn("ECA25", first.reason)
        self.assertIn("germline", first.reason)
        self.assertIn("matched normal", first.reason)

    def test_the_neighbouring_gene_carries_the_same_caveat_and_not_the_generic_wording(self):
        nr4a3 = next(r for r in self.recs if r.gene == "NR4A3")
        self.assertIn("germline", nr4a3.reason)
        self.assertNotIn("Confirm that NR4A3 is a dependency", nr4a3.reason)

    def test_the_clinically_travelled_equine_route_is_always_offered(self):
        self.assertIn(("cyt", "IL-12 (single chain)"), self.pairs())
        il12 = next(r for r in self.recs if r.gene == "IL-12 (single chain)")
        self.assertIn("plasmid", il12.reason)
        self.assertIn("grey horses", il12.reason)

    def test_the_absence_of_an_equine_signature_is_stated_rather_than_glossed_over(self):
        tp53 = next(r for r in self.recs if r.gene == "TP53")
        self.assertIn("No equine tumour copy-number signature", tp53.reason)

    def test_strategies_and_genes_the_horse_does_not_have_are_never_suggested(self):
        for rec in self.recs:
            self.assertIn(rec.strategy, strategies_for("horse"), rec.strategy)
            self.assertNotEqual(rec.strategy, "car")
            if rec.gene in GENES:
                self.assertIn("horse", GENES[rec.gene][2], rec.gene)

    def test_the_canine_locus_rules_do_not_fire_for_a_horse(self):
        titles = [r.title for r in self.recs]
        self.assertFalse(any("KIT" in t for t in titles))
        self.assertFalse(any("MYC" in t for t in titles))


class SuggestionRation(unittest.TestCase):
    """The two-per-kind ration must count what was added, not what was offered."""

    @staticmethod
    def genes_for_gains(*gained):
        chroms = BUILDS["dog"]["canFam3"]["chroms"]
        segments = [Segment(c, 0, length, 0.6 if c in gained else 0.02)
                    for c, (length, _cen) in chroms.items()]
        res = analyze_aneuploidy(segments, "dog", value_type="log2")
        return [r.gene for r in recommend(res)]

    def test_a_suggestion_already_made_does_not_use_up_a_slot(self):
        # CFA13 gain is named by its own rule, which adds KIT. When the generic locus loop
        # then reaches KIT it is a duplicate and adds nothing, so it must not consume one of
        # the two oncogene slots -- BRAF on CFA16 used to be dropped because it did.
        genes = self.genes_for_gains("13", "16")
        self.assertIn("KIT", genes)
        self.assertIn("MYC", genes)
        self.assertIn("BRAF", genes)

    def test_the_ration_still_holds_when_every_suggestion_is_new(self):
        # Three oncogene chromosomes but no duplicate: the ration of two still applies, so
        # the fix must not have turned the limit off.
        genes = self.genes_for_gains("16")
        self.assertIn("BRAF", genes)
        chroms = BUILDS["dog"]["canFam3"]["chroms"]
        segments = [Segment(c, 0, length, -0.6 if c in ("5", "26", "11") else 0.02)
                    for c, (length, _cen) in chroms.items()]
        res = analyze_aneuploidy(segments, "dog", value_type="log2")
        replaced = [r.gene for r in recommend(res) if r.strategy == "rep"]
        self.assertEqual(len(replaced), 2, replaced)


class TumourTypes(unittest.TestCase):
    def test_a_tumour_type_puts_its_published_approach_first(self):
        res = analyse_example("dog")
        recs = recommend(res, "urothelial")
        self.assertEqual((recs[0].strategy, recs[0].gene), ("guide", "BRAF"))
        self.assertIn("V595E", recs[0].reason)

    def test_the_signature_fit_is_reported_in_the_reason(self):
        res = analyse_example("dog")
        recs = recommend(res, "urothelial")
        self.assertIn("3 of the 3 copy-number changes", recs[0].reason)

    def test_a_partly_matching_signature_lists_what_is_missing(self):
        res = analyse_example("dog")
        recs = recommend(res, "mct")
        self.assertIn("2 of the 3", recs[0].reason)
        self.assertIn("38 gain", recs[0].reason)

    def test_signature_match_splits_present_from_absent(self):
        res = analyse_example("dog")
        present, absent = signature_match(res, "urothelial")
        self.assertEqual(sorted(present), [("13", "gain"), ("19", "loss"), ("36", "gain")])
        self.assertEqual(absent, [])

    def test_a_tumour_without_a_signature_matches_nothing(self):
        res = analyse_example("cat")
        self.assertEqual(signature_match(res, "fiss"), ([], []))

    def test_matching_tumours_ranks_the_best_fit_first(self):
        res = analyse_example("dog")
        matches = matching_tumors(res)
        self.assertEqual(matches[0][0], "urothelial")
        self.assertEqual(matches[0][1:], (3, 3))
        self.assertIn("mct", [m[0] for m in matches])

    def test_tumours_whose_signature_is_mostly_absent_are_not_listed(self):
        res = analyse_example("dog")
        listed = [m[0] for m in matching_tumors(res)]
        self.assertNotIn("hs", listed)
        self.assertNotIn("lymphoma", listed)

    def test_a_tumour_without_a_signature_is_never_listed_as_a_match(self):
        res = analyse_example("cat")
        for key, _hit, _total in matching_tumors(res):
            self.assertTrue(TUMORS["cat"][key]["signature"], key)

    def test_the_feline_mammary_signature_is_recognised(self):
        res = analyse_example("cat")
        self.assertEqual([m[0] for m in matching_tumors(res)], ["mammary"])

    def test_an_unknown_tumour_key_is_ignored_rather_than_crashing(self):
        res = analyse_example("dog")
        self.assertTrue(recommend(res, "not-a-tumour"))


class Basis(unittest.TestCase):
    def test_basis_text_records_the_species_score_and_chosen_design(self):
        res = analyse_example("dog")
        rec = recommend(res)[0]
        text = basis_text(res, rec)
        self.assertIn("dog", text)
        self.assertIn("score 5", text)
        self.assertIn("2 gains, 3 losses", text)
        self.assertIn(rec.title, text)
        self.assertIn(rec.reason, text)

    def test_sample_name_is_included_when_known(self):
        res = analyse_example("dog")
        res.sample = "Patient-7"
        self.assertIn("Patient-7", basis_text(res, recommend(res)[0]))


class ApplyToConfig(unittest.TestCase):
    def setUp(self):
        self.rec = recommend(analyse_example("dog"))[0]

    def test_strategy_gene_promoter_and_basis_are_applied(self):
        cfg = config_from_recommendation(Config(), self.rec, "because")
        self.assertEqual((cfg.strategy, cfg.gene, cfg.basis),
                         (self.rec.strategy, self.rec.gene, "because"))
        self.assertEqual(cfg.promoter, self.rec.promoter)

    def test_an_explicit_promoter_can_be_kept(self):
        cfg = config_from_recommendation(Config(promoter="CMV"), self.rec, "because",
                                         keep_promoter=True)
        self.assertEqual(cfg.promoter, "CMV")


class PreferredVector(unittest.TestCase):
    def test_vaccination_prefers_a_plasmid_and_car_prefers_lentivirus(self):
        self.assertEqual(preferred_vector("dog", "xeno"), "plasmid")
        self.assertEqual(preferred_vector("dog", "car"), "lenti")

    def test_other_strategies_express_no_preference(self):
        self.assertIsNone(preferred_vector("dog", "rep"))


class TheGreyLocusGate(unittest.TestCase):
    """A gain over ECA25 can be the horse's own genotype, so the gate fails closed."""

    def recs_for(self, **kw):
        return recommend(analyse_example("horse", **kw))

    def genes(self, **kw):
        return [r.gene for r in self.recs_for(**kw)]

    def test_nothing_at_the_locus_is_suggested_when_neither_half_is_known(self):
        genes = self.genes()
        self.assertNotIn("STX17", genes)
        self.assertNotIn("NR4A3", genes)

    def test_a_grey_horse_is_not_enough_even_with_a_matched_normal(self):
        self.assertNotIn("STX17", self.genes(grey="grey", matched_normal=True))

    def test_not_grey_is_not_enough_without_a_matched_normal(self):
        self.assertNotIn("STX17", self.genes(grey="not grey"))

    def test_both_halves_together_open_the_gate(self):
        genes = self.genes(grey="not grey", matched_normal=True)
        self.assertIn("STX17", genes)
        self.assertIn("NR4A3", genes)

    def test_the_withheld_suggestion_says_what_would_release_it(self):
        res = analyse_example("horse")
        self.assertTrue(res.gated)
        text = " ".join(res.gated)
        self.assertIn("ECA25", text)
        self.assertIn("germline", text)
        self.assertIn("matched normal", text)
        self.assertIn("not recorded", text)

    def test_the_generic_locus_rule_cannot_route_around_the_gate(self):
        # STX17 and NR4A3 are in UNIT_GENES as oncogenes on ECA25, so step 4 would reach them
        # on its own if the gate were only applied to the rule written for them.
        from acvd.parts.genome import GREY_LOCUS_UNIT, UNIT_GENES
        at_locus = [g for g, (unit, role) in UNIT_GENES["horse"].items()
                    if unit == GREY_LOCUS_UNIT]
        self.assertTrue(at_locus)
        genes = self.genes()
        for gene in at_locus:
            self.assertNotIn(gene, genes)

    def test_an_open_gate_still_asks_for_the_comparison_to_be_made(self):
        res = analyse_example("horse", grey="not grey", matched_normal=True)
        self.assertFalse(res.gated)
        self.assertTrue(any("not grey" in n and "germline" in n for n in res.notes))

    def test_grey_status_is_an_equine_question_only(self):
        with self.assertRaises(ValueError):
            analyse_example("dog", grey="grey")

    def test_an_unknown_grey_status_is_rejected_rather_than_guessed(self):
        with self.assertRaises(ValueError):
            analyse_example("horse", grey="bay")


class TheMissingFelineGeneTable(unittest.TestCase):
    """An empty gene table must be said out loud, not read as 'no driver gene is affected'."""

    def test_the_cat_has_no_gene_table_and_the_analysis_says_so(self):
        res = analyse_example("cat")
        self.assertTrue(any("no feline cancer-gene table" in n for n in res.notes))

    def test_the_gap_names_what_to_do_instead(self):
        from acvd.cnv.advice import gene_table_gap
        gap = gene_table_gap("cat")
        self.assertIn("gap in the library", gap)
        self.assertIn("genotype the tumour", gap)

    def test_a_species_with_a_table_reports_no_gap(self):
        from acvd.cnv.advice import gene_table_gap
        self.assertEqual(gene_table_gap("dog"), "")
        self.assertEqual(gene_table_gap("horse"), "")

    def test_the_gap_is_not_a_note_for_a_species_that_has_a_table(self):
        res = analyse_example("dog")
        self.assertFalse(any("cancer-gene table" in n for n in res.notes))


if __name__ == "__main__":
    unittest.main()
