import os
import tempfile
import unittest

from acvd.design.builder import build_design
from acvd.model import Config
from acvd.parts.elements import MEASURED_IN, measurement_note
from acvd.parts import (CAPACITY, PROMOTERS, SPECIES_ORDER, STRATEGIES,
                        strategies_for)
from acvd.ranking import (RANKED_VECTORS, arrangement_promoter, compare_line, config_for_option,
                          explain_option, explain_option_parts, fit_text, modification_parts,
                          options_report, options_table, parse_explain, profile_insert,
                          rank_vector_options, ranking_summary, write_options_report)
from acvd.ranking.scoring import (capacity_points, expression_points, insert_points,
                                  safety_points)
from acvd.ranking.tables import (ARRANGEMENTS_BY_STRATEGY, CAV2_NO_SCREEN_PENALTY,
                                 DEFAULT_WEIGHTS, NOT_RANKED, SAFETY, criteria_with,
                                 how_scores_work, parse_weights)

ORF = "ATG" + "GCG" * 100          # 303 bp, clean


def rank(**kwargs):
    options = dict(gene="TP53", strategy="rep")
    setting = options.pop("setting", kwargs.pop("setting", ""))
    optimize = kwargs.pop("optimize", True)
    options.update(kwargs)
    return rank_vector_options(Config(**options), setting, optimize)


class Shape(unittest.TestCase):
    def test_the_dog_gets_one_option_per_vector_and_layout(self):
        res = rank()
        self.assertEqual(len(res.options),
                         len(RANKED_VECTORS["dog"]) * len(ARRANGEMENTS_BY_STRATEGY["rep"]))
        self.assertEqual(sorted({o.vector for o in res.options}), ["aav", "cav2", "lenti"])

    def test_the_cat_has_no_canine_adenovirus_option(self):
        res = rank(species="cat", gene="TP53")
        self.assertEqual({o.vector for o in res.options}, {"lenti", "aav"})
        self.assertEqual(len(res.options), 2 * len(ARRANGEMENTS_BY_STRATEGY["rep"]))

    def test_the_horse_has_no_canine_adenovirus_option_either(self):
        res = rank(species="horse", gene="TP53")
        self.assertEqual({o.vector for o in res.options}, {"lenti", "aav"})
        self.assertEqual(len(res.options), 2 * len(ARRANGEMENTS_BY_STRATEGY["rep"]))

    def test_the_plasmid_is_never_offered_because_it_has_no_capacity_to_score(self):
        for species in SPECIES_ORDER:
            res = rank(species=species, gene="TP53")
            self.assertNotIn("plasmid", {o.vector for o in res.options}, species)

    def test_ranks_are_dense_and_start_at_one(self):
        res = rank()
        self.assertEqual([o.rank for o in res.options], list(range(1, len(res.options) + 1)))

    def test_keys_are_unique(self):
        res = rank()
        self.assertEqual(len({o.key for o in res.options}), len(res.options))

    def test_the_species_is_recorded_on_the_result_and_on_every_design(self):
        for species in SPECIES_ORDER:
            res = rank(species=species, gene="TP53")
            self.assertEqual(res.species, species)
            for o in res.options:
                self.assertEqual(o.design.species, species)
                self.assertEqual(o.config.species, species)

    def test_every_strategy_of_every_species_can_be_ranked(self):
        for species in SPECIES_ORDER:
            for strategy in strategies_for(species):
                gene = STRATEGIES[strategy]["genes"][0]
                target = "GTTGGAGCTGATGGCGTAGG" if strategy == "guide" else ""
                res = rank_vector_options(Config(species=species, strategy=strategy,
                                                 gene=gene if strategy != "guide" else "Custom",
                                                 target=target))
                self.assertTrue(res.options, (species, strategy))
                self.assertEqual(len(res.options),
                                 len(RANKED_VECTORS[species])
                                 * len(ARRANGEMENTS_BY_STRATEGY[strategy]),
                                 (species, strategy))

    def test_the_guide_strategy_has_one_layout_so_options_differ_only_by_vector(self):
        res = rank(strategy="guide", gene="Custom", target="GTTGGAGCTGATGGCGTAGG")
        self.assertEqual(len(res.options), len(RANKED_VECTORS["dog"]))
        self.assertEqual({o.arrangement for o in res.options}, {"standard"})

    def test_the_vaccine_layout_is_offered_only_for_xenogeneic_vaccination(self):
        res = rank(strategy="xeno", gene="Human tyrosinase")
        self.assertIn("vaccine", {o.arrangement for o in res.options})
        self.assertNotIn("vaccine", {o.arrangement for o in rank().options})


class CapacityOfAVectorWithNoLimit(unittest.TestCase):
    def test_scoring_the_plasmid_for_capacity_says_why_it_cannot_be(self):
        # The plasmid has no packaging limit, which is why it is left out of the ranking.
        # Asking for its capacity score used to raise a bare KeyError from a table lookup.
        from acvd.ranking.scoring import capacity_points
        with self.assertRaises(ValueError) as caught:
            capacity_points("plasmid", 5000)
        self.assertIn("no packaging limit", str(caught.exception))

    def test_the_plasmid_is_never_among_the_ranked_vectors(self):
        from acvd.ranking.tables import RANKED_VECTORS
        for species, vectors in RANKED_VECTORS.items():
            self.assertNotIn("plasmid", vectors, species)


class Promoters(unittest.TestCase):
    def test_the_selective_layout_uses_the_species_promoter(self):
        dog = rank(strategy="sui", gene="HSV-TK")
        cat = rank(species="cat", strategy="sui", gene="HSV-TK")
        self.assertIn("cTERT", {o.config.promoter for o in dog.options})
        self.assertIn("hTERT", {o.config.promoter for o in cat.options})
        self.assertNotIn("cTERT", {o.config.promoter for o in cat.options})

    def test_every_option_promoter_is_in_the_catalogue(self):
        for species in SPECIES_ORDER:
            for o in rank(species=species, gene="TP53").options:
                self.assertIn(o.config.promoter, PROMOTERS, (species, o.key))

    def test_arrangement_promoter_resolves_the_species_dependent_layout(self):
        self.assertEqual(arrangement_promoter("selective", "dog"), "cTERT")
        self.assertEqual(arrangement_promoter("selective", "cat"), "hTERT")
        self.assertEqual(arrangement_promoter("selective", "horse"), "hTERT")
        self.assertEqual(arrangement_promoter("strong", "cat"), "EF1a")
        self.assertIsNone(arrangement_promoter("standard", "dog"))

    def test_the_horse_is_told_its_selective_promoter_is_borrowed(self):
        res = rank(species="horse", strategy="sui", gene="HSV-TK")
        option = next(o for o in res.options if o.config.promoter == "hTERT")
        self.assertIn("No equine tumour-upregulated promoter", option.generated_because)

    def test_the_ranking_and_the_design_check_word_that_fact_the_same_way(self):
        # The same fact reaches the reader twice, in the ranking and in the design checks of
        # the file it writes. They used to disagree -- "No cat ..." against "No feline ..." --
        # which reads like two different findings about two different things.
        from acvd.design import build_design
        for species, adjective in (("cat", "feline"), ("horse", "equine")):
            res = rank(species=species, strategy="sui", gene="HSV-TK")
            option = next(o for o in res.options if o.config.promoter == "hTERT")
            design = build_design(option.config)
            phrase = "No %s tumour-upregulated promoter has been characterized" % adjective
            self.assertIn(phrase, option.generated_because, species)
            self.assertIn(phrase, " ".join(m[1] for m in design.messages), species)


class Scores(unittest.TestCase):
    def test_in_vivo_prefers_a_non_integrating_vector(self):
        res = rank(setting="in vivo")
        self.assertEqual(res.setting, "in vivo")
        self.assertEqual(res.options[0].vector, "aav")

    def test_ex_vivo_prefers_lentivirus(self):
        res = rank(setting="ex vivo")
        self.assertEqual(res.options[0].vector, "lenti")

    def test_canine_adenovirus_beats_lentivirus_in_vivo_and_loses_ex_vivo(self):
        in_vivo = {o.vector: o.applicability for o in rank(setting="in vivo").options
                   if o.arrangement == "strong"}
        ex_vivo = {o.vector: o.applicability for o in rank(setting="ex vivo").options
                   if o.arrangement == "strong"}
        self.assertGreater(in_vivo["cav2"], in_vivo["lenti"])
        self.assertLess(ex_vivo["cav2"], ex_vivo["lenti"])

    def test_an_unset_setting_does_not_separate_the_vectors(self):
        res = rank()
        by_vector = {}
        for o in res.options:
            if o.arrangement == "strong":
                by_vector[o.vector] = o.score("setting").points
        self.assertEqual(len(set(by_vector.values())), 1)

    def test_car_assumes_ex_vivo_and_says_so(self):
        res = rank(strategy="car", gene="CD20")
        self.assertEqual(res.setting, "ex vivo")
        self.assertIn("assumed", res.setting_note)

    def test_xenogeneic_vaccination_assumes_in_vivo(self):
        self.assertEqual(rank(strategy="xeno", gene="Human tyrosinase").setting, "in vivo")

    def test_an_explicit_setting_overrides_the_strategy_assumption(self):
        res = rank(strategy="car", gene="CD20", setting="in vivo")
        self.assertEqual(res.setting, "in vivo")
        self.assertIn("set by you", res.setting_note)

    def test_an_unknown_setting_is_rejected(self):
        with self.assertRaises(ValueError):
            rank(setting="in the dish")

    def test_every_criterion_is_within_its_maximum(self):
        for o in rank().options:
            for s in o.scores:
                self.assertTrue(0 <= s.points <= s.maximum, (o.key, s.key))
            self.assertEqual(o.total, sum(s.points for s in o.scores))

    def test_an_option_that_does_not_fit_scores_zero_and_ranks_last(self):
        res = rank(strategy="xeno", gene="Human CSPG4")      # a 6,966 bp antigen
        unfit = [o for o in res.options if not o.feasible]
        self.assertTrue(unfit)
        for o in unfit:
            self.assertEqual(o.applicability, 0)
        fitting = [o.rank for o in res.options if o.feasible]
        if fitting:
            self.assertLess(max(fitting), min(o.rank for o in unfit))

    def test_options_that_do_not_fit_are_ordered_by_how_close_they_are(self):
        res = rank(strategy="xeno", gene="Human CSPG4")
        unfit = [o for o in res.options if not o.feasible]
        ratios = [o.cassette / o.limit for o in unfit]
        self.assertEqual(ratios, sorted(ratios))

    def test_capacity_points_fall_as_the_cassette_grows(self):
        limit = CAPACITY["aav"][0]
        full = capacity_points("aav", int(0.5 * limit))[0]
        tight = capacity_points("aav", int(0.97 * limit))[0]
        over = capacity_points("aav", limit + 1)
        self.assertEqual(full, 30)
        self.assertLess(tight, full)
        self.assertEqual(over[0], 0)
        self.assertFalse(over[1])

    def test_lentivirus_tolerates_a_little_over_its_ceiling(self):
        limit = CAPACITY["lenti"][0]
        points, feasible, _reason, _short = capacity_points("lenti", int(limit * 1.1))
        self.assertTrue(feasible)
        self.assertGreater(points, 0)
        self.assertFalse(capacity_points("lenti", int(limit * 1.3))[1])

    def test_canine_adenovirus_has_no_tolerance_above_its_capacity(self):
        self.assertFalse(capacity_points("cav2", CAPACITY["cav2"][0] + 1)[1])

    def test_a_t_cell_strategy_penalises_a_promoter_that_is_not_for_t_cells(self):
        strong = expression_points("car", "MND")[0]
        weak = expression_points("car", "CMV")[0]
        self.assertGreater(strong, weak)

    def test_a_selective_strategy_rewards_a_tumour_promoter(self):
        self.assertGreater(expression_points("sui", "cTERT")[0], expression_points("sui", "EF1a")[0])

    def test_vaccination_rewards_a_strong_promoter_and_ignores_selectivity(self):
        self.assertGreaterEqual(expression_points("xeno", "CMV")[0],
                                expression_points("xeno", "cTERT")[0])

    def test_cryptic_signals_cost_more_in_a_lentivirus_than_in_a_dna_vector(self):
        profile = profile_insert(Config(gene="Custom", sequence="ATG" + "AATAAA" * 3 + "GCG"))
        self.assertTrue(profile.polya)
        lenti = insert_points("lenti", profile)[0]
        for dna in ("aav", "cav2"):
            self.assertGreater(insert_points(dna, profile)[0], lenti, dna)


class Modifications(unittest.TestCase):
    def test_modifications_are_measured_against_the_plain_layout(self):
        for o in rank(setting="in vivo").options:
            delta = sum(m.bp for m in o.applied_mods)
            self.assertEqual(o.cassette, o.base_cassette + delta, o.key)

    def test_switching_modifications_off_leaves_the_plain_layout(self):
        plain = rank(optimize=False)
        for o in plain.options:
            self.assertEqual(o.cassette, o.base_cassette, o.key)
            self.assertEqual(o.mods, [])
        self.assertFalse(plain.optimized)

    def test_a_therapeutic_design_for_a_patient_loses_its_marker(self):
        res = rank(setting="in vivo", marker="EGFP")
        for o in res.options:
            self.assertEqual(o.config.marker, "none", o.key)
            self.assertIn("marker", [m.key for m in o.applied_mods])

    def test_a_therapeutic_design_moves_to_kanamycin(self):
        for o in rank().options:
            self.assertEqual(o.config.resistance, "KanR", o.key)

    def test_research_modelling_keeps_ampicillin_and_its_marker(self):
        for o in rank(strategy="model", gene="MYC", marker="Puro").options:
            self.assertEqual(o.config.resistance, "AmpR", o.key)

    def test_aav_swaps_bgh_for_the_shorter_sv40_signal(self):
        res = rank(polya="bGH")
        for o in res.options:
            if o.vector in ("aav", "cav2"):
                self.assertEqual(o.config.polya, "SV40", o.key)

    def test_wpre_is_dropped_only_when_that_makes_the_cassette_fit(self):
        res = rank(gene="RB1")                 # 2,787 bp, tight in AAV
        for o in res.options:
            if "wpre-drop" in [m.key for m in o.applied_mods]:
                self.assertTrue(o.feasible, o.key)
                self.assertFalse(o.config.wpre, o.key)

    def test_every_modification_carries_a_reason(self):
        for o in rank(setting="in vivo", marker="EGFP", polya="bGH").options:
            for m in o.mods:
                self.assertTrue(m.title and m.reason, (o.key, m.key))


class Text(unittest.TestCase):
    def setUp(self):
        self.res = rank(setting="in vivo")

    def test_the_summary_names_the_species_and_the_setting(self):
        text = ranking_summary(self.res)
        self.assertIn("Species: Dog", text)
        self.assertIn("in vivo", text)

    def test_the_summary_tells_the_cat_apart_from_the_dog(self):
        self.assertIn("Species: Cat", ranking_summary(rank(species="cat", gene="TP53")))

    def test_the_summary_names_the_horse(self):
        self.assertIn("Species: Horse", ranking_summary(rank(species="horse", gene="TP53")))

    def test_the_aav_immunity_note_is_the_species_own_survey_result(self):
        wanted = {"dog": "pooled dog serum", "cat": "Swiss cantons", "horse": "AAV5"}
        for species, phrase in wanted.items():
            res = rank(species=species, gene="TP53")
            aav = next(o for o in res.options if o.vector == "aav")
            text = explain_option(res, aav.rank)
            self.assertIn(phrase, text, species)
        # and each species gets only its own
        horse = rank(species="horse", gene="TP53")
        aav = next(o for o in horse.options if o.vector == "aav")
        self.assertNotIn("Swiss cantons", explain_option(horse, aav.rank))

    def test_the_table_has_a_header_and_one_row_per_option(self):
        rows = options_table(self.res).splitlines()
        self.assertEqual(rows[0].split()[0], "Rank")
        self.assertEqual(len(rows), len(self.res.options) + 1)

    def test_fit_text_states_the_percentage_used(self):
        for o in self.res.options:
            self.assertIn("%d%%" % round(100 * o.cassette / o.limit), fit_text(o))

    def test_every_option_can_be_explained_and_names_its_numbers(self):
        for i, o in enumerate(self.res.options):
            text = explain_option(self.res, i)
            self.assertIn(o.title, text)
            self.assertIn(str(o.applicability), text)
            self.assertIn(format(o.cassette, ","), text)

    def test_the_explanation_compares_against_every_other_option(self):
        parts = explain_option_parts(self.res, 0)
        compares = [t for tag, t in parts if t.startswith(("Above", "Below"))]
        self.assertEqual(len(compares), len(self.res.options) - 1)

    def test_compare_line_says_which_way_round_it_is(self):
        first, last = self.res.options[0], self.res.options[-1]
        self.assertEqual(compare_line(first, last)[0], "good")
        self.assertEqual(compare_line(last, first)[0], "bad")
        self.assertTrue(compare_line(first, last)[1].startswith("Above #"))
        self.assertTrue(compare_line(last, first)[1].startswith("Below #"))

    def test_a_fitting_option_is_said_to_outrank_one_that_does_not_fit(self):
        res = rank(strategy="xeno", gene="Human CSPG4")
        fitting = [o for o in res.options if o.feasible]
        unfit = [o for o in res.options if not o.feasible]
        if fitting and unfit:
            self.assertIn("options that fit always rank first",
                          compare_line(fitting[0], unfit[0])[1])

    def test_the_modifications_tab_lists_what_was_applied_and_skipped(self):
        parts = modification_parts(rank(setting="in vivo", marker="EGFP"), 0)
        text = " ".join(t for _tag, t in parts)
        self.assertIn("Modifications to option 1", text)
        self.assertIn("marker", text.lower())

    def test_the_canine_adenovirus_notes_mention_the_vaccination_problem(self):
        texts = [explain_option(self.res, i) for i, o in enumerate(self.res.options)
                 if o.vector == "cav2"]
        self.assertTrue(texts)
        self.assertTrue(any("vaccinated" in t for t in texts))

    def test_a_cassette_that_fits_nowhere_points_at_plasmid_dna(self):
        res = rank(strategy="xeno", gene="Human CSPG4", species="dog")
        if not any(o.feasible for o in res.options):
            self.assertIn("plasmid DNA", ranking_summary(res))

    def test_the_report_covers_every_option(self):
        text = options_report(self.res)
        for o in self.res.options:
            self.assertIn(o.title, text)

    def test_the_report_is_written_with_a_sanitised_stem(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write_options_report(self.res, folder, "dog/TP53 rep")
            self.assertEqual(os.path.basename(path), "dog_TP53_rep_vector_options.txt")
            with open(path, "rb") as fh:
                self.assertNotIn(b"\r\n", fh.read())


class UseAnOption(unittest.TestCase):
    def test_the_chosen_option_overwrites_the_vector_and_promoter(self):
        res = rank(setting="in vivo")
        chosen = res.options[0]
        cfg = config_for_option(Config(gene="TP53"), res, chosen)
        self.assertEqual(cfg.vector, chosen.vector)
        self.assertEqual(cfg.promoter, chosen.config.promoter)
        self.assertEqual(cfg.species, res.species)

    def test_the_basis_records_the_option_and_is_appended(self):
        res = rank()
        cfg = config_for_option(Config(gene="TP53", basis="from the copy-number run"),
                                res, res.options[0])
        self.assertIn("from the copy-number run", cfg.basis)
        self.assertIn("Vector option #1", cfg.basis)
        self.assertIn("dog", cfg.basis)

    def test_every_option_design_carries_its_basis(self):
        for o in rank().options:
            self.assertIn("Vector option #%d" % o.rank, o.design.basis)


class ExplainArgument(unittest.TestCase):
    def test_a_number_selects_one_option(self):
        self.assertEqual(parse_explain("2", 9), [1])

    def test_all_selects_every_option(self):
        self.assertEqual(parse_explain("all", 3), [0, 1, 2])

    def test_out_of_range_and_nonsense_are_rejected(self):
        for value in ("0", "10", "nope"):
            with self.assertRaises(ValueError):
                parse_explain(value, 9)


class TheCanineAdenovirusTitreScreen(unittest.TestCase):
    """Most dogs are vaccinated against CAV2, so the safety score waits on a titre screen."""

    def cav2_safety(self, **kw):
        res = rank_vector_options(Config(gene="TP53", strategy="rep", species="dog"),
                                  "in vivo", **kw)
        option = next(o for o in res.options if o.vector == "cav2")
        return option.score("safety")

    def test_the_score_is_reduced_until_a_screen_is_declared(self):
        unscreened = self.cav2_safety()
        screened = self.cav2_safety(cav2_prescreen=True)
        self.assertEqual(screened.points - unscreened.points, CAV2_NO_SCREEN_PENALTY)
        self.assertEqual(screened.points, SAFETY["cav2"][0])

    def test_the_reduced_score_says_what_would_restore_it(self):
        reason = self.cav2_safety().reason
        self.assertIn("neutralizing-antibody screen", reason)
        self.assertIn("--cav2-prescreen", reason)
        self.assertIn("not screened", self.cav2_safety().short)

    def test_declaring_the_screen_is_not_a_promise_that_it_was_negative(self):
        self.assertIn("A high titre still argues against the vector",
                      self.cav2_safety(cav2_prescreen=True).reason)
        self.assertIn("not a prediction that it will be negative", self.cav2_safety().reason)

    def test_the_other_vectors_are_unaffected_by_the_declaration(self):
        for vector in ("lenti", "aav"):
            points = []
            for pre in (False, True):
                res = rank_vector_options(Config(gene="TP53", strategy="rep"), "in vivo",
                                          cav2_prescreen=pre)
                option = next(o for o in res.options if o.vector == vector)
                points.append(option.score("safety").points)
            self.assertEqual(points[0], points[1], vector)

    def test_oncogene_modelling_is_still_not_scored_for_clinical_safety(self):
        points, short, reason = safety_points("cav2", "model")
        self.assertEqual(points, 10)
        self.assertIn("Research use only", reason)
        self.assertEqual(short, "research use")


class TheRankingWeights(unittest.TestCase):
    """The weights are printed with the scores and can be changed."""

    def test_the_default_weights_still_add_up_to_a_hundred(self):
        self.assertEqual(sum(DEFAULT_WEIGHTS.values()), 100)
        self.assertEqual(rank().options[0].maximum, 100)

    def test_a_changed_weight_moves_only_that_criterion_s_maximum(self):
        res = rank_vector_options(Config(gene="TP53", strategy="rep"), "in vivo",
                                  weights={"safety": 25})
        safety = res.options[0].score("safety")
        self.assertEqual(safety.maximum, 25)
        for other in res.options[0].scores:
            if other.key != "safety":
                self.assertEqual(other.maximum, DEFAULT_WEIGHTS[other.key])

    def test_a_criterion_keeps_its_share_when_it_is_rescaled(self):
        plain = rank_vector_options(Config(gene="TP53", strategy="rep"), "in vivo")
        doubled = rank_vector_options(Config(gene="TP53", strategy="rep"), "in vivo",
                                      weights={"safety": 20})
        for a, b in zip(plain.options, doubled.options):
            self.assertEqual(b.score("safety").points, a.score("safety").points * 2)

    def test_the_denominator_follows_the_weights_rather_than_saying_a_hundred(self):
        res = rank_vector_options(Config(gene="TP53", strategy="rep"), "in vivo",
                                  weights={"safety": 25})
        self.assertEqual(res.options[0].maximum, 115)
        self.assertIn("of 115", explain_option(res, 0))
        self.assertNotIn("Applicability %d of 100" % res.options[0].applicability,
                         explain_option(res, 0))

    def test_the_rule_text_is_written_from_the_weights_in_force(self):
        text = how_scores_work(criteria_with({"safety": 25}))
        self.assertIn("vector safety profile 25", text)
        self.assertIn("25 instead of 10", text)
        self.assertIn("add up to 115", text)

    def test_the_default_rule_text_says_nothing_about_changed_weights(self):
        self.assertNotIn("instead of", how_scores_work())
        self.assertIn("= 100", how_scores_work())

    def test_weights_are_read_from_text_and_bad_ones_are_refused(self):
        self.assertEqual(parse_weights("safety=25, capacity=20"), {"safety": 25, "capacity": 20})
        self.assertEqual(parse_weights(""), {})
        for bad in ("speed=10", "safety", "safety=lots", "safety=-1"):
            with self.assertRaises(ValueError, msg=bad):
                parse_weights(bad)


class WhatIsNotRanked(unittest.TestCase):
    """An excluded vector has not scored badly; it has not been scored."""

    def test_the_report_says_which_vectors_are_left_out_and_why(self):
        text = options_report(rank())
        self.assertIn("plasmid is left out", text)
        self.assertIn("has not scored badly here; it has not been scored", text)

    def test_the_vaccine_strategy_is_told_that_the_published_route_is_a_plasmid(self):
        self.assertIn("published canine work used a plasmid", NOT_RANKED)
        self.assertIn(NOT_RANKED, options_report(rank(strategy="xeno", gene="HuDo-CSPG4 chimera")))

    def test_no_ranked_option_is_a_plasmid(self):
        for species in ("dog", "cat", "horse"):
            self.assertNotIn("plasmid", RANKED_VECTORS[species])


class WhereTheElementsWereMeasured(unittest.TestCase):
    """A length in base pairs carries no species or tissue, so the catalogue says both."""

    def test_a_borrowed_promoter_is_marked_as_borrowed(self):
        note = measurement_note("EF1a", "canine")
        self.assertIn("human EEF1A1", note)
        self.assertIn("No canine, feline or equine comparison is traced here", note)
        self.assertIn("confirm activity in canine cells", note)

    def test_a_promoter_measured_in_the_species_is_not_called_borrowed(self):
        note = measurement_note("cTERT", "canine")
        self.assertIn("Measured in the target species", note)
        self.assertNotIn("the numbers are borrowed", note)

    def test_the_short_wpre_figure_is_marked_as_neuronal(self):
        note = measurement_note("WPRE3", "feline")
        self.assertIn("neurons", note)
        self.assertIn("a tumour cell is not a neuron", note)
        self.assertIn("has not traced which species", note)

    def test_every_promoter_in_the_catalogue_says_where_it_was_measured(self):
        for promoter in PROMOTERS:
            self.assertIn(promoter, MEASURED_IN, promoter)

    def test_an_unknown_element_gets_no_invented_provenance(self):
        self.assertEqual(measurement_note("not an element", "canine"), "")

    def test_the_designer_prints_it_with_the_design(self):
        design = build_design(Config(species="horse", strategy="rep", gene="TP53",
                                     promoter="EF1a"))
        self.assertTrue(any("Where this element was measured" in text
                            for _level, text in design.messages))


if __name__ == "__main__":
    unittest.main()
