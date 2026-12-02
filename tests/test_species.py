"""The species layer, and the internal consistency of the parts library.

These are the tests that catch a typo in the data: a strategy offering a gene that is not in
the library, a tumour pointing at a strategy its species does not have, a chromosome name in
an annotation that the genome does not contain.
"""

import unittest

from acvd.parts.elements import (CAPACITY, PROMOTER_NOTES, PROMOTER_SPECIES, PROMOTERS,
                                 TUMOR_SELECTIVE, VECTOR_LABELS)
from acvd.parts.genes import GENES, genes_for as genes_of_species
from acvd.parts.genome import (BUILDS, EXAMPLE_PARTIAL, EXAMPLE_UNIT_VALUES, UNIT_GENES,
                               UNIT_NOTES, n_units, unit_span, units, units_of)
from acvd.parts.species import SPECIES, SPECIES_ORDER, default_build, vectors_for
from acvd.parts.strategies import STRATEGIES, default_gene, default_promoter, genes_for, strategies_for
from acvd.parts.tumors import TUMORS
from acvd.ranking.tables import (ARRANGEMENTS_BY_STRATEGY, PROMOTER_TRAITS, RANKED_VECTORS,
                                 SAFETY, SETTING_FIT, SELECTIVE_PROMOTER, STRATEGY_NEEDS,
                                 arrangement_promoter)


class Karyotypes(unittest.TestCase):
    def test_the_dog_scores_thirty_eight_whole_chromosomes(self):
        self.assertEqual(n_units("dog", "canFam3"), 38)
        self.assertEqual(units("dog", "canFam3")[:3], ["1", "2", "3"])
        self.assertEqual(units("dog", "canFam3")[-1], "38")

    def test_the_cat_scores_arms_and_drops_the_two_missing_short_arms(self):
        got = units("cat", "felCat9")
        self.assertEqual(n_units("cat", "felCat9"), 34)        # 18 * 2 - 2
        self.assertEqual(got[:2], ["A1p", "A1q"])
        self.assertIn("F1q", got)
        self.assertNotIn("F1p", got)
        self.assertNotIn("F2p", got)

    def test_dog_units_span_the_whole_chromosome(self):
        chrom, lo, hi = unit_span("dog", "canFam3", "13")
        self.assertEqual((chrom, lo), ("13", 0))
        self.assertEqual(hi, BUILDS["dog"]["canFam3"]["chroms"]["13"][0])

    def test_cat_arms_meet_at_the_centromere_and_cover_the_chromosome(self):
        length, cen = BUILDS["cat"]["felCat9"]["chroms"]["A1"]
        self.assertEqual(unit_span("cat", "felCat9", "A1p"), ("A1", 0, cen))
        self.assertEqual(unit_span("cat", "felCat9", "A1q"), ("A1", cen, length))

    def test_units_of_groups_a_chromosome(self):
        self.assertEqual(units_of("cat", "felCat9", "B1"), ["B1p", "B1q"])
        self.assertEqual(units_of("cat", "felCat9", "F2"), ["F2q"])
        self.assertEqual(units_of("dog", "canFam3", "13"), ["13"])

    def test_every_centromere_lies_inside_its_chromosome(self):
        for species in SPECIES_ORDER:
            for build, spec in BUILDS[species].items():
                for chrom, (length, cen) in spec["chroms"].items():
                    self.assertGreater(length, 0, (species, chrom))
                    if cen is not None:
                        self.assertTrue(0 <= cen < length, (species, build, chrom))

    def test_every_unit_has_a_positive_span(self):
        for species in SPECIES_ORDER:
            build = default_build(species)
            for unit in units(species, build):
                _chrom, lo, hi = unit_span(species, build, unit)
                self.assertGreater(hi, lo, (species, unit))


class SpeciesTable(unittest.TestCase):
    def test_every_species_names_a_build_it_has(self):
        for species in SPECIES_ORDER:
            self.assertIn(default_build(species), BUILDS[species], species)

    def test_every_species_vector_has_a_label(self):
        for species in SPECIES_ORDER:
            for vector in vectors_for(species):
                self.assertIn(vector, VECTOR_LABELS, vector)

    def test_only_the_dog_offers_canine_adenovirus(self):
        self.assertIn("cav2", vectors_for("dog"))
        self.assertNotIn("cav2", vectors_for("cat"))

    def test_the_plasmid_is_available_to_both_species(self):
        for species in SPECIES_ORDER:
            self.assertIn("plasmid", vectors_for(species), species)

    def test_every_species_carries_the_notes_the_designer_prints(self):
        for species in SPECIES_ORDER:
            for key in ("label", "latin", "karyotype", "karyotype_note", "aav_note",
                        "clinical_note"):
                self.assertTrue(SPECIES[species][key], (species, key))


class Library(unittest.TestCase):
    def test_every_strategy_gene_is_in_the_gene_library(self):
        for key, strategy in STRATEGIES.items():
            for gene in strategy["genes"]:
                self.assertIn(gene, GENES, (key, gene))

    def test_every_gene_is_tagged_with_known_species(self):
        for gene, (length, _note, species) in GENES.items():
            self.assertTrue(species, gene)
            self.assertGreater(length, 0, gene)
            for s in species:
                self.assertIn(s, SPECIES, (gene, s))

    def test_every_strategy_offers_at_least_one_gene_per_species_it_serves(self):
        for key, strategy in STRATEGIES.items():
            for species in strategy["species"]:
                self.assertTrue(genes_for(key, species), (key, species))
                self.assertIn(default_gene(key, species), GENES, (key, species))

    def test_strategy_gene_lists_are_filtered_by_species(self):
        self.assertIn("MYC", genes_for("guide", "dog"))
        self.assertNotIn("MYC", genes_for("guide", "cat"))
        self.assertIn("CSNK2A1", genes_for("guide", "cat"))
        self.assertNotIn("CSNK2A1", genes_for("guide", "dog"))

    def test_xenogeneic_vaccination_is_offered_for_the_dog_only(self):
        self.assertIn("xeno", strategies_for("dog"))
        self.assertNotIn("xeno", strategies_for("cat"))

    def test_every_default_promoter_exists_or_is_the_fixed_u6(self):
        for key in STRATEGIES:
            for species in STRATEGIES[key]["species"]:
                promoter = default_promoter(key, species)
                if key == "guide":
                    self.assertIsNone(promoter, key)
                else:
                    self.assertIn(promoter, PROMOTERS, (key, species))

    def test_a_species_restricted_promoter_is_not_a_strategy_default_for_the_wrong_species(self):
        for key in STRATEGIES:
            for species in STRATEGIES[key]["species"]:
                promoter = default_promoter(key, species)
                if promoter in PROMOTER_SPECIES:
                    self.assertIn(species, PROMOTER_SPECIES[promoter], (key, species))

    def test_every_species_restricted_promoter_and_tumour_promoter_is_in_the_catalogue(self):
        for promoter in list(PROMOTER_SPECIES) + list(TUMOR_SELECTIVE) + list(PROMOTER_NOTES):
            self.assertIn(promoter, PROMOTERS, promoter)

    def test_genes_of_species_matches_the_tags(self):
        for species in SPECIES_ORDER:
            for gene in genes_of_species(species):
                self.assertIn(species, GENES[gene][2], (species, gene))


class Tumours(unittest.TestCase):
    def test_every_tumour_points_to_a_strategy_its_species_has(self):
        for species in SPECIES_ORDER:
            for key, entry in TUMORS[species].items():
                self.assertIn(entry["strategy"], strategies_for(species), (species, key))

    def test_every_tumour_gene_is_offered_by_the_strategy_for_that_species(self):
        for species in SPECIES_ORDER:
            for key, entry in TUMORS[species].items():
                self.assertIn(entry["gene"], genes_for(entry["strategy"], species),
                              (species, key))

    def test_every_tumour_carries_a_label_and_a_note(self):
        for species in SPECIES_ORDER:
            for key, entry in TUMORS[species].items():
                self.assertTrue(entry["label"], (species, key))
                self.assertGreater(len(entry["note"]), 80, (species, key))

    def test_every_signature_names_real_units_and_real_directions(self):
        for species in SPECIES_ORDER:
            known = set(units(species, default_build(species)))
            for key, entry in TUMORS[species].items():
                for unit, direction in entry["signature"]:
                    self.assertIn(unit, known, (species, key, unit))
                    self.assertIn(direction, ("gain", "loss"), (species, key, direction))


class Annotations(unittest.TestCase):
    def test_annotated_genes_sit_on_units_the_genome_has(self):
        for species in SPECIES_ORDER:
            known = set(units(species, default_build(species)))
            for gene, (unit, role) in UNIT_GENES[species].items():
                self.assertIn(unit, known, (species, gene, unit))
                self.assertIn(role, ("tsg", "onc"), (species, gene))

    def test_an_annotated_gene_in_the_library_is_tagged_for_that_species(self):
        """Some annotations exist only to explain a call.

        MDM4 and MCL1 are worth naming when their chromosome is gained, but no strategy
        offers them as an insert, so they are annotation-only and are absent from the gene
        library.  Any annotated gene that *is* in the library has to be offered for the
        species whose genome it was annotated on, or the advice engine would suggest a
        target the designer then refuses to build.
        """
        for species in SPECIES_ORDER:
            for gene in UNIT_GENES[species]:
                if gene in GENES:
                    self.assertIn(species, GENES[gene][2], (species, gene))

    def test_annotation_only_genes_are_the_ones_we_expect(self):
        absent = {gene for species in SPECIES_ORDER for gene in UNIT_GENES[species]
                  if gene not in GENES}
        self.assertEqual(absent, {"MDM4", "MCL1"})

    def test_unit_notes_name_real_units(self):
        for species in SPECIES_ORDER:
            known = set(units(species, default_build(species)))
            for unit, direction, label, note in UNIT_NOTES[species]:
                self.assertIn(unit, known, (species, unit))
                self.assertIn(direction, ("gain", "loss"), (species, unit))
                self.assertTrue(label and note, (species, unit))

    def test_example_values_name_real_units(self):
        for species in SPECIES_ORDER:
            known = set(units(species, default_build(species)))
            for unit in EXAMPLE_UNIT_VALUES[species]:
                self.assertIn(unit, known, (species, unit))
            self.assertIn(EXAMPLE_PARTIAL[species], known, species)

    def test_the_partially_altered_example_unit_is_not_also_given_a_value(self):
        for species in SPECIES_ORDER:
            self.assertNotIn(EXAMPLE_PARTIAL[species], EXAMPLE_UNIT_VALUES[species], species)


class RankingTables(unittest.TestCase):
    def test_every_ranked_vector_is_available_to_its_species_and_has_a_capacity(self):
        for species, vectors in RANKED_VECTORS.items():
            self.assertIn(species, SPECIES)
            for vector in vectors:
                self.assertIn(vector, vectors_for(species), (species, vector))
                self.assertIn(vector, CAPACITY, vector)

    def test_the_plasmid_is_never_ranked_because_it_has_no_packaging_limit(self):
        self.assertNotIn("plasmid", CAPACITY)
        for vectors in RANKED_VECTORS.values():
            self.assertNotIn("plasmid", vectors)

    def test_every_ranked_vector_has_setting_and_safety_entries(self):
        for vectors in RANKED_VECTORS.values():
            for vector in vectors:
                self.assertIn(vector, SAFETY, vector)
                for setting in SETTING_FIT:
                    self.assertIn(vector, SETTING_FIT[setting], (setting, vector))

    def test_every_strategy_has_layouts_and_needs(self):
        for key in STRATEGIES:
            self.assertIn(key, ARRANGEMENTS_BY_STRATEGY, key)
            if key != "guide":
                self.assertIn(key, STRATEGY_NEEDS, key)

    def test_every_layout_promoter_resolves_and_has_traits(self):
        for species in SPECIES_ORDER:
            for key in strategies_for(species):
                for arr in ARRANGEMENTS_BY_STRATEGY[key]:
                    promoter = arrangement_promoter(arr, species)
                    if promoter is None:
                        self.assertEqual(key, "guide")
                        continue
                    self.assertIn(promoter, PROMOTERS, (species, key, arr))
                    self.assertIn(promoter, PROMOTER_TRAITS, (species, key, arr))

    def test_the_selective_promoter_is_allowed_in_its_species(self):
        for species, promoter in SELECTIVE_PROMOTER.items():
            self.assertIn(promoter, TUMOR_SELECTIVE, promoter)
            if promoter in PROMOTER_SPECIES:
                self.assertIn(species, PROMOTER_SPECIES[promoter], (species, promoter))


if __name__ == "__main__":
    unittest.main()
