import unittest

from acvd.design import build_design, cassette_limit
from acvd.model import Config
from acvd.parts import SGRNA_SCAFFOLD, SHRNA_LOOP
from acvd.seqops import revcomp

ORF = "ATG" + "GCG" * 10          # 33 bp, in frame, no internal stop
TARGET = "GTTGGAGCTGATGGCGTAGG"   # 20 nt, no TTTT


def ids(design):
    return [f.id for f in design.features]


def levels(design, level):
    return [text for lv, text in design.messages if lv == level]


class Backbone(unittest.TestCase):
    def test_lentivirus_has_ltrs_and_packaging_elements(self):
        got = ids(build_design(Config(vector="lenti", gene="TP53")))
        self.assertEqual(got[:4], ["ltr5", "psi", "rre", "cppt"])
        self.assertIn("ltr3", got)

    def test_aav_has_itrs_and_no_ltrs(self):
        got = ids(build_design(Config(vector="aav", gene="TP53")))
        self.assertEqual(got[0], "itr5")
        self.assertIn("itr3", got)
        self.assertNotIn("ltr5", got)

    def test_canine_adenovirus_has_itrs_and_a_packaging_signal(self):
        design = build_design(Config(vector="cav2", gene="TP53"))
        got = ids(design)
        self.assertEqual(got[:2], ["itr5", "psi"])
        self.assertIn("itr3", got)
        self.assertNotIn("ltr5", got)
        names = [f.name for f in design.features]
        self.assertIn("5' ITR (CAV2)", names)

    def test_plasmid_has_no_viral_elements_and_no_wpre(self):
        got = ids(build_design(Config(vector="plasmid", gene="TP53")))
        for absent in ("ltr5", "ltr3", "itr5", "itr3", "f1", "wpre"):
            self.assertNotIn(absent, got)

    def test_canine_adenovirus_leaves_out_wpre_by_default(self):
        self.assertNotIn("wpre", ids(build_design(Config(vector="cav2", gene="TP53"))))

    def test_every_vector_carries_bacterial_selection_and_origin(self):
        for vector in ("lenti", "aav", "cav2", "plasmid"):
            got = ids(build_design(Config(vector=vector, gene="TP53")))
            self.assertEqual(got[-2:], ["res", "ori"], vector)


class AssumptionsTheCodeRestsOn(unittest.TestCase):
    """Two places take a shortcut that is only valid while a data table stays as it is.
    If the table changes, the shortcut goes wrong quietly, so it is asserted here."""

    def test_every_restriction_site_is_palindromic(self):
        # check_insert scans one strand only. That finds every site of a palindromic
        # recogniser and exactly half the sites of a non-palindromic one, so adding an
        # enzyme like BsmBI would silently under-report. Make it fail loudly instead.
        from acvd.parts.enzymes import RESTRICTION_SITES
        from acvd.seqops import revcomp
        for enzyme, site in RESTRICTION_SITES.items():
            self.assertEqual(site, revcomp(site),
                             "%s (%s) is not palindromic, so a one-strand scan would miss "
                             "half of its sites" % (enzyme, site))

    def test_the_strong_layout_is_built_first_wherever_a_compact_one_exists(self):
        # The ranking describes the compact layout as saving so many bp "compared with the
        # strong layout", and it gets that reference from whichever arrangement it built
        # first for the vector. That is only the strong layout because strong is listed
        # first; if it stopped being first the saving would be measured against the wrong
        # thing and the sentence would be false.
        from acvd.ranking.tables import ARRANGEMENTS_BY_STRATEGY
        for strategy, arrangements in ARRANGEMENTS_BY_STRATEGY.items():
            if "compact" in arrangements:
                self.assertEqual(arrangements[0], "strong", strategy)


class Species(unittest.TestCase):
    def test_the_species_reaches_the_design_and_its_name(self):
        design = build_design(Config(species="cat", gene="TP53"))
        self.assertEqual(design.species, "cat")
        self.assertIn("cat", design.name)

    def test_a_vector_the_species_does_not_have_is_rejected(self):
        with self.assertRaises(ValueError) as caught:
            build_design(Config(species="cat", vector="cav2", gene="TP53"))
        self.assertIn("lenti, aav, plasmid", str(caught.exception))

    def test_a_strategy_the_species_does_not_have_is_rejected(self):
        with self.assertRaises(ValueError):
            build_design(Config(species="cat", strategy="xeno", gene="Human tyrosinase"))

    def test_an_unknown_species_is_rejected(self):
        with self.assertRaises(ValueError):
            build_design(Config(species="ferret", gene="TP53"))

    def test_the_species_default_promoter_is_used_for_a_selective_strategy(self):
        dog = build_design(Config(species="dog", strategy="sui", gene="HSV-TK"))
        cat = build_design(Config(species="cat", strategy="sui", gene="HSV-TK"))
        self.assertIn("cTERT promoter", [f.name for f in dog.features])
        self.assertIn("hTERT promoter", [f.name for f in cat.features])

    def test_a_canine_promoter_in_a_cat_warns(self):
        design = build_design(Config(species="cat", promoter="cTERT", gene="TP53"))
        self.assertTrue(any("only been characterized in the dog" in t
                            for t in levels(design, "warn")))

    def test_a_canine_gene_in_a_cat_warns_without_refusing(self):
        design = build_design(Config(species="cat", strategy="guide", gene="MYC",
                                     target=TARGET))
        self.assertTrue(any("listed in this library for the dog" in t
                            for t in levels(design, "warn")))

    def test_the_cat_is_told_no_feline_selective_promoter_is_characterized(self):
        design = build_design(Config(species="cat", strategy="flag", gene="CALR"))
        self.assertTrue(any("No feline tumour-upregulated promoter" in t
                            for t in levels(design, "warn")))

    def test_the_dog_gets_its_own_aav_antibody_note(self):
        dog = " ".join(levels(build_design(Config(species="dog", vector="aav", gene="TP53")),
                              "info"))
        cat = " ".join(levels(build_design(Config(species="cat", vector="aav", gene="TP53")),
                              "info"))
        self.assertIn("pooled dog serum", dog)
        self.assertIn("Swiss cantons", cat)
        self.assertNotEqual(dog, cat)

    def test_a_guide_design_says_to_use_the_species_sequence(self):
        for species in ("dog", "cat", "horse"):
            design = build_design(Config(species=species, strategy="guide", gene="Custom",
                                         target=TARGET))
            self.assertTrue(any("will usually not match" in t for t in levels(design, "info")),
                            species)

    def test_a_gene_listed_for_two_species_is_described_with_a_plural(self):
        design = build_design(Config(species="horse", gene="iCasp9", strategy="sui"))
        note = next(t for t in levels(design, "warn") if "listed in this library" in t)
        self.assertIn("for the dog and cat", note)
        self.assertIn("in those species", note)
        self.assertNotIn("in that species", note)

    def test_a_gene_listed_for_one_species_keeps_the_singular(self):
        design = build_design(Config(species="dog", gene="BPV-1 E5", strategy="guide",
                                     target=TARGET))
        note = next(t for t in levels(design, "warn") if "listed in this library" in t)
        self.assertIn("in that species", note)

    def test_the_horse_is_told_no_equine_selective_promoter_is_characterized(self):
        design = build_design(Config(species="horse", strategy="flag", gene="CALR"))
        self.assertTrue(any("No equine tumour-upregulated promoter" in t
                            for t in levels(design, "warn")))

    def test_the_dog_is_not_warned_about_its_own_selective_promoter(self):
        design = build_design(Config(species="dog", strategy="sui", gene="HSV-TK"))
        self.assertFalse([t for t in levels(design, "warn")
                          if "tumour-upregulated promoter has been characterized" in t])

    def test_the_horse_has_no_canine_adenovirus_and_no_car(self):
        with self.assertRaises(ValueError) as caught:
            build_design(Config(species="horse", vector="cav2", gene="TP53"))
        self.assertIn("lenti, aav, plasmid", str(caught.exception))
        with self.assertRaises(ValueError):
            build_design(Config(species="horse", strategy="car", gene="HER2"))

    def test_the_horse_gets_its_own_aav_antibody_note(self):
        notes = " ".join(levels(build_design(Config(species="horse", vector="aav",
                                                    gene="TP53")), "info"))
        self.assertIn("AAV5", notes)

    def test_a_papillomavirus_guide_is_told_the_target_is_an_episome(self):
        design = build_design(Config(species="horse", strategy="guide", gene="BPV-1 E5",
                                     target=TARGET))
        note = next(t for t in levels(design, "info") if "episome" in t)
        self.assertIn("BPV-1 E5", note)
        self.assertIn("not the host genome", note)
        self.assertIn("if the virus has integrated", note)   # the caveat, not just the upside
        # The generic "design it against the horse sequence" line would be wrong here: the
        # sequence to design against is the virus's.
        self.assertFalse([t for t in levels(design, "info") if "will usually not match" in t])

    def test_each_papillomavirus_target_names_its_own_virus_and_its_own_tumour(self):
        # The sarcoid genes are bovine papillomavirus; EcPV2 is a different virus in a
        # different tumour. One blanket sentence for both was wrong for EcPV2.
        wanted = {"BPV-1 E5": ("bovine papillomavirus", "sarcoid"),
                  "BPV-1 E6": ("bovine papillomavirus", "sarcoid"),
                  "BPV-1 E7": ("bovine papillomavirus", "sarcoid"),
                  "EcPV2 E6/E7": ("Equus caballus papillomavirus 2",
                                  "genital squamous cell carcinoma")}
        for gene, (virus, lesion) in wanted.items():
            design = build_design(Config(species="horse", strategy="guide", gene=gene,
                                         target=TARGET))
            note = next(t for t in levels(design, "info") if "episome" in t)
            self.assertIn(virus, note, gene)
            self.assertIn(lesion, note, gene)
        ecpv2 = build_design(Config(species="horse", strategy="guide", gene="EcPV2 E6/E7",
                                    target=TARGET))
        note = next(t for t in levels(ecpv2, "info") if "episome" in t)
        self.assertNotIn("bovine", note)
        self.assertNotIn("sarcoid", note)

    def test_a_host_gene_guide_in_a_horse_gets_the_ordinary_species_note_instead(self):
        design = build_design(Config(species="horse", strategy="guide", gene="STX17",
                                     target=TARGET))
        self.assertFalse([t for t in levels(design, "info") if "episome" in t])
        self.assertTrue([t for t in levels(design, "info") if "will usually not match" in t])

    def test_a_xenogeneic_horse_design_is_told_the_antigens_did_not_work_in_horses(self):
        design = build_design(Config(species="horse", strategy="xeno", vector="plasmid",
                                     gene="Human gp100"))
        self.assertTrue(any("IL-12" in t for t in levels(design, "info")))


class Tumours(unittest.TestCase):
    def test_a_tumour_type_adds_its_published_note(self):
        design = build_design(Config(tumor="urothelial", strategy="guide", gene="BRAF",
                                     target=TARGET))
        self.assertTrue(any("V595E" in t for t in levels(design, "info")))

    def test_a_mismatched_strategy_is_pointed_out_without_being_blocked(self):
        design = build_design(Config(tumor="melanoma", strategy="rep", gene="TP53"))
        self.assertTrue(any("points to the xenogeneic" in t for t in levels(design, "info")))

    def test_a_matching_strategy_is_not_second_guessed(self):
        design = build_design(Config(tumor="melanoma", strategy="xeno",
                                     gene="Human tyrosinase", vector="plasmid"))
        self.assertFalse(any("points to the" in t for t in levels(design, "info")))

    def test_a_tumour_the_species_does_not_have_is_rejected(self):
        with self.assertRaises(ValueError):
            build_design(Config(species="cat", tumor="urothelial", gene="TP53"))


class Layout(unittest.TestCase):
    def test_features_tile_the_sequence_without_gaps_or_overlaps(self):
        design = build_design(Config(gene="TP53", sequence=ORF, marker="EGFP"))
        position = 1
        for feature in design.features:
            self.assertEqual(feature.start, position, feature.id)
            self.assertEqual(feature.end, feature.start + feature.length - 1, feature.id)
            position = feature.end + 1
        self.assertEqual(position - 1, design.total)

    def test_total_equals_sum_of_feature_lengths(self):
        design = build_design(Config(gene="TP53", sequence=ORF))
        self.assertEqual(design.total, sum(f.length for f in design.features))

    def test_assembled_sequence_is_the_concatenation_of_features(self):
        design = build_design(Config(gene="TP53", sequence=ORF))
        self.assertEqual(design.seq, "".join(f.seq for f in design.features))

    def test_missing_sequences_become_n_placeholders(self):
        design = build_design(Config(gene="TP53"))
        goi = next(f for f in design.features if f.id == "goi")
        self.assertEqual(goi.seq, "N" * goi.length)
        self.assertIn("placeholder", " ".join(levels(design, "warn")))

    def test_cassette_flag_covers_only_elements_inside_the_vector_ends(self):
        for vector, ends in (("aav", ("itr5", "itr3")), ("cav2", ("itr5", "itr3")),
                             ("lenti", ("ltr5", "ltr3"))):
            design = build_design(Config(vector=vector, gene="TP53"))
            inside = [f.id for f in design.features if f.in_cassette]
            for end in ends:
                self.assertNotIn(end, inside, vector)
            self.assertIn("goi", inside, vector)
            self.assertIn("prom", inside, vector)


class Cassettes(unittest.TestCase):
    def test_shrna_hairpin_is_sense_loop_antisense(self):
        design = build_design(Config(strategy="guide", gene="MYC", target=TARGET))
        guide = next(f for f in design.features if f.id == "guide")
        self.assertEqual(guide.seq, TARGET + SHRNA_LOOP + revcomp(TARGET))
        self.assertEqual(guide.length, len(guide.seq))

    def test_sgrna_is_protospacer_plus_scaffold(self):
        design = build_design(Config(strategy="guide", gene="MYC", target=TARGET,
                                     guide_type="sgRNA"))
        guide = next(f for f in design.features if f.id == "guide")
        self.assertEqual(guide.seq, TARGET + SGRNA_SCAFFOLD)

    def test_guide_strategy_uses_u6_and_a_pol_iii_terminator(self):
        got = ids(build_design(Config(strategy="guide", gene="MYC", target=TARGET)))
        self.assertIn("u6", got)
        self.assertIn("term", got)
        self.assertNotIn("prom", got)
        self.assertNotIn("kozak", got)

    def test_guide_marker_gets_its_own_pgk_promoter(self):
        got = ids(build_design(Config(strategy="guide", gene="MYC", target=TARGET,
                                      marker="Puro")))
        self.assertEqual(got[got.index("term") + 1:got.index("term") + 3], ["pgk", "mark2"])

    def test_car_chains_the_domains_in_frame_order(self):
        got = ids(build_design(Config(strategy="car", gene="CD20")))
        self.assertEqual([i for i in got if i in ("lead", "goi", "hinge", "costim", "cd3z")],
                         ["lead", "goi", "hinge", "costim", "cd3z"])

    def test_car_without_costimulatory_domain_omits_it(self):
        got = ids(build_design(Config(strategy="car", gene="CD20", costim="none")))
        self.assertNotIn("costim", got)

    def test_car_is_told_to_use_species_orthologues(self):
        design = build_design(Config(strategy="car", gene="CD20"))
        self.assertTrue(any("orthologues" in t for t in levels(design, "info")))

    def test_xenogeneic_vaccination_in_a_virus_warns(self):
        plasmid = build_design(Config(strategy="xeno", gene="Human tyrosinase",
                                      vector="plasmid"))
        virus = build_design(Config(strategy="xeno", gene="Human tyrosinase", vector="lenti"))
        self.assertFalse(any("capsid" in t for t in levels(plasmid, "warn")))
        self.assertTrue(any("capsid" in t for t in levels(virus, "warn")))

    def test_p2a_marker_puts_the_single_stop_after_the_reporter(self):
        got = ids(build_design(Config(gene="TP53", marker="EGFP", link="P2A")))
        self.assertEqual(got.index("stop"), got.index("mark") + 1)
        self.assertEqual(got.count("stop"), 1)

    def test_ires_marker_keeps_the_stop_before_the_linker(self):
        got = ids(build_design(Config(gene="TP53", marker="EGFP", link="IRES")))
        self.assertLess(got.index("stop"), got.index("ires"))

    def test_kozak_can_be_switched_off(self):
        self.assertNotIn("kozak", ids(build_design(Config(gene="TP53", kozak=False))))


class Overrides(unittest.TestCase):
    def test_override_replaces_length_and_marks_the_feature_custom(self):
        design = build_design(Config(gene="TP53", overrides={"prom": "acgt acgt 12"}))
        prom = next(f for f in design.features if f.id == "prom")
        self.assertEqual(prom.seq, "ACGTACGT")
        self.assertEqual(prom.length, 8)
        self.assertTrue(prom.custom)

    def test_built_in_element_cannot_be_overridden(self):
        with self.assertRaises(ValueError) as caught:
            build_design(Config(gene="TP53", overrides={"goi": "ACGT"}))
        self.assertIn("goi", str(caught.exception))

    def test_unknown_element_id_is_rejected_and_lists_valid_ids(self):
        with self.assertRaises(ValueError) as caught:
            build_design(Config(gene="TP53", overrides={"nope": "ACGT"}))
        self.assertIn("prom", str(caught.exception))

    def test_override_without_nucleotides_is_rejected(self):
        with self.assertRaises(ValueError):
            build_design(Config(gene="TP53", overrides={"prom": "XYZ"}))


class Capacity(unittest.TestCase):
    def test_a_plasmid_has_no_packaging_limit(self):
        self.assertIsNone(cassette_limit("plasmid"))
        design = build_design(Config(vector="plasmid", strategy="xeno", gene="Human CSPG4"))
        self.assertEqual([t for t in levels(design, "error")], [])

    def test_oversized_aav_cassette_is_an_error(self):
        design = build_design(Config(vector="aav", strategy="xeno", gene="Human CSPG4"))
        self.assertTrue(any("packaging limit" in t for t in levels(design, "error")))

    def test_aav_cassette_near_the_limit_is_a_warning(self):
        design = build_design(Config(vector="aav", gene="RB1"))      # 4,685 of 4,700 bp
        self.assertTrue(any("close to" in t for t in levels(design, "warn")))

    def test_small_aav_cassette_is_only_a_note(self):
        design = build_design(Config(vector="aav", gene="CDKN2A"))
        self.assertFalse([t for t in levels(design, "error") if "limit" in t])
        self.assertTrue(any("about 4.7 kb" in t for t in levels(design, "info")))

    def test_oversized_canine_adenovirus_cassette_is_an_error(self):
        design = build_design(Config(vector="cav2", strategy="xeno", gene="Human CSPG4"))
        self.assertTrue(any("capacity of a CAV2 vector" in t for t in levels(design, "error")))

    def test_canine_adenovirus_takes_more_than_aav(self):
        cfg = dict(strategy="rep", gene="RB1", promoter="CAG")
        aav = build_design(Config(vector="aav", **cfg))
        cav2 = build_design(Config(vector="cav2", **cfg))
        self.assertTrue(any("above" in t for t in levels(aav, "error")))
        self.assertEqual([t for t in levels(cav2, "error") if "capacity" in t], [])

    def test_large_lentiviral_insert_warns_about_titer(self):
        design = build_design(Config(vector="lenti", strategy="xeno", gene="Human CSPG4"))
        self.assertTrue(any("titer" in t for t in levels(design, "warn")))


class Naming(unittest.TestCase):
    def test_generated_name_encodes_vector_species_promoter_gene_tag_and_marker(self):
        design = build_design(Config(gene="TP53", tag="HA", marker="EGFP", link="IRES"))
        self.assertEqual(design.name, "pLV-dog-EF1a>TP53-HA-IRES-EGFP")

    def test_each_vector_has_its_own_prefix(self):
        for vector, prefix in (("lenti", "pLV"), ("aav", "pAAV"), ("cav2", "pCAV2"),
                               ("plasmid", "pEx")):
            self.assertTrue(build_design(Config(vector=vector, gene="TP53")).name
                            .startswith(prefix + "-dog-"), vector)

    def test_guide_names_use_the_u6_promoter_and_a_sh_or_sg_prefix(self):
        name = build_design(Config(strategy="guide", gene="MYC", target=TARGET,
                                   guide_type="sgRNA")).name
        self.assertTrue(name.startswith("pLV-dog-U6>sgMYC"), name)

    def test_variant_label_is_appended_to_the_gene(self):
        self.assertIn("BRAF_V595E", build_design(Config(strategy="model", gene="BRAF",
                                                        variant="V595E")).name)

    def test_explicit_name_wins(self):
        self.assertEqual(build_design(Config(gene="TP53", name="  pMyVector ")).name,
                         "pMyVector")


class Validation(unittest.TestCase):
    def test_unknown_vector_is_rejected(self):
        with self.assertRaises(ValueError):
            build_design(Config(vector="retro", gene="TP53"))

    def test_unknown_strategy_is_rejected(self):
        with self.assertRaises(ValueError):
            build_design(Config(strategy="nope", gene="TP53"))

    def test_messages_are_ordered_error_then_warning_then_note(self):
        design = build_design(Config(vector="aav", strategy="xeno", gene="Human CSPG4",
                                     sequence="ATGTAACGT"))
        rank = [("error", "warn", "info").index(lv) for lv, _ in design.messages]
        self.assertEqual(rank, sorted(rank))


if __name__ == "__main__":
    unittest.main()
