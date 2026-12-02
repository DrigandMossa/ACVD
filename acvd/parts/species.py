"""The species the designer covers, and what differs between them.

Everything downstream reads this table: which vectors can be built, which genome build the
aneuploidy analysis uses, how the karyotype is scored, and what has to be said about
pre-existing antibodies.  Adding a species means adding an entry here, a genome in genome.py,
and species tags on the genes in genes.py.

The three entries are deliberately different from one another rather than three copies of the
same shape.  The dog has a virus of its own (canine adenovirus 2) and an all-acrocentric
karyotype; the cat is bi-armed and scored per arm; the horse is the mixed karyotype, and its
clinical experience is a plasmid rather than a virus.
"""


SPECIES = {
    "dog": dict(
        label="Dog",
        adj="canine",
        latin="Canis lupus familiaris",
        build="canFam3",
        vectors=["lenti", "aav", "cav2", "plasmid"],
        karyotype="2n=78: 38 pairs of autosomes, all acrocentric, plus a submetacentric X "
                  "and a small metacentric Y.",
        karyotype_note="Every canine autosome is acrocentric, so there is no assembled short "
                       "arm to score. Copy number is therefore called per whole chromosome "
                       "rather than per arm, which is also how the canine literature reports it "
                       "(\"gain of CFA13\", \"loss of CFA19\").",
        aav_note="Dogs are naturally exposed to AAV and carry pre-existing neutralizing "
                 "antibodies; in pooled dog serum AAV6 was neutralized at a far higher titer "
                 "than AAV1 or AAV2. Screen the patient's serum against the capsid you plan "
                 "to use.",
        clinical_note="The clinically travelled route in dogs is plasmid DNA delivered by "
                      "electroporation: the licensed canine melanoma vaccine and the "
                      "human/dog chimeric CSPG4 vaccine are both DNA plasmids.",
    ),
    "cat": dict(
        label="Cat",
        adj="feline",
        latin="Felis catus",
        build="felCat9",
        vectors=["lenti", "aav", "plasmid"],
        karyotype="2n=38: 18 pairs of autosomes named A1 to F2, most of them bi-armed, plus X "
                  "and Y.",
        karyotype_note="Most feline autosomes are bi-armed, so copy number is called per arm "
                       "(A1p, A1q, ...). F1 and F2 carry their centromere at the very start of "
                       "the assembly and have no scorable short arm, so only their q arms are "
                       "counted.",
        aav_note="Pre-existing anti-AAV antibodies in cats vary by region: neutralizing "
                 "antibodies against AAV2, AAV7 and AAV9 differed significantly between "
                 "Swiss cantons, while cats sampled in the northeastern United States had "
                 "AAV-binding antibodies with no measurable neutralizing activity. Screen "
                 "locally rather than assuming either result.",
        clinical_note="Feline injection-site sarcoma is the tumour with the most veterinary "
                      "gene-immunotherapy experience, using feline cytokine genes (GM-CSF, "
                      "IL-2, interferon gamma) delivered around the tumour bed.",
    ),
    "horse": dict(
        label="Horse",
        adj="equine",
        latin="Equus caballus",
        build="equCab3",
        vectors=["lenti", "aav", "plasmid"],
        karyotype="2n=64: 31 pairs of autosomes, of which ECA1 to ECA13 are bi-armed (meta- or "
                  "submetacentric) and ECA14 to ECA31 are acrocentric, plus a submetacentric X "
                  "and a small acrocentric Y.",
        karyotype_note="The horse is the mixed case: ECA1 to ECA13 carry two arms and ECA14 to "
                       "ECA31 are acrocentric. EquCab3.0 annotates no centromere positions, "
                       "however, so there are no coordinates to split the bi-armed chromosomes "
                       "on and all 31 are scored whole. The report says which chromosomes have "
                       "two arms, so a focal change on one arm of ECA1 can be read for what it "
                       "is rather than mistaken for a whole-chromosome event.",
        aav_note="AAV5 is the one capsid to avoid in a horse: every horse serum sample tested in "
                 "a survey of large preclinical species carried neutralizing antibodies to AAV5, "
                 "with low or no neutralizing antibody to the other serotypes tested. A separate "
                 "study of equine joint tissue found neutralizing antibodies only to AAV5 as "
                 "well. Still titer the individual patient.",
        clinical_note="The equine route with real clinical results is intratumoral plasmid DNA "
                      "encoding IL-12, given by needle or needle-free injector into melanoma "
                      "metastases in grey horses: human IL-12 in the first study, equine IL-12 "
                      "and IL-18 in the later ones. No virus is involved.",
    ),
}


SPECIES_ORDER = ["dog", "cat", "horse"]

LABELS = {k: v["label"] for k, v in SPECIES.items()}


def species_label(species: str) -> str:
    return SPECIES[species]["label"]


def species_adj(species: str) -> str:
    """The adjective form: canine, feline, equine. Used in the design warnings."""
    return SPECIES[species]["adj"]


def default_build(species: str) -> str:
    return SPECIES[species]["build"]


def vectors_for(species: str):
    return list(SPECIES[species]["vectors"])


# Shown once in the window and at the top of every report.
BIOSAFETY = ("Research design tool. Producing virus requires institutional biosafety approval. "
             "Treating a patient also requires animal-care committee approval and informed owner "
             "consent, and a marketed product requires GMP manufacturing, preclinical safety data "
             "and regulatory authorization.")

REGULATORY = ("In the United States a gene-therapy product for dogs, cats or horses falls to the FDA "
              "Center for Veterinary Medicine as a new animal drug or to the USDA APHIS Center "
              "for Veterinary Biologics as a veterinary biologic, depending on the product. The "
              "two agencies run a joint jurisdiction-determination process, so establish which "
              "one applies before any clinical work; outside the United States, ask your national "
              "veterinary medicines authority. One extra step applies to horses: in the European Union "
              "a horse is a food-producing animal unless it has been signed out of the food chain "
              "in its passport, which changes which substances may be given to it at all. Check "
              "the passport before treating a horse.")
