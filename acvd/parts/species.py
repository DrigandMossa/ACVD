"""The two species the designer covers, and what differs between them.

Everything downstream reads this table: which vectors can be built, which genome build the
aneuploidy analysis uses, how the karyotype is scored, and what has to be said about
pre-existing antibodies.  Adding a third species means adding an entry here, a genome in
genome.py, and species tags on the genes in genes.py.
"""


SPECIES = {
    "dog": dict(
        label="Dog",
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
}


SPECIES_ORDER = ["dog", "cat"]

LABELS = {k: v["label"] for k, v in SPECIES.items()}


def species_label(species: str) -> str:
    return SPECIES[species]["label"]


def default_build(species: str) -> str:
    return SPECIES[species]["build"]


def vectors_for(species: str):
    return list(SPECIES[species]["vectors"])


# Shown once in the window and at the top of every report.
BIOSAFETY = ("Research design tool. Producing virus requires institutional biosafety approval. "
             "Treating a patient also requires animal-care committee approval and informed owner "
             "consent, and a marketed product requires GMP manufacturing, preclinical safety data "
             "and regulatory authorization.")

REGULATORY = ("In the United States a gene-therapy product for dogs or cats falls to the FDA "
              "Center for Veterinary Medicine as a new animal drug or to the USDA APHIS Center "
              "for Veterinary Biologics as a veterinary biologic, depending on the product. The "
              "two agencies run a joint jurisdiction-determination process, so establish which "
              "one applies before any clinical work; outside the United States, ask your national "
              "veterinary medicines authority.")
