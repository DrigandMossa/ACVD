"""Therapeutic strategies: the genes they offer, their defaults and their guidance.

A strategy's gene list is the union across species; genes_for() filters it by the species
tag in the gene library.  A strategy can itself be species-restricted: xenogeneic antigen
vaccination is offered only for the dog, because that is the only species where it has been
taken into the clinic.
"""

from .genes import GENES


STRATEGIES = {
    "rep": dict(name="Tumour suppressor replacement",
                genes=["TP53", "PTEN", "CDKN2A", "RB1", "Custom"],
                promoter={"dog": "EF1a", "cat": "EF1a", "horse": "EF1a"}, marker="none",
                species=("dog", "cat", "horse"),
                tip="Restores a lost tumour suppressor. Use the wild-type ORF from your own "
                    "species. AAV suits delivery into the patient; lentivirus suits work on "
                    "cells outside the body."),
    "sui": dict(name="Suicide gene and prodrug",
                genes=["HSV-TK", "iCasp9", "CD::UPRT", "NTR (nfsB)", "Custom"],
                promoter={"dog": "cTERT", "cat": "hTERT", "horse": "hTERT"}, marker="none",
                species=("dog", "cat", "horse"),
                tip="A tumour-upregulated promoter limits expression to cancer cells and a "
                    "prodrug or dimerizer then kills the cells that made the gene. In the dog "
                    "the canine TERT promoter is the best characterized of these; in the cat "
                    "none has been characterized, so hTERT stands in and has to be checked."),
    "cyt": dict(name="Immunostimulatory cytokine",
                genes=["IL-12 (single chain)", "IL-18", "IL-2", "GM-CSF", "IFN-gamma", "IL-15",
                       "Custom"],
                promoter={"dog": "EF1a", "cat": "EF1a", "horse": "EF1a"}, marker="none",
                species=("dog", "cat", "horse"),
                tip="Local cytokine expression recruits and activates immune cells. Use your "
                    "species' own cytokine: this is the approach with the most veterinary "
                    "experience, around the injection-site sarcoma bed in cats and as "
                    "intratumoral IL-12 plasmid in grey horses with melanoma."),
    "xeno": dict(name="Xenogeneic tumour-antigen vaccination",
                 genes=["Human tyrosinase", "Human CSPG4", "HuDo-CSPG4 chimera", "Human gp100",
                        "emm55 (S. pyogenes)", "Custom"],
                 promoter={"dog": "CMV", "horse": "CMV"}, marker="none",
                 species=("dog", "horse"),
                 tip="Delivers a foreign version of a self antigen so that the immune system "
                     "breaks tolerance to the patient's own. This is the route that reached the "
                     "veterinary clinic: plasmid DNA, given by electroporation, not a virus. "
                     "Pick the plasmid vector unless you have a reason not to. It worked in dogs "
                     "and did not in horses, where the xenogeneic antigens raised no detectable "
                     "response and the cytokines did the work, so in a horse treat this as the "
                     "second choice behind an IL-12 construct."),
    "flag": dict(name="Immune flagging of tumour cells",
                 genes=["CALR", "tEGFR (surface tag)",
                        "Bispecific T-cell engager (secreted)", "Custom"],
                 promoter={"dog": "cTERT", "cat": "hTERT", "horse": "hTERT"}, marker="none",
                 species=("dog", "cat", "horse"),
                 tip="Expresses a protein that marks tumour cells for immune attack: surface "
                     "calreticulin as a macrophage 'eat me' signal, an inert surface epitope for "
                     "an antibody, or a secreted T-cell engager. The vector cannot sense which "
                     "cells are malignant; selectivity comes from delivery and from the "
                     "promoter."),
    "car": dict(name="CAR T-cell therapy",
                genes=["CD20", "CD19", "CSPG4", "HER2", "KIT", "EGFR", "Custom"],
                promoter={"dog": "MND", "cat": "MND"}, marker="none",
                species=("dog", "cat"),
                tip="Lentivirus is the usual choice for engineering T cells outside the body. "
                    "Canine CD20 is the only antigen taken into dogs so far. Supply your scFv "
                    "and remember that the hinge, costimulatory and signalling domains should be "
                    "your species' orthologues: the first canine CAR used a murine anti-canine "
                    "CD20 scFv joined to a human CD3zeta domain, which works but is not ideal."),
    "guide": dict(name="Oncogene knockdown or editing",
                  genes=["MYC", "BRAF", "KIT", "CD274", "CD47", "EGFR", "CSNK2A1",
                         "BSG (CD147)", "BPV-1 E5", "BPV-1 E6", "BPV-1 E7",
                         "EcPV2 E6/E7", "STX17", "NR4A3", "VIM", "Custom"],
                  promoter={"dog": None, "cat": None, "horse": None}, marker="Puro",
                  species=("dog", "cat", "horse"),
                  tip="A U6-driven cassette to knock down (shRNA) or edit (sgRNA) an oncogene, a "
                      "mutant allele or an immune checkpoint. Design the guide against your own "
                      "species' sequence: a human or mouse guide will usually not match. For "
                      "canine BRAF V595E or a KIT exon 11 duplication, target the mutant allele "
                      "so that normal cells are spared. In the horse this strategy can also "
                      "target a papillomavirus episome rather than a host gene, which is the "
                      "cleanest selectivity available anywhere in this tool: the virus is in the "
                      "tumour and not in the patient's chromosomes."),
    "model": dict(name="Cancer modelling (research use)",
                  genes=["MYC", "BRAF", "KIT", "TP53", "STX17", "Custom"],
                  promoter={"dog": "EF1a", "cat": "EF1a", "horse": "EF1a"}, marker="Puro",
                  species=("dog", "cat", "horse"),
                  tip="Oncogene expression for transformation assays and cell-line work. Use the "
                      "variant label for hotspot mutations, for example V595E for canine BRAF."),
}


def strategies_for(species: str):
    """Strategy keys offered for a species, in catalogue order."""
    return [k for k, s in STRATEGIES.items() if species in s["species"]]


def genes_for(strategy: str, species: str):
    """The genes of a strategy that are offered for a species."""
    return [g for g in STRATEGIES[strategy]["genes"] if species in GENES[g][2]]


def default_promoter(strategy: str, species: str):
    return STRATEGIES[strategy]["promoter"].get(species)


def default_gene(strategy: str, species: str) -> str:
    offered = genes_for(strategy, species)
    return offered[0] if offered else "Custom"
