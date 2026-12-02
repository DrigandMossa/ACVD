"""Gene library: typical ORF length (bp, without the stop codon), a note, and the species.

The length is a placeholder so that the capacity arithmetic has something to work with.
Where a verified dog or cat coding sequence was not to hand, the length is the orthologue's
ORF length; the element is written as N either way, and the designer says so.  Paste the
sequence you will actually clone, from your own species, before trusting a size.

Every note states what is actually reported in dogs or cats.  A gene is listed for a species
only when there is veterinary work behind it, which is why the two lists differ in length:
far more has been published in the dog.

The third field is the species the entry is offered for.  CAR antigens carry a 750 bp
placeholder because what goes into the vector is an scFv, not the antigen's own ORF.
"""

from typing import Dict, Tuple


GENES: Dict[str, Tuple[int, str, Tuple[str, ...]]] = {
    "Custom": (1000, "", ("dog", "cat")),

    # ---- tumour suppressors, for replacement -------------------------------
    "TP53": (1182, "TP53 is altered in roughly half of canine cancers, including osteosarcoma, "
                   "where missense TP53 mutations were associated with a longer disease-free "
                   "interval. In cats, p53 mutations are reported in injection-site sarcoma and "
                   "in lymphoma. It sits on CFA5 in the dog. Use your species' wild-type ORF.",
             ("dog", "cat")),
    "PTEN": (1212, "PTEN sits near the telomeric end of CFA26 and that region is deleted in "
                   "canine histiocytic sarcoma, mammary carcinoma, melanoma and glioma.",
             ("dog",)),
    "CDKN2A": (471, "Encodes p16INK4a. The CDKN2A/CDKN2B cluster on CFA11 is recurrently "
                    "deleted in canine histiocytic sarcoma and has been reported deleted in "
                    "canine mammary carcinoma.", ("dog",)),
    "RB1": (2787, "RB1 is among the recurrently altered tumour suppressors in canine "
                  "osteosarcoma.", ("dog",)),

    # ---- suicide genes and prodrugs ---------------------------------------
    "HSV-TK": (1131, "Pair with ganciclovir to kill transduced cells.", ("dog", "cat")),
    "iCasp9": (1170, "The dimerizer rimiducid triggers apoptosis, which gives you a switch to "
                     "stop the therapy.", ("dog", "cat")),
    "CD::UPRT": (1100, "Converts 5-fluorocytosine into toxic 5-fluorouracil.", ("dog", "cat")),
    "NTR (nfsB)": (654, "Bacterial nitroreductase, activated by the prodrug CB1954. It was "
                        "explored with a p53-responsive promoter for canine osteosarcoma, the "
                        "idea being to fire only in cells that have accumulated mutant p53.",
                   ("dog", "cat")),

    # ---- cytokines ---------------------------------------------------------
    "IL-12 (single chain)": (1600, "p40-linker-p35 fusion. Adenoviral feline IL-12 has been "
                                   "given intratumorally with hyperthermia in feline "
                                   "fibrosarcoma. Watch for systemic toxicity.", ("dog", "cat")),
    "IL-2": (462, "Recombinant poxviruses carrying feline or human IL-2 have been studied in "
                  "spontaneous feline fibrosarcoma.", ("dog", "cat")),
    "GM-CSF": (435, "A non-viral vector expressing feline GM-CSF, alone or combined with IL-2 "
                    "and interferon gamma, was well tolerated by cats with injection-site "
                    "sarcoma.", ("dog", "cat")),
    "IFN-gamma": (498, "Used as part of the feline GM-CSF, IL-2 and interferon gamma "
                       "combination given around the injection-site sarcoma bed.",
                  ("dog", "cat")),
    "IL-15": (486, "", ("dog", "cat")),

    # ---- CAR antigens (the insert is an scFv, so 750 bp is a placeholder) ---
    "CD20": (750, "The target of the canine CAR-T work to date: dogs with relapsed B-cell "
                  "lymphoma have been treated with autologous T cells carrying a "
                  "canine-CD20-specific CAR, first by mRNA electroporation and then by stable "
                  "lentiviral transduction. Rituximab does not bind canine CD20, so you need a "
                  "canine-specific scFv. Antigen down-regulation has been documented at relapse.",
             ("dog",)),
    "CD19": (750, "Canine B-cell lymphoma co-expresses CD19 and CD20 with heterogeneous "
                  "patterns much like the human disease, and tandem CD19/CD20 CARs have been "
                  "built so that loss of one antigen does not cost you the target. A "
                  "human-CD19 scFv does not cross-react with canine CD19.", ("dog",)),
    "CSPG4": (750, "Expressed in canine oral malignant melanoma and osteosarcoma and poorly "
                   "expressed in healthy adult tissue, which is what makes it attractive. It is "
                   "the antigen behind the human and the human/dog chimeric DNA vaccines tested "
                   "in dogs with oral melanoma.", ("dog",)),
    "HER2": (750, "ERBB2 has been pursued as a target in canine osteosarcoma, and a feline HER2 "
                  "homologue is expressed in feline mammary carcinoma, where it is part of the "
                  "routine subtyping panel.", ("dog", "cat")),
    "KIT": (750, "KIT is expressed by most canine mast cell tumours, and 13 to 50% of them carry "
                 "an activating internal tandem duplication in the juxtamembrane domain (exon "
                 "11) that is associated with higher grade and more aggressive behaviour.",
            ("dog",)),
    "EGFR": (750, "EGFR is strongly expressed in feline oral squamous cell carcinoma and not in "
                  "the surrounding stroma. Cetuximab reduced proliferation in feline cell lines, "
                  "and the feline and human EGFR sequences are closely homologous.",
             ("dog", "cat")),

    # ---- xenogeneic antigens, for vaccination ------------------------------
    "Human tyrosinase": (1587, "Xenogeneic human tyrosinase delivered as plasmid DNA is the basis "
                               "of the licensed canine melanoma vaccine: the foreign protein is "
                               "close enough to the dog's own tyrosinase to break tolerance to it, "
                               "and different enough to be seen. This is the best-travelled "
                               "clinical route in veterinary cancer gene therapy.", ("dog",)),
    "Human CSPG4": (6966, "A xenogeneic human CSPG4 DNA vaccine prolonged survival in dogs with "
                          "oral malignant melanoma. The ORF is far too large for AAV and awkward "
                          "for lentivirus, which is part of why this antigen is given as "
                          "plasmid DNA.", ("dog",)),
    "HuDo-CSPG4 chimera": (6966, "A chimeric DNA molecule combining human and dog portions of "
                                 "CSPG4, built to overcome tolerance to the self antigen. It was "
                                 "safe and immunogenic in dogs with oral melanoma in a veterinary "
                                 "trial. Same size problem as the human ORF.", ("dog",)),

    # ---- immune flags ------------------------------------------------------
    "CALR": (1251, "Calreticulin. Surface calreticulin is an 'eat me' signal for macrophages and "
                   "the pathway is conserved, which is why it is offered for both species even "
                   "though the veterinary data are thin.", ("dog", "cat")),
    "tEGFR (surface tag)": (1071, "Truncated EGFR with no signalling domain, as an inert surface "
                                  "epitope that an anti-EGFR antibody can engage. Length is "
                                  "approximate; paste your sequence.", ("dog", "cat")),
    "Bispecific T-cell engager (secreted)": (1600, "Secreted anti-CD3 by tumour-antigen engager. "
                                                   "Paste your scFv sequences; length is "
                                                   "approximate. The CD3 arm has to recognize "
                                                   "your species' CD3.", ("dog", "cat")),

    # ---- knockdown and editing targets ------------------------------------
    "MYC": (1311, "MYC sits on CFA13, the most frequently gained chromosome across canine "
                  "cancers, and was the most frequently amplified gene in a canine pan-cancer "
                  "copy-number survey.", ("dog",)),
    "BRAF": (2301, "Canine BRAF carries an activating V595E mutation, orthologous to human V600E, "
                   "in roughly 80 to 85% of canine urothelial carcinomas. It sits on CFA16. Use "
                   "the variant label V595E, and design the guide against the mutant allele if "
                   "you want to spare normal cells.", ("dog",)),
    "CD274": (870, "PD-L1. Knock it down to release T cells.", ("dog", "cat")),
    "CD47": (969, "Don't-eat-me signal for macrophages. Pair a knockdown with an eat-me flag.",
             ("dog", "cat")),
    "CSNK2A1": (1173, "Protein kinase CK2 alpha. Knockdown by RNA interference lowered viability "
                      "and triggered apoptosis in a feline oral squamous cell carcinoma line.",
                ("cat",)),
    "BSG (CD147)": (807, "CD147, also called EMMPRIN or basigin, is consistently expressed in "
                         "feline oral squamous cell carcinoma lines and has been proposed as a "
                         "target there.", ("cat",)),
}


def genes_for(species: str):
    """Gene names offered for a species, in library order."""
    return [name for name, entry in GENES.items() if species in entry[2]]


def gene_entry(name: str) -> Tuple[int, str, Tuple[str, ...]]:
    return GENES[name]
