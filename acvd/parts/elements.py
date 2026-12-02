"""Vector element catalogue: promoters, markers, tags, linkers and their lengths.

Lengths are typical values in base pairs.  Elements without a built-in sequence are
written as runs of N until the user supplies a verified sequence, so a length here sets
how much room an element takes in the capacity arithmetic, not its identity.

Two groups of lengths are approximations rather than catalogue values, and are marked in
the notes the designer prints: the canine tumour-upregulated promoters (cTERT, cSurvivin,
cCXCR4 and the adenoviral E2F-enhanced E1a promoter), whose published descriptions give
the promoter region but no single canonical fragment, and the canine adenovirus backbone
elements.  Replace them with the fragment you actually clone before trusting a size.
"""

# Which vectors exist is per species; see parts/species.py.  This is the union.
VECTORS = ["lenti", "aav", "cav2", "plasmid"]

VECTOR_LABELS = {"lenti": "Lentivirus", "aav": "AAV", "cav2": "Canine adenovirus 2",
                 "plasmid": "Plasmid"}

# Capacity of the region that has to fit inside the vector, in bp, with the wording used in
# the messages.  A plasmid has no packaging limit and so is absent.  The CAV2 figure is an
# approximation: published recombinant canine adenovirus vectors are built on an E1 deletion,
# and how much they take depends on the packaging system.
CAPACITY = {
    "aav": (4700, "about 4.7 kb between the ITRs"),
    "lenti": (8000, "about 8 kb between the LTRs; titer falls as inserts grow"),
    "cav2": (7000, "roughly 7 kb once E1 is deleted; this is an approximation, so confirm it "
                   "against your own packaging system"),
}

PROMOTERS = {"CMV": 508, "EF1a": 1178, "EFS": 212, "CAG": 1733, "PGK": 516,
             "UbC": 1220, "SV40": 330, "MND": 255,
             "hTERT": 450, "Survivin": 270,
             "cTERT": 450, "cSurvivin": 270, "cCXCR4": 450, "EEE": 350}

# Promoters whose activity is restricted to, or only characterized in, some species.
PROMOTER_SPECIES = {"cTERT": ("dog",), "cSurvivin": ("dog",), "cCXCR4": ("dog",),
                    "EEE": ("dog",)}

TUMOR_SELECTIVE = {"hTERT", "Survivin", "cTERT", "cSurvivin", "cCXCR4", "EEE"}

# Notes printed when one of these promoters is chosen.
PROMOTER_NOTES = {
    "cTERT": "The canine TERT promoter is GC-rich with no TATA or CAAT box, like its human "
             "counterpart, and drove reporter expression in canine telomerase-positive tumour "
             "lines but not in normal canine cells. Of the canine tumour-upregulated promoters "
             "compared in canine tumours it was the second most active, behind EEE.",
    "cSurvivin": "The canine survivin promoter is tumour-upregulated, but in a comparison across "
                 "canine tumour lines it was less active than cTERT and EEE.",
    "cCXCR4": "The canine CXCR4 promoter is tumour-upregulated; in the same canine comparison it "
              "was the weakest of the three canine promoters tested.",
    "EEE": "The adenoviral E2F-enhanced E1a promoter was the most active of the tumour-upregulated "
           "promoters tested across canine tumour lines. It is a viral promoter, so expect the "
           "selectivity to come from E2F activity in cycling cells rather than from tumour "
           "lineage.",
    "hTERT": "The human and canine TERT promoters were reported to function equivalently in human "
             "and canine cells, so hTERT is a reasonable cross-species choice in the dog. No "
             "equivalent comparison has been published in the cat, so confirm activity in feline "
             "cells before relying on it.",
}

MARKERS = {"none": 0, "EGFP": 720, "mCherry": 711, "Puro": 600, "Neo": 795,
           "Blast": 399, "Hygro": 1026}
POLYA = {"bGH": 225, "SV40": 122, "none": 0}
WPRE_SHORT_LEN = 247          # shortened WPRE ("WPRE3"), Choi et al. 2014, Mol Brain 7:17
RESISTANCE = {"AmpR": 861, "KanR": 816}
TAGS = {"none": "",
        "FLAG3": "GACTACAAAGACCATGACGGTGATTATAAAGATCATGACATCGACTACAAGGATGACGATGACAAG",
        "HA": "TACCCATACGATGTTCCAGATTACGCT",
        "Myc": "GAACAAAAACTCATCTCAGAAGAGGATCTG",
        "His6": "CATCACCATCACCATCAC"}
LINKS = {"P2A": 0, "IRES": 580, "separate PGK promoter": 516}
HINGES = {"CD8a hinge/TM": 204, "CD28 hinge/TM": 201}
COSTIM = {"4-1BB": 126, "CD28": 123, "none": 0}
P2A_SEQ = "GGAAGCGGAGCTACTAACTTCAGCCTGCTGAAGCAGGCTGGAGACGTGGAGGAGAACCCTGGACCT"
SGRNA_SCAFFOLD = ("GTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGC")
SHRNA_LOOP = "TTCAAGAGA"


# element kind -> (SVG color, GenBank feature key)
KINDS = {
    "ltr": ("#6b7f90", "LTR"), "itr": ("#6b7f90", "repeat_region"),
    "pack": ("#9b7bd8", "misc_feature"), "promoter": ("#e8a317", "promoter"),
    "cds": ("#1fa971", "CDS"), "tag": ("#18a5b8", "misc_feature"),
    "marker": ("#e0483f", "CDS"), "reg": ("#7a63d1", "misc_feature"),
    "polya": ("#8497a5", "polyA_signal"), "ori": ("#a7b5c0", "rep_origin"),
    "bact": ("#d6479a", "CDS"), "link": ("#3b82d6", "misc_feature"),
    "stop": ("#c0392b", "misc_feature"), "guide": ("#e56b2f", "misc_feature"),
}
# these elements get their sequence from the insert options or are built in
BUILT_IN_IDS = {"goi", "guide", "kozak", "stop", "tag", "p2a", "term"}
