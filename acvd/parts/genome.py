"""Dog and cat genome coordinates, and the cancer-gene annotations used by the analysis.

Chromosome lengths are the assembly values: CanFam3.1 (canFam3) for the dog and
Felis_catus_9.0 (felCat9) for the cat.

Karyotypes differ, so the unit that gets scored differs:

  dog   every autosome is acrocentric, so there is no short arm to score and the unit is the
        whole chromosome: 1 to 38, 38 units.
  cat   most autosomes are bi-armed, so the unit is the arm: A1p, A1q and so on.  The feline
        centromere positions here are the centromere gaps annotated in felCat9 itself.  F1
        and F2 carry their centromere at the start of the assembly, so they have no scorable
        p arm and only their q arms are counted: 34 units.
"""

from typing import Dict, List, Tuple


# ---------------------------------------------------------------------------
# Dog: CanFam3.1.  Centromere is None because every autosome is acrocentric.
# ---------------------------------------------------------------------------
_CANFAM3 = {
    "1": 122678785, "2": 85426708, "3": 91889043, "4": 88276631, "5": 88915250,
    "6": 77573801, "7": 80974532, "8": 74330416, "9": 61074082, "10": 69331447,
    "11": 74389097, "12": 72498081, "13": 63241923, "14": 60966679, "15": 64190966,
    "16": 59632846, "17": 64289059, "18": 55844845, "19": 53741614, "20": 58134056,
    "21": 50858623, "22": 61439934, "23": 52294480, "24": 47698779, "25": 51628933,
    "26": 38964690, "27": 45876710, "28": 41182112, "29": 41845238, "30": 40214260,
    "31": 39895921, "32": 38810281, "33": 31377067, "34": 42124431, "35": 26524999,
    "36": 30810995, "37": 30902991, "38": 23914537,
}

# ---------------------------------------------------------------------------
# Cat: Felis_catus_9.0.  (length, centromere midpoint) in bp.  The centromere values are
# the midpoints of the centromere gaps annotated in the assembly.
# ---------------------------------------------------------------------------
_FELCAT9 = {
    "A1": (242100913, 89880063), "A2": (171471747, 61080733), "A3": (143202405, 51856976),
    "B1": (208212889, 39294479), "B2": (155302638, 30165855), "B3": (149751809, 29663498),
    "B4": (144528695, 44808484), "C1": (222790142, 108907036), "C2": (161193150, 76225443),
    "D1": (117648028, 33184683), "D2": (90186660, 20812854), "D3": (96884206, 31780723),
    "D4": (96521652, 32525997), "E1": (63494689, 25862965), "E2": (64340295, 24929417),
    "E3": (44648284, 18233304), "F1": (71664243, 2000000), "F2": (85752456, 2000000),
}

# F1 and F2 place the centromere at the start of the assembly, so there is no p arm to score.
_CAT_NO_P_ARM = {"F1", "F2"}


BUILDS: Dict[str, Dict[str, dict]] = {
    "dog": {
        "canFam3": dict(
            label="CanFam3.1 (canFam3)",
            mode="chromosome",
            chroms={c: (n, None) for c, n in _CANFAM3.items()},
            no_p=set(),
        ),
    },
    "cat": {
        "felCat9": dict(
            label="Felis_catus_9.0 (felCat9)",
            mode="arm",
            chroms=dict(_FELCAT9),
            no_p=set(_CAT_NO_P_ARM),
        ),
    },
}


def builds_for(species: str) -> List[str]:
    return list(BUILDS[species])


def chrom_order(species: str, build: str) -> List[str]:
    return list(BUILDS[species][build]["chroms"])


def units(species: str, build: str) -> List[str]:
    """The scorable units of the karyotype, in chromosome order."""
    spec = BUILDS[species][build]
    out: List[str] = []
    for chrom in spec["chroms"]:
        if spec["mode"] == "chromosome":
            out.append(chrom)
        else:
            if chrom not in spec["no_p"]:
                out.append(chrom + "p")
            out.append(chrom + "q")
    return out


def n_units(species: str, build: str) -> int:
    return len(units(species, build))


def unit_span(species: str, build: str, unit: str) -> Tuple[str, int, int]:
    """(chromosome, start, end) of a unit in bp."""
    spec = BUILDS[species][build]
    if spec["mode"] == "chromosome":
        return unit, 0, spec["chroms"][unit][0]
    chrom, side = unit[:-1], unit[-1]
    length, cen = spec["chroms"][chrom]
    return (chrom, 0, cen) if side == "p" else (chrom, cen, length)


def units_of(species: str, build: str, chrom: str) -> List[str]:
    """The units that make up one chromosome."""
    return [u for u in units(species, build) if unit_span(species, build, u)[0] == chrom]


# ---------------------------------------------------------------------------
# Cancer genes whose species chromosome is documented, as unit -> role.
# Dog positions are CanFam3.1.  Only entries that are reported in the veterinary
# literature are listed; this is deliberately shorter than the human equivalent.
# ---------------------------------------------------------------------------
UNIT_GENES: Dict[str, Dict[str, Tuple[str, str]]] = {
    "dog": {
        "TP53": ("5", "tsg"),        # CFA5, around 35.5 Mb
        "PTEN": ("26", "tsg"),       # CFA26, around 40.9 Mb, near the telomere
        "CDKN2A": ("11", "tsg"),     # CFA11, the CDKN2A/B cluster around 44.3 Mb
        "MYC": ("13", "onc"),        # CFA13, around 28.2 Mb
        "KIT": ("13", "onc"),        # CFA13, the same chromosome as MYC
        "BRAF": ("16", "onc"),       # CFA16, the V595E site is around 8.3 Mb
        "MDM4": ("38", "onc"),       # CFA38
        "MCL1": ("17", "onc"),       # CFA17
    },
    # Feline copy-number work reports regions rather than single driver genes, so the gene
    # table is empty for the cat and the guidance comes from UNIT_NOTES below.
    "cat": {},
}


# unit, direction of change, what lives there, why it matters for the design
UNIT_NOTES: Dict[str, List[Tuple[str, str, str, str]]] = {
    "dog": [
        ("13", "gain", "MYC and KIT (CFA13)",
         "Gain of CFA13 is the most common recurrent chromosomal change across canine cancers, "
         "reported in lymphoma, mast cell tumour, urothelial carcinoma, mammary carcinoma and "
         "others. It carries both MYC and KIT, so a knockdown has two candidate targets on the "
         "same chromosome."),
        ("12", "loss", "DLA class I region (CFA12)",
         "The classical dog leukocyte antigen class I genes sit on CFA12. Loss here can lower "
         "MHC-I and weaken CD8 T-cell recognition, which favours an approach that does not "
         "depend on MHC-I presentation."),
        ("11", "loss", "CDKN2A/CDKN2B cluster (CFA11)",
         "Deletion of the CDKN2A/B cluster on CFA11 is recurrent in canine histiocytic sarcoma "
         "and has been seen in mammary carcinoma."),
        ("26", "loss", "PTEN (CFA26)",
         "PTEN sits near the telomeric end of CFA26, which is deleted in canine histiocytic "
         "sarcoma, mammary carcinoma, melanoma and glioma."),
        ("5", "loss", "TP53 (CFA5)",
         "TP53 sits on CFA5. Loss of CFA5 was reported in more than half of canine mast cell "
         "tumours carrying a KIT mutation, and is uncommon in other canine cancers."),
        ("19", "loss", "urothelial carcinoma signature (CFA19)",
         "Loss of CFA19 together with gain of CFA13 and CFA36 is the reported copy-number "
         "signature of canine urothelial carcinoma."),
        ("36", "gain", "urothelial carcinoma signature (CFA36)",
         "Gain of CFA36 accompanies gain of CFA13 and loss of CFA19 in canine urothelial "
         "carcinoma."),
        ("20", "gain", "distal CFA20",
         "Gain of the distal part of CFA20 has been reported in canine osteosarcoma, "
         "haemangiosarcoma, melanocytoma and acute leukaemias."),
        ("31", "gain", "CFA31",
         "Gain of CFA31 is the second most frequent change in canine non-Hodgkin lymphoma "
         "after gain of CFA13."),
        ("14", "loss", "CFA14",
         "Loss of CFA14 is a recurrent change in canine multicentric lymphoma."),
        ("38", "gain", "MDM4 (CFA38)",
         "A gain peak on CFA38 covering MDM4 was reported alongside TP53 loss in canine mast "
         "cell tumours with a KIT mutation. MDM4 restrains p53, so this points the same way as "
         "losing TP53 itself."),
    ],
    "cat": [
        ("B1p", "loss", "tumour suppressors on B1 (CSMD1, MTUS1, MSR1, DBC2, TUSC3)",
         "Copy-number loss over the first 23 Mb of B1 was associated with shorter disease-free "
         "survival in feline mammary carcinoma."),
        ("B4p", "gain", "epithelial-to-mesenchymal transition genes on B4",
         "Gain over the first 29 Mb of B4 was associated with poor outcome in feline mammary "
         "carcinoma."),
        ("F2q", "gain", "metastasis-promoting transcription factors on F2",
         "Gain between roughly 64 and 82 Mb of F2 was associated with poor outcome in feline "
         "mammary carcinoma."),
        ("B2p", "loss", "chromosome B2 material",
         "Loss of B2 material has been reported in feline mammary tumours."),
        ("B2q", "loss", "chromosome B2 material",
         "Loss of B2 material has been reported in feline mammary tumours."),
    ],
}


# ---------------------------------------------------------------------------
# Synthetic examples.  Each encodes a published species signature so that the shipped
# example file has a known, recognizable answer.  Neither is patient data.
# ---------------------------------------------------------------------------
# Dog: the canine urothelial-carcinoma signature (gain of 13 and 36 with loss of 19), plus
# loss of 5, which carries TP53, and loss of 12, which carries the DLA class I region.  That
# combination makes the example match one tumour signature well, two others only partly, and
# the rest not at all, which is the honest picture of how much a signature is worth.
EXAMPLE_UNIT_VALUES: Dict[str, Dict[str, float]] = {
    "dog": {"13": 0.60, "36": 0.45, "19": -0.55, "5": -0.50, "12": -0.45},
    # Cat: the feline mammary-carcinoma prognostic signature.
    "cat": {"B1p": -0.55, "B4p": 0.50, "F2q": 0.45, "B2p": -0.45, "A1q": 0.40},
}

# One unit per species is only partly altered, so it stays uncalled and exercises the rule.
EXAMPLE_PARTIAL: Dict[str, str] = {"dog": "7", "cat": "C1q"}
