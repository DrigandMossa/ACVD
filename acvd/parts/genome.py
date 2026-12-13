"""Genome coordinates per species, and the cancer-gene annotations used by the analysis.

Chromosome lengths are the assembly values: CanFam3.1 (canFam3) for the dog,
Felis_catus_9.0 (felCat9) for the cat and EquCab3.0 (equCab3) for the horse.

What gets scored is decided per chromosome, not per species, because the three karyotypes
are three different cases:

  dog     every autosome is acrocentric, so there is no short arm to score and the unit is
          the whole chromosome: 1 to 38, 38 units.
  cat     most autosomes are bi-armed, so the unit is the arm: A1p, A1q and so on.  The
          feline centromere positions here are the centromere gaps annotated in felCat9
          itself.  F1 and F2 carry their centromere at the start of the assembly, so they
          have no scorable p arm and only their q arms are counted: 34 units.
  horse   a mixed karyotype: ECA1 to ECA13 are bi-armed and ECA14 to ECA31 are acrocentric.
          EquCab3.0 annotates no centromere positions at all, so there are no coordinates
          to split the bi-armed chromosomes on and all 31 are scored whole.  Which ones are
          bi-armed is recorded in BI_ARMED so the report can say that plainly instead of
          leaving the reader to assume the horse is like the dog.

A chromosome whose centromere is None is scored as one whole-chromosome unit; a chromosome
with a centromere is split into a p and a q arm.  Supplying a centromere for a horse
chromosome would move it to arm scoring with no code change, which is the point of keeping
the decision per chromosome.

On the missing equine centromere positions, read CENTROMERE_STATUS below before filling any
in.  No EquCab3.0 coordinate for the centromere of ECA1 to ECA13 has been traced for this
library, so none is written here: an invented position would split a chromosome at the wrong
place and the arm calls would look authoritative while being wrong.  ECA11 is a separate
case again, and CENTROMERE_EXEMPT records why a coordinate for it would be wrong in
principle rather than merely untraced.
"""

from typing import Dict, List, Optional, Tuple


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

# ---------------------------------------------------------------------------
# Horse: EquCab3.0.  Centromere is None for every autosome, which is a property of the
# assembly rather than of the karyotype: EquCab3.0 annotates no centromere positions, so
# there is nothing to split the bi-armed chromosomes on.  ECA1 to ECA13 are nonetheless
# bi-armed, and BI_ARMED below records that.
# ---------------------------------------------------------------------------
_EQUCAB3 = {
    "1": 188260577, "2": 121350024, "3": 121351753, "4": 109462549, "5": 96759418,
    "6": 87230776, "7": 100787686, "8": 97563019, "9": 85793548, "10": 85155674,
    "11": 61676917, "12": 36992759, "13": 43784481, "14": 94600235, "15": 92851403,
    "16": 88962352, "17": 80722430, "18": 82641348, "19": 62681739, "20": 65343332,
    "21": 58984458, "22": 50928189, "23": 55556184, "24": 48288683, "25": 40282968,
    "26": 43147642, "27": 40254690, "28": 47348498, "29": 34776120, "30": 31395959,
    "31": 26001039,
}


BUILDS: Dict[str, Dict[str, dict]] = {
    "dog": {
        "canFam3": dict(
            label="CanFam3.1 (canFam3)",
            chroms={c: (n, None) for c, n in _CANFAM3.items()},
            no_p=set(),
        ),
    },
    "cat": {
        "felCat9": dict(
            label="Felis_catus_9.0 (felCat9)",
            chroms=dict(_FELCAT9),
            no_p=set(_CAT_NO_P_ARM),
        ),
    },
    "horse": {
        "equCab3": dict(
            label="EquCab3.0 (equCab3)",
            chroms={c: (n, None) for c, n in _EQUCAB3.items()},
            no_p=set(),
        ),
    },
}


# Chromosomes that carry two arms in the karyotype, whether or not the assembly gives a
# centromere position to split them on.  Used only to explain the limits of a call.
BI_ARMED: Dict[str, set] = {
    "dog": set(),                                     # every canine autosome is acrocentric
    "cat": set(_FELCAT9) - _CAT_NO_P_ARM,             # every feline autosome but F1 and F2
    "horse": {str(i) for i in range(1, 14)},          # ECA1 to ECA13
}


# ---------------------------------------------------------------------------
# Sources for the claims this module makes, as key -> (short label, full citation, PMID).
# A PMID of None means this library has not traced one, and the label says so rather than
# leaving the claim looking sourced.
# ---------------------------------------------------------------------------
REFERENCES: Dict[str, Tuple[str, str, Optional[str]]] = {
    "centromere_sliding": (
        "Purgato et al. 2015",
        "Purgato S, Belloni E, Piras FM, et al. Centromere sliding on a mammalian chromosome. "
        "Chromosoma 2015;124(2):277-287.",
        "25413176"),
    "eca11_locus": (
        "Communications Biology 2023, PMC10514049 (author list not traced here)",
        "The EquCab3.0 survey of the ECA11 evolutionary new centromere. Communications Biology "
        "2023; read here as PMC10514049. This library has not traced the author list or the PMID, "
        "so the citation is given by its PMC identifier only.",
        None),
}


def citation(key: str) -> str:
    """'Label, PMID nnnn' where a PMID was traced, and the bare label where none was."""
    label, _full, pmid = REFERENCES[key]
    return "%s, PMID %s" % (label, pmid) if pmid else label


# Chromosomes whose centromere position is deliberately left out because a single coordinate
# would misrepresent the biology, not merely because this library has not looked it up.
# unit -> (what is there, why no coordinate is given).
CENTROMERE_EXEMPT: Dict[str, Dict[str, Tuple[str, str]]] = {
    "horse": {
        "11": ("an evolutionary new centromere",
               "The ECA11 centromere is satellite-free and its CENP-A domain slides: at least "
               "seven distinct domains of roughly 80 to 160 kb have been mapped across about "
               "500 kb of the same locus, the positions are inherited as epialleles and can "
               "move within a single generation, and no functionally homozygous individual was "
               "observed (%s). In EquCab3.0 the locus that replaced the ancestral centromere is "
               "chr11:27,592,872-28,352,430 (%s). One number cannot stand for a position that "
               "differs between individuals, so ECA11 is scored whole here on purpose and would "
               "stay that way even if the other twelve bi-armed chromosomes were mapped."
               % (citation("centromere_sliding"), citation("eca11_locus"))),
    },
}


# What is known about the missing centromere positions of a build, per species.  This is
# printed with the calls so that "scored whole" does not read as "acrocentric".
CENTROMERE_STATUS: Dict[str, str] = {
    "dog": "Every canine autosome is acrocentric, so there is no centromere position to look "
           "for and nothing is missing.",
    "cat": "Felis_catus_9.0 annotates the centromere gaps, so the feline positions used here "
           "come from the assembly itself.",
    "horse": "EquCab3.0 annotates no centromere positions. This library has not traced a "
             "coordinate for the centromere of ECA1 to ECA13 in EquCab3.0 coordinates, so none "
             "is recorded and all thirteen are scored whole. The mechanism is in place rather "
             "than missing: give a chromosome a centromere position in BUILDS and it is scored "
             "as two arms with no further change. ECA11 is the exception in principle as well as "
             "in practice; see CENTROMERE_EXEMPT.",
}


# Why a species' gene table is empty, where it is.  An empty table makes the gene-directed
# step of the suggestions yield nothing, which has to be said out loud: silence there reads
# as "no driver gene is affected" when it means "this library has no gene table to check".
UNIT_GENES_GAP: Dict[str, str] = {
    "cat": "This library has no feline cancer-gene table, because the published feline "
           "copy-number work reports regions rather than single driver genes. The step that "
           "replaces a lost tumour suppressor or knocks down a gained oncogene therefore has "
           "nothing to check for the cat and contributes no suggestion at all. Read that as a "
           "gap in the library, not as a finding that no driver gene is affected: use the "
           "feline region notes above and genotype the tumour.",
}


# The Grey locus sits in STX17 intron 6 on ECA25 and the extra copies are germline, so a gain
# there can be the horse's own genotype.  Nothing downstream may treat it as a tumour change
# until the horse's grey status and a matched normal are both accounted for.
GREY_LOCUS_UNIT = "25"
GREY_STATES: Tuple[str, ...] = ("unknown", "grey", "not grey")


def builds_for(species: str) -> List[str]:
    return list(BUILDS[species])


def chrom_order(species: str, build: str) -> List[str]:
    return list(BUILDS[species][build]["chroms"])


def centromere(species: str, build: str, chrom: str) -> Optional[int]:
    """The centromere position of one chromosome, or None when the assembly gives none."""
    return BUILDS[species][build]["chroms"][chrom][1]


def is_split(species: str, build: str, chrom: str) -> bool:
    """True when this chromosome is scored as two arms rather than as a whole."""
    return centromere(species, build, chrom) is not None


def units(species: str, build: str) -> List[str]:
    """The scorable units of the karyotype, in chromosome order.

    A chromosome with a centromere position contributes its arms; one without contributes
    itself.  The two can be mixed inside one species.
    """
    spec = BUILDS[species][build]
    out: List[str] = []
    for chrom in spec["chroms"]:
        if not is_split(species, build, chrom):
            out.append(chrom)
            continue
        if chrom not in spec["no_p"]:
            out.append(chrom + "p")
        out.append(chrom + "q")
    return out


def n_units(species: str, build: str) -> int:
    return len(units(species, build))


def unit_mode(species: str, build: str) -> str:
    """'chromosome', 'arm' or 'mixed', depending on how the chromosomes are scored."""
    split = [is_split(species, build, c) for c in BUILDS[species][build]["chroms"]]
    if all(split):
        return "arm"
    if not any(split):
        return "chromosome"
    return "mixed"


def unit_span(species: str, build: str, unit: str) -> Tuple[str, int, int]:
    """(chromosome, start, end) of a unit in bp.

    A chromosome with no scorable p arm is spanned whole by its q arm rather than starting at
    the centromere, so that no base of the assembly belongs to no unit.  Dropping the short
    stub in front of the centromere would silently discard any event inside it.
    """
    spec = BUILDS[species][build]
    if unit in spec["chroms"] and not is_split(species, build, unit):
        return unit, 0, spec["chroms"][unit][0]
    chrom, side = unit[:-1], unit[-1]
    if side not in ("p", "q") or chrom not in spec["chroms"] or not is_split(species, build, chrom):
        raise ValueError("%r is not a scorable unit of the %s %s. Units here: %s"
                         % (unit, species, spec["label"], ", ".join(units(species, build))))
    length, cen = spec["chroms"][chrom]
    if side == "p":
        return chrom, 0, cen
    return (chrom, 0, length) if chrom in spec["no_p"] else (chrom, cen, length)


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
    "horse": {
        "STX17": ("25", "onc"),      # ECA25, the Grey locus; around 6.58 Mb
        "NR4A3": ("25", "onc"),      # ECA25, immediately next to STX17 and co-overexpressed
    },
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
    "horse": [
        ("25", "gain", "STX17 and NR4A3, the Grey locus (ECA25)",
         "Greying with age in horses is caused by an intronic copy-number variation in STX17 on "
         "ECA25: a 4.6 kb tandem duplication in intron 6 that acts as a cis-regulatory element "
         "and overexpresses both STX17 and the neighbouring NR4A3. Grey alleles carry two or "
         "three copies, and further copy-number expansion of the duplication has been reported "
         "in melanoma tissue from grey horses, so a gain here in a melanoma sample is expected "
         "rather than surprising. Grey horses are predisposed to melanoma, with up to 80% "
         "affected in their lifetime."),
    ],
}


# ---------------------------------------------------------------------------
# Synthetic examples.  Each encodes a published species signature so that the shipped
# example file has a known, recognizable answer.  None of them is patient data.
# ---------------------------------------------------------------------------
# Dog: the canine urothelial-carcinoma signature (gain of 13 and 36 with loss of 19), plus
# loss of 5, which carries TP53, and loss of 12, which carries the DLA class I region.  That
# combination makes the example match one tumour signature well, two others only partly, and
# the rest not at all, which is the honest picture of how much a signature is worth.
EXAMPLE_UNIT_VALUES: Dict[str, Dict[str, float]] = {
    "dog": {"13": 0.60, "36": 0.45, "19": -0.55, "5": -0.50, "12": -0.45},
    # Cat: the feline mammary-carcinoma prognostic signature.
    "cat": {"B1p": -0.55, "B4p": 0.50, "F2q": 0.45, "B2p": -0.45, "A1q": 0.40},
    # Horse: a gain over ECA25, which carries the Grey locus and is where copy-number
    # expansion has been reported in grey-horse melanoma tissue. The other two values are
    # there only to give the analysis something to centre on and are not a published
    # signature; no equine tumour copy-number signature has been established.
    "horse": {"25": 0.55, "8": 0.40, "19": -0.45},
}

# One unit per species is only partly altered, so it stays uncalled and exercises the rule.
EXAMPLE_PARTIAL: Dict[str, str] = {"dog": "7", "cat": "C1q", "horse": "14"}
