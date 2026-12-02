"""Tumour types, per species, with the design they point to and their copy-number signature.

This table is what makes the tool veterinary rather than a human designer with the species
renamed.  A tumour type carries three things: the strategy and gene that the published work
on that tumour points to, a note saying what that work is, and the chromosome-level
signature reported for it, which the aneuploidy analysis can check the sample against.

The signature is a list of (unit, direction) pairs in the species' own karyotype
coordinates: whole chromosomes for the dog, arms for the cat.
"""

from typing import Dict, List, Tuple


TUMORS: Dict[str, Dict[str, dict]] = {
    "dog": {
        "lymphoma": dict(
            label="B-cell lymphoma (multicentric)",
            strategy="car", gene="CD20", variant="",
            signature=[("13", "gain"), ("31", "gain"), ("14", "loss")],
            note="The canine tumour with real CAR-T experience: dogs with relapsed B-cell "
                 "lymphoma have received autologous T cells carrying a canine-CD20 CAR, first "
                 "transiently by mRNA electroporation and then stably by lentiviral "
                 "transduction. Cytokine release syndrome has been documented in a treated dog, "
                 "so plan for it. Antigen down-regulation at relapse is the other known "
                 "failure mode, which is the argument for a tandem CD19/CD20 construct. Gain of "
                 "CFA13 is the most frequent copy-number change, with gain of CFA31 second and "
                 "loss of CFA14 also recurrent."),
        "osteosarcoma": dict(
            label="Appendicular osteosarcoma",
            strategy="xeno", gene="HuDo-CSPG4 chimera", variant="",
            signature=[("20", "gain"), ("5", "loss")],
            note="Recurrently altered genes include TP53, SETD2, RB1, PTEN and DLG2; missense "
                 "TP53 mutations were associated with a longer disease-free interval, and "
                 "tumours with longer survival showed higher transcript levels of anti-tumour "
                 "immune genes, which is an argument for an immune approach. The chimeric "
                 "human/dog CSPG4 DNA vaccine has been evaluated in canine osteosarcoma as well "
                 "as melanoma. Gain of the distal part of CFA20 has been reported here."),
        "melanoma": dict(
            label="Oral malignant melanoma",
            strategy="xeno", gene="Human tyrosinase", variant="",
            signature=[("26", "loss")],
            note="The one veterinary cancer gene therapy in routine use is a xenogeneic human "
                 "tyrosinase plasmid DNA vaccine for this tumour, given by a needle-free "
                 "device. The human CSPG4 and human/dog chimeric CSPG4 DNA vaccines were also "
                 "tested here and prolonged survival in vaccinated dogs. CSPG4 is expressed by "
                 "most canine oral melanomas, so either antigen is reasonable; tyrosinase is "
                 "the one with a licensed product behind it."),
        "mct": dict(
            label="Mast cell tumour",
            strategy="guide", gene="KIT", variant="",
            signature=[("5", "loss"), ("38", "gain"), ("13", "gain")],
            note="13 to 50% of canine mast cell tumours carry an activating internal tandem "
                 "duplication in KIT exon 11, which drives constitutive KIT signalling and is "
                 "associated with higher grade. These KIT-mutant tumours have a distinct "
                 "copy-number profile: loss of CFA5, which carries TP53, in more than half of "
                 "them, and a gain peak on CFA38 covering MDM4. Tumours with wild-type KIT "
                 "carry far fewer changes, so a guide against the duplicated allele only makes "
                 "sense once you have genotyped the tumour."),
        "urothelial": dict(
            label="Urothelial (transitional cell) carcinoma",
            strategy="guide", gene="BRAF", variant="V595E",
            signature=[("13", "gain"), ("36", "gain"), ("19", "loss")],
            note="Roughly 80 to 85% of canine urothelial carcinomas carry the BRAF V595E "
                 "mutation, orthologous to human V600E, which makes this the clearest "
                 "single-allele target in canine oncology. Mutation status was not an "
                 "independent prognostic factor for survival, so treat it as a target rather "
                 "than a prognosis. Its copy-number signature is gain of CFA13 and CFA36 with "
                 "loss of CFA19, present in over 75% of cases. Design the guide against the "
                 "mutant allele so that normal urothelium is spared."),
        "mammary": dict(
            label="Mammary carcinoma",
            strategy="rep", gene="PTEN", variant="",
            signature=[("13", "gain"), ("26", "loss"), ("11", "loss")],
            note="Frequent copy-number changes include amplification of MYC on CFA13 and loss "
                 "of PTEN on CFA26; the CDKN2A/CDKN2B cluster on CFA11 and ERBB2 amplification "
                 "have also been reported. Risk variants in BRCA2 and STK11 orthologues have "
                 "been found in purebred dogs, so ask whether the tumour is part of an "
                 "inherited pattern before designing around a single somatic event."),
        "hs": dict(
            label="Histiocytic sarcoma",
            strategy="rep", gene="CDKN2A", variant="",
            signature=[("11", "loss"), ("26", "loss"), ("2", "loss")],
            note="Deletion centred on the CDKN2A/CDKN2B locus on CFA11 is the most recurrent "
                 "change, in roughly two thirds of cases, and the CFA11 locus is also the main "
                 "inherited risk locus for this tumour in Bernese mountain dogs. The telomeric "
                 "end of CFA26, which carries PTEN, is deleted in around 41% of cases, and "
                 "CFA2 is deleted in about half."),
        "hemangiosarcoma": dict(
            label="Haemangiosarcoma",
            strategy="cyt", gene="IL-12 (single chain)", variant="",
            signature=[("20", "gain")],
            note="Gain of the distal part of CFA20 has been reported here as in osteosarcoma. "
                 "This is a tumour that disseminates early, so a local construct will not reach "
                 "most of the disease; a cytokine that recruits immune cells, or a systemic "
                 "approach, is the more honest starting point."),
    },
    "cat": {
        "fiss": dict(
            label="Injection-site sarcoma",
            strategy="cyt", gene="GM-CSF", variant="",
            signature=[],
            note="The feline tumour with the most gene-immunotherapy experience. A non-viral "
                 "vector expressing feline GM-CSF, alone or combined with feline IL-2 and "
                 "interferon gamma, was well tolerated when given around the tumour bed, and "
                 "peritumoural histoincompatible cells expressing cytokine genes reduced "
                 "recurrence in a controlled study. Adenoviral feline IL-12 with hyperthermia "
                 "has also been given intratumorally. p53 mutations are reported in the sarcoma "
                 "tissue. Chronic inflammation at an injection site is the accepted trigger, so "
                 "the therapy sits alongside wide surgical excision rather than replacing it."),
        "oscc": dict(
            label="Oral squamous cell carcinoma",
            strategy="guide", gene="EGFR", variant="",
            signature=[],
            note="The most common oral tumour of cats, accounting for about 60% of them, "
                 "highly invasive and usually not resectable because of the anatomy. EGFR is "
                 "expressed in the carcinoma cells and not in the surrounding stroma, which is "
                 "the cleanest therapeutic window here: cetuximab reduced proliferation in "
                 "feline lines, the EGFR inhibitor gefitinib suppressed proliferation and "
                 "migration, and RNA interference against EGFR has been used to get around "
                 "gefitinib resistance. CD147 and CK2 alpha are the other proposed targets in "
                 "feline lines."),
        "lymphoma": dict(
            label="Lymphoma",
            strategy="rep", gene="TP53", variant="",
            signature=[],
            note="TP53 mutations have been reported in individual feline lymphomas (codon 282 "
                 "and codon 199 in separate cases). Copy-number work found gastrointestinal "
                 "lymphoma to be comparatively quiet, with infrequent aberrations, so do not "
                 "expect a copy-number signature to guide the design here: genotype the tumour "
                 "instead."),
        "mammary": dict(
            label="Mammary carcinoma",
            strategy="car", gene="HER2", variant="",
            signature=[("B1p", "loss"), ("B4p", "gain"), ("F2q", "gain")],
            note="Feline mammary carcinomas are highly malignant with short survival. Molecular "
                 "subtype separates outcome better than histopathological subtype: luminal A "
                 "tumours carry the fewest copy-number changes and do best, basal-like "
                 "triple-negative tumours are the most aberrant and do worst. The prognostic "
                 "copy-number changes are loss over the first 23 Mb of B1, gain over the first "
                 "29 Mb of B4 and gain between roughly 64 and 82 Mb of F2. A feline HER2 "
                 "homologue is part of the routine subtyping panel, so check it is expressed "
                 "before designing against it."),
    },
}


def tumors_for(species: str) -> List[str]:
    return list(TUMORS[species])


def tumor_label(species: str, key: str) -> str:
    return TUMORS[species][key]["label"]


def signature(species: str, key: str) -> List[Tuple[str, str]]:
    return list(TUMORS[species][key]["signature"])
