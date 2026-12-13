"""Fixed tables behind the ranking: capacities, criteria weights, layouts and the rule text."""

from typing import Dict, Optional

from ..parts.elements import CAPACITY, VECTOR_LABELS


# Which vectors get ranked, per species.  The plasmid is left out because it has no
# packaging limit and so cannot be compared on capacity; canine adenovirus is ranked for
# the dog only, since there is no feline equivalent in the library.
RANKED_VECTORS = {"dog": ["lenti", "aav", "cav2"], "cat": ["lenti", "aav"],
                  "horse": ["lenti", "aav"]}


VECTOR_SHORT = {"lenti": "Lenti", "aav": "AAV", "cav2": "CAV2", "plasmid": "Plasmid"}

VECTOR_LABEL = dict(VECTOR_LABELS)


SETTING_CHOICES = ["Not specified", "In vivo", "Ex vivo"]


SETTING_BY_STRATEGY = {"car": "ex vivo", "model": "ex vivo", "xeno": "in vivo"}


LENTI_HARD_LIMIT = 1.25


CRITERIA = [("capacity", "Packaging capacity", 30), ("setting", "Therapeutic setting", 25),
            ("expression", "Expression pattern", 20), ("insert", "Insert vs vector genome", 15),
            ("safety", "Vector safety profile", 10)]

CRITERION_KEYS = [k for k, _label, _mx in CRITERIA]
DEFAULT_WEIGHTS = {k: mx for k, _label, mx in CRITERIA}


def parse_weights(text: str) -> Dict[str, int]:
    """'safety=25,capacity=20' -> {'safety': 25, 'capacity': 20}. Empty text gives {}.

    Only the criteria named are changed; the rest keep their default weight.  The weights are
    deliberately not forced to add up to 100, because forcing a total would mean silently
    moving a weight the caller did not name.  What the total comes to is printed instead.
    """
    out: Dict[str, int] = {}
    for part in (text or "").replace(";", ",").split(","):
        part = part.strip()
        if not part:
            continue
        if "=" not in part:
            raise ValueError("A weight looks like criterion=number, for example safety=25. "
                             "Got %r. Criteria: %s." % (part, ", ".join(CRITERION_KEYS)))
        key, _, value = part.partition("=")
        key = key.strip().lower()
        if key not in DEFAULT_WEIGHTS:
            raise ValueError("Unknown criterion %r. Criteria: %s." % (key, ", ".join(CRITERION_KEYS)))
        try:
            weight = int(value.strip())
        except ValueError:
            raise ValueError("The weight for %s must be a whole number, got %r." % (key, value.strip()))
        if weight < 0:
            raise ValueError("The weight for %s cannot be negative." % key)
        out[key] = weight
    return out


def criteria_with(weights: Optional[Dict[str, int]] = None):
    """CRITERIA with any named weight replaced."""
    weights = weights or {}
    return [(k, label, weights.get(k, mx)) for k, label, mx in CRITERIA]


def how_scores_work(criteria=None) -> str:
    """The rule text, written from the weights actually in force."""
    criteria = criteria or CRITERIA
    total = sum(mx for _k, _label, mx in criteria)
    sums = " + ".join("%s %d" % (label.lower(), mx) for _k, label, mx in criteria)
    changed = [(label, mx, DEFAULT_WEIGHTS[k]) for k, label, mx in criteria
               if mx != DEFAULT_WEIGHTS[k]]
    text = ("How the score works: %s = %d. Options that exceed their vector's capacity score 0 and "
            "rank after those that fit, closest fit first. Ties keep the layouts in a fixed order "
            "(strong, compact, selective, T-cell, vaccine), then the smaller cassette, then the "
            "vector name. Each option is a complete prebuilt vector that has already been modified "
            "where the part library allows (see its Modifications), and the scores are for the "
            "modified vector. The scores rank the options generated here against each other using "
            "these rules; a high score means the best fit among them, not a prediction of titer or "
            "efficacy, and it says nothing about whether the target is right for your patient."
            % (sums, total))
    if changed:
        text += (" Weights changed from the defaults: %s. Each criterion is scored on its own rule "
                 "and then rescaled to the weight you set, so the shape of a criterion's reasoning "
                 "does not change, only how much of the total it can move."
                 % "; ".join("%s %d instead of %d" % (label.lower(), mx, was)
                             for label, mx, was in changed))
        if total != 100:
            text += (" The weights add up to %d rather than 100, so read a score as a share of %d."
                     % (total, total))
    return text


HOW_SCORES_WORK = how_scores_work()


# What is left out of the ranking altogether, and why.  A vector that is excluded is not a
# vector that scored badly, and the difference matters: for the xenogeneic vaccine strategy
# the published dog work used a plasmid, so the best-ranked option here is not the published
# route and nothing in the scores says so.
NOT_RANKED = ("Not every vector in the library is ranked. The plasmid is left out because it has "
              "no packaging limit, so it cannot be compared on capacity at all, and canine "
              "adenovirus is ranked for the dog only because the library has no feline or equine "
              "equivalent. An excluded vector has not scored badly here; it has not been scored. "
              "That matters most for the xenogeneic vaccine strategy, where the published canine "
              "work used a plasmid given by electroporation: the top-ranked option below is the "
              "best fit among the viral vectors that were ranked, not the route with the "
              "veterinary evidence behind it.")


# Canine adenovirus 2 is the vaccine strain, so most dogs already carry neutralizing antibodies
# to the capsid.  Without a declared serum titre screen the safety score is not earned, so the
# vector loses points rather than being given the benefit of the doubt.
CAV2_NO_SCREEN_PENALTY = 3
CAV2_NO_SCREEN_SHORT = "capsid immunity not screened"
CAV2_NO_SCREEN_TEXT = ("No serum neutralizing-antibody screen has been declared for this patient. "
                       "Dogs are routinely vaccinated against canine adenovirus, so pre-existing "
                       "capsid immunity is the expected case rather than the exception, and it "
                       "costs both transduction and safety. The score is reduced by %d of 10 until "
                       "a titre screen is declared (--cav2-prescreen, or the checkbox in the "
                       "window). Declaring it is a statement that the screen was done, not a "
                       "prediction that it will be negative." % CAV2_NO_SCREEN_PENALTY)
CAV2_SCREENED_SHORT = "capsid immunity screened"
CAV2_SCREENED_TEXT = ("A serum neutralizing-antibody screen has been declared for this patient, so "
                      "the full safety score stands. A high titre still argues against the vector, "
                      "whatever it scores here.")


# promoter=None means "resolve from the species", see arrangement_promoter().
ARRANGEMENTS = {
    "strong": dict(label="strong constitutive promoter", promoter="EF1a", wpre=True),
    "compact": dict(label="compact promoter, no WPRE", promoter="EFS", wpre=False),
    "selective": dict(label="tumour-upregulated promoter", promoter=None, wpre=True),
    "tcell": dict(label="T-cell promoter", promoter="MND", wpre=True),
    "vaccine": dict(label="vaccine cassette", promoter="CMV", wpre=False),
    "standard": dict(label="U6 hairpin cassette", promoter=None, wpre=None),
}


ARRANGEMENT_ORDER = ["strong", "compact", "selective", "tcell", "vaccine", "standard"]


# The tumour-upregulated promoter offered for each species.  The canine TERT promoter is the
# best characterized of the canine options; no feline promoter has been characterized, so
# hTERT stands in and the design carries a warning saying so.
SELECTIVE_PROMOTER = {"dog": "cTERT", "cat": "hTERT", "horse": "hTERT"}


ARRANGEMENTS_BY_STRATEGY = {
    "rep": ["strong", "compact", "selective"], "sui": ["strong", "compact", "selective"],
    "cyt": ["strong", "compact", "selective"], "flag": ["strong", "compact", "selective"],
    "xeno": ["vaccine", "strong"], "car": ["strong", "compact", "tcell"],
    "model": ["strong", "compact"], "guide": ["standard"]}


def arrangement_promoter(arrangement: str, species: str):
    """The promoter a layout uses, resolving the species-dependent ones."""
    spec = ARRANGEMENTS[arrangement]
    if spec["promoter"] is not None or arrangement == "standard":
        return spec["promoter"]
    return SELECTIVE_PROMOTER[species]


STRENGTH_WORD = {1: "weak", 2: "moderate", 3: "strong"}


PROMOTER_TRAITS = {"EF1a": dict(strength=3, selective=False, tcell=True),
                   "EFS": dict(strength=2, selective=False, tcell=True),
                   "MND": dict(strength=3, selective=False, tcell=True),
                   "CMV": dict(strength=3, selective=False, tcell=False),
                   "CAG": dict(strength=3, selective=False, tcell=False),
                   "PGK": dict(strength=2, selective=False, tcell=True),
                   "UbC": dict(strength=2, selective=False, tcell=True),
                   "SV40": dict(strength=2, selective=False, tcell=False),
                   "hTERT": dict(strength=1, selective=True, tcell=False),
                   "Survivin": dict(strength=1, selective=True, tcell=False),
                   "cTERT": dict(strength=1, selective=True, tcell=False),
                   "cSurvivin": dict(strength=1, selective=True, tcell=False),
                   "cCXCR4": dict(strength=1, selective=True, tcell=False),
                   "EEE": dict(strength=2, selective=True, tcell=False)}


STRATEGY_NEEDS = {
    "rep": (0, 2, False, "A replacement gene needs enough expression to restore function; "
                         "restricting it to tumour cells is optional."),
    "sui": (2, 1, False, "A suicide gene kills every cell that makes it, so restricting expression "
                         "to tumour cells matters most; modest expression can be enough because the "
                         "prodrug or dimerizer drives the kill."),
    "cyt": (1, 2, False, "Cytokines such as IL-12 can be toxic when made throughout the body, so "
                         "tumour-restricted expression helps, but they still need reasonable "
                         "expression."),
    "flag": (2, 2, False, "An immune flag marks every cell that makes it, so tumour-restricted "
                          "expression matters most, though a weak promoter may leave too little on "
                          "the cell surface."),
    "xeno": (0, 3, False, "A vaccine antigen has to be made in enough quantity to be seen, and it "
                          "is being presented on purpose, so there is nothing to restrict: a strong "
                          "constitutive promoter is what you want."),
    "car": (0, 3, True, "CAR constructs are expressed in T cells, so the promoter must be strong "
                        "and work there."),
    "model": (0, 3, False, "Oncogene modelling needs strong, stable expression in cultured cells; "
                           "tumour selectivity is not needed."),
}


SETTING_FIT = {
    "ex vivo": {
        "lenti": (25, "keeps gene in dividing cells",
                  "Cells are engineered outside the body and then expand. Lentivirus integrates, so "
                  "the gene is copied with the cell; this is why it is the usual choice for "
                  "engineering T cells, and the canine CD20 CAR-T work used it."),
        "aav": (8, "episome diluted by division",
                "AAV genomes mostly stay as episomes that are not copied when a cell divides, so "
                "expression fades as engineered cells expand."),
        "cav2": (5, "episomal and immunogenic",
                 "A canine adenoviral genome stays episomal and is diluted by division, and the "
                 "vector is strongly immunogenic, which is wasted on cells you are going to "
                 "transduce in a dish.")},
    "in vivo": {
        "aav": (25, "direct, non-integrating",
                "The vector is given to the patient. AAV transduces many non-dividing tissues, "
                "mostly does not integrate, and can express for a long time in cells that do not "
                "divide. In rapidly dividing tumour cells the episome is diluted, so expression "
                "there can be short-lived."),
        "cav2": (20, "strong local transduction",
                 "Canine adenovirus 2 transduces efficiently and reaches cells that human "
                 "adenovirus 5 cannot, which suits intratumoral delivery in a dog. Expression is "
                 "transient and most dogs are already immune to the capsid, so count on one or two "
                 "local doses rather than sustained expression."),
        "lenti": (12, "integrating",
                  "Lentivirus can be injected, but it integrates into the host genome, which raises "
                  "the insertional-mutagenesis concern when it is given directly to a patient.")},
    "unspecified": {
        "lenti": (17, "not specified", "No delivery setting is set, so every vector gets the same "
                                       "points here. Choose in vivo or ex vivo to separate them."),
        "aav": (17, "not specified", "No delivery setting is set, so every vector gets the same "
                                     "points here. Choose in vivo or ex vivo to separate them."),
        "cav2": (17, "not specified", "No delivery setting is set, so every vector gets the same "
                                      "points here. Choose in vivo or ex vivo to separate them.")}}


SAFETY = {"aav": (10, "mostly episomal",
                  "AAV genomes mostly stay as episomes and rarely integrate, so the "
                  "insertional-mutagenesis risk is low."),
          "cav2": (7, "non-integrating but inflammatory",
                   "A canine adenoviral vector does not integrate, so insertional mutagenesis is "
                   "not the concern; the concern is the inflammatory and antibody response to the "
                   "capsid, which most dogs already have from vaccination."),
          "lenti": (6, "integrates",
                    "Lentivirus integrates into the host genome. A self-inactivating (dU3) LTR, "
                    "which this design uses, lowers but does not remove the insertional-mutagenesis "
                    "risk.")}


VECTOR_NOTES = {
    "aav": ["High systemic AAV doses have been linked to liver toxicity, so local delivery or lower "
            "doses are preferred where possible.",
            "Self-complementary AAV roughly halves the capacity (not modelled here)."],
    "lenti": ["Production needs packaging plasmids and biosafety approval.",
              "Integration sites cannot be controlled, so studies track them.",
              "This is the vector behind the canine CD20 CAR-T work, where T cells were transduced "
              "outside the body and given back."],
    "cav2": ["Dogs are routinely vaccinated against canine adenovirus, so most patients already "
             "carry neutralizing antibodies to the capsid. Titer the serum first.",
             "CAV2 tropism differs from human adenovirus 5: CAV2 vectors transduce cells that are "
             "refractory to HAdV-5.",
             "Oncolytic canine adenoviruses have been given to dogs with cancer, including on "
             "mesenchymal stromal cell carriers, so there is veterinary experience to draw on.",
             "The backbone element lengths in this library are approximations; replace them with "
             "your own construct before trusting a size."]}


THERAPEUTIC = {"rep", "sui", "cyt", "flag", "car", "xeno"}


WPRE_NOTE = ("In a published AAV comparison, the 247 bp short WPRE kept about 83% of the full "
             "element's expression (a difference the authors did not find significant), so a little "
             "enhancement is traded for space (Choi et al. 2014, Mol Brain 7:17; neuron data, so "
             "other tissues may differ).")

__all__ = ["ARRANGEMENTS", "ARRANGEMENTS_BY_STRATEGY", "ARRANGEMENT_ORDER", "CAPACITY",
           "CAV2_NO_SCREEN_PENALTY", "CAV2_NO_SCREEN_SHORT", "CAV2_NO_SCREEN_TEXT",
           "CAV2_SCREENED_SHORT", "CAV2_SCREENED_TEXT", "CRITERIA", "CRITERION_KEYS",
           "DEFAULT_WEIGHTS", "HOW_SCORES_WORK", "LENTI_HARD_LIMIT", "NOT_RANKED",
           "PROMOTER_TRAITS", "RANKED_VECTORS", "SAFETY", "SELECTIVE_PROMOTER",
           "SETTING_BY_STRATEGY", "SETTING_CHOICES", "SETTING_FIT", "STRATEGY_NEEDS",
           "STRENGTH_WORD", "THERAPEUTIC", "VECTOR_LABEL", "VECTOR_NOTES", "VECTOR_SHORT",
           "WPRE_NOTE", "arrangement_promoter", "criteria_with", "how_scores_work",
           "parse_weights"]
