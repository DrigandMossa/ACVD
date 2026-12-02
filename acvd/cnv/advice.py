"""Rule-based design suggestions from the copy-number calls, per species.

The rules follow documented dog and cat gene locations and published veterinary
associations.  They are not predictions of response.  Where the veterinary literature
reports a region rather than a driver gene, which is most of the feline work, the rule says
so instead of inventing a target.
"""

from typing import Dict, List, Optional, Tuple

from ..model import AneuploidyResult, Config, Recommendation
from ..parts.genes import GENES
from ..parts.genome import UNIT_GENES
from ..parts.species import species_label
from ..parts.strategies import STRATEGIES, default_promoter
from ..parts.tumors import TUMORS


# Suggestions offered whatever the copy-number profile shows, because they are the routes
# with the most veterinary experience in that species.
_ALWAYS: Dict[str, List[Tuple[str, str, str, str]]] = {
    "dog": [
        ("xeno", "HuDo-CSPG4 chimera", "Xenogeneic CSPG4 vaccination",
         "The route that has actually reached dogs: a chimeric human/dog CSPG4 DNA plasmid, given "
         "by electroporation, was safe and immunogenic in dogs with oral melanoma and has been "
         "evaluated in osteosarcoma. CSPG4 is expressed across a wide range of canine tumours and "
         "poorly expressed in healthy adult tissue. Confirm the tumour expresses it first."),
        ("flag", "CALR", "Calreticulin eat-me signal",
         "Surface calreticulin marks a cell for macrophage uptake and does not depend on MHC-I, so "
         "it still works where antigen presentation is weak. The pathway is conserved, but the "
         "veterinary data behind it are thin, so treat this as exploratory."),
    ],
    "cat": [
        ("cyt", "GM-CSF", "Feline cytokine around the tumour bed",
         "The feline approach with the most clinical experience: a non-viral vector expressing "
         "feline GM-CSF, alone or with feline IL-2 and interferon gamma, was well tolerated when "
         "given around an injection-site sarcoma bed. Use the feline cytokine, not the human one."),
        ("rep", "TP53", "Replace TP53",
         "p53 mutations are reported in feline injection-site sarcoma and in individual feline "
         "lymphomas. Feline copy-number profiles are mostly low-amplitude hyperdiploidy with no "
         "strongly recurrent features, so genotyping the tumour will tell you more than its "
         "copy-number profile."),
    ],
}


def recommend(res: AneuploidyResult, tumor: str = "") -> List[Recommendation]:
    """Rule-based design suggestions from the copy-number calls and, if given, the tumour type."""
    species = res.species
    calls = {u.unit: u.call for u in res.units}
    recs: List[Recommendation] = []

    def add(strategy: str, gene: str, title: str, reason: str) -> None:
        if strategy not in STRATEGIES or species not in STRATEGIES[strategy]["species"]:
            return
        if gene != "Custom" and gene in GENES and species not in GENES[gene][2]:
            return
        if any(r.strategy == strategy and r.gene == gene for r in recs):
            return
        recs.append(Recommendation(strategy, gene, default_promoter(strategy, species),
                                   title, reason))

    # 1. the tumour type, when it is known, comes first
    if tumor and tumor in TUMORS[species]:
        entry = TUMORS[species][tumor]
        matched, missing = signature_match(res, tumor)
        fit = ""
        if entry["signature"]:
            fit = (" The sample carries %d of the %d copy-number changes reported for this tumour%s."
                   % (len(matched), len(matched) + len(missing),
                      "" if not missing else " (missing: %s)"
                      % ", ".join("%s %s" % m for m in missing)))
        add(entry["strategy"], entry["gene"], "Reported approach for %s" % entry["label"].lower(),
            entry["note"] + fit)

    # 2. MHC-I loss changes which kind of payload makes sense
    if species == "dog" and calls.get("12") == "loss":
        add("flag", "Bispecific T-cell engager (secreted)", "T-cell engager, independent of MHC-I",
            "CFA12 carries the classical dog leukocyte antigen class I genes and it is lost here, "
            "which points to weaker MHC-I presentation. A secreted engager recruits T cells "
            "directly through CD3 and so does not depend on the tumour presenting antigen.")

    # 3. the canine gain that is worth naming on its own, before the generic locus rules get
    #    to KIT with a thinner explanation
    if species == "dog" and calls.get("13") == "gain":
        add("guide", "KIT", "Knock down KIT",
            "CFA13 is gained. It carries KIT as well as MYC, and gain of CFA13 is the most common "
            "recurrent chromosomal change across canine cancers, so by itself it is not specific "
            "to any one tumour. Genotype KIT before targeting it: in mast cell tumours the "
            "actionable lesion is usually an exon 11 internal tandem duplication rather than extra "
            "copies.")

    # 4. replace the tumour suppressors whose chromosome or arm is lost
    n_tsg = n_onc = 0
    for gene, (unit, role) in UNIT_GENES.get(species, {}).items():
        if gene not in GENES:
            continue
        if role == "tsg" and calls.get(unit) == "loss" and n_tsg < 2 and GENES[gene][0] <= 3000:
            n_tsg += 1
            add("rep", gene, "Replace %s" % gene,
                "%s is lost and carries the tumour suppressor %s. A whole-chromosome or whole-arm "
                "loss does not prove the gene is inactive, so confirm with mutation and expression "
                "data before building around it." % (_unit_label(species, unit), gene))
        elif role == "onc" and calls.get(unit) == "gain" and n_onc < 2:
            n_onc += 1
            add("guide", gene, "Knock down %s" % gene,
                "%s is gained and carries the oncogene %s. Confirm that %s is a dependency in your "
                "model, and design the guide against the %s sequence."
                % (_unit_label(species, unit), gene, gene, species_label(species).lower()))

    # 5. a noisy genome argues for warming the tumour up rather than fixing one gene
    if res.score >= 8 or res.wgd_suspected:
        add("cyt", "IL-12 (single chain)", "Cytokine to warm up the tumour",
            "This sample carries %d called changes, which is a lot of copy-number disturbance to "
            "correct one gene at a time. Local IL-12 recruits and activates immune cells instead. "
            "Use the %s cytokine and watch for systemic toxicity."
            % (res.score, species_label(species).lower()))

    # 6. feline prognostic signature
    if species == "cat" and any(calls.get(u) == d for u, d in
                                (("B1p", "loss"), ("B4p", "gain"), ("F2q", "gain"))):
        add("cyt", "IL-12 (single chain)", "Cytokine for an aberrant feline carcinoma",
            "The sample carries at least one of the copy-number changes associated with poor "
            "outcome in feline mammary carcinoma (loss over the start of B1, gain over the start "
            "of B4, gain in the second half of F2). The most aberrant feline mammary carcinomas "
            "are the basal-like triple-negative tumours, which have the worst outcome and the "
            "fewest antibody targets, so an immune approach is the more realistic one.")

    # 7. species defaults
    for strategy, gene, title, reason in _ALWAYS[species]:
        add(strategy, gene, title, reason)
    return recs


def _unit_label(species: str, unit: str) -> str:
    return ("CFA" + unit) if species == "dog" else unit


def signature_match(res: AneuploidyResult, tumor: str
                    ) -> Tuple[List[Tuple[str, str]], List[Tuple[str, str]]]:
    """(present, absent) parts of a tumour type's reported copy-number signature."""
    entry = TUMORS[res.species].get(tumor)
    if not entry:
        return [], []
    calls = {u.unit: u.call for u in res.units}
    present = [(u, d) for u, d in entry["signature"] if calls.get(u) == d]
    absent = [(u, d) for u, d in entry["signature"] if calls.get(u) != d]
    return present, absent


def matching_tumors(res: AneuploidyResult) -> List[Tuple[str, int, int]]:
    """Tumour types whose reported signature is at least half present, best match first.

    A copy-number signature is a weak piece of evidence on its own: gain of CFA13 alone
    appears in most canine cancers.  This is a prompt to look, not a diagnosis.
    """
    scored = []
    for key, entry in TUMORS[res.species].items():
        if not entry["signature"]:
            continue
        present, absent = signature_match(res, key)
        total = len(present) + len(absent)
        if total and len(present) * 2 >= total:
            scored.append((key, len(present), total))
    return sorted(scored, key=lambda s: (-s[1] / s[2], -s[1], s[0]))


def basis_text(res: AneuploidyResult, rec: Recommendation) -> str:
    where = "sample %s, " % res.sample if res.sample else ""
    return ("Copy-number analysis (%s%s, %s): score %d (%d gains, %d losses), %.0f%% of the "
            "covered genome altered.\nChosen design: %s (%s). %s"
            % (where, species_label(res.species).lower(), res.build, res.score, res.gains,
               res.losses, res.fga, rec.title, rec.gene, rec.reason))


def config_from_recommendation(cfg: Config, rec: Recommendation, basis: str,
                               keep_promoter: bool = False) -> Config:
    cfg.strategy, cfg.gene, cfg.basis = rec.strategy, rec.gene, basis
    if rec.promoter and not keep_promoter:
        cfg.promoter = rec.promoter
    return cfg


def preferred_vector(species: str, strategy: str) -> Optional[str]:
    """The vector the published veterinary work used, where there is a clear one."""
    if strategy == "xeno":
        return "plasmid"
    if strategy == "car":
        return "lenti"
    return None
