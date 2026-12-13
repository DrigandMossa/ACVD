"""Assemble a Design from a Config: element layout, overrides and design checks."""

import re
from typing import List, Tuple

from ..model import Config, Design, Feature
from ..parts.elements import (BUILT_IN_IDS, CAPACITY, COSTIM, HINGES, LINKS, MARKERS, P2A_SEQ,
                              POLYA, PROMOTER_NOTES, PROMOTER_SPECIES, PROMOTERS, RESISTANCE,
                              SGRNA_SCAFFOLD, SHRNA_LOOP, TAGS, TUMOR_SELECTIVE,
                              WPRE_SHORT_LEN, measurement_note)
from ..parts.genes import GENES, VIRAL_TARGETS
from ..parts.species import SPECIES, species_adj, species_label, vectors_for
from ..parts.strategies import STRATEGIES, default_promoter, strategies_for
from ..parts.tumors import TUMORS
from ..seqops import clean_sequence, gc_percent, pick, revcomp
from .checks import check_insert


def _has_native_selective(species: str) -> bool:
    """True if some tumour-upregulated promoter has been characterized in this species.

    Only the dog has one (cTERT). For the cat and the horse every tumour-selective promoter in
    the library is a human or canine sequence being borrowed, which is worth a warning.
    """
    return any(species in PROMOTER_SPECIES.get(p, ()) for p in TUMOR_SELECTIVE)


def cassette_limit(vector: str):
    """(limit, wording) for a vector, or None for a plasmid, which has no packaging limit."""
    return CAPACITY.get(vector)


def build_design(cfg: Config) -> Design:
    species = pick(cfg.species or "dog", SPECIES, "species")
    vector = pick(cfg.vector, vectors_for(species), "vector for the %s" % species_label(species).lower())
    strat_key = pick(cfg.strategy, strategies_for(species),
                     "strategy for the %s" % species_label(species).lower())
    S = STRATEGIES[strat_key]
    is_guide, is_car = strat_key == "guide", strat_key == "car"

    fallback_promoter = default_promoter(strat_key, species) or "EF1a"
    prom = pick(cfg.promoter or fallback_promoter, PROMOTERS, "promoter")
    marker = pick(cfg.marker or S["marker"], MARKERS, "marker")
    link = "separate PGK promoter" if is_guide else pick(cfg.link, LINKS, "link")
    tag = "none" if (is_guide or is_car) else pick(cfg.tag, TAGS, "tag")
    polya = pick(cfg.polya or ("bGH" if vector == "plasmid" else "SV40"), POLYA,
                 "polyadenylation signal")
    res = pick(cfg.resistance, RESISTANCE, "bacterial selection")
    wpre = cfg.wpre if cfg.wpre is not None else vector not in ("plasmid", "cav2")
    hinge = pick(cfg.hinge, HINGES, "hinge")
    costim = pick(cfg.costim, COSTIM, "costimulatory domain")
    sgrna = pick(cfg.guide_type, ["shRNA", "sgRNA"], "guide type") == "sgRNA"
    tumor = pick(cfg.tumor, TUMORS[species], "tumour type for the %s" % species_label(species).lower()) \
        if cfg.tumor else ""

    gene_in = (cfg.gene or "").strip()
    lib_name = next((g for g in GENES if g.lower() == gene_in.lower()
                     or g.lower().startswith(gene_in.lower() + " (")), None)
    gene_info = GENES[lib_name] if lib_name and lib_name != "Custom" else GENES["Custom"]
    gene = lib_name if lib_name and lib_name != "Custom" else (gene_in or ("Target" if is_guide else "Transgene"))
    if cfg.variant and not is_guide:
        gene += " " + cfg.variant.strip()

    insert, bad = (("", 0) if is_guide else clean_sequence(cfg.sequence))
    target = clean_sequence(cfg.target)[0].replace("N", "") if is_guide else ""
    msgs: List[Tuple[str, str]] = []

    feats: List[Feature] = []
    cassette = False

    def add(fid, name, kind, length, seq=None, mine=False):
        feats.append(Feature(fid, name, kind, length, seq, cassette, mine))

    if vector == "lenti":
        add("ltr5", "5' LTR", "ltr", 634)
        add("psi", "Psi packaging signal", "pack", 124)
        add("rre", "RRE", "pack", 234)
        add("cppt", "cPPT/CTS", "pack", 118)
    if vector == "aav":
        add("itr5", "5' ITR", "itr", 145)
    if vector == "cav2":
        add("itr5", "5' ITR (CAV2)", "itr", 150)
        add("psi", "CAV2 packaging signal", "pack", 200)
    cassette = True

    p2a = marker != "none" and link == "P2A" and not is_guide
    if is_guide:
        add("u6", "U6 promoter", "promoter", 241)
    else:
        add("prom", prom + " promoter", "promoter", PROMOTERS[prom])
        if cfg.kozak:
            add("kozak", "Kozak", "reg", 6, "GCCACC")

    if is_guide:
        n = target or "N" * (20 if sgrna else 21)
        hairpin = n + SGRNA_SCAFFOLD if sgrna else n + SHRNA_LOOP + revcomp(n)
        add("guide", gene + (" sgRNA" if sgrna else " shRNA"), "guide", len(hairpin), hairpin,
            mine=bool(target))
        add("term", "Pol III terminator", "polya", 6, "TTTTTT")
    elif is_car:
        add("lead", "CD8a signal peptide", "tag", 63)
        add("goi", "anti-%s scFv" % gene, "cds", len(insert) or gene_info[0], insert or None,
            mine=bool(insert))
        add("hinge", hinge, "tag", HINGES[hinge])
        if costim != "none":
            add("costim", costim + " costimulatory domain", "tag", COSTIM[costim])
        add("cd3z", "CD3zeta signaling domain", "tag", 336)
    else:
        add("goi", gene, "cds", len(insert) or gene_info[0], insert or None, mine=bool(insert))

    if tag != "none":
        add("tag", tag + " tag", "tag", len(TAGS[tag]), TAGS[tag])
    if not p2a and not is_guide:
        add("stop", "Stop (TAA)", "stop", 3, "TAA")
    if marker != "none" and not is_guide:
        if link == "P2A":
            add("p2a", "P2A", "link", 66, P2A_SEQ)
        if link == "IRES":
            add("ires", "IRES (EMCV)", "link", 580)
        add("mark", marker, "marker", MARKERS[marker])
        if p2a:
            add("stop", "Stop (TAA)", "stop", 3, "TAA")
    if wpre and not is_guide:
        if cfg.wpre_short:
            add("wpre", "WPRE3 (short)", "reg", WPRE_SHORT_LEN)
        else:
            add("wpre", "WPRE", "reg", 589)
    if polya != "none" and not is_guide:
        add("pa", polya + " polyA", "polya", POLYA[polya])
    if marker != "none" and link.startswith("separate"):
        add("pgk", "PGK promoter", "promoter", 516)
        add("mark2", marker + " (PGK)", "marker", MARKERS[marker])
    cassette = False
    if vector == "lenti":
        add("ltr3", "3' dU3 LTR", "ltr", 234)
    if vector == "aav":
        add("itr3", "3' ITR", "itr", 145)
    if vector == "cav2":
        add("itr3", "3' ITR (CAV2)", "itr", 150)
    if vector != "plasmid":
        add("f1", "f1 ori", "ori", 429)
    add("res", res, "bact", RESISTANCE[res])
    add("ori", "pUC ori", "ori", 589)

    # user overrides (verified sequences for placeholder elements)
    ids = {f.id for f in feats}
    for fid, raw in cfg.overrides.items():
        if fid in BUILT_IN_IDS:
            raise ValueError("Element %r takes its sequence from --seq, --target or the built-in library; "
                             "it cannot be overridden." % fid)
        if fid not in ids:
            raise ValueError("No element with id %r in this design. Ids in this design: %s"
                             % (fid, ", ".join(sorted(ids - BUILT_IN_IDS))))
        s, _ = clean_sequence(raw)
        if not s:
            raise ValueError("Override for %r contains no A, C, G, T or N." % fid)
        f = next(f for f in feats if f.id == fid)
        f.seq, f.length, f.custom = s, len(s), True

    pos, parts = 1, []
    for f in feats:
        if not f.seq:
            f.seq = "N" * f.length
        f.start, f.end = pos, pos + f.length - 1
        pos += f.length
        parts.append(f.seq)
    seq = "".join(parts)

    # ---- design checks -------------------------------------------------
    label = species_label(species)
    if not is_guide and not insert:
        msgs.append(("warn", "No sequence supplied, so a %s bp placeholder (typical length) is used for %s."
                     % (format(gene_info[0], ","), gene)))
    if bad:
        msgs.append(("warn", "%d non-nucleotide character(s) were removed from the insert sequence." % bad))
    if not is_guide and insert:
        check_insert(msgs, insert, "scFv" if is_car else "Insert", vector, check_atg=not is_car)
    if not is_guide and not is_car and gene_info[1]:
        msgs.append(("info", gene_info[1]))
    if is_car and lib_name and lib_name != "Custom" and gene_info[1]:
        msgs.append(("info", gene_info[1]))

    # species checks
    if lib_name and lib_name != "Custom" and species not in gene_info[2]:
        offered = " and ".join(species_label(s).lower() for s in gene_info[2])
        msgs.append(("warn", "%s is listed in this library for the %s, not the %s. The veterinary "
                             "work behind it is in %s, so check that the target exists and is "
                             "expressed in the %s before going further."
                     % (lib_name, offered, label.lower(),
                        "those species" if len(gene_info[2]) > 1 else "that species",
                        label.lower())))
    if prom in PROMOTER_SPECIES and species not in PROMOTER_SPECIES[prom]:
        where = " and ".join(species_label(s).lower() for s in PROMOTER_SPECIES[prom])
        msgs.append(("warn", "The %s promoter has only been characterized in the %s. Confirm it is "
                             "active in %s cells before relying on it." % (prom, where, label.lower())))
    if prom in PROMOTER_NOTES:
        msgs.append(("info", PROMOTER_NOTES[prom]))
    # Say where the element was measured as well as what it is: a length in base pairs carries
    # no species or tissue, and almost every element here was characterized in something other
    # than a dog, a cat or a horse.
    measured = measurement_note(prom, species_adj(species))
    if measured:
        msgs.append(("info", measured))
    if cfg.wpre and cfg.wpre_short:
        msgs.append(("info", measurement_note("WPRE3", species_adj(species))))
    if prom in TUMOR_SELECTIVE and not is_guide:
        msgs.append(("info", "%s is a tumour-upregulated promoter, so expression is limited to cells "
                             "where it is active and is usually weaker than EF1a or CMV. Confirm "
                             "activity in your own cell model." % prom))
    if prom in TUMOR_SELECTIVE and not _has_native_selective(species):
        msgs.append(("warn", "No %s tumour-upregulated promoter has been characterized in the "
                             "published work, so this is a cross-species stand-in. Measure its "
                             "activity in %s tumour and normal cells before you trust the "
                             "selectivity." % (species_adj(species), species_adj(species))))
    if is_guide and gene in VIRAL_TARGETS:
        virus, lesion = VIRAL_TARGETS[gene]
        msgs.append(("info", "%s is a papillomavirus gene, and in %s the %s genome stays an "
                             "episome rather than integrating into horse DNA. A guide against it "
                             "therefore cuts viral sequence and not the host genome, which is the "
                             "cleanest selectivity available here. Confirm the episomal state in "
                             "your own lesions: the guide gives no protection if the virus has "
                             "integrated." % (gene, lesion, virus)))
    elif is_guide:
        msgs.append(("info", "Design the guide against the %s sequence: a guide taken from human or "
                             "mouse work will usually not match." % label.lower()))
    if is_car:
        msgs.append(("info", "Use %s orthologues for the hinge, costimulatory and CD3zeta domains "
                             "where you can. The first canine CAR used a murine anti-canine-CD20 "
                             "scFv joined to a human CD3zeta domain, which worked but leaves foreign "
                             "sequence in the construct." % label.lower()))
    if strat_key == "xeno":
        msgs.append(("info", SPECIES[species]["clinical_note"]))
        if vector != "plasmid":
            msgs.append(("warn", "Xenogeneic antigen vaccination reached the veterinary clinic as "
                                 "plasmid DNA given by electroporation, not as a virus. A viral "
                                 "vector will also raise a response against the capsid, which "
                                 "competes with the response you want."))

    # strategy checks
    if is_guide:
        if not target:
            msgs.append(("warn", "No target sequence supplied, so an N-filled placeholder is used."))
        else:
            if sgrna and len(target) != 20:
                msgs.append(("warn", "sgRNA protospacers are usually 20 nt (yours: %d)." % len(target)))
            if not sgrna and not 19 <= len(target) <= 25:
                msgs.append(("warn", "shRNA sense strands are usually 19 to 25 nt (yours: %d)." % len(target)))
            if "TTTT" in target:
                msgs.append(("error", "The target contains TTTT, which ends Pol III transcription early. "
                                      "Choose another site."))
            if not sgrna and not 30 <= gc_percent(target) <= 60:
                msgs.append(("warn", "Target GC content is %d%%. Most shRNA designs aim for 30 to 55%%."
                             % gc_percent(target)))
            if target[0] != "G":
                msgs.append(("info", "U6 transcribes best from a 5' G. Consider adding one to the 5' end."))
        if sgrna:
            msgs.append(("info", "This vector carries the sgRNA only. Pair it with Cas9 (SaCas9 fits AAV)."))
    if strat_key == "model":
        msgs.append(("info", "Research use only: oncogene expression for transformation assays and "
                             "cell-line work. This is not a therapeutic design."))
    if is_car:
        msgs.append(("info", "CAR domains use typical lengths and are written as N until you supply "
                             "verified sequences. Keep the scFv, hinge, costimulatory and CD3zeta "
                             "domains in frame."))
    if strat_key == "flag":
        msgs.append(("info", "This vector cannot tell a tumour cell from a normal one. Selectivity "
                             "comes from delivery and from the promoter, not from the payload."))
        msgs.append(("warn", "Test expression and immune killing in normal %s cells before trusting "
                             "the selectivity." % label.lower()))
    if p2a:
        msgs.append(("info", "P2A selected: keep the insert (and tag) in frame with P2A and the reporter."))

    # tumour-type guidance
    if tumor:
        entry = TUMORS[species][tumor]
        msgs.append(("info", "%s (%s): %s" % (entry["label"], label.lower(), entry["note"])))
        if entry["strategy"] != strat_key:
            msgs.append(("info", "The published work on %s points to the %s strategy with %s. You have "
                                 "chosen %s, which may still be right; the note above says what the "
                                 "evidence is."
                         % (entry["label"].lower(), STRATEGIES[entry["strategy"]]["name"].lower(),
                            entry["gene"], STRATEGIES[strat_key]["name"].lower())))

    # capacity
    limit_spec = cassette_limit(vector)
    if limit_spec:
        limit, limit_text = limit_spec
        cas = sum(f.length for f in feats if f.in_cassette)
        n = format(cas, ",")
        if vector == "aav":
            if cas > limit:
                msgs.append(("error", "Cassette between the ITRs is %s bp, above the %s AAV packaging "
                                      "limit." % (n, limit_text)))
            elif cas > 0.94 * limit:
                msgs.append(("warn", "Cassette between the ITRs is %s bp, close to the %s AAV limit."
                             % (n, limit_text)))
            else:
                msgs.append(("info", "Cassette between the ITRs: %s bp (limit %s)." % (n, limit_text)))
        elif vector == "cav2":
            if cas > limit:
                msgs.append(("error", "Cassette is %s bp, above the capacity of a CAV2 vector (%s)."
                             % (n, limit_text)))
            elif cas > 0.93 * limit:
                msgs.append(("warn", "Cassette is %s bp, close to the capacity of a CAV2 vector (%s)."
                             % (n, limit_text)))
            else:
                msgs.append(("info", "Cassette: %s bp (capacity %s)." % (n, limit_text)))
        else:
            if cas > limit:
                msgs.append(("warn", "Insert region between the LTRs is %s bp. Large inserts lower "
                                     "lentiviral titer." % n))
            else:
                msgs.append(("info", "Insert region between the LTRs: %s bp." % n))
        if vector == "lenti":
            msgs.append(("info", "Lentiviral vectors integrate. This design uses a self-inactivating "
                                 "(dU3) 3' LTR."))
        if vector == "aav":
            msgs.append(("info", SPECIES[species]["aav_note"]))
        if vector == "cav2":
            msgs.append(("warn", "Dogs are routinely vaccinated against canine adenovirus, so most "
                                 "patients already carry neutralizing antibodies to the CAV2 capsid. "
                                 "Titer the patient's serum before counting on systemic delivery; "
                                 "intratumoral delivery is less exposed."))
            msgs.append(("info", "CAV2 does not integrate, and its tropism differs from human "
                                 "adenovirus 5: CAV2 vectors transduce cells that are refractory to "
                                 "HAdV-5. The backbone element lengths here are approximations."))

    msgs.sort(key=lambda m: ("error", "warn", "info").index(m[0]))

    prefix = {"lenti": "pLV", "aav": "pAAV", "cav2": "pCAV2", "plasmid": "pEx"}[vector]
    tagpart = "-" + tag if tag != "none" else ""
    markpart = ""
    if marker != "none":
        markpart = "-%s-%s" % ({"P2A": "P2A", "IRES": "IRES"}.get(link, "PGK"), marker)
    lead = ("sg" if sgrna else "sh") if is_guide else ("CAR-" if is_car else "")
    short = re.sub(r"\s+", "_", re.sub(r"\s*\([^)]*\)", "", gene).strip())
    auto = "%s-%s-%s>%s%s%s%s" % (prefix, species, "U6" if is_guide else prom, lead, short,
                                  tagpart, markpart)
    return Design(cfg.name.strip() or auto, species, vector, strat_key, feats, seq, msgs, cfg.basis)
