"""Interactive text prompts, used with --wizard or when no window can be opened."""

from typing import List, Tuple

from ..model import Config
from ..parts.elements import (COSTIM, HINGES, LINKS, MARKERS, PROMOTER_SPECIES, PROMOTERS, TAGS)
from ..parts.species import SPECIES, SPECIES_ORDER, species_label, vectors_for
from ..parts.strategies import STRATEGIES, default_promoter, genes_for, strategies_for
from ..parts.tumors import TUMORS
from ..version import __version__
from .args import read_seq_arg


def _choose(label: str, options: List[str], default: str) -> str:
    print("\n%s" % label)
    for i, o in enumerate(options, 1):
        print("  %2d) %s%s" % (i, o, "   [default]" if o == default else ""))
    while True:
        raw = input("Choose 1-%d or type a name (Enter for default): " % len(options)).strip()
        if not raw:
            return default
        if raw.isdigit() and 1 <= int(raw) <= len(options):
            return options[int(raw) - 1]
        for o in options:
            if o.lower() == raw.lower():
                return o
        print("Not an option, try again.")


def wizard() -> Tuple[Config, str]:
    print("Animal Cancer Gene Therapy Vector Designer %s" % __version__)
    print("Answer the prompts, or press Enter to accept a default.")
    cfg = Config()

    labels = ["%s (%s)" % (SPECIES[k]["label"], SPECIES[k]["latin"]) for k in SPECIES_ORDER]
    chosen = _choose("Species", labels, labels[0])
    cfg.species = SPECIES_ORDER[labels.index(chosen)]
    species = cfg.species
    print("\n" + SPECIES[species]["karyotype_note"])

    tumor_keys = ["(not specified)"] + list(TUMORS[species])
    tumor_labels = ["(not specified)"] + [TUMORS[species][k]["label"] for k in TUMORS[species]]
    picked = _choose("Tumour type (sets a starting point and shows what is published)",
                     tumor_labels, tumor_labels[0])
    index = tumor_labels.index(picked)
    cfg.tumor = "" if index == 0 else tumor_keys[index]
    if cfg.tumor:
        entry = TUMORS[species][cfg.tumor]
        print("\n" + entry["note"])
        cfg.strategy, cfg.gene, cfg.variant = entry["strategy"], entry["gene"], entry["variant"]

    cfg.vector = _choose("Vector type", vectors_for(species), "lenti")
    keys = strategies_for(species)
    strat_labels = ["%s: %s" % (k, STRATEGIES[k]["name"]) for k in keys]
    default_label = strat_labels[keys.index(cfg.strategy)] if cfg.strategy in keys else strat_labels[0]
    chosen = _choose("Therapeutic strategy", strat_labels, default_label)
    cfg.strategy = keys[strat_labels.index(chosen)]
    S = STRATEGIES[cfg.strategy]
    print("\n" + S["tip"])
    offered = genes_for(cfg.strategy, species)
    cfg.gene = _choose("Gene", offered, cfg.gene if cfg.gene in offered else offered[0])
    if cfg.gene == "Custom":
        cfg.gene = input("Gene name: ").strip() or "Custom"
    if cfg.strategy == "guide":
        cfg.guide_type = _choose("Guide type", ["shRNA", "sgRNA"], "shRNA")
        cfg.target = read_seq_arg(input("\nTarget sequence (or file path; Enter for a "
                                        "placeholder): ").strip())
    else:
        cfg.variant = input("\nVariant label, for example V595E (Enter to skip): ").strip() \
            or cfg.variant
        cfg.sequence = read_seq_arg(input("Insert sequence or FASTA file path (Enter for a "
                                          "placeholder): ").strip())
        if cfg.strategy == "car":
            cfg.hinge = _choose("CAR hinge/transmembrane", list(HINGES), "CD8a hinge/TM")
            cfg.costim = _choose("Costimulatory domain", list(COSTIM), "4-1BB")
        else:
            cfg.tag = _choose("C-terminal tag", list(TAGS), "none")
    if cfg.strategy != "guide":
        promoters = [p for p in PROMOTERS
                     if p not in PROMOTER_SPECIES or species in PROMOTER_SPECIES[p]]
        cfg.promoter = _choose("Promoter", promoters, default_promoter(cfg.strategy, species))
    else:
        cfg.promoter = None
    cfg.marker = _choose("Reporter / selection marker", list(MARKERS), S["marker"])
    if cfg.marker != "none" and cfg.strategy != "guide":
        cfg.link = _choose("Marker linked by", list(LINKS), "P2A")
    cfg.name = input("\nVector name (Enter for a generated name): ").strip()
    out = input("Output folder (Enter for the current folder): ").strip() or "."
    print("\nDesigning for the %s." % species_label(species).lower())
    return cfg, out
