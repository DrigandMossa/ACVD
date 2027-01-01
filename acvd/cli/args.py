"""Argument parsing, the parts catalogue listing, and Config construction."""

import argparse
import os
from typing import Optional

from ..model import Config
from ..parts.elements import (CAPACITY, COSTIM, HINGES, LINKS, MARKERS, POLYA, PROMOTER_SPECIES,
                              PROMOTERS, RESISTANCE, TAGS, VECTOR_LABELS)
from ..parts.genome import BUILDS, GREY_STATES, n_units
from ..parts.species import SPECIES, SPECIES_ORDER, default_build, species_label, vectors_for
from ..parts.strategies import STRATEGIES, default_promoter, genes_for, strategies_for
from ..parts.tumors import TUMORS
from ..ranking.tables import CAV2_NO_SCREEN_PENALTY, CRITERION_KEYS
from ..version import __version__


def read_seq_arg(value: Optional[str]) -> str:
    """A path to a text/FASTA file, or the sequence itself."""
    if not value:
        return ""
    if os.path.isfile(value):
        with open(value, "r", encoding="utf-8", errors="replace") as fh:
            return fh.read()
    return value


def print_catalog(species: str = "dog") -> None:
    label = species_label(species)
    print("Species:      %s (%s)" % (label, SPECIES[species]["latin"]))
    print("Karyotype:    %s" % SPECIES[species]["karyotype"])
    for build in BUILDS[species]:
        print("Genome:       %s, %d scorable units%s"
              % (BUILDS[species][build]["label"], n_units(species, build),
                 "  [default]" if build == default_build(species) else ""))
    print("Vectors:      " + ", ".join("%s (%s)" % (v, VECTOR_LABELS[v])
                                       for v in vectors_for(species)))
    for vector in vectors_for(species):
        if vector in CAPACITY:
            print("                %-8s capacity %s" % (vector, CAPACITY[vector][1]))
    print("\nTumour types (--tumor):")
    for key, entry in TUMORS[species].items():
        sig = ", ".join("%s %s" % (u, d) for u, d in entry["signature"]) or "none reported"
        print("  %-14s %s\n                 points to: %s with %s\n                 signature: %s"
              % (key, entry["label"], STRATEGIES[entry["strategy"]]["name"].lower(), entry["gene"],
                 sig))
    print("\nStrategies and their genes for the %s:" % label.lower())
    for key in strategies_for(species):
        v = STRATEGIES[key]
        print("  %-6s %s\n         genes: %s\n         default promoter: %s\n         %s"
              % (key, v["name"], ", ".join(genes_for(key, species)),
                 default_promoter(key, species) or "U6 (fixed)", v["tip"]))
    promoters = [p for p in PROMOTERS
                 if p not in PROMOTER_SPECIES or species in PROMOTER_SPECIES[p]]
    print("Promoters: %s" % ", ".join(promoters))
    hidden = [p for p in PROMOTERS if p not in promoters]
    if hidden:
        print("  (not offered for the %s: %s)" % (label.lower(), ", ".join(hidden)))
    for name, opts in (("Markers", MARKERS), ("Linkers", LINKS), ("Tags", TAGS),
                       ("PolyA", POLYA), ("Bacterial selection", RESISTANCE),
                       ("CAR hinges", HINGES), ("CAR costimulatory", COSTIM)):
        print("%s: %s" % (name, ", ".join(opts)))


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="acvd",
        description="Animal cancer gene therapy viral vector designer for dogs, cats and horses.",
        epilog="Run with no arguments to open the graphical window. Use --list, or "
               "--species horse --list, to see what is available for a species.")
    p.add_argument("--species", default="dog", help="dog, cat or horse (default: dog). Decides the "
                                                    "genes, promoters, vectors and genome build on "
                                                    "offer")
    p.add_argument("--gui", action="store_true", help="open the graphical window (the default with "
                                                      "no arguments)")
    p.add_argument("--wizard", action="store_true", help="answer text prompts instead of using the "
                                                         "window")
    p.add_argument("--list", action="store_true", help="list the catalogue for the species, then exit")
    p.add_argument("--vector", default="lenti", help="lenti, aav, plasmid, or cav2 for the dog "
                                                     "(default: lenti)")
    p.add_argument("--strategy", default="rep", help="rep, sui, cyt, flag, guide, model, xeno for "
                                                     "the dog and horse, or car for the dog and "
                                                     "cat (default: rep)")
    p.add_argument("--tumor", default="", help="tumour type, for the species-specific guidance and "
                                               "its reported copy-number signature (see --list)")
    p.add_argument("--gene", default="", help="gene or antigen name (library entry or any custom name)")
    p.add_argument("--variant", default="", help="variant label, for example V595E")
    p.add_argument("--seq", default="", help="insert ORF (or CAR scFv) as a file path or a sequence")
    p.add_argument("--promoter", help="promoter (default depends on strategy and species)")
    p.add_argument("--marker", help="reporter or selection marker (default depends on strategy)")
    p.add_argument("--link", default="P2A", help="how the marker is linked: P2A, IRES or "
                                                 "'separate PGK promoter'")
    p.add_argument("--tag", default="none", help="C-terminal tag")
    p.add_argument("--polya", help="polyadenylation signal: bGH, SV40 or none")
    p.add_argument("--resistance", default="AmpR", help="bacterial selection: AmpR or KanR")
    p.add_argument("--no-wpre", action="store_true", help="leave out WPRE")
    p.add_argument("--wpre", action="store_true", help="force WPRE on (default: on except for "
                                                       "plasmid and CAV2)")
    p.add_argument("--no-kozak", action="store_true", help="leave out the Kozak sequence")
    p.add_argument("--hinge", default="CD8a hinge/TM", help="CAR hinge/transmembrane domain")
    p.add_argument("--costim", default="4-1BB", help="CAR costimulatory domain: 4-1BB, CD28 or none")
    p.add_argument("--guide-type", default="shRNA", help="shRNA or sgRNA (guide strategy)")
    p.add_argument("--target", default="", help="shRNA sense strand or sgRNA protospacer (no PAM), "
                                                "or a file path")
    p.add_argument("--override", action="append", default=[], metavar="ID=SEQ",
                   help="replace a placeholder element with a verified sequence or file (repeatable)")
    p.add_argument("--cnv", metavar="FILE", help="copy-number segment file to analyze for aneuploidy")
    p.add_argument("--build", default="", help="genome build of the segment file (default: the "
                                               "species' own build)")
    p.add_argument("--cnv-type", default="auto", help="value column: auto, cn (copy number) or log2")
    p.add_argument("--sample", help="sample name, when the segment file holds more than one")
    p.add_argument("--ploidy", type=float, help="baseline copy number for copy-number input "
                                                "(default: genome median)")
    p.add_argument("--gain-threshold", type=float, default=0.2, help="log2 ratio for a gain "
                                                                     "(default: 0.2)")
    p.add_argument("--loss-threshold", type=float, default=-0.2, help="log2 ratio for a loss "
                                                                      "(default: -0.2)")
    p.add_argument("--no-center", action="store_true", help="do not centre log2 ratios on their median")
    p.add_argument("--grey", default="unknown", choices=list(GREY_STATES),
                   help="horse only: whether the horse is grey. The Grey locus on ECA25 is a "
                        "germline duplication, so a gain there is withheld as a target until "
                        "this and --matched-normal are both given (default: unknown)")
    p.add_argument("--matched-normal", action="store_true",
                   help="matched normal tissue from the same animal was analysed alongside the "
                        "tumour; required before a gain at the equine Grey locus is read as a "
                        "tumour change")
    p.add_argument("--design-from-cnv", type=int, nargs="?", const=1, metavar="N",
                   help="after the analysis, build the vector for suggestion N (default 1)")
    p.add_argument("--example-cnv", metavar="FILE", help="write a synthetic example segment file for "
                                                         "the species and exit")
    p.add_argument("--vcf", metavar="FILE",
                   help="VCF file (plain or .gz) to compare: a two-sample VCF with a healthy and a tumour sample, "
                        "or a tumour-only VCF. Annotate it with SnpEff, VEP or ANNOVAR so variants map to genes. "
                        "The species decides which genes are checked")
    p.add_argument("--normal-vcf", metavar="FILE", help="healthy-sample VCF from the same animal, when it is a separate file")
    p.add_argument("--normal-sample", help="name of the healthy sample column in the VCF")
    p.add_argument("--tumor-sample", "--tumour-sample", dest="tumor_sample", help="name of the tumour sample column in the VCF")
    p.add_argument("--vcf-filtered", action="store_true", help="also use sites that did not PASS the caller's filters")
    p.add_argument("--min-depth", type=int, default=10,
                   help="reads needed in the healthy sample to call a variant absent there (default: 10)")
    p.add_argument("--design-from-vcf", type=int, nargs="?", const=1, metavar="N",
                   help="after the VCF comparison, build the vector for suggestion N (default 1)")
    p.add_argument("--rank", action="store_true",
                   help="generate and rank vector options for the insert, print the ranking and "
                        "write an options report")
    p.add_argument("--explain", metavar="N|all",
                   help="print why ranked option N (or all) was suggested and how it compares; "
                        "implies --rank")
    p.add_argument("--use-option", type=int, metavar="N",
                   help="build the vector for ranked option N; implies --rank")
    p.add_argument("--no-optimize", action="store_true",
                   help="rank the plain layouts without the suggested modifications")
    p.add_argument("--export-options", action="store_true",
                   help="with --rank, also write every prebuilt option (GenBank, FASTA, map, "
                        "summary) to its own folder")
    p.add_argument("--short-wpre", action="store_true",
                   help="use the 247 bp short WPRE instead of the 589 bp WPRE (saves space in AAV)")
    p.add_argument("--setting", default="",
                   help="delivery setting used for ranking: 'in vivo' or 'ex vivo' "
                        "(default: not specified)")
    p.add_argument("--weights", default="", metavar="NAME=N,...",
                   help="change the ranking weights, for example safety=25,capacity=20. "
                        "Criteria: %s. Each criterion is still scored on its own rule and then "
                        "rescaled onto the weight you set" % ", ".join(CRITERION_KEYS))
    p.add_argument("--cav2-prescreen", action="store_true",
                   help="declare that serum neutralizing antibodies to the canine adenovirus "
                        "capsid were screened for this patient. Without it canine adenovirus "
                        "loses %d of its 10 safety points, because most dogs are vaccinated "
                        "against it" % CAV2_NO_SCREEN_PENALTY)
    p.add_argument("--name", default="", help="vector name (default: generated)")
    p.add_argument("--out", default=".", help="output folder (default: current folder)")
    p.add_argument("--strict", action="store_true", help="exit with status 1 if any design check "
                                                         "reports an error")
    p.add_argument("--version", action="version", version="%(prog)s " + __version__)
    return p


def resolve_species(value: str) -> str:
    for key in SPECIES_ORDER:
        if key == value.strip().lower() or SPECIES[key]["label"].lower() == value.strip().lower():
            return key
    raise ValueError("Unknown species %r. Choose from: %s" % (value, ", ".join(SPECIES_ORDER)))


def config_from_args(a: argparse.Namespace) -> Config:
    overrides = {}
    for item in a.override:
        if "=" not in item:
            raise ValueError("--override needs ID=SEQUENCE, got %r" % item)
        key, val = item.split("=", 1)
        overrides[key.strip()] = read_seq_arg(val.strip())
    wpre = True if a.wpre else (False if a.no_wpre else None)
    return Config(species=resolve_species(a.species), vector=a.vector, strategy=a.strategy,
                  tumor=a.tumor, gene=a.gene, variant=a.variant,
                  sequence=read_seq_arg(a.seq), promoter=a.promoter, marker=a.marker, link=a.link,
                  tag=a.tag, polya=a.polya, resistance=a.resistance, wpre=wpre,
                  wpre_short=a.short_wpre, kozak=not a.no_kozak,
                  hinge=a.hinge, costim=a.costim, guide_type=a.guide_type,
                  target=read_seq_arg(a.target), name=a.name, overrides=overrides)
