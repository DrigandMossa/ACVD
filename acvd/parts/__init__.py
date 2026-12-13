"""Static parts library: species, element catalogue, genes, strategies, tumours, genomes.

Pure data.  Nothing in this package imports from the rest of acvd, so it can be read or
edited without pulling in the designer, the aneuploidy analysis or the GUI.
"""

from .elements import (BUILT_IN_IDS, CAPACITY, COSTIM, HINGES, KINDS, LINKS, MARKERS, P2A_SEQ, POLYA,
                       PROMOTER_NOTES, PROMOTER_SPECIES, PROMOTERS, RESISTANCE,
                       SGRNA_SCAFFOLD, SHRNA_LOOP, TAGS, TUMOR_SELECTIVE, VECTOR_LABELS,
                       MEASURED_IN, MEASURED_SPECIES, VECTORS, WPRE_SHORT_LEN,
                       measurement_note)
from .enzymes import RESTRICTION_SITES
from .genes import GENES, VIRAL_TARGETS, gene_entry, genes_for as genes_of_species
from .genome import (BI_ARMED, BUILDS, EXAMPLE_PARTIAL, EXAMPLE_UNIT_VALUES, UNIT_GENES,
                     UNIT_NOTES, builds_for, centromere, chrom_order, is_split, n_units,
                     unit_mode, unit_span, units, units_of)
from .species import (BIOSAFETY, LABELS, REGULATORY, SPECIES, SPECIES_ORDER, default_build,
                      species_adj, species_label, vectors_for)
from .strategies import (STRATEGIES, default_gene, default_promoter, genes_for,
                         strategies_for)
from .tumors import TUMORS, signature, tumor_label, tumors_for

__all__ = ["BIOSAFETY", "BI_ARMED", "BUILDS", "BUILT_IN_IDS", "CAPACITY", "COSTIM", "EXAMPLE_PARTIAL",
           "EXAMPLE_UNIT_VALUES", "GENES", "HINGES", "KINDS", "LABELS", "LINKS", "MARKERS",
           "P2A_SEQ", "POLYA", "PROMOTERS", "PROMOTER_NOTES", "PROMOTER_SPECIES",
           "REGULATORY", "RESISTANCE", "RESTRICTION_SITES", "SGRNA_SCAFFOLD", "SHRNA_LOOP",
           "SPECIES", "SPECIES_ORDER", "STRATEGIES", "TAGS", "TUMORS", "TUMOR_SELECTIVE",
           "UNIT_GENES", "UNIT_NOTES", "VECTORS", "VECTOR_LABELS", "VIRAL_TARGETS",
           "MEASURED_IN", "MEASURED_SPECIES", "WPRE_SHORT_LEN", "measurement_note",
           "builds_for", "centromere", "chrom_order", "default_build", "default_gene",
           "default_promoter",
           "gene_entry", "genes_for", "genes_of_species", "is_split", "n_units", "signature",
           "species_adj", "species_label", "strategies_for", "tumor_label", "tumors_for",
           "unit_mode", "unit_span", "units", "units_of", "vectors_for"]
