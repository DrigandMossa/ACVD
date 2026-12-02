"""Animal Cancer Gene Therapy Vector Designer: dogs, cats and horses.

Design viral vectors (lentivirus, AAV, canine adenovirus 2 or plain plasmid) around
cancer-relevant inserts for dogs, cats and horses, check the insert sequence, call
chromosome- and arm-level aneuploidy from copy-number segments in the dog, cat or horse
genome, and export GenBank, FASTA, SVG and text summaries.  Standard library only
(Python 3.8+).

Every choice is species-aware: the gene library, the promoters, the vectors that are
available, the genome build and the way aneuploidy is called all change with the species,
because the three differ in karyotype, in the targets that have been validated, and in the
reagents that exist.  The dog has a virus of its own and an all-acrocentric karyotype; the
cat is bi-armed and scored per arm; the horse is the mixed karyotype, and its one target
that is not host DNA at all is a papillomavirus episome.

Research design tool.  Library elements use typical lengths and are written as runs of N
until verified sequences are supplied.  Producing virus requires institutional biosafety
approval.  Treating a patient requires animal-care committee approval and owner consent,
and a commercial product requires GMP manufacturing, preclinical safety data and
regulatory authorization (in the United States, from FDA CVM or USDA APHIS CVB).

    python -m acvd                          open the graphical window
    python -m acvd --wizard                 answer text prompts instead
    python -m acvd --list                   show species, strategies, genes and parts
    python -m acvd --species horse --list   the same catalogue for horses
    python -m acvd --cnv segments.tsv       aneuploidy analysis and design suggestions
    python -m acvd --rank ...               ranked, prebuilt vector options for an insert

See README.md for the full option reference.
"""

from .version import __version__

__all__ = ["__version__"]
