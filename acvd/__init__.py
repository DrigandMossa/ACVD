"""Animal Cancer Gene Therapy Vector Designer: dogs and cats.

Design viral vectors (lentivirus, AAV, canine adenovirus 2 or plain plasmid) around
cancer-relevant inserts for dogs and cats, check the insert sequence, call chromosome-level
aneuploidy from copy-number segments in the dog or cat genome, and export GenBank, FASTA,
SVG and text summaries.  Standard library only (Python 3.8+).

Every choice is species-aware: the gene library, the promoters, the vectors that are
available, the genome build and the way aneuploidy is called all change when you switch
between dog and cat, because the two species differ in karyotype, in the targets that have
been validated, and in the reagents that exist.

Research design tool.  Library elements use typical lengths and are written as runs of N
until verified sequences are supplied.  Producing virus requires institutional biosafety
approval.  Treating a patient requires animal-care committee approval and owner consent,
and a commercial product requires GMP manufacturing, preclinical safety data and
regulatory authorization (in the United States, from FDA CVM or USDA APHIS CVB).

    python -m acvd                          open the graphical window
    python -m acvd --wizard                 answer text prompts instead
    python -m acvd --list                   show species, strategies, genes and parts
    python -m acvd --species cat --list     the same catalogue for cats
    python -m acvd --cnv segments.tsv       aneuploidy analysis and design suggestions
    python -m acvd --rank ...               ranked, prebuilt vector options for an insert

See README.md for the full option reference.
"""

from .version import __version__

__all__ = ["__version__"]
