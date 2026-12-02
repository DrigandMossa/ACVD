# ACVD — Animal Cancer Gene Therapy Vector Designer

Design viral vectors for cancer gene therapy in **dogs and cats**, check the insert, call
chromosome-level aneuploidy in the dog or cat genome, rank prebuilt vector options, and export
GenBank, FASTA, SVG and text summaries.

Standard library only, Python 3.8+. No dependencies. A graphical window if tkinter is present, a
text wizard if it is not, and a full command line either way.

ACVD is the veterinary sibling of [CVD](https://github.com/DrigandMossa/CVD), the human cancer
vector designer. It is not CVD with the species label changed: dogs and cats have different
karyotypes, different validated targets, different available vectors and different regulators, and
every one of those differences is in the code rather than in a footnote.

---

## What is species-specific, and why

This is the part worth reading before anything else, because it is the whole reason the program
exists separately.

| | Dog | Cat |
|---|---|---|
| Karyotype | 2n=78, **38 acrocentric autosomes** | 2n=38, **18 mostly bi-armed autosomes**, named A1–F2 |
| Copy number is called per | **whole chromosome** (38 units) | **arm** (34 units) |
| Genome build | CanFam3.1 (`canFam3`) | Felis_catus_9.0 (`felCat9`) |
| Vectors offered | lentivirus, AAV, **canine adenovirus 2**, plasmid | lentivirus, AAV, plasmid |
| Tumour-upregulated promoters | cTERT, cSurvivin, cCXCR4, EEE | none characterized — hTERT stands in, with a warning |
| Strategies | 8, including **xenogeneic antigen vaccination** | 7 |
| Tumour types | 8 | 4 |

**The dog has no short arms.** Every canine autosome is acrocentric, so there is nothing to call a
p arm and nothing to score on one. ACVD therefore calls copy number per whole chromosome in the
dog, which is also how the canine literature reports it — "gain of CFA13", "loss of CFA19" — rather
than pretending to an arm-level resolution the karyotype does not have.

**The cat does have arms**, and ACVD uses the centromere positions annotated in the felCat9
assembly itself to split them. F1 and F2 carry their centromere at the very start of the assembly,
so they have no scorable short arm and only their q arms are counted: 18 × 2 − 2 = 34 units.

**Canine adenovirus 2 is a real option in a dog and has no feline equivalent**, so it is in the
dog's vector list, in the ranking, and carries its own warning: dogs are routinely vaccinated
against canine adenovirus, so most patients already have neutralizing antibodies to the capsid.

**Xenogeneic antigen vaccination is offered for the dog only**, because that is the only species
where it has been taken into the clinic. It is also the only strategy here whose default vector is
a plasmid rather than a virus, because that is how the veterinary work was actually done.

Switching species in the window rebuilds the vector list, the strategy list, the gene list, the
promoter list, the tumour list and the genome. Nothing carries over that should not.

---

## Install

```bash
git clone https://github.com/DrigandMossa/ACVD.git
cd ACVD
python -m acvd                 # opens the window
```

Or install the console script:

```bash
pip install .
acvd --list
```

The window needs tkinter, which ships with the python.org installers for Windows and macOS. On
Debian/Ubuntu: `sudo apt install python3-tk`. Without it every command-line mode still works and
`python -m acvd` falls back to the text wizard.

Prebuilt single-file executables for Windows, Linux and macOS are attached to each tagged release.

---

## Quick start

```bash
# what is available for each species
python -m acvd --list
python -m acvd --species cat --list

# a canine B-cell lymphoma CAR, the one antigen taken into dogs
python -m acvd --strategy car --gene CD20 --setting "ex vivo" --rank

# the licensed route for canine oral melanoma: a xenogeneic DNA vaccine
python -m acvd --tumor melanoma --strategy xeno --gene "Human tyrosinase" --vector plasmid

# a guide against the canine BRAF V595E allele in urothelial carcinoma
python -m acvd --tumor urothelial --strategy guide --gene BRAF --variant V595E \
  --target YOURPROTOSPACER

# copy number, either species
python -m acvd --example-cnv dog.tsv && python -m acvd --cnv dog.tsv --tumor urothelial
python -m acvd --species cat --example-cnv cat.tsv && python -m acvd --species cat --cnv cat.tsv

# feline oral squamous cell carcinoma, EGFR knockdown
python -m acvd --species cat --tumor oscc --strategy guide --gene EGFR --target YOURSENSESTRAND
```

Every run writes four files: `.gb` (GenBank), `.fasta`, `.svg` (a circular map) and `.txt` (a
summary with every design check and the regulatory note).

---

## The designer

Pick a species, a tumour type (optional), a strategy, a gene and a vector; ACVD lays out the
elements, assembles the sequence, and runs the checks.

### Strategies

| Key | Name | Species | Default promoter | What it is for |
|---|---|---|---|---|
| `rep` | Tumour suppressor replacement | both | EF1a | restore a lost suppressor |
| `sui` | Suicide gene and prodrug | both | cTERT / hTERT | kill the cells that express it |
| `cyt` | Immunostimulatory cytokine | both | EF1a | recruit immune cells locally |
| `xeno` | Xenogeneic tumour-antigen vaccination | **dog** | CMV | break tolerance with a foreign antigen |
| `flag` | Immune flagging of tumour cells | both | cTERT / hTERT | mark cells for immune attack |
| `car` | CAR T-cell therapy | both | MND | engineer T cells outside the body |
| `guide` | Oncogene knockdown or editing | both | U6 (fixed) | shRNA or sgRNA |
| `model` | Cancer modelling (research use) | both | EF1a | transformation assays, cell lines |

### Tumour types

`--tumor KEY` sets the strategy and gene the published work on that tumour points to, prints what
that work is, and gives the copy-number analysis a signature to check the sample against.

**Dog:** `lymphoma`, `osteosarcoma`, `melanoma`, `mct`, `urothelial`, `mammary`, `hs`,
`hemangiosarcoma`.
**Cat:** `fiss`, `oscc`, `lymphoma`, `mammary`.

A tumour type is a starting point, not a constraint: choose a different strategy and ACVD says what
the evidence was and builds what you asked for.

### Vectors and capacity

| Vector | Capacity modelled | Note |
|---|---|---|
| Lentivirus | ~8 kb between the LTRs | integrates; self-inactivating dU3 LTR; the canine CAR-T vector |
| AAV | ~4.7 kb between the ITRs | mostly episomal; pre-existing antibodies differ by species and region |
| Canine adenovirus 2 | ~7 kb with E1 deleted *(approximate)* | dog only; non-integrating; most dogs are already immune |
| Plasmid | no packaging limit | the route the veterinary vaccines actually use |

The plasmid is deliberately absent from the ranking: with no packaging limit there is no capacity
to score it on. It is still the right answer for a large antigen — the CSPG4 ORF is ~7 kb, too big
for AAV and awkward for lentivirus, which is part of why the veterinary CSPG4 vaccines are plasmid
DNA. ACVD says so when nothing fits.

### Design checks

Reading frame and internal stops, start codon, trailing stop, GC content, restriction sites,
cryptic polyadenylation signals (which matter in a lentiviral genome and much less in a DNA
vector), guide length and GC, the TTTT that ends Pol III transcription early, packaging capacity,
and the species checks: a canine gene in a feline design, a canine promoter in a feline design, a
viral vector for a strategy that reached the clinic as plasmid DNA.

---

## Copy-number analysis

```bash
python -m acvd --cnv segments.tsv                       # dog
python -m acvd --species cat --cnv segments.tsv         # cat
```

Reads a segment file (TSV, CSV or whitespace separated; DNAcopy output works unmodified), calls
each karyotype unit, scores the sample, annotates the units that are known to matter in that
species, checks the pattern against the reported tumour signatures, and suggests designs.

Chromosome names are understood with or without a prefix: `13`, `chr13`, `CFA13` for the dog;
`A1`, `chrA1`, `FCA A1` for the cat. A file for the wrong species is refused with a message saying
which naming each species uses, rather than silently producing an empty analysis.

A unit is called gained or lost when at least 80% of its covered length changes in one direction,
and neutral when at most 20% does — the arm-level convention from human pan-cancer work, applied to
whichever unit the species' karyotype actually has.

`--example-cnv FILE` writes a synthetic file per species. Neither is patient data. The dog example
encodes the canine urothelial-carcinoma signature (gain of 13 and 36, loss of 19) together with
loss of 5 (TP53) and loss of 12 (the DLA class I region); the cat example encodes the feline
mammary-carcinoma prognostic signature. The dog example matches one tumour signature fully, two
partly and the rest not at all, which is an honest picture of how much a copy-number signature is
worth on its own.

`--design-from-cnv N` builds the vector for suggestion N, with the reasoning recorded in the
design's summary file.

---

## Ranked vector options

```bash
python -m acvd --strategy rep --gene TP53 --setting "in vivo" --rank --explain all
```

Builds every candidate (each ranked vector × each layout the strategy offers), modifies each as far
as the part library allows, scores the modified vector out of 100, and ranks them:

- packaging capacity 30
- therapeutic setting 25 (in vivo / ex vivo / unspecified)
- expression pattern 20
- insert vs vector genome 15
- vector safety profile 10

Options that exceed capacity score 0 and rank below everything that fits, closest fit first.

Every number in the explanation is generated from the ranking itself, so the text cannot drift from
the score. `--explain N` or `--explain all` prints why an option was suggested, what holds it back,
how it compares with every other option, and every modification that was applied or considered and
skipped. `--use-option N` builds it. `--export-options` writes all four files for every option.

---

## Command-line reference

```
--species dog|cat              species (default: dog); decides genes, promoters, vectors, genome
--list                         the catalogue for the species, then exit
--tumor KEY                    tumour type: guidance, defaults and a copy-number signature
--vector lenti|aav|cav2|plasmid    cav2 is dog only
--strategy rep|sui|cyt|xeno|flag|car|guide|model    xeno is dog only
--gene NAME                    library entry or any custom name
--variant LABEL                for example V595E
--seq FILE|SEQUENCE            insert ORF, or CAR scFv
--target FILE|SEQUENCE         shRNA sense strand or sgRNA protospacer (no PAM)
--guide-type shRNA|sgRNA
--promoter / --marker / --link / --tag / --polya / --resistance
--wpre / --no-wpre / --short-wpre / --no-kozak
--hinge / --costim             CAR domains
--override ID=SEQ              replace a placeholder element (repeatable)
--name NAME                    vector name (default: generated)
--out FOLDER                   output folder (default: current)
--strict                       exit 1 if any design check reports an error

--cnv FILE                     copy-number segment file
--build NAME                   genome build (default: the species' own)
--cnv-type auto|cn|log2        value column
--sample NAME                  when the file holds more than one
--ploidy N                     baseline copy number (default: genome median)
--gain-threshold / --loss-threshold / --no-center
--design-from-cnv N            build the vector for suggestion N
--example-cnv FILE             write a synthetic example for the species

--rank                         rank and write an options report
--explain N|all                why an option was suggested (implies --rank)
--use-option N                 build a ranked option (implies --rank)
--no-optimize                  rank the plain layouts
--export-options               write every option's files
--setting "in vivo"|"ex vivo"  used by the ranking

--gui / --wizard / --version
```

---

## What the library is, and what it is not

**Lengths are placeholders.** Every element without a built-in sequence is written as a run of N
and its length is a typical value, there so that the capacity arithmetic has something to work
with. Where a verified dog or cat coding sequence was not to hand, the length is the orthologue's
ORF length. Two groups are explicitly approximate and say so in the output: the canine
tumour-upregulated promoters, whose published descriptions give a promoter region rather than one
canonical fragment, and the canine adenovirus backbone elements. **Paste the sequence you will
actually clone, from your own species, before trusting any size.**

**The gene lists differ because the evidence differs.** Far more has been published in the dog than
in the cat, and the feline list is shorter for that reason rather than by oversight. A gene is
listed for a species when there is veterinary work behind it, and the note says what that work is.
Use a canine gene in a feline design if you have a reason to, and ACVD will warn rather than refuse.

**The feline gene-location table is empty on purpose.** Feline copy-number work reports regions
rather than driver genes, so the feline guidance is keyed to regions and says so, instead of
inventing loci.

**A copy-number signature is weak evidence.** Gain of CFA13 is the most common recurrent change
across canine cancers, so by itself it points at almost everything. The report says this next to
the matches.

**The vector cannot sense aneuploidy, and it cannot tell a tumour cell from a normal one.**
Selectivity comes from delivery and from the promoter. Test expression and killing in normal cells
of the same species before trusting it.

---

## Biosafety and regulation

Research design tool. Producing virus requires institutional biosafety approval. Treating a patient
also requires animal-care committee approval and informed owner consent, and a marketed product
requires GMP manufacturing, preclinical safety data and regulatory authorization.

In the United States a gene-therapy product for dogs or cats falls to the **FDA Center for
Veterinary Medicine** as a new animal drug, or to the **USDA APHIS Center for Veterinary Biologics**
as a veterinary biologic, depending on the product. The two agencies run a joint
jurisdiction-determination process, so establish which one applies before any clinical work.
Outside the United States, ask your national veterinary medicines authority.

This note is printed at the end of every design summary and every copy-number report, so it travels
with the file rather than staying in the README.

---

## Development

```bash
python -m unittest discover -v     # 389 tests, no dependencies
pytest -q                          # same tests, nicer output
python -m compileall -q acvd
pyinstaller acvd.spec              # single-file executable
```

The test suite includes a data-integrity pass (`tests/test_species.py`) that checks the parts
library against itself: every strategy gene exists, every tumour points at a strategy its species
has, every annotated gene sits on a chromosome the genome contains, every signature names a real
unit, every ranked vector has capacity, setting and safety entries. A typo in the data fails the
build rather than reaching a design.

Layering: `parts` is pure data and imports nothing else; `design` and `cnv` sit on `parts`;
`ranking` sits on `design`; `cli` and `gui` sit on everything and are imported by nothing.

---

## Sources

The species facts, targets and copy-number signatures come from the published veterinary
literature. The main threads:

- **Canine CD20 CAR-T** — feasibility and safety of RNA-electroporated anti-canine-CD20 CAR T cells
  in dogs with B-cell malignancies; the later lentivirally transduced second-generation construct
  in spontaneous diffuse large B-cell lymphoma; a documented case of cytokine release syndrome; and
  tandem CD19/CD20 constructs built because canine B-cell lymphoma co-expresses both antigens
  heterogeneously.
- **Xenogeneic DNA vaccination** — human CSPG4 and human/dog chimeric CSPG4 DNA vaccines in canine
  oral malignant melanoma and osteosarcoma, and CSPG4 as an oncoantigen.
- **Canine BRAF V595E** — the mutation orthologous to human V600E in roughly 80–85% of canine
  urothelial carcinomas, on CFA16, and its copy-number signature (gain of CFA13 and CFA36, loss of
  CFA19).
- **Canine mast cell tumour** — KIT exon 11 internal tandem duplications in 13–50% of tumours, and
  the distinct copy-number profile of KIT-mutant tumours (loss of CFA5, gain on CFA38 over MDM4).
- **Canine copy number** — gain of CFA13 as the most common recurrent change across canine cancers;
  CFA31 gain and CFA14 loss in lymphoma; CDKN2A/B on CFA11 and PTEN on CFA26 in histiocytic
  sarcoma and mammary carcinoma; distal CFA20 gain in osteosarcoma and haemangiosarcoma.
- **Canine tumour-upregulated promoters** — a comparison of cTERT, cSurvivin, cCXCR4 and the
  adenoviral E2F-enhanced E1a promoter across canine tumours, and the characterization of the
  canine TERT promoter.
- **Feline injection-site sarcoma** — non-viral feline GM-CSF, IL-2 and interferon gamma around the
  tumour bed; adenoviral feline IL-12 with hyperthermia; p53 mutations in the sarcoma tissue.
- **Feline oral squamous cell carcinoma** — EGFR expression in the carcinoma and not the stroma,
  cetuximab and gefitinib activity in feline lines, RNA interference against EGFR, and CD147 and
  CK2 alpha as further targets.
- **Feline mammary carcinoma** — the prognostic copy-number changes (loss over B1 1–23 Mb, gain
  over B4 1–29 Mb, gain over F2 64–82 Mb) and molecular subtype as the better outcome predictor.
- **Karyotypes and genomes** — the canine karyotype of 38 acrocentric autosomes; CanFam3.1
  chromosome lengths; Felis_catus_9.0 chromosome lengths and its annotated centromere gaps.
- **Pre-existing antibodies** — anti-AAV neutralizing antibodies in pooled dog serum; the
  geographic variation in cats, where Swiss cats carried neutralizing antibodies and cats in the
  northeastern United States carried binding antibodies with no neutralizing activity.
- **Regulation** — the USDA APHIS CVB / FDA CVM jurisdiction-determination process for animal
  biological products.

The WPRE figures and the SV40-versus-bGH comparison are from Choi et al. 2014, Mol Brain 7:17, as
in CVD; they are neuron data in an AAV context, so other tissues may differ.
