# ACVD — Animal Cancer Gene Therapy Vector Designer

Design viral vectors for cancer gene therapy in **dogs, cats and horses**, check the insert, call
chromosome- and arm-level aneuploidy in the dog, cat or horse genome, rank prebuilt vector options,
and export GenBank, FASTA, SVG and text summaries.

Standard library only, Python 3.8+. No dependencies. A graphical window if tkinter is present, a
text wizard if it is not, and a full command line either way.

ACVD is the veterinary sibling of [CVD](https://github.com/DrigandMossa/CVD), the human cancer
vector designer. It is not CVD with the species label changed: dogs, cats and horses have
different karyotypes, different validated targets, different available vectors and different
regulators, and every one of those differences is in the code rather than in a footnote.

---

## What is species-specific, and why

This is the part worth reading before anything else, because it is the whole reason the program
exists separately.

| | Dog | Cat | Horse |
|---|---|---|---|
| Karyotype | 2n=78, **38 acrocentric autosomes** | 2n=38, **18 mostly bi-armed autosomes**, named A1–F2 | 2n=64, **31 autosomes: ECA1–13 bi-armed, ECA14–31 acrocentric** |
| Copy number is called per | **whole chromosome** (38 units) | **arm** (34 units) | **whole chromosome** (31 units), because the assembly gives no centromeres |
| Genome build | CanFam3.1 (`canFam3`) | Felis_catus_9.0 (`felCat9`) | EquCab3.0 (`equCab3`) |
| Vectors offered | lentivirus, AAV, **canine adenovirus 2**, plasmid | lentivirus, AAV, plasmid | lentivirus, AAV, plasmid |
| Tumour-upregulated promoters | cTERT, cSurvivin, cCXCR4, EEE | none characterized — hTERT stands in, with a warning | none characterized — hTERT stands in, with a warning |
| Strategies | 8, including **xenogeneic antigen vaccination** | 7, including **CAR** | 7, including xenogeneic vaccination; **no CAR** |
| Tumour types | 8 | 4 | 4 |
| The clinically travelled route | plasmid DNA by electroporation | peritumoral feline cytokine genes | **intratumoral IL-12 plasmid** |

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

**The horse is the mixed case, and ACVD says so rather than picking a side.** ECA1 to ECA13 are
bi-armed and ECA14 to ECA31 are acrocentric, so the horse is neither the dog nor the cat. But
EquCab3.0 annotates no centromere positions, so there are no coordinates to split the bi-armed
chromosomes on, and all 31 are scored whole. The report states both facts together — that 13 of
the 31 are bi-armed, and that the assembly is why they are not split — so a focal change on one
arm of ECA1 shows up as *partial* and is read for what it is instead of being mistaken for a
whole-chromosome event. The decision is made per chromosome rather than per species: supplying a
centromere for one horse chromosome moves it to arm scoring with no code change, which is what
the mixed-karyotype tests exercise.

**Xenogeneic antigen vaccination is offered for the dog and the horse**, because those are the
species where it has been taken into the clinic — and the horse result was a negative one, which
the tool says out loud: the xenogeneic antigens raised no detectable response in horses and the
cytokines did the work, so in a horse this is the second choice behind an IL-12 construct. It is
also the only strategy here whose default vector is a plasmid rather than a virus, because that is
how the veterinary work was actually done. **CAR is offered for the dog and the cat only**, because
there is no equine CAR work to point at.

**The horse has the one target in the program that is not host DNA.** Equine sarcoid is caused by
bovine papillomavirus 1 or 2 crossing the species barrier, and the viral genome persists as an
*episome* — it is not integrated into the horse genome. A guide against BPV-1 E5, E6 or E7, or
against EcPV2 E6/E7 in genital squamous cell carcinoma, therefore cuts viral sequence and not the
patient's chromosomes. That is the cleanest selectivity anywhere in this tool, and the design
check says so, together with the caveat that it buys nothing if the virus has integrated.

**The Grey locus is a trap, and ACVD flags it.** Greying in horses is an intronic 4.6 kb
duplication in *STX17* on ECA25 that also overexpresses the neighbouring *NR4A3*, and grey horses
have up to an 80% lifetime risk of melanoma. The duplication is **germline**: every cell of a grey
horse carries the extra copies. So a gain at ECA25 in a melanoma sample may simply be the horse's
genotype. Copy-number expansion of the duplication has been reported in melanoma tissue, so the
suggestion is still made — but with the instruction to compare the tumour against matched normal
skin from the same horse first, because a knockdown aimed at germline copy number is not selective
for the tumour.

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
python -m acvd --species horse --list

# a canine B-cell lymphoma CAR, the one antigen taken into dogs
python -m acvd --strategy car --gene CD20 --setting "ex vivo" --rank

# the licensed route for canine oral melanoma: a xenogeneic DNA vaccine
python -m acvd --tumor melanoma --strategy xeno --gene "Human tyrosinase" --vector plasmid

# a guide against the canine BRAF V595E allele in urothelial carcinoma
python -m acvd --tumor urothelial --strategy guide --gene BRAF --variant V595E \
  --target YOURPROTOSPACER

# copy number, any species
python -m acvd --example-cnv dog.tsv && python -m acvd --cnv dog.tsv --tumor urothelial
python -m acvd --species cat --example-cnv cat.tsv && python -m acvd --species cat --cnv cat.tsv
python -m acvd --species horse --example-cnv h.tsv && python -m acvd --species horse --cnv h.tsv

# feline oral squamous cell carcinoma, EGFR knockdown
python -m acvd --species cat --tumor oscc --strategy guide --gene EGFR --target YOURSENSESTRAND

# the equine route with clinical results: intratumoral IL-12 plasmid for grey-horse melanoma
python -m acvd --species horse --tumor melanoma --strategy cyt \
  --gene "IL-12 (single chain)" --vector plasmid

# equine sarcoid: a guide against a papillomavirus gene that never integrates into horse DNA
python -m acvd --species horse --tumor sarcoid --strategy guide --gene "BPV-1 E5" \
  --target YOURPROTOSPACER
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
| `rep` | Tumour suppressor replacement | all | EF1a | restore a lost suppressor |
| `sui` | Suicide gene and prodrug | all | cTERT / hTERT | kill the cells that express it |
| `cyt` | Immunostimulatory cytokine | all | EF1a | recruit immune cells locally |
| `xeno` | Xenogeneic tumour-antigen vaccination | **dog, horse** | CMV | break tolerance with a foreign antigen |
| `flag` | Immune flagging of tumour cells | all | cTERT / hTERT | mark cells for immune attack |
| `car` | CAR T-cell therapy | **dog, cat** | MND | engineer T cells outside the body |
| `guide` | Oncogene knockdown or editing | all | U6 (fixed) | shRNA or sgRNA |
| `model` | Cancer modelling (research use) | all | EF1a | transformation assays, cell lines |

### Tumour types

`--tumor KEY` sets the strategy and gene the published work on that tumour points to, prints what
that work is, and gives the copy-number analysis a signature to check the sample against.

**Dog:** `lymphoma`, `osteosarcoma`, `melanoma`, `mct`, `urothelial`, `mammary`, `hs`,
`hemangiosarcoma`.
**Cat:** `fiss`, `oscc`, `lymphoma`, `mammary`.
**Horse:** `melanoma`, `sarcoid`, `oscc`, `gscc`.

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
borrowed tumour-selective promoter in a species where none has been characterized, a viral vector
for a strategy that reached the clinic as plasmid DNA, and — for a guide against a papillomavirus
gene in a horse — the note that the target is an episome rather than host DNA.

---

## Copy-number analysis

```bash
python -m acvd --cnv segments.tsv                       # dog
python -m acvd --species cat --cnv segments.tsv         # cat
python -m acvd --species horse --cnv segments.tsv       # horse
```

Reads a segment file (TSV, CSV or whitespace separated; DNAcopy output works unmodified), calls
each karyotype unit, scores the sample, annotates the units that are known to matter in that
species, checks the pattern against the reported tumour signatures, and suggests designs.

Chromosome names are understood with or without a prefix: `13`, `chr13`, `CFA13` for the dog;
`A1`, `chrA1`, `FCA A1` for the cat; `25`, `chr25`, `ECA25` for the horse. A file for the wrong
species is refused with a message saying which naming each species uses, rather than silently
producing an empty analysis — a horse file read as a cat file is an error, not an empty result.

A unit is called gained or lost when at least 80% of its covered length changes in one direction,
and neutral when at most 20% does — the arm-level convention from human pan-cancer work, applied to
whichever unit the species' karyotype actually has.

`--example-cnv FILE` writes a synthetic file per species. None of them is patient data. The dog
example encodes the canine urothelial-carcinoma signature (gain of 13 and 36, loss of 19) together
with loss of 5 (TP53) and loss of 12 (the DLA class I region); the cat example encodes the feline
mammary-carcinoma prognostic signature. The dog example matches one tumour signature fully, two
partly and the rest not at all, which is an honest picture of how much a copy-number signature is
worth on its own.

**The horse example is thinner on purpose.** No equine tumour copy-number signature has been
established, so the only documented unit in the horse table is the ECA25 gain at the Grey locus;
the other two values in the example file are padding to exercise the pipeline and are labelled as
such in the code. The horse analysis is therefore honest about being a screen that will not point
you at a target the way the canine one can, and it says so in the report rather than implying a
precision the literature does not support.

`--design-from-cnv N` builds the vector for suggestion N, with the reasoning recorded in the
design's summary file.

### The score is counted in this karyotype's units

The familiar low / intermediate / high cuts of 2 and 9 come from human work, where 39 autosomal
arms are scorable. The three karyotypes here do not have 39 units: the dog has 38, the cat 34 and
the horse 31. Nine called changes out of 31 is a larger share of a karyotype than nine out of 39,
so the cuts are scaled to the karyotype actually being scored and the report says which cuts it
read the level against.

| Species | Scorable units | Low | Intermediate | High |
| --- | --- | --- | --- | --- |
| Human (the source of the cuts) | 39 | ≤ 2 | ≤ 9 | ≥ 10 |
| Dog | 38 | ≤ 2 | ≤ 9 | ≥ 10 |
| Cat | 34 | ≤ 2 | ≤ 8 | ≥ 9 |
| Horse | 31 | ≤ 2 | ≤ 7 | ≥ 8 |

`aneuploidy_level(score)` with no karyotype still uses the unscaled human cuts, because that is
what a bare score means. A raw score should still not be compared between species, and the report
says so.

### Two gates that fail closed

| Gate | What it blocks | What releases it |
| --- | --- | --- |
| The equine Grey locus | Every suggestion that targets STX17 or NR4A3 after a gain over ECA25 | `--grey "not grey"` **and** `--matched-normal` together |
| The feline gene table | The gene-directed suggestions for the cat | Nothing: the library has no feline gene table, and it says so instead of staying silent |

The Grey locus duplication in STX17 intron 6 is germline, so every grey horse carries extra copies
in every cell. A gain over ECA25 can therefore be the horse's own genotype rather than anything the
tumour did, and a knockdown aimed at the germline copy number is not selective for the tumour.
Until the horse is recorded as not grey *and* a matched normal from the same horse is analysed
alongside the tumour, the suggestions at that locus are withheld and the report prints what is
missing. The generic "gain carries an oncogene" rule is held behind the same gate, so it cannot
route around it.

The feline gate is the opposite case: there is nothing to unlock. Published feline copy-number work
reports regions rather than single driver genes, so this library has no feline gene table, and the
step that replaces a lost tumour suppressor or knocks down a gained oncogene contributes nothing at
all for the cat. That is printed under its own heading, because silence there would read as "no
driver gene is affected" when it means "there is no table to check".

### The missing equine centromere positions

EquCab3.0 annotates no centromere positions, so ECA1 to ECA13 are bi-armed in the karyotype but
scored whole here. No coordinate has been traced for this library and none is invented: an invented
position would split a chromosome at the wrong place and the arm calls would look authoritative
while being wrong. The mechanism is in place rather than missing — give a chromosome a centromere
position in `BUILDS` and it is scored as two arms with no other change.

**ECA11 is exempt in principle, not merely untraced.** Its centromere is satellite-free and its
CENP-A domain slides: at least seven distinct domains of roughly 80–160 kb have been mapped across
about 500 kb of the same locus, the positions are inherited as epialleles and can move within a
single generation, and no functionally homozygous individual was observed (Purgato et al. 2015,
PMID 25413176). In EquCab3.0 the locus that replaced the ancestral centromere is
chr11:27,592,872–28,352,430 (Communications Biology 2023, read here as PMC10514049; this library
has not traced that paper's author list or PMID, and says so rather than implying it has). One
number cannot stand for a position that differs between individuals, so ECA11 would stay whole even
if the other twelve were mapped.

---

## VCF input and healthy-versus-tumour comparison

```bash
python -m acvd --species dog --vcf patient.vcf.gz --normal-sample BLOOD --tumor-sample TUMOUR
python -m acvd --species dog --vcf tumour.vcf --normal-vcf blood.vcf
python -m acvd --species dog --vcf patient.vcf.gz --normal-sample BLOOD --tumor-sample TUMOUR --design-from-vcf 1
python -m acvd --species dog --cnv calls.vcf                    # DEL/DUP/CNV records as copy number
```

A VCF (plain or gzip) can hold both samples of one animal, or a tumour VCF can be paired with `--normal-vcf`.
Gene and protein change come from SnpEff `ANN`, VEP `CSQ`, ANNOVAR `refGene` fields or `GENEINFO`, so annotate the
file with a tool that knows your species' genome. This library has no gene coordinates for the dog, cat or
horse, so a variant with no annotation is counted and reported but cannot be placed in a gene.

Each site is sorted into **acquired** (in the tumour, and the healthy sample is confidently reference at
`--min-depth` reads or more, default 10), **inherited**, **inherited with heterozygosity lost in the tumour**, or
**tumour only** (the healthy sample has no call or too little depth, so nothing is claimed). With no healthy sample
nothing is called acquired.

The suggestions use the same species gene table as the copy-number analysis, so they differ by species:

- **Dog:** TP53, PTEN and CDKN2A (tumour suppressors) and MYC, KIT, BRAF (oncogenes) are read from the variants.
  A loss-of-function variant with lost heterozygosity in a tumour suppressor gives the strongest evidence for a
  replacement; an acquired protein-changing variant in an oncogene gives a knockdown with the protein change
  carried into the design.
- **Cat:** the library has no feline cancer-gene table, so the report lists the variants and gives no suggestion,
  and says so.
- **Horse:** the only horse genes in the table are the Grey-locus genes, whose role rests on copy number, so a
  point variant gives no suggestion.

Only small variants are compared. Results depend on the variant caller, tumour purity and depth, and every call
needs confirming before a design is used.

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

### The weights are printed, and can be changed

```bash
python -m acvd --strategy rep --gene TP53 --rank --weights safety=25,capacity=20
```

The weights are printed with every score rather than being left implicit, and `--weights` changes
any of them by name. Each criterion is still scored on its own rule and then rescaled onto the
weight in force, so changing a weight changes how much a criterion can move the total and nothing
else. The weights are deliberately not forced back to 100: forcing a total would mean silently
moving a weight you did not name, so the rule text states the total it comes to and the denominator
follows it — `Applicability 92 of 115`, not `of 100`.

### What is not ranked

| Vector | Status | Why |
| --- | --- | --- |
| Lentivirus, AAV | Ranked for every species | — |
| Canine adenovirus 2 | Ranked for the dog only | The library has no feline or equine equivalent |
| Plasmid | **Not ranked at all** | It has no packaging limit, so it cannot be compared on capacity |

An excluded vector has not scored badly; it has not been scored. That matters most for the
xenogeneic vaccine strategy, where the published canine work used a plasmid given by
electroporation: the top-ranked option there is the best fit among the *viral* vectors that were
ranked, not the route with the veterinary evidence behind it. The report says this in those words
rather than leaving the reader to notice the plasmid's absence.

### Canine adenovirus pays for its seroprevalence

Dogs are routinely vaccinated against canine adenovirus, so pre-existing capsid immunity is the
expected case rather than the exception. CAV2's safety score is therefore not given the benefit of
the doubt: it loses 3 of its 10 points until `--cav2-prescreen` (or the checkbox in the window)
declares that a serum neutralizing-antibody screen was actually done. Declaring it is a statement
that the screen happened, not a prediction that it came back negative, and a high titre still
argues against the vector whatever it scores here.

### Where each borrowed element was measured

A length in base pairs carries no species and no tissue. Almost every element in the catalogue was
characterized in something other than a dog, a cat or a horse, so each one records what it is,
where it comes from and where its behaviour has actually been measured, and the designer prints
that with the design. Two examples of why it matters:

- **WPRE3.** The figure this library quotes — the 247 bp short WPRE keeping about 83% of the full
  element's expression — is neuronal data (Choi et al. 2014, Mol Brain 7:17), and a tumour cell is
  not a neuron. Which species those neurons came from has not been traced here, and the catalogue
  says so instead of leaving it blank.
- **MND.** It is offered because it works in T cells, but it is a murine retroviral LTR measured in
  murine cells and human T cells. The canine CD20 CAR-T work is not evidence about this promoter in
  particular, and the note says that too.

Where an element *was* measured in the species — cTERT, cSurvivin, cCXCR4 and EEE in canine tumour
lines — the note says so, and adds that cultured lines are not a patient.

Every number in the explanation is generated from the ranking itself, so the text cannot drift from
the score. `--explain N` or `--explain all` prints why an option was suggested, what holds it back,
how it compares with every other option, and every modification that was applied or considered and
skipped. `--use-option N` builds it. `--export-options` writes all four files for every option.

---

## Command-line reference

```
--species dog|cat|horse              species (default: dog); decides genes, promoters, vectors, genome
--list                         the catalogue for the species, then exit
--tumor KEY                    tumour type: guidance, defaults and a copy-number signature
--vector lenti|aav|cav2|plasmid    cav2 is dog only
--strategy rep|sui|cyt|xeno|flag|car|guide|model    xeno is dog and horse; car is dog and cat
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
--vcf FILE                     VCF (plain or gzip) of small variants to compare
--normal-vcf FILE              separate VCF of the healthy sample
--normal-sample NAME           healthy sample column in --vcf
--tumor-sample NAME            tumour sample column in --vcf (--tumour-sample also works)
--vcf-filtered                 also read records that failed the caller's filter
--min-depth N                  reads needed to call the healthy sample reference (default 10)
--design-from-vcf [N]          build the vector for VCF suggestion N (default 1)
--example-cnv FILE             write a synthetic example for the species
--grey unknown|grey|not grey   horse only: needed with --matched-normal before a gain at the
                               Grey locus is read as a tumour change (default: unknown)
--matched-normal               matched normal from the same animal was analysed

--rank                         rank and write an options report
--explain N|all                why an option was suggested (implies --rank)
--use-option N                 build a ranked option (implies --rank)
--no-optimize                  rank the plain layouts
--export-options               write every option's files
--setting "in vivo"|"ex vivo"  used by the ranking
--weights NAME=N,...           change the ranking weights, e.g. safety=25,capacity=20
--cav2-prescreen               declare that CAV2 capsid antibodies were screened for

--gui / --wizard / --version
```

---

## What the library is, and what it is not

**Lengths are placeholders.** Every element without a built-in sequence is written as a run of N
and its length is a typical value, there so that the capacity arithmetic has something to work
with. Where a verified dog, cat or horse coding sequence was not to hand, the length is the
orthologue's ORF length. Two groups are explicitly approximate and say so in the output: the canine
tumour-upregulated promoters, whose published descriptions give a promoter region rather than one
canonical fragment, and the canine adenovirus backbone elements. **Paste the sequence you will
actually clone, from your own species, before trusting any size.**

**The gene lists differ because the evidence differs.** Far more has been published in the dog than
in the cat or the horse, and the feline and equine lists are shorter for that reason rather than by
oversight. A gene is listed for a species when there is veterinary work behind it, and the note says
what that work is. Use a canine gene in a feline design if you have a reason to, and ACVD will warn
rather than refuse.

**The feline gene-location table is empty on purpose, and the equine one has a single entry.**
Feline copy-number work reports regions rather than driver genes, so the feline guidance is keyed
to regions and says so, instead of inventing loci. For the horse, the Grey locus on ECA25 is the
one copy-number change with a documented mechanism, so it is the one entry — and it comes with the
warning that the duplication is germline.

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

In the United States a gene-therapy product for dogs, cats or horses falls to the **FDA Center for
Veterinary Medicine** as a new animal drug, or to the **USDA APHIS Center for Veterinary Biologics**
as a veterinary biologic, depending on the product. The two agencies run a joint
jurisdiction-determination process, so establish which one applies before any clinical work.
Outside the United States, ask your national veterinary medicines authority.

**One extra step applies to horses.** In the European Union a horse is a food-producing animal
unless it has been signed out of the food chain in its passport, which changes which substances may
lawfully be given to it at all. Check the passport before treating a horse. ACVD prints this with
the rest of the regulatory note.

This note is printed at the end of every design summary and every copy-number report, so it travels
with the file rather than staying in the README.

---

## Development

```bash
python -m unittest discover -v     # 457 tests, no dependencies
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
- **Equine melanoma and the Grey locus** — the intronic 4.6 kb duplication in STX17 on ECA25 that
  causes greying and overexpresses STX17 and the neighbouring NR4A3; copy-number expansion of the
  duplication in melanoma tissue from grey horses; and the lifetime melanoma risk in grey horses.
- **Equine IL-12 immunotherapy** — intratumoral plasmid DNA encoding IL-12, given by needle or
  needle-free injector into melanoma metastases in grey horses: human IL-12 first, then equine
  IL-12 with IL-18, with a systemic effect in the later work. This is also the study in which the
  xenogeneic antigens raised no detectable response, so the cytokines are credited with the result.
- **Equine sarcoid** — bovine papillomavirus 1 and 2 crossing the species barrier; the transforming
  activity of E5, E6 and E7; the viral genome persisting as a non-integrated episome; CRISPR/Cas9
  against E5, E6 and the long control region reducing viral load in sarcoid fibroblasts; siRNA
  against E7; and an influenza-vector immunotherapy against shuffled BPV1 E6 and E7 producing
  regression of uninjected as well as injected lesions.
- **Equine squamous cell carcinoma** — TP53 mutations in ocular carcinoma clustered in a pattern
  consistent with ultraviolet damage, and EcPV2 E6/E7 in genital carcinoma.
- **Karyotypes and genomes** — the canine karyotype of 38 acrocentric autosomes; the equine
  karyotype of 31 autosomes with ECA1–13 bi-armed and ECA14–31 acrocentric; CanFam3.1 chromosome
  lengths; Felis_catus_9.0 chromosome lengths and its annotated centromere gaps; EquCab3.0
  chromosome lengths, which carry no annotated centromere positions.
- **The ECA11 centromere** — Purgato S, Belloni E, Piras FM, et al. Centromere sliding on a
  mammalian chromosome. *Chromosoma* 2015;124(2):277–287, PMID 25413176: at least seven distinct
  CENP-A domains of roughly 80–160 kb across about 500 kb, inherited as epialleles, with no
  functionally homozygous individual observed. The EquCab3.0 coordinates of the locus that replaced
  the ancestral centromere, chr11:27,592,872–28,352,430, are from a 2023 *Communications Biology*
  paper read here as PMC10514049; this library has not traced its author list or PMID and does not
  pretend otherwise. **No EquCab3.0 centromere coordinate for ECA1–ECA13 has been traced for this
  library, and none is invented to fill the gap.**
- **Pre-existing antibodies** — anti-AAV neutralizing antibodies in pooled dog serum; the
  geographic variation in cats, where Swiss cats carried neutralizing antibodies and cats in the
  northeastern United States carried binding antibodies with no neutralizing activity; and horses,
  where every serum sample tested carried neutralizing antibodies to AAV5 with little or none to
  the other serotypes, a result repeated in equine joint tissue.
- **Regulation** — the USDA APHIS CVB / FDA CVM jurisdiction-determination process for animal
  biological products.

The WPRE figures and the SV40-versus-bGH comparison are from Choi et al. 2014, Mol Brain 7:17, as
in CVD; they are neuron data in an AAV context, so other tissues may differ. Which species those
neurons came from has not been traced here. Every element in the catalogue carries the same kind of
note — what it is, where it comes from and where its behaviour was measured — and where this library
has no source for a measurement it says "not traced here" rather than leaving the field blank,
because the two are not the same thing.
