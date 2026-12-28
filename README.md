<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/logo-lockup-dark.png">
    <img src="docs/images/logo-lockup.png" alt="imm-tools" width="380">
  </picture>
</p>

IMGT numbering and standard chain IDs for whole TCR–pMHC complexes. Not just the TCR: the MHC class I and II domains of any species, β2m and the peptide are numbered too, so the same residue number means the same structural position in every structure.

Command-line tools in the style of [pdb-tools](https://github.com/haddocking/pdb-tools)
(PDB or mmCIF in, stdout out, chainable with pipes), plus a Python interface.

[![PyPI version](https://img.shields.io/pypi/v/imm-pdb-tools.svg)](https://pypi.org/project/imm-pdb-tools/)
[![PyPI downloads](https://img.shields.io/pypi/dm/imm-pdb-tools.svg)](https://pypi.org/project/imm-pdb-tools/)
[![Python versions](https://img.shields.io/pypi/pyversions/imm-pdb-tools.svg)](https://pypi.org/project/imm-pdb-tools/)
[![tests](https://github.com/X-lab-3D/imm-tools/actions/workflows/tests.yml/badge.svg)](https://github.com/X-lab-3D/imm-tools/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/github/1447974860.svg)](https://doi.org/10.5281/zenodo.25567674)
[![License](https://img.shields.io/pypi/l/imm-pdb-tools.svg)](LICENSE)

## What is it for?

Every PDB entry, and every docking or prediction model, names its chains and numbers its
residues its own way. Chain A is the MHC in one file and the TCR α chain in the next; the
same CDR3β loop of the same TCR is 93–107 in one file and 92–100 in another. imm-tools gives
all of them one layout:

![Chain IDs and CDR3β numbering of four structures, before and after imm-tools](docs/images/before_after.png)

*Before: chain IDs and CDR3β residue numbers as deposited (1AO7, 3QDG, 2CKB) or as written
by a docking program (unbound 2C TCR from 1TCR placed on 2CKB, residues numbered from 1).
After: the same files after `imm_complex -1 | imm_rechain | imm_tcrnum | imm_mhcnum | imm_pepnum`.*

That makes everyday tasks one-liners instead of per-structure scripts:

* **Evaluate docking and prediction models.** Models are built from unbound structures and
  do not match the bound reference's chains or numbering. Standardise both, and residues
  pair up by chain and number, so L-RMSD, I-RMSD, fnat and DockQ need no alignment step –
  even when the two differ in missing residues or where the numbering starts
  ([examples/docking_rmsd.py](examples/docking_rmsd.py)).
* **Select the same region in any structure.** `select cdr3b, chain B and resi 105-117` in
  PyMOL works on every complex; so do the groove helices (`chain M and resi 50-92`)
  ([examples/pymol_regions.py](examples/pymol_regions.py)).
* **Compare and pool many structures.** Contacts, conformations or features by IMGT
  position across complexes, alleles and species
  ([examples/contact_map.py](examples/contact_map.py)).
* **Prepare datasets** (e.g. for machine learning): one complex per file, the same chain
  order and numbering, a table of chain types, genes and alleles
  ([examples/batch.sh](examples/batch.sh)).

### Try it before you install it

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/X-lab-3D/imm-tools/blob/main/examples/try_imm_tools.ipynb)

Every tool, run on a real structure, in your browser. Nothing to install, no account needed
– the notebook does `pip install` for you and fetches a PDB entry to work on.

## What it covers

| tool | what it does |
|---|---|
| `imm_annotate` | each chain's type, complex, species, closest gene / allele and domain ranges (TSV) |
| `imm_seq` | chain sequences (FASTA) with their type |
| `imm_complex` | pick one TCR–pMHC complex out of a multi-copy file |
| `imm_rechain` | rename chains to the standard layout (A, B, M, N, 2, P), configurable |
| `imm_tcrnum` | IMGT-number the TCR (V domain; `-const` also the constant domain) |
| `imm_mhcnum` | IMGT-number the MHC chains and β2m (G and C-like domains, fixed domain offsets), any species |
| `imm_pepnum` | number the peptide 1…n |
| `imm_split` | write TCR, pMHC, MHC and peptide as separate files |
| `imm_cdr` | print or select the CDRs |
| `imm_check` | sanity-check the numbering (conserved Cys/Trp/Phe anchors, MHC numbering confidence, chain breaks) |
| `imm_setup` | check that the ANARCI backend used for TCR chains works |

Chains recognised: TCR α / β / γ / δ, MHC class I heavy chain, MHC class II α / β, β2m,
peptide (a protein chain of ≤ 30 residues without a domain), and antibody heavy / κ / λ.
All except antibodies are numbered. Antibody chains are recognised (`imm_seq`,
`imm_annotate`) but not yet numbered or paired; the tools are built so that this can be
added – contributions welcome; [CONTRIBUTING.md](CONTRIBUTING.md) explains how, with a
step-by-step guide for antibodies.

### imm-tools, ANARCI and ANARCII

[ANARCI](https://github.com/oxpig/ANARCI) and its successor
[ANARCII](https://github.com/oxpig/ANARCII) number antibody and TCR **variable domains**:
given a sequence, they tell you which residue is IMGT position 27, 104, … imm-tools uses
ANARCI for exactly that step. What imm-tools adds is everything else needed to make
TCR–pMHC **structure files** consistent:

| | ANARCI / ANARCII | imm-tools |
|---|---|---|
| works on | sequences (ANARCII can also read them from structure files) | PDB and mmCIF files, written back renumbered with everything else kept (sequences too, in Python) |
| TCR variable domain | ✓ | ✓ (via ANARCI) |
| TCR constant domain | – | ✓ |
| MHC class I and II, β2m, any species | – | ✓ |
| peptide | – | numbered 1…n |
| antibodies | ✓ | recognised, not numbered yet |
| finds complexes, standard chain IDs, splits, checks | – | ✓ |

In short: to number receptor sequences (e.g. from repertoire sequencing), use ANARCI or
ANARCII; to make TCR–pMHC structures comparable, use imm-tools.

## Install

Or don't: [try it in Colab first](https://colab.research.google.com/github/X-lab-3D/imm-tools/blob/main/examples/try_imm_tools.ipynb), nothing to install.

```bash
pip install imm-pdb-tools
```

(The package is `imm-pdb-tools` on PyPI because `imm-tools` was too close to an existing
project name; it installs the `imm_*` commands and the `immtools` Python package.)

or from a clone:

```bash
git clone https://github.com/X-lab-3D/imm-tools.git
cd imm-tools
pip install -e .
```

This installs everything, including pdb-tools and ANARCI. If pip refuses with
"externally-managed-environment" (e.g. Homebrew Python), install into a conda or virtual
environment, or use `pipx install --include-deps git+https://github.com/X-lab-3D/imm-tools.git`.

Or try it first in Google Colab, without installing anything: [open the notebook](https://colab.research.google.com/github/X-lab-3D/imm-tools/blob/main/examples/try_imm_tools.ipynb).

## A quick tour

Each tool does one thing. Get a structure – 5BRZ: an affinity-enhanced TCR, engineered for
cancer therapy, bound to HLA-A*01 with a MAGE-A3 peptide – and try them one by one:

```bash
curl -o 5brz.pdb https://files.rcsb.org/download/5BRZ.pdb
```

**What is in the file?**

```bash
imm_annotate 5brz.pdb
```
```
chain  type       species       gene_allele                                  identity     closest_common_allele    common_differences
A      MHC_I      Homo sapiens  HLA-A*01:01 / HLA-A*01:04 / ...              100.0
B      B2M        Homo sapiens  Beta-2-microglobulin [UniProt P61769] / ...  99.0
C      peptide
D      TCR_alpha  Homo sapiens  TRAV21*01 / TRAJ28*01                        93.5 / 78.6  TRAV21*01 / TRAJ28*01    K1A,L55Y,I56V,Q57R,S58P,S59Y
E      TCR_beta   Homo sapiens  TRBV5-1*01 / TRBJ2-7*01                      97.9 / 92.3  TRBV5-1*01 / TRBJ2-7*01  none
```

The main columns: **gene_allele** is the closest gene or allele (MHC: by the peptide-binding
region; TCR: V / J germline genes), with its **identity** in %. For human TCRs,
**closest_common_allele** is the closest allele among those common in the population, and
**common_differences** how the chain differs from it – for this engineered TCR, the
affinity-enhancing mutations around CDR2α (IMGT 55–59) and a change at the N-terminus. The
full output also has file, complex, length, common_identity, common_source and domain
columns; it is tab-separated and opens in any spreadsheet.

**Sequences**

```bash
imm_seq -tcr 5brz.pdb > tcr.fasta        # >5brz:D|TCR_alpha|human, 123 bits ...
```

**Standard chain IDs** – TCR α A, TCR β B, MHC M, β2m 2, peptide P:

```bash
imm_rechain 5brz.pdb > 5brz_std.pdb
```
```
tcra: D -> A
tcrb: E -> B
mhc: A -> M
b2m: B -> 2
pep: C -> P
```

**IMGT numbering** – of the TCR (`-const`: constant domains too), the MHC and β2m, and the
peptide (1…n). Each tool numbers its own chains and leaves the others alone:

```bash
imm_tcrnum 5brz_std.pdb > 5brz_tcr.pdb
imm_mhcnum 5brz_tcr.pdb > 5brz_tcr_mhc.pdb
imm_pepnum 5brz_tcr_mhc.pdb > 5brz_imgt.pdb
```
```
chain A: TCR_alpha (human, 123 bits)
chain B: TCR_beta (human, 137 bits)
chain M: MHC_I (G_ALPHA1 152 bits, G_ALPHA2 146 bits, C_ALPHA3 154 bits)
chain 2: B2M (C_B2M 154 bits)
chain P: peptide, 9 residues numbered 1-9
```

**CDRs** – a table, or the loops as a PDB file (`imm_cdr -cdr3 5brz_imgt.pdb > cdr3.pdb`):

```bash
imm_cdr 5brz_imgt.pdb
```
```
chain  type       cdr   residues  length  sequence
A      TCR_alpha  CDR1  27-38     6       DSAIYN
A      TCR_alpha  CDR2  56-65     7       VRPYQRE
A      TCR_alpha  CDR3  105-117   13      AVRPGGAGPFFVV
B      TCR_beta   CDR1  27-38     5       SGHRS
B      TCR_beta   CDR2  56-65     6       YFSETQ
B      TCR_beta   CDR3  105-117   11      ASSFNMATGQY
```

**Check the numbering** (shortened)

```bash
imm_check 5brz_imgt.pdb
```
```
chain  type       check       status  detail
M      MHC_I      numbering   OK      275/275 residues as IMGT (100.0%)
M      MHC_I      anchors     OK      C1011 C1074 C2023 W2041 C2104
M      MHC_I      confidence  OK      lowest domain score G_ALPHA2 146 bits
A      TCR_alpha  anchors     OK      C23 W41 C104 F118
B      TCR_beta   breaks      OK      no chain breaks
```

**Split into parts**

```bash
imm_split 5brz_imgt.pdb       # 5brz_imgt_TCR.pdb, _pMHC.pdb, _MHC.pdb, _peptide.pdb
```

**Several complexes in one file?** Many entries hold two or more copies. List them and keep one:

```bash
imm_complex -1 2ckb.pdb > 2ckb_1.pdb
```
```
complex 1: tcra=A tcrb=B mhc=H b2m=L pep=P
complex 2: tcra=C tcrb=D mhc=I b2m=M pep=Q
```

## Putting it together

Every tool reads a file or the output of the previous one, so the steps above chain with
pipes into one line, with no intermediate files:

```bash
imm_complex -1 5brz.pdb | imm_rechain | imm_tcrnum | imm_mhcnum | imm_pepnum > 5brz_imgt.pdb
```

They mix with [pdb-tools](https://github.com/haddocking/pdb-tools) the same way, e.g.
`... | imm_pepnum | pdb_delhetatm > clean.pdb`. In Python it is one call:
`immtools.renumber(immtools.rechain("5brz.pdb"), out="5brz_imgt.pdb")`. For a whole folder,
a CDR3 table, contact maps, docking RMSDs and PyMOL colouring, see [examples/](examples/).

## Python

```python
import immtools

n = immtools.number_mhc("GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEY...")
n.chain_type                  # 'MHC_I'
n.labels[:3]                  # ['1', '2', '3']
n.domains                     # [('G_ALPHA1', 0, 88, 150.7), ('G_ALPHA2', 90, 175, 142.8), ...]
immtools.number_tcr(seq, constant=True)   # .genes: species, V / J genes

immtools.annotate("3qdg.pdb")              # list of dicts, as imm_annotate
immtools.complexes("1d9k.pdb")             # [{'mhc': 'C', 'mhcb': 'D', 'pep': 'P', ...}, ...]
immtools.cdrs("3qdg.pdb")                  # chain, cdr, residues, sequence
immtools.check("3qdg_imgt.pdb")            # list of dicts, as imm_check

text = immtools.renumber("3qdg.cif", out="3qdg_imgt.cif", constant=True)
text = immtools.rechain(immtools.select_complex("1d9k.pdb", 2), out="1d9k_2.pdb")

model = immtools.structure(text)           # Biopython model, for your own analyses
model["D"][104].get_resname()              # 'CYS': the conserved Cys at IMGT 104
```

Structures can be a file path (PDB or mmCIF), an open file or the file content as a
string; functions that change a structure return the new content and write it to `out` if
given. These functions (`help(immtools)`) are the stable interface; modules whose names start
with an underscore are internal.

## Reference

### Complexes and chain layout

`imm_complex`, `imm_rechain`, `imm_split` and `imm_annotate` group chains into complexes by
type and contacts (CA–CA ≤ 8 Å): MHC heavy chain (or class II α) → β2m (or class II β) → the
peptide touching the groove → the TCR α/β pair docked on that pMHC. TCRs are
docked after all pMHCs are built, by contacts with the **peptide** first and with
the MHC second, so that in crystals with several copies a TCR packed against a
neighbouring copy's MHC (2AK4) is not taken for that MHC's own TCR. TCRs without pMHC and lone
MHC chains form complexes of their own.

Standard layout (`imm_rechain`): A TCR α (or γ), B TCR β (or δ), M MHC class I heavy chain /
class II α, N MHC class II β, 2 β2m, P peptide. β2m gets a digit so that H and L stay free for
antibody heavy and light chains, and because lower-case IDs are matched case-insensitively by
some viewers (PyMOL selections by default).

Prefer other chain IDs? Name them by role; the numbering is the same:

```bash
imm_rechain -mhc:A,b2m:B,pep:C,tcra:D,tcrb:E 1ao7.pdb > 1ao7_std.pdb
```

### Numbering

**TCR** (`imm_tcrnum`): IMGT numbering of the V domain by ANARCI. Without `-const`, residues after
the V domain continue after the highest IMGT number. With `-const`, the constant domain gets
IMGT C-LIKE numbering + 1000 (1001–1128; TRAC, TRBC, TRGC, TRDC; profile HMMs built from
IMGT/DomainDisplay, all species), residues after it 2001, 2002, …. Residues before the V
domain: 0, −1, … . A second V domain in the same chain (single-chain constructs) gets +1000.
Note: IMGT/3Dstructure-DB files number the TRAC constant domain 2001–2128; here every constant
domain is 1001–1128.

**MHC** (`imm_mhcnum`): IMGT unique numbering (G-DOMAIN 1–92, C-LIKE 1–128, IMGT insertion
codes such as 49A, 61A, 72A, 84A/85A) plus 1000 × the domain's place in the chain:

| chain | domain 1 | domain 2 | domain 3 |
|---|---|---|---|
| class I heavy chain | α1 1–92 | α2 1001–1092 | α3 2001–2128 |
| β2-microglobulin | 1–128 | | |
| class II α | α1 1–92 | α2 1001–1128 | |
| class II β | β1 1–92 | β2 1001–1128 | |

Residues before the first domain: 0, −1, …; after the last one: the next thousand. Chain
breaks are found from the coordinates, so missing loops do not shift the numbering.

MHC numbering uses two sets of profile HMMs with IMGT labels: a **broad** set covering all
jawed-vertebrate lineages (fish, amphibians, reptiles, birds, mammals) and a **mammal-focused**
set. Every domain is searched with both and numbered by the set that matches it best (higher
HMMER bit score); `imm_check` lists the residues the two sets number differently, which are
the least certain ones. The models (`immtools/models/mhc_broad`, `mhc_mammal`) were trained on
MHC sequences from IPD-IMGT/HLA, IPD-MHC and UniProt, with IMGT structures and AlphaFold DB
models as references; a description of the method will follow in a publication. The model
version is in `immtools/models/MODELS_VERSION.json`.

![The alpha1 helix of MHC class I from five species, IMGT-numbered](docs/images/alpha1_species.png)

*`imm_mhcnum` on MHC class I of five species: the same IMGT position is the same place in the
structure (chicken and carp have an insertion, 54A; position 65 is residue 63–65 of the
sequences). Bars: how many of 10 TCR–pMHC complexes touch each position
([examples/contact_map.py](examples/contact_map.py)); 65, 66, 69, 72 and 73 are the classic
TCR contacts. Made with [docs/make_figures.py](docs/make_figures.py).*

**Peptide** (`imm_pepnum`): 1…n.

### Which models numbered it

The numbering an MHC chain gets is tied to the model set that produced it, not only to the
version of the code: a later set, built from more sequences, can move a column across the
match-state threshold and shift every position after it in that domain. So the version
travels with the result. `imm_mhcnum` writes it into the file it produces —

```
REMARK 999 imm-tools 0.5.0 imm_mhcnum: IMGT numbering, MHC model set 2026.11
```

— as a comment line after `data_` in mmCIF, and `imm_annotate` reports it in the
`mhc_models` column for every chain the MHC models numbered. In Python:

```python
import immtools
immtools.models_version()      # '2026.11'
immtools.__version__           # '0.5.0'
```

Quote both when you publish numbered coordinates or compare results between studies.

### Annotation

`imm_annotate` columns: file, chain, type, complex, length, species, gene_allele,
identity, closest_common_allele, common_identity, common_differences, common_source, domains,
mhc_models.

* TCR: species and V / J germline genes from ANARCI, with the V and J identity.
* TCR, closest **common** allele: among the alleles of the V and J gene with a population
  frequency of at least 5% in an allele-frequency source, the closest one, its identity over
  the germline-encoded positions (V: IMGT 1–104, J: 118–128; the CDR3 junction is left out),
  the differences from it, e.g. `S57N` = germline Ser at IMGT 57, Asn in this chain, and the
  source used. This gives a widely carried reference for protein-level comparisons: the
  closest germline can be a rare allele, and in engineered TCRs the differences are the
  mutations (5BRZ, an affinity-enhanced TCR: `L55Y,I56V,Q57R,S58P,S59Y` around CDR2α).
* MHC: the closest allele / gene by the peptide-binding region (class I α1+α2, class II α1
  or β1; β2m: whole domain) among ~57,000 distinct regions from IPD-IMGT/HLA, IPD-MHC and
  UniProt, with % identity over that region. Alleles that share the region are listed
  together ("+N" more), so the 2-field allele is only resolved where the peptide-binding
  region differs.
* domains: `name:first-last` residue, in the numbering of the input file.

**Allele-frequency sources.** Choose one with `imm_annotate -freq:<source>[/<population>]`
(Python: `immtools.annotate(path, freq="...")`; `immtools.allele_sources()` lists them):

| source | species | populations | based on |
|---|---|---|---|
| `vdjonline` (default) | human | `all` | VDJ.online gene library: TCR repertoires of 134 donors, **predominantly of European descent** (about 210–260 haplotypes per gene); Mikelov et al., [*Ultrasensitive allele inference from immune repertoire sequencing data with MiXCR*](https://pmc.ncbi.nlm.nih.gov/articles/PMC11694755/), *Genome Res.* 34, 2293–2303 (2024) |

Frequencies from one cohort describe that cohort: a European cohort can miss alleles that
are common elsewhere. Covered are human TRAV, TRBV, TRAJ, TRBJ and TRDV1; for TRG, the
other TRD genes and other species the columns stay empty. More sources can be added without
code changes (CONTRIBUTING.md, "Adding an allele-frequency source").

### Options

Each tool prints its help with `-h`. Options follow pdb-tools: one option, written
`-<value>`:

| tool | option |
|---|---|
| `imm_annotate` | `-A,B` chains (default: all); `-freq:<source>[/<population>]` allele-frequency source; both: `-A,B,freq:vdjonline` |
| `imm_mhcnum`, `imm_pepnum`, `imm_check` | `-A,B` chains (default: all) |
| `imm_seq` | `-tcr`, `-mhc`, `-pep` or chains |
| `imm_complex` | `-2` complex number (default 1); all complexes are listed on stderr |
| `imm_rechain` | your own chain IDs, e.g. `-mhc:A,b2m:B,pep:C,tcra:D,tcrb:E` (roles tcra, tcrb, mhc, mhcb, b2m, pep) |
| `imm_tcrnum` | `-const`, chains, or `-const:D,E` |
| `imm_split` | parts `-tcr,pmhc,mhc,pep` (default: all) |
| `imm_cdr` | none (table) or `-cdr1`, `-cdr3`, `-a3,b3`, … (PDB selection) |

### What the tools change in a file

The numbering tools change only the residue number and insertion code columns of ATOM /
HETATM / ANISOU / TER records, `imm_rechain` only the chain column; the residue references in
HELIX, SHEET, SSBOND, LINK and CISPEP records follow, so viewers such as PyMOL that read them
still show the right secondary structure. All other lines and columns are kept (SEQRES and
other header records are not updated). Waters and ligands keep their numbers unless they
collide with a new residue number (then they move after the chain's last residue). With
several models, the first model is analysed and the result applied to all. Files with bare
`TER` lines break some pdb-tools; `pdb_tidy` fixes them.

**PDB and mmCIF.** Every tool reads both (the format is recognised from the content) and
writes the same format as its input. mmCIF is needed for large entries (more than 99,999
atoms, or chain IDs longer than one character), which have no PDB-format file. In mmCIF
files the author fields change (`auth_asym_id`, `auth_seq_id`, `pdbx_PDB_ins_code`, and the
same fields in `struct_conf`, `struct_sheet_range`, `struct_conn`, `struct_mon_prot_cis`,
`pdbx_poly_seq_scheme`); `label_*` fields and all other categories are kept. The pdb-tools
commands (`pdb_*`) are PDB-only.

## How accurate is it? Please help test

Share of residues numbered as in the reference (IMGT/3Dstructure-DB unless noted):

| chains | test set | agreement |
|---|---|---|
| MHC class I | human and mouse structures¹ | 100 % |
| β2m | human and mouse structures¹ | 100 % |
| MHC class II α | human and mouse structures¹ | 99.96 % |
| MHC class II β | human and mouse structures¹ | 99.74 % |
| MHC, other species (chicken, macaque, pig, …) | structures, species held out | 98.5–100 % |
| MHC class I, grass carp | structures, species held out | 93.6 % |
| MHC, birds, reptiles, amphibians | AlphaFold models², lineage held out | 94–99 % |
| MHC class I / class II β, fish | AlphaFold models², lineage held out | 92.4 / 93.6 % |
| TCR constant domain, TRAC / TRBC | 143 distinct TCR chains, mostly human and mouse | 98.8 / 98.6 % |

¹ These structures are in the training data. ² No IMGT numbering exists for these; the
reference is the structurally equivalent position.

* Fish chains are the weakest; errors concentrate in loops and at domain ends. γδ constant
  domains are untested.
* Where IMGT numbers the same loop length differently in different species, one convention
  is used; where the structure clearly disagrees with an IMGT label, the structure wins. All
  such residues are listed in `immtools/models/mhc_broad/differences_from_imgt.tsv`.
* Not specifically tested: non-classical MHC (MR1, CD1, HFE, MIC, …), single-chain TCRs,
  peptides tethered to the MHC chain.

Please report structures where the output looks wrong (PDB ID, chain, residue), with the
stderr summary and the `imm_check` table.

## Tests

```bash
pip install pytest && pytest tests/        # unit tests + end-to-end tests of every tool
```

## Acknowledgements and third-party components

imm-tools builds on the following software and data. Please cite them when you use the
corresponding tools.

Software
* **ANARCI** – TCR (and antibody) V-domain numbering and chain-type / germline assignment
  (`imm_tcrnum`, `imm_cdr`, `imm_seq`, `imm_annotate`, `imm_check`). J. Dunbar and C. M. Deane,
  *Bioinformatics* 32, 298–300 (2016). © Oxford Protein Informatics Group, BSD-3-Clause.
  imm-tools uses the **pyhmmer port of ANARCI by David Prihoda**
  (https://github.com/prihoda/ANARCI), packaged with the IMGT HMMs as `anarci-pyhmmer` from
  the fork https://github.com/X-lab-3D/ANARCI-pyhmmer-fork. The fork includes MUSCLE (public
  domain), used only to rebuild the HMMs.
* **pyhmmer** – M. Larralde and G. Zeller, *Bioinformatics* 39, btad214 (2023); MIT. Python
  bindings to **HMMER** (S. R. Eddy, *PLoS Comput. Biol.* 7, e1002195 (2011)).
* **Biopython** – P. J. A. Cock et al., *Bioinformatics* 25, 1422–1423 (2009).
* **gemmi** – M. Wojdyr, *J. Open Source Softw.* 7, 4200 (2022); MPL-2.0. mmCIF reading and
  writing.
* **pdb-tools** – J. P. G. L. M. Rodrigues et al., *F1000Research* 7, 1961 (2018); the design
  of these tools follows pdb-tools.
* **TM-align** via **tmtools** – Y. Zhang and J. Skolnick, *Nucleic Acids Res.* 33, 2302–2309
  (2005); used only to build the MHC models, not at run time.

Data used to build the models and reference sequences
* **IMGT®**, the international ImMunoGeneTics information system® (https://www.imgt.org):
  IMGT/3Dstructure-DB and IMGT/DomainDisplay – IMGT unique numbering, MHC and TCR domain
  alignments. M.-P. Lefranc et al.; F. Ehrenmann, Q. Kaas and M.-P. Lefranc, *Nucleic Acids
  Res.* 38, D301–D307 (2010).
* **IPD-IMGT/HLA** (https://www.ebi.ac.uk/ipd/imgt/hla/) – J. Robinson et al.
* **IPD-MHC** (https://www.ebi.ac.uk/ipd/mhc/) – G. Maccari et al.
* **UniProt** (https://www.uniprot.org) – The UniProt Consortium; InterPro domain annotations.
* **AlphaFold Protein Structure Database** (https://alphafold.ebi.ac.uk) – M. Varadi et al.,
  *Nucleic Acids Res.* (2022, 2024); models under CC-BY-4.0.
* **VDJ.online gene library** (https://vdj.online/library), MiLaboratories – human TCR
  germline alleles and their frequencies (source `vdjonline`). Frequencies from A. Mikelov et
  al., *Ultrasensitive allele inference from immune repertoire sequencing data with MiXCR*,
  *Genome Res.* 34, 2293–2303 (2024), https://pmc.ncbi.nlm.nih.gov/articles/PMC11694755/
  (134 donors, predominantly of European descent). MiXCR: D. A. Bolotin et al., *Nat.
  Methods* 12, 380–381 (2015).

IMGT data are used under the Creative Commons Attribution 4.0 (CC BY 4.0) licence. IMGT® is a
registered trademark of CNRS. imm-tools is not affiliated with or endorsed by IMGT, IPD,
UniProt or EMBL-EBI.

## Citation

If you use imm-tools in your work, please cite it:

> Xue, L. C. imm-tools: consistent IMGT numbering and chain IDs for TCR–pMHC structures.
> Zenodo. https://doi.org/10.5281/zenodo.25567674

`CITATION.cff` in this repository holds the same metadata in machine-readable form; GitHub's
"Cite this repository" button reads it. Please also cite the data resources the models are
built from (see Acknowledgements).

## Licence

The code is Apache-2.0 (see LICENSE and NOTICE). TCR V-domain numbering uses ANARCI
(BSD-3-Clause).

The MHC and TCR constant-domain models, the MHC reference sequences and the TCR allele
frequencies in `immtools/models` are derived from data under these licences:

| data | licence |
|---|---|
| IMGT (IMGT/3Dstructure-DB, IMGT/DomainDisplay) | CC BY 4.0 |
| IPD-IMGT/HLA, IPD-MHC | CC BY-ND; MHC reference sequences included with permission from IPD (Dec 2026) |
| UniProt | CC BY 4.0 |
| AlphaFold DB | CC BY 4.0 |
| VDJ.online gene library | no restrictions on use or distribution; cite MiXCR |

The IPD-derived MHC reference sequences (`immtools/models/mhc_refs.fasta.gz`) are included
with permission from IPD (December 2026). The Apache-2.0 licence applies to the code, not to
this file. **A commercial company that uses imm-tools, or includes these data in its own
applications, needs separate permission from IPD** and should contact IPD directly.

Please cite these resources (see Acknowledgements) and check their terms before
redistributing the models. The scripts that built the TCR constant-domain models, the MHC
reference sequences and the TCR allele table are in `dev/`.
