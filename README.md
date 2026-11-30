# Homology Modelling with MODELLER

![MODELLER](https://img.shields.io/badge/MODELLER-9.25-1f6feb)
![Level](https://img.shields.io/badge/level-beginner-2da44e)
![Topic](https://img.shields.io/badge/topic-homology%20modelling-0f7b6c)

A beginner's tutorial on building a three-dimensional protein model with
[MODELLER](https://salilab.org/modeller). The worked example is **Siglec-7**, a
sialic-acid-binding lectin, and the tutorial walks all the way from picking
template structures to refining the flexible loops of the finished model.

**Homology modelling** (also called comparative modelling) predicts the 3D
structure of a protein whose structure is unknown by copying the fold of a
related protein whose structure *is* known. The protein you want to model is
called the **target** (here it is named `Query`), and the known structures you
copy from are the **templates**.

Everything you need is in the `modeller/` directory of this repository.
Download it by clicking **Code → Download ZIP**, unzip the file, and open a
terminal inside the `modeller` directory. You can also clone the repository:

```bash
git clone https://github.com/glycodynamics/Tutorial-HM-Modeller.git
cd Tutorial-HM-Modeller/modeller
```

---

## Contents

| | Section | |
| --- | --- | --- |
| | [Before you start](#before-you-start) | Install MODELLER, input files |
| 1 | [Choose a template structure](#1-choose-a-template-structure) | Siglec-7 and its PDB entries |
| 2 | [Prepare the query sequence](#2-prepare-the-query-sequence) | Writing `Query.ali` in PIR format |
| 3 | [Search for Siglec-7 homologues](#3-search-for-siglec-7-homologues) | BLAST and picking three templates |
| 4 | [Align the template structures](#4-align-the-template-structures) | `1_salign.py` |
| 5 | [Align the query to the templates](#5-align-the-query-to-the-templates) | `2_align_2d_multi.py` |
| 6 | [Build the Siglec-7 models](#6-build-the-siglec-7-models) | `3_model_protein.py`, DOPE scores |
| 7 | [Refine the loops](#7-refine-the-loops) | `4_model_loops.py` |
| 8 | [Add the N-glycan](#8-add-the-n-glycan) | GLYCAM web server |
| | [Acknowledgements](#acknowledgements) | Credits and funding |
| | [Author](#author) | Contact |

---

## Before you start

**Software**

| Software | What it is used for | Where to get it |
| --- | --- | --- |
| [MODELLER](https://salilab.org/modeller) | Builds the homology model and refines the loops | [Download and installation](https://salilab.org/modeller/download_installation.html) |
| [NCBI BLAST](https://blast.ncbi.nlm.nih.gov/Blast.cgi) (web) | Finds related proteins of known structure | Runs in your browser |
| A molecular viewer such as [PyMOL](https://pymol.org) | Looking at and superimposing the models | Optional, but used in the figures below |
| `wget` (Linux/macOS) | Downloading PDB files from the terminal | Optional — you can download in a browser instead |

> [!IMPORTANT]
> MODELLER needs a **licence key** before it will install or run. The key is
> free of charge to academic non-profit institutions; request one from the
> [MODELLER registration page](https://salilab.org/modeller/registration.html).

> [!NOTE]
> The commands in this tutorial start with `mod9.25`, which is the launcher for
> MODELLER version 9.25. If you have a different version installed, the
> launcher is named after it (for example `mod10.4`), so substitute your own
> version number in every command.

**Files in this repository**

All of these live in the `modeller/` directory:

| File | What it is |
| --- | --- |
| [`Query.ali`](modeller/Query.ali) | The Siglec-7 target sequence in PIR format |
| [`1_salign.py`](modeller/1_salign.py) | Aligns the three template structures to each other |
| [`2_align_2d_multi.py`](modeller/2_align_2d_multi.py) | Aligns the target sequence onto the template alignment |
| [`3_model_protein.py`](modeller/3_model_protein.py) | Builds the homology models |
| [`4_model_loops.py`](modeller/4_model_loops.py) | Refines the two variable loops |
| [`2ZG2.pdb`](modeller/2ZG2.pdb), [`6D48.pdb`](modeller/6D48.pdb), [`2N7A.pdb`](modeller/2N7A.pdb) | The three template structures |
| [`1O7V.pdb`](modeller/1O7V.pdb) | An experimental Siglec-7 structure, used only to check the result |

**Assumed knowledge**

You should be comfortable moving around a directory in a terminal and running
a command. No Python programming is required — the scripts are supplied ready
to run — but you will edit one or two values inside them, so a text editor you
like is useful.

---

## 1. Choose a template structure

A **template** is an experimentally determined structure of a protein related
to your target. MODELLER builds the model by transferring the spatial
information (distances and angles) from the templates onto the target
sequence, so the quality of the model depends almost entirely on the templates
and on the alignment between them and the target.

Go to the Protein Data Bank and search for protein ID
[1O7S](https://www.rcsb.org/structure/1O7S) (the second letter is O as in
Oxford and not zero) or [1O7V](https://www.rcsb.org/structure/1O7V). 1O7S is a
1.7 Å resolution structure of human Siglec-7, a sialic acid lectin. Siglec-7 is
N-glycosylated at N107, and it binds sialic acids and their analogs (see figure
below).

![Crystal structure of human Siglec-7 in complex with a sialic acid analog](https://user-images.githubusercontent.com/10772897/112083562-47527780-8b55-11eb-9143-99b7cb9a0d91.png)

---

## 2. Prepare the query sequence

Before anything else, the sequence of Siglec-7 has to be saved in the **PIR**
format, which is the sequence format MODELLER reads. The file is called
`Query.ali` and is already provided in the `modeller/` directory. Throughout
this tutorial the Siglec-7 sequence is referred to as the **query** (or target)
sequence and is given the name `Query`, both in the text and in the scripts.

```text
>P1;Query
sequence:Query:::::::0.00: 0.00
GQKSNRKDYSLTMQSSVTVQEGMCVHVRCSFSYPVDSQTDSDPVHGYWFRAGNDISWKAPVATNNPAWAVQEETR
DRFHLLGDPQTKNCTLSIRDARMSDAGRYFFRMEKGNIKWNYKYDQLSVNVT*
```

Reading that file line by line:

1. The first line contains the sequence name, in the format `>P1;name`.
2. The second line has ten fields separated by colons and generally contains
   information about the structure file, if applicable. Only two of these
   fields are used for sequences: `sequence` and `Query` (the model file name).
3. The rest of the file contains the query sequence, with `*` marking its end.
   The standard one-letter amino acid codes (upper case) are used.

---

## 3. Search for Siglec-7 homologues

A search for potentially homologous sequences of known structure can be
performed by running a BLAST search on the
[NCBI BLAST webpage](https://blast.ncbi.nlm.nih.gov/Blast.cgi). BLAST compares
your sequence against a database and reports the sequences that resemble it.

1. Choose **Protein BLAST**.
2. Paste the query sequence into the *Enter Query Sequence* box.
3. Under *Database*, select the Protein Data Bank proteins.
4. Leave the other parameters at their defaults (this is a learning exercise)
   and run BLAST.

In a few seconds you will get results showing the top 10 hits ranked by their
**E-value** (expected value — roughly, how many hits this good you would expect
to see by chance; the smaller the better). Almost all of the homologous hits
are sialic acid-binding lectins, molecules from the same class and binding to
similar molecules.

The first two hits, with nearly 100% **sequence identity** (the percentage of
aligned positions holding the same amino acid), are naturally the structures of
Siglec-7 itself. A protein with a known structure was chosen deliberately so
that the homology modelling result can be compared with experiment at the end.
However, Siglec-7 structural information will **not** be used to build the
model, so those hits must not be used as template structures.

Instead, select three hits: Siglec-3, Siglec-5 and Siglec-8. Siglec-3 (also
called CD33), Siglec-5 (CD170), Siglec-7 (CD328) and Siglec-8 are all CD33-
related Siglecs and have similar structures and functions. In this tutorial the
templates are:

| Protein | PDB ID | Chain used | Structure file |
| --- | --- | --- | --- |
| Siglec-3 (CD33) | 6D48 | E | [6D48.pdb](https://files.rcsb.org/view/6D48.pdb) |
| Siglec-5 (CD170) | 2ZG2 | A | [2ZG2.pdb](https://files.rcsb.org/view/2ZG2.pdb) |
| Siglec-8 | 2N7A | A | [2N7A.pdb](https://files.rcsb.org/view/2N7A.pdb) |

---

## 4. Align the template structures

Download the three structures above from the Protein Data Bank webpage and save
them inside the `modeller` directory. If you have the program `wget` installed
(Linux/macOS), the structures can also be downloaded from the terminal. The
fourth file, 1O7V, is the experimental Siglec-7 structure kept aside for
comparison at the end:

```bash
wget https://files.rcsb.org/view/6D48.pdb
wget https://files.rcsb.org/view/2ZG2.pdb
wget https://files.rcsb.org/view/2N7A.pdb
wget https://files.rcsb.org/view/1O7V.pdb
```

The three templates now have to be superimposed on one another and aligned,
producing a single **multiple sequence alignment** (MSA) — one block of
sequences written so that structurally equivalent residues sit in the same
column. Place the script `1_salign.py` into the same directory and run it:

```bash
mod9.25 1_salign.py
```

Upon successful completion, this program will align all three structures and
their sequences, and create five new files (the listing below also shows the
dendrogram file, `fm00495.tree`, that records the order in which the structures
were merged):

```text
-rw-r--r--  1 sushil  staff   92982 Mar 22 13:22 2N7A_fit.pdb
-rw-r--r--  1 sushil  staff  134157 Mar 22 13:22 2ZG2_fit.pdb
-rw-r--r--  1 sushil  staff   80105 Mar 22 13:22 6D48_fit.pdb
-rw-r--r--  1 sushil  staff    2286 Mar 22 13:22 fm00495.ali
-rw-r--r--  1 sushil  staff    1256 Mar 22 13:22 fm00495.pap
-rw-r--r--  1 sushil  staff     539 Mar 22 13:22 fm00495.tree
```

The first three files are the aligned (superimposed) structures of the
templates. `fm00495.ali` contains the sequences of these three templates in PIR
format, and `fm00495.pap` contains the multiple sequence alignment of the three
template sequences in the human-readable PAP format shown here:

```text
_aln.pos         10        20        30        40        50        60
2ZG2A     --------SVYELQVQKSVTVQEGLCVLVPCSFSYPWRSWYSSPPLYVYWFRDGEIPYYAEVVATNNP 
6D48E     -------DPNFWLQVQESVTVQEGLCVLVPCTFFHPIPYYDKNSPVHGYWFREGAIISRDSPVATNKL 
2N7AA     MEGDRQYGDGYLLQVQELVTVQEGLSVHVPCSFSYPQDGWTDSDPVHGYWFRAGDRPYQDAPVATNNP 
 _consrvd             ****  ******* * *** *  *        *   **** *        ****

 _aln.p   70        80        90       100       110       120       130
2ZG2A     DRRVKPETQGRFRLLGDVQKKNCSLSIGDARMEDTGSYFFRVERGRDVKYSYQ------QNKLNLEVT 
6D48E     DQEVQEETQGRFRLLGDPSRNNCSLSIVDARRRDNGSYFFRMERGS-TKYSYK------SPQLSVHVT 
2N7AA     DREVQAETQGRFQLLGDIWSNDCSLSIRDARKRDKGSYFFRLERGS-MKWSYKSQLNYKTKQLSVFVT 
 _consrvd *  *  ****** ****     ***** ***  * ****** ***   * **          *   **

 _aln.pos  140       150       160       170       180       190       200
2ZG2A     ALIEKPDIHFLEPLESGRPTRLSCSLPGSCEAGPPLTFSWTGNALSPLDPETTRSSELTLTPRPEDHG 
6D48E     DLT----------------------------------------------------------------- 
2N7AA     ALTHG--------------------SLVPR-------------------------------------- 
 _consrvd  *

 _aln.pos    210       220
2ZG2A     TNLTCQMKRQQVTTERTVQLNVSL 
6D48E     ------------------------ 
2N7AA     ------------------------ 
 _consrvd

```

> [!TIP]
> In a PAP file a `-` is a gap (no residue at that position) and the `_consrvd`
> line marks with `*` the columns where all of the sequences agree. The
> alignment codes such as `2ZG2A` are the PDB ID followed by the chain
> identifier, and the same codes are used again in step 6.

---

## 5. Align the query to the templates

Now the query sequence (file `Query.ali`) has to be aligned with the templates'
multiple sequence alignment. This alignment is the single most important input
to homology modelling: it tells MODELLER which residue of the target
corresponds to which residue of each template. Run the second script:

```bash
mod9.25 2_align_2d_multi.py
```

Two new files, `query-mult.ali` and `query-mult.pap`, will be created. This step
takes the previous `ali` and `pap` files and adds the aligned query sequence to
them:

```text
2ZG2A     --------SVYELQVQKSVTVQEGLCVLVPCSFSYPWRSWYSSPPLYVYWFRDGEIPYYAEVVATNNP 
6D48E     -------DPNFWLQVQESVTVQEGLCVLVPCTFFHPIPYYDKNSPVHGYWFREGAIISRDSPVATNKL 
2N7AA     MEGDRQYGDGYLLQVQELVTVQEGLSVHVPCSFSYPQDGWTDSDPVHGYWFRAGDRPYQDAPVATNNP 
Query     GQKSNRKDYSLTMQSSVTVQEGMCVHVRCSFSYPVDSQTDSDPVHGYWFRAGNDISWKAPVATNNPAW 
 _consrvd              *    *       *

 _aln.p   70        80        90       100       110       120       130
2ZG2A     DRRVKPETQGRFRLLGDVQKKNCSLSIGDARMEDTGSYFFRVERGRDVKYSYQQNKLNLEVTALIEKP 
6D48E     DQEVQEETQGRFRLLGDPSRNNCSLSIVDARRRDNGSYFFRMERGS-TKYSYK-------SPQLSVHV 
2N7AA     DREVQAETQGRFQLLGDIWSNDCSLSIRDARKRDKGSYFFRLERGS-MKWSYK-SQLNYKTKQLSVFV 
Query     AVQEETRDRFHLLGDPQTKNCTLSIRDARMSDAGRYFFRMEKGNIKWNYKYDQ-LSVNVT-------- 
 _consrvd                        *

 _aln.pos  140       150       160       170       180       190       200
2ZG2A     DIHFLEPLESGRPTRLSCSLPGSCEAGPPLTFSWTGNALSPLDPETTRSSELTLTPRPEDHGTNLTCQ 
6D48E     -------------------------------------------------------------------- 
2N7AA     -------------------------------------------------------------------- 
Query     -------------------------------------------------------------------- 
 _consrvd

 _aln.pos    210       220
2ZG2A     MKRQQVTTERTVQLNVSL 
6D48E     -------TDLT------- 
2N7AA     -------TALTHGSLVPR 
Query     ------------------ 
 _consrvd


```

> [!TIP]
> Open `query-mult.pap` and read across the `Query` row before moving on.
> Stretches where the query has residues but every template has `-` are regions
> with no structural information to copy; those are exactly the loops that are
> refined in step 7.

---

## 6. Build the Siglec-7 models

With the alignment in place you can run the third script to start the homology
modelling itself. MODELLER converts the alignment into a set of **restraints**
(target values for distances and angles, derived from the templates) and then
searches for structures that satisfy them as well as possible.

```bash
mod9.25 3_model_protein.py
```

For learning purposes this script generates only 20 models, but that can be
changed by changing the value of `a.ending_model` in the script. In about
10 minutes MODELLER will generate the 20 models and print their DOPE scores at
the end of the `3_model_protein.log` file.

> [!NOTE]
> The **DOPE score** (Discrete Optimized Protein Energy) is a statistical
> measure of how protein-like a model looks. It is used to rank models of the
> *same* sequence against each other: the more negative the score, the better
> the model. The script requests `assess.DOPE` and `assess.GA341`, so both
> assessment scores appear in the log.

Each model is written as a separate PDB file named `Query.B9999xxxx.pdb`, where
`xxxx` is the model number.

---

## 7. Refine the loops

Once the run has completed, look at the bottom of the file
`3_model_protein.log`. Among the 20 models, model `Query.B99990004.pdb` has the
lowest DOPE score of -12612.75, and that model is chosen for further **loop
refinement** — re-building the few stretches of the chain that the templates
could not define, while keeping the rest of the model fixed.

When the homology models are superimposed on the crystal structure of Siglec-7
in PyMOL, there are mainly two regions where the homology modelled structures
differ from the crystal structure (red) — see the figure below.

![Two loop regions where the homology models differ from the Siglec-7 crystal structure](https://user-images.githubusercontent.com/10772897/112399483-4bf16a00-8cd4-11eb-9498-e900d0181621.png)

To model both loops, run the fourth script:

```bash
mod9.25 4_model_loops.py
```

> [!WARNING]
> `4_model_loops.py` reads its starting structure from the line
> `inimodel='Query.B99990002.pdb'`. Open the script and set that filename to
> whichever model came out best in your own run before launching it, otherwise
> you will refine a different model from the one you selected.

This will generate 20 models of the chosen structure, and the new models will be
named `Query.BL00010001`, `Query.BL00020001` and so on. The model with the
lowest DOPE score will be selected as the final model for glycosylation and
further study. In our models, `Query.BL00010001`:

![Comparison of the refined loop models with the experimental structure](https://user-images.githubusercontent.com/10772897/112401419-80672500-8cd8-11eb-8691-b9089505d817.png)

Among the 20 loop models, `Query.BL000170001` has the lowest energy, but both
loops are still not as seen in PDB ID
[1O7V](https://www.rcsb.org/structure/1O7V) (left figure above). These two loops
may be very flexible, and the loop conformations seen in 1O7V may not be the
only conformation they can adopt. Superimposing another PDB structure of
Siglec-7 (right figure above) shows that both loops are missing in the X-ray
structure (dotted lines). This is an indication that the loops are very
flexible, and that the modelled conformations could be realistic.

> [!TIP]
> How do you know a model is good? Three checks are used in this tutorial, in
> this order: the DOPE score ranking in the log file, visual superposition on a
> known structure in PyMOL, and whether the regions that disagree are precisely
> the flexible, poorly resolved ones rather than the structural core.

---

## 8. Add the N-glycan

Siglec-7 is N-glycosylated, so the final step is to attach the glycan to the
refined model. Use the `Query.BL000170001.pdb` PDB file and add the N-glycan
using the [GLYCAM web server](http://www.glycam.org).

---

## Acknowledgements

This tutorial has been adapted from the MODELLER tutorials. Further details can
be found in the [MODELLER tutorials](https://salilab.org/modeller/tutorial/).

This workshop is supported by an Institutional Development Award (IDeA) from
the National Institute of General Medical Sciences of the US National
Institutes of Health under award number **P20GM130460**.

---

## Author

**Sushil Mishra, PhD**
Assistant Professor of Biomedical Engineering
Biomolecular Simulation Group, The University of Mississippi
University, MS 38677, USA

[Group website](https://glycodynamics.github.io) ·
[X / @glycodynamics](https://x.com/glycodynamics) ·
[GitHub](https://github.com/glycodynamics)
