# Sample Sequences & Scientific Benchmark Attribution

This document describes the provenance of bundled demonstration FASTA files in `src/seqclone/samples/` and public regression sequences used in `tests/test_seqclone_gates.py`.

## 1. Bundled Synthetic Demonstration Samples (`src/seqclone/samples/`)

Both FASTA files bundled in this directory are **synthetic software demonstration fixtures** authored specifically for SeqClone UI demos, CLI quickstarts, and smoke tests. They do not represent unpublished proprietary candidates or real experimental binding measurements:

| File | Records | Purpose & Construction |
| :--- | :---: | :--- |
| `sample_msa_vhh.fasta` | 6 synthetic VHH variants | Synthetic camelid nanobody (VHH) consensus sequence family (`Nb_Ref_VHH_WT` + `Nb_Var_01`–`Nb_Var_05`) with canonical IMGT FR2 VHH hallmarks and CDR1/CDR2/CDR3 point substitutions for demonstrating Web Canvas MSA rendering, ESPript SVG export, IMGT numbering, and Neighbor-Joining phylogenetics. |
| `sample_binders_12.fasta` | 6 synthetic binder constructs | Synthetic shortlist FASTA formatted like a FigMOL Studio Lightroom export (`FigMOL_Rank01`–`FigMOL_Rank06`, covering synthetic VHH and de novo helical miniprotein scaffolds with illustrative header scores) for demonstrating 96/384-well batch codon optimization, Golden Gate/Gibson cloning, ORF verification, and Twist/IDT plate ordering. |

## 2. Public Clinical Antibody & Human IGHV Germline Regression Sequences (`tests/test_seqclone_gates.py`)

Automated scientific accuracy tests validate SeqClone's antibody numbering and VH/VL/VHH classification against publicly disclosed WHO International Nonproprietary Name (INN), wwPDB (CC0 1.0), and IMGT reference sequences:

| Sequence | Chain Type | Public Source / Reference |
| :--- | :---: | :--- |
| **Trastuzumab VH & VL** | Human VH / VL (κ) | WHO INN; crystal structure PDB **1N8Z** — Cho H.-S. et al., *Nature* **421**, 756–760 (2003). DOI: `10.1038/nature01392` |
| **Adalimumab VH** | Human VH | WHO INN; crystal structure PDB **3WD5** — Hu S. et al., *J. Biol. Chem.* **288**, 27059–27067 (2013). DOI: `10.1074/jbc.M113.491530` |
| **Caplacizumab VHH** | Camelid VHH | WHO INN (ALX-0081 / anti-vWF nanobody); public INN variable-domain sequence |
| **Human `IGHV4-59`, `IGHV5-51`, `IGHV3-7`, `IGHV6-1` + synthetic CDR-H3/J** | Human VH | Public IMGT® germline V-gene reference frameworks containing internal CDR-H1 Trp residues, used to verify FR2 `W-x-[RQLK]-Q` anchoring and VH vs. VHH discrimination |

- **IMGT® Numbering & CDR Boundary Definitions**: Lefranc M.-P. et al., *Dev. Comp. Immunol.* **27**(1):55–77 (2003); IMGT® data and definitions attributed under **CC BY 4.0** (https://www.imgt.org/).

## 3. Published Biophysical Primer Thermodynamics Benchmark (`tests/test_seqclone_gates.py`)

- **Dickerson Dodecamer (`CGCGAATTCGCG`)**: Self-complementary duplex nearest-neighbor ΔH°, ΔS°, and 1 M Na⁺ $T_m$ benchmarked against SantaLucia J. & Hicks D., *Annu. Rev. Biophys. Biomol. Struct.* **33**, 415–440 (2004); divalent Mg²⁺ / monovalent Na⁺ / dNTP salt correction per Owczarzy R. et al., *Biochemistry* **47**(19), 5336–5353 (2008).
