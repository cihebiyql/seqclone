# Changelog

All notable changes to **SeqClone** are documented in this file.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and [Semantic Versioning](https://semver.org/).

## [0.1.0] - 2026-12-25

### Added
- **High-Speed Web Canvas MSA & ESPript Publication Vector Engine**:
  - NumPy-vectorized `FASTA`, `A3M` (structural lowercase-insertion detection preserving soft-masked FASTA), `Stockholm (.sto)`, and `Clustal (.aln)` parser supporting 10,000+ sequences in a 60fps virtualized HTML5 Canvas viewer.
  - One-click **ESPript-grade publication vector SVG** exporter (`src/seqclone/compiler/espript_svg.py`) with strict 100% conserved white-on-red blocks, framed physicochemical similarity columns, vector α-helix/β-strand secondary structure tracks, and optional `pLDDT` / MSA conservation / `ESMC` / `ProteinMPNN` / `IMGT CDR` tracks.
  - **FigMOL Studio 3D deep-link & MCP handoff** from any clicked alignment column.
- **Commercial-Safe Antibody / VHH Numbering & Neighbor-Joining Phylogenetics**:
  - Clean-room MIT canonical anchor engine implementing IMGT (CC BY-4.0), Chothia, and Kabat CDR boundaries across human `VH`, `VL`, and camelid `VHH` (IMGT FR2 `42/49/50/52` hallmarks and `W-x-[RQLK]-Q` FR2 anchoring), with automatic optional upgrade to user-installed `ANARCI` (BSD-3-Clause) / `AbNumber` (MIT) and strict exclusion of `AntPack` (ASL) and `RIOT` (CC BY-NC 4.0).
  - Clean-room **Saitou–Nei Neighbor-Joining (NJ)** (default; optional UPGMA) phylogram engine on Poisson-corrected evolutionary distances with Newick (`.nwk`) and vector SVG export.
- **Clean-Room MIT Thermodynamic Primer Engine (Zero GPL `primer3`)**:
  - Original MIT implementation of SantaLucia & Hicks (2004) nearest-neighbor duplex thermodynamics + Owczarzy et al. (2008) Na⁺/Mg²⁺/dNTP chelation salt corrections, hairpin screening, self-/hetero-dimer ΔG, and 3'-extensible dimer checks (with end-to-end `dntp_conc_mm` propagation through `SeqCloneEngine` and `/api/cloning/primer-eval`).
- **96/384-Well Batch Cloning, Read-Only SnapGene `.dna` Importer & Twist/IDT Plate Ordering**:
  - Multi-host CAI codon optimizer (`e_coli`, `human_hek293`, `cho`, `yeast`) + synonymous synthesis de-risker (restriction sites, homopolymers, 50 bp GC windows).
  - Overhang-anchored Golden Gate (`BsaI` / `BsmBI`) and Gibson assembly across built-in vectors (`pET28a_gg`, `pcDNA34_gg`, `pFUSE_Fc`) with true physical-ligation ORF re-translation verification, duplicate signal-peptide guards, GenBank (`.gb`) output, and circular plasmid map SVG.
  - Pure-Python MIT read-only SnapGene `.dna` binary TLV importer with pre-parse XML DTD/ENTITY (XXE) rejection and strict ASCII DNA validation.
  - 96/384-well Twist Bioscience & IDT plate order CSV generator (`strict=True` gating, spreadsheet formula-injection sanitization, Plate Map JSON, and `--offline`-guarded optional OAuth complexity API adapter).
- **Local-First Studio, CLI, 5-Tool MCP Server & Zero-GPL Compliance CI Gate**:
  - Loopback-only FastAPI server (`127.0.0.1`) with `TrustedHostMiddleware`, constant-time header-only `X-SeqClone-Token`, per-tab `X-SeqClone-Session` engine isolation, and bundled static React 19 + Tailwind CSS v4 frontend.
  - Unified Typer CLI (`open`, `msa`, `antibody`, `primers`, `clone-batch`, `order-plate`, `mcp serve`, `mcp install`) and 5-tool MCP server (`analyze_msa`, `number_antibody`, `design_primers`, `batch_clone_and_plate`, `figmol_deep_link`) with pre-`stat` Windows UNC/device path blocking and dotfile/extension guards.
  - Automated CI license & IP compliance gate (`packaging/collect_third_party_notices.py --check`) enforcing zero GPL/AGPL/non-commercial dependencies across Python wheels, npm lockfiles, and source trees.
