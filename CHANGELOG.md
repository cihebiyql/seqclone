# Changelog

All notable changes to **SeqClone** are documented in this file.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and [Semantic Versioning](https://semver.org/).

## [0.2.0] - 2026-12-30

### Added
- **3-Tier Antibody / VHH Humanization Advisor & Pure-MIT Germline PSSM Engine**:
  - Clean-room MIT IMGT germline PSSM humanness and liability scoring (`src/seqclone/science/germline_pssm.py`) plus 3-tier (**Conservative / Balanced / Aggressive**) Foote–Winter Vernier back-mutation humanization advisor (`src/seqclone/science/humanization.py`) with camelid VHH FR2 hallmark preservation and direct 96-well cloning FASTA relay.
  - Clinical 38-chain (22 RCSB PDB structures) IMGT / Chothia / Kabat antibody & VHH benchmark suite covering N-terminal leader clipping, C-region separation, ultra-long symmetrical IMGT CDR3 insertions (`111.x` / `112.x`), and FR4 truncation recovery.
- **3–6 Part Seamless Multi-Part Assembly (`MoClo` / `Gibson`)**:
  - Potapov (2018) 4-nt Golden Gate (`BsaI` / `BsmBI`) overhang fidelity matrix optimizer and Gibson overlap cross-annealing QC (`src/seqclone/science/multipart.py`), with built-in 5-part bispecific VHH-Fc preset, physical ligated-plasmid ORF verification, GenBank (`.gb`), and circular plasmid SVG export.
- **96/384-Well Sanger Clone Verification QC (`.ab1` / FASTQ / FASTA / JSON)**:
  - Pure-Python MIT ABIF `.ab1` chromatogram binary parser (`src/seqclone/science/sanger_qc.py`) with Mott 5'/3' Phred quality trimming, dual-end consensus merging, IMGT-annotated mutation classification (`PASS_EXACT`, `SILENT_MUTATION`, `MISSENSE_MUTATION`, `FRAMESHIFT_OR_NONSENSE`, `INCOMPLETE_COVERAGE`), best-colony cherry-pick recommendation, and 96/384-well QC heatmap SVG/CSV/JSON export.
- **AssayLink Wet-Lab Overlay, Bootstrap Phylogenetics & FigMOL 3D Annotation Bridge**:
  - AssayLink-compatible CSV/TSV/JSON wet-lab ingestion (`src/seqclone/science/wetlab_overlay.py`) separating physical affinity quantities (`Kd`, `Ki`, `IC50`, `EC50`), preserving exact censoring operators (`<`, `<=`, `>`, `>=`) with dashed visual styling, enforcing explicit units (fM/pM/nM/uM/mM/M) with 8-significant-digit precision, strict QC normalization (`UNRECOGNIZED` never flipped to `PASS`), and cross-plate construct merging without FAIL washout.
  - Vectorized Saitou–Nei Neighbor-Joining (NJ) and UPGMA bootstrap resampling (`0..200` replicates) with wet-lab heatmap tracks and Newick/SVG export.
  - SeqClone → FigMOL 3D residue annotation bundle export (`seqclone export-figmol-annotations`, `.json` + `.csv`) combining CDRs, Vernier sites, humanization mutations, MSA conservation, and wet-lab context.
- **Expanded 14-Command CLI, 8-Tool MCP Server & Static GitHub Pages Showcase**:
  - Added CLI subcommands `humanize`, `phylo`, `assemble-multipart`, `verify-clones`, `export-figmol-annotations`, and `version` (14 commands total), plus MCP tools `humanize_antibody`, `assemble_multipart`, and `verify_sanger_clones` (8 tools total) with `--help` and `--version` support on `seqclone-mcp`.
  - Added zero-CDN editorial static interactive showcase (`site/index.html`, `site/og-card.png`, 5 verified Studio captures, `robots.txt`, `sitemap.xml`, and 4-way byte-synced `llms.txt`).

### Fixed & Hardened
- **ESPript SVG & MSA Parser Integrity**:
  - Dynamic similarity threshold (`≥{threshold}%`) and live `SeqClone v{__version__}` legend stamp in `render_espript_svg`; strict gap-aligned secondary-structure validation; exclusion of unknown/non-standard residues (`X`, `B`, digits, `?`) from strict conservation, identity, and Shannon entropy calculations; strict non-ASCII sequence rejection.
  - Broadened Clustal parser to accept safe ASCII non-whitespace sequence IDs with parentheses/brackets/symbols (e.g. `seq(two)`, `Ab[H1]+wt`) and report `skipped_rows` explicitly across Clustal and Stockholm inputs.
- **Antibody FR4 Truncation Gate**:
  - Excluded `fr4_strand_g` from the applicable Ig-fold check denominator (`None`) when FR4 is truncated instead of awarding a free `True` pass, enforcing a proportional minimum threshold so missing FR4 evidence never lowers the validation gate.
- **Frontend Bilingual Localization (EN/ZH)**:
  - Replaced remaining hardcoded Chinese labels (`.dna 只读导入`, `FigMOL 3D 联动`, and residue command display) with full EN/ZH i18n switching so English mode renders zero stray Chinese strings.
- **Cross-OS Cryptographic License Gate & GitHub Release Workflow**:
  - Hardened `packaging/collect_third_party_notices.py` with full-text scanning (no truncation cap), SHA-256 verification of canonical FSF `GCC-exception-3.1`, `LGPL-2.1`, `LGPL-3.0`, and LGPLv3-accompanied `GPL-3.0` texts, strict balanced-SPDX parsing, `Proprietary`/`NO-LICENSE` fail-closed handling, Python AST dynamic-import checks, shipped `static_ui` bundle scans, Linux `twine`/keyring transitive dev exemptions, and cross-OS deterministic `THIRD_PARTY_NOTICES.md` generation.
  - Hardened `.github/workflows/release.yml` (GitHub Releases only with `SHA256SUMS.txt` and clean-venv wheel smoke test; strictly zero PyPI upload to avoid collision with unrelated `bramantebio/seqclone`).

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
