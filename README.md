# SeqClone

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/cihebiyql/seqclone/blob/main/LICENSE)
[![CI](https://img.shields.io/badge/CI-GitHub%20Actions-2088FF.svg)](https://github.com/cihebiyql/seqclone/actions/workflows/ci.yml)
[![Python 3.11+](https://img.shields.io/badge/Python-3.11%2B-3776AB.svg)](https://www.python.org/)
[![Showcase](https://img.shields.io/badge/Showcase-GitHub%20Pages-164E87.svg)](https://cihebiyql.github.io/seqclone/)
[![MCP 8 Tools](https://img.shields.io/badge/MCP-8%20Tools%20%7C%20Claude%20%7C%20Cursor%20%7C%20WorkBuddy-0EA5E9.svg)](https://modelcontextprotocol.io/)
[![Local First](https://img.shields.io/badge/Privacy-100%25%20Local--First%20127.0.0.1-10B981.svg)](https://github.com/cihebiyql/seqclone/blob/main/SECURITY.md)

**SeqClone** is an open-source, MIT-licensed, **local-first** workbench for 1D protein/DNA sequence analysis, publication-grade **ESPript vector MSA graphics**, commercial-safe **antibody / VHH numbering & 3-tier Foote–Winter humanization**, vectorized **Neighbor-Joining (NJ) bootstrap phylogenetics**, clean-room **SantaLucia (2004) / Owczarzy (2008)** primer thermodynamics, **96/384-well batch cloning** (Golden Gate & Gibson), **3–6 part Potapov multi-part assembly**, clean-room read-only **SnapGene `.dna`** import, **96/384-well Sanger `.ab1` clone verification QC**, and **dry-to-wet Twist/IDT plate ordering**—with **zero GPL / AGPL / non-commercial dependencies** enforced automatically on every CI run.

> **中文简介**：**SeqClone** 是一款开源（MIT、全栈零 GPL/AGPL/非商用依赖）、本地优先（`127.0.0.1` + 随机令牌 + `--offline` 断网模式）的 1D 序列分析与高通量克隆工作台，与姐妹套件 **FigMOL Studio** 共享同一本地优先范式。内置支持万条序列的虚拟化交互式 Canvas MSA（含 AssayLink 湿实验热图叠加）与一键出版级 **ESPript 矢量 SVG**、商用合规抗体/纳米抗体编号（IMGT CC BY-4.0 + 纯净室锚点引擎 + 可选 ANARCI/AbNumber）与 **3 档 Foote–Winter Vernier 人源化顾问**、向量化 **Neighbor-Joining (NJ) Bootstrap 进化树**、纯净室 MIT **SantaLucia (2004) + Owczarzy (2008)** 引物热力学引擎、**96/384 孔批量密码子优化与 Golden Gate/Gibson 组装**（100% 物理连接产物 ORF 重翻译验证）、**3–6 片段无缝多片段组装**、纯净室 `.dna` TLV 只读导入、**96/384 孔 Sanger `.ab1`/FASTQ 克隆回验 QC**、**Twist/IDT 下单 CSV** 生成与 **8 工具标准 MCP 服务**。

> **Showcase, Local Compute & Packaging Status**:
> - **Static Interactive Showcase (GitHub Pages)**: Explore verified captures of all 5 Studio workflows at **[https://cihebiyql.github.io/seqclone/](https://cihebiyql.github.io/seqclone/)** (static preview only — no hosted cloud compute backend) or browse the unified **[FigMOL Suite Portal](https://bio.xueguo.us/)**. Full MSA, antibody numbering/humanization, cloning, Sanger `.ab1` QC, and MCP computation runs locally on `127.0.0.1:8766` so unpublished sequences never leave your machine by default (optional live Twist/IDT OAuth pre-checks are opt-in and hard-blocked under `--offline`).
> - **Install from GitHub Release `v0.2.0` or Source (do NOT run `pip install seqclone`)**: The package name `seqclone` on PyPI currently belongs to an unrelated third-party project (`bramantebio/seqclone`). Always install `cihebiyql/seqclone` (`v0.2.0`) from the [GitHub Release `v0.2.0` prebuilt wheel](https://github.com/cihebiyql/seqclone/releases/tag/v0.2.0) or directly from this GitHub repository. See [Installation](#installation) and [GEO & Release Checklist](./docs/geo-release-checklist.md).

---

## Visual Tour (Local Web Studio)

All screenshots below were captured directly from the local SeqClone Web Studio (`127.0.0.1`) using the bundled synthetic demonstration fixtures documented in [src/seqclone/samples/ATTRIBUTION.md](./src/seqclone/samples/ATTRIBUTION.md).

### 1. HiDPI Canvas MSA, AssayLink Wet-Lab Overlay & ESPript Publication Vector SVG
![SeqClone MSA Canvas with AssayLink wet-lab overlay and layered ESPript vector SVG](./docs/assets/studio-msa-espript.png)

### 2. Commercial-Safe IMGT Antibody Numbering, 3-Tier Humanization Advisor & Bootstrap Phylogram
![SeqClone IMGT antibody numbering, Foote-Winter Vernier humanization advisor, and phylogram controls](./docs/assets/studio-antibody-humanization.png)

### 3. 96/384-Well Batch Cloning, Circular Plasmid Map & Clean-Room MIT SantaLucia Primers
![SeqClone 96/384 batch cloning table, circular plasmid map SVG, and SantaLucia joint primers](./docs/assets/studio-batch-cloning.png)

### 4. 96/384-Well Sanger Clone Verification QC (`.ab1` / FASTQ / FASTA) & Twist/IDT Plate Ordering
| Sanger 96-Well Clone Verification QC | 96/384-Well Twist/IDT Order Plate |
| :---: | :---: |
| ![SeqClone Sanger 96-well clone verification QC report and heatmap SVG](./docs/assets/studio-sanger-qc.png) | ![SeqClone 96-well Twist and IDT order plate layout and complexity tiers](./docs/assets/studio-plate-order.png) |

---

## Quick Local Demo (Reproduce Every View in < 1 Minute)

```bash
# 1. Clone the repository (separate lines for Windows PowerShell 5.1, PowerShell 7+, Bash & zsh compatibility)
git clone https://github.com/cihebiyql/seqclone.git
cd seqclone

# 2. Build the static frontend
cd web
npm ci
npm run build
cd ..

# 3. Install editable Python package & launch the local Studio on http://127.0.0.1:8766
pip install -e ".[dev]"
seqclone open --offline
```

Inside the browser Studio (`http://127.0.0.1:8766`):
1. **MSA & ESPript**: Loads the bundled synthetic VHH alignment automatically; click **Demo 2° Struct**, **Load AssayLink Demo**, and **ESPript Vector SVG**.
2. **Antibody & Tree**: Select any public WHO INN preset (e.g., Cetuximab VH, Caplacizumab VHH, Trastuzumab VH) and run **Number**, **Advise Humanization**, or **Build Tree from MSA** (`50× Bootstrap`).
3. **Cloning & MoClo**: Click **Load FigMOL Shortlist Sample** for batch cloning, switch to **3–6 Part MoClo / Gibson Bispecific** and click **Load Bispecific 5-Part Preset** for the built-in 5-part VHH-Fc preset, or open **Sanger Clone QC (96-Well / .ab1)** and click **Load 8-Well VHH QC Demo**.
4. **Plate & Order**: Click **Build Plate & CSV** to lay out verified constructs onto a 96/384-well Twist/IDT plate with Plate Map JSON export.

---

## Core Modules (100% Clean-Room Zero-GPL Stack)

### 1. High-Speed Web Canvas MSA, Wet-Lab Overlay & ESPript Publication Vector Engine
- **Vectorized Multi-Format Parsing**: Parses `FASTA`, `A3M` (structural lowercase-insertion detection that preserves soft-masked equal-length FASTA), `Stockholm (.sto)`, and `Clustal (.aln)` using NumPy uint8 matrices supporting **10,000+ sequences** at interactive frame rates in a virtualized HTML5 Canvas viewer.
- **AssayLink Wet-Lab Heatmap Overlay**: Maps CSV/JSON binding affinity (`Kd`/`IC50`/`EC50`, with exact censoring operators `<`/`>`), thermal stability (`Tm`), and monomer/SEC QC onto both the Canvas MSA strip and phylogenetic tree tips.
- **ESPript-Grade Publication Vector SVG**: One-click export of editable vector SVGs featuring strict 100% conserved columns (white bold on crimson red), framed physicochemical similarity columns (≥70%), vector α-helix coils & β-strand arrows (when secondary structure is supplied), and optional **AI/PLM overlay tracks** (`pLDDT`, MSA entropy conservation / user `ESMC`, `ProteinMPNN` recovery, and `IMGT CDR` brackets).
- **FigMOL Studio 3D Handoff**: Clicking any alignment column generates a `http://127.0.0.1:8765/?focus=Chain:Res` deep link and equivalent FigMOL MCP call; `seqclone export-figmol-annotations` exports a full per-residue JSON + CSV 3D annotation bundle (CDRs, Vernier positions, humanization sites, conservation).

### 2. Commercial-Safe Antibody / VHH Numbering, Humanization & Bootstrap Phylogram
- **IMGT / Chothia / Kabat Numbering**: Built-in clean-room MIT canonical anchor engine (`Cys23`, FR2 `W-x-[RQLK]-Q` `Trp41`, `Cys104`, `WGxG`/`FGxG`) implementing **IMGT CC BY-4.0** CDR definitions with explicit **VH vs. camelid VHH** discrimination via IMGT FR2 hallmarks (`42/49/50/52`) and light-chain (`VL`) support; automatically upgrades to user-installed **`ANARCI` (BSD-3-Clause) / `AbNumber` (MIT)** when available. Strictly excludes `AntPack` (ASL non-commercial) and `RIOT` (CC BY-NC 4.0).
- **Germline PSSM Humanness & 3-Tier Humanization Advisor**: Pure-MIT IMGT germline PSSM scoring and liability scan paired with a 3-tier (**Conservative / Balanced / Aggressive**) Foote–Winter Vernier back-mutation advisor that protects camelid VHH hallmarks (toggleable) and relays humanized panels directly into 96-well batch cloning FASTA.
- **Vectorized Phylogenetics**: Clean-room **Saitou–Nei Neighbor-Joining (NJ)** (default; optional `UPGMA`) on Poisson-corrected evolutionary distances (`-ln(1 - p)`) with optional **Bootstrap resampling** (`0..200` replicates) and wet-lab heatmap tracks, exporting standard **Newick (`.nwk`)** and vector **SVG phylograms**.

### 3. Clean-Room MIT Thermodynamic Primer Engine (Zero GPL `primer3`)
- Original MIT implementation of **SantaLucia & Hicks (2004)** unified nearest-neighbor duplex thermodynamics (ΔH°, ΔS°, ΔG°₃₇, self-complementary symmetry correction) paired with **Owczarzy et al. (2008)** monovalent Na⁺ / divalent Mg²⁺ / dNTP chelation salt corrections.
- Screens homopolymers, 3' GC clamps, hairpins, self-dimers, **3'-extensible self-dimers**, and forward/reverse hetero-dimers—eliminating GPL-2.0 `primer3`/`primer3-py` completely.

### 4. 96/384-Well Batch Cloning, 3–6 Part Multi-Part Assembly & SnapGene `.dna` Import
- **Multi-Host CAI Codon Optimizer & Synthesis De-Risker**: Deterministic host codon tables (`e_coli`, `human_hek293`, `cho`, `yeast`) with Sharp & Li (1987) geometric-mean CAI reporting and synonymous elimination of internal restriction sites (`BsaI`, `BsmBI`, `BbsI`, `SapI`, `EcoRI`, `BamHI`, `XhoI`, `NdeI`), `≥6 nt` homopolymers, 5'/3' primer-zone palindromes, and extreme 50 bp GC windows.
- **Overhang-Anchored Batch & 3–6 Part Seamless Assembly**: Supports `golden_gate_bsai`, `golden_gate_bsmbi`, and `gibson` across built-in expression vectors (`pET28a_gg`, `pcDNA34_gg`, and in-frame secretion fusion `pFUSE_Fc` with duplicate signal-peptide guards), plus **3–6 part Golden Gate (Potapov 4-nt overhang fidelity matrix)** and **Gibson** multi-part assembly. Performs **true physical ligated-plasmid ORF re-translation verification**, outputting annotated **GenBank (`.gb`)** records and circular **Plasmid Map SVGs**.
- **Read-Only Clean-Room SnapGene `.dna` Importer**: Pure-Python MIT binary TLV packet parser with pre-parse `<!DOCTYPE` / `<!ENTITY` blocking (XXE / Billion Laughs protection) and strict ASCII DNA validation; internal storage remains strictly open GenBank/JSON.

### 5. 96/384-Well Sanger Clone Verification QC & Dry-to-Wet Plate Ordering
- **Clean-Room MIT Sanger `.ab1` / FASTQ / FASTA QC**: Pure-Python ABIF `.ab1` chromatogram parser + Mott 5'/3' Phred quality trimming that aligns Sanger reads against expected ORFs, classifies `PASS_EXACT`, `SILENT_MUTATION`, `MISSENSE_MUTATION`, `FRAMESHIFT_OR_NONSENSE`, and `INCOMPLETE_COVERAGE`, recommends the best colony per construct, and exports a 96/384-well QC heatmap **SVG**, **CSV**, and **JSON**.
- **96/384-Well Plate Ordering (Twist Bioscience & IDT)**: Deterministic synthesis complexity pre-screen (`STANDARD` / `COMPLEX` / `NOT_ACCEPTED_RISK`), strict gating that blocks failed-ORF or high-risk constructs from order plates, spreadsheet formula-injection neutralization, Plate Map JSON (`seqclone_plate_map_v1`), and optional user-supplied OAuth Bearer token live complexity API check (hard-blocked under `--offline` / `SEQCLONE_OFFLINE=1`).

---

## Supported Inputs & Outputs

| Workflow | Accepted Inputs | Generated Outputs |
| :--- | :--- | :--- |
| **MSA & ESPript** | `FASTA`, `A3M`, `Stockholm (.sto)`, `Clustal (.aln)`, optional 2° structure string, optional AssayLink wet-lab CSV/JSON | Interactive Canvas view, editable ESPript publication vector `.svg`, FigMOL 3D deep-link & MCP payload |
| **Antibody & Phylogenetics** | Protein `VH` / `VL` / `VHH` sequence; aligned MSA + optional AssayLink wet-lab CSV/JSON | IMGT/Chothia/Kabat numbering JSON, 3-tier humanization cloning `.fasta` + plan `.json`, Newick `.nwk` + bootstrap phylogram `.svg`, FigMOL 3D annotation `.json` + `.csv` |
| **Primers & Batch / Multi-Part Cloning** | Protein FASTA shortlist, DNA insert (`≥24 bp`), 3–6 part JSON spec, or read-only SnapGene `.dna` file | Primer QC JSON, verified ligated-plasmid GenBank `.gb`, circular Plasmid Map `.svg`, multi-part assembly `.json` |
| **Sanger Clone QC** | `.ab1` chromatograms, `.fastq`, `.fasta`, or `.json` reads (single file or folder) + expected ORF `.fasta`/`.json` | Colony cherry-pick & per-well QC `.csv`, 96/384-well QC heatmap `.svg`, structured QC `.json` |
| **Dry-to-Wet Ordering** | Batch cloning output or coding DNA FASTA | Formula-safe Twist/IDT order `.csv`, `seqclone_plate_map_v1` `.json`, optional `--offline`-guarded vendor complexity report |

---

## Installation

### Prerequisites
- **Python**: `3.11`, `3.12`, or `3.13`
- **Node.js**: `20+` and `npm` (**only** required when building from source; prebuilt Python wheels on [GitHub Releases (`v0.2.0`)](https://github.com/cihebiyql/seqclone/releases/tag/v0.2.0) bundle compiled static frontend assets into `src/seqclone/static_ui/` with zero Node.js required at runtime)

### Option A: Install Prebuilt Wheel from GitHub Release `v0.2.0` (Zero Node.js Needed)
> **Note**: Do **not** run `pip install seqclone` from PyPI—that PyPI package name currently belongs to an unrelated third-party project (`bramantebio/seqclone`). Download the verified `.whl` and `SHA256SUMS.txt` directly from **[GitHub Release `v0.2.0`](https://github.com/cihebiyql/seqclone/releases/tag/v0.2.0)**:

```bash
# After downloading seqclone-0.2.0-py3-none-any.whl from GitHub Release v0.2.0:
pip install ./seqclone-0.2.0-py3-none-any.whl
seqclone version
seqclone open --offline
```

### Option B: Build & Install from Source
> Separate lines for Windows PowerShell 5.1, PowerShell 7+, Bash, and zsh compatibility (zero `&&` chaining):

```bash
git clone https://github.com/cihebiyql/seqclone.git
cd seqclone

# 1. Build the static React/Canvas Web Studio into src/seqclone/static_ui/
cd web
npm ci
npm run build
cd ..

# 2. Install SeqClone in editable mode (with dev/test tools)
pip install -e ".[dev]"
```

---

## CLI Reference

| Command | Description | Key Options |
| :--- | :--- | :--- |
| `seqclone version` | Print SeqClone version and MIT zero-GPL compliance mode | — |
| `seqclone open` | Launch local Web Studio on `127.0.0.1` (zero Node.js at runtime) | `--port 8766`, `--no-browser`, `--offline` |
| `seqclone msa <file>` | Parse FASTA/A3M/Stockholm/Clustal MSA and optionally export ESPript SVG | `--svg <out.svg>`, `--title`, `--block-width 60` |
| `seqclone antibody <seq>` | Commercial-safe VH/VL/VHH numbering & CDR extraction | `--scheme imgt\|chothia\|kabat` |
| `seqclone humanize <seq>` | 3-tier Foote–Winter Vernier antibody/VHH humanization & cloning FASTA | `--name`, `--germline`, `--preserve-vhh/--no-preserve-vhh`, `--out-dir` |
| `seqclone phylo <msa_file>` | Vectorized NJ/UPGMA phylogram with Bootstrap & wet-lab heatmap (`.nwk` + `.svg`) | `--out-dir`, `--stem`, `--method nj\|upgma`, `--max-taxa 60`, `--bootstrap 50`, `--wetlab` |
| `seqclone primers <dna>` | Clean-room MIT SantaLucia (2004) cloning primer designer | `--tm 60.0`, `--fwd-overhang`, `--rev-overhang` |
| `seqclone clone-batch <fasta>` | 96/384 batch codon optimization, assembly, ORF check & Twist/IDT CSV | `--out-dir`, `--stem`, `--host`, `--vector`, `--assembly`, `--tag`, `--vendor`, `--plate-format`, `--fill-order`, `--offline` |
| `seqclone assemble-multipart <json>` | 3–6 part Potapov Golden Gate or Gibson seamless assembly & GenBank | `--out-dir`, `--stem`, `--method`, `--host`, `--gibson-overlap 24`, `--vec-ovh5`, `--vec-ovh3` |
| `seqclone order-plate <dna_fasta>` | Screen DNA constructs and export 96/384-well Twist/IDT CSV & Plate Map JSON | `--out-dir`, `--stem`, `--vendor`, `--plate-format`, `--fill-order row\|col`, `--vector-name`, `--strict/--no-strict` |
| `seqclone verify-clones <reads>` | Verify Sanger `.ab1`/FASTQ/FASTA/JSON reads against expected ORFs (`.csv` + `.svg` + `.json`) | `--expected`, `--out-dir`, `--stem`, `--plate-format 96\|384`, `--q-cutoff 20` |
| `seqclone export-figmol-annotations <seq\|msa>` | Export SeqClone → FigMOL 3D residue annotation bundle (`.json` + `.csv`) | `--out-dir`, `--stem`, `--chain H`, `--auth-offset 0` |
| `seqclone mcp serve` | Run standard MCP server (`stdio` default or `streamable-http`) | `--transport stdio\|streamable-http` |
| `seqclone mcp install <client>` | Auto-configure SeqClone MCP server (with timestamped backup) | `workbuddy`, `claude`, `claude-code`, `cursor`, `--dry-run` |

### Quickstart Examples
```bash
# 1. Launch local Web Studio (strictly loopback 127.0.0.1)
seqclone open
seqclone open --offline        # Air-gapped mode (blocks all outbound vendor API calls)

# 2. Export an ESPript-grade publication vector SVG from the bundled synthetic VHH MSA
seqclone msa src/seqclone/samples/sample_msa_vhh.fasta --svg ./output/vhh_espript.svg --title "VHH Panel"

# 3. Number an antibody / VHH sequence under IMGT (CC BY-4.0)
seqclone antibody EVQLVESGGGLVQPGGSLRLSCAASGRTFSYNPMGWFRQAPGKGRELVAAISRTGGSTYYPDSVEGRFTISRDNAKRMVYLQMNSLRAEDTAVYYCAAAGVRAEDGRVRTLPSEYTFWGQGTQVTVSS --scheme imgt

# 4. Generate 3-tier humanization variants with Foote-Winter Vernier analysis
seqclone humanize QVQLKQSGPGLVQPSQSLSITCTVSGFSLTNYGVHWVRQSPGKGLEWLGVIWSGGNTDYNTPFTSRLSINKDNSKSQVFFKMNSLQSNDTAIYYCARALTYYDYEFAYWGQGTLVTVSA --name Cetuximab_VH --out-dir ./output

# 5. Build a Neighbor-Joining bootstrap phylogram (.nwk + .svg)
seqclone phylo src/seqclone/samples/sample_msa_vhh.fasta --out-dir ./output --stem vhh_tree --bootstrap 50

# 6. Design Golden Gate / Gibson PCR primers (zero GPL primer3)
seqclone primers ATGGCGAGCAGCCTGCTGAAAGCGCTGAAAGAAGCGCTGGCGAAAGGCGTGGATCCGGAAGAACTG --tm 60.0

# 7. Batch-clone a FigMOL Studio shortlisted FASTA directly into a 96-well Twist order plate
seqclone clone-batch src/seqclone/samples/sample_binders_12.fasta --out-dir ./output --host e_coli --vector pET28a_gg --vendor twist

# 8. Export FigMOL 3D residue annotations from an MSA or antibody sequence
seqclone export-figmol-annotations src/seqclone/samples/sample_msa_vhh.fasta --out-dir ./output --stem vhh_figmol --chain H
```

---

## MCP Server (8 Tools for AI Agents)

SeqClone ships a standard **Model Context Protocol (MCP)** server (`seqclone-mcp` / `python -m seqclone.mcp_server`) compatible with **WorkBuddy**, **Claude Code**, and **Cursor**.

### One-Click Installation
```bash
seqclone mcp install workbuddy
seqclone mcp install claude
seqclone mcp install cursor
# Preview the config change without writing to disk:
seqclone mcp install claude --dry-run
```

Or add manually to your client's MCP configuration:
```json
{
  "mcpServers": {
    "seqclone": {
      "command": "seqclone-mcp",
      "args": []
    }
  }
}
```

### Registered MCP Tools

| Tool Name | Description |
| :--- | :--- |
| `analyze_msa` | Parse FASTA/A3M/Stockholm/Clustal MSA (inline text or validated local sequence file) and optionally write an ESPript publication vector SVG. |
| `number_antibody` | Number a VH / VL / VHH sequence under `imgt`, `chothia`, or `kabat` with CDR1/2/3 annotations (commercial-safe, zero AntPack/RIOT). |
| `humanize_antibody` | Generate 3-tier Foote–Winter Vernier antibody/VHH humanization variants with germline PSSM humanness and optional cloning FASTA/plan JSON export. |
| `design_primers` | Design forward/reverse amplification or Golden Gate/Gibson overhang primers via clean-room MIT SantaLucia (2004) + Owczarzy (2008) thermodynamics. |
| `batch_clone_and_plate` | Run 96/384-well batch codon optimization, synthesis de-risking, Golden Gate/Gibson assembly, full-plasmid ORF verification, and Twist/IDT plate CSV + Plate Map JSON export (reporting `rejected_count` & `rejected`). |
| `assemble_multipart` | Design a 3–6 part seamless Golden Gate (Potapov 4-nt fidelity matrix) or Gibson multi-part construct with optional GenBank + JSON report export. |
| `verify_sanger_clones` | Verify Sanger sequencing reads (`.ab1`/FASTQ/FASTA/JSON or directory) against expected ORFs with Mott quality trimming and optional QC CSV/SVG/JSON export. |
| `figmol_deep_link` | Generate a `FigMOL Studio` 3D focus deep link and equivalent FigMOL MCP call for any `(chain, residue_seq)`. |

---

## Security, Privacy, Compliance & Discovery

- **Local-First Architecture**: FastAPI binds strictly to `127.0.0.1` with `TrustedHostMiddleware`, constant-time header-only `X-SeqClone-Token` verification, per-tab `X-SeqClone-Session` isolation, streaming request body caps, and `--offline` / `SEQCLONE_OFFLINE=1` air-gap enforcement. See [SECURITY.md](./SECURITY.md).
- **Automated Zero-GPL CI Gate**: Every commit and release runs `packaging/collect_third_party_notices.py --check` against `packaging/license_ci_policy.json`, auditing all Python dependencies, npm lockfile packages (including `devDependencies`), source imports, and patent/data boundaries, and verifying deterministic synchronization with [THIRD_PARTY_NOTICES.md](./THIRD_PARTY_NOTICES.md).
- **AI / Search Discovery Metadata**: Includes the static GitHub Pages showcase ([`https://cihebiyql.github.io/seqclone/`](https://cihebiyql.github.io/seqclone/)), machine-readable [`llms.txt`](./llms.txt), structured Schema.org JSON-LD (`WebSite` + `SoftwareApplication` + `SoftwareSourceCode`), Open Graph/Twitter metadata, and built-in `/robots.txt`, `/sitemap.xml`, and `/llms.txt` HTTP routes in the local web server. See [docs/geo-release-checklist.md](./docs/geo-release-checklist.md) for GitHub metadata and pre-release items.

### 4-Suite Local-First Protein Engineering Ecosystem

Explore the complete suite on the unified **[FigMOL Suite Portal (`bio.xueguo.us`)](https://bio.xueguo.us/)**:

| Suite Tool | Static Interactive Showcase | GitHub Repository |
| :--- | :--- | :--- |
| **FigMOL** | [cihebiyql.github.io/figmol](https://cihebiyql.github.io/figmol/) | [github.com/cihebiyql/figmol](https://github.com/cihebiyql/figmol) |
| **SeqClone** *(this repo)* | [cihebiyql.github.io/seqclone](https://cihebiyql.github.io/seqclone/) | [github.com/cihebiyql/seqclone](https://github.com/cihebiyql/seqclone) |
| **FigDock** | [cihebiyql.github.io/figdock](https://cihebiyql.github.io/figdock/) | [github.com/cihebiyql/figdock](https://github.com/cihebiyql/figdock) |
| **AssayLink** | [cihebiyql.github.io/assaylink](https://cihebiyql.github.io/assaylink/) | [github.com/cihebiyql/assaylink](https://github.com/cihebiyql/assaylink) |

## Citation & License

- Released under the **MIT License** — see [LICENSE](./LICENSE) and [THIRD_PARTY_NOTICES.md](./THIRD_PARTY_NOTICES.md).
- Sample & benchmark sequence attributions are documented in [src/seqclone/samples/ATTRIBUTION.md](./src/seqclone/samples/ATTRIBUTION.md).
- If you use SeqClone in academic work, please cite it using [CITATION.cff](./CITATION.cff).
