# SeqClone

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/cihebiyql/seqclone/blob/main/LICENSE)
[![CI](https://img.shields.io/badge/CI-GitHub%20Actions-2088FF.svg)](https://github.com/cihebiyql/seqclone/actions/workflows/ci.yml)
[![Python 3.11+](https://img.shields.io/badge/Python-3.11%2B-3776AB.svg)](https://www.python.org/)
[![MCP 5 Tools](https://img.shields.io/badge/MCP-5%20Tools%20%7C%20Claude%20%7C%20Cursor%20%7C%20WorkBuddy-0EA5E9.svg)](https://modelcontextprotocol.io/)
[![Local First](https://img.shields.io/badge/Privacy-100%25%20Local--First%20127.0.0.1-10B981.svg)](https://github.com/cihebiyql/seqclone/blob/main/SECURITY.md)

**SeqClone** is an open-source, MIT-licensed, **local-first** workbench for 1D protein/DNA sequence analysis, publication-grade **ESPript vector MSA graphics**, commercial-safe **antibody / VHH numbering**, **Neighbor-Joining (NJ)** phylogenetics, clean-room **SantaLucia (2004) / Owczarzy (2008)** primer thermodynamics, **96/384-well batch cloning** (Golden Gate & Gibson), clean-room read-only **SnapGene `.dna`** import, and **dry-to-wet Twist/IDT plate ordering**—with **zero GPL / AGPL / non-commercial dependencies** enforced automatically on every CI run.

> **中文简介**：**SeqClone** 是一款开源（MIT、全栈零 GPL/AGPL/非商用依赖）、本地优先（`127.0.0.1` + 随机令牌 + `--offline` 断网模式）的 1D 序列与高通量克隆工作台，与姐妹套件 **FigMOL Studio** 共享同一本地优先范式。内置支持万条序列的 60fps Canvas MSA 与一键出版级 **ESPript 矢量 SVG**、商用合规抗体/纳米抗体编号（IMGT CC-BY-4.0 + 纯净室锚点引擎 + 可选 ANARCI/AbNumber）、**Neighbor-Joining (NJ)** 进化树、纯净室 MIT **SantaLucia (2004) + Owczarzy (2008)** 引物热力学引擎、**96/384 孔批量密码子优化与 Golden Gate/Gibson 组装**（100% 真实连接产物 ORF 重翻译验证）、纯净室 `.dna` TLV 只读导入、**Twist/IDT 下单 CSV** 生成与 **5 工具标准 MCP 服务**。

---

## Core Modules (100% Clean-Room Zero-GPL Stack)

### 1. High-Speed Web Canvas MSA & ESPript Publication Vector Engine
- **Vectorized Multi-Format Parsing**: Parses `FASTA`, `A3M` (structural lowercase-insertion detection that preserves soft-masked equal-length FASTA), `Stockholm (.sto)`, and `Clustal (.aln)` using NumPy uint8 matrices supporting **10,000+ sequences** at interactive 60fps in a virtualized HTML5 Canvas viewer.
- **ESPript-Grade Publication Vector SVG**: One-click export of editable Arial/Helvetica + monospace vector SVGs featuring strict 100% conserved columns (white bold on crimson red), framed physicochemical similarity columns (≥70%), vector α-helix coils & β-strand arrows (when secondary structure is supplied), and optional **AI/PLM overlay tracks** (`pLDDT`, MSA entropy conservation / user `ESMC`, `ProteinMPNN` recovery, and `IMGT CDR` brackets).
- **FigMOL Studio 3D Handoff**: Clicking any alignment column generates both a `http://127.0.0.1:8765/?focus=Chain:Res` deep link and an equivalent FigMOL MCP call to inspect that residue in 3D.

### 2. Commercial-Safe Antibody / VHH Numbering & Neighbor-Joining Phylogram
- **IMGT / Chothia / Kabat Numbering**: Built-in clean-room MIT canonical anchor engine (`Cys23`, FR2 `W-x-[RQLK]-Q` `Trp41`, `Cys104`, `WGxG`/`FGxG`) implementing **IMGT CC BY-4.0** CDR definitions with explicit **VH vs. camelid VHH** discrimination via IMGT FR2 hallmarks (`42/49/50/52`) and light-chain (`VL`) support; automatically upgrades to user-installed **`ANARCI` (BSD-3-Clause) / `AbNumber` (MIT)** when available. Strictly excludes `AntPack` (ASL non-commercial) and `RIOT` (CC BY-NC 4.0).
- **Lightweight Phylogenetics**: Clean-room **Saitou–Nei Neighbor-Joining (NJ)** (default, no strict molecular-clock assumption; optional `UPGMA`) on Poisson-corrected evolutionary distances (`-ln(1 - p)`), exporting standard **Newick (`.nwk`)** and vector **SVG phylograms**.

### 3. Clean-Room MIT Thermodynamic Primer Engine (Zero GPL `primer3`)
- Original MIT implementation of **SantaLucia & Hicks (2004)** unified nearest-neighbor duplex thermodynamics (ΔH°, ΔS°, ΔG°₃₇, self-complementary symmetry correction) paired with **Owczarzy et al. (2008)** monovalent Na⁺ / divalent Mg²⁺ / dNTP chelation salt corrections.
- Screens homopolymers, 3' GC clamps, hairpins, self-dimers, **3'-extensible self-dimers**, and forward/reverse hetero-dimers—eliminating GPL-2.0 `primer3`/`primer3-py` completely.

### 4. 96/384-Well Batch Cloning, Clean-Room `.dna` Import & Dry-to-Wet Ordering
- **Built-in Multi-Host CAI Codon Optimizer & Synthesis De-Risker**: Deterministic host codon tables (`e_coli`, `human_hek293`, `cho`, `yeast`) with genuine Sharp & Li (1987) geometric-mean CAI reporting and synonymous elimination of internal restriction sites (`BsaI`, `BsmBI`, `BbsI`, `SapI`, `EcoRI`, `BamHI`, `XhoI`, `NdeI`), `≥6 nt` homopolymers, and extreme 50 bp GC windows.
- **Overhang-Anchored Golden Gate & Gibson Assembly**: Supports `golden_gate_bsai`, `golden_gate_bsmbi`, and `gibson` across built-in expression vectors (`pET28a_gg`, `pcDNA34_gg`, and in-frame secretion fusion `pFUSE_Fc` with duplicate signal-peptide guards). Performs **true ligated-plasmid ORF re-translation verification** directly from the physical assembled plasmid sequence, outputting annotated **GenBank (`.gb`)** records and circular **Plasmid Map SVGs**.
- **Read-Only Clean-Room SnapGene `.dna` Importer**: Pure-Python MIT binary TLV packet parser with pre-parse `<!DOCTYPE` / `<!ENTITY` blocking (XXE / Billion Laughs protection) and strict ASCII DNA validation; internal storage remains strictly open GenBank/JSON.
- **96/384-Well Plate Ordering (Twist Bioscience & IDT)**: Deterministic synthesis complexity pre-screen (`STANDARD` / `COMPLEX` / `NOT_ACCEPTED_RISK`), strict gating that blocks failed-ORF or high-risk constructs from order plates, spreadsheet formula-injection neutralization, Plate Map JSON (`seqclone_plate_map_v1`), and optional user-supplied OAuth Bearer token live complexity API check (hard-blocked under `--offline` / `SEQCLONE_OFFLINE=1`).

---

## Installation

### Prerequisites
- **Python**: `3.11`, `3.12`, or `3.13`
- **Node.js**: `20+` and `npm` (**only** required when building from source; prebuilt Python wheels bundle compiled static frontend assets with zero Node.js required at runtime)

### Build & Install from Source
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
| `seqclone open` | Launch local Web Studio on `127.0.0.1` (zero Node.js at runtime) | `--port 8766`, `--no-browser`, `--offline` |
| `seqclone msa <file>` | Parse FASTA/A3M/Stockholm/Clustal MSA and optionally export ESPript SVG | `--svg <out.svg>`, `--title`, `--block-width 60` |
| `seqclone antibody <seq>` | Commercial-safe VH/VL/VHH numbering & CDR extraction | `--scheme imgt\|chothia\|kabat` |
| `seqclone primers <dna>` | Clean-room MIT SantaLucia (2004) cloning primer designer | `--tm 60.0`, `--fwd-overhang`, `--rev-overhang` |
| `seqclone clone-batch <fasta>` | 96/384 batch codon optimization, assembly, ORF check & Twist/IDT CSV | `--out-dir`, `--stem`, `--host`, `--vector`, `--assembly`, `--tag`, `--vendor`, `--plate-format`, `--offline` |
| `seqclone order-plate <dna_fasta>` | Screen DNA constructs and export 96/384-well Twist/IDT CSV & Plate Map JSON | `--out-dir`, `--stem`, `--vendor`, `--plate-format`, `--fill-order row\|col`, `--vector-name`, `--strict/--no-strict` |
| `seqclone mcp serve` | Run standard MCP server (`stdio` default or `streamable-http`) | `--transport stdio\|streamable-http` |
| `seqclone mcp install <client>` | Auto-configure SeqClone MCP server (with timestamped backup) | `workbuddy`, `claude`, `claude-code`, `cursor`, `--dry-run` |

### Quickstart Examples
```bash
# 1. Launch local Web Studio (strictly loopback 127.0.0.1)
seqclone open
seqclone open --offline        # Air-gapped mode (blocks all outbound vendor API calls)

# 2. Export an ESPript-grade publication vector SVG from any MSA
seqclone msa src/seqclone/samples/sample_msa_vhh.fasta --svg ./output/vhh_espript.svg --title "VHH Panel"

# 3. Number an antibody / VHH sequence under IMGT (CC BY-4.0)
seqclone antibody EVQLVESGGGLVQPGGSLRLSCAASGRTFSYNPMGWFRQAPGKGRELVAAISRTGGSTYYPDSVEGRFTISRDNAKRMVYLQMNSLRAEDTAVYYCAAAGVRAEDGRVRTLPSEYTFWGQGTQVTVSS --scheme imgt

# 4. Design Golden Gate / Gibson PCR primers (zero GPL primer3)
seqclone primers ATGGCGAGCAGCCTGCTGAAAGCGCTGAAAGAAGCGCTGGCGAAAGGCGTGGATCCGGAAGAACTG --tm 60.0

# 5. Batch-clone a FigMOL Studio shortlisted FASTA directly into a 96-well Twist order plate
seqclone clone-batch src/seqclone/samples/sample_binders_12.fasta --out-dir ./output --host e_coli --vector pET28a_gg --vendor twist

# 6. Plate an existing DNA FASTA directly into a 96/384-well IDT order CSV
seqclone order-plate ./output/constructs.fasta --out-dir ./output --vendor idt --plate-format 96
```

---

## MCP Server (5 Tools for AI Agents)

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
| `design_primers` | Design forward/reverse amplification or Golden Gate/Gibson overhang primers via clean-room MIT SantaLucia (2004) + Owczarzy (2008) thermodynamics. |
| `batch_clone_and_plate` | Run 96/384-well batch codon optimization, synthesis de-risking, Golden Gate/Gibson assembly, full-plasmid ORF verification, and Twist/IDT plate CSV + Plate Map JSON export (reporting `rejected_count` & `rejected`). |
| `figmol_deep_link` | Generate a `FigMOL Studio` 3D focus deep link and equivalent FigMOL MCP call for any `(chain, residue_seq)`. |

---

## Security, Privacy & License Compliance

- **Local-First Architecture**: FastAPI binds strictly to `127.0.0.1` with `TrustedHostMiddleware`, constant-time header-only `X-SeqClone-Token` verification, per-tab `X-SeqClone-Session` isolation, and `--offline` / `SEQCLONE_OFFLINE=1` air-gap enforcement. See [SECURITY.md](./SECURITY.md).
- **Automated Zero-GPL CI Gate**: Every commit and release runs `packaging/collect_third_party_notices.py --check` against `packaging/license_ci_policy.json`, auditing all Python dependencies, npm lockfile packages (including `devDependencies`), source imports, and patent/data boundaries, and verifying deterministic synchronization with [THIRD_PARTY_NOTICES.md](./THIRD_PARTY_NOTICES.md).
- **Sister Suite**: Pairs directly with [FigMOL](https://github.com/cihebiyql/figmol) for end-to-end 3D structure triage → 1D MSA/antibody/cloning → wet-lab DNA synthesis ordering.

## Citation & License

- Released under the **MIT License** — see [LICENSE](./LICENSE) and [THIRD_PARTY_NOTICES.md](./THIRD_PARTY_NOTICES.md).
- Sample & benchmark sequence attributions are documented in [src/seqclone/samples/ATTRIBUTION.md](./src/seqclone/samples/ATTRIBUTION.md).
- If you use SeqClone in academic work, please cite it using [CITATION.cff](./CITATION.cff).
