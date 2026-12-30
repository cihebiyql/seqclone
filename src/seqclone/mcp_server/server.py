"""Standard MCP Server (stdio / streamable-http) for SeqClone + WorkBuddy / Claude / Cursor installer."""

from __future__ import annotations

import json
import shutil
import sys
import threading
from datetime import datetime
from pathlib import Path
from typing import Any, Literal

try:
    from mcp.server.mcpserver import MCPServer
except ImportError:
    from mcp.server.fastmcp import FastMCP as MCPServer

from seqclone.engine import SeqCloneEngine, atomic_write_text, validate_safe_out_dir, validate_safe_stem

_ALLOWED_SEQ_EXTENSIONS = {".fasta", ".fa", ".faa", ".fna", ".a3m", ".sto", ".aln", ".txt"}
_ALLOWED_EXPECTED_EXTENSIONS = {".fasta", ".fa", ".fna", ".json", ".txt"}
_ALLOWED_SANGER_DIR_EXTENSIONS = {".ab1", ".fasta", ".fa", ".fna", ".fastq", ".fq", ".seq", ".json", ".txt"}
_MAX_MCP_FILE_BYTES = 10 * 1024 * 1024
_MAX_MCP_AB1_BYTES = 20 * 1024 * 1024
_MAX_MCP_SANGER_FILES = 768
_MAX_MCP_INLINE_CHARS = 10_000_000


def _load_safe_sanger_reads_input(
    reads_or_path: str, eng: SeqCloneEngine, q_cutoff: int = 20
) -> tuple[str | None, list[dict[str, Any]] | None]:
    """Accept inline FASTA/FASTQ/JSON Sanger reads OR a safe local file (.ab1/.fastq/.fasta/.json) OR directory of them."""
    if len(reads_or_path) > _MAX_MCP_INLINE_CHARS:
        raise ValueError(f"Inline Sanger reads input exceeds {_MAX_MCP_INLINE_CHARS:,} character cap.")
    raw = reads_or_path.strip()
    if "\n" not in reads_or_path and not raw.startswith((">", "@", "[", "{")):
        if raw.startswith(("\\\\?\\", "\\\\.\\", "\\\\", "//")):
            raise ValueError(f"Refused extended device or UNC network path: {raw}")
        if len(raw) < 260:
            p = Path(raw).expanduser()
            if p.is_symlink():
                raise ValueError(f"Refused to read symlink Sanger path: {p.name}")
            if p.exists():
                resolved = p.resolve()
                if any(part.startswith(".") for part in resolved.parts):
                    raise ValueError(f"Refused to read hidden dotfile/dot-directory path: {resolved.name}")
                if resolved.is_dir():
                    from seqclone.science.sanger_qc import parse_sanger_reads_text

                    validate_safe_out_dir(resolved)
                    parsed_reads: list[dict[str, Any]] = []
                    total_bytes = 0
                    file_count = 0
                    for child in sorted(resolved.iterdir()):
                        if child.is_symlink() or not child.is_file():
                            continue
                        if child.name.startswith("."):
                            continue
                        suf = child.suffix.lower()
                        if suf not in _ALLOWED_SANGER_DIR_EXTENSIONS:
                            continue
                        file_count += 1
                        if file_count > _MAX_MCP_SANGER_FILES:
                            raise ValueError(f"Sanger directory exceeds {_MAX_MCP_SANGER_FILES} files cap.")
                        fsize = child.stat().st_size
                        cap = _MAX_MCP_AB1_BYTES if suf == ".ab1" else _MAX_MCP_FILE_BYTES
                        if fsize > cap:
                            raise ValueError(f"Sanger file '{child.name}' exceeds local MCP size cap.")
                        total_bytes += fsize
                        if total_bytes > 40 * 1024 * 1024:
                            raise ValueError("Sanger directory total size exceeds 40 MB MCP cap.")
                        if suf == ".ab1":
                            parsed_reads.append(eng.parse_ab1(child.read_bytes(), filename_hint=child.name, q_cutoff=q_cutoff))
                        else:
                            parsed_reads.extend(parse_sanger_reads_text(child.read_text(encoding="utf-8"), q_cutoff=q_cutoff))
                    if not parsed_reads:
                        raise ValueError("No valid Sanger files (.ab1/.fastq/.fasta/.json) found in directory.")
                    return None, parsed_reads
                if resolved.is_file():
                    suf = resolved.suffix.lower()
                    if suf not in _ALLOWED_SANGER_DIR_EXTENSIONS:
                        raise ValueError(f"Refused non-Sanger file extension '{suf}'.")
                    validate_safe_out_dir(resolved.parent)
                    fsize = resolved.stat().st_size
                    cap = _MAX_MCP_AB1_BYTES if suf == ".ab1" else _MAX_MCP_FILE_BYTES
                    if fsize > cap:
                        raise ValueError(f"Sanger file exceeds local MCP size cap ({fsize} bytes).")
                    if suf == ".ab1":
                        return None, [eng.parse_ab1(resolved.read_bytes(), filename_hint=resolved.name, q_cutoff=q_cutoff)]
                    return resolved.read_text(encoding="utf-8"), None
    return reads_or_path, None


def _read_safe_fasta_input(fasta_or_path: str, allowed_extensions: set[str] | None = None) -> str:
    """Safely accept inline FASTA/JSON text or a local regular non-dotfile sequence file path (<=10 MB).

    Blocks Windows UNC/extended device paths before touching the filesystem (prevents outbound SMB probes),
    symlinks, hidden dotfiles/dot-directories, non-sequence extensions, oversized files, and protected OS/credential dirs.
    """
    exts = allowed_extensions if allowed_extensions is not None else _ALLOWED_SEQ_EXTENSIONS
    if len(fasta_or_path) > _MAX_MCP_INLINE_CHARS:
        raise ValueError(f"Inline sequence input exceeds {_MAX_MCP_INLINE_CHARS:,} character cap.")
    raw = fasta_or_path.strip()
    if "\n" not in fasta_or_path and not raw.startswith((">", "[", "{")):
        if raw.startswith(("\\\\?\\", "\\\\.\\", "\\\\", "//")):
            raise ValueError(f"Refused extended device or UNC network path: {raw}")
        if len(raw) < 260:
            p = Path(raw).expanduser()
            if p.is_symlink():
                raise ValueError(f"Refused to read symlink sequence path: {p.name}")
            if p.exists() and p.is_file():
                resolved = p.resolve()
                if any(part.startswith(".") for part in resolved.parts):
                    raise ValueError(f"Refused to read hidden dotfile/dot-directory path: {resolved.name}")
                if resolved.suffix.lower() not in exts:
                    raise ValueError(
                        f"Refused to read non-sequence file extension '{resolved.suffix}'. "
                        f"Allowed: {sorted(exts)}"
                    )
                validate_safe_out_dir(resolved.parent)
                fsize = resolved.stat().st_size
                if fsize > _MAX_MCP_FILE_BYTES:
                    raise ValueError(
                        f"Sequence file exceeds {_MAX_MCP_FILE_BYTES // (1024 * 1024)} MB local MCP cap ({fsize} bytes)."
                    )
                return resolved.read_text(encoding="utf-8")
    return fasta_or_path


def build_mcp_server(default_engine: SeqCloneEngine | None = None) -> MCPServer:
    lock = threading.RLock()
    eng = default_engine or SeqCloneEngine()
    mcp = MCPServer("seqclone")

    @mcp.tool()
    def analyze_msa(
        fasta_or_path: str,
        fmt: str = "auto",
        secondary_structure: str | None = None,
        svg_out_dir: str | None = None,
        stem: str = "espript_alignment",
    ) -> dict[str, Any]:
        """Analyze FASTA/A3M/Stockholm/Clustal MSA and optionally export an ESPript-grade publication vector SVG."""
        text = _read_safe_fasta_input(fasta_or_path)
        with lock:
            res = eng.run_msa(text=text, fmt=fmt, secondary_structure=secondary_structure, max_preview_sequences=50)
            svg_path = None
            if svg_out_dir:
                safe_dir = validate_safe_out_dir(svg_out_dir)
                safe_stem = validate_safe_stem(stem)
                dest = atomic_write_text(safe_dir, f"{safe_stem}.svg", eng.render_espript(title=safe_stem))
                svg_path = str(dest)
        return {
            "format": res["format"],
            "num_sequences": res["num_sequences"],
            "alignment_length": res["alignment_length"],
            "mean_identity_to_master_pct": res["mean_identity_to_master_pct"],
            "strict_conserved_columns": res["strict_conserved_columns"],
            "similar_columns": res["similar_columns"],
            "cdrs": res["tracks"]["cdrs"],
            "svg_path": svg_path,
        }

    @mcp.tool()
    def number_antibody(sequence: str, scheme: Literal["imgt", "chothia", "kabat"] = "imgt") -> dict[str, Any]:
        """Commercial-safe antibody/VHH numbering (IMGT CC-BY-4.0 + ANARCI BSD-3 / clean-room MIT anchors; zero AntPack/RIOT)."""
        if len(sequence) > 20_000:
            raise ValueError("Antibody sequence exceeds 20,000 character cap.")
        return eng.number_antibody(sequence=sequence, scheme=scheme)

    @mcp.tool()
    def design_primers(
        insert_dna: str,
        target_tm: float = 60.0,
        fwd_overhang: str = "",
        rev_overhang: str = "",
    ) -> dict[str, Any]:
        """Clean-room MIT SantaLucia (2004) + Owczarzy (2008) nearest-neighbor primer design (zero GPL primer3)."""
        if len(insert_dna) > 100_000:
            raise ValueError("Insert DNA exceeds 100,000 bp cap.")
        return eng.design_primers(
            insert_dna=insert_dna, target_tm=target_tm, fwd_overhang=fwd_overhang, rev_overhang=rev_overhang
        )

    @mcp.tool()
    def batch_clone_and_plate(
        fasta_or_path: str,
        host: str = "auto",
        vector_id: str = "pET28a_gg",
        assembly_method: Literal["golden_gate_bsai", "golden_gate_bsmbi", "gibson"] = "golden_gate_bsai",
        fusion_tag: str = "c_his6",
        plate_format: Literal[96, 384] = 96,
        fill_order: Literal["row", "col"] = "row",
        vendor: Literal["twist", "idt"] = "twist",
        out_dir: str | None = None,
        stem: str = "seqclone_order",
    ) -> dict[str, Any]:
        """96/384 batch codon optimization, synthesis de-risking, Golden Gate/Gibson assembly, ORF check & Twist/IDT plate CSV."""
        text = _read_safe_fasta_input(fasta_or_path)
        with lock:
            batch = eng.run_batch_cloning(
                fasta_text=text,
                host=host,
                vector_id=vector_id,
                assembly_method=assembly_method,
                fusion_tag=fusion_tag,
            )
            plate = eng.build_order_plate(
                plate_format=plate_format, fill_order=fill_order, vendor=vendor, plate_name=stem
            )
        files: dict[str, str] = {}
        if out_dir:
            safe_dir = validate_safe_out_dir(out_dir)
            safe_stem = validate_safe_stem(stem)
            csv_p = atomic_write_text(safe_dir, f"{safe_stem}_{vendor}.csv", plate["order_csv"])
            map_p = atomic_write_text(
                safe_dir,
                f"{safe_stem}_plate_map.json",
                json.dumps(plate["assaylink_plate_map"], indent=2, ensure_ascii=False) + "\n",
            )
            gb_bundle = "\n".join(c["genbank"].rstrip("\n") for c in batch["constructs"]) + "\n"
            gb_p = atomic_write_text(safe_dir, f"{safe_stem}_constructs.gb", gb_bundle)
            files = {"order_csv": str(csv_p), "plate_map_json": str(map_p), "genbank_bundle": str(gb_p)}
        return {
            "count": batch["count"],
            "host": batch["host"],
            "all_orf_verified": batch["all_orf_verified"],
            "all_primers_qc_passed": batch["all_primers_qc_passed"],
            "vendor": vendor,
            "plate_format": plate_format,
            "num_plates": plate["num_plates"],
            "tier_counts": plate["tier_counts"],
            "rejected_count": plate["rejected_count"],
            "rejected": plate["rejected"],
            "exported_files": files,
        }

    @mcp.tool()
    def assemble_multipart(
        parts: list[dict[str, Any]],
        method: Literal["golden_gate_bsai", "golden_gate_bsmbi", "gibson"] = "golden_gate_bsai",
        host: str = "human_hek293",
        assembly_name: str = "Bispecific_Construct",
        gibson_overlap_bp: int = 24,
        vector_overhang_5: str | None = None,
        vector_overhang_3: str | None = None,
        out_dir: str | None = None,
        stem: str = "multipart_assembly",
    ) -> dict[str, Any]:
        """Design a 3-6 part seamless Golden Gate (Potapov 4-nt fidelity matrix) or Gibson multi-part construct (zero GPL)."""
        with lock:
            res = eng.run_multipart_assembly(
                parts=parts,
                method=method,
                host=host,
                assembly_name=assembly_name,
                gibson_overlap_bp=gibson_overlap_bp,
                vector_overhang_5=vector_overhang_5,
                vector_overhang_3=vector_overhang_3,
            )
        files: dict[str, str] = {}
        if out_dir:
            safe_dir = validate_safe_out_dir(out_dir)
            safe_stem = validate_safe_stem(stem)
            gb_p = atomic_write_text(safe_dir, f"{safe_stem}.gb", res["genbank"])
            rep_p = atomic_write_text(
                safe_dir,
                f"{safe_stem}_assembly.json",
                json.dumps({k: v for k, v in res.items() if k not in ("genbank", "plasmid_svg")}, indent=2, ensure_ascii=False) + "\n",
            )
            files = {"genbank": str(gb_p), "assembly_json": str(rep_p)}
        return {
            "assembly_name": res["assembly_name"],
            "method": res["method"],
            "host": res["host"],
            "part_count": res["part_count"],
            "assembled_bp": res["assembled_bp"],
            "expected_protein_length": res["expected_protein_length"],
            "orf_verified": res["orf_verified"],
            "internal_enzyme_clean": res["internal_enzyme_clean"],
            "expected_assembly_fidelity_pct": res["expected_assembly_fidelity_pct"],
            "junctions": res["junctions"],
            "golden_gate_fidelity": res["golden_gate_fidelity"],
            "gibson_qc": res["gibson_qc"],
            "exported_files": files,
        }

    @mcp.tool()
    def humanize_antibody(
        sequence: str,
        name: str = "Query_Ab",
        target_germline: str | None = None,
        preserve_vhh_hallmarks: bool = True,
        out_dir: str | None = None,
        stem: str = "humanization_panel",
    ) -> dict[str, Any]:
        """Generate 3-tier antibody/VHH humanization variants with Foote-Winter Vernier back-mutation analysis & cloning FASTA."""
        if len(sequence) > 20_000:
            raise ValueError("Antibody sequence exceeds 20,000 character cap.")
        with lock:
            plan = eng.humanize_antibody(
                sequence=sequence,
                name=name,
                target_germline=target_germline,
                preserve_vhh_hallmarks=preserve_vhh_hallmarks,
            )
        files: dict[str, str] = {}
        if out_dir:
            safe_dir = validate_safe_out_dir(out_dir)
            safe_stem = validate_safe_stem(stem)
            fa_p = atomic_write_text(safe_dir, f"{safe_stem}.fasta", plan["cloning_fasta"])
            js_p = atomic_write_text(
                safe_dir, f"{safe_stem}_plan.json", json.dumps(plan, indent=2, ensure_ascii=False) + "\n"
            )
            files = {"cloning_fasta": str(fa_p), "plan_json": str(js_p)}
        return {
            "name": plan["name"],
            "chain_type": plan["chain_type"],
            "target_human_germline": plan["target_human_germline"],
            "wt_humanness_pct": plan["wt"]["humanness_pct"],
            "total_framework_diffs": plan["total_framework_diffs"],
            "vernier_risk_count": plan["vernier_risk_count"],
            "vhh_hallmark_diff_count": plan["vhh_hallmark_diff_count"],
            "variants": plan["variants"],
            "cloning_fasta": plan["cloning_fasta"],
            "exported_files": files,
        }

    @mcp.tool()
    def verify_sanger_clones(
        reads_or_path: str,
        expected_or_path: str | None = None,
        plate_format: Literal[96, 384] = 96,
        plate_name: str = "Sanger_QC_Plate",
        q_cutoff: int = 20,
        out_dir: str | None = None,
        stem: str = "sanger_qc",
    ) -> dict[str, Any]:
        """Verify Sanger sequencing reads (.ab1/FASTQ/FASTA/JSON or folder) against expected ORFs (clean-room MIT, zero GPL)."""
        if q_cutoff < 0 or q_cutoff > 60:
            raise ValueError("q_cutoff must be between 0 and 60.")
        reads_text, parsed_reads = _load_safe_sanger_reads_input(reads_or_path, eng, q_cutoff=q_cutoff)
        expected_text = (
            _read_safe_fasta_input(expected_or_path, allowed_extensions=_ALLOWED_EXPECTED_EXTENSIONS)
            if expected_or_path
            else None
        )
        with lock:
            res = eng.verify_sanger_clones(
                reads_text=reads_text,
                reads=parsed_reads,
                expected_text=expected_text,
                plate_format=plate_format,
                plate_name=plate_name,
                q_cutoff=q_cutoff,
            )
        files: dict[str, str] = {}
        if out_dir:
            safe_dir = validate_safe_out_dir(out_dir)
            safe_stem = validate_safe_stem(stem)
            csv_p = atomic_write_text(safe_dir, f"{safe_stem}_sanger_qc.csv", res["report_csv"])
            svg_p = atomic_write_text(safe_dir, f"{safe_stem}_sanger_plate.svg", res["plate_svg"])
            js_p = atomic_write_text(
                safe_dir,
                f"{safe_stem}_sanger_qc.json",
                json.dumps({k: v for k, v in res.items() if k not in ("report_csv", "plate_svg")}, indent=2, ensure_ascii=False) + "\n",
            )
            files = {"report_csv": str(csv_p), "plate_svg": str(svg_p), "report_json": str(js_p)}
        return {
            "plate_name": res["plate_name"],
            "plate_format": res["plate_format"],
            "total_reads_ingested": res["total_reads_ingested"],
            "unmatched_reads": res["unmatched_reads"],
            "off_plate_wells": res["off_plate_wells"],
            "clones_verified": res["clones_verified"],
            "usable_clones": res["usable_clones"],
            "pass_rate_pct": res["pass_rate_pct"],
            "constructs_with_usable_clone": res["constructs_with_usable_clone"],
            "total_constructs_tested": res["total_constructs_tested"],
            "status_counts": res["status_counts"],
            "recommended_clones": res["recommended_clones"],
            "clones": res["clones"],
            "exported_files": files,
        }

    @mcp.tool()
    def figmol_deep_link(chain: str, residue_seq: int, structure_path: str | None = None) -> dict[str, Any]:
        """Generate deep link & FigMOL MCP call to highlight a sequence residue in FigMOL Studio 3D."""
        return eng.figmol_link(chain=chain, residue_seq=residue_seq, structure_path=structure_path)

    return mcp


def get_mcp_config_snippet() -> dict[str, Any]:
    exe_dir = Path(sys.executable).parent
    seq_mcp = exe_dir / ("seqclone-mcp.exe" if sys.platform == "win32" else "seqclone-mcp")
    if seq_mcp.exists():
        return {"command": str(seq_mcp), "args": []}
    return {"command": sys.executable, "args": ["-m", "seqclone.mcp_server"]}


def install_mcp_config(client: str = "workbuddy", config_path_override: Path | None = None, dry_run: bool = False) -> dict[str, Any]:
    client_key = client.lower().strip()
    targets = {
        "workbuddy": Path.home() / ".workbuddy" / "mcp.json",
        "claude": Path.home() / ".claude.json",
        "claude-code": Path.home() / ".claude.json",
        "cursor": Path.home() / ".cursor" / "mcp.json",
    }
    target_path = config_path_override or targets.get(client_key)
    if target_path is None:
        raise ValueError(f"Unsupported client '{client}'. Supported: {', '.join(targets)}")
    snippet = get_mcp_config_snippet()
    existing: dict[str, Any] = {}
    backup_path: Path | None = None
    if target_path.exists():
        raw = target_path.read_text(encoding="utf-8")
        if raw.strip():
            existing = json.loads(raw)
        if not dry_run:
            ts = datetime.now().strftime("%Y%m%d_%H%M%S")
            backup_path = target_path.with_suffix(f".bak_{ts}.json")
            shutil.copy2(target_path, backup_path)
    if "mcpServers" not in existing or not isinstance(existing["mcpServers"], dict):
        existing["mcpServers"] = {}
    existing["mcpServers"]["seqclone"] = snippet
    if not dry_run:
        target_path.parent.mkdir(parents=True, exist_ok=True)
        target_path.write_text(json.dumps(existing, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return {
        "client": client_key,
        "config_path": str(target_path),
        "backup_path": str(backup_path) if backup_path else None,
        "entry": {"seqclone": snippet},
        "dry_run": dry_run,
    }


def main() -> None:
    import argparse

    from seqclone._version import __version__

    parser = argparse.ArgumentParser(
        prog="seqclone-mcp",
        description="SeqClone 8-tool local-first 1D sequence, antibody & batch cloning MCP stdio server (MIT, zero GPL).",
    )
    parser.add_argument("--version", action="version", version=f"seqclone-mcp {__version__}")
    parser.parse_args()
    mcp = build_mcp_server()
    mcp.run(transport="stdio")


if __name__ == "__main__":
    main()
