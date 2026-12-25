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

from seqclone.engine import SeqCloneEngine, safe_child_path, validate_safe_out_dir, validate_safe_stem

_ALLOWED_SEQ_EXTENSIONS = {".fasta", ".fa", ".faa", ".fna", ".a3m", ".sto", ".aln", ".txt"}


def _read_safe_fasta_input(fasta_or_path: str) -> str:
    """Safely accept inline FASTA text or a local non-dotfile sequence file path.

    Blocks Windows UNC/extended device paths before touching the filesystem (prevents outbound SMB probes),
    as well as hidden dotfiles/dot-directories, non-sequence extensions, and protected OS/credential directories.
    """
    raw = fasta_or_path.strip()
    if "\n" not in fasta_or_path and not raw.startswith(">"):
        if raw.startswith(("\\\\?\\", "\\\\.\\", "\\\\", "//")):
            raise ValueError(f"Refused extended device or UNC network path: {raw}")
        if len(raw) < 260:
            p = Path(raw).expanduser()
            if p.exists() and p.is_file():
                resolved = p.resolve()
                # Block ALL hidden dotfiles / dot-directories (e.g. ~/.claude.json, ~/.ssh, ~/.aws) & non-sequence extensions!
                if any(part.startswith(".") for part in resolved.parts):
                    raise ValueError(f"Refused to read hidden dotfile/dot-directory path: {resolved.name}")
                if resolved.suffix.lower() not in _ALLOWED_SEQ_EXTENSIONS:
                    raise ValueError(
                        f"Refused to read non-sequence file extension '{resolved.suffix}'. "
                        f"Allowed: {sorted(_ALLOWED_SEQ_EXTENSIONS)}"
                    )
                validate_safe_out_dir(resolved.parent)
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
                safe_dir.mkdir(parents=True, exist_ok=True)
                dest = safe_child_path(safe_dir, f"{safe_stem}.svg")
                dest.write_text(eng.render_espript(title=safe_stem), encoding="utf-8", newline="\n")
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
        return eng.number_antibody(sequence=sequence, scheme=scheme)

    @mcp.tool()
    def design_primers(
        insert_dna: str,
        target_tm: float = 60.0,
        fwd_overhang: str = "",
        rev_overhang: str = "",
    ) -> dict[str, Any]:
        """Clean-room MIT SantaLucia (2004) + Owczarzy (2008) nearest-neighbor primer design (zero GPL primer3)."""
        return eng.design_primers(insert_dna=insert_dna, target_tm=target_tm, fwd_overhang=fwd_overhang, rev_overhang=rev_overhang)

    @mcp.tool()
    def batch_clone_and_plate(
        fasta_or_path: str,
        host: str = "e_coli",
        vector_id: str = "pET28a_gg",
        assembly_method: Literal["golden_gate_bsai", "golden_gate_bsmbi", "gibson"] = "golden_gate_bsai",
        fusion_tag: str = "c_his6",
        plate_format: Literal[96, 384] = 96,
        vendor: Literal["twist", "idt"] = "twist",
        out_dir: str | None = None,
        stem: str = "seqclone_order",
    ) -> dict[str, Any]:
        """96/384 batch codon optimization, synthesis de-risking, Golden Gate/Gibson assembly, ORF verification & Twist/IDT plate CSV."""
        text = _read_safe_fasta_input(fasta_or_path)
        with lock:
            batch = eng.run_batch_cloning(
                fasta_text=text,
                host=host,
                vector_id=vector_id,
                assembly_method=assembly_method,
                fusion_tag=fusion_tag,
            )
            plate = eng.build_order_plate(plate_format=plate_format, vendor=vendor, plate_name=stem)
        files: dict[str, str] = {}
        if out_dir:
            safe_dir = validate_safe_out_dir(out_dir)
            safe_stem = validate_safe_stem(stem)
            safe_dir.mkdir(parents=True, exist_ok=True)
            csv_p = safe_child_path(safe_dir, f"{safe_stem}_{vendor}.csv")
            map_p = safe_child_path(safe_dir, f"{safe_stem}_plate_map.json")
            csv_p.write_text(plate["order_csv"], encoding="utf-8", newline="\n")
            map_p.write_text(json.dumps(plate["assaylink_plate_map"], indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
            files = {"order_csv": str(csv_p), "plate_map_json": str(map_p)}
        return {
            "count": batch["count"],
            "all_orf_verified": batch["all_orf_verified"],
            "vendor": vendor,
            "plate_format": plate_format,
            "tier_counts": plate["tier_counts"],
            "rejected_count": plate["rejected_count"],
            "rejected": plate["rejected"],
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
    mcp = build_mcp_server()
    mcp.run(transport="stdio")


if __name__ == "__main__":
    main()
