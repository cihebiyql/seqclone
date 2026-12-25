"""Unified Typer CLI (`seqclone`) for local Web Studio, MSA/ESPript, antibody numbering, 96/384 batch cloning & MCP."""

from __future__ import annotations

import json
import os
import threading
import time
import webbrowser
from pathlib import Path
from typing import Literal

import typer
import uvicorn
from rich.console import Console

from seqclone.engine import SeqCloneEngine, safe_child_path, validate_safe_out_dir, validate_safe_stem
from seqclone.mcp_server.server import build_mcp_server, install_mcp_config
from seqclone.science.primers import clean_dna
from seqclone.server.app import create_app

app = typer.Typer(name="seqclone", help="SeqClone — Local-first 1D MSA/ESPript, antibody numbering & 96/384 batch cloning CLI (MIT).")
mcp_app = typer.Typer(help="Start or install SeqClone MCP Server for WorkBuddy, Claude Code, and Cursor.")
app.add_typer(mcp_app, name="mcp")
console = Console()


@app.command("open")
def open_studio(
    port: int = typer.Option(8766, "--port", "-p", help="Localhost port (strictly binds 127.0.0.1)"),
    no_browser: bool = typer.Option(False, "--no-browser", help="Start server without launching browser"),
    offline: bool = typer.Option(False, "--offline", help="Block all outbound vendor API calls (100% air-gapped)"),
) -> None:
    """Launch the local SeqClone Web Studio (127.0.0.1 only, zero Node.js required)."""
    if offline:
        os.environ["SEQCLONE_OFFLINE"] = "1"
    engine = SeqCloneEngine()
    fastapi_app = create_app(engine=engine)
    url = f"http://127.0.0.1:{port}"
    console.print(f"[bold cyan]SeqClone[/bold cyan] running locally at [underline]{url}[/underline] (127.0.0.1 only, privacy-first)")
    if not no_browser:
        def _launch() -> None:
            time.sleep(0.5)
            webbrowser.open(url)

        threading.Thread(target=_launch, daemon=True).start()
    uvicorn.run(fastapi_app, host="127.0.0.1", port=port, log_level="warning")


@app.command()
def msa(
    msa_file: Path = typer.Argument(..., help="Input MSA file (.fasta / .a3m / .sto / .aln)"),
    svg_out: Path | None = typer.Option(None, "--svg", "-o", help="Export ESPript-grade publication vector SVG"),
    title: str = typer.Option("Sequence Alignment", "--title"),
    block_width: int = typer.Option(60, "--block-width"),
) -> None:
    """Analyze an MSA and export an ESPript-grade publication vector SVG."""
    eng = SeqCloneEngine()
    res = eng.run_msa(msa_file.read_text(encoding="utf-8"))
    console.print(
        f"[bold green]Parsed {res['num_sequences']} sequences × {res['alignment_length']} cols[/bold green] "
        f"(strict: {res['strict_conserved_columns']}, similar: {res['similar_columns']}, mean ID: {res['mean_identity_to_master_pct']}%)"
    )
    if svg_out is not None:
        svg_out.parent.mkdir(parents=True, exist_ok=True)
        svg_out.write_text(eng.render_espript(title=title, block_width=block_width), encoding="utf-8", newline="\n")
        console.print(f"[green]ESPript SVG written:[/green] {svg_out}")


@app.command()
def antibody(
    sequence: str = typer.Argument(..., help="VH / VL / VHH amino acid sequence"),
    scheme: Literal["imgt", "chothia", "kabat"] = typer.Option("imgt", "--scheme", "-s"),
) -> None:
    """Number an antibody / VHH sequence using commercial-safe IMGT (CC BY-4.0) / Chothia / Kabat."""
    eng = SeqCloneEngine()
    res = eng.number_antibody(sequence, scheme=scheme)
    summary = {k: v for k, v in res.items() if k != "numbering"}
    console.print_json(json.dumps(summary, ensure_ascii=False))


@app.command()
def primers(
    dna: str = typer.Argument(..., help="DNA insert sequence (>=24 bp)"),
    target_tm: float = typer.Option(60.0, "--tm"),
    fwd_overhang: str = typer.Option("", "--fwd-overhang"),
    rev_overhang: str = typer.Option("", "--rev-overhang"),
) -> None:
    """Design PCR/Gibson/Golden Gate primers with clean-room MIT SantaLucia (2004) thermodynamics (zero GPL primer3)."""
    eng = SeqCloneEngine()
    res = eng.design_primers(dna, target_tm=target_tm, fwd_overhang=fwd_overhang, rev_overhang=rev_overhang)
    console.print_json(json.dumps(res, ensure_ascii=False))


@app.command("clone-batch")
def clone_batch(
    fasta_file: Path = typer.Argument(..., help="Input protein FASTA (e.g. FigMOL Studio Lightroom shortlist)"),
    out_dir: Path = typer.Option(Path("./output"), "--out-dir", "-o"),
    stem: str = typer.Option("seqclone_plate", "--stem"),
    host: str = typer.Option("e_coli", "--host"),
    vector: str = typer.Option("pET28a_gg", "--vector"),
    assembly: Literal["golden_gate_bsai", "golden_gate_bsmbi", "gibson"] = typer.Option("golden_gate_bsai", "--assembly"),
    tag: str = typer.Option("c_his6", "--tag"),
    vendor: Literal["twist", "idt"] = typer.Option("twist", "--vendor"),
    plate_format: int = typer.Option(96, "--plate-format"),
    offline: bool = typer.Option(False, "--offline", help="Block outbound vendor API calls"),
) -> None:
    """Run 96/384 batch codon optimization, de-risking, Golden Gate/Gibson assembly, ORF check & Twist/IDT plate CSV."""
    if offline:
        os.environ["SEQCLONE_OFFLINE"] = "1"
    safe_dir = validate_safe_out_dir(out_dir)
    safe_stem = validate_safe_stem(stem)
    safe_dir.mkdir(parents=True, exist_ok=True)
    eng = SeqCloneEngine()
    batch = eng.run_batch_cloning(
        fasta_text=fasta_file.read_text(encoding="utf-8"),
        host=host,
        vector_id=vector,
        assembly_method=assembly,
        fusion_tag=tag,
    )
    if not batch["all_orf_verified"]:
        console.print("[bold red]ERROR: One or more constructs failed ORF/restriction verification. Refusing to write order CSV.[/bold red]")
        raise typer.Exit(code=1)
    pf: Literal[96, 384] = 384 if plate_format == 384 else 96
    plate = eng.build_order_plate(plate_format=pf, vendor=vendor, plate_name=safe_stem, strict=True)
    csv_p = safe_child_path(safe_dir, f"{safe_stem}_{vendor}.csv")
    map_p = safe_child_path(safe_dir, f"{safe_stem}_plate_map.json")
    csv_p.write_text(plate["order_csv"], encoding="utf-8", newline="\n")
    map_p.write_text(json.dumps(plate["assaylink_plate_map"], indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    console.print(
        f"[bold green]Cloned {batch['count']} constructs[/bold green] (ORF 100% verified: {batch['all_orf_verified']}) -> {csv_p}"
    )


def _parse_dna_fasta(text: str) -> list[dict[str, str]]:
    """Parse multi-record DNA FASTA into validated ACGT construct records."""
    records: list[dict[str, str]] = []
    cur_id: str | None = None
    buf: list[str] = []
    for line in text.replace("\r\n", "\n").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur_id is not None and buf:
                records.append({"id": cur_id, "order_fragment_dna": clean_dna("".join(buf))})
            cur_id = s[1:].strip().split()[0] or f"Construct_{len(records) + 1}"
            buf = []
        else:
            buf.append(s)
    if cur_id is not None and buf:
        records.append({"id": cur_id, "order_fragment_dna": clean_dna("".join(buf))})
    if not records:
        raise ValueError("No DNA FASTA records found in input file.")
    return records


@app.command("order-plate")
def order_plate(
    dna_fasta: Path = typer.Argument(..., help="Input DNA FASTA of constructs to assign to a 96/384-well order plate"),
    out_dir: Path = typer.Option(Path("./output"), "--out-dir", "-o"),
    stem: str = typer.Option("seqclone_plate", "--stem"),
    vendor: Literal["twist", "idt"] = typer.Option("twist", "--vendor"),
    plate_format: int = typer.Option(96, "--plate-format"),
    fill_order: Literal["row", "col"] = typer.Option("row", "--fill-order"),
    vector_name: str = typer.Option("Custom_Vector", "--vector-name"),
    strict: bool = typer.Option(True, "--strict/--no-strict", help="Reject NOT_ACCEPTED_RISK sequences from plate CSV"),
) -> None:
    """Screen DNA constructs for synthesis complexity and export a 96/384-well Twist/IDT order CSV & plate map JSON."""
    safe_dir = validate_safe_out_dir(out_dir)
    safe_stem = validate_safe_stem(stem)
    safe_dir.mkdir(parents=True, exist_ok=True)
    constructs = _parse_dna_fasta(dna_fasta.read_text(encoding="utf-8"))
    eng = SeqCloneEngine()
    pf: Literal[96, 384] = 384 if plate_format == 384 else 96
    plate = eng.build_order_plate(
        plate_format=pf,
        fill_order=fill_order,
        vendor=vendor,
        plate_name=safe_stem,
        strict=strict,
        constructs_override=constructs,
        vector_name_override=vector_name,
    )
    csv_p = safe_child_path(safe_dir, f"{safe_stem}_{vendor}.csv")
    map_p = safe_child_path(safe_dir, f"{safe_stem}_plate_map.json")
    csv_p.write_text(plate["order_csv"], encoding="utf-8", newline="\n")
    map_p.write_text(json.dumps(plate["assaylink_plate_map"], indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    console.print(
        f"[bold green]Plated {plate['total_constructs']} construct(s)[/bold green] "
        f"(rejected: {plate['rejected_count']}, tiers: {plate['tier_counts']}) -> {csv_p}"
    )


@mcp_app.command("serve")
def mcp_serve(transport: str = typer.Option("stdio", "--transport")) -> None:
    mcp = build_mcp_server()
    mcp.run(transport=transport)


@mcp_app.command("install")
def mcp_install(
    client: str = typer.Argument("workbuddy"),
    dry_run: bool = typer.Option(False, "--dry-run"),
) -> None:
    console.print_json(json.dumps(install_mcp_config(client=client, dry_run=dry_run), ensure_ascii=False))


if __name__ == "__main__":
    app()
