"""Unified Typer CLI (`seqclone`) for local Web Studio, MSA/ESPript, antibody numbering, 96/384 batch cloning & MCP."""

from __future__ import annotations

import json
import os
import threading
import time
import webbrowser
from pathlib import Path
from typing import Any, Literal

import typer
import uvicorn
from rich.console import Console

from seqclone._version import __version__
from seqclone.engine import SeqCloneEngine, atomic_write_text, validate_safe_out_dir, validate_safe_stem
from seqclone.mcp_server.server import build_mcp_server, install_mcp_config
from seqclone.science.cloning import translate_dna
from seqclone.science.primers import clean_dna
from seqclone.server.app import create_app

app = typer.Typer(name="seqclone", help="SeqClone — Local-first 1D MSA/ESPript, antibody numbering & 96/384 batch cloning CLI (MIT).")
mcp_app = typer.Typer(help="Start or install SeqClone MCP Server for WorkBuddy, Claude Code, and Cursor.")
app.add_typer(mcp_app, name="mcp")
console = Console()


@app.command("version")
def version_cmd() -> None:
    """Print SeqClone version and compliance mode."""
    console.print(f"seqclone {__version__} (MIT, zero GPL, local-first)")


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
        safe_dir = validate_safe_out_dir(svg_out.parent)
        safe_stem = validate_safe_stem(svg_out.stem)
        dest = atomic_write_text(safe_dir, f"{safe_stem}.svg", eng.render_espript(title=title, block_width=block_width))
        console.print(f"[green]ESPript SVG written:[/green] {dest}")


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
    host: str = typer.Option("auto", "--host"),
    vector: str = typer.Option("pET28a_gg", "--vector"),
    assembly: Literal["golden_gate_bsai", "golden_gate_bsmbi", "gibson"] = typer.Option("golden_gate_bsai", "--assembly"),
    tag: str = typer.Option("c_his6", "--tag"),
    vendor: Literal["twist", "idt"] = typer.Option("twist", "--vendor"),
    plate_format: int = typer.Option(96, "--plate-format"),
    fill_order: Literal["row", "col"] = typer.Option("row", "--fill-order"),
    offline: bool = typer.Option(False, "--offline", help="Block outbound vendor API calls"),
) -> None:
    """Run 96/384 batch codon optimization, de-risking, Golden Gate/Gibson assembly, ORF check & Twist/IDT plate CSV."""
    if offline:
        os.environ["SEQCLONE_OFFLINE"] = "1"
    safe_dir = validate_safe_out_dir(out_dir)
    safe_stem = validate_safe_stem(stem)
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
    if plate_format not in (96, 384):
        raise typer.BadParameter("plate-format must be 96 or 384.")
    pf: Literal[96, 384] = 384 if plate_format == 384 else 96
    plate = eng.build_order_plate(
        plate_format=pf, fill_order=fill_order, vendor=vendor, plate_name=safe_stem, strict=True
    )
    csv_p = atomic_write_text(safe_dir, f"{safe_stem}_{vendor}.csv", plate["order_csv"])
    atomic_write_text(
        safe_dir,
        f"{safe_stem}_plate_map.json",
        json.dumps(plate["assaylink_plate_map"], indent=2, ensure_ascii=False) + "\n",
    )
    gb_bundle = "\n".join(c["genbank"].rstrip("\n") for c in batch["constructs"]) + "\n"
    atomic_write_text(safe_dir, f"{safe_stem}_constructs.gb", gb_bundle)
    console.print(
        f"[bold green]Cloned {batch['count']} constructs[/bold green] (ORF 100% verified: {batch['all_orf_verified']}) -> {csv_p}"
    )


def _verify_raw_dna_orf(dna_seq: str) -> tuple[bool, str]:
    """Verify a raw coding DNA FASTA record has triplet length, valid start/translation, and no premature internal stop."""
    if len(dna_seq) < 24 or len(dna_seq) % 3 != 0:
        return False, ""
    aa = translate_dna(dna_seq, require_triplet=True)
    # Reject internal premature stop codons (a single terminal stop is permitted)
    if "*" in aa[:-1]:
        return False, aa
    return True, aa.rstrip("*")


def _parse_dna_fasta(text: str) -> list[dict[str, Any]]:
    """Parse multi-record DNA FASTA into validated ACGT construct records with explicit ORF screening."""
    records: list[dict[str, Any]] = []
    cur_id: str | None = None
    buf: list[str] = []

    def _add(rid: str, seq_raw: str) -> None:
        cleaned = clean_dna(seq_raw)
        orf_ok, prot = _verify_raw_dna_orf(cleaned)
        records.append(
            {
                "id": rid,
                "cds_dna": cleaned,
                "cds_bp": len(cleaned),
                "order_fragment_dna": cleaned,
                "protein_sequence": prot,
                "orf_verified": orf_ok,
            }
        )

    for line in text.replace("\r\n", "\n").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur_id is not None and buf:
                _add(cur_id, "".join(buf))
            tokens = s[1:].strip().split()
            cur_id = tokens[0] if tokens else f"Construct_{len(records) + 1}"
            buf = []
        else:
            buf.append(s)
    if cur_id is not None and buf:
        _add(cur_id, "".join(buf))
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
    strict: bool = typer.Option(True, "--strict/--no-strict", help="Reject unverified ORF or NOT_ACCEPTED_RISK sequences from plate CSV"),
) -> None:
    """Screen DNA constructs for synthesis complexity and export a 96/384-well Twist/IDT order CSV & plate map JSON."""
    if plate_format not in (96, 384):
        raise typer.BadParameter("plate-format must be 96 or 384.")
    safe_dir = validate_safe_out_dir(out_dir)
    safe_stem = validate_safe_stem(stem)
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
    csv_p = atomic_write_text(safe_dir, f"{safe_stem}_{vendor}.csv", plate["order_csv"])
    atomic_write_text(
        safe_dir,
        f"{safe_stem}_plate_map.json",
        json.dumps(plate["assaylink_plate_map"], indent=2, ensure_ascii=False) + "\n",
    )
    console.print(
        f"[bold green]Plated {plate['total_constructs']} construct(s)[/bold green] "
        f"(rejected: {plate['rejected_count']}, tiers: {plate['tier_counts']}) -> {csv_p}"
    )


@app.command("assemble-multipart")
def assemble_multipart(
    parts_json: Path = typer.Argument(..., help="JSON file containing a list of 3-6 assembly parts ({name, role, seq_type, sequence})"),
    out_dir: Path = typer.Option(Path("./output"), "--out-dir", "-o"),
    stem: str = typer.Option("multipart_construct", "--stem"),
    method: Literal["golden_gate_bsai", "golden_gate_bsmbi", "gibson"] = typer.Option("golden_gate_bsai", "--method"),
    host: str = typer.Option("human_hek293", "--host"),
    gibson_overlap: int = typer.Option(24, "--gibson-overlap"),
    vector_overhang_5: str | None = typer.Option(None, "--vec-ovh5", help="Optional 4-nt 5' destination vector sticky end"),
    vector_overhang_3: str | None = typer.Option(None, "--vec-ovh3", help="Optional 4-nt 3' destination vector sticky end"),
) -> None:
    """Design a 3-6 part Golden Gate (Potapov 4-nt fidelity) or Gibson multi-part seamless construct & GenBank."""
    safe_dir = validate_safe_out_dir(out_dir)
    safe_stem = validate_safe_stem(stem)
    parts_data = json.loads(parts_json.read_text(encoding="utf-8"))
    if isinstance(parts_data, dict) and "parts" in parts_data:
        parts_data = parts_data["parts"]
    eng = SeqCloneEngine()
    res = eng.run_multipart_assembly(
        parts=parts_data,
        method=method,
        host=host,
        assembly_name=safe_stem,
        gibson_overlap_bp=gibson_overlap,
        vector_overhang_5=vector_overhang_5,
        vector_overhang_3=vector_overhang_3,
    )
    gb_p = atomic_write_text(safe_dir, f"{safe_stem}.gb", res["genbank"])
    rep_p = atomic_write_text(
        safe_dir,
        f"{safe_stem}_assembly.json",
        json.dumps({k: v for k, v in res.items() if k not in ("genbank", "plasmid_svg")}, indent=2, ensure_ascii=False) + "\n",
    )
    console.print(
        f"[bold green]Assembled {res['part_count']}-part {method}[/bold green] "
        f"({res['assembled_bp']} bp, fidelity={res['expected_assembly_fidelity_pct']}%, ORF={res['orf_verified']}) -> {gb_p} ({rep_p})"
    )


@app.command()
def humanize(
    sequence: str = typer.Argument(..., help="Murine / chimeric / camelid antibody amino acid sequence"),
    name: str = typer.Option("Query_Ab", "--name", "-n"),
    target_germline: str | None = typer.Option(None, "--germline", "-g", help="Optional target human germline allele"),
    preserve_vhh_hallmarks: bool = typer.Option(True, "--preserve-vhh/--no-preserve-vhh"),
    out_dir: Path | None = typer.Option(None, "--out-dir", "-o", help="Optional directory to write cloning FASTA & plan JSON"),
) -> None:
    """Generate 3-tier antibody humanization variants with Foote-Winter Vernier back-mutation analysis & cloning FASTA."""
    eng = SeqCloneEngine()
    plan = eng.humanize_antibody(
        sequence=sequence,
        name=name,
        target_germline=target_germline,
        preserve_vhh_hallmarks=preserve_vhh_hallmarks,
    )
    if out_dir is not None:
        safe_dir = validate_safe_out_dir(out_dir)
        safe_stem = validate_safe_stem(plan["name"])
        fa_p = atomic_write_text(safe_dir, f"{safe_stem}_humanized.fasta", plan["cloning_fasta"])
        js_p = atomic_write_text(safe_dir, f"{safe_stem}_humanization_plan.json", json.dumps(plan, indent=2, ensure_ascii=False) + "\n")
        console.print(f"[green]Humanization FASTA & plan written:[/green] {fa_p}, {js_p}")
    summary = {
        "name": plan["name"],
        "chain_type": plan["chain_type"],
        "target_human_germline": plan["target_human_germline"],
        "wt_humanness_pct": plan["wt"]["humanness_pct"],
        "vernier_risk_count": plan["vernier_risk_count"],
        "variants": [
            {
                "tier": v["tier"],
                "mutations": v["mutation_count"],
                "humanness_pct": v["humanness_pct"],
                "delta": v["delta_humanness_pct"],
                "cdr_preserved": v["cdr_100pct_preserved"],
            }
            for v in plan["variants"]
        ],
    }
    console.print_json(json.dumps(summary, ensure_ascii=False))


@app.command()
def phylo(
    msa_file: Path = typer.Argument(..., help="Input MSA file (.fasta / .a3m / .sto / .aln)"),
    out_dir: Path = typer.Option(Path("./output"), "--out-dir", "-o"),
    stem: str = typer.Option("seqclone_tree", "--stem"),
    method: Literal["nj", "upgma"] = typer.Option("nj", "--method", "-m"),
    max_taxa: int = typer.Option(60, "--max-taxa"),
    bootstrap: int = typer.Option(50, "--bootstrap", "-b", help="Bootstrap resampling replicates (0..200)"),
    wetlab_file: Path | None = typer.Option(None, "--wetlab", help="Optional AssayLink CSV/JSON wet-lab overlay"),
) -> None:
    """Build a vectorized NJ/UPGMA phylogram with optional Bootstrap support & wet-lab heatmap, exporting .nwk + .svg."""
    safe_dir = validate_safe_out_dir(out_dir)
    safe_stem = validate_safe_stem(stem)
    eng = SeqCloneEngine()
    msa_txt = msa_file.read_text(encoding="utf-8")
    eng.run_msa(msa_txt)
    if wetlab_file is not None:
        eng.ingest_wetlab_overlay(wetlab_file.read_text(encoding="utf-8"))
    tree = eng.build_tree(max_taxa=max_taxa, method=method, bootstrap_replicates=bootstrap)
    nwk_p = atomic_write_text(safe_dir, f"{safe_stem}.nwk", tree["newick"] + "\n")
    svg_p = atomic_write_text(safe_dir, f"{safe_stem}.svg", tree["svg"])
    console.print(
        f"[bold green]{tree['method']}[/bold green] ({tree['taxa_count']} taxa, bootstrap={tree['bootstrap']['replicates']}x, "
        f"wetlab={tree['wetlab_matched_taxa']}) -> {nwk_p}, {svg_p}"
    )


@app.command("verify-clones")
def verify_clones(
    reads_path: Path = typer.Argument(..., help="Sanger reads file (.ab1/.fastq/.fasta/.json) or folder of .ab1/.fasta/.fastq files"),
    expected: Path = typer.Option(..., "--expected", "-e", help="Expected reference ORF constructs (.fasta or .json)"),
    out_dir: Path = typer.Option(Path("./output"), "--out-dir", "-o"),
    stem: str = typer.Option("sanger_qc", "--stem"),
    plate_format: int = typer.Option(96, "--plate-format"),
    q_cutoff: int = typer.Option(20, "--q-cutoff", help="Mott 5'/3' quality trim cutoff (Phred Q)"),
) -> None:
    """Verify Sanger clone sequencing reads (.ab1/FASTQ/FASTA) against expected ORFs & export 96/384 QC plate SVG + CSV."""
    if plate_format not in (96, 384):
        raise typer.BadParameter("plate-format must be 96 or 384.")
    if q_cutoff < 0 or q_cutoff > 60:
        raise typer.BadParameter("q-cutoff must be between 0 and 60.")
    if reads_path.is_symlink() or expected.is_symlink():
        raise typer.BadParameter("Refused symlink input path.")
    if not expected.exists() or not expected.is_file():
        raise typer.BadParameter(f"Expected constructs file not found: {expected}")
    max_text_bytes = 10 * 1024 * 1024
    max_ab1_bytes = 20 * 1024 * 1024
    max_dir_files = 768
    max_dir_total_bytes = 40 * 1024 * 1024
    if expected.stat().st_size > max_text_bytes:
        raise typer.BadParameter("Expected constructs file exceeds 10 MB CLI safety cap.")

    safe_dir = validate_safe_out_dir(out_dir)
    safe_stem = validate_safe_stem(stem)
    eng = SeqCloneEngine()

    from seqclone.science.sanger_qc import parse_sanger_reads_text

    parsed_reads: list[dict[str, Any]] = []
    if reads_path.is_dir():
        file_count = 0
        total_bytes = 0
        for child in sorted(reads_path.iterdir()):
            if child.is_symlink() or not child.is_file():
                continue
            suf = child.suffix.lower()
            if suf not in (".ab1", ".fasta", ".fa", ".fna", ".fastq", ".fq", ".seq", ".txt", ".json"):
                continue
            file_count += 1
            if file_count > max_dir_files:
                raise typer.BadParameter(f"Sanger reads directory exceeds {max_dir_files}-file CLI safety cap.")
            fsize = child.stat().st_size
            cap = max_ab1_bytes if suf == ".ab1" else max_text_bytes
            if fsize > cap:
                raise typer.BadParameter(f"Sanger file '{child.name}' exceeds CLI size cap ({fsize} bytes).")
            total_bytes += fsize
            if total_bytes > max_dir_total_bytes:
                raise typer.BadParameter("Sanger reads directory aggregate size exceeds 40 MB CLI safety cap.")
            if suf == ".ab1":
                parsed_reads.append(eng.parse_ab1(child.read_bytes(), filename_hint=child.name, q_cutoff=q_cutoff))
            else:
                parsed_reads.extend(parse_sanger_reads_text(child.read_text(encoding="utf-8"), q_cutoff=q_cutoff))
    elif reads_path.is_file():
        suf = reads_path.suffix.lower()
        fsize = reads_path.stat().st_size
        cap = max_ab1_bytes if suf == ".ab1" else max_text_bytes
        if fsize > cap:
            raise typer.BadParameter(f"Sanger reads file exceeds CLI size cap ({fsize} bytes).")
        if suf == ".ab1":
            parsed_reads.append(eng.parse_ab1(reads_path.read_bytes(), filename_hint=reads_path.name, q_cutoff=q_cutoff))
        else:
            parsed_reads.extend(parse_sanger_reads_text(reads_path.read_text(encoding="utf-8"), q_cutoff=q_cutoff))
    else:
        raise typer.BadParameter(f"Reads path not found: {reads_path}")

    pf: Literal[96, 384] = 384 if plate_format == 384 else 96
    res = eng.verify_sanger_clones(
        reads=parsed_reads or None,
        expected_text=expected.read_text(encoding="utf-8"),
        plate_format=pf,
        plate_name=safe_stem,
        q_cutoff=q_cutoff,
    )
    csv_p = atomic_write_text(safe_dir, f"{safe_stem}_sanger_qc.csv", res["report_csv"])
    svg_p = atomic_write_text(safe_dir, f"{safe_stem}_sanger_plate.svg", res["plate_svg"])
    js_p = atomic_write_text(
        safe_dir,
        f"{safe_stem}_sanger_qc.json",
        json.dumps({k: v for k, v in res.items() if k not in ("report_csv", "plate_svg")}, indent=2, ensure_ascii=False) + "\n",
    )
    console.print(
        f"[bold green]Verified {res['clones_verified']} clone(s)[/bold green] "
        f"(usable: {res['usable_clones']}/{res['clones_verified']} = {res['pass_rate_pct']}%, "
        f"counts: {res['status_counts']}) -> {csv_p}, {svg_p}, {js_p}"
    )


@app.command("export-figmol-annotations")
def export_figmol_annotations(
    sequence: str = typer.Argument(..., help="Antibody/VHH sequence or path to MSA FASTA"),
    out_dir: Path = typer.Option(Path("./output"), "--out-dir", "-o"),
    stem: str = typer.Option("figmol_annotations", "--stem"),
    chain: str = typer.Option("H", "--chain", "-c"),
    auth_offset: int = typer.Option(0, "--auth-offset"),
) -> None:
    """Export SeqClone -> FigMOL 3D residue annotation bundle (.json + .csv) with CDR, Vernier, humanization & conservation."""
    safe_dir = validate_safe_out_dir(out_dir)
    safe_stem = validate_safe_stem(stem)
    eng = SeqCloneEngine()
    cand = Path(sequence)
    if cand.exists() and cand.is_file():
        msa_res = eng.run_msa(cand.read_text(encoding="utf-8"))
        master_ungapped = msa_res["sequences"][0]["sequence"].replace("-", "").replace(".", "")
        bundle = eng.export_figmol_annotations(
            chain=chain, auth_seq_offset=auth_offset, construct_id=safe_stem, sequence=master_ungapped, include_msa=True
        )
    else:
        bundle = eng.export_figmol_annotations(
            chain=chain, auth_seq_offset=auth_offset, construct_id=safe_stem, sequence=sequence, include_msa=False
        )
    js_p = atomic_write_text(
        safe_dir,
        f"{safe_stem}.json",
        json.dumps({k: v for k, v in bundle.items() if k != "annotations_csv"}, indent=2, ensure_ascii=False) + "\n",
    )
    csv_p = atomic_write_text(safe_dir, f"{safe_stem}.csv", bundle["annotations_csv"])
    console.print(
        f"[bold green]FigMOL annotation bundle exported[/bold green] ({bundle['residue_count']} residues, "
        f"{len(bundle['figmol_custom_selections'])} selections) -> {js_p}, {csv_p}"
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
