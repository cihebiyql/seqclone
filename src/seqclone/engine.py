"""Core SeqCloneEngine + local-first path/stem security validators & atomic file writes."""

from __future__ import annotations

import hashlib
import os
import re
import tempfile
from pathlib import Path
from typing import Any, Literal

from seqclone.compiler.espript_svg import render_espript_svg
from seqclone.science.antibody import detect_antibody_backends, number_antibody_sequence
from seqclone.science.cloning import (
    BUILTIN_VECTORS,
    FUSION_TAGS,
    HOST_CODON_TABLES,
    clone_batch_from_fasta,
    detect_cloning_backends,
)
from seqclone.science.figmol_bridge import build_figmol_annotation_bundle
from seqclone.science.humanization import advise_humanization
from seqclone.science.msa import analyze_msa, build_figmol_3d_deep_link, generate_benchmark_msa_fasta
from seqclone.science.multipart import BISPECIFIC_VHH_FC_PRESET, assemble_multipart_construct
from seqclone.science.phylo import build_upgma_tree
from seqclone.science.primers import design_cloning_primers, evaluate_primer
from seqclone.science.snapgene_io import read_snapgene_dna
from seqclone.science.vendor_order import build_plate_order, check_vendor_api_complexity
from seqclone.science.wetlab_overlay import DEMO_VHH_WETLAB_CSV, map_wetlab_to_sequences, parse_wetlab_assay_data

FORBIDDEN_SYSTEM_PREFIXES = (
    Path("C:/Windows"),
    Path("C:/Program Files"),
    Path("C:/Program Files (x86)"),
    Path("/etc"),
    Path("/usr"),
    Path("/bin"),
    Path("/sbin"),
    Path("/var/log"),
    Path("/var/lib"),
    Path("/var/run"),
    Path("/System"),
    Path("/Library"),
    Path.home() / ".ssh",
    Path.home() / ".aws",
    Path.home() / ".azure",
    Path.home() / ".gnupg",
    Path.home() / ".kube",
    Path.home() / ".docker",
    Path.home() / ".claude",
    Path.home() / ".claude.json",
    Path.home() / ".workbuddy",
    Path.home() / ".cursor",
    Path.home() / ".config",
)

SAFE_STEM_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$")
SAMPLES_DIR = Path(__file__).resolve().parent / "samples"


def validate_safe_out_dir(out_dir: str | Path) -> Path:
    raw = str(out_dir).strip()
    if not raw:
        raise ValueError("Output directory path cannot be empty.")
    if raw.startswith(("\\\\?\\", "\\\\.\\", "\\\\", "//")):
        raise ValueError(f"Refused extended device or UNC network path: {out_dir}")
    resolved = Path(raw).expanduser().resolve()
    if str(resolved).startswith(("\\\\?\\", "\\\\.\\", "\\\\")):
        raise ValueError(f"Refused extended device or UNC resolved path: {resolved}")
    for bad in FORBIDDEN_SYSTEM_PREFIXES:
        try:
            bad_res = bad.expanduser().resolve()
            if resolved == bad_res or bad_res in resolved.parents:
                raise ValueError(f"Refused protected system/credential directory: {resolved}")
        except OSError:
            continue
    return resolved


def validate_safe_stem(stem: str) -> str:
    clean = stem.strip()
    if not clean or ".." in clean or "/" in clean or "\\" in clean or not SAFE_STEM_RE.match(clean):
        raise ValueError(f"Invalid output stem '{stem}'.")
    return clean


def safe_child_path(out_dir: Path, filename: str) -> Path:
    base = out_dir.resolve()
    candidate = (base / filename).resolve()
    if candidate.parent != base:
        raise ValueError(f"Refused path traversal outside output directory: {filename}")
    return candidate


def atomic_write_text(out_dir: str | Path, filename: str, content: str) -> Path:
    """Validate target directory & filename, block symlink/hardlink attacks, and write atomically via temp+replace."""
    safe_dir = validate_safe_out_dir(out_dir)
    if safe_dir.exists() and safe_dir.is_symlink():
        raise ValueError(f"Refused symlink output directory: {safe_dir}")
    safe_dir.mkdir(parents=True, exist_ok=True)
    dest = safe_child_path(safe_dir, filename)
    raw_dest = safe_dir / filename
    if raw_dest.is_symlink():
        raise ValueError(f"Refused to overwrite symlink destination: {filename}")
    if raw_dest.exists():
        st = raw_dest.lstat()
        if st.st_nlink > 1:
            raise ValueError(f"Refused to overwrite hardlinked destination: {filename}")

    tmp_path: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            newline="\n",
            dir=str(safe_dir),
            prefix=".seqclone_tmp_",
            suffix=".tmp",
            delete=False,
        ) as tf:
            tmp_path = Path(tf.name)
            tf.write(content)
            tf.flush()
            os.fsync(tf.fileno())
        os.replace(str(tmp_path), str(dest))
        tmp_path = None
        return dest
    finally:
        if tmp_path is not None and tmp_path.exists():
            try:
                tmp_path.unlink()
            except OSError:
                pass


class SeqCloneEngine:
    """Single-source-of-truth engine shared by SeqClone Web Studio, CLI, and MCP Server."""

    def __init__(self) -> None:
        self.last_msa: dict[str, Any] | None = None
        self.last_msa_text: str = ""
        self.last_msa_fingerprint: str = ""
        self.last_batch: dict[str, Any] | None = None
        self.last_plate: dict[str, Any] | None = None
        self.last_wetlab: dict[str, Any] | None = None
        self.last_wetlab_msa_fp: str = ""
        self.last_multipart: dict[str, Any] | None = None
        self.last_antibody: dict[str, Any] | None = None
        self.last_humanization: dict[str, Any] | None = None

    def catalog_info(self) -> dict[str, Any]:
        return {
            "hosts": list(HOST_CODON_TABLES.keys()),
            "vectors": {
                k: {
                    "name": v["name"],
                    "host": v["host"],
                    "compatible_hosts": list(v["compatible_hosts"]),
                    "resistance": v["resistance"],
                    "promoter": v["promoter"],
                }
                for k, v in BUILTIN_VECTORS.items()
            },
            "fusion_tags": list(FUSION_TAGS.keys()),
            "antibody_backends": detect_antibody_backends(),
            "cloning_backends": detect_cloning_backends(),
            "multipart_preset": BISPECIFIC_VHH_FC_PRESET,
            "demo_wetlab_csv": DEMO_VHH_WETLAB_CSV,
            "samples": [p.name for p in sorted(SAMPLES_DIR.glob("*.fasta")) if not p.is_symlink()]
            if SAMPLES_DIR.exists()
            else [],
        }

    def load_sample_text(self, sample_name: str) -> str:
        safe = Path(sample_name).name
        if not safe or safe != sample_name.strip():
            raise FileNotFoundError(f"Invalid sample name '{sample_name}'.")
        cand = SAMPLES_DIR / safe
        if cand.is_symlink() or not cand.exists() or not cand.is_file():
            raise FileNotFoundError(f"Sample '{sample_name}' not found.")
        if cand.resolve().parent != SAMPLES_DIR.resolve():
            raise FileNotFoundError(f"Sample '{sample_name}' escaped samples directory.")
        return cand.read_text(encoding="utf-8")

    def run_msa(
        self,
        text: str,
        fmt: str = "auto",
        secondary_structure: str | None = None,
        plddt_track: list[float] | None = None,
        esmc_entropy_track: list[float] | None = None,
        mpnn_recovery_track: list[float] | None = None,
        max_preview_sequences: int = 500,
    ) -> dict[str, Any]:
        fp = hashlib.sha256(text.encode("utf-8", errors="replace")).hexdigest()[:16]
        if fp != self.last_msa_fingerprint:
            # Clear stale wet-lab overlay whenever a different MSA is loaded (R2-03)
            self.last_wetlab = None
            self.last_wetlab_msa_fp = ""
        self.last_msa_text = text
        self.last_msa_fingerprint = fp
        res = analyze_msa(
            text=text,
            fmt=fmt,
            secondary_structure=secondary_structure,
            plddt_track=plddt_track,
            esmc_entropy_track=esmc_entropy_track,
            mpnn_recovery_track=mpnn_recovery_track,
            max_preview_sequences=max_preview_sequences,
        )
        self.last_msa = res
        return res

    def run_benchmark_msa(self, num_sequences: int = 10000, length: int = 120) -> dict[str, Any]:
        fasta = generate_benchmark_msa_fasta(num_sequences=num_sequences, length=length)
        return self.run_msa(fasta, fmt="fasta", max_preview_sequences=num_sequences)

    def render_espript(
        self,
        title: str = "SeqClone Alignment",
        block_width: int = 60,
        max_sequences: int = 24,
        show_plm_tracks: bool = True,
        msa_text: str | None = None,
        secondary_structure: str | None = None,
    ) -> str:
        if msa_text is not None and msa_text.strip():
            self.run_msa(text=msa_text, secondary_structure=secondary_structure, max_preview_sequences=max(50, max_sequences))
        if self.last_msa is None:
            raise RuntimeError("No MSA loaded yet. Call run_msa first or supply msa_text.")
        return render_espript_svg(
            self.last_msa,
            title=title,
            block_width=block_width,
            max_sequences=max_sequences,
            show_plm_tracks=show_plm_tracks,
        )

    def number_antibody(self, sequence: str, scheme: Literal["imgt", "chothia", "kabat"] = "imgt") -> dict[str, Any]:
        res = number_antibody_sequence(sequence, scheme=scheme)
        self.last_antibody = res
        return res

    def humanize_antibody(
        self,
        sequence: str,
        name: str = "Query_Ab",
        target_germline: str | None = None,
        preserve_vhh_hallmarks: bool = True,
    ) -> dict[str, Any]:
        res = advise_humanization(
            sequence=sequence,
            name=name,
            target_germline=target_germline,
            preserve_vhh_hallmarks=preserve_vhh_hallmarks,
        )
        self.last_humanization = res
        return res

    def build_tree(
        self,
        msa_text: str | None = None,
        max_taxa: int = 60,
        method: Literal["nj", "upgma"] = "nj",
        wetlab_by_taxon: dict[str, dict[str, Any]] | None = None,
        bootstrap_replicates: int = 0,
        bootstrap_seed: int = 42,
    ) -> dict[str, Any]:
        src = msa_text if msa_text is not None else self.last_msa_text
        if not src:
            raise RuntimeError("Provide MSA text or load an MSA before building a tree.")
        wl: dict[str, dict[str, Any]] | None
        if wetlab_by_taxon is not None:
            wl = wetlab_by_taxon
        else:
            src_fp = hashlib.sha256(src.encode("utf-8", errors="replace")).hexdigest()[:16]
            wl = (
                self.last_wetlab.get("by_sequence_id")
                if (self.last_wetlab is not None and self.last_wetlab_msa_fp == src_fp and src_fp != "")
                else None
            )
        return build_upgma_tree(
            src,
            max_taxa=max_taxa,
            method=method,
            wetlab_by_taxon=wl,
            bootstrap_replicates=bootstrap_replicates,
            bootstrap_seed=bootstrap_seed,
        )

    def export_figmol_annotations(
        self,
        chain: str = "H",
        auth_seq_offset: int = 0,
        construct_id: str = "SeqClone_Query",
        structure_path: str | None = None,
        sequence: str | None = None,
        include_msa: bool = True,
        include_humanization: bool = True,
    ) -> dict[str, Any]:
        ab_res = self.last_antibody
        hum_res = self.last_humanization if include_humanization else None
        if sequence and sequence.strip():
            ab_res = number_antibody_sequence(sequence, scheme="imgt")
            if include_humanization and ab_res.get("is_antibody"):
                hum_res = advise_humanization(sequence, name=construct_id)
        wl_rec = None
        if self.last_wetlab:
            by_sid = self.last_wetlab.get("by_sequence_id") or {}
            wl_rec = by_sid.get(construct_id) or (
                by_sid.get(str(self.last_msa["sequences"][0]["id"]))
                if (self.last_msa and self.last_msa.get("sequences"))
                else None
            )
        return build_figmol_annotation_bundle(
            chain=chain,
            auth_seq_offset=auth_seq_offset,
            construct_id=construct_id,
            structure_path=structure_path,
            msa_analysis=self.last_msa if include_msa else None,
            antibody_result=ab_res,
            humanization_plan=hum_res,
            wetlab_record=wl_rec,
        )

    def ingest_wetlab_overlay(
        self,
        text: str,
        sequence_ids: list[str] | None = None,
        plate_map: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        parsed = parse_wetlab_assay_data(text)
        sids = sequence_ids
        if sids is None and self.last_msa is not None:
            sids = [str(s["id"]) for s in self.last_msa.get("sequences", [])]
        pm = plate_map if plate_map is not None else (
            self.last_plate.get("assaylink_plate_map") if self.last_plate else None
        )
        mapped = map_wetlab_to_sequences(parsed, sequence_ids=sids or [], plate_map=pm)
        self.last_wetlab = mapped
        self.last_wetlab_msa_fp = self.last_msa_fingerprint
        return mapped

    def run_multipart_assembly(
        self,
        parts: list[dict[str, Any]],
        method: Literal["golden_gate_bsai", "golden_gate_bsmbi", "gibson"] = "golden_gate_bsai",
        host: str = "human_hek293",
        assembly_name: str = "Bispecific_Construct",
        gibson_overlap_bp: int = 24,
        target_tm: float = 60.0,
        vector_overhang_5: str | None = None,
        vector_overhang_3: str | None = None,
    ) -> dict[str, Any]:
        res = assemble_multipart_construct(
            parts=parts,
            method=method,
            host=host,
            assembly_name=assembly_name,
            gibson_overlap_bp=gibson_overlap_bp,
            target_tm=target_tm,
            vector_overhang_5=vector_overhang_5,
            vector_overhang_3=vector_overhang_3,
        )
        self.last_multipart = res
        return res

    def evaluate_primer(
        self,
        seq: str,
        oligo_conc_nm: float = 250.0,
        na_conc_mm: float = 50.0,
        mg_conc_mm: float = 1.5,
        dntp_conc_mm: float = 0.2,
    ) -> dict[str, Any]:
        return evaluate_primer(
            seq,
            oligo_conc_nm=oligo_conc_nm,
            na_conc_mm=na_conc_mm,
            mg_conc_mm=mg_conc_mm,
            dntp_conc_mm=dntp_conc_mm,
        )

    def design_primers(
        self,
        insert_dna: str,
        target_tm: float = 60.0,
        fwd_overhang: str = "",
        rev_overhang: str = "",
        na_conc_mm: float = 50.0,
        mg_conc_mm: float = 1.5,
        dntp_conc_mm: float = 0.2,
    ) -> dict[str, Any]:
        return design_cloning_primers(
            insert_dna,
            target_tm=target_tm,
            fwd_overhang=fwd_overhang,
            rev_overhang=rev_overhang,
            na_conc_mm=na_conc_mm,
            mg_conc_mm=mg_conc_mm,
            dntp_conc_mm=dntp_conc_mm,
        )

    def run_batch_cloning(
        self,
        fasta_text: str,
        host: str = "auto",
        vector_id: str = "pET28a_gg",
        assembly_method: Literal["golden_gate_bsai", "golden_gate_bsmbi", "gibson"] = "golden_gate_bsai",
        fusion_tag: str = "c_his6",
        target_tm: float = 60.0,
        max_constructs: int = 384,
    ) -> dict[str, Any]:
        res = clone_batch_from_fasta(
            fasta_text=fasta_text,
            host=host,
            vector_id=vector_id,
            assembly_method=assembly_method,
            fusion_tag=fusion_tag,
            target_tm=target_tm,
            max_constructs=max_constructs,
        )
        self.last_batch = res
        return res

    def build_order_plate(
        self,
        plate_format: Literal[96, 384] = 96,
        fill_order: Literal["row", "col"] = "row",
        vendor: Literal["twist", "idt"] = "twist",
        plate_name: str = "Plate_01",
        strict: bool = True,
        constructs_override: list[dict[str, Any]] | None = None,
        vector_name_override: str | None = None,
    ) -> dict[str, Any]:
        constructs = (
            constructs_override
            if constructs_override is not None
            else (self.last_batch["constructs"] if self.last_batch else None)
        )
        if constructs is None:
            raise RuntimeError("No batch cloning result available. Run batch cloning first or pass constructs directly.")
        v_name = vector_name_override or (self.last_batch["vector_name"] if self.last_batch else "Vector")
        res = build_plate_order(
            constructs=constructs,
            plate_format=plate_format,
            fill_order=fill_order,
            vendor=vendor,
            plate_name=plate_name,
            vector_name=v_name,
            strict=strict,
        )
        self.last_plate = res
        return res

    def check_vendor_complexity(
        self,
        vendor: Literal["twist", "idt"],
        constructs: list[dict[str, str]],
        oauth_token: str | None = None,
        dry_run: bool = True,
    ) -> dict[str, Any]:
        return check_vendor_api_complexity(vendor=vendor, constructs=constructs, oauth_token=oauth_token, dry_run=dry_run)

    def import_snapgene(self, raw_bytes: bytes) -> dict[str, Any]:
        return read_snapgene_dna(raw_bytes)

    def figmol_link(self, chain: str, residue_seq: int, structure_path: str | None = None) -> dict[str, Any]:
        return build_figmol_3d_deep_link(chain=chain, residue_seq=residue_seq, structure_path=structure_path)
