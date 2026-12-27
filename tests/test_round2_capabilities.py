"""Round 2 scientific & engineering verification tests:
  1. Pure-MIT Offline IMGT Germline PSSM Scorer, Humanness Evaluator & Adversarial Decoy Rejection
  2. Multi-Part Seamless Assembly (3-6 parts: Golden Gate Potapov 4-nt Fidelity + Gibson Cross-Annealing QC + CLI + MCP)
  3. Wet-Lab Assay Feedback Overlay (AssayLink JSON/CSV ingestion + MSA/Phylogram heatmap join)
"""

from __future__ import annotations

import asyncio
import json
import random
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest
from fastapi.testclient import TestClient
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client
from typer.testing import CliRunner

from seqclone.cli import app as cli_app
from seqclone.engine import SeqCloneEngine
from seqclone.science.antibody import number_antibody_sequence
from seqclone.science.multipart import (
    BISPECIFIC_VHH_FC_PRESET,
    assemble_multipart_construct,
    score_golden_gate_overhang_set,
)
from seqclone.science.wetlab_overlay import DEMO_VHH_WETLAB_CSV, map_wetlab_to_sequences, parse_wetlab_assay_data
from seqclone.server.app import create_app

# ==============================================================================
# 1. PURE-MIT GERMLINE PSSM, HUMANNESS & ADVERSARIAL DECOY REJECTION (CLOSES AB-02)
# ==============================================================================


def test_germline_pssm_identifies_clinical_human_germlines_humanness_and_liabilities():
    # Nivolumab VL (IGKV3-11*01 100% germline) & Avelumab VL lambda (IGLV2-14*01 100% germline)
    nivo_vl = "STGEIVLTQSPATLSLSPGERATLSCRASQSVSSYLAWYQQKPGQAPRLLIYDASNRATGIPARFSGSGSGTDFTLTISSLEPEDFAVYYCQQSSNWPRTFGQGTKVEIK"
    r_nivo = number_antibody_sequence(nivo_vl, scheme="imgt")
    assert r_nivo["is_antibody"] is True
    ga_nivo = r_nivo["germline_analysis"]
    assert ga_nivo["closest_human_germline"] == "IGKV3-11*01"
    assert ga_nivo["humanness_pct"] == 100.0
    assert ga_nivo["pssm_bits_per_pos"] >= 3.0

    ave_vl = "QSALTQPASVSGSPGQSITISCTGTSSDVGGYNYVSWYQQHPGKAPKLMIYDVSNRPSGVSNRFSGSKSGNTASLTISGLQAEDEADYYCSSYTSSSTRVFGTGTKVTVL"
    r_ave = number_antibody_sequence(ave_vl, scheme="imgt")
    assert r_ave["germline_analysis"]["closest_human_germline"] == "IGLV2-14*01"
    assert r_ave["germline_analysis"]["humanness_pct"] == 100.0

    # Trastuzumab VH -> IGHV3-23*01 (~88.8%) + detects CDR2 NG deamidation & CDR3 DG isomerization
    trast_vh = (
        "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKG"
        "RFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS"
    )
    r_trast = number_antibody_sequence(trast_vh, scheme="imgt")
    ga_t = r_trast["germline_analysis"]
    assert ga_t["closest_human_germline"] == "IGHV3-23*01"
    assert ga_t["humanness_pct"] >= 85.0
    liab_types = {lb["type"] for lb in ga_t["developability_liabilities"]}
    assert "deamidation" in liab_types
    assert "isomerization" in liab_types

    # Chimeric murine Cetuximab VH must score <75% humanness (Chimeric / Non-Human tier)
    cetux_vh = (
        "QVQLKQSGPGLVQPSQSLSITCTVSGFSLTNYGVHWVRQSPGKGLEWLGVIWSGGNTDYNTPFTSR"
        "LSINKDNSKSQVFFKMNSLQSNDTAIYYCARALTYYDYEFAYWGQGTLVTVSA"
    )
    r_cet = number_antibody_sequence(cetux_vh, scheme="imgt")
    assert r_cet["is_antibody"] is True
    assert r_cet["germline_analysis"]["humanness_pct"] < 75.0
    assert "Chimeric" in r_cet["germline_analysis"]["humanization_tier"]

    # Camelid VHH (Caplacizumab) flags VHH hallmark diffs vs human germline
    cap_vhh = (
        "EVQLVESGGGLVQPGGSLRLSCAASGRTFSYNPMGWFRQAPGKGRELVAAISRTGGSTYYPDSVEG"
        "RFTISRDNAKRMVYLQMNSLRAEDTAVYYCAAAGVRAEDGRVRTLPSEYTFWGQGTQVTVSS"
    )
    r_cap = number_antibody_sequence(cap_vhh, scheme="imgt")
    assert r_cap["chain_type"] == "VHH"
    assert any(d["is_vhh_hallmark"] for d in r_cap["germline_analysis"]["framework_diffs"])


def test_germline_pssm_blocks_adversarial_motif_stuffed_high_entropy_decoys():
    """Explicitly defeat AB-02: crafted sequences containing ALL local motifs + high Shannon entropy MUST be rejected."""
    for seed in (1337, 2026, 9999):
        rng = random.Random(seed)
        decoy = list("".join(rng.choices("DEFGHIKLMNPQRSTVWY", k=120)))
        decoy[0:22] = list("GSTPVQEGSTPVQEGSTPVLSC")
        decoy[35:49] = list("WVRQAPGKGLEWVA")
        decoy[65:69] = list("RFTI")
        decoy[80:96] = list("LIVMSTDEDDTAVYYC")
        decoy[108:119] = list("WGQGTLVTVSS")
        res = number_antibody_sequence("".join(decoy), scheme="imgt")
        assert res["is_antibody"] is False, f"Adversarial motif-stuffed decoy (seed={seed}) falsely passed!"
        assert res["chain_type"] == "non_antibody"
        assert res["germline_analysis"]["passed_pssm_gate"] is False


# ==============================================================================
# 2. MULTI-PART SEAMLESS ASSEMBLY (3-6 PARTS: GOLDEN GATE POTAPOV + GIBSON + CLI + MCP)
# ==============================================================================


def test_multipart_5_part_bispecific_golden_gate_and_gibson_cross_anneal():
    # 5-part Bispecific VHH1-(G4S)3-VHH2-Fc in Golden Gate BsaI & BsmBI -> zero-scar 100% ORF + high Potapov fidelity
    for method in ("golden_gate_bsai", "golden_gate_bsmbi"):
        res = assemble_multipart_construct(
            parts=BISPECIFIC_VHH_FC_PRESET,
            method=method,
            host="human_hek293",
            assembly_name="Bispecific_Test",
        )
        assert res["part_count"] == 5
        assert res["orf_verified"] is True
        assert res["internal_enzyme_clean"] is True
        assert res["expected_assembly_fidelity_pct"] >= 97.0
        assert res["expected_protein_length"] == 325
        assert res["observed_protein_sequence"] == res["expected_protein_sequence"]
        assert res["golden_gate_fidelity"]["has_high_risk_hazards"] is False
        assert res["genbank"].startswith("LOCUS       ")
        assert "/transl_table=1" in res["genbank"]
        ET.fromstring(res["plasmid_svg"])

    # Same 5-part construct in Gibson correctly detects repetitive (G4S)3 linker cross-annealing!
    gib = assemble_multipart_construct(
        parts=BISPECIFIC_VHH_FC_PRESET,
        method="gibson",
        host="human_hek293",
        assembly_name="Bispecific_Gibson",
    )
    assert gib["orf_verified"] is True
    assert gib["gibson_qc"]["worst_cross_annealing_dg"] <= -8.5
    assert any(h["type"] == "gibson_cross_annealing" for h in gib["gibson_qc"]["hazards"])

    # 6-part reaction (adding a terminator) works seamlessly; <3 or >6 parts rejected
    parts_6 = [
        *BISPECIFIC_VHH_FC_PRESET,
        {
            "name": "bGH_PolyA",
            "role": "terminator",
            "seq_type": "dna",
            "sequence": "CTAGAGGCCCGTTTAAACCCGCTGATCAGCCTCGACTGTGCCTTCTAGTTGCCAGCCATCTGTTGTTTGCCC",
        },
    ]
    res6 = assemble_multipart_construct(parts=parts_6, method="golden_gate_bsai", host="human_hek293")
    assert res6["part_count"] == 6
    assert res6["orf_verified"] is True
    assert res6["expected_assembly_fidelity_pct"] >= 95.0

    with pytest.raises(ValueError, match="3 to 6 parts"):
        assemble_multipart_construct(parts=BISPECIFIC_VHH_FC_PRESET[:2])

    # Potapov 4-nt fidelity matrix rejects palindromes and flags internal G:T wobble clashes
    pal = score_golden_gate_overhang_set(["GGAG", "CATG", "CGCT"])
    assert pal["has_high_risk_hazards"] is True
    assert pal["expected_assembly_fidelity_pct"] <= 55.0

    dup = score_golden_gate_overhang_set(["GGAG", "AATG", "CATT", "CGCT"])  # CATT = rc(AATG)!
    assert dup["has_high_risk_hazards"] is True

    wob = score_golden_gate_overhang_set(["GGAG", "AAAG", "AAGG", "CGCT"])
    assert any(h["type"] == "cross_ligation_wobble" for h in wob["hazards"])


def test_multipart_cli_api_and_mcp_roundtrip(tmp_path: Path):
    # CLI `assemble-multipart`
    parts_file = tmp_path / "parts.json"
    parts_file.write_text(json.dumps(BISPECIFIC_VHH_FC_PRESET), encoding="utf-8")
    out_dir = tmp_path / "out"
    runner = CliRunner()
    r_cli = runner.invoke(
        cli_app,
        ["assemble-multipart", str(parts_file), "--out-dir", str(out_dir), "--stem", "bispec", "--method", "golden_gate_bsai"],
    )
    assert r_cli.exit_code == 0, r_cli.output
    assert (out_dir / "bispec.gb").exists()
    assert (out_dir / "bispec_assembly.json").exists()

    # FastAPI `/api/cloning/multipart`
    app = create_app(session_token="mp-tok")
    client = TestClient(app)
    resp = client.post(
        "/api/cloning/multipart",
        headers={"X-SeqClone-Token": "mp-tok"},
        json={"parts": BISPECIFIC_VHH_FC_PRESET, "method": "golden_gate_bsai", "host": "human_hek293", "assembly_name": "ApiBispec"},
    )
    assert resp.status_code == 200
    assert resp.json()["orf_verified"] is True

    # MCP `assemble_multipart` tool end-to-end
    async def _run_mcp():
        params = StdioServerParameters(command=sys.executable, args=["-m", "seqclone.mcp_server"])
        async with stdio_client(params) as (read, write), ClientSession(read, write) as session:
            await session.initialize()
            tools = {t.name for t in (await session.list_tools()).tools}
            assert "assemble_multipart" in tools
            out = await session.call_tool(
                "assemble_multipart",
                {"parts": BISPECIFIC_VHH_FC_PRESET, "method": "golden_gate_bsai", "host": "human_hek293", "out_dir": str(tmp_path), "stem": "mcp_bispec"},
            )
            assert not getattr(out, "is_error", getattr(out, "isError", False))
            payload = json.loads(out.content[0].text)
            assert payload["orf_verified"] is True
            assert (tmp_path / "mcp_bispec.gb").exists()

    asyncio.run(_run_mcp())


# ==============================================================================
# 3. WET-LAB ASSAY FEEDBACK OVERLAY (ASSAYLINK CSV + JSON CONTRACT + PHYLOGRAM)
# ==============================================================================


def test_wetlab_overlay_csv_assaylink_json_and_phylo_heatmap():
    # 1. AssayLink CSV ingestion & MSA sequence join
    eng = SeqCloneEngine()
    msa_txt = eng.load_sample_text("sample_msa_vhh.fasta")
    msa_res = eng.run_msa(msa_txt)
    mapped = eng.ingest_wetlab_overlay(DEMO_VHH_WETLAB_CSV)
    assert mapped["matched_count"] == 6
    assert mapped["by_sequence_id"]["Nb_Var_01"]["kd_nm"] == 0.85
    assert mapped["by_sequence_id"]["Nb_Var_01"]["qc_status"] == "PASS"
    assert mapped["by_sequence_id"]["Nb_Var_05"]["qc_status"] == "FAIL"

    # 2. Phylogram SVG inherits wet-lab heatmap columns (QC, Affinity, Tm, Monomer)
    tree = eng.build_tree(msa_txt, method="nj")
    assert tree["wetlab_matched_taxa"] == 6
    ET.fromstring(tree["svg"])
    assert "Affinity" in tree["svg"]
    assert "Kd=0.85 nM" in tree["svg"]
    assert "72.4 °C" in tree["svg"]

    # 3. AssayLink `assaylink.figmol_wetlab_overlay.v1` JSON + well-only plate-map join
    assaylink_json = json.dumps(
        {
            "schema": "assaylink.figmol_wetlab_overlay.v1",
            "plate_name": "Plate_01",
            "plate_format": 96,
            "constructs": [
                {"well": "A1", "construct_id": "", "kd_nm": None, "kd_nm_upper_bound": 0.25, "tm_c": 71.2, "monomer_pct": 98.1, "overall_qc": "PASS"},
                {"well": "A2", "construct_id": "Nb_Var_01", "kd_nm": 1.2, "tm_c": 69.0, "monomer_pct": 96.5, "overall_qc": "PASS"},
            ],
        }
    )
    parsed_json = parse_wetlab_assay_data(assaylink_json)
    plate_map = {
        "schema": "seqclone_plate_map_v2",
        "plate_format": 96,
        "wells": {"A1": {"construct_id": "Nb_Ref_VHH_WT", "well": "A1"}},
    }
    seq_ids = [s["id"] for s in msa_res["sequences"]]
    joined = map_wetlab_to_sequences(parsed_json, sequence_ids=seq_ids, plate_map=plate_map)
    assert joined["matched_count"] == 2
    assert joined["by_sequence_id"]["Nb_Ref_VHH_WT"]["labels"]["affinity"] == "Kd<0.25 nM"

    # 4. HTTP `/api/msa/wetlab-overlay` + `/api/phylo/tree` with wetlab_text
    app = create_app(session_token="wl-tok")
    client = TestClient(app)
    hdr = {"X-SeqClone-Token": "wl-tok"}
    r_wl = client.post(
        "/api/msa/wetlab-overlay",
        headers=hdr,
        json={"text": DEMO_VHH_WETLAB_CSV, "sequence_ids": seq_ids},
    )
    assert r_wl.status_code == 200
    assert r_wl.json()["matched_count"] == 6

    r_tree = client.post(
        "/api/phylo/tree",
        headers=hdr,
        json={"msa_text": msa_txt, "method": "nj", "wetlab_text": DEMO_VHH_WETLAB_CSV},
    )
    assert r_tree.status_code == 200
    assert r_tree.json()["wetlab_matched_taxa"] == 6


def test_codex_round2_p1_and_p2_regressions():
    """Verify R2-01, R2-02, R2-03, R2-04, R2-06, and R2-07 are completely closed."""
    # R2-01: degenerate homopolymer CDR1 on human germline framework rejected + honest gate_scope
    trast_vh = (
        "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKG"
        "RFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS"
    )
    bad_cdr1 = trast_vh.replace("GFNIKDTY", "AAAAAAAA")
    r_bad_cdr = number_antibody_sequence(bad_cdr1, scheme="imgt")
    assert r_bad_cdr["is_antibody"] is False
    assert r_bad_cdr["germline_analysis"]["cdr_degenerate_flag"] is True
    assert number_antibody_sequence(trast_vh)["germline_analysis"]["gate_scope"] == "imgt_framework_pssm_fr1_fr3_plus_cdr12_sanity"

    # R2-02: destination vector overhangs validated & anchored cleanly
    anchored = assemble_multipart_construct(
        parts=BISPECIFIC_VHH_FC_PRESET,
        method="golden_gate_bsai",
        host="human_hek293",
        vector_overhang_5="TACT",
        vector_overhang_3="GACT",
    )
    assert anchored["assembly_scope"] == "destination_vector_anchored"
    assert anchored["parts"][0]["left_overhang"] == "TACT"
    assert anchored["parts"][-1]["right_overhang"] == "GACT"
    assert anchored["orf_verified"] is True
    with pytest.raises(ValueError, match="palindromic"):
        assemble_multipart_construct(parts=BISPECIFIC_VHH_FC_PRESET, vector_overhang_5="CATG", vector_overhang_3="GACT")
    with pytest.raises(ValueError, match="collide"):
        assemble_multipart_construct(parts=BISPECIFIC_VHH_FC_PRESET, vector_overhang_5="TACT", vector_overhang_3="AGTA")

    # R2-06: homopolymer ["AAAA"] efficiency penalty (78%) must NOT cancel to 100%!
    homo = score_golden_gate_overhang_set(["AAAA"])
    assert homo["selectivity_pct"] == 100.0
    assert homo["ligation_efficiency_pct"] == 78.0
    assert homo["expected_assembly_fidelity_pct"] == 78.0
    assert any(h["type"] == "low_ligation_efficiency" for h in homo["hazards"])

    # R2-03: loading a new MSA clears stale wet-lab overlay so old values NEVER leak onto later trees
    eng = SeqCloneEngine()
    msa1 = eng.load_sample_text("sample_msa_vhh.fasta")
    eng.run_msa(msa1)
    eng.ingest_wetlab_overlay(DEMO_VHH_WETLAB_CSV)
    assert eng.build_tree()["wetlab_matched_taxa"] == 6
    msa2 = ">Nb_Ref_VHH_WT\nACDEFGHIKLMNPQRSTVWY\n>Nb_Var_01\nACDEFGHIKLMNPQRSTVWF\n"
    eng.run_msa(msa2)
    assert eng.build_tree()["wetlab_matched_taxa"] == 0

    # R2-04: multi-plate P1:A1 vs P2:A1 preserved via (plate, well) keys without collision!
    mp_csv = "plate,well,kd_nm,tm_c,overall_qc\nP1,A1,1.0,70.0,PASS\nP2,A1,2.5,64.0,WARN\n"
    parsed_mp = parse_wetlab_assay_data(mp_csv)
    pm_multi = {
        "schema": "seqclone_plate_map_v2",
        "plate_format": 96,
        "wells": {
            "P1:A1": {"plate": "P1", "well": "A1", "construct_id": "Seq_P1"},
            "P2:A1": {"plate": "P2", "well": "A1", "construct_id": "Seq_P2"},
        },
    }
    joined_mp = map_wetlab_to_sequences(parsed_mp, sequence_ids=["Seq_P1", "Seq_P2"], plate_map=pm_multi)
    assert joined_mp["matched_count"] == 2
    assert joined_mp["by_sequence_id"]["Seq_P1"]["kd_nm"] == 1.0
    assert joined_mp["by_sequence_id"]["Seq_P2"]["kd_nm"] == 2.5

    # Duplicate identical (plate, well) rows rejected explicitly
    dup_csv = "plate,well,kd_nm\nP1,A1,1.0\nP1,A1,2.0\n"
    with pytest.raises(ValueError, match="Duplicate wet-lab"):
        map_wetlab_to_sequences(parse_wetlab_assay_data(dup_csv), sequence_ids=["Seq_P1"], plate_map=pm_multi)

    # R2-07: `/api/phylo/tree` accepts plate_map for well-only AssayLink payloads
    app = create_app(session_token="r2-tree-tok")
    client = TestClient(app)
    r_pt = client.post(
        "/api/phylo/tree",
        headers={"X-SeqClone-Token": "r2-tree-tok"},
        json={
            "msa_text": ">Seq_P1\nACDEFGHIKL\n>Seq_P2\nACDEFGHIKM\n",
            "method": "nj",
            "wetlab_text": mp_csv,
            "plate_map": pm_multi,
        },
    )
    assert r_pt.status_code == 200
    assert r_pt.json()["wetlab_matched_taxa"] == 2
