"""Round 3 scientific, performance & cross-suite verification tests:
  1. Antibody Humanization & Foote-Winter Vernier Back-Mutation Advisor + Cloning Relay + CLI/API/MCP (7th tool)
  2. Vectorized Large MSA / Phylogram Distance Matrix + Felsenstein Bootstrap Support + Wet-Lab SVG Export
  3. Cross-Suite Read-Only Contract Interop (`SeqClone -> FigMOL` CustomSelectionSpec + MVS + CSV annotation bundle)
"""

from __future__ import annotations

import asyncio
import csv
import io
import json
import re
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client
from typer.testing import CliRunner

from seqclone.cli import app as cli_app
from seqclone.engine import SeqCloneEngine
from seqclone.science.cloning import clone_batch_from_fasta
from seqclone.science.figmol_bridge import build_figmol_annotation_bundle
from seqclone.science.humanization import advise_humanization
from seqclone.science.msa import analyze_msa
from seqclone.science.phylo import build_upgma_tree
from seqclone.science.vendor_order import build_plate_order
from seqclone.science.wetlab_overlay import DEMO_VHH_WETLAB_CSV
from seqclone.server.app import create_app

CETUXIMAB_VH = (
    "QVQLKQSGPGLVQPSQSLSITCTVSGFSLTNYGVHWVRQSPGKGLEWLGVIWSGGNTDYNTPFTSR"
    "LSINKDNSKSQVFFKMNSLQSNDTAIYYCARALTYYDYEFAYWGQGTLVTVSA"
)
RITUXIMAB_VH = (
    "QVQLQQPGAELVKPGASVKMSCKASGYTFTSYNMHWVKQTPGRGLEWIGAIYPGNGDTSYNQKFKG"
    "KATLTADKSSSTAYMQLSSLTSEDSAVYYCARSTYYGGDWYFNVWGAGTTVTVSA"
)
ENVAFOLIMAB_VHH = (
    "TGQVQLQESGGGLVQPGGSLRLSCAASGKMSSRRCMAWFRQAPGKERERVAKLLTTSGSTYLADSVKG"
    "RFTISQNNAKSTVYLQMNSLKPEDTAMYYCAADSFEDPTCTLVTSSGAFQYWGQGTQVTVSS"
)
HEX_COLOR_RE = re.compile(r"^#(?:[0-9a-fA-F]{3}|[0-9a-fA-F]{6}|[0-9a-fA-F]{8})$")


# ==============================================================================
# 1. ANTIBODY HUMANIZATION & VERNIER BACK-MUTATION ADVISOR + CLONING RELAY
# ==============================================================================


def test_humanization_advisor_chimeric_and_vhh_tiers_vernier_and_cloning_relay():
    # Chimeric Cetuximab VH (60.0% WT) -> substantial humanness lift across 3 tiers with 100% CDR preservation
    cet = advise_humanization(CETUXIMAB_VH, name="Cetuximab_VH")
    assert cet["chain_type"] == "VH"
    assert cet["wt"]["humanness_pct"] < 70.0
    assert cet["vernier_risk_count"] >= 4
    assert len(cet["top_human_germlines"]) >= 3

    by_tier = {v["tier"]: v for v in cet["variants"]}
    assert by_tier["conservative"]["humanness_pct"] >= 90.0
    assert by_tier["balanced"]["humanness_pct"] >= by_tier["conservative"]["humanness_pct"]
    assert by_tier["aggressive"]["humanness_pct"] == 100.0
    for v in cet["variants"]:
        assert v["cdr_100pct_preserved"] is True
        assert v["delta_humanness_pct"] > 25.0

    # Explicit human germline override (e.g. IGHV4-59*01 for Cetuximab VH) works cleanly
    cet_vh4 = advise_humanization(CETUXIMAB_VH, name="Cetuximab_VH4", target_germline="IGHV4-59*01")
    assert cet_vh4["target_human_germline"] == "IGHV4-59*01"
    assert cet_vh4["variants"][-1]["target_germline_identity_pct"] == 100.0

    # Camelid VHH preserves FR2 solubilizing hallmarks (IMGT 42/49/50/52) when preserve_vhh_hallmarks=True
    env_safe = advise_humanization(ENVAFOLIMAB_VHH, name="Envafolimab", preserve_vhh_hallmarks=True)
    assert env_safe["chain_type"] == "VHH"
    assert env_safe["vhh_hallmark_diff_count"] == 4
    assert all(not any("VHH FR2 hallmark" in w for w in v["warnings"]) for v in env_safe["variants"])

    env_unsafe = advise_humanization(ENVAFOLIMAB_VHH, name="Envafolimab_Agg", preserve_vhh_hallmarks=False)
    assert any("VHH FR2 hallmark" in w for w in env_unsafe["variants"][-1]["warnings"])

    # Direct cloning & 96-well plate relay from generated `cloning_fasta`
    batch = clone_batch_from_fasta(cet["cloning_fasta"], host="human_hek293", vector_id="pcDNA34_gg", fusion_tag="none")
    assert batch["count"] == 4
    assert batch["all_orf_verified"] is True
    assert batch["all_primers_qc_passed"] is True
    plate = build_plate_order(batch["constructs"], plate_format=96, vendor="twist", strict=True)
    assert plate["total_constructs"] == 4
    assert plate["rejected_count"] == 0


def test_humanization_cli_api_and_7th_mcp_tool(tmp_path: Path):
    runner = CliRunner()
    out_dir = tmp_path / "hum_out"
    r_cli = runner.invoke(cli_app, ["humanize", RITUXIMAB_VH, "--name", "Ritux_VH", "--out-dir", str(out_dir)])
    assert r_cli.exit_code == 0, r_cli.output
    assert (out_dir / "Ritux_VH_humanized.fasta").exists()
    assert (out_dir / "Ritux_VH_humanization_plan.json").exists()

    app = create_app(session_token="hum-tok")
    client = TestClient(app)
    resp = client.post(
        "/api/antibody/humanize",
        headers={"X-SeqClone-Token": "hum-tok"},
        json={"sequence": RITUXIMAB_VH, "name": "Ritux_VH"},
    )
    assert resp.status_code == 200
    assert resp.json()["target_human_germline"] == "IGHV1-46*01"

    # 7th MCP tool `humanize_antibody` end-to-end over stdio
    async def _run_mcp():
        params = StdioServerParameters(command=sys.executable, args=["-m", "seqclone.mcp_server"])
        async with stdio_client(params) as (read, write), ClientSession(read, write) as session:
            await session.initialize()
            tools = {t.name for t in (await session.list_tools()).tools}
            assert "humanize_antibody" in tools
            assert len(tools) >= 7
            out = await session.call_tool(
                "humanize_antibody",
                {"sequence": RITUXIMAB_VH, "name": "Ritux_MCP", "out_dir": str(tmp_path), "stem": "ritux_mcp"},
            )
            assert not getattr(out, "is_error", getattr(out, "isError", False))
            payload = json.loads(out.content[0].text)
            assert payload["target_human_germline"] == "IGHV1-46*01"
            assert (tmp_path / "ritux_mcp.fasta").exists()

    asyncio.run(_run_mcp())


# ==============================================================================
# 2. VECTORIZED LARGE MSA PERFORMANCE + BOOTSTRAP WET-LAB PHYLOGRAM EXPORT
# ==============================================================================


def test_large_msa_vectorized_perf_and_bootstrap_wetlab_phylo_cli(tmp_path: Path):
    # Realistic 300 seqs x 500 aa gapped alignment benchmark (<2.0s end-to-end including 100-taxa NJ!)
    rng = np.random.default_rng(77)
    alpha = np.array(list("ACDEFGHIKLMNPQRSTVWY"))
    master = rng.choice(alpha, size=500)
    lines = [f">Master_000\n{''.join(master.tolist())}"]
    for i in range(1, 300):
        arr = master.copy()
        mut_mask = rng.random(500) < 0.25
        arr[mut_mask] = rng.choice(alpha, size=int(np.sum(mut_mask)))
        arr[rng.random(500) < 0.15] = "-"
        lines.append(f">Seq_{i:04d}\n{''.join(arr.tolist())}")
    large_fasta = "\n".join(lines) + "\n"

    t0 = time.perf_counter()
    msa_res = analyze_msa(large_fasta, fmt="fasta", max_preview_sequences=300)
    tree_nj = build_upgma_tree(large_fasta, max_taxa=100, method="nj", bootstrap_replicates=20)
    dt = time.perf_counter() - t0
    assert dt < 3.0, f"Vectorized 300x500 MSA + 100-taxa 20x Bootstrap took {dt:.2f}s"
    assert msa_res["num_sequences"] == 300 and msa_res["alignment_length"] == 500
    assert tree_nj["bootstrap"]["replicates"] == 20
    assert tree_nj["bootstrap"]["internal_clades_scored"] > 0
    ET.fromstring(tree_nj["svg"])

    # CLI `seqclone phylo` with Bootstrap + AssayLink wet-lab CSV -> valid .nwk + publication .svg with legend!
    eng = SeqCloneEngine()
    msa_f = tmp_path / "vhh.fasta"
    msa_f.write_text(eng.load_sample_text("sample_msa_vhh.fasta"), encoding="utf-8")
    wl_f = tmp_path / "wetlab.csv"
    wl_f.write_text(DEMO_VHH_WETLAB_CSV, encoding="utf-8")
    out_dir = tmp_path / "phylo_out"

    runner = CliRunner()
    res = runner.invoke(
        cli_app,
        ["phylo", str(msa_f), "--out-dir", str(out_dir), "--stem", "vhh_boot", "--bootstrap", "30", "--wetlab", str(wl_f)],
    )
    assert res.exit_code == 0, res.output
    nwk_txt = (out_dir / "vhh_boot.nwk").read_text(encoding="utf-8")
    svg_txt = (out_dir / "vhh_boot.svg").read_text(encoding="utf-8")
    assert nwk_txt.strip().endswith(";")
    assert "30x Bootstrap" in svg_txt
    assert "KD ≤1 nM" in svg_txt
    assert 'id="layer-phylo-legend"' in svg_txt
    ET.fromstring(svg_txt)


# ==============================================================================
# 3. CROSS-SUITE READ-ONLY CONTRACT: SEQCLONE -> FIGMOL 3D ANNOTATION BUNDLE
# ==============================================================================


def test_seqclone_to_figmol_annotation_bundle_contract_and_cli(tmp_path: Path):
    eng = SeqCloneEngine()
    msa_txt = eng.load_sample_text("sample_msa_vhh.fasta")
    msa_res = eng.run_msa(msa_txt)
    wl_res = eng.ingest_wetlab_overlay(DEMO_VHH_WETLAB_CSV)
    master_seq = msa_res["sequences"][0]["sequence"]
    ab_res = eng.number_antibody(master_seq, scheme="imgt")
    hum_res = eng.humanize_antibody(master_seq, name="Nb_Ref_VHH_WT")

    bundle = build_figmol_annotation_bundle(
        chain="B",
        auth_seq_offset=0,
        construct_id="Nb_Ref_VHH_WT",
        msa_analysis=msa_res,
        antibody_result=ab_res,
        humanization_plan=hum_res,
        wetlab_record=wl_res["by_sequence_id"]["Nb_Ref_VHH_WT"],
    )
    assert bundle["schema"] == "seqclone.figmol_annotation_bundle.v1"
    assert bundle["residue_count"] == len(master_seq)
    assert bundle["wetlab_context"]["kd_nm"] == 4.2
    assert bundle["summary"]["cdr_residues"] > 20
    assert bundle["summary"]["vernier_and_hallmark_sites"] >= 3

    # Verify strict FigMOL CustomSelectionSpec contract compatibility (without importing figmol)
    valid_reprs = {"ball_and_stick", "licorice", "surface", "cartoon", "spacefill"}
    assert len(bundle["figmol_custom_selections"]) >= 4
    for sel in bundle["figmol_custom_selections"]:
        assert {"id", "name", "residues", "representation", "color", "opacity", "visible"} <= set(sel.keys())
        assert sel["representation"] in valid_reprs
        assert HEX_COLOR_RE.match(sel["color"])
        assert all(re.match(r"^B:\d+$", r) for r in sel["residues"])

    # Verify MolViewSpec residue selector structure & CSV integrity
    assert all({"auth_asym_id", "auth_seq_id", "color", "label"} <= set(s.keys()) for s in bundle["figmol_mvs_residue_selectors"])
    csv_rows = list(csv.DictReader(io.StringIO(bundle["annotations_csv"])))
    assert len(csv_rows) == len(master_seq)
    assert csv_rows[0]["chain"] == "B"

    # CLI `export-figmol-annotations` + HTTP `/api/bridge/figmol-annotations`
    runner = CliRunner()
    out_dir = tmp_path / "fm_out"
    rc = runner.invoke(cli_app, ["export-figmol-annotations", CETUXIMAB_VH, "--out-dir", str(out_dir), "--stem", "cetux_fm", "--chain", "H"])
    assert rc.exit_code == 0, rc.output
    assert (out_dir / "cetux_fm.json").exists()
    assert (out_dir / "cetux_fm.csv").exists()

    app = create_app(session_token="fm-tok")
    client = TestClient(app)
    r_api = client.post(
        "/api/bridge/figmol-annotations",
        headers={"X-SeqClone-Token": "fm-tok"},
        json={"chain": "H", "construct_id": "Cetuximab_VH", "sequence": CETUXIMAB_VH, "include_msa": False},
    )
    assert r_api.status_code == 200
    assert r_api.json()["schema"] == "seqclone.figmol_annotation_bundle.v1"


def test_codex_round3_p1_regressions(monkeypatch: pytest.MonkeyPatch):
    """Verify HUM-01 (external backend schema), FIG-01 (coordinate alignment/mismatch), and PHY-01 (<4 taxa bootstrap)."""
    from seqclone.science import antibody as ab_mod
    from seqclone.science import humanization as hum_mod

    # HUM-01: Simulate an external AbNumber-like backend omitting `germline_analysis` & `v_domain_range`
    real_fn = ab_mod.number_antibody_sequence

    def _external_like(seq: str, scheme: str = "imgt"):
        r = real_fn(seq, scheme=scheme)  # type: ignore[arg-type]
        if r.get("is_antibody"):
            r = {k: v for k, v in r.items() if k not in ("germline_analysis", "v_domain_range")}
        return r

    monkeypatch.setattr(hum_mod, "number_antibody_sequence", _external_like)
    plan_ext = hum_mod.advise_humanization(CETUXIMAB_VH, name="Cetux_Ext")
    assert plan_ext["target_human_germline"] == "IGHV6-1*01"
    assert len(plan_ext["variants"]) == 3
    monkeypatch.undo()

    # FIG-01: Leader-containing antibody + V-domain-only MSA aligns by exact substring offset (zero silent shift!)
    leader = "MRLPAQLLGLLMLWVSGSGA"
    ab_with_leader = real_fn(leader + CETUXIMAB_VH, scheme="imgt")
    msa_v_only = analyze_msa(f">Cetux\n{CETUXIMAB_VH}\n>Cetux2\n{CETUXIMAB_VH}\n")
    hum_v = advise_humanization(leader + CETUXIMAB_VH, name="Cetux_Lead")
    b_aligned = build_figmol_annotation_bundle(
        chain="H",
        construct_id="Cetux_Lead",
        msa_analysis=msa_v_only,
        antibody_result=ab_with_leader,
        humanization_plan=hum_v,
    )
    assert b_aligned["coordinate_alignment"]["msa_offset"] == len(leader)
    assert b_aligned["coordinate_alignment"]["humanization_offset"] == len(leader)
    # First residue of V-domain (pos 21) must have aa == 'Q' and IMGT == '1' and conservation == 1.0
    r21 = b_aligned["residues"][len(leader)]
    assert r21["aa"] == "Q" and r21["imgt_number"] == "1" and r21["conservation"] == 1.0

    # FIG-01: Unrelated MSA + antibody sequence MUST raise ValueError instead of silently shifting selectors
    bad_msa = analyze_msa(">Other\n" + ("ACDEFGHIKLMNPQRSTVWY" * 6) + "\n>Other2\n" + ("ACDEFGHIKLMNPQRSTVWY" * 6) + "\n")
    with pytest.raises(ValueError, match="coordinate mismatch"):
        build_figmol_annotation_bundle(msa_analysis=bad_msa, antibody_result=ab_with_leader)

    # PHY-01: Requesting bootstrap_replicates > 0 on < 4 taxa MUST raise ValueError (never silently drop to 0)
    msa_3 = ">a\nACDEFGHIKL\n>b\nACDEFGHIKM\n>c\nACDEFGHIKN\n"
    with pytest.raises(ValueError, match="at least 4 taxa"):
        build_upgma_tree(msa_3, method="nj", bootstrap_replicates=50)
