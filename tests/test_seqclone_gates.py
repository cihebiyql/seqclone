"""Comprehensive 4-Gate scientific, wet-lab, security, CLI & MCP acceptance tests for SeqClone."""

from __future__ import annotations

import asyncio
import json
import struct
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest
from fastapi.testclient import TestClient
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client
from typer.testing import CliRunner

from seqclone.cli import app as cli_app
from seqclone.engine import SeqCloneEngine, validate_safe_out_dir, validate_safe_stem
from seqclone.mcp_server.server import _read_safe_fasta_input
from seqclone.science.msa import generate_benchmark_msa_fasta, parse_msa_text
from seqclone.science.primers import calculate_tm_santalucia, clean_dna, design_cloning_primers, evaluate_primer
from seqclone.science.snapgene_io import read_snapgene_dna
from seqclone.science.vendor_order import build_plate_order
from seqclone.server.app import create_app

# Public clinical antibody benchmark sequences (WHO INN / PDB)
TRASTUZUMAB_VH = (
    "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKG"
    "RFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS"
)
TRASTUZUMAB_VL = (
    "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSR"
    "SGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK"
)
ADALIMUMAB_VH = (
    "EVQLVESGGGLVQPGRSLRLSCAASGFTFDDYAMHWVRQAPGKGLEWVSAITWNSGHIDYADSVEG"
    "RFTISRDNAKNSLYLQMNSLRAEDTAVYYCAKVSYLSTASSLDYWGQGTLVTVSS"
)
CAPLACIZUMAB_VHH = (
    "EVQLVESGGGLVQPGGSLRLSCAASGRTFSYNPMGWFRQAPGKGRELVAAISRTGGSTYYPDSVEG"
    "RFTISRDNAKRMVYLQMNSLRAEDTAVYYCAAAGVRAEDGRVRTLPSEYTFWGQGTQVTVSS"
)


# ==============================================================================
# GATE 1: SCIENTIFIC, CLINICAL ANTIBODY & WET-LAB MOLECULAR BIOLOGY CORRECTNESS
# ==============================================================================


def test_gate1_santalucia_2004_exact_published_benchmark_and_strict_dna_validation():
    # Published SantaLucia & Hicks (2004) Dickerson dodecamer CGCGAATTCGCG (self-complementary)
    # Exact analytical values at 1 M Na+, Ct = 250 nM: dH = -100.6 kcal/mol, dS = -272.1 cal/mol*K, Tm = 59.62 C
    res = calculate_tm_santalucia("CGCGAATTCGCG", oligo_conc_nm=250.0, na_conc_mm=1000.0, mg_conc_mm=0.0)
    assert res["dh_kcal_mol"] == pytest.approx(-100.6, abs=0.05)
    assert res["ds_1m_cal_mol_k"] == pytest.approx(-272.1, abs=0.1)
    assert res["tm_1m_na_c"] == pytest.approx(59.62, abs=0.05)

    # Strict DNA validation must reject RNA (U) and ambiguous bases (N) rather than silently stripping them
    with pytest.raises(ValueError, match="non-ACGT"):
        clean_dna("AUGCAUGCAUGCAUGC")
    with pytest.raises(ValueError, match="non-ACGT"):
        clean_dna("ATGNNNCGT")

    # 3'-end extensible self-dimer (palindromic GGATCC at 3' terminus) must trigger 3' dimer warning
    ev_3p = evaluate_primer("AAAAAAAAAAAAAAGGATCC")
    assert ev_3p["self_dimer_3prime_dg"] <= -3.5
    assert any("3'-end" in w for w in ev_3p["warnings"])

    # Buffer Mg2+ sensitivity check in design_cloning_primers
    insert = (
        "ATGGCGAGCAGCCTGCTGAAAGCGCTGAAAGAAGCGCTGGCGAAAGGCGTGGATCCGGAA"
        "GAACTGAAAAAACTGGTGGAAGAACTGAAAAAAGCGGGCGTGGAACCGGAAGAAGTGAAA"
    )
    pair_std = design_cloning_primers(insert, target_tm=60.0, na_conc_mm=50.0, mg_conc_mm=1.5)
    assert 56.0 <= pair_std["forward"]["annealing_tm_c"] <= 64.0
    assert 56.0 <= pair_std["reverse"]["annealing_tm_c"] <= 64.0


def test_gate1_primer_eval_api_propagates_dntp_conc_mm():
    """Verify /api/cloning/primer-eval propagates dntp_conc_mm (free Mg2+ chelation lowers duplex Tm)."""
    app = create_app(session_token="dntp-check-token")
    client = TestClient(app)
    hdr = {"X-SeqClone-Token": "dntp-check-token"}
    primer_seq = "ATGGCGAGCAGCCTGCTGAAAG"

    r_low_dntp = client.post(
        "/api/cloning/primer-eval",
        headers=hdr,
        json={"sequence": primer_seq, "na_conc_mm": 50.0, "mg_conc_mm": 2.0, "dntp_conc_mm": 0.0},
    )
    r_high_dntp = client.post(
        "/api/cloning/primer-eval",
        headers=hdr,
        json={"sequence": primer_seq, "na_conc_mm": 50.0, "mg_conc_mm": 2.0, "dntp_conc_mm": 1.6},
    )
    assert r_low_dntp.status_code == 200
    assert r_high_dntp.status_code == 200
    assert r_high_dntp.json()["tm_c"] < r_low_dntp.json()["tm_c"]


def test_gate1_clinical_antibodies_exact_chain_type_and_verbatim_cdrs():
    """Verify chain classification and verbatim CDR boundaries across Trastuzumab VH/VL, Adalimumab VH, Caplacizumab VHH, and IGHV germlines."""
    eng = SeqCloneEngine()

    # 1. Human VH3 must be classified as VH (never misclassified as VHH)
    t_vh_imgt = eng.number_antibody(TRASTUZUMAB_VH, scheme="imgt")
    assert t_vh_imgt["chain_type"] == "VH"
    cdrs = {c["name"]: c["sequence"] for c in t_vh_imgt["cdrs"]}
    assert cdrs == {"CDR1": "GFNIKDTY", "CDR2": "IYPTNGYT", "CDR3": "SRWGGDGFYAMDY"}

    t_vh_kabat = eng.number_antibody(TRASTUZUMAB_VH, scheme="kabat")
    k_cdrs = {c["name"]: c["sequence"] for c in t_vh_kabat["cdrs"]}
    assert k_cdrs == {"CDR1": "DTYIH", "CDR2": "RIYPTNGYTRYADSVKG", "CDR3": "WGGDGFYAMDY"}

    a_vh = eng.number_antibody(ADALIMUMAB_VH, scheme="imgt")
    assert a_vh["chain_type"] == "VH"
    assert {c["name"]: c["sequence"] for c in a_vh["cdrs"]}["CDR1"] == "GFTFDDYA"

    # 2. Camelid nanobody must be classified as VHH via IMGT 42/49/50/52 hallmarks
    cap_vhh = eng.number_antibody(CAPLACIZUMAB_VHH, scheme="imgt")
    assert cap_vhh["chain_type"] == "VHH"
    assert cap_vhh["vhh_hallmarks"]["hallmark_hits"] >= 2
    assert {c["name"]: c["sequence"] for c in cap_vhh["cdrs"]}["CDR1"] == "GRTFSYNP"

    # 3. Light chain (Trastuzumab VL kappa) exact CDRs across IMGT & Kabat
    t_vl_imgt = eng.number_antibody(TRASTUZUMAB_VL, scheme="imgt")
    assert t_vl_imgt["chain_type"] == "VL"
    assert {c["name"]: c["sequence"] for c in t_vl_imgt["cdrs"]} == {
        "CDR1": "QDVNTA",
        "CDR2": "SAS",
        "CDR3": "QQHYTTPPT",
    }

    t_vl_kabat = eng.number_antibody(TRASTUZUMAB_VL, scheme="kabat")
    assert {c["name"]: c["sequence"] for c in t_vl_kabat["cdrs"]} == {
        "CDR1": "RASQDVNTAVA",
        "CDR2": "SASFLYS",
        "CDR3": "QQHYTTPPT",
    }

    # 4. Germlines carrying an internal Trp inside CDR-H1 (IGHV4-59, IGHV5-51, IGHV3-7, IGHV6-1)
    #    must anchor on conserved FR2 W-x-[RQLK]-Q (not CDR-H1 Trp) and classify human IGHV6-1 as VH
    ighv4_59 = (
        "QVQLQESGPGLVKPSETLSLTCTVSGGSISSYYWSWIRQPPGKGLEWIGYIYYSGSTNYNPSLKS"
        "RVTISVDTSKNQFSLKLSSVTAADTAVYYCARDRRGYYGSGSYDYWGQGTLVTVSS"
    )
    ighv5_51 = (
        "EVQLVQSGAEVKKPGESLKISCKGSGYSFTSYWIGWVRQMPGKGLEWMGIIYPGDSDTRYSPSFQG"
        "QVTISADKSISTAYLQWSSLKASDTAMYYCARDRRGYYGSGSYDYWGQGTLVTVSS"
    )
    ighv3_7 = (
        "EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYWMSWVRQAPGKGLEWVANIKQDGSEKYYVDSVKG"
        "RFTISRDNAKNSLYLQMNSLRAEDTAVYYCARDRRGYYGSGSYDYWGQGTLVTVSS"
    )
    ighv6_1 = (
        "QVQLQQSGPGLVKPSQTLSLTCAISGDSVSSNSAAWNWIRQSPSRGLEWLGRTYYRSKWYNDYAVSVKS"
        "RITINPDTSKNQFSLQLNSVTPEDTAVYYCARDRRGYYGSGSYDYWGQGTLVTVSS"
    )
    for name_g, seq_g, exp_cdr1_imgt in (
        ("IGHV4-59", ighv4_59, "GGSISSYY"),
        ("IGHV5-51", ighv5_51, "GYSFTSYW"),
        ("IGHV3-7", ighv3_7, "GFTFSSYW"),
        ("IGHV6-1", ighv6_1, "GDSVSSNSAA"),
    ):
        r = eng.number_antibody(seq_g, scheme="imgt")
        assert r["is_antibody"] is True, f"{name_g} failed recognition"
        assert r["chain_type"] == "VH", f"{name_g} misclassified as {r['chain_type']}"
        assert {c["name"]: c["sequence"] for c in r["cdrs"]}["CDR1"] == exp_cdr1_imgt, f"{name_g} CDR1 wrong"

    # Chothia H2 check on Trastuzumab VH: canonical 6-aa Kabat 52-56 (52=Y, 52A=P, 53=T, 54=N, 55=G, 56=Y -> YPTNGY)
    t_vh_chothia = eng.number_antibody(TRASTUZUMAB_VH, scheme="chothia")
    assert {c["name"]: c["sequence"] for c in t_vh_chothia["cdrs"]}["CDR2"] == "YPTNGY"


def test_gate1_wetlab_cloning_pfuse_fc_inframe_overhang_anchored_gg_and_strict_orf():
    """Verify in-frame pFUSE-Fc fusion, duplicate signal rejection, Met-Met prevention, strict FASTA parsing, and safe CSV plating."""
    eng = SeqCloneEngine()

    # pFUSE_Fc must fuse seamlessly in-frame into hIgG1-Fc without a premature stop codon
    fc_batch = eng.run_batch_cloning(
        fasta_text=f">Caplacizumab\n{CAPLACIZUMAB_VHH}\n",
        host="human_hek293",
        vector_id="pFUSE_Fc",
        assembly_method="golden_gate_bsai",
        fusion_tag="none",
    )
    assert fc_batch["all_orf_verified"] is True
    fc_c = fc_batch["constructs"][0]
    assert fc_c["protein_sequence"].startswith("MYRMQLLSCIALSLALVTNS")
    assert fc_c["protein_sequence"].endswith("RSDKTHTCPPCPAPELLGGPSVFLFPPKPKDTLMISRTPE")
    assert fc_c["cai_score"] > 0.70

    # Duplicate signal peptide on pFUSE_Fc must be rejected
    with pytest.raises(ValueError, match="signal peptide"):
        eng.run_batch_cloning(
            fasta_text=f">Cap\n{CAPLACIZUMAB_VHH}\n",
            vector_id="pFUSE_Fc",
            fusion_tag="n_il2_signal_c_his6",
        )

    # pET28a_gg Golden Gate must not introduce Met-Met duplication
    pet_batch = eng.run_batch_cloning(
        fasta_text=f">Binder1\nM{CAPLACIZUMAB_VHH}\n",
        host="e_coli",
        vector_id="pET28a_gg",
        assembly_method="golden_gate_bsai",
        fusion_tag="c_his6",
    )
    assert pet_batch["all_orf_verified"] is True
    assert not pet_batch["constructs"][0]["protein_sequence"].startswith("MM")

    # Ambiguous 'X' in protein FASTA must raise ValueError rather than silently truncating
    with pytest.raises(ValueError, match="non-canonical"):
        eng.run_batch_cloning(fasta_text=">Bad\nMGXXXXACDEFGHIKLMNPQRSTVWY\n")

    # Spreadsheet formula injection must be neutralized in Twist CSV and strict plating must reject failed ORF constructs
    evil_construct = {
        "id": '=HYPERLINK("http://evil","click")',
        "cds_dna": pet_batch["constructs"][0]["cds_dna"],
        "order_fragment_dna": pet_batch["constructs"][0]["order_fragment_dna"],
        "orf_verified": True,
    }
    broken_construct = {
        "id": "Broken_ORF",
        "cds_dna": pet_batch["constructs"][0]["cds_dna"],
        "order_fragment_dna": pet_batch["constructs"][0]["order_fragment_dna"],
        "orf_verified": False,
    }
    plate = build_plate_order([evil_construct, broken_construct], vendor="twist", strict=True)
    assert plate["total_constructs"] == 1
    assert plate["rejected_count"] == 1
    assert plate["rejected"][0]["construct_id"] == "Broken_ORF"
    assert not plate["order_csv"].splitlines()[1].startswith(("=", '"='))


def test_gate1_10k_msa_a3m_fullscan_nj_tree_and_espript_svg():
    eng = SeqCloneEngine()
    t0 = time.perf_counter()
    res = eng.run_benchmark_msa(num_sequences=10000, length=120)
    assert time.perf_counter() - t0 < 5.0
    assert res["num_sequences"] == 10000
    assert res["tracks_provenance"]["esmc_conservation"] == "msa_entropy_proxy"

    svg = eng.render_espript(title="10k VHH", block_width=60, max_sequences=10)
    ET.fromstring(svg)
    assert "showing 10 of 10000" in svg
    assert "MSA Cons." in svg

    # Structural A3M detection (uppercase query + unequal raw lengths equalizing after stripping lowercase insertions)
    a3m_lines = [">Q0", "ACDEFGHIKL"] + [f">H{i}\nACDEFGHIKL" for i in range(1, 30)] + [">H30", "ACDEaaaFGHIKL"]
    parsed_a3m = parse_msa_text("\n".join(a3m_lines), fmt="auto")
    assert parsed_a3m["format"] == "a3m"
    assert parsed_a3m["alignment_length"] == 10

    # Soft-masked equal-length FASTA must remain FASTA (never strip lowercase and shift columns)
    soft_masked = ">ref\nMKVLATGGWQ-ERTYIPLND\n>hit1\nMKVLATGGWQ-ERTYIPLND\n>hit2\nMKVLatggWQ-ERTYIPLND\n"
    res_soft = eng.run_msa(soft_masked, fmt="auto")
    assert res_soft["format"] == "fasta"
    assert res_soft["strict_conserved_columns"] == 19
    assert res_soft["mean_identity_to_master_pct"] == 100.0

    # All-lowercase aligned FASTA must remain FASTA (never produce 0-column empty alignment)
    res_lower = eng.run_msa(">s1\nacdefghikl\n>s2\nacdefghikl\n", fmt="auto")
    assert res_lower["format"] == "fasta"
    assert res_lower["alignment_length"] == 10

    # Saitou-Nei Neighbor-Joining tree (default) + taxa truncation metadata
    sample_msa = eng.load_sample_text("sample_msa_vhh.fasta")
    tree = eng.build_tree(sample_msa, max_taxa=4, method="nj")
    assert "Neighbor-Joining" in tree["method"]
    assert tree["truncated"] is True and tree["original_taxa_count"] == 6
    ET.fromstring(tree["svg"])


def test_gate1_snapgene_xxe_bomb_and_corrupt_dna_rejected_and_strand_parsed():
    cookie = b"SnapGene" + b"\x00\x01\x00\x0e\x00\x0f"
    dna_body = b"\x01" + b"ATGGCGAGCAGCCTGCTGTAA"

    # Valid reverse-strand feature parsed via clean-room MIT TLV reader
    feat_ok = b'<Features><Feature name="RevCDS" type="CDS" directionality="2"><Segment range="1-21" color="#0284C7"/></Feature></Features>'
    raw_ok = (
        bytes([9]) + struct.pack(">I", len(cookie)) + cookie
        + bytes([0]) + struct.pack(">I", len(dna_body)) + dna_body
        + bytes([10]) + struct.pack(">I", len(feat_ok)) + feat_ok
    )
    parsed = read_snapgene_dna(raw_ok)
    assert parsed["backend"] == "clean_room_tlv_reader_mit"
    assert parsed["features"][0]["strand"] == "-"

    # XML entity expansion / DTD bomb must be rejected before parsing
    feat_bomb = b'<!DOCTYPE foo [<!ENTITY a "AAAA">]><Features><Feature name="&a;"/></Features>'
    raw_bomb = (
        bytes([9]) + struct.pack(">I", len(cookie)) + cookie
        + bytes([0]) + struct.pack(">I", len(dna_body)) + dna_body
        + bytes([10]) + struct.pack(">I", len(feat_bomb)) + feat_bomb
    )
    with pytest.raises(ValueError, match="DOCTYPE/ENTITY"):
        read_snapgene_dna(raw_bomb)

    # Corrupted non-ASCII bytes in DNA packet must raise ValueError rather than silently dropping bytes
    dna_corrupt = b"\x01" + b"ATG\xc3\xa9CGT"
    raw_bad = bytes([9]) + struct.pack(">I", len(cookie)) + cookie + bytes([0]) + struct.pack(">I", len(dna_corrupt)) + dna_corrupt
    with pytest.raises(ValueError, match="non-ASCII"):
        read_snapgene_dna(raw_bad)


# ==============================================================================
# GATE 2: SECURITY, CROSS-TAB SESSION ISOLATION, PATH HARDENING & OFFLINE GUARD
# ==============================================================================


def test_gate2_cross_tab_session_isolation_token_and_offline_guard(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
):
    """Verify per-tab session isolation, header-only token auth, offline vendor block, and deterministic MCP path guards."""
    app = create_app(session_token="seq-secret-999")
    client = TestClient(app)

    assert client.get("/api/health").status_code == 200
    assert client.get("/api/catalog").status_code == 403
    # Query-string token must be rejected (header-only auth)
    assert client.get("/api/catalog?token=seq-secret-999").status_code == 403

    hdr_a = {"X-SeqClone-Token": "seq-secret-999", "X-SeqClone-Session": "tab-A"}
    hdr_b = {"X-SeqClone-Token": "seq-secret-999", "X-SeqClone-Session": "tab-B"}

    assert client.post("/api/msa/analyze", headers=hdr_a, json={"text": ">AlphaSeq\nACDEFGHIKL\n>Alpha2\nACDEFGHIKL\n"}).status_code == 200
    assert client.post("/api/msa/analyze", headers=hdr_b, json={"text": ">BetaSeq\nMNPQRSTVWY\n>Beta2\nMNPQRSTVWY\n"}).status_code == 200

    svg_a = client.post("/api/msa/espript-svg", headers=hdr_a, json={"title": "TabA"}).json()["svg"]
    assert "AlphaSeq" in svg_a and "BetaSeq" not in svg_a

    # Offline vendor guard
    monkeypatch.setenv("SEQCLONE_OFFLINE", "1")
    r_live = client.post(
        "/api/order/vendor-check",
        headers=hdr_a,
        json={"vendor": "twist", "constructs": [{"id": "c1", "sequence": "ATGGCG" * 60}], "oauth_token": "tok", "dry_run": False},
    )
    assert r_live.status_code == 403

    with pytest.raises(ValueError):
        validate_safe_stem("../escape")
    with pytest.raises(ValueError):
        validate_safe_out_dir(r"C:\Windows\System32" if sys.platform == "win32" else "/etc")

    # Deterministic MCP file-input hardening: block UNC/device prefixes before stat(), hidden dotfiles, hidden dirs & non-sequence files
    for unc in (
        r"\\attacker\share\leak.fasta",
        r"\\?\C:\Temp\leak.fasta",
        r"\\.\PIPE\seqclone",
        "//attacker/share/leak.fasta",
    ):
        with pytest.raises(ValueError, match="UNC network path"):
            _read_safe_fasta_input(unc)

    secret_json = tmp_path / ".secret.json"
    secret_json.write_text('{"token": "do-not-read"}', encoding="utf-8")
    with pytest.raises(ValueError, match="hidden dotfile"):
        _read_safe_fasta_input(str(secret_json))

    hidden_dir = tmp_path / ".hidden"
    hidden_dir.mkdir()
    hidden_fasta = hidden_dir / "a.fasta"
    hidden_fasta.write_text(">h\nACDEFGHIKL\n", encoding="utf-8")
    with pytest.raises(ValueError, match="hidden dotfile"):
        _read_safe_fasta_input(str(hidden_fasta))

    py_script = tmp_path / "script.py"
    py_script.write_text("print('secret')\n", encoding="utf-8")
    with pytest.raises(ValueError, match="non-sequence file extension"):
        _read_safe_fasta_input(str(py_script))

    valid_fasta = tmp_path / "valid.fasta"
    valid_fasta.write_text(">ok\nACDEFGHIKL\n", encoding="utf-8")
    assert _read_safe_fasta_input(str(valid_fasta)) == ">ok\nACDEFGHIKL\n"


# ==============================================================================
# GATE 3: CLI COMMANDS & STANDARD MCP STDIO SERVER ROUNDTRIP
# ==============================================================================


def test_gate3_cli_order_plate_command(tmp_path: Path):
    dna_fasta = tmp_path / "constructs.fasta"
    seq_360 = ("ATGGCGAGCAGCCTGCTGAAAGCGCTGAAAGAAGCGCTGGCGAAAGGCGTGGATCCGGAAGAACTG" * 6)[:360]
    dna_fasta.write_text(f">Construct_A\n{seq_360}\n", encoding="utf-8")

    runner = CliRunner()
    out_dir = tmp_path / "out"
    res = runner.invoke(
        cli_app,
        ["order-plate", str(dna_fasta), "--out-dir", str(out_dir), "--stem", "cli_plate", "--vendor", "twist"],
    )
    assert res.exit_code == 0, res.output
    assert (out_dir / "cli_plate_twist.csv").exists()
    assert (out_dir / "cli_plate_plate_map.json").exists()

    # Verify `seqclone version` CLI subcommand and `seqclone-mcp --help` / `--version` exit cleanly without stdio hang
    from seqclone import __version__

    res_ver = runner.invoke(cli_app, ["version"])
    assert res_ver.exit_code == 0, res_ver.output
    assert f"seqclone {__version__}" in res_ver.output

    import subprocess

    p_help = subprocess.run(
        [sys.executable, "-m", "seqclone.mcp_server", "--help"],
        capture_output=True,
        text=True,
        timeout=15,
        check=False,
    )
    assert p_help.returncode == 0, p_help.stderr
    assert "seqclone-mcp" in p_help.stdout

    p_ver = subprocess.run(
        [sys.executable, "-m", "seqclone.mcp_server", "--version"],
        capture_output=True,
        text=True,
        timeout=15,
        check=False,
    )
    assert p_ver.returncode == 0, p_ver.stderr
    assert f"seqclone-mcp {__version__}" in p_ver.stdout


def test_gate3_mcp_stdio_tools_end_to_end(tmp_path: Path):
    async def _run():
        params = StdioServerParameters(command=sys.executable, args=["-m", "seqclone.mcp_server"])
        async with stdio_client(params) as (read, write), ClientSession(read, write) as session:
            await session.initialize()
            tools = await session.list_tools()
            names = {t.name for t in tools.tools}
            assert {"analyze_msa", "number_antibody", "design_primers", "batch_clone_and_plate", "figmol_deep_link"} <= names

            res_msa = await session.call_tool(
                "analyze_msa",
                {
                    "fasta_or_path": generate_benchmark_msa_fasta(num_sequences=20, length=120),
                    "svg_out_dir": str(tmp_path),
                    "stem": "mcp_espript",
                },
            )
            assert not getattr(res_msa, "is_error", getattr(res_msa, "isError", False))
            assert (tmp_path / "mcp_espript.svg").exists()

            res_clone = await session.call_tool(
                "batch_clone_and_plate",
                {
                    "fasta_or_path": f">B1\n{CAPLACIZUMAB_VHH}\n",
                    "out_dir": str(tmp_path),
                    "stem": "mcp_plate",
                },
            )
            assert not getattr(res_clone, "is_error", getattr(res_clone, "isError", False))
            payload = json.loads(res_clone.content[0].text)
            assert "rejected_count" in payload
            assert "rejected" in payload
            assert payload["rejected_count"] == 0
            assert (tmp_path / "mcp_plate_twist.csv").exists()

    asyncio.run(_run())
