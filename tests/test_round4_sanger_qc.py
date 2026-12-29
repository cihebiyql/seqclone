"""Round 4 test suite: clean-room MIT Sanger Clone Verification QC, ABIF .ab1 binary parser, API, CLI & 8th MCP tool."""

from __future__ import annotations

import asyncio
import json
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest
from fastapi.testclient import TestClient
from typer.testing import CliRunner

from seqclone.cli import app as cli_app
from seqclone.engine import SeqCloneEngine
from seqclone.mcp_server.server import build_mcp_server
from seqclone.science.primers import reverse_complement
from seqclone.science.sanger_qc import (
    build_synthetic_ab1_bytes,
    generate_demo_sanger_qc_fixture,
    parse_ab1_bytes,
    parse_expected_constructs_text,
    parse_sanger_reads_text,
    verify_sanger_plate,
    verify_single_clone,
)
from seqclone.server.app import create_app


def _demo_ref_dna() -> str:
    fix = generate_demo_sanger_qc_fixture()
    return str(fix["expected_constructs"][0]["cds_dna"])


def test_ab1_binary_roundtrip_mott_trim_and_validation() -> None:
    ref = _demo_ref_dna()
    raw_seq = "NNNNN" + ref[:220] + "NNNNNN"
    phred = [5] * 5 + [44] * 220 + [4] * 6
    ab1_bytes = build_synthetic_ab1_bytes("A01_VHH_Lead_01_Fwd", raw_seq, phred)

    parsed = parse_ab1_bytes(ab1_bytes, filename_hint="A01_VHH_Lead_01_Fwd.ab1", q_cutoff=20)
    assert parsed["source_format"] == "abif_ab1"
    assert parsed["read_id"] == "A01_VHH_Lead_01_Fwd"
    assert parsed["well"] == "A1"
    assert parsed["raw_length_bp"] == len(raw_seq)
    assert parsed["trimmed_5prime_bp"] == 5
    assert parsed["trimmed_3prime_bp"] == 6
    assert parsed["sequence"] == ref[:220]
    assert parsed["mean_phred_q"] == 44.0
    assert parsed["low_quality_failed"] is False

    # All-low-Q failed chromatogram must NOT pretend to align noise
    bad_ab1 = build_synthetic_ab1_bytes("B04_Failed", ref[:200], [6] * 200)
    parsed_bad = parse_ab1_bytes(bad_ab1, filename_hint="B04_Failed.ab1", q_cutoff=20)
    assert parsed_bad["low_quality_failed"] is True
    assert parsed_bad["sequence"] == ""

    # Corrupted / truncated / wrong-magic ABIF files must raise clean ValueError
    with pytest.raises(ValueError, match="too small"):
        parse_ab1_bytes(b"ABIF1234", filename_hint="tiny.ab1")
    with pytest.raises(ValueError, match="signature"):
        parse_ab1_bytes(b"NOPE" + b"\x00" * 160, filename_hint="badmagic.ab1")
    with pytest.raises(ValueError, match="Truncated|Corrupted"):
        parse_ab1_bytes(ab1_bytes[:-10], filename_hint="trunc.ab1")


def test_sanger_demo_fixture_all_five_classifications_and_svg() -> None:
    fix = generate_demo_sanger_qc_fixture()
    reads = parse_sanger_reads_text(fix["reads_fasta"])
    res = verify_sanger_plate(
        expected_constructs=fix["expected_constructs"],
        sanger_reads=reads,
        plate_format=96,
        plate_name=fix["plate_name"],
    )
    assert res["clones_verified"] == 8
    assert res["usable_clones"] == 4
    assert res["pass_rate_pct"] == 50.0
    assert res["unmatched_reads"] == []
    assert res["off_plate_wells"] == []
    assert res["status_counts"] == {
        "PASS_EXACT": 3,
        "SILENT_MUTATION": 1,
        "MISSENSE_MUTATION": 1,
        "INCOMPLETE_COVERAGE": 1,
        "FRAMESHIFT_OR_NONSENSE": 2,
    }

    by_well = {c["well"]: c for c in res["clones"]}
    assert by_well["A1"]["status"] == "PASS_EXACT" and by_well["A1"]["dual_strand_pct"] > 20.0
    assert by_well["A2"]["status"] == "SILENT_MUTATION" and by_well["A2"]["usable_clone"] is True
    assert by_well["A3"]["status"] == "MISSENSE_MUTATION"
    assert any("CDR3" in m["label"] and "G102D" in m["label"] for m in by_well["A3"]["aa_mutations"])
    assert by_well["A4"]["status"] == "FRAMESHIFT_OR_NONSENSE"
    assert by_well["A4"]["aa_mutations"][0]["type"] == "frameshift"
    assert by_well["A5"]["status"] == "FRAMESHIFT_OR_NONSENSE"
    assert by_well["A5"]["aa_mutations"][0]["type"] == "nonsense"
    assert by_well["A6"]["status"] == "INCOMPLETE_COVERAGE" and by_well["A6"]["coverage_pct"] < 80.0
    assert by_well["A7"]["status"] == "PASS_EXACT" and by_well["A7"]["strands"] == ["-"]
    assert by_well["A8"]["status"] == "PASS_EXACT" and by_well["A8"]["dual_strand_pct"] > 20.0

    # VHH_Lead_02 tested in A3 (missense) & A8 (PASS_EXACT dual-read) -> must cherry-pick A8!
    picks = {p["construct_id"]: p for p in res["recommended_clones"]}
    assert picks["VHH_Lead_01"]["best_well"] == "A1" and picks["VHH_Lead_01"]["usable"] is True
    assert picks["VHH_Lead_02"]["best_well"] == "A8" and picks["VHH_Lead_02"]["usable"] is True
    assert picks["VHH_Lead_03"]["usable"] is False

    # SVG must parse cleanly as strict XML and contain expected layers
    root = ET.fromstring(res["plate_svg"])
    assert root.tag.endswith("svg")
    assert "layer-sanger-grid" in res["plate_svg"]
    assert "layer-sanger-legend" in res["plate_svg"]
    assert "CDR3 p.G102D" in res["report_csv"]


def test_sanger_edge_cases_gotoh_inframe_del_phred_tie_stoploss_flanks() -> None:
    ref = _demo_ref_dna()

    # 1. Contiguous 3-bp codon deletion -> MISSENSE_MUTATION (in-frame indel, NOT frameshift!)
    del3 = ref[:30] + ref[33:]
    c_del3 = verify_single_clone(clone_id="del3", well="B1", construct_id="V", reference_orf_dna=ref, reads=[{"read_id": "r1", "sequence": del3}])
    assert c_del3["status"] == "MISSENSE_MUTATION"
    assert c_del3["dna_variants"][0]["length_bp"] == 3
    assert c_del3["aa_mutations"][0]["type"] == "inframe_indel"

    # 2. High-Q rev read (Q45) without insertion overrides low-Q fwd read (Q18) false 1-bp insertion
    ins1 = ref[:100] + "A" + ref[100:]
    c_ins_override = verify_single_clone(
        clone_id="ins_vote",
        well="B2",
        construct_id="V",
        reference_orf_dna=ref,
        reads=[
            {"read_id": "f", "sequence": ins1, "phred": [18] * len(ins1)},
            {"read_id": "r", "sequence": reverse_complement(ref), "phred": [45] * len(ref)},
        ],
    )
    assert c_ins_override["status"] == "PASS_EXACT"

    # 3. Exact Phred tie between conflicting base calls -> unresolved 'N' -> INCOMPLETE_COVERAGE (never blindly pick ref!)
    mut_base = "C" if ref[60] != "C" else "G"
    mut_dna = ref[:60] + mut_base + ref[61:]
    c_tie = verify_single_clone(
        clone_id="tie",
        well="B3",
        construct_id="V",
        reference_orf_dna=ref,
        reads=[
            {"read_id": "f", "sequence": ref, "phred": [35] * len(ref)},
            {"read_id": "r", "sequence": reverse_complement(mut_dna), "phred": [35] * len(mut_dna)},
        ],
    )
    assert c_tie["status"] == "INCOMPLETE_COVERAGE"

    # 4. Stop-loss readthrough (TAA -> CAA at terminal stop) -> FRAMESHIFT_OR_NONSENSE
    stop_loss = ref[:-3] + "CAA"
    c_sl = verify_single_clone(clone_id="sl", well="B4", construct_id="V", reference_orf_dna=ref, reads=[{"read_id": "r1", "sequence": stop_loss}])
    assert c_sl["status"] == "FRAMESHIFT_OR_NONSENSE"
    assert c_sl["aa_mutations"][0]["type"] == "stop_loss"

    # 5. Long 400-bp 5' and 3' vector flanks clipped cleanly via banded Gotoh DP
    long_flanked = ("ACGTGCAT" * 50) + ref + ("TGCATGCA" * 50)
    c_flank = verify_single_clone(clone_id="flank", well="B5", construct_id="V", reference_orf_dna=ref, reads=[{"read_id": "r1", "sequence": long_flanked}])
    assert c_flank["status"] == "PASS_EXACT" and c_flank["coverage_pct"] == 100.0

    # 6. FASTQ Phred+33 parsing + Mott trimming + >A01|Construct expected FASTA normalization
    fq = f"@A01_VHH_Fwd\nNNNNN{ref}NNNNN\n+\n{'&' * 5}{'I' * len(ref)}{'&' * 5}\n"
    fq_reads = parse_sanger_reads_text(fq, q_cutoff=20)
    assert fq_reads[0]["well"] == "A1" and fq_reads[0]["sequence"] == ref
    exp_fa = parse_expected_constructs_text(f">A01|VHH_Custom\n{ref}\n")
    assert exp_fa[0]["well"] == "A1" and exp_fa[0]["construct_id"] == "VHH_Custom"


def test_sanger_api_endpoints_and_batch_session_fallback() -> None:
    app = create_app(engine=SeqCloneEngine(), session_token="tok_sanger_r4")
    client = TestClient(app)
    hdrs = {"X-SeqClone-Token": "tok_sanger_r4", "X-SeqClone-Session": "sanger_tab_1"}

    # 1. GET demo
    r_demo = client.get("/api/cloning/sanger-demo", headers=hdrs)
    assert r_demo.status_code == 200
    demo = r_demo.json()
    assert len(demo["expected_constructs"]) == 8

    # 2. POST parse-ab1 binary upload
    ref = demo["expected_constructs"][0]["cds_dna"]
    ab1_fwd = build_synthetic_ab1_bytes("A1_VHH_Lead_01_Fwd", "NNNN" + ref[:250] + "NNNN", [5] * 4 + [43] * 250 + [5] * 4)
    ab1_rev = build_synthetic_ab1_bytes("A1_VHH_Lead_01_Rev", reverse_complement(ref[140:]), [42] * len(ref[140:]))
    r_ab1_f = client.post("/api/cloning/parse-ab1?q_cutoff=20", headers=hdrs, files={"file": ("A1_Fwd.ab1", ab1_fwd, "application/octet-stream")})
    r_ab1_r = client.post("/api/cloning/parse-ab1?q_cutoff=20", headers=hdrs, files={"file": ("A1_Rev.ab1", ab1_rev, "application/octet-stream")})
    assert r_ab1_f.status_code == 200 and r_ab1_r.status_code == 200
    p_f, p_r = r_ab1_f.json(), r_ab1_r.json()
    assert p_f["well"] == "A1" and p_f["trimmed_length_bp"] == 250

    # 3. POST verify-sanger combining uploaded .ab1 reads
    r_ver = client.post(
        "/api/cloning/verify-sanger",
        headers=hdrs,
        json={
            "reads": [
                {k: p_f[k] for k in ("read_id", "well", "sequence", "phred", "mean_phred_q", "source_format")},
                {k: p_r[k] for k in ("read_id", "well", "sequence", "phred", "mean_phred_q", "source_format")},
            ],
            "expected_constructs": [demo["expected_constructs"][0]],
            "plate_format": 96,
            "plate_name": "API_AB1_Test",
        },
    )
    assert r_ver.status_code == 200
    ver = r_ver.json()
    assert ver["clones_verified"] == 1
    assert ver["clones"][0]["status"] == "PASS_EXACT"
    assert ver["clones"][0]["dual_strand_pct"] > 20.0

    # 4. Session fallback: run batch cloning first, then verify-sanger WITHOUT passing expected_constructs!
    batch_r = client.post(
        "/api/cloning/batch",
        headers=hdrs,
        json={
            "fasta_text": ">MyBinder_01\nQVQLVESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISWSGGSTYYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYCAADRRGYYGSGSYDYWGQGTQVTVSS\n",
            "host": "e_coli",
            "vector_id": "pET28a_gg",
            "assembly_method": "golden_gate_bsai",
            "fusion_tag": "c_his6",
        },
    )
    assert batch_r.status_code == 200
    cds_dna = batch_r.json()["constructs"][0]["cds_dna"]
    fallback_r = client.post(
        "/api/cloning/verify-sanger",
        headers=hdrs,
        json={"reads_text": f">MyBinder_01_Fwd\n{cds_dna}\n"},
    )
    assert fallback_r.status_code == 200
    assert fallback_r.json()["clones"][0]["status"] == "PASS_EXACT"


def test_cli_verify_clones_and_mcp_8th_tool(tmp_path: Path) -> None:
    fix = generate_demo_sanger_qc_fixture()
    ref = fix["expected_constructs"][0]["cds_dna"]

    # Build a heterogeneous Sanger folder containing BOTH binary .ab1 AND .fastq AND .fasta files!
    reads_dir = tmp_path / "sanger_reads"
    reads_dir.mkdir()
    (reads_dir / "A1_VHH_Lead_01_Fwd.ab1").write_bytes(
        build_synthetic_ab1_bytes("A1_VHH_Lead_01_Fwd", "NNNN" + ref[:250] + "NNNN", [5] * 4 + [45] * 250 + [5] * 4)
    )
    (reads_dir / "A1_VHH_Lead_01_Rev.fastq").write_text(
        f"@A1_VHH_Lead_01_Rev\n{reverse_complement(ref[140:])}\n+\n{'I' * len(ref[140:])}\n",
        encoding="utf-8",
    )
    # A3 CDR3 missense in FASTA
    cdr3_idx = 101 * 3
    missense_dna = ref[:cdr3_idx] + "GAT" + ref[cdr3_idx + 3 :]
    (reads_dir / "A3_VHH_Lead_02_Fwd.fasta").write_text(f">A3_VHH_Lead_02_Fwd\n{missense_dna}\n", encoding="utf-8")

    exp_file = tmp_path / "expected.json"
    exp_file.write_text(json.dumps(fix["expected_constructs"][:3]), encoding="utf-8")
    out_cli = tmp_path / "cli_out"

    # 1. CLI `seqclone verify-clones`
    runner = CliRunner()
    res_cli = runner.invoke(
        cli_app,
        ["verify-clones", str(reads_dir), "--expected", str(exp_file), "--out-dir", str(out_cli), "--stem", "plate_r4"],
    )
    assert res_cli.exit_code == 0, res_cli.output
    assert (out_cli / "plate_r4_sanger_qc.csv").exists()
    assert (out_cli / "plate_r4_sanger_plate.svg").exists()
    rep = json.loads((out_cli / "plate_r4_sanger_qc.json").read_text(encoding="utf-8"))
    assert rep["clones_verified"] == 2
    assert rep["status_counts"]["PASS_EXACT"] == 1
    assert rep["status_counts"]["MISSENSE_MUTATION"] == 1

    # 2. 8th MCP tool `verify_sanger_clones`
    mcp = build_mcp_server()
    tools = asyncio.run(mcp.list_tools())
    tool_names = {t.name for t in tools}
    assert len(tool_names) == 8
    assert "verify_sanger_clones" in tool_names

    out_mcp = tmp_path / "mcp_out"
    res_mcp = asyncio.run(
        mcp.call_tool(
            "verify_sanger_clones",
            {
                "reads_or_path": str(reads_dir),
                "expected_or_path": str(exp_file),
                "out_dir": str(out_mcp),
                "stem": "mcp_r4",
            },
        )
    )
    if hasattr(res_mcp, "content"):
        payload_txt = res_mcp.content[0].text
    elif isinstance(res_mcp, tuple):
        payload_txt = res_mcp[0][0].text
    else:
        payload_txt = res_mcp[0].text
    mcp_data = json.loads(payload_txt)
    assert mcp_data["clones_verified"] == 2
    assert mcp_data["status_counts"]["PASS_EXACT"] == 1
    assert mcp_data["status_counts"]["MISSENSE_MUTATION"] == 1
    assert (out_mcp / "mcp_r4_sanger_plate.svg").exists()

    # 3. MCP security guard: UNC network path rejected cleanly before touching filesystem
    from seqclone.mcp_server.server import _load_safe_sanger_reads_input

    with pytest.raises(ValueError, match="UNC|extended"):
        _load_safe_sanger_reads_input("\\\\evil-host\\share\\a.ab1", SeqCloneEngine())
    with pytest.raises(Exception, match="verify_sanger_clones"):
        asyncio.run(mcp.call_tool("verify_sanger_clones", {"reads_or_path": "\\\\evil-host\\share\\a.ab1", "expected_or_path": str(exp_file)}))


def test_codex_r4_adversarial_long_indels_phred_validation_and_abif_edges(tmp_path: Path) -> None:
    """Regression suite covering EVERY Codex Round 4 P1/P2 finding and ABIF binary edge case."""
    import struct

    from seqclone.engine import atomic_write_text

    ref = _demo_ref_dna()

    # 1. P1-1: 64-bp frameshift insertion (>32 bp band!) must map at 100% coverage & report exact 64-bp insertion!
    ins64_payload = "ACGTTGCA" * 8
    q_ins64 = ref[:100] + ins64_payload + ref[100:]
    c_ins64 = verify_single_clone(
        clone_id="ins64", well="C1", construct_id="V", reference_orf_dna=ref, reads=[{"read_id": "r1", "sequence": q_ins64}]
    )
    assert c_ins64["status"] == "FRAMESHIFT_OR_NONSENSE"
    assert c_ins64["coverage_pct"] == 100.0
    ins_vars = [v for v in c_ins64["dna_variants"] if v["type"] == "insertion"]
    assert len(ins_vars) == 1 and ins_vars[0]["length_bp"] == 64

    # 2. P1-1: 66-bp in-frame insertion (divisible by 3) -> MISSENSE_MUTATION inframe_indel at 100% coverage!
    ins66_payload = ("ACGTTGCA" * 8) + "GC"
    q_ins66 = ref[:100] + ins66_payload + ref[100:]
    c_ins66 = verify_single_clone(
        clone_id="ins66", well="C2", construct_id="V", reference_orf_dna=ref, reads=[{"read_id": "r1", "sequence": q_ins66}]
    )
    assert c_ins66["status"] == "MISSENSE_MUTATION" and c_ins66["coverage_pct"] == 100.0
    assert any(v["type"] == "insertion" and v["length_bp"] == 66 for v in c_ins66["dna_variants"])

    # 3. P1-1: 60-bp in-frame deletion (>32 bp band!) -> MISSENSE_MUTATION inframe_indel at 100% coverage!
    q_del60 = ref[:100] + ref[160:]
    c_del60 = verify_single_clone(
        clone_id="del60", well="C3", construct_id="V", reference_orf_dna=ref, reads=[{"read_id": "r1", "sequence": q_del60}]
    )
    assert c_del60["status"] == "MISSENSE_MUTATION" and c_del60["coverage_pct"] == 100.0
    assert any(v["type"] == "deletion" and v["length_bp"] == 60 for v in c_del60["dna_variants"])

    # 4. P1-2: Mismatched sequence / Phred length raises clean ValueError (NEVER IndexError!)
    with pytest.raises(ValueError, match="Phred quality length"):
        verify_single_clone(
            clone_id="bad_q", well="C4", construct_id="V", reference_orf_dna=ref, reads=[{"read_id": "r1", "sequence": ref, "phred": [40]}]
        )
    with pytest.raises(ValueError, match="Phred quality length"):
        parse_sanger_reads_text(json.dumps([{"read_id": "r1", "sequence": ref, "phred": [40, 41]}]))
    eng = SeqCloneEngine()
    with pytest.raises(ValueError, match="Phred quality length"):
        eng.verify_sanger_clones(
            reads=[{"read_id": "r1", "sequence": ref, "phred": [40]}],
            expected_constructs=[{"construct_id": "V", "cds_dna": ref}],
        )

    # 5. P2-4: Caller-supplied spoofed mean_phred_q MUST be ignored in favor of real per-base Phred vector!
    res_spoof = eng.verify_sanger_clones(
        reads=[
            {"read_id": "A1_V_Fwd", "well": "A1", "construct_id": "V", "sequence": ref, "phred": [25] * len(ref), "mean_phred_q": 93.0},
            {"read_id": "A2_V_Fwd", "well": "A2", "construct_id": "V", "sequence": ref, "phred": [45] * len(ref), "mean_phred_q": 10.0},
        ],
        expected_constructs=[
            {"well": "A1", "construct_id": "V", "cds_dna": ref},
            {"well": "A2", "construct_id": "V", "cds_dna": ref},
        ],
    )
    by_w = {c["well"]: c for c in res_spoof["clones"]}
    assert by_w["A1"]["mean_phred_q"] == 25.0
    assert by_w["A2"]["mean_phred_q"] == 45.0
    assert res_spoof["recommended_clones"][0]["best_well"] == "A2"

    # 6. Competing insertion alleles with exact Phred tie -> INCOMPLETE_COVERAGE (ambiguous indel!)
    q_ins_a = ref[:100] + "G" + ref[100:]
    q_ins_b = ref[:100] + "T" + ref[100:]
    c_comp = verify_single_clone(
        clone_id="comp_ins",
        well="C5",
        construct_id="V",
        reference_orf_dna=ref,
        reads=[
            {"read_id": "f", "sequence": q_ins_a, "phred": [40] * len(q_ins_a)},
            {"read_id": "r", "sequence": reverse_complement(q_ins_b), "phred": [40] * len(q_ins_b)},
        ],
    )
    assert c_comp["status"] == "INCOMPLETE_COVERAGE"

    # 7. Reverse-read quality reversal on indel: high-Q (Q45) reversed read with 1-bp insertion beats low-Q (Q18) clean fwd read
    c_rev_indel = verify_single_clone(
        clone_id="rev_ins",
        well="C6",
        construct_id="V",
        reference_orf_dna=ref,
        reads=[
            {"read_id": "f", "sequence": ref, "phred": [18] * len(ref)},
            {"read_id": "r", "sequence": reverse_complement(q_ins_a), "phred": [45] * len(q_ins_a)},
        ],
    )
    assert c_rev_indel["status"] == "FRAMESHIFT_OR_NONSENSE"

    # 8. P1-3: Resource limits reject oversized read (>5000 bp) & oversized read count (>1536)
    with pytest.raises(ValueError, match="exceeds 5000 bp"):
        parse_sanger_reads_text(">BigRead\n" + ("ACGT" * 1500) + "\n")
    with pytest.raises(ValueError, match="exceeds 1536"):
        parse_sanger_reads_text(json.dumps([{"read_id": f"r{i}", "sequence": "ACGT" * 10} for i in range(1540)]))

    # 9. ABIF binary edge cases: PBAS1-only, PBAS2 precedence over PBAS1, inline <=4B SMPL payload, signed PCON (>=128 -> Q0)
    def _build_custom_ab1(entries: list[tuple[bytes, int, bytes]]) -> bytes:
        header_size = 128
        payload_buf = bytearray()
        dir_entries = bytearray()
        cur_off = header_size
        for tag, num, payload in entries:
            dsize = len(payload)
            if dsize <= 4:
                padded = payload.ljust(4, b"\x00")
                dir_entries.extend(struct.pack(">4sihhii", tag, num, 2, 1, dsize, dsize) + padded + struct.pack(">i", 0))
            else:
                dir_entries.extend(struct.pack(">4sihhiiii", tag, num, 2, 1, dsize, dsize, cur_off, 0))
                payload_buf.extend(payload)
                cur_off += dsize
        dir_offset = header_size + len(payload_buf)
        root_entry = struct.pack(">4sihhiiii", b"tdir", 1, 1023, 28, len(entries), len(dir_entries), dir_offset, 0)
        header = (b"ABIF" + struct.pack(">H", 101) + root_entry).ljust(header_size, b"\x00")
        return bytes(header) + bytes(payload_buf) + bytes(dir_entries)

    seq_a = ref[:120].encode("ascii")
    seq_b = reverse_complement(ref[:120]).encode("ascii")
    # PBAS1-only + inline 3-byte SMPL (len=2, "A1") + signed negative PCON byte 0xFE at ends
    ab1_pbas1 = _build_custom_ab1(
        [
            (b"PBAS", 1, seq_a),
            (b"PCON", 1, bytes([250, 250] + [42] * (len(seq_a) - 4) + [250, 250])),
            (b"SMPL", 1, b"\x02A1"),  # 3 bytes <= 4 -> stored INLINE in dataoffset!
        ]
    )
    p1 = parse_ab1_bytes(ab1_pbas1, filename_hint="fallback.ab1", q_cutoff=20)
    assert p1["read_id"] == "A1" and p1["well"] == "A1"
    assert p1["trimmed_5prime_bp"] == 2 and p1["trimmed_3prime_bp"] == 2 and p1["mean_phred_q"] == 42.0

    # PBAS2 must take precedence over PBAS1
    ab1_prec = _build_custom_ab1([(b"PBAS", 1, seq_b), (b"PBAS", 2, seq_a), (b"PCON", 2, bytes([40] * len(seq_a)))])
    p2 = parse_ab1_bytes(ab1_prec, filename_hint="prec.ab1", q_cutoff=20)
    assert p2["sequence"] == seq_a.decode("ascii")

    # 10. P2-6: atomic_write_text blocks symlinked output directory BEFORE resolve() (when OS allows symlinks)
    real_target = tmp_path / "real_target"
    real_target.mkdir()
    link_dir = tmp_path / "symlink_out"
    try:
        link_dir.symlink_to(real_target, target_is_directory=True)
    except OSError:
        pass
    else:
        with pytest.raises(ValueError, match="symlink"):
            atomic_write_text(link_dir, "out.txt", "hello")


def test_claude_signoff_p1_and_p2_regressions() -> None:
    """Regression tests covering every real P1 and P2 caught in the Final Claude Sign-Off Audit."""
    import struct

    from seqclone.science.figmol_bridge import build_figmol_annotation_bundle
    from seqclone.science.humanization import advise_humanization
    from seqclone.science.msa import analyze_msa
    from seqclone.science.sanger_qc import trim_low_quality_ends

    ref = _demo_ref_dna()

    # 1. Claude Shard 1 P1-1: Dead 300-bp Q5 trace with a SINGLE Q25 spike MUST hard-fail to empty (NOT pass untrimmed!)
    noisy_seq = "ACGT" * 75
    noisy_phred = [5] * 300
    noisy_phred[150] = 25
    t_seq, t_ph, t5, t3 = trim_low_quality_ends(noisy_seq, noisy_phred, q_cutoff=20, min_len=20)
    assert (t_seq, t_ph, t5, t3) == ("", [], 300, 0)

    ab1_spike = build_synthetic_ab1_bytes("D1_DeadSpike", noisy_seq, noisy_phred)
    parsed_spike = parse_ab1_bytes(ab1_spike, filename_hint="D1_DeadSpike.ab1", q_cutoff=20)
    assert parsed_spike["low_quality_failed"] is True and parsed_spike["sequence"] == ""
    c_spike = verify_single_clone(
        clone_id="D1", well="D1", construct_id="V", reference_orf_dna=ref, reads=[parsed_spike]
    )
    assert c_spike["status"] == "INCOMPLETE_COVERAGE" and c_spike["coverage_pct"] == 0.0

    # 2. Claude Shard 1 P2-1: Present-but-zero-length PCON tag in ABIF .ab1 MUST raise ValueError (never silently disable Mott trim!)
    seq_b = ref[:120].encode("ascii")
    dir_entries = bytearray()
    dir_entries.extend(struct.pack(">4sihhiiii", b"PBAS", 2, 2, 1, len(seq_b), len(seq_b), 128, 0))
    dir_entries.extend(struct.pack(">4sihhii", b"PCON", 2, 2, 1, 0, 0) + b"\x00\x00\x00\x00" + struct.pack(">i", 0))
    dir_off = 128 + len(seq_b)
    root_entry = struct.pack(">4sihhiiii", b"tdir", 1, 1023, 28, 2, len(dir_entries), dir_off, 0)
    ab1_empty_pcon = (b"ABIF" + struct.pack(">H", 101) + root_entry).ljust(128, b"\x00") + seq_b + bytes(dir_entries)
    with pytest.raises(ValueError, match="PCON length"):
        parse_ab1_bytes(ab1_empty_pcon, filename_hint="empty_pcon.ab1")

    # 3. Claude Shard 1 P2-2: Base-length-weighted mean_phred_q across reads (40 bp @ Q50 + 329 bp @ Q20 != unweighted 35.0!)
    r_short = {"read_id": "short_q50", "sequence": ref[:40], "phred": [50] * 40}
    r_long = {"read_id": "long_q20", "sequence": ref[40:], "phred": [20] * (len(ref) - 40)}
    c_weighted = verify_single_clone(
        clone_id="wtq", well="D2", construct_id="V", reference_orf_dna=ref, reads=[r_short, r_long]
    )
    expected_w_q = round((40 * 50 + (len(ref) - 40) * 20) / float(len(ref)), 1)
    assert c_weighted["mean_phred_q"] == expected_w_q
    assert c_weighted["mean_phred_q"] < 26.0

    # 4. Claude Shard 1 P2-4a: Leader-bearing antibody in humanization -> figmol_bridge MUST NOT double-shift WT liabilities!
    leader = "MGWSCIILFLVATATGVHS"  # 19-aa signal peptide
    # VHH with an NG deamidation liability inside CDR/FR
    vhh_with_liab = (
        "QVQLVESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISWNGGSTYYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYCAADRRGYYGSGSYDYWGQGTQVTVSS"
    )
    full_with_leader = leader + vhh_with_liab
    hum_plan = advise_humanization(full_with_leader, name="LeaderVHH")
    msa_full = analyze_msa(f">LeaderVHH\n{full_with_leader}\n>LeaderVHH_mut\n{full_with_leader}\n")
    # Pass humanization_plan + msa_full WITHOUT antibody_result (exact path Claude flagged!)
    bundle = build_figmol_annotation_bundle(
        chain="H",
        construct_id="LeaderVHH",
        msa_analysis=msa_full,
        antibody_result=None,
        humanization_plan=hum_plan,
    )
    ng_pos_in_full = full_with_leader.index("NG") + 1  # 1-based position of 'N' in full sequence
    liab_positions = [r["seq_pos"] for r in bundle["residues"] if any("NG" in x for x in r["liabilities"])]
    assert ng_pos_in_full in liab_positions, f"Expected liability at {ng_pos_in_full}, got {liab_positions}"
    assert (ng_pos_in_full + len(leader)) not in liab_positions

    # 5. Claude Shard 1 P2-4b: Ambiguous duplicate substring in _align_offset MUST raise ValueError!
    tandem_msa = analyze_msa(f">Tandem\n{vhh_with_liab + vhh_with_liab}\n>Tandem2\n{vhh_with_liab + vhh_with_liab}\n")
    with pytest.raises(ValueError, match="Ambiguous coordinate alignment"):
        build_figmol_annotation_bundle(
            chain="H", construct_id="Tandem", msa_analysis=tandem_msa, humanization_plan=hum_plan
        )


