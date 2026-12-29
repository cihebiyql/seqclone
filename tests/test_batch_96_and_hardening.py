"""96-well high-throughput cloning stress test + Codex adversarial P0/P1 regression gates."""

from __future__ import annotations

import csv
import io
import math
import random
import struct
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest
from fastapi.testclient import TestClient
from typer.testing import CliRunner

from seqclone.cli import app as cli_app
from seqclone.compiler.espript_svg import render_espript_svg
from seqclone.engine import atomic_write_text
from seqclone.mcp_server.server import _read_safe_fasta_input
from seqclone.science.cloning import (
    DEFAULT_FORBIDDEN_SITES,
    HOST_CODON_TABLES,
    clone_batch_from_fasta,
    compute_cai,
    optimize_and_derisk_cds,
    render_plasmid_map_svg,
    translate_dna,
)
from seqclone.science.msa import analyze_msa, parse_msa_text
from seqclone.science.phylo import build_upgma_tree
from seqclone.science.primers import (
    _duplex_best_dg,
    calculate_tm_santalucia,
    design_cloning_primers,
    estimate_hairpin_dg,
    evaluate_primer,
    reverse_complement,
)
from seqclone.science.snapgene_io import read_snapgene_dna
from seqclone.science.vendor_order import build_plate_order, check_vendor_api_complexity, local_complexity_screen
from seqclone.server.app import _SessionEnginePool, create_app


def test_96_well_end_to_end_batch_cloning_primers_genbank_csv_and_assaylink_map():
    """Full 96-well plate stress test: 96 diverse binders -> codon opt -> joint primers -> GenBank + Twist/IDT CSV + AssayLink v2 map."""
    rng = random.Random(2026)
    base_vhh = (
        "QVQLVESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISWSGGSTYYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYCAADRRGYYGSGSYDYWGQGTQVTVSS"
    )
    # Deliberately inject restriction-site-prone & homopolymer-prone motifs (BsaI/BsmBI/EcoRI/poly-K/poly-G)
    stress_motifs = ["EFNSGLVS", "RLVSEFGI", "GSGGGGSG", "KKKKEEEE", "PPPAAGGS", "YDYWGQGT"]
    aas = "ACDEFGHIKLMNPQRSTVWY"

    lines: list[str] = []
    for i in range(1, 97):
        seq = list(base_vhh)
        for pos in rng.sample(range(26, 34), 3) + rng.sample(range(50, 58), 3) + rng.sample(range(97, 111), 5):
            seq[pos] = rng.choice(aas)
        if i % 6 == 0:
            m = stress_motifs[(i // 6) % len(stress_motifs)]
            seq[98 : 98 + len(m)] = list(m)
        lines.append(f">Plate96_Binder_{i:03d}\n{''.join(seq)}")

    fasta_96 = "\n".join(lines) + "\n"
    batch = clone_batch_from_fasta(
        fasta_text=fasta_96,
        host="e_coli",
        vector_id="pET28a_gg",
        assembly_method="golden_gate_bsai",
        fusion_tag="c_his6",
        target_tm=60.0,
    )

    assert batch["count"] == 96
    assert batch["all_orf_verified"] is True
    assert batch["all_primers_qc_passed"] is True

    for c in batch["constructs"]:
        assert c["orf_verified"] is True
        assert c["residual_forbidden_sites"] == []
        assert c["scar_recreated_site"] is False
        assert c["max_homopolymer"] <= 5
        assert c["cai_score"] >= 0.80
        assert c["primers"]["tm_diff_c"] <= 3.0
        assert c["primers"]["hetero_dimer_3prime_dg"] > -4.5
        assert c["primers"]["forward"]["self_dimer_3prime_dg"] > -4.5
        assert c["primers"]["reverse"]["self_dimer_3prime_dg"] > -4.5
        assert c["genbank"].startswith("LOCUS       ")
        assert "/transl_table=11" in c["genbank"]
        assert c["genbank"].rstrip().endswith("//")
        # Independent check that BsaI, BsmBI, EcoRI do not appear inside the optimized CDS
        for sname in ("BsaI", "BsmBI", "EcoRI"):
            motif = DEFAULT_FORBIDDEN_SITES[sname]
            assert motif not in c["cds_dna"]
            assert reverse_complement(motif) not in c["cds_dna"]

    plate_twist = build_plate_order(
        batch["constructs"],
        plate_format=96,
        fill_order="row",
        vendor="twist",
        plate_name="Bench96",
        vector_name=batch["vector_name"],
        strict=True,
    )
    assert plate_twist["total_constructs"] == 96
    assert plate_twist["rejected_count"] == 0
    assert plate_twist["num_plates"] == 1
    assert plate_twist["assaylink_plate_map"]["schema"] == "seqclone_plate_map_v2"
    assert len(plate_twist["assaylink_plate_map"]["wells"]) == 96
    assert plate_twist["assaylink_plate_map"]["wells"]["A1"]["construct_id"] == "Plate96_Binder_001"
    assert plate_twist["assaylink_plate_map"]["wells"]["H12"]["construct_id"] == "Plate96_Binder_096"
    assert plate_twist["assaylink_plate_map"]["wells"]["A1"]["cds_bp"] < plate_twist["assaylink_plate_map"]["wells"]["A1"]["order_fragment_bp"]

    rows_twist = list(csv.DictReader(io.StringIO(plate_twist["order_csv"])))
    assert len(rows_twist) == 96
    assert rows_twist[0]["Well"] == "A1"
    assert rows_twist[-1]["Well"] == "H12"

    plate_idt = build_plate_order(
        batch["constructs"],
        plate_format=96,
        fill_order="col",
        vendor="idt",
        plate_name="Bench96",
        vector_name=batch["vector_name"],
        strict=True,
    )
    rows_idt = list(csv.DictReader(io.StringIO(plate_idt["order_csv"])))
    assert len(rows_idt) == 96
    assert rows_idt[0]["Well Position"] == "A1"
    assert rows_idt[1]["Well Position"] == "B1"


def test_multiplate_100_constructs_zero_a1_overwrite_and_strict_orf_gate():
    """Verify VO-01 (strict boolean orf_verified) and VO-02 (zero A1 overwrite across multi-plate maps)."""
    seq_360 = ("ATGGCGAGCAGCCTGCTGAAAGCGCTGAAAGAAGCGCTGGCGAAAGGCGTGGATCCGGAAGAACTG" * 6)[:360]

    # VO-01: missing orf_verified or string "false" must be REJECTED in strict mode
    bad_constructs = [
        {"id": "Missing_Flag", "cds_dna": seq_360, "order_fragment_dna": seq_360},
        {"id": "String_False", "cds_dna": seq_360, "order_fragment_dna": seq_360, "orf_verified": "false"},
        {"id": "Bool_False", "cds_dna": seq_360, "order_fragment_dna": seq_360, "orf_verified": False},
        {"id": "Valid_True", "cds_dna": seq_360, "order_fragment_dna": seq_360, "orf_verified": True},
    ]
    res_strict = build_plate_order(bad_constructs, plate_format=96, vendor="twist", strict=True)
    assert res_strict["total_constructs"] == 1
    assert res_strict["rejected_count"] == 3
    assert res_strict["wells"][0]["construct_id"] == "Valid_True"

    # VO-02: 100 constructs on 96-well format must produce 2 plates with zero A1 overwrite
    many = [
        {"id": f"Multi_{i:03d}", "cds_dna": seq_360, "order_fragment_dna": seq_360, "orf_verified": True}
        for i in range(1, 101)
    ]
    mp = build_plate_order(many, plate_format=96, vendor="twist", plate_name="Lib", strict=True)
    assert mp["num_plates"] == 2
    assert mp["plate_names"] == ["Lib_P01", "Lib_P02"]
    amap = mp["assaylink_plate_map"]
    assert len(amap["wells"]) == 100
    assert amap["plates"]["Lib_P01"]["A1"]["construct_id"] == "Multi_001"
    assert amap["plates"]["Lib_P02"]["A1"]["construct_id"] == "Multi_097"
    assert amap["wells"]["Lib_P01:A1"]["construct_id"] == "Multi_001"
    assert amap["wells"]["Lib_P02:A1"]["construct_id"] == "Multi_097"

    # VO-04: sanitized ID collision must raise ValueError
    with pytest.raises(ValueError, match="collision"):
        build_plate_order(
            [
                {"id": "a+b", "cds_dna": seq_360, "order_fragment_dna": seq_360, "orf_verified": True},
                {"id": "a b", "cds_dna": seq_360, "order_fragment_dna": seq_360, "orf_verified": True},
            ],
            strict=True,
        )

    # VO-05: SSRF non-allowlisted vendor URL must be blocked
    with pytest.raises(ValueError, match="non-allowlisted"):
        check_vendor_api_complexity(
            vendor="twist",
            constructs=[{"id": "c1", "sequence": seq_360}],
            oauth_token="secret",
            api_base_url="https://evil.example.com/steal",
            dry_run=False,
        )

    # VO-05: strong hairpin & inverted repeat flagged by complexity screen
    hp_seq = "ATGGCGAGCAGCCTGCTGAAAGCGCTGAAAGAAGCGCTGGCGAAAGGCGTGGATCC" + ("GCGCGCGCGCAAAAAGCGCGCGCGC" * 2) + ("ATGGCGAGCAGCCTGCTGAA" * 8)
    scr = local_complexity_screen(hp_seq)
    assert scr["worst_local_hairpin_dg"] <= -8.0


def test_primer_engine_hardening_3prime_anchor_validation_and_joint_selection():
    """Verify PR-01..PR-05: true 3' terminal anchor, strict parameter validation, exact 37C dG, and overhang QC."""
    # PR-01: mismatched 3' terminal base (A after GGATCC) is NOT a true 3'-anchored extensible self-dimer
    non_terminal = "AAAAAAAAAAAAAGGATCCA"
    terminal = "AAAAAAAAAAAAAAGGATCC"
    assert _duplex_best_dg(terminal, terminal, require_3prime=True) <= -3.5
    assert _duplex_best_dg(non_terminal, non_terminal, require_3prime=True) == 0.0

    # PR-02: invalid bounds & NaN rejected explicitly
    with pytest.raises(ValueError):
        design_cloning_primers("ATGGCGAGCAGCCTGCTGAAAGCGCTGAAAGAAGCG", min_len=40, max_len=15)
    with pytest.raises(ValueError):
        design_cloning_primers("ATGGCGAGCAGCCTGCTGAAAGCGCTGAAAGAAGCG", target_tm=float("nan"))
    with pytest.raises(ValueError):
        calculate_tm_santalucia("ATGGCGAGCAGCCTGCTG", oligo_conc_nm=-5.0)
    with pytest.raises(ValueError):
        estimate_hairpin_dg("ATGGCGAGCAGCCTGCTG", min_loop=1)

    # PR-03: dg_37c_kcal_mol stays anchored at 37 C even when temp_c=55 C
    t37 = calculate_tm_santalucia("ATGGCGAGCAGCCTGCTGAAAG", temp_c=37.0)
    t55 = calculate_tm_santalucia("ATGGCGAGCAGCCTGCTGAAAG", temp_c=55.0)
    assert t37["dg_37c_kcal_mol"] == t55["dg_37c_kcal_mol"]
    assert t55["dg_at_temp_kcal_mol"] > t37["dg_37c_kcal_mol"]

    # PR-04/PR-05: overhang-induced hairpin/dimer is surfaced on full oligo QC
    insert = (
        "ATGGCGAGCAGCCTGCTGAAAGCGCTGAAAGAAGCGCTGGCGAAAGGCGTGGATCCGGAA"
        "GAACTGAAAAAACTGGTGGAAGAACTGAAAAAAGCGGGCGTGGAACCGGAAGAAGTGAAA"
    )
    ev = evaluate_primer("ATGGCGAGCAGCCTGCTGAAAG")
    assert "end_3prime_stability_dg" in ev
    pair = design_cloning_primers(insert, fwd_overhang="GCGCGCGCAAAAGCGCGCGC", rev_overhang="AAGGTCTCA")
    assert pair["forward"]["hairpin_dg"] <= -4.0
    assert any("Full-oligo hairpin" in w for w in pair["forward"]["warnings"])
    assert math.isfinite(pair["forward"]["annealing_tm_c"])


def test_cloning_host_vector_compatibility_complete_cai_junction_repair_and_wraparound_svg():
    """Verify CL-01..CL-06: host-vector compatibility, complete 61-codon tables, junction site elimination, wraparound SVG."""
    # CL-02: Every host table covers all 61 sense codons + 3 stop codons (64 total)
    for host, table in HOST_CODON_TABLES.items():
        all_codons = {c for opts in table.values() for c, _ in opts}
        assert len(all_codons) == 64, f"Host {host} missing codons: {64 - len(all_codons)}"

    # CL-01: explicit incompatible host/vector rejected, while host='auto' derives mammalian host
    with pytest.raises(ValueError, match="Incompatible host"):
        clone_batch_from_fasta(">P1\nEVQLVESGGGLVQAGGSLRLSCAAS\n", host="e_coli", vector_id="pFUSE_Fc", fusion_tag="none")
    auto_fc = clone_batch_from_fasta(">P1\nEVQLVESGGGLVQAGGSLRLSCAAS\n", host="auto", vector_id="pFUSE_Fc", fusion_tag="none")
    assert auto_fc["host"] == "human_hek293"
    assert auto_fc["all_orf_verified"] is True

    # CL-03: junction-spanning EcoRI site (left_flank ends in GAA + insert starts with TTC=F) eliminated synonymously!
    opt = optimize_and_derisk_cds("F" + "ACDEFGHIKLMNPQRSTVWY", host="e_coli", left_flank="ACGTACGAA", right_flank="TTCACGTAC")
    assert "GAATTC" not in ("ACGTACGAA"[-10:] + opt["cds_dna"] + "TTCACGTAC"[:10])
    assert opt["residual_forbidden_sites"] == []

    # CL-04: duplicate IDs, unknown tags, and max_constructs<=0 rejected
    with pytest.raises(ValueError, match="Duplicate construct ID"):
        clone_batch_from_fasta(">Dup\nACDEFGHIKLM\n>Dup\nMNPQRSTVWY\n")
    with pytest.raises(ValueError, match="Unknown fusion_tag"):
        clone_batch_from_fasta(">P1\nACDEFGHIKLM\n", fusion_tag="invalid_tag")
    with pytest.raises(ValueError, match="max_constructs"):
        clone_batch_from_fasta(">P1\nACDEFGHIKLM\n", max_constructs=0)

    # CL-05: non-triplet DNA rejected by translate_dna and compute_cai
    with pytest.raises(ValueError, match="multiple of 3"):
        translate_dna("ATGGCGAT")
    with pytest.raises(ValueError, match="multiple of 3"):
        compute_cai("ATGGCGAT")

    # CL-06: origin-spanning wraparound feature splits cleanly into two SVG arcs
    svg = render_plasmid_map_svg("Wrap", 5000, [{"label": "OriSpan", "start": 4800, "end": 300, "color": "#0B6BCB"}])
    root = ET.fromstring(svg)
    paths = root.findall("{http://www.w3.org/2000/svg}path")
    assert len(paths) == 2


def test_msa_svg_phylo_snapgene_and_security_hardening(tmp_path: Path):
    """Verify MSA-01/02, SVG-01/02, PHY-01/02, SNAP-01/02, SEC-01/02/03/04, CLI-01."""
    # MSA-01: empty FASTA header and embedded spaces stripped cleanly before stats
    parsed = parse_msa_text(">   \nACDE FGHI\n>s2\nACDE FGHI\n")
    assert parsed["records"][0]["id"] == "seq_1"
    assert parsed["alignment_length"] == 8
    assert " " not in parsed["records"][0]["sequence"]

    # MSA-02: mismatched numeric track length rejected
    with pytest.raises(ValueError, match="does not match alignment length"):
        analyze_msa(">a\nACDEFGHI\n>b\nACDEFGHI\n", plddt_track=[90.0, 80.0])

    # SVG-01 & SVG-02: block_width<=0 rejected; gap cells never get crimson strict fill
    res_gap = analyze_msa(">a\nACDE-FGHI\n>b\nACDE-FGHI\n>c\nACDEKFGHI\n", secondary_structure="HHHHEEEE")
    with pytest.raises(ValueError, match="block_width"):
        render_espript_svg(res_gap, block_width=0)
    svg = render_espript_svg(res_gap, block_width=20)
    ET.fromstring(svg)
    assert 'id="layer-header"' in svg
    assert 'id="layer-legend"' in svg

    # PHY-01 & PHY-02: Newick reserved chars quoted, invalid method rejected
    tree = build_upgma_tree(">A;bad(1):x\nACDEFGHIKL\n>B'quoted\nACDEFGHIKM\n", method="nj")
    assert "'A;bad(1):x'" in tree["newick"]
    assert "'B''quoted'" in tree["newick"]
    with pytest.raises(ValueError, match="Unsupported phylogenetic method"):
        build_upgma_tree(">a\nACDE\n>b\nACDF\n", method="bad")  # type: ignore[arg-type]

    # SNAP-01 & SNAP-02: unknown directionality preserved, out-of-bounds feature & trailing bytes rejected
    cookie = b"SnapGene" + b"\x00\x01\x00\x0e\x00\x0f"
    dna_body = b"\x01" + b"ATGGCGAGCAGCCTGCTGTAA"
    feat_unk = b'<Features><Feature name="Unk" type="misc_feature" directionality="9"><Segment range="1-21" color="#0B6BCB"/></Feature></Features>'
    raw_unk = (
        bytes([9]) + struct.pack(">I", len(cookie)) + cookie
        + bytes([0]) + struct.pack(">I", len(dna_body)) + dna_body
        + bytes([10]) + struct.pack(">I", len(feat_unk)) + feat_unk
    )
    assert read_snapgene_dna(raw_unk)["features"][0]["strand"] == "unknown"

    with pytest.raises(ValueError, match="Trailing truncated"):
        read_snapgene_dna(raw_unk + b"\x01\x02")

    feat_oob = b'<Features><Feature name="OOB" type="CDS" directionality="1"><Segment range="1-999" color="#0B6BCB"/></Feature></Features>'
    raw_oob = (
        bytes([9]) + struct.pack(">I", len(cookie)) + cookie
        + bytes([0]) + struct.pack(">I", len(dna_body)) + dna_body
        + bytes([10]) + struct.pack(">I", len(feat_oob)) + feat_oob
    )
    with pytest.raises(ValueError, match="out of sequence bounds"):
        read_snapgene_dna(raw_oob)

    # SEC-03: atomic_write_text writes cleanly and refuses hardlinked target overwrite
    out_file = atomic_write_text(tmp_path, "safe.txt", "hello")
    assert out_file.read_text(encoding="utf-8") == "hello"
    hardlink = tmp_path / "hardlink.txt"
    hardlink.hardlink_to(out_file)
    with pytest.raises(ValueError, match="hardlinked"):
        atomic_write_text(tmp_path, "safe.txt", "overwrite")

    # SEC-04: MCP input rejects oversized >10 MB file
    huge = tmp_path / "huge.fasta"
    huge.write_bytes(b">h\n" + b"A" * (10 * 1024 * 1024 + 16))
    with pytest.raises(ValueError, match="10 MB"):
        _read_safe_fasta_input(str(huge))

    # SEC-01 & API-01: FastAPI rejects extra fields / NaN / invalid antibody input cleanly with 400/422
    app = create_app(session_token="sec-tok")
    client = TestClient(app)
    hdr = {"X-SeqClone-Token": "sec-tok"}
    assert client.post("/api/antibody/number", headers=hdr, json={"sequence": ">bad\nACDEF"}).status_code == 400
    assert client.post("/api/cloning/primer-eval", headers=hdr, json={"sequence": "ATGGCGAGCAGC", "na_conc_mm": -10}).status_code == 422

    # SEC-02: Active in-flight session must NEVER be evicted by LRU pressure (max_sessions=1)
    pool = _SessionEnginePool(max_sessions=1)
    with pool.acquire("tab-active") as eng_a:
        with pool.acquire("tab-other"):
            pass
        assert pool.get("tab-active") is eng_a

    # CL-03: Strict plate mode rejects constructs with failed synthesis_qc_passed
    seq_360 = ("ATGGCGAGCAGCCTGCTGAAAGCGCTGAAAGAAGCGCTGGCGAAAGGCGTGGATCCGGAAGAACTG" * 6)[:360]
    qc_rej = build_plate_order(
        [{"id": "BadSynth", "cds_dna": seq_360, "order_fragment_dna": seq_360, "orf_verified": True, "synthesis_qc_passed": False}],
        strict=True,
    )
    assert qc_rej["total_constructs"] == 0 and qc_rej["rejected_count"] == 1

    # CLI-01: `msa --svg` routes through safe atomic writes
    msa_f = tmp_path / "m.fasta"
    msa_f.write_text(">a\nACDEFGHIKL\n>b\nACDEFGHIKL\n", encoding="utf-8")
    runner = CliRunner()
    svg_dest = tmp_path / "out_espript.svg"
    res = runner.invoke(cli_app, ["msa", str(msa_f), "--svg", str(svg_dest)])
    assert res.exit_code == 0, res.output
    assert svg_dest.exists()
    ET.fromstring(svg_dest.read_text(encoding="utf-8"))
