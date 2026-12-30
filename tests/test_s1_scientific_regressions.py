"""Regression tests for the three S1 scientific correctness bugs in SeqClone:
  - S1-1: Wet-lab QC unrecognized values silently flipped to PASS & poor-affinity-only default PASS
  - S1-2: Affinity metric merging (IC50/EC50 -> XC50), censored bounds dropped, unitless columns assumed nM, round(f,4) zeroing
  - S1-3: ESPript secondary structure misalignment/silent padding, X/non-standard AA marked strict conserved, hardcoded legend
"""

from __future__ import annotations

import json
import math
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from seqclone import __version__
from seqclone.compiler.espript_svg import render_espript_svg
from seqclone.engine import SeqCloneEngine
from seqclone.science.figmol_bridge import build_figmol_annotation_bundle
from seqclone.science.msa import analyze_msa
from seqclone.science.phylo import build_upgma_tree
from seqclone.science.wetlab_overlay import map_wetlab_to_sequences, parse_wetlab_assay_data
from seqclone.server.app import create_app

# ==============================================================================
# S1-1: WET-LAB QC NORMALIZATION & FALLBACK INFERENCE
# ==============================================================================


def test_s1_1_qc_whitelist_and_unrecognized_strings_never_flip_to_pass():
    csv_text = "\n".join(
        [
            "construct_id,kd_nm,tm_c,monomer_pct,overall_qc",
            "C_Rej,1.0,72.0,98.5,REJECTED",
            "C_Pass,1.0,72.0,98.5,PASSED",
            "C_NonBinder,1.0,72.0,98.5,NON-BINDER",
            "C_DidNotBind,1.0,72.0,98.5,DID NOT BIND",
            "C_Maybe,1.0,72.0,98.5,MAYBE",
        ]
    )
    parsed = parse_wetlab_assay_data(csv_text)
    by_id = {r["construct_id"]: r for r in parsed["records"]}

    assert by_id["C_Rej"]["qc_status"] == "FAIL"
    assert by_id["C_Rej"]["qc_status_source"] == "explicit"

    assert by_id["C_Pass"]["qc_status"] == "PASS"
    assert by_id["C_Pass"]["qc_status_source"] == "explicit"

    for cid, raw_label in (
        ("C_NonBinder", "NON-BINDER"),
        ("C_DidNotBind", "DID NOT BIND"),
        ("C_Maybe", "MAYBE"),
    ):
        rec = by_id[cid]
        assert rec["qc_status"] == "UNRECOGNIZED", f"{cid} ({raw_label}) must not flip to {rec['qc_status']}"
        assert rec["qc_status_raw"] == raw_label
        assert rec["qc_status_source"] == "unrecognized_explicit"
        assert rec["warnings"], f"{cid} must emit a warning for unrecognized QC status"
        assert rec["colors"]["qc"] != "#0B7A56"  # Never green PASS

    assert parsed["qc_counts"]["UNRECOGNIZED"] == 3
    assert parsed["qc_counts"]["PASS"] == 1
    assert parsed["qc_counts"]["FAIL"] == 1


def test_s1_1_fallback_inference_respects_poor_affinity_censored_and_all_qc_fields():
    # 1. Poor affinity alone (kd_nm=5000) or combined with good Tm/Monomer must NOT infer PASS
    csv_text = "\n".join(
        [
            "construct_id,kd_nm,tm_c,monomer_pct,overall_qc",
            "C_PoorOnly,5000,,,",
            "C_PoorWithGoodBiophys,5000,72.0,98.5,",
            "C_CensoredHigh,>1000,72.0,98.5,",
            "C_CensoredMid,>100,72.0,98.5,",
            "C_EmptyAll,,,,",
            "C_ExplicitUnmeasured,1.0,72.0,98.5,UNMEASURED",
            "C_GoodInferred,2.0,70.0,97.0,",
        ]
    )
    parsed = parse_wetlab_assay_data(csv_text)
    by_id = {r["construct_id"]: r for r in parsed["records"]}

    assert by_id["C_PoorOnly"]["qc_status"] == "FAIL"
    assert by_id["C_PoorOnly"]["qc_status_source"] == "inferred_from_metrics"

    assert by_id["C_PoorWithGoodBiophys"]["qc_status"] == "FAIL"
    assert by_id["C_PoorWithGoodBiophys"]["qc_status_source"] == "inferred_from_metrics"

    assert by_id["C_CensoredHigh"]["qc_status"] == "FAIL"
    assert by_id["C_CensoredHigh"]["qc_status_source"] == "inferred_from_metrics"

    assert by_id["C_CensoredMid"]["qc_status"] == "WARN"
    assert by_id["C_CensoredMid"]["qc_status_source"] == "inferred_from_metrics"

    assert by_id["C_EmptyAll"]["qc_status"] == "UNMEASURED"
    assert by_id["C_EmptyAll"]["qc_status_source"] == "unmeasured"

    assert by_id["C_ExplicitUnmeasured"]["qc_status"] == "UNMEASURED"
    assert by_id["C_ExplicitUnmeasured"]["qc_status_source"] == "explicit"

    assert by_id["C_GoodInferred"]["qc_status"] == "PASS"
    assert by_id["C_GoodInferred"]["qc_status_source"] == "inferred_from_metrics"

    # 2. If one QC column is empty but another QC column is populated, do NOT fall back to inferred PASS
    multi_qc_csv = "construct_id,overall_qc,qc_status,tm_c,monomer_pct\nC_Multi,,NON-BINDER,72.0,98.5\n"
    parsed_multi = parse_wetlab_assay_data(multi_qc_csv)
    assert parsed_multi["records"][0]["qc_status"] == "UNRECOGNIZED"
    assert parsed_multi["records"][0]["qc_status_raw"] == "NON-BINDER"


# ==============================================================================
# S1-2: AFFINITY METRIC IDENTITY, CENSORING, UNITS & SIGNIFICANT DIGITS
# ==============================================================================


def test_s1_2_split_affinity_metrics_explicit_prefixes_and_distinct_scales():
    csv_text = "\n".join(
        [
            "construct_id,kd_nm,ki_nm,ic50_nm,ec50_nm,overall_qc",
            "C_Kd,0.85,,,,PASS",
            "C_Ki,,0.85,,,PASS",
            "C_IC50,,,0.85,,PASS",
            "C_EC50,,,,0.85,PASS",
            "C_Both,2.5,,18.0,,PASS",
        ]
    )
    parsed = parse_wetlab_assay_data(csv_text)
    by_id = {r["construct_id"]: r for r in parsed["records"]}

    assert by_id["C_Kd"]["kd_nm"] == 0.85
    assert by_id["C_Kd"]["labels"]["affinity"] == "Kd=0.85 nM"
    assert by_id["C_Kd"]["primary_affinity"]["metric"] == "kd"
    assert by_id["C_Kd"]["primary_affinity"]["color_scale"] == "kd_binding_nm"

    assert by_id["C_Ki"]["ki_nm"] == 0.85
    assert by_id["C_Ki"]["labels"]["affinity"] == "Ki=0.85 nM"
    assert by_id["C_Ki"]["primary_affinity"]["metric"] == "ki"

    assert by_id["C_IC50"]["ic50_nm"] == 0.85
    assert by_id["C_IC50"]["xc50_nm"] is None  # Must NOT merge IC50 into xc50_nm!
    assert by_id["C_IC50"]["labels"]["affinity"] == "IC50=0.85 nM"
    assert by_id["C_IC50"]["primary_affinity"]["metric"] == "ic50"
    assert by_id["C_IC50"]["primary_affinity"]["color_scale"] == "ic50_potency_nm"
    assert by_id["C_IC50"]["colors"]["affinity"] != by_id["C_Kd"]["colors"]["affinity"]

    assert by_id["C_EC50"]["ec50_nm"] == 0.85
    assert by_id["C_EC50"]["xc50_nm"] is None  # Must NOT merge EC50 into xc50_nm!
    assert by_id["C_EC50"]["labels"]["affinity"] == "EC50=0.85 nM"
    assert by_id["C_EC50"]["primary_affinity"]["metric"] == "ec50"
    assert by_id["C_EC50"]["primary_affinity"]["color_scale"] == "ec50_potency_nm"
    assert by_id["C_EC50"]["colors"]["affinity"] != by_id["C_Kd"]["colors"]["affinity"]

    # Both Kd and IC50 preserved independently on the same construct
    assert by_id["C_Both"]["kd_nm"] == 2.5
    assert by_id["C_Both"]["ic50_nm"] == 18.0
    assert set(by_id["C_Both"]["affinity_metrics"].keys()) == {"kd", "ic50"}

    # Downstream FigMOL export retains split metrics
    msa = analyze_msa(">C_Both\nACDEFGHIKLMNPQRSTVWY\n>C_Ref\nACDEFGHIKLMNPQRSTVWY\n")
    bundle = build_figmol_annotation_bundle(
        chain="H",
        construct_id="C_Both",
        msa_analysis=msa,
        wetlab_record=by_id["C_Both"],
    )
    assert bundle["wetlab_context"]["kd_nm"] == 2.5
    assert bundle["wetlab_context"]["ic50_nm"] == 18.0
    assert bundle["wetlab_context"]["primary_affinity"]["metric"] == "kd"


def test_s1_2_censored_bounds_preserved_styled_distinctly_and_rendered_in_phylo():
    csv_text = "\n".join(
        [
            "construct_id,kd_nm,ic50_nm,tm_c,monomer_pct",
            "S_Exact,100,,70.0,97.0",
            "S_Gt100,>100,,70.0,97.0",
            "S_Gt1000,>1000,,70.0,97.0",
            "S_Ge500,≥500,,70.0,97.0",
            "S_Lt1,<1,,70.0,97.0",
            "S_Le05,,≤0.5,70.0,97.0",
        ]
    )
    parsed = parse_wetlab_assay_data(csv_text)
    by_id = {r["construct_id"]: r for r in parsed["records"]}

    assert by_id["S_Gt100"]["kd_nm"] is None
    assert by_id["S_Gt100"]["kd_nm_lower_bound"] == 100.0
    assert by_id["S_Gt100"]["primary_affinity"]["censored"] is True
    assert by_id["S_Gt100"]["primary_affinity"]["censoring"] == "lower_bound"
    assert by_id["S_Gt100"]["labels"]["affinity"] == "Kd>100 nM"
    assert by_id["S_Gt100"]["styles"]["affinity"] == "censored_dashed"
    assert by_id["S_Gt100"]["colors"]["affinity"] != by_id["S_Exact"]["colors"]["affinity"]
    assert by_id["S_Gt100"]["qc_status"] != "PASS"

    assert by_id["S_Gt1000"]["kd_nm_lower_bound"] == 1000.0
    assert by_id["S_Gt1000"]["labels"]["affinity"] == "Kd>1000 nM"
    assert by_id["S_Gt1000"]["qc_status"] == "FAIL"

    assert by_id["S_Ge500"]["kd_nm_lower_bound"] == 500.0
    assert by_id["S_Ge500"]["labels"]["affinity"] == "Kd>=500 nM"

    assert by_id["S_Lt1"]["kd_nm"] is None
    assert by_id["S_Lt1"]["kd_nm_upper_bound"] == 1.0
    assert by_id["S_Lt1"]["primary_affinity"]["censored"] is True
    assert by_id["S_Lt1"]["primary_affinity"]["censoring"] == "upper_bound"
    assert by_id["S_Lt1"]["labels"]["affinity"] == "Kd<1 nM"
    assert by_id["S_Lt1"]["styles"]["affinity"] == "censored_dashed"

    assert by_id["S_Le05"]["ic50_nm_upper_bound"] == 0.5
    assert by_id["S_Le05"]["labels"]["affinity"] == "IC50<=0.5 nM"

    # Sort semantics: <1 < exact 100 < >100 < >1000
    def sk(cid: str) -> tuple[int, float, int]:
        return tuple(by_id[cid]["primary_affinity"]["sort_key"])

    assert sk("S_Lt1") < sk("S_Exact") < sk("S_Gt100") < sk("S_Gt1000")

    # Phylogram SVG renders censored label and dashed outline
    msa_txt = "\n".join(
        [
            ">S_Exact\nACDEFGHIKLMNPQRSTVWY",
            ">S_Gt1000\nACDEFGHIKLMNPQRSTVWF",
            ">S_Lt1\nACDEFGHIKLMNPQRSTVWW",
            ">S_Le05\nACDEFGHIKLMNPQRSTVWH",
        ]
    )
    mapped = map_wetlab_to_sequences(parsed, sequence_ids=["S_Exact", "S_Gt1000", "S_Lt1", "S_Le05"])
    tree = build_upgma_tree(msa_txt, wetlab_by_taxon=mapped["by_sequence_id"])
    ET.fromstring(tree["svg"])
    assert "Kd&gt;1000 nM" in tree["svg"]
    assert "IC50&lt;=0.5 nM" in tree["svg"]
    assert "stroke-dasharray" in tree["svg"]


def test_s1_2_explicit_units_molar_conversion_sig_digits_and_bare_column_rejection():
    # Explicit unit columns convert accurately without round(f, 4) zeroing
    csv_units = "\n".join(
        [
            "construct_id,kd_m,kd_um,kd_pm,kd_nm,ic50_um,overall_qc",
            "U_Molar,4.2E-9,,,,,PASS",
            "U_Micro,,0.05,,,,PASS",
            "U_Pico,,,250,,,PASS",
            "U_TinyNm,,,,4.2E-9,,PASS",
            "U_CensMicro,,,,,>1,WARN",
        ]
    )
    parsed = parse_wetlab_assay_data(csv_units)
    by_id = {r["construct_id"]: r for r in parsed["records"]}

    assert by_id["U_Molar"]["kd_nm"] == pytest.approx(4.2, rel=1e-6)
    assert by_id["U_Molar"]["labels"]["affinity"] == "Kd=4.2 nM"

    assert by_id["U_Micro"]["kd_nm"] == pytest.approx(50.0, rel=1e-6)
    assert by_id["U_Pico"]["kd_nm"] == pytest.approx(0.25, rel=1e-6)

    # 4.2E-9 nM must NOT be crushed to 0.0 and turned into "n/a"
    assert by_id["U_TinyNm"]["kd_nm"] == pytest.approx(4.2e-9, rel=1e-6)
    assert by_id["U_TinyNm"]["labels"]["affinity"] != "n/a"
    assert "4.2e-09" in by_id["U_TinyNm"]["labels"]["affinity"]

    # Censored >1 uM -> >1000 nM
    assert by_id["U_CensMicro"]["ic50_nm_lower_bound"] == pytest.approx(1000.0, rel=1e-6)
    assert by_id["U_CensMicro"]["labels"]["affinity"] == "IC50>1000 nM"

    # Unitless bare affinity columns with bare numbers MUST be rejected (not silently assumed nM)
    for bad_csv in (
        "construct_id,kd\nC1,4.2E-9\n",
        "construct_id,kd\nC1,12.5\n",
        "construct_id,ic50\nC1,50\n",
        "construct_id,ec50\nC1,10\n",
    ):
        with pytest.raises(ValueError, match="unit"):
            parse_wetlab_assay_data(bad_csv)

    # JSON with bare unitless `kd` key must also reject unitless numbers
    with pytest.raises(ValueError, match="unit"):
        parse_wetlab_assay_data(json.dumps([{"construct_id": "C1", "kd": 4.2e-9}]))

    # Bare column WITH explicit inline units in values is accepted and converted accurately
    inline_csv = "construct_id,kd,overall_qc\nC_InlineM,4.2E-9 M,PASS\nC_InlineNm,0.85 nM,PASS\n"
    parsed_inline = parse_wetlab_assay_data(inline_csv)
    by_in = {r["construct_id"]: r for r in parsed_inline["records"]}
    assert by_in["C_InlineM"]["kd_nm"] == pytest.approx(4.2, rel=1e-6)
    assert by_in["C_InlineNm"]["kd_nm"] == pytest.approx(0.85, rel=1e-6)


# ==============================================================================
# S1-3: ESPRIPT SECONDARY STRUCTURE ALIGNMENT, NON-STANDARD AA & DYNAMIC LEGEND
# ==============================================================================


def test_s1_3_gapped_master_secondary_structure_mapping_and_strict_length():
    # Master has 6 ungapped residues (ACDEFG) across 8 alignment columns (gaps at cols 2, 3)
    msa_gapped = ">master\nAC--DEFG\n>hit1\nACVVDEFG\n>hit2\nACVVDEFG\n"

    # 1. Ungapped master-length DSSP (len 6: A=H, C=H, D=E, E=E, F=E, G=E) maps via master_seq_positions
    res_ungapped = analyze_msa(msa_gapped, secondary_structure="HHEEEE")
    assert res_ungapped["tracks"]["secondary_structure"] == "HH--EEEE"
    assert res_ungapped["tracks_provenance"]["secondary_structure"] == "user_supplied"

    svg = render_espript_svg(res_ungapped, title="Gapped SS Test", block_width=60)
    root = ET.fromstring(svg)
    # Helix starts at col 0 (left_margin=156.0), beta-strand polygon MUST start at col 4 (156.0 + 4*10.6 = 198.4), NOT col 2!
    ss_group = [g for g in root.iter("{http://www.w3.org/2000/svg}g") if g.attrib.get("class") == "secondary-structure"][0]
    polygons = ss_group.findall("{http://www.w3.org/2000/svg}polygon")
    assert len(polygons) == 1
    first_x = float(polygons[0].attrib["points"].split()[0].split(",")[0])
    assert first_x == pytest.approx(156.0 + 4 * 10.6, abs=0.2)

    # 2. Explicit alignment-length SS with gap placeholders at master gap columns is accepted
    res_aligned = analyze_msa(msa_gapped, secondary_structure="HH--EEEE")
    assert res_aligned["tracks"]["secondary_structure"] == "HH--EEEE"

    # 3. Alignment-length SS with non-gap structure codes on master gap columns is rejected
    with pytest.raises(ValueError, match="gap"):
        analyze_msa(msa_gapped, secondary_structure="HHCCEEEE")

    # 4. Mismatched length (too short or too long) raises ValueError (no silent padding/truncation)
    with pytest.raises(ValueError, match="length"):
        analyze_msa(msa_gapped, secondary_structure="HE")
    with pytest.raises(ValueError, match="length"):
        analyze_msa(msa_gapped, secondary_structure="HHEEEECCCT")

    # 5. Direct render_espript_svg call with mismatched SS length also raises ValueError
    tampered = dict(res_ungapped)
    tampered["tracks"] = dict(res_ungapped["tracks"], secondary_structure="HE")
    with pytest.raises(ValueError, match="length"):
        render_espript_svg(tampered)


def test_s1_3_nonstandard_aa_not_strict_conserved_and_non_ascii_rejected():
    # Cols: 0=A(strict), 1=X(unknown), 2=B(ambiguous), 3=1(digit), 4=?(junk), 5=K(strict), 6=X/A mix (9 X + 1 A -> none)
    msa_weird = "\n".join(
        [
            ">s0\nAXB1?KA",
            *[f">s{i}\nAXB1?KX" for i in range(1, 10)],
        ]
    )
    res = analyze_msa(msa_weird)
    assert res["espript_class"][0] == "strict"
    assert res["espript_class"][1] == "none"  # X must NOT be strict or similar
    assert res["espript_class"][2] == "none"  # B must NOT be strict or similar
    assert res["espript_class"][3] == "none"  # 1 must NOT be strict or similar
    assert res["espript_class"][4] == "none"  # ? must NOT be strict or similar
    assert res["espript_class"][5] == "strict"
    assert res["espript_class"][6] == "none"  # 9 X + 1 A must NOT be similar
    assert res["strict_conserved_columns"] == 2
    assert res["similar_columns"] == 0

    # Non-ASCII sequence characters MUST raise ValueError rather than silently turning into '?' via errors="replace"
    with pytest.raises(ValueError, match="non-ASCII"):
        analyze_msa(">s1\nACDEéFGHI\n>s2\nACDEéFGHI\n")
    with pytest.raises(ValueError, match="non-ASCII"):
        analyze_msa(">s1\nACDE中FGHI\n>s2\nACDE中FGHI\n")


def test_s1_3_espript_svg_dynamic_threshold_and_version_in_legend():
    msa_txt = ">s1\nACDEFGHIKL\n>s2\nACDEFGHIKM\n"
    res = analyze_msa(msa_txt, similarity_threshold=0.85)
    assert res["similarity_threshold"] == pytest.approx(0.85)

    svg = render_espript_svg(res, title="Custom Threshold")
    ET.fromstring(svg)
    assert "≥85%" in svg
    assert "≥70%" not in svg
    assert f"Generated by SeqClone v{__version__} (MIT, Zero GPL)" in svg
    assert "SeqClone v0.2 (" not in svg

    res_frac = analyze_msa(msa_txt, similarity_threshold=0.725)
    svg_frac = render_espript_svg(res_frac, title="Fractional Threshold")
    ET.fromstring(svg_frac)
    assert "≥72.5%" in svg_frac


def test_clustal_and_stockholm_parser_special_ids_and_skipped_rows():
    from seqclone.science.msa import parse_msa_text

    # 1. Clustal with parentheses/symbols in sequence IDs, trailing residue counts, and multi-block interleaving
    clustal_text = "\n".join(
        [
            "CLUSTAL W (1.83) multiple sequence alignment",
            "",
            "Ref_1           ACDEFG 6",
            "seq(two)        ACDEFG 6",
            "Ab[H1]+wt       ACDE-G 5",
            "                **** *",
            "",
            "Ref_1           HIKLMN 12",
            "seq(two)        HIKLMN 12",
            "Ab[H1]+wt       HIKLMN 11",
            "                ******",
        ]
    )
    parsed_aln = parse_msa_text(clustal_text, fmt="auto")
    assert parsed_aln["format"] == "clustal"
    assert parsed_aln["num_sequences"] == 3
    assert parsed_aln["alignment_length"] == 12
    assert parsed_aln["skipped_rows"] == 0
    by_id = {r["id"]: r["sequence"] for r in parsed_aln["records"]}
    assert by_id == {
        "Ref_1": "ACDEFGHIKLMN",
        "seq(two)": "ACDEFGHIKLMN",
        "Ab[H1]+wt": "ACDE-GHIKLMN",
    }

    # Malformed non-conservation row is reported via skipped_rows (never silently dropped)
    clustal_with_bad = clustal_text + "\nmalformed_single_token_row\n"
    parsed_bad = parse_msa_text(clustal_with_bad, fmt="auto")
    assert parsed_bad["num_sequences"] == 3
    assert parsed_bad["skipped_rows"] == 1
    assert analyze_msa(clustal_with_bad)["skipped_rows"] == 1

    # 2. Stockholm interleaved alignment with #=GF/#=GC annotations and '.' gaps converted to '-'
    sto_text = "\n".join(
        [
            "# STOCKHOLM 1.0",
            "#=GF ID VHH_Family",
            "Ref_1       ACDE.G",
            "seq(two)    ACDEFG",
            "#=GC SS_cons HHHH..",
            "",
            "Ref_1       HIKLMN",
            "seq(two)    HIKLMN",
            "//",
        ]
    )
    parsed_sto = parse_msa_text(sto_text, fmt="auto")
    assert parsed_sto["format"] == "stockholm"
    assert parsed_sto["num_sequences"] == 2
    assert parsed_sto["alignment_length"] == 12
    assert parsed_sto["skipped_rows"] == 0
    sto_by_id = {r["id"]: r["sequence"] for r in parsed_sto["records"]}
    assert sto_by_id == {
        "Ref_1": "ACDE-GHIKLMN",
        "seq(two)": "ACDEFGHIKLMN",
    }

    sto_with_bad = sto_text.replace("//", "orphan_token\n//")
    assert parse_msa_text(sto_with_bad, fmt="auto")["skipped_rows"] == 1


# ==============================================================================
# INDEPENDENT AUDIT FOLLOW-UP REGRESSIONS (4 CORE DEFECTS + 2 BOUNDARY DEFECTS)
# ==============================================================================


def test_audit_1_similarity_threshold_strictly_honored_and_engine_render_preserves_threshold():
    # 90% identical column (9 A + 1 D) must NOT bypass similarity_threshold=0.95 via hardcoded 0.85 branch
    msa_90 = "\n".join([f">s{i}\nA" for i in range(9)] + [">s9\nD"])
    res_95 = analyze_msa(msa_90, similarity_threshold=0.95)
    assert res_95["espript_class"] == ["none"]
    assert res_95["similar_columns"] == 0

    # 6 A + 1 gap (85.7% total < 95%) must ALSO NOT bypass similarity_threshold=0.95
    msa_gap86 = "\n".join([f">s{i}\nA" for i in range(6)] + [">s6\n-"])
    res_gap95 = analyze_msa(msa_gap86, similarity_threshold=0.95)
    assert res_gap95["espript_class"] == ["none"]

    # 9 A + 1 X (90% < 95%) must NOT be similar at 0.95; 7 X + 3 A must NOT be similar at 0.70
    msa_x90 = "\n".join([f">s{i}\nA" for i in range(9)] + [">s9\nX"])
    assert analyze_msa(msa_x90, similarity_threshold=0.95)["espript_class"] == ["none"]
    msa_x70 = "\n".join([f">s{i}\nX" for i in range(7)] + [f">s{i}\nA" for i in range(7, 10)])
    assert analyze_msa(msa_x70, similarity_threshold=0.70)["espript_class"] == ["none"]

    # SeqCloneEngine.render_espript(msa_text=...) must preserve previously configured similarity_threshold=0.95
    eng = SeqCloneEngine()
    eng.run_msa(msa_90, similarity_threshold=0.95)
    svg_same = eng.render_espript(msa_text=msa_90)
    assert "≥95%" in svg_same
    assert "≥70%" not in svg_same

    # Explicit similarity_threshold on render_espript & FastAPI /api/msa/espript-svg must propagate
    svg_explicit = eng.render_espript(msa_text=msa_90, similarity_threshold=0.92)
    assert "≥92%" in svg_explicit

    app = create_app(session_token="s1-audit-tok")
    client = TestClient(app)
    r_svg = client.post(
        "/api/msa/espript-svg",
        headers={"X-SeqClone-Token": "s1-audit-tok"},
        json={"msa_text": msa_90, "similarity_threshold": 0.95},
    )
    assert r_svg.status_code == 200
    assert "≥95%" in r_svg.json()["svg"]


def test_audit_2_multi_row_and_cross_plate_same_construct_merges_without_fail_washout():
    # Cross-plate measurements for the same construct_id: FAIL + Kd on Plate_SPR, PASS + EC50 on Plate_Cell
    csv_cp = "\n".join(
        [
            "plate,well,construct_id,kd_nm,ec50_nm,overall_qc",
            "Plate_SPR,A1,Nb_Var_01,0.85,,FAIL",
            "Plate_Cell,A1,Nb_Var_01,,12.4,PASS",
        ]
    )
    out = map_wetlab_to_sequences(parse_wetlab_assay_data(csv_cp), ["Nb_Var_01"])
    rec = out["by_sequence_id"]["Nb_Var_01"]

    assert rec["kd_nm"] == pytest.approx(0.85)
    assert rec["ec50_nm"] == pytest.approx(12.4)
    assert set(rec["affinity_metrics"].keys()) == {"kd", "ec50"}
    assert rec["qc_status"] == "FAIL"  # Strictest precedence: FAIL > PASS
    assert rec["colors"]["qc"] == "#C21E43"
    assert rec["warnings"], "Conflicting QC across merged rows must emit warning"
    assert rec["merged_row_count"] == 2
    assert len(rec["source_records"]) == 2
    assert "Nb_Var_01" in out["merged_construct_ids"]

    # UNRECOGNIZED must also never be washed out by a later PASS row; wide Kd spread aggregates via geometric mean + warns
    csv_dup = "\n".join(
        [
            "construct_id,kd_nm,overall_qc",
            "Nb_Dup,5000,NON-BINDER",
            "Nb_Dup,0.85,PASS",
        ]
    )
    out_dup = map_wetlab_to_sequences(parse_wetlab_assay_data(csv_dup), ["Nb_Dup"])
    rec_dup = out_dup["by_sequence_id"]["Nb_Dup"]
    assert rec_dup["qc_status"] == "UNRECOGNIZED"
    assert rec_dup["kd_nm"] == pytest.approx(math.sqrt(5000.0 * 0.85), rel=1e-4)
    assert rec_dup["affinity_metrics"]["kd"]["range_nm"] == [0.85, 5000.0]
    assert any("KD" in w.upper() for w in rec_dup["warnings"])


def test_audit_3_figmol_bridge_preserves_all_metric_censored_bounds_and_affinity_metrics():
    csv_multi = (
        "construct_id,kd_nm,ki_nm,ic50_nm,ec50_nm,overall_qc\n"
        "C1,2.5,<0.5,>1000,>=500,WARN\n"
    )
    rec = parse_wetlab_assay_data(csv_multi)["records"][0]
    msa = analyze_msa(">C1\nACDEFGHIKL\n>C2\nACDEFGHIKL\n")
    ctx = build_figmol_annotation_bundle(construct_id="C1", msa_analysis=msa, wetlab_record=rec)["wetlab_context"]

    assert ctx["kd_nm"] == pytest.approx(2.5)
    assert ctx["ki_nm"] is None and ctx["ki_nm_upper_bound"] == pytest.approx(0.5)
    assert ctx["ic50_nm"] is None and ctx["ic50_nm_lower_bound"] == pytest.approx(1000.0)
    assert ctx["ec50_nm"] is None and ctx["ec50_nm_lower_bound"] == pytest.approx(500.0)
    assert set(ctx["affinity_metrics"].keys()) == {"kd", "ki", "ic50", "ec50"}
    assert ctx["affinity_metrics"]["ic50"]["censored"] is True
    assert ctx["affinity_metrics"]["ic50"]["censoring"] == "lower_bound"
    assert ctx["affinity_metrics"]["ic50"]["label"] == "IC50>1000 nM"


def test_audit_4_frontend_canvas_never_truncates_affinity_digits_and_guards_nonstandard_aa():
    repo_root = Path(__file__).resolve().parent.parent
    tsx_src = (repo_root / "web" / "src" / "components" / "MsaCanvasViewer.tsx").read_text(encoding="utf-8")

    # Must NEVER slice affinity cell text to fixed 6/7 chars (which turns IC50=125 -> IC50=12, IC50>1000 -> IC50>10)
    assert "txt.slice(0, 7)" not in tsx_src
    assert "txt.slice(0, 6)" not in tsx_src
    # Must explicitly guard 20 standard amino acids in ESPript Canvas coloring so X/B/1/? are never painted red
    assert "STANDARD_AA" in tsx_src


def test_audit_5_na_placeholder_never_masks_fail_or_blocks_inference():
    # 1. N/A in higher-priority overall_qc must NOT mask explicit FAIL in qc_status
    csv_dual = "construct_id,overall_qc,qc_status,kd_nm\nC_Dual,N/A,FAIL,1.2\n"
    rec_dual = parse_wetlab_assay_data(csv_dual)["records"][0]
    assert rec_dual["qc_status"] == "FAIL"
    assert rec_dual["qc_status_source"] == "explicit"

    # 2. NA placeholder in overall_qc with poor affinity kd_nm=5000 must still trigger conservative FAIL inference
    csv_na = "construct_id,overall_qc,kd_nm\nC_NA,NA,5000\n"
    rec_na = parse_wetlab_assay_data(csv_na)["records"][0]
    assert rec_na["qc_status"] == "FAIL"
    assert rec_na["qc_status_source"] == "inferred_from_metrics"

    # 3. Even explicit UNMEASURED in one column must NOT mask explicit FAIL in another column
    csv_unm = "construct_id,overall_qc,qc_status,kd_nm\nC_Unm,UNMEASURED,FAIL,1.2\n"
    rec_unm = parse_wetlab_assay_data(csv_unm)["records"][0]
    assert rec_unm["qc_status"] == "FAIL"


def test_audit_6_all_x_and_all_gap_columns_never_emit_esmc_proxy_1_0():
    # Cols: 0=all A, 1=all X, 2=all B, 3=all 1, 4=all -, 5=9 X + 1 A
    msa_txt = "\n".join([">s0\nAXB1-A"] + [f">s{i}\nAXB1-X" for i in range(1, 10)])
    res = analyze_msa(msa_txt)
    esmc = res["tracks"]["esmc_conservation"]

    assert esmc[0] == pytest.approx(1.0)
    assert esmc[1] == pytest.approx(0.0)  # all X must NOT be 1.0
    assert esmc[2] == pytest.approx(0.0)  # all B must NOT be 1.0
    assert esmc[3] == pytest.approx(0.0)  # all 1 must NOT be 1.0
    assert esmc[4] == pytest.approx(0.0)  # all gap must NOT be 1.0
    assert esmc[5] <= 0.15  # 9 X + 1 A must NOT be 1.0

    # Rendered SVG must NOT draw teal conservation sparkbars on zero-conservation all-X / all-gap columns
    svg = render_espript_svg(res, title="All-X ESMC Check")
    root = ET.fromstring(svg)
    teal_bars = [
        el for el in root.iter("{http://www.w3.org/2000/svg}rect") if el.attrib.get("fill") == "#0D9488"
    ]
    # Only col 0 (all A) and col 5 (1 A + 9 X) have positive standard-AA conservation
    assert len(teal_bars) == 2


# ==============================================================================
# PROTEIN-DESIGN REVIEWER BLOCKING & HIGH-VALUE REGRESSIONS
# ==============================================================================


def test_reviewer_1_upper_bound_qc_inference_never_marks_kd_le_300_as_fail():
    csv_text = "\n".join(
        [
            "construct_id,kd_nm,ic50_nm",
            "C_Le300,<=300,",
            "C_Lt100,<100,",
            "C_Le50,<=50,",
            "C_Lt1,<1,",
            "C_IC50_Le2000,,<=2000",
            "C_IC50_Le80,,<=80",
        ]
    )
    by_id = {r["construct_id"]: r for r in parse_wetlab_assay_data(csv_text)["records"]}

    # Kd <= 300 nM spans (0, 300]: MUST NOT infer FAIL; at most WARN with CENSORED_UNCERTAIN_KD
    assert by_id["C_Le300"]["qc_status"] == "WARN"
    assert by_id["C_Le300"]["qc_status_source"] == "inferred_from_metrics"
    assert "INFERRED_QC:CENSORED_UNCERTAIN_KD" in by_id["C_Le300"]["qc_alarms"]

    assert by_id["C_Lt100"]["qc_status"] == "WARN"
    assert "INFERRED_QC:CENSORED_UNCERTAIN_KD" in by_id["C_Lt100"]["qc_alarms"]

    # Upper bound <= warn_cut guarantees true value is within threshold -> PASS
    assert by_id["C_Le50"]["qc_status"] == "PASS"
    assert by_id["C_Lt1"]["qc_status"] == "PASS"

    # IC50 <= 2000 nM (> 100 nM warn_cut) -> WARN (not FAIL); IC50 <= 80 nM -> PASS
    assert by_id["C_IC50_Le2000"]["qc_status"] == "WARN"
    assert "INFERRED_QC:CENSORED_UNCERTAIN_IC50" in by_id["C_IC50_Le2000"]["qc_alarms"]
    assert by_id["C_IC50_Le80"]["qc_status"] == "PASS"


def test_reviewer_2_merge_point_replicates_compatible_and_contradictory_bounds():
    # (a) Finite point replicates (10 nM + 30 nM) -> geometric mean + replicates/range preserved, no false conflict
    csv_rep = "construct_id,kd_nm,overall_qc\nC_Rep,10,PASS\nC_Rep,30,PASS\n"
    rec_rep = map_wetlab_to_sequences(parse_wetlab_assay_data(csv_rep), ["C_Rep"])["by_sequence_id"]["C_Rep"]
    assert rec_rep["kd_nm"] == pytest.approx(math.sqrt(10.0 * 30.0), rel=1e-4)
    assert rec_rep["affinity_metrics"]["kd"]["aggregation"] == "geometric_mean"
    assert rec_rep["affinity_metrics"]["kd"]["replicates"] == [10.0, 30.0]
    assert rec_rep["affinity_metrics"]["kd"]["range_nm"] == [10.0, 30.0]
    assert rec_rep["warnings"] == []

    # (b1) Compatible point + upper bound (10 nM + < 50 nM) -> keep point 10 nM, NO conflict
    csv_compat_ub = "construct_id,kd_nm,overall_qc\nC_UB,10,PASS\nC_UB,<50,PASS\n"
    rec_ub = map_wetlab_to_sequences(parse_wetlab_assay_data(csv_compat_ub), ["C_UB"])["by_sequence_id"]["C_UB"]
    assert rec_ub["kd_nm"] == pytest.approx(10.0)
    assert rec_ub["primary_affinity"]["censored"] is False
    assert rec_ub["primary_affinity"]["value_nm"] == pytest.approx(10.0)
    assert rec_ub["warnings"] == []

    # (b2) Compatible point + looser lower bound (5000 nM + > 50 nM) -> keep 5000 nM (NOT >50!), NO conflict
    csv_compat_lb = "construct_id,kd_nm,overall_qc\nC_LB,5000,FAIL\nC_LB,>50,FAIL\n"
    rec_lb = map_wetlab_to_sequences(parse_wetlab_assay_data(csv_compat_lb), ["C_LB"])["by_sequence_id"]["C_LB"]
    assert rec_lb["kd_nm"] == pytest.approx(5000.0)
    assert rec_lb["primary_affinity"]["censored"] is False
    assert rec_lb["primary_affinity"]["label"] == "Kd=5000 nM"
    assert rec_lb["warnings"] == []

    # (c) Contradictory point + upper bound (180 nM + <= 50 nM) -> flag conflict AND retain BOTH scalars!
    csv_contra = "construct_id,kd_nm,overall_qc\nC_Contra,180,WARN\nC_Contra,<=50,WARN\n"
    rec_contra = map_wetlab_to_sequences(parse_wetlab_assay_data(csv_contra), ["C_Contra"])["by_sequence_id"]["C_Contra"]
    assert rec_contra["kd_nm"] == pytest.approx(180.0)
    assert rec_contra["kd_nm_upper_bound"] == pytest.approx(50.0)
    assert rec_contra["affinity_metrics"]["kd"]["conflict"] is True
    assert any("conflict" in w.lower() for w in rec_contra["warnings"])
    assert any("BOUND_CONFLICT" in a for a in rec_contra["qc_alarms"])


def test_reviewer_3_assaylink_xc50_metric_routes_to_ic50_and_ec50():
    assaylink_json = json.dumps(
        {
            "schema": "assaylink.figmol_wetlab_overlay.v1",
            "constructs": [
                {"construct_id": "A_IC50", "xc50_nm": 12.5, "xc50_metric": "IC50", "overall_qc": "PASS"},
                {"construct_id": "A_EC50", "xc50_nm": 8.0, "xc50_metric": "EC50", "overall_qc": "PASS"},
            ],
        }
    )
    parsed = parse_wetlab_assay_data(assaylink_json)
    by_id = {r["construct_id"]: r for r in parsed["records"]}

    assert by_id["A_IC50"]["ic50_nm"] == pytest.approx(12.5)
    assert by_id["A_IC50"]["xc50_nm"] is None
    assert by_id["A_IC50"]["labels"]["affinity"] == "IC50=12.5 nM"
    assert by_id["A_IC50"]["primary_affinity"]["color_scale"] == "ic50_potency_nm"
    assert by_id["A_IC50"]["warnings"] == []

    assert by_id["A_EC50"]["ec50_nm"] == pytest.approx(8.0)
    assert by_id["A_EC50"]["xc50_nm"] is None
    assert by_id["A_EC50"]["labels"]["affinity"] == "EC50=8 nM"
    assert by_id["A_EC50"]["primary_affinity"]["color_scale"] == "ec50_potency_nm"
    assert by_id["A_EC50"]["warnings"] == []

    # CSV with xc50_metric column also routes cleanly
    csv_xc = "construct_id,xc50_nm,xc50_metric,overall_qc\nC_IC,25.0,IC50,PASS\n"
    rec_csv = parse_wetlab_assay_data(csv_xc)["records"][0]
    assert rec_csv["ic50_nm"] == pytest.approx(25.0)
    assert rec_csv["xc50_nm"] is None
    assert rec_csv["labels"]["affinity"] == "IC50=25.0 nM"


def test_reviewer_4_map_wetlab_qc_counts_matches_merged_construct_status():
    csv_cp = "\n".join(
        [
            "plate,well,construct_id,kd_nm,ec50_nm,overall_qc",
            "Plate_SPR,A1,Nb_Var_01,0.85,,FAIL",
            "Plate_Cell,A1,Nb_Var_01,,12.4,PASS",
        ]
    )
    out = map_wetlab_to_sequences(parse_wetlab_assay_data(csv_cp), ["Nb_Var_01"])
    assert out["by_sequence_id"]["Nb_Var_01"]["qc_status"] == "FAIL"
    assert out["qc_counts"]["FAIL"] == 1
    assert out["qc_counts"]["PASS"] == 0


def test_reviewer_5_frontend_hover_marks_inferred_qc():
    repo_root = Path(__file__).resolve().parent.parent
    tsx_src = (repo_root / "web" / "src" / "components" / "MsaCanvasViewer.tsx").read_text(encoding="utf-8")
    assert "inferred_from_metrics" in tsx_src
    assert "(inferred)" in tsx_src


def test_reviewer_6_femtomolar_unit_and_msa_x_entropy_identity_consistency():
    # 1. fM explicit unit column and inline fM unit
    csv_fm = "construct_id,kd_fm,overall_qc\nC_fM,500,PASS\n"
    rec_fm = parse_wetlab_assay_data(csv_fm)["records"][0]
    assert rec_fm["kd_nm"] == pytest.approx(0.0005, rel=1e-6)
    assert rec_fm["labels"]["affinity"] == "Kd=0.0005 nM"

    csv_inline_fm = "construct_id,kd,overall_qc\nC_fM_in,40 fM,PASS\n"
    rec_in = parse_wetlab_assay_data(csv_inline_fm)["records"][0]
    assert rec_in["kd_nm"] == pytest.approx(4e-5, rel=1e-6)

    # 2. All-X column must NOT report contradictory shannon_entropy == 0.0, and X == X must NOT count as identity match
    msa_x = ">s0\nAAAAXXXX\n>s1\nAAAAXXXX\n"
    res_x = analyze_msa(msa_x)
    assert res_x["shannon_entropy"][0] == pytest.approx(0.0)
    assert res_x["shannon_entropy"][4] == pytest.approx(1.0)
    assert res_x["sequences"][1]["identity_pct"] == pytest.approx(50.0)
    assert res_x["mean_identity_to_master_pct"] == pytest.approx(50.0)


# ==============================================================================
# MERGED-QC RE-INFERENCE & SINGLE-ROW BOUND CONSISTENCY REGRESSIONS
# ==============================================================================


def test_audit_followup_1_no_explicit_qc_reinfers_from_merged_metrics_and_conflicts():
    # Without explicit overall_qc:
    #   N1: 5000 + >50 (compatible) -> FAIL, NO QC:MERGED_ROW_CONFLICT warning
    #   N3: 10 + <100 (compatible; point 10 resolves <100 uncertainty) -> PASS, NO warnings
    #   N4: 40 + 55 (replicates; gmean=46.90 <= 50) -> PASS, NO warnings
    #   N5: 10 + <=5 (contradictory!) -> WARN (NEVER green PASS!), BOUND_CONFLICT alarm
    #   N6: cross-plate tm_c=72 + kd_nm=5000 (both no QC) -> FAIL, NO QC:MERGED_ROW_CONFLICT warning
    csv_no_qc = "\n".join(
        [
            "plate,construct_id,kd_nm,tm_c",
            "P1,N1,5000,",
            "P2,N1,>50,",
            "P1,N3,10,",
            "P2,N3,<100,",
            "P1,N4,40,",
            "P2,N4,55,",
            "P1,N5,10,",
            "P2,N5,<=5,",
            "P1,N6,,72.0",
            "P2,N6,5000,",
        ]
    )
    by_id = map_wetlab_to_sequences(
        parse_wetlab_assay_data(csv_no_qc), ["N1", "N3", "N4", "N5", "N6"]
    )["by_sequence_id"]

    assert by_id["N1"]["qc_status"] == "FAIL"
    assert by_id["N1"]["qc_status_source"] == "inferred_from_metrics"
    assert by_id["N1"]["warnings"] == []
    assert "QC:MERGED_ROW_CONFLICT" not in by_id["N1"]["qc_alarms"]

    assert by_id["N3"]["qc_status"] == "PASS"
    assert by_id["N3"]["qc_status_source"] == "inferred_from_metrics"
    assert by_id["N3"]["warnings"] == []
    assert "INFERRED_QC:CENSORED_UNCERTAIN_KD" not in by_id["N3"]["qc_alarms"]

    assert by_id["N4"]["qc_status"] == "PASS"
    assert by_id["N4"]["kd_nm"] == pytest.approx(math.sqrt(40.0 * 55.0), rel=1e-4)
    assert by_id["N4"]["warnings"] == []

    assert by_id["N5"]["qc_status"] == "WARN"  # Contradictory 10 + <=5 must NEVER infer PASS
    assert by_id["N5"]["kd_nm"] == pytest.approx(10.0)
    assert by_id["N5"]["kd_nm_upper_bound"] == pytest.approx(5.0)
    assert any("BOUND_CONFLICT" in a for a in by_id["N5"]["qc_alarms"])

    assert by_id["N6"]["qc_status"] == "FAIL"
    assert by_id["N6"]["warnings"] == []
    assert "QC:MERGED_ROW_CONFLICT" not in by_id["N6"]["qc_alarms"]


def test_audit_followup_2_single_row_bound_conflicts_and_cross_row_bound_preservation():
    # 1. Single row with contradictory point + upper_bound (180 + ub=50) must flag conflict & keep both scalars
    r1 = parse_wetlab_assay_data(
        "construct_id,kd_nm,kd_nm_upper_bound,overall_qc\nC1,180,50,WARN\n"
    )["records"][0]
    assert r1["kd_nm"] == pytest.approx(180.0)
    assert r1["kd_nm_upper_bound"] == pytest.approx(50.0)
    assert r1["affinity_metrics"]["kd"]["conflict"] is True
    assert any("conflict" in w.lower() for w in r1["warnings"])
    assert any("BOUND_CONFLICT" in a for a in r1["qc_alarms"])

    # 2. Single row with contradictory lower_bound + upper_bound (lb=200 + ub=50, no QC) must NOT infer PASS!
    r2 = parse_wetlab_assay_data(
        "construct_id,kd_nm_lower_bound,kd_nm_upper_bound\nC2,200,50\n"
    )["records"][0]
    assert r2["kd_nm_lower_bound"] == pytest.approx(200.0)
    assert r2["kd_nm_upper_bound"] == pytest.approx(50.0)
    assert r2["affinity_metrics"]["kd"]["conflict"] is True
    assert r2["qc_status"] != "PASS"
    assert any("BOUND_CONFLICT" in a for a in r2["qc_alarms"])

    # 3. Cross-row merge must preserve auxiliary upper_bound attached to a single-row point measurement
    csv_aux = "\n".join(
        [
            "plate,construct_id,kd_nm,kd_nm_upper_bound,ec50_nm,overall_qc",
            "P_SPR,C3,10,50,,PASS",
            "P_Cell,C3,,,12.4,PASS",
        ]
    )
    rec3 = map_wetlab_to_sequences(parse_wetlab_assay_data(csv_aux), ["C3"])["by_sequence_id"]["C3"]
    assert rec3["kd_nm"] == pytest.approx(10.0)
    assert rec3["kd_nm_upper_bound"] == pytest.approx(50.0)
    assert rec3["ec50_nm"] == pytest.approx(12.4)
    assert rec3["warnings"] == []


# ==============================================================================
# MIXED EXPLICIT/INFERRED MERGE & BOUND OPERATOR PRESERVATION REGRESSIONS
# ==============================================================================


def test_audit_mixed_plate_1_explicit_and_unqcd_plates_never_wash_out_unwaived_fail():
    # 1. Plate 1 SEC explicit PASS (mono=98) + Plate 2 Biacore raw kd_nm=5000 (no QC) -> MUST be FAIL, NOT green PASS!
    csv_mixed = "\n".join(
        [
            "plate,construct_id,monomer_pct,kd_nm,overall_qc",
            "P_SEC,M1,98.0,,PASS",
            "P_SPR,M1,,5000,",
        ]
    )
    rec = map_wetlab_to_sequences(parse_wetlab_assay_data(csv_mixed), ["M1"])["by_sequence_id"]["M1"]
    assert rec["kd_nm"] == pytest.approx(5000.0)
    assert rec["monomer_pct"] == pytest.approx(98.0)
    assert rec["qc_status"] == "FAIL"
    assert rec["colors"]["qc"] == "#C21E43"
    assert any("WEAK_KD" in a for a in rec["qc_alarms"])

    # 2. Three-plate probe: SPR PASS + Cell NON-BINDER + SEC mono=78 & kd=>500 with overall_qc=NA -> FAIL wins!
    csv_3p = "\n".join(
        [
            "plate,construct_id,kd_nm,ec50_nm,monomer_pct,overall_qc",
            "SPR_P1,M3,2.0,,,PASS",
            "Cell_P2,M3,,>1000,,NON-BINDER",
            "SEC_P3,M3,>500,,78.0,NA",
        ]
    )
    rec3 = map_wetlab_to_sequences(parse_wetlab_assay_data(csv_3p), ["M3"])["by_sequence_id"]["M3"]
    assert rec3["qc_status"] == "FAIL"
    assert any("LOW_MONOMER" in a for a in rec3["qc_alarms"])

    # 3. Same-row explicit human waiver (kd_nm=5000, overall_qc=PASS) is still honored (never silently overridden)
    rec_waived = parse_wetlab_assay_data("construct_id,kd_nm,overall_qc\nW1,5000,PASS\n")["records"][0]
    assert rec_waived["qc_status"] == "PASS"
    assert rec_waived["qc_status_source"] == "explicit"


def test_audit_mixed_plate_2_inclusive_bound_operators_preserved_across_plate_merge():
    # Single row with compatible inclusive bounds (kd=10 + ub=<=10, and kd=10 + lb=>=10) merged with another plate
    csv_eq = "\n".join(
        [
            "plate,construct_id,kd_nm,kd_nm_upper_bound,kd_nm_lower_bound,ec50_nm,overall_qc",
            "P_SPR,M2,10,<=10,>=10,,PASS",
            "P_Cell,M2,,,,5.0,PASS",
        ]
    )
    rec = map_wetlab_to_sequences(parse_wetlab_assay_data(csv_eq), ["M2"])["by_sequence_id"]["M2"]
    assert rec["kd_nm"] == pytest.approx(10.0)
    assert rec["kd_nm_upper_bound"] == pytest.approx(10.0)
    assert rec["kd_nm_lower_bound"] == pytest.approx(10.0)
    assert rec["ec50_nm"] == pytest.approx(5.0)
    assert rec["affinity_metrics"]["kd"].get("conflict") is not True
    assert rec["warnings"] == []
    assert not any("BOUND_CONFLICT" in a for a in rec["qc_alarms"])
