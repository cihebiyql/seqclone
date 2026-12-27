"""Regression tests for the three S1 scientific correctness bugs in SeqClone:
  - S1-1: Wet-lab QC unrecognized values silently flipped to PASS & poor-affinity-only default PASS
  - S1-2: Affinity metric merging (IC50/EC50 -> XC50), censored bounds dropped, unitless columns assumed nM, round(f,4) zeroing
  - S1-3: ESPript secondary structure misalignment/silent padding, X/non-standard AA marked strict conserved, hardcoded legend
"""

from __future__ import annotations

import json
import xml.etree.ElementTree as ET

import pytest

from seqclone import __version__
from seqclone.compiler.espript_svg import render_espript_svg
from seqclone.science.figmol_bridge import build_figmol_annotation_bundle
from seqclone.science.msa import analyze_msa
from seqclone.science.phylo import build_upgma_tree
from seqclone.science.wetlab_overlay import map_wetlab_to_sequences, parse_wetlab_assay_data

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
    assert f"Generated by SeqClone v{__version__}" in svg
    assert "SeqClone v0.2" not in svg
