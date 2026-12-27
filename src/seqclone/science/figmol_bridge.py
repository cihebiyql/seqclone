"""Cross-Suite SeqClone -> FigMOL 3D Residue Annotation Bundle Exporter (MIT, Read-Only Schema Aligned).

Aligned with FigMOL Studio (`LayerStyleSpec.custom_selections` / `CustomSelectionSpec` / MolViewSpec `auth_asym_id` +
`auth_seq_id` selectors) and AssayLink (`assaylink.figmol_wetlab_overlay.v1`) without modifying external repositories.
"""

from __future__ import annotations

import csv
import io
import re
from datetime import UTC, datetime
from typing import Any

from seqclone._version import __version__
from seqclone.science.vendor_order import sanitize_csv_cell

_CHAIN_CLEAN_RE = re.compile(r"[^A-Za-z0-9]")


def _conservation_hex(score: float | None, esp_cls: str) -> str:
    if esp_cls == "strict":
        return "#C81E1E"
    if esp_cls == "similar":
        return "#D97706"
    if score is None:
        return "#94A3B8"
    if score >= 0.85:
        return "#0B6BCB"
    if score >= 0.60:
        return "#0D9488"
    return "#CBD5E1"


def build_figmol_annotation_bundle(
    *,
    chain: str = "H",
    auth_seq_offset: int = 0,
    construct_id: str = "SeqClone_Query",
    structure_path: str | None = None,
    msa_analysis: dict[str, Any] | None = None,
    antibody_result: dict[str, Any] | None = None,
    humanization_plan: dict[str, Any] | None = None,
    wetlab_record: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Assemble a FigMOL-ready 3D residue annotation JSON + CSV bundle from MSA, Antibody, Humanization & Wet-Lab state."""
    clean_chain = _CHAIN_CLEAN_RE.sub("", str(chain or "H"))[:4] or "H"
    if isinstance(auth_seq_offset, bool) or not isinstance(auth_seq_offset, int) or not (-10000 <= auth_seq_offset <= 100000):
        raise ValueError(f"auth_seq_offset must be an integer in [-10000, 100000], got {auth_seq_offset!r}.")

    if not any((msa_analysis, antibody_result, humanization_plan)):
        raise ValueError("Provide at least one of msa_analysis, antibody_result, or humanization_plan.")

    # Index MSA per-master-residue conservation & ESPript class (1-based master sequence position)
    msa_by_pos: dict[int, dict[str, Any]] = {}
    master_seq_from_msa = ""
    if msa_analysis and msa_analysis.get("sequences"):
        master_rec = msa_analysis["sequences"][0]
        raw_master = str(master_rec.get("sequence") or "")
        m_positions = msa_analysis.get("master_seq_positions") or []
        cons_arr = msa_analysis.get("conservation") or []
        ent_arr = msa_analysis.get("shannon_entropy") or []
        esp_arr = msa_analysis.get("espript_class") or []
        chars: list[str] = []
        for col_i, mp in enumerate(m_positions):
            if mp is None:
                continue
            ch = raw_master[col_i] if col_i < len(raw_master) else "X"
            chars.append(ch)
            msa_by_pos[int(mp)] = {
                "aa": ch,
                "conservation": float(cons_arr[col_i]) if col_i < len(cons_arr) else None,
                "shannon_entropy": float(ent_arr[col_i]) if col_i < len(ent_arr) else None,
                "espript_class": str(esp_arr[col_i]) if col_i < len(esp_arr) else "none",
            }
        master_seq_from_msa = "".join(chars)

    # Extract ungapped canonical sequences per source and verify/align coordinate systems strictly (FIG-01)
    ab_seq = (
        "".join(str(item["aa"]) for item in (antibody_result.get("numbering") or []))
        if (antibody_result and antibody_result.get("is_antibody"))
        else ""
    )
    hum_wt_seq = str((humanization_plan or {}).get("wt", {}).get("sequence") or "")

    # Anchor coordinate frame to the longest valid reference sequence (e.g., full Fab/leader sequence when present,
    # or MSA master sequence), and verify every secondary source aligns as an exact contiguous substring!
    candidates_for_ref = [s for s in (ab_seq, master_seq_from_msa, hum_wt_seq) if s]
    if not candidates_for_ref:
        raise ValueError("Unable to determine residue positions from supplied inputs.")
    ref_seq = max(candidates_for_ref, key=len)

    def _align_offset(sub_seq: str, label: str) -> int:
        if not sub_seq:
            return 0
        if sub_seq == ref_seq:
            return 0
        idx = ref_seq.find(sub_seq)
        if idx >= 0:
            if ref_seq.find(sub_seq, idx + 1) >= 0:
                raise ValueError(
                    f"Ambiguous coordinate alignment: {label} ({len(sub_seq)} aa) occurs multiple times in reference sequence."
                )
            return idx
        raise ValueError(
            f"Sequence coordinate mismatch: {label} ({len(sub_seq)} aa) does not align to reference sequence "
            f"({len(ref_seq)} aa). Refusing to emit shifted FigMOL 3D residue selectors."
        )

    msa_offset = _align_offset(master_seq_from_msa, "MSA master sequence")
    ab_offset = _align_offset(ab_seq, "antibody numbering sequence")
    hum_offset = _align_offset(hum_wt_seq, "humanization WT V-domain sequence")

    # Re-index MSA, Antibody, and Humanization dictionaries strictly into the unified 1-based reference frame
    msa_aligned: dict[int, dict[str, Any]] = {pos + msa_offset: info for pos, info in msa_by_pos.items()}

    ab_by_pos: dict[int, dict[str, Any]] = {}
    liab_by_pos: dict[int, list[str]] = {}
    if antibody_result and antibody_result.get("is_antibody"):
        for item in antibody_result.get("numbering") or []:
            ab_by_pos[int(item["seq_pos"]) + ab_offset] = item
        ga = antibody_result.get("germline_analysis") or {}
        for lb in ga.get("developability_liabilities") or []:
            sp = int(lb["seq_pos"]) + ab_offset
            liab_by_pos.setdefault(sp, []).append(f"{lb['type']}({lb['motif']})")

    hum_by_pos: dict[int, dict[str, Any]] = {}
    if humanization_plan:
        for site in humanization_plan.get("framework_sites") or []:
            # `v_domain_pos` is 1-based inside `hum_wt_seq`; shift by `hum_offset` into unified reference frame!
            v_pos = int(site.get("v_domain_pos") or site["seq_pos"])
            hum_by_pos[v_pos + hum_offset] = site
        if not liab_by_pos:
            wt_liabs = (humanization_plan.get("wt") or {}).get("developability_liabilities") or []
            for lb in wt_liabs:
                # Prefer explicit V-domain-relative `v_domain_pos` (+ `hum_offset`) to prevent double-shifting leader-bearing inputs!
                if lb.get("v_domain_pos") is not None:
                    sp = int(lb["v_domain_pos"]) + hum_offset
                else:
                    sp = int(lb["seq_pos"]) + (ab_offset if ab_seq else hum_offset)
                if 1 <= sp <= len(ref_seq):
                    liab_by_pos.setdefault(sp, []).append(f"{lb['type']}({lb['motif']})")

    seq_len = len(ref_seq)
    msa_by_pos = msa_aligned
    wt_seq_fallback = ref_seq

    residues: list[dict[str, Any]] = []
    cdr_keys: list[str] = []
    vernier_keys: list[str] = []
    hum_target_keys: list[str] = []
    liab_keys: list[str] = []
    strict_keys: list[str] = []
    mvs_selectors: list[dict[str, Any]] = []

    for pos_1 in range(1, seq_len + 1):
        auth_seq = pos_1 + auth_seq_offset
        rkey = f"{clean_chain}:{auth_seq}"
        m_info = msa_by_pos.get(pos_1)
        a_info = ab_by_pos.get(pos_1)
        h_info = hum_by_pos.get(pos_1)
        liabs = liab_by_pos.get(pos_1, [])

        aa = (
            str(a_info["aa"])
            if a_info
            else (
                str(m_info["aa"])
                if m_info
                else (
                    str(h_info["query_aa"])
                    if h_info
                    else (wt_seq_fallback[pos_1 - 1] if pos_1 <= len(wt_seq_fallback) else "X")
                )
            )
        )
        imgt_num = str(a_info["number"]) if a_info else (str(h_info["imgt_pos"]) if h_info else None)
        region = str(a_info["region"]) if a_info else (str(h_info["region"]) if h_info else None)
        cons = m_info["conservation"] if m_info else None
        ent = m_info["shannon_entropy"] if m_info else None
        esp_cls = m_info["espript_class"] if m_info else "none"

        is_vernier = bool(h_info["is_vernier"]) if h_info else False
        is_vhh_hm = bool(h_info["is_vhh_hallmark"]) if h_info else False
        human_aa = str(h_info["human_germline_aa"]) if h_info else None
        hum_risk = str(h_info["risk_level"]) if h_info else None
        hum_tier = str(h_info["recommended_tier"]) if h_info else None

        if region in ("CDR1", "CDR2", "CDR3"):
            cdr_keys.append(rkey)
        if is_vernier or is_vhh_hm:
            vernier_keys.append(rkey)
        if h_info and hum_tier in ("conservative", "balanced"):
            hum_target_keys.append(rkey)
        if liabs:
            liab_keys.append(rkey)
        if esp_cls == "strict":
            strict_keys.append(rkey)

        # Priority visual color for 3D projection: Liability > Vernier/VHH > CDR > Humanization Target > Conservation
        if liabs:
            color = "#C21E43"
            label = f"Liability:{liabs[0]}"
        elif is_vernier or is_vhh_hm:
            color = "#D97706"
            label = f"Vernier/VHH IMGT {imgt_num}"
        elif region in ("CDR1", "CDR2", "CDR3"):
            color = "#6638CC"
            label = f"{region} ({imgt_num})"
        elif h_info:
            color = "#0B6BCB"
            label = f"Humanize {h_info['mutation_label']}"
        else:
            color = _conservation_hex(cons, esp_cls)
            label = f"Cons {cons:.2f}" if cons is not None else (region or "Residue")

        if liabs or is_vernier or is_vhh_hm or region in ("CDR1", "CDR2", "CDR3") or h_info or esp_cls == "strict":
            mvs_selectors.append(
                {
                    "auth_asym_id": clean_chain,
                    "auth_seq_id": auth_seq,
                    "color": color,
                    "label": label,
                }
            )

        residues.append(
            {
                "seq_pos": pos_1,
                "auth_asym_id": clean_chain,
                "auth_seq_id": auth_seq,
                "residue_key": rkey,
                "aa": aa,
                "imgt_number": imgt_num,
                "region": region,
                "conservation": cons,
                "shannon_entropy": ent,
                "espript_class": esp_cls,
                "is_vernier": is_vernier,
                "is_vhh_hallmark": is_vhh_hm,
                "human_germline_aa": human_aa,
                "humanization_risk": hum_risk,
                "humanization_tier": hum_tier,
                "liabilities": liabs,
                "recommended_color": color,
            }
        )

    # Exact FigMOL CustomSelectionSpec-compliant selection groups (`figmol/src/figmol/spec/models.py`)
    custom_selections: list[dict[str, Any]] = []
    if cdr_keys:
        custom_selections.append(
            {
                "id": "seqclone_imgt_cdrs",
                "name": "SeqClone IMGT CDR1-3",
                "residues": cdr_keys,
                "representation": "cartoon",
                "color": "#6638CC",
                "opacity": 1.0,
                "visible": True,
            }
        )
    if vernier_keys:
        custom_selections.append(
            {
                "id": "seqclone_vernier_backmut",
                "name": "SeqClone Vernier & VHH Hallmarks",
                "residues": vernier_keys,
                "representation": "ball_and_stick",
                "color": "#D97706",
                "opacity": 1.0,
                "visible": True,
            }
        )
    if hum_target_keys:
        custom_selections.append(
            {
                "id": "seqclone_humanization_targets",
                "name": "SeqClone Humanization FR Targets",
                "residues": hum_target_keys,
                "representation": "ball_and_stick",
                "color": "#0B6BCB",
                "opacity": 1.0,
                "visible": True,
            }
        )
    if liab_keys:
        custom_selections.append(
            {
                "id": "seqclone_developability_liabilities",
                "name": "SeqClone Sequence Liabilities",
                "residues": liab_keys,
                "representation": "ball_and_stick",
                "color": "#C21E43",
                "opacity": 1.0,
                "visible": True,
            }
        )
    if strict_keys:
        custom_selections.append(
            {
                "id": "seqclone_strict_conserved",
                "name": "SeqClone Strict 100% Conserved",
                "residues": strict_keys,
                "representation": "cartoon",
                "color": "#C81E1E",
                "opacity": 1.0,
                "visible": True,
            }
        )

    highlight_residues = list(dict.fromkeys(liab_keys + vernier_keys + hum_target_keys))[:48]

    # Formula-injection-safe CSV export for spreadsheet / FigMOL / AssayLink sidecar workflows
    buf = io.StringIO()
    cw = csv.writer(buf, lineterminator="\n")
    cw.writerow(
        [
            "chain",
            "auth_seq_id",
            "residue_key",
            "aa",
            "imgt_number",
            "region",
            "conservation",
            "shannon_entropy",
            "espript_class",
            "is_vernier",
            "is_vhh_hallmark",
            "human_germline_aa",
            "humanization_risk",
            "humanization_tier",
            "liabilities",
            "recommended_color",
        ]
    )
    for r in residues:
        cw.writerow(
            [
                r["auth_asym_id"],
                r["auth_seq_id"],
                r["residue_key"],
                r["aa"],
                r["imgt_number"] or "",
                r["region"] or "",
                "" if r["conservation"] is None else r["conservation"],
                "" if r["shannon_entropy"] is None else r["shannon_entropy"],
                r["espript_class"],
                r["is_vernier"],
                r["is_vhh_hallmark"],
                r["human_germline_aa"] or "",
                sanitize_csv_cell(r["humanization_risk"] or ""),
                sanitize_csv_cell(r["humanization_tier"] or ""),
                sanitize_csv_cell("; ".join(r["liabilities"])),
                r["recommended_color"],
            ]
        )

    wetlab_ctx = None
    if wetlab_record:
        wetlab_ctx = {
            "construct_id": wetlab_record.get("construct_id") or construct_id,
            "well": wetlab_record.get("well"),
            "plate": wetlab_record.get("plate"),
            "kd_nm": wetlab_record.get("kd_nm"),
            "kd_nm_upper_bound": wetlab_record.get("kd_nm_upper_bound"),
            "kd_nm_lower_bound": wetlab_record.get("kd_nm_lower_bound"),
            "ki_nm": wetlab_record.get("ki_nm"),
            "ki_nm_upper_bound": wetlab_record.get("ki_nm_upper_bound"),
            "ki_nm_lower_bound": wetlab_record.get("ki_nm_lower_bound"),
            "ic50_nm": wetlab_record.get("ic50_nm"),
            "ic50_nm_upper_bound": wetlab_record.get("ic50_nm_upper_bound"),
            "ic50_nm_lower_bound": wetlab_record.get("ic50_nm_lower_bound"),
            "ec50_nm": wetlab_record.get("ec50_nm"),
            "ec50_nm_upper_bound": wetlab_record.get("ec50_nm_upper_bound"),
            "ec50_nm_lower_bound": wetlab_record.get("ec50_nm_lower_bound"),
            "xc50_nm": wetlab_record.get("xc50_nm"),
            "xc50_nm_upper_bound": wetlab_record.get("xc50_nm_upper_bound"),
            "xc50_nm_lower_bound": wetlab_record.get("xc50_nm_lower_bound"),
            "affinity_metrics": wetlab_record.get("affinity_metrics") or {},
            "primary_affinity": wetlab_record.get("primary_affinity"),
            "tm_c": wetlab_record.get("tm_c"),
            "monomer_pct": wetlab_record.get("monomer_pct"),
            "qc_status": wetlab_record.get("qc_status"),
            "qc_status_raw": wetlab_record.get("qc_status_raw"),
            "qc_status_source": wetlab_record.get("qc_status_source"),
            "qc_alarms": wetlab_record.get("qc_alarms") or [],
            "warnings": wetlab_record.get("warnings") or [],
        }

    return {
        "schema": "seqclone.figmol_annotation_bundle.v1",
        "seqclone_version": __version__,
        "created_at": datetime.now(UTC).isoformat(timespec="seconds"),
        "construct_id": construct_id,
        "chain": clean_chain,
        "auth_seq_offset": auth_seq_offset,
        "coordinate_alignment": {
            "verified": True,
            "reference_length": seq_len,
            "msa_offset": msa_offset,
            "antibody_offset": ab_offset,
            "humanization_offset": hum_offset,
        },
        "structure_path": structure_path,
        "residue_count": len(residues),
        "summary": {
            "cdr_residues": len(cdr_keys),
            "vernier_and_hallmark_sites": len(vernier_keys),
            "humanization_target_sites": len(hum_target_keys),
            "liability_sites": len(liab_keys),
            "strict_conserved_sites": len(strict_keys),
        },
        "wetlab_context": wetlab_ctx,
        "figmol_highlight_residues": highlight_residues,
        "figmol_custom_selections": custom_selections,
        "figmol_mvs_residue_selectors": mvs_selectors,
        "residues": residues,
        "annotations_csv": buf.getvalue(),
    }
