"""Wet-Lab Assay Feedback Ingestion & MSA / Phylogram Overlay Mapper (AssayLink-Compatible, MIT).

Supports direct ingestion of:
  - AssayLink `assaylink.figmol_wetlab_overlay.v1` JSON exports
  - AssayLink `assaylink_summary.csv` and standard 96/384-well wet-lab CSV/TSV/JSON tables
    (`well`, `construct` / `construct_id`, `kd_nm`, `kd_nm_upper_bound`, `xc50_nm`, `tm_c`,
    `monomer_pct`, `expression_mg_l`, `qc_status` / `overall_qc`, `qc_alarms`)
  - Optional `seqclone_plate_map_v1` / `seqclone_plate_map_v2` bridge for well -> construct joining
"""

from __future__ import annotations

import csv
import io
import json
import math
import re
from typing import Any

_COL_ALIASES: dict[str, tuple[str, ...]] = {
    "well": ("well", "well_position", "well position", "well_id", "coord"),
    "plate": ("plate", "plate_name", "plate_id"),
    "construct_id": ("construct_id", "construct", "sample_id", "sample", "name", "id", "variant", "clone_id"),
    "kd_nm": ("kd_nm", "kd (nm)", "kd", "spr_kd_nm", "bli_kd_nm"),
    "kd_nm_upper_bound": ("kd_nm_upper_bound", "kd_upper_bound_nm"),
    "xc50_nm": ("xc50_nm", "ic50_nm", "ec50_nm", "ic50", "ec50"),
    "tm_c": ("tm_c", "tm (°c)", "tm (c)", "tm", "tm1_c", "nanodsf_tm_c"),
    "monomer_pct": ("monomer_pct", "monomer (%)", "monomer%", "monomer", "sec_monomer_pct"),
    "expression_mg_l": ("expression_mg_l", "titer_mg_l", "yield_mg_l", "titer", "expression"),
    "qc_status": ("overall_qc", "qc_status", "qc", "status"),
    "qc_alarms": ("qc_alarms", "alarms", "flags", "notes"),
}

_SAFE_KEY_RE = re.compile(r"[^a-z0-9]+")


def _norm_id_key(val: str) -> str:
    return _SAFE_KEY_RE.sub("_", str(val).strip().lower()).strip("_")


def _parse_opt_float(val: Any) -> float | None:
    if val is None:
        return None
    if isinstance(val, bool):
        return None
    s = str(val).strip()
    if not s or s.lower() in ("na", "n/a", "nan", "none", "null", "-", "nd"):
        return None
    s = s.rstrip("%").strip()
    try:
        f = float(s)
    except ValueError:
        return None
    return round(f, 4) if math.isfinite(f) else None


def _normalize_qc(raw: Any) -> str:
    s = str(raw or "").strip().upper()
    if s in ("PASS", "OK", "GOOD", "GREEN"):
        return "PASS"
    if s in ("WARN", "WARNING", "CAUTION", "AMBER", "COMPLEX"):
        return "WARN"
    if s in ("FAIL", "FAILED", "REJECT", "BAD", "RED"):
        return "FAIL"
    return "UNMEASURED"


def _affinity_color(kd_nm: float | None, kd_upper: float | None = None, xc50_nm: float | None = None) -> tuple[str, str]:
    val = kd_nm if kd_nm is not None else (kd_upper if kd_upper is not None else xc50_nm)
    if val is None or val <= 0:
        return "#E2E4E9", "n/a"
    prefix = "<" if (kd_nm is None and kd_upper is not None) else ""
    if val >= 100.0:
        label = f"{prefix}{val:.0f} nM"
    elif val >= 10.0:
        label = f"{prefix}{val:.1f} nM"
    else:
        label = f"{prefix}{val:.2g} nM"
    if val <= 1.0:
        return "#047857", label
    if val <= 10.0:
        return "#0B7A56", label
    if val <= 50.0:
        return "#0B6BCB", label
    if val <= 200.0:
        return "#D97706", label
    return "#C21E43", label


def _tm_color(tm_c: float | None) -> tuple[str, str]:
    if tm_c is None:
        return "#E2E4E9", "n/a"
    label = f"{tm_c:.1f} °C"
    if tm_c >= 70.0:
        return "#0B6BCB", label
    if tm_c >= 62.0:
        return "#0B7A56", label
    if tm_c >= 54.0:
        return "#D97706", label
    return "#C21E43", label


def _monomer_color(monomer_pct: float | None) -> tuple[str, str]:
    if monomer_pct is None:
        return "#E2E4E9", "n/a"
    label = f"{monomer_pct:.1f}%"
    if monomer_pct >= 95.0:
        return "#0B7A56", label
    if monomer_pct >= 85.0:
        return "#D97706", label
    return "#C21E43", label


def _qc_color(qc_status: str) -> str:
    return {
        "PASS": "#0B7A56",
        "WARN": "#D97706",
        "FAIL": "#C21E43",
    }.get(qc_status, "#94A3B8")


def _enrich_record(rec: dict[str, Any]) -> dict[str, Any]:
    kd = _parse_opt_float(rec.get("kd_nm"))
    kd_ub = _parse_opt_float(rec.get("kd_nm_upper_bound"))
    xc50 = _parse_opt_float(rec.get("xc50_nm"))
    tm = _parse_opt_float(rec.get("tm_c"))
    mono = _parse_opt_float(rec.get("monomer_pct"))
    expr = _parse_opt_float(rec.get("expression_mg_l"))
    qc = _normalize_qc(rec.get("qc_status"))

    # Infer PASS/WARN/FAIL cleanly when caller supplied metrics without explicit qc_status
    if qc == "UNMEASURED" and any(v is not None for v in (kd, kd_ub, xc50, tm, mono)):
        if (mono is not None and mono < 80.0) or (tm is not None and tm < 50.0):
            qc = "FAIL"
        elif (mono is not None and mono < 90.0) or (tm is not None and tm < 58.0):
            qc = "WARN"
        else:
            qc = "PASS"

    aff_col, aff_lbl = _affinity_color(kd, kd_ub, xc50)
    tm_col, tm_lbl = _tm_color(tm)
    mono_col, mono_lbl = _monomer_color(mono)

    raw_alarms = rec.get("qc_alarms")
    if isinstance(raw_alarms, list):
        alarms = [str(a).strip() for a in raw_alarms if str(a).strip()]
    elif isinstance(raw_alarms, str) and raw_alarms.strip():
        alarms = [a.strip() for a in re.split(r"[;|,]", raw_alarms) if a.strip()]
    else:
        alarms = []

    return {
        "well": str(rec.get("well") or "").strip().upper() or None,
        "plate": str(rec.get("plate") or "").strip() or None,
        "construct_id": str(rec.get("construct_id") or "").strip(),
        "kd_nm": kd,
        "kd_nm_upper_bound": kd_ub,
        "xc50_nm": xc50,
        "tm_c": tm,
        "monomer_pct": mono,
        "expression_mg_l": expr,
        "qc_status": qc,
        "qc_alarms": alarms,
        "colors": {
            "qc": _qc_color(qc),
            "affinity": aff_col,
            "tm": tm_col,
            "monomer": mono_col,
        },
        "labels": {
            "affinity": aff_lbl,
            "tm": tm_lbl,
            "monomer": mono_lbl,
        },
    }


def parse_wetlab_assay_data(text: str) -> dict[str, Any]:
    """Parse wet-lab assay table from AssayLink JSON, flat JSON list, or CSV/TSV text."""
    raw = text.strip()
    if not raw:
        raise ValueError("Wet-lab assay input cannot be empty.")
    if len(raw) > 10_000_000:
        raise ValueError("Wet-lab assay payload exceeds 10 MB cap.")

    source_format = "csv"
    records: list[dict[str, Any]] = []

    if raw.startswith("{") or raw.startswith("["):
        data = json.loads(raw)
        if isinstance(data, dict):
            schema_id = str(data.get("schema") or "")
            source_format = schema_id or "json_object"
            rows = data.get("constructs") or data.get("samples") or data.get("rows") or []
            if not isinstance(rows, list):
                raise ValueError("JSON wet-lab object must contain a `constructs` or `rows` list.")
        elif isinstance(data, list):
            source_format = "json_list"
            rows = data
        else:
            raise ValueError("Unsupported JSON structure for wet-lab assay data.")

        for item in rows:
            if not isinstance(item, dict):
                continue
            mapped: dict[str, Any] = {}
            low_map = {str(k).strip().lower(): v for k, v in item.items()}
            for canonical, aliases in _COL_ALIASES.items():
                for al in aliases:
                    if al in low_map and low_map[al] is not None:
                        mapped[canonical] = low_map[al]
                        break
            if mapped.get("construct_id") or mapped.get("well"):
                records.append(_enrich_record(mapped))
    else:
        # Auto-detect CSV vs TSV
        first_line = raw.splitlines()[0]
        delim = "\t" if first_line.count("\t") > first_line.count(",") else ","
        source_format = "tsv" if delim == "\t" else "csv"
        reader = csv.DictReader(io.StringIO(raw), delimiter=delim)
        if not reader.fieldnames:
            raise ValueError("Wet-lab CSV/TSV must include a header row.")
        header_lookup: dict[str, str] = {}
        for fld in reader.fieldnames:
            fl = fld.strip().lower()
            for canonical, aliases in _COL_ALIASES.items():
                if fl in aliases and canonical not in header_lookup:
                    header_lookup[canonical] = fld
        if "construct_id" not in header_lookup and "well" not in header_lookup:
            raise ValueError(
                "Wet-lab CSV/TSV must contain at least a construct identifier (`construct_id`/`construct`) or `well` column."
            )
        for row in reader:
            mapped = {canonical: row.get(orig_col) for canonical, orig_col in header_lookup.items()}
            if (mapped.get("construct_id") or "").strip() or (mapped.get("well") or "").strip():
                records.append(_enrich_record(mapped))

    if not records:
        raise ValueError("No valid wet-lab assay rows parsed from input.")

    qc_counts = {"PASS": 0, "WARN": 0, "FAIL": 0, "UNMEASURED": 0}
    for r in records:
        qc_counts[r["qc_status"]] = qc_counts.get(r["qc_status"], 0) + 1

    return {
        "source_format": source_format,
        "record_count": len(records),
        "qc_counts": qc_counts,
        "records": records,
    }


def map_wetlab_to_sequences(
    assay_parsed: dict[str, Any],
    sequence_ids: list[str],
    plate_map: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Join parsed wet-lab records onto MSA sequence IDs / phylogram taxa with plate-aware (plate, well) integrity.

    Never collapses duplicate wells across different plates (e.g. `P1:A1` vs `P2:A1`); flags/rejects ambiguous well joins.
    """
    records: list[dict[str, Any]] = assay_parsed.get("records") or []

    # Build plate-aware lookup: (plate_upper, well_upper) -> construct_id + bare well fallback ONLY when unambiguous
    plate_well_to_cid: dict[tuple[str, str], str] = {}
    bare_well_cids: dict[str, set[str]] = {}
    if plate_map:
        pm = plate_map.get("assaylink_plate_map", plate_map)
        default_plate = str(pm.get("plate_name") or "").strip().upper()
        for wkey, entry in (pm.get("wells") or {}).items():
            if not isinstance(entry, dict) or not entry.get("construct_id"):
                continue
            cid = str(entry["construct_id"])
            k_str = str(wkey).strip().upper()
            if ":" in k_str:
                p_part, w_part = k_str.rsplit(":", 1)
                plate_u = str(entry.get("plate") or p_part).strip().upper()
                well_u = str(entry.get("well") or w_part).strip().upper()
            else:
                plate_u = str(entry.get("plate") or default_plate).strip().upper()
                well_u = str(entry.get("well") or k_str).strip().upper()
            plate_well_to_cid[(plate_u, well_u)] = cid
            bare_well_cids.setdefault(well_u, set()).add(cid)

    by_exact: dict[str, dict[str, Any]] = {}
    by_norm: dict[str, dict[str, Any]] = {}
    by_plate_well: dict[tuple[str, str], dict[str, Any]] = {}
    bare_well_records: dict[str, list[dict[str, Any]]] = {}

    for rec in records:
        cid = rec.get("construct_id") or ""
        well = (rec.get("well") or "").strip().upper()
        plate = (rec.get("plate") or "").strip().upper()
        if well:
            pw_key = (plate, well)
            if pw_key in by_plate_well:
                raise ValueError(
                    f"Duplicate wet-lab assay row for plate='{plate or '<default>'}' well='{well}'. "
                    "Deduplicate or disambiguate plate names before overlay join."
                )
            by_plate_well[pw_key] = rec
            bare_well_records.setdefault(well, []).append(rec)
            if not cid:
                if pw_key in plate_well_to_cid:
                    cid = plate_well_to_cid[pw_key]
                elif not plate and len(bare_well_cids.get(well, set())) == 1:
                    cid = next(iter(bare_well_cids[well]))
        if cid:
            by_exact[cid] = rec
            by_norm[_norm_id_key(cid)] = rec

    ambiguous_wells = sorted(w for w, recs in bare_well_records.items() if len(recs) > 1)

    matched: dict[str, dict[str, Any]] = {}
    for sid in sequence_ids:
        hit = by_exact.get(sid)
        if hit is None:
            hit = by_norm.get(_norm_id_key(sid))
        if hit is None:
            base_id = sid.split("|", 1)[0]
            hit = by_exact.get(base_id) or by_norm.get(_norm_id_key(base_id))
        if hit is None:
            # Direct plate:well or unambiguous bare well match
            sid_u = sid.strip().upper()
            if ":" in sid_u:
                p_u, w_u = sid_u.rsplit(":", 1)
                hit = by_plate_well.get((p_u.strip(), w_u.strip()))
            elif sid_u in bare_well_records and len(bare_well_records[sid_u]) == 1:
                hit = bare_well_records[sid_u][0]
        if hit is None and plate_map:
            # Plate-aware reverse lookup from (plate, well) -> construct_id
            s_norm = _norm_id_key(sid)
            candidates: list[dict[str, Any]] = []
            for (p_u, w_u), mapped_cid in plate_well_to_cid.items():
                if mapped_cid == sid or _norm_id_key(mapped_cid) == s_norm:
                    if (p_u, w_u) in by_plate_well:
                        candidates.append(by_plate_well[(p_u, w_u)])
                    elif ("", w_u) in by_plate_well and w_u not in ambiguous_wells:
                        candidates.append(by_plate_well[("", w_u)])
            if len(candidates) == 1:
                hit = candidates[0]
        if hit is not None:
            matched[sid] = hit

    return {
        "source_format": assay_parsed.get("source_format", "unknown"),
        "total_assay_records": len(records),
        "total_sequences": len(sequence_ids),
        "matched_count": len(matched),
        "ambiguous_wells": ambiguous_wells,
        "qc_counts": assay_parsed.get("qc_counts", {}),
        "by_sequence_id": matched,
        "records": records,
    }


DEMO_VHH_WETLAB_CSV = """well,construct_id,kd_nm,tm_c,monomer_pct,expression_mg_l,overall_qc,qc_alarms
A1,Nb_Ref_VHH_WT,4.2,67.8,97.4,82,PASS,
A2,Nb_Var_01,0.85,72.4,98.6,96,PASS,
A3,Nb_Var_02,14.5,64.1,93.2,71,WARN,SEC:MINOR_HMW
A4,Nb_Var_03,2.1,70.5,96.8,88,PASS,
A5,Nb_Var_04,185.0,55.2,86.5,42,WARN,SPR:WEAK_BINDER
A6,Nb_Var_05,340.0,47.9,72.1,18,FAIL,DSF:LOW_TM;SEC:AGGREGATION
"""
