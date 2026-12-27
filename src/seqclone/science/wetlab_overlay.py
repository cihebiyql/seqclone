"""Wet-Lab Assay Feedback Ingestion & MSA / Phylogram Overlay Mapper (AssayLink-Compatible, MIT).

Supports direct ingestion of:
  - AssayLink `assaylink.figmol_wetlab_overlay.v1` JSON exports
  - AssayLink `assaylink_summary.csv` and standard 96/384-well wet-lab CSV/TSV/JSON tables
    (`well`, `construct` / `construct_id`, explicit-unit affinity columns such as `kd_nm`,
    `kd_um`, `kd_m`, `kd_pm`, `kd_nm_upper_bound`, `ki_nm`, `ic50_nm`, `ec50_nm`, `tm_c`,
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
    "tm_c": ("tm_c", "tm (°c)", "tm (c)", "tm", "tm1_c", "nanodsf_tm_c"),
    "monomer_pct": ("monomer_pct", "monomer (%)", "monomer%", "monomer", "sec_monomer_pct"),
    "expression_mg_l": ("expression_mg_l", "titer_mg_l", "yield_mg_l", "titer", "expression"),
    "qc_alarms": ("qc_alarms", "alarms", "flags", "notes"),
}

_QC_COL_ALIASES: tuple[str, ...] = ("overall_qc", "qc_status", "qc", "status")

_QC_PASS_SET = frozenset({"PASS", "PASSED", "OK", "GOOD", "GREEN", "ACCEPT", "ACCEPTED"})
_QC_WARN_SET = frozenset({"WARN", "WARNING", "CAUTION", "AMBER", "YELLOW", "COMPLEX", "BORDERLINE", "MARGINAL"})
_QC_FAIL_SET = frozenset({"FAIL", "FAILED", "REJECT", "REJECTED", "BAD", "RED"})
_QC_UNMEASURED_SET = frozenset({"UNMEASURED"})
_QC_SEVERITY: dict[str, int] = {
    "FAIL": 4,
    "UNRECOGNIZED": 3,
    "WARN": 2,
    "PASS": 1,
    "UNMEASURED": 0,
}

_NA_TOKENS = frozenset({"", "na", "n/a", "nan", "none", "null", "-", "nd"})

_UNIT_TO_NM: dict[str, tuple[str, float]] = {
    "fm": ("fM", 1e-6),
    "pm": ("pM", 1e-3),
    "nm": ("nM", 1.0),
    "um": ("uM", 1e3),
    "mm": ("mM", 1e6),
    "m": ("M", 1e9),
}

_METRIC_LABELS: dict[str, str] = {
    "kd": "Kd",
    "ki": "Ki",
    "ic50": "IC50",
    "ec50": "EC50",
    "xc50": "XC50",
}

_METRIC_PRIORITY: tuple[str, ...] = ("kd", "ki", "ic50", "ec50", "xc50")

# Recognizes explicit-unit affinity headers, bound-qualified headers, and bare unitless headers
_AFFINITY_HEADER_RE = re.compile(
    r"^(?:(?:spr|bli|elisa|htrf|mst|cell|assay)[_\s]+)?"
    r"(kd|ki|ic50|ec50|xc50)"
    r"(?:"
    r"[_\s]*(?:[\(\[]\s*(fm|pm|nm|um|mm|m)\s*[\)\]]|[_\s]+(fm|pm|nm|um|mm|m))(?:_(upper|lower)_bound)?"
    r"|_(upper|lower)_bound_(fm|pm|nm|um|mm|m)"
    r"|_(upper|lower)_bound"
    r")?$"
)

_AFFINITY_VALUE_RE = re.compile(
    r"^\s*(>=|<=|>|<|≥|≤)?\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*(fm|pm|nm|um|µm|μm|mm|m)?\s*$",
    re.IGNORECASE,
)

_SAFE_KEY_RE = re.compile(r"[^a-z0-9]+")


def _norm_id_key(val: str) -> str:
    return _SAFE_KEY_RE.sub("_", str(val).strip().lower()).strip("_")


def _sig_float(val: float) -> float:
    """Round using 8 significant digits to strip binary-float dust without zeroing sub-nM / molar values."""
    return float(f"{val:.8g}")


def _parse_opt_float(val: Any) -> float | None:
    if val is None or isinstance(val, bool):
        return None
    s = str(val).strip()
    if s.lower() in _NA_TOKENS:
        return None
    s = s.rstrip("%").strip()
    try:
        f = float(s)
    except ValueError:
        return None
    return round(f, 4) if math.isfinite(f) else None


def _classify_affinity_column(header: str) -> tuple[str, str | None, str | None] | None:
    """Classify an affinity column header into (metric, canonical_unit_or_None, bound_hint_or_None).

    Returns None if the header is not an affinity/potency column.
    """
    norm = str(header).strip().lower().replace("µ", "u").replace("μ", "u")
    m = _AFFINITY_HEADER_RE.match(norm)
    if not m:
        return None
    metric = m.group(1)
    unit_raw = m.group(2) or m.group(3) or m.group(6)
    bound_raw = m.group(4) or m.group(5) or m.group(7)
    unit = _UNIT_TO_NM[unit_raw][0] if unit_raw else None
    bound_hint = f"{bound_raw}_bound" if bound_raw else None
    return metric, unit, bound_hint


def _parse_affinity_measurement(
    raw: Any,
    *,
    metric: str,
    col_unit: str | None,
    bound_hint: str | None,
    col_name: str,
) -> dict[str, Any] | None:
    """Parse an affinity/potency cell preserving censoring operator, explicit unit conversion & significant digits."""
    if raw is None or isinstance(raw, bool):
        return None
    s = str(raw).strip()
    if s.lower() in _NA_TOKENS:
        return None

    m = _AFFINITY_VALUE_RE.match(s)
    if not m:
        raise ValueError(
            f"Invalid affinity value {raw!r} in column '{col_name}'. "
            "Expected a positive finite number with optional censoring prefix (>, >=, <, <=) and unit (fM, pM, nM, uM, mM, M)."
        )

    op_raw, num_str, inline_unit_raw = m.group(1), m.group(2), m.group(3)
    num_val = float(num_str)
    if not math.isfinite(num_val) or num_val <= 0.0:
        raise ValueError(f"Affinity value in column '{col_name}' must be finite and > 0, got {raw!r}.")

    inline_unit_key = inline_unit_raw.lower().replace("µ", "u").replace("μ", "u") if inline_unit_raw else None
    inline_unit = _UNIT_TO_NM[inline_unit_key][0] if inline_unit_key else None

    if col_unit is None:
        if inline_unit is None:
            raise ValueError(
                f"Unitless affinity column '{col_name}' contains ambiguous value {raw!r} without explicit units. "
                f"Rename the column with explicit units (e.g. '{metric}_nm', '{metric}_um', '{metric}_m', '{metric}_pm') "
                "or include inline units in each cell (e.g. '4.2 nM', '4.2E-9 M')."
            )
        eff_unit = inline_unit
    else:
        if inline_unit is not None and inline_unit != col_unit:
            raise ValueError(
                f"Conflicting affinity units in column '{col_name}': header specifies '{col_unit}' "
                f"but value {raw!r} specifies '{inline_unit}'."
            )
        eff_unit = col_unit

    _, mult = _UNIT_TO_NM[eff_unit.lower()]
    value_nm = _sig_float(num_val * mult)

    op_norm = {"≥": ">=", "≤": "<="}.get(op_raw or "", op_raw or "")
    if op_norm in (">", ">="):
        if bound_hint == "upper_bound":
            raise ValueError(
                f"Conflicting censoring direction in column '{col_name}': upper-bound column cannot take '{op_norm}'."
            )
        censoring = "lower_bound"
        operator = op_norm
        censored = True
    elif op_norm in ("<", "<="):
        if bound_hint == "lower_bound":
            raise ValueError(
                f"Conflicting censoring direction in column '{col_name}': lower-bound column cannot take '{op_norm}'."
            )
        censoring = "upper_bound"
        operator = op_norm
        censored = True
    elif bound_hint == "upper_bound":
        censoring = "upper_bound"
        operator = "<"
        censored = True
    elif bound_hint == "lower_bound":
        censoring = "lower_bound"
        operator = ">"
        censored = True
    else:
        censoring = "none"
        operator = "="
        censored = False

    # JSON-safe lexicographic sort key (ascending = stronger binder; right-censored '>' always sorts after finite estimates)
    if censoring == "upper_bound":
        sort_key = [0, value_nm, -1]
    elif censoring == "none":
        sort_key = [0, value_nm, 0]
    else:
        sort_key = [1, value_nm, 1]

    return {
        "metric": metric,
        "metric_label": _METRIC_LABELS[metric],
        "value_nm": value_nm,
        "raw_value": s,
        "source_unit": eff_unit,
        "censored": censored,
        "censoring": censoring,
        "operator": operator,
        "sort_key": sort_key,
    }


def _normalize_qc(raw: Any) -> tuple[str, str | None, str]:
    """Normalize explicit QC status strictly.

    Returns `(status, raw_str_or_None, source)`:
      - Empty / None / missing placeholder (`NA`, `N/A`, `ND`, `None`, `null`, `-`) -> `("UNMEASURED", None, "unmeasured")`
      - Explicit `"UNMEASURED"` -> `("UNMEASURED", raw_str, "explicit")`
      - Recognized whitelist -> `("PASS"|"WARN"|"FAIL", raw_str, "explicit")`
      - Any non-empty unrecognized string -> `("UNRECOGNIZED", raw_str, "unrecognized_explicit")`
    """
    if raw is None:
        return "UNMEASURED", None, "unmeasured"
    s_raw = str(raw).strip()
    if s_raw.lower() in _NA_TOKENS:
        return "UNMEASURED", None, "unmeasured"
    s = s_raw.upper()
    if s in _QC_PASS_SET:
        return "PASS", s_raw, "explicit"
    if s in _QC_WARN_SET:
        return "WARN", s_raw, "explicit"
    if s in _QC_FAIL_SET:
        return "FAIL", s_raw, "explicit"
    if s in _QC_UNMEASURED_SET:
        return "UNMEASURED", s_raw, "explicit"
    return "UNRECOGNIZED", s_raw, "unrecognized_explicit"


def _format_nm_value(val: float) -> str:
    if val >= 100.0:
        return f"{val:.0f}"
    if val >= 10.0:
        return f"{val:.1f}"
    return f"{val:.3g}"


def _format_affinity_label(meas: dict[str, Any]) -> str:
    return f"{meas['metric_label']}{meas['operator']}{_format_nm_value(float(meas['value_nm']))} nM"


def _affinity_style_and_color(meas: dict[str, Any] | None) -> tuple[str, str, str, str]:
    """Return `(hex_color, label, color_scale, style)` with distinct scales per physical quantity and censored bounds."""
    if meas is None:
        return "#E2E4E9", "n/a", "none", "solid"

    val = float(meas["value_nm"])
    metric = str(meas["metric"])
    censoring = str(meas["censoring"])
    label = _format_affinity_label(meas)

    if censoring == "lower_bound":
        # Right-censored (> / >=): distinct muted palette + dashed outline so bounds never mimic point estimates
        fail_cut = 200.0 if metric in ("kd", "ki") else 1000.0
        col = "#7F1D1D" if val >= fail_cut else "#78716C"
        return col, label, f"{metric}_censored_lower_bound", "censored_dashed"

    if censoring == "upper_bound":
        # Left-censored (< / <=): distinct muted pine/slate palette + dashed outline
        tight_cut = 10.0 if metric in ("kd", "ki") else 100.0
        col = "#115E59" if val <= tight_cut else "#475569"
        return col, label, f"{metric}_censored_upper_bound", "censored_dashed"

    # Point estimates: separate physical-quantity scales (binding Kd/Ki vs functional potency IC50/EC50)
    if metric == "kd":
        scale = "kd_binding_nm"
        if val <= 1.0:
            return "#047857", label, scale, "solid"
        if val <= 10.0:
            return "#0B7A56", label, scale, "solid"
        if val <= 50.0:
            return "#0B6BCB", label, scale, "solid"
        if val <= 200.0:
            return "#D97706", label, scale, "solid"
        return "#C21E43", label, scale, "solid"

    if metric == "ki":
        scale = "ki_binding_nm"
        if val <= 1.0:
            return "#0F766E", label, scale, "solid"
        if val <= 10.0:
            return "#0D9488", label, scale, "solid"
        if val <= 50.0:
            return "#0284C7", label, scale, "solid"
        if val <= 200.0:
            return "#D97706", label, scale, "solid"
        return "#BE123C", label, scale, "solid"

    if metric == "ic50":
        scale = "ic50_potency_nm"
        if val <= 10.0:
            return "#4F46E5", label, scale, "solid"
        if val <= 100.0:
            return "#7C3AED", label, scale, "solid"
        if val <= 1000.0:
            return "#B45309", label, scale, "solid"
        return "#9F1239", label, scale, "solid"

    if metric == "ec50":
        scale = "ec50_potency_nm"
        if val <= 10.0:
            return "#0369A1", label, scale, "solid"
        if val <= 100.0:
            return "#2563EB", label, scale, "solid"
        if val <= 1000.0:
            return "#C2410C", label, scale, "solid"
        return "#9F1239", label, scale, "solid"

    return "#475569", label, "xc50_generic_nm", "solid"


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
        "UNRECOGNIZED": "#7C3AED",
    }.get(qc_status, "#94A3B8")


def _infer_qc_from_metrics(
    *,
    tm: float | None,
    mono: float | None,
    affinity_metrics: dict[str, dict[str, Any]],
) -> tuple[str, str, list[str]]:
    """Conservative fallback QC inference ONLY when ALL explicit QC fields are empty."""
    has_biophys = tm is not None or mono is not None
    has_aff = bool(affinity_metrics)
    if not has_biophys and not has_aff:
        return "UNMEASURED", "unmeasured", []

    inferred_alarms: list[str] = []
    fail_reasons: list[str] = []
    warn_reasons: list[str] = []

    if mono is not None:
        if mono < 80.0:
            fail_reasons.append("INFERRED_QC:LOW_MONOMER")
        elif mono < 90.0:
            warn_reasons.append("INFERRED_QC:BORDERLINE_MONOMER")

    if tm is not None:
        if tm < 50.0:
            fail_reasons.append("INFERRED_QC:LOW_TM")
        elif tm < 58.0:
            warn_reasons.append("INFERRED_QC:BORDERLINE_TM")

    for metric, meas in affinity_metrics.items():
        val = float(meas["value_nm"])
        censoring = str(meas["censoring"])
        fail_cut = 200.0 if metric in ("kd", "ki") else 1000.0
        warn_cut = 50.0 if metric in ("kd", "ki") else 100.0
        if censoring == "lower_bound":
            # Right-censored (> / >=): unbounded weak/non-binder can NEVER infer PASS
            if val >= fail_cut:
                fail_reasons.append(f"INFERRED_QC:CENSORED_WEAK_{metric.upper()}")
            else:
                warn_reasons.append(f"INFERRED_QC:CENSORED_UNBOUNDED_{metric.upper()}")
        elif censoring == "upper_bound":
            # Left-censored (< / <= U): true value is in (0, U].
            # Guaranteed PASS only when U <= warn_cut; when U > warn_cut it spans thresholds -> WARN, NEVER FAIL!
            if val > warn_cut:
                warn_reasons.append(f"INFERRED_QC:CENSORED_UNCERTAIN_{metric.upper()}")
        elif val > fail_cut:
            fail_reasons.append(f"INFERRED_QC:WEAK_{metric.upper()}")
        elif val > warn_cut:
            warn_reasons.append(f"INFERRED_QC:MODERATE_{metric.upper()}")

        if meas.get("conflict"):
            warn_reasons.append(f"INFERRED_QC:METRIC_CONFLICT_{metric.upper()}")

    if fail_reasons:
        inferred_alarms.extend(fail_reasons)
        return "FAIL", "inferred_from_metrics", inferred_alarms
    if warn_reasons:
        inferred_alarms.extend(warn_reasons)
        return "WARN", "inferred_from_metrics", inferred_alarms
    return "PASS", "inferred_from_metrics", []


def _style_affinity_entry(meas: dict[str, Any]) -> dict[str, Any]:
    col_c, lbl_c, scale_c, style_c = _affinity_style_and_color(meas)
    return {
        **meas,
        "label": lbl_c,
        "color": col_c,
        "color_scale": scale_c,
        "style": style_c,
    }


def _point_compatible_with_bound(pt_val: float, bound: dict[str, Any]) -> bool:
    b_val = float(bound["value_nm"])
    op = str(bound["operator"])
    tol = 1e-12 * max(abs(pt_val), abs(b_val), 1.0)
    if op == "<":
        return pt_val < b_val - tol
    if op == "<=":
        return pt_val <= b_val + tol
    if op == ">":
        return pt_val > b_val + tol
    if op == ">=":
        return pt_val >= b_val - tol
    return True


def _bounds_compatible(lb: dict[str, Any], ub: dict[str, Any]) -> bool:
    l_val = float(lb["value_nm"])
    u_val = float(ub["value_nm"])
    tol = 1e-12 * max(abs(l_val), abs(u_val), 1.0)
    if l_val < u_val - tol:
        return True
    if abs(l_val - u_val) <= tol:
        return str(lb["operator"]) == ">=" and str(ub["operator"]) == "<="
    return False


def _merge_metric_entries(
    m_key: str,
    entries: list[dict[str, Any]],
    *,
    cid_label: str,
    warnings: list[str],
    alarms: list[str],
) -> tuple[dict[str, Any], float | None, float | None, float | None]:
    """Combine point estimates and censored bounds for a single physical metric without losing information.

    Rules:
      1. Multiple finite point estimates -> geometric mean (preserving `replicates` and `range_nm`; warn if >=10x spread).
      2. Point estimate + compatible bound (e.g. 10 nM + <50 nM, or 5000 nM + >50 nM) -> retain point estimate without conflict.
      3. Point estimate + contradictory bound (e.g. 180 nM + <=50 nM) -> flag conflict and retain BOTH scalar observations.
      4. Bounds only -> keep tightest upper/lower bounds and flag contradiction if lower bound exceeds upper bound.
    """
    styled = [e if "label" in e else _style_affinity_entry(e) for e in entries]
    points = [e for e in styled if e["censoring"] == "none"]
    ubs = [e for e in styled if e["censoring"] == "upper_bound"]
    lbs = [e for e in styled if e["censoring"] == "lower_bound"]

    if points:
        p_vals = [float(p["value_nm"]) for p in points]
        if len(p_vals) == 1:
            est_val = p_vals[0]
            chosen = {
                k: v
                for k, v in points[0].items()
                if k not in ("conflict", "conflicting_bounds", "auxiliary_bounds")
            }
        else:
            est_val = _sig_float(math.exp(sum(math.log(v) for v in p_vals) / float(len(p_vals))))
            val_min, val_max = min(p_vals), max(p_vals)
            base_meas = {
                "metric": m_key,
                "metric_label": _METRIC_LABELS[m_key],
                "value_nm": est_val,
                "raw_value": f"gmean({', '.join(str(p['raw_value']) for p in points)})",
                "source_unit": "nM",
                "censored": False,
                "censoring": "none",
                "operator": "=",
                "sort_key": [0, est_val, 0],
                "aggregation": "geometric_mean",
                "replicates": p_vals,
                "replicate_count": len(p_vals),
                "range_nm": [val_min, val_max],
            }
            chosen = _style_affinity_entry(base_meas)
            if val_max / max(val_min, 1e-300) >= 10.0:
                msg = (
                    f"Large (>=10-fold) {m_key.upper()} replicate spread for construct '{cid_label}' "
                    f"(range {val_min}–{val_max} nM; geometric mean {chosen['label']})."
                )
                if msg not in warnings:
                    warnings.append(msg)
                spread_tag = f"WETLAB:REPLICATE_SPREAD({m_key.upper()})"
                if spread_tag not in alarms:
                    alarms.append(spread_tag)

        ub_val = min(float(b["value_nm"]) for b in ubs) if ubs else None
        lb_val = max(float(b["value_nm"]) for b in lbs) if lbs else None
        aux_bounds = [
            {k: v for k, v in b.items() if k not in ("conflict", "conflicting_bounds", "auxiliary_bounds")}
            for b in (*ubs, *lbs)
        ]
        if aux_bounds:
            chosen["auxiliary_bounds"] = aux_bounds
        conflicting = [b for b in aux_bounds if not _point_compatible_with_bound(est_val, b)]
        if conflicting:
            chosen["conflict"] = True
            chosen["conflicting_bounds"] = conflicting
            msg = (
                f"Contradictory {m_key.upper()} observations for construct '{cid_label}': "
                f"point estimate {chosen['label']} conflicts with {', '.join(str(b['label']) for b in conflicting)}; "
                "both point estimate and censored bound scalars retained."
            )
            if msg not in warnings:
                warnings.append(msg)
            conflict_tag = f"WETLAB:BOUND_CONFLICT({m_key.upper()})"
            if conflict_tag not in alarms:
                alarms.append(conflict_tag)
        return chosen, est_val, ub_val, lb_val

    tightest_ub = min(ubs, key=lambda b: (float(b["value_nm"]), 0 if b["operator"] == "<" else 1)) if ubs else None
    tightest_lb = max(lbs, key=lambda b: (float(b["value_nm"]), 1 if b["operator"] == ">" else 0)) if lbs else None
    ub_val = float(tightest_ub["value_nm"]) if tightest_ub else None
    lb_val = float(tightest_lb["value_nm"]) if tightest_lb else None

    if tightest_lb is not None and tightest_ub is not None:
        chosen = {
            k: v
            for k, v in tightest_lb.items()
            if k not in ("conflict", "conflicting_bounds", "auxiliary_bounds", "interval_nm")
        }
        clean_ub = {
            k: v for k, v in tightest_ub.items() if k not in ("conflict", "conflicting_bounds", "auxiliary_bounds")
        }
        chosen["auxiliary_bounds"] = [clean_ub]
        if _bounds_compatible(tightest_lb, tightest_ub):
            chosen["interval_nm"] = [lb_val, ub_val]
        else:
            chosen["conflict"] = True
            chosen["conflicting_bounds"] = [clean_ub]
            msg = (
                f"Contradictory {m_key.upper()} bounds for construct '{cid_label}': "
                f"{tightest_lb['label']} conflicts with {tightest_ub['label']}; both bounds retained."
            )
            if msg not in warnings:
                warnings.append(msg)
            conflict_tag = f"WETLAB:BOUND_CONFLICT({m_key.upper()})"
            if conflict_tag not in alarms:
                alarms.append(conflict_tag)
        return chosen, None, ub_val, lb_val

    single = tightest_ub if tightest_ub is not None else tightest_lb
    assert single is not None
    return (
        {k: v for k, v in single.items() if k not in ("conflict", "conflicting_bounds", "auxiliary_bounds")},
        None,
        ub_val,
        lb_val,
    )


def _enrich_record(
    rec: dict[str, Any],
    *,
    qc_candidates: list[tuple[str, Any]],
    affinity_measurements: list[tuple[str, dict[str, Any]]],
) -> dict[str, Any]:
    tm = _parse_opt_float(rec.get("tm_c"))
    mono = _parse_opt_float(rec.get("monomer_pct"))
    expr = _parse_opt_float(rec.get("expression_mg_l"))
    cid_label = str(rec.get("construct_id") or rec.get("well") or "construct").strip()

    raw_alarms = rec.get("qc_alarms")
    if isinstance(raw_alarms, list):
        alarms = [str(a).strip() for a in raw_alarms if str(a).strip()]
    elif isinstance(raw_alarms, str) and raw_alarms.strip():
        alarms = [a.strip() for a in re.split(r"[;|,]", raw_alarms) if a.strip()]
    else:
        alarms = []

    warnings: list[str] = []

    # Organize per-metric measurements (exact point estimate vs upper_bound vs lower_bound)
    per_metric_entries: dict[str, list[dict[str, Any]]] = {}
    for col_name, meas in affinity_measurements:
        m_key = str(meas["metric"])
        existing = per_metric_entries.setdefault(m_key, [])
        for prev in existing:
            if prev["censoring"] == meas["censoring"]:
                raise ValueError(
                    f"Duplicate {m_key.upper()} measurement on construct '{cid_label}' "
                    f"from column '{col_name}'."
                )
        existing.append(meas)

    # Canonical scalar fields per metric via unified _merge_metric_entries (catches single-row point+bound / lb+ub conflicts!)
    metric_scalars: dict[str, float | None] = {}
    affinity_metrics: dict[str, dict[str, Any]] = {}
    for m_key in _METRIC_PRIORITY:
        entries = per_metric_entries.get(m_key, [])
        if not entries:
            metric_scalars[f"{m_key}_nm"] = None
            metric_scalars[f"{m_key}_nm_upper_bound"] = None
            metric_scalars[f"{m_key}_nm_lower_bound"] = None
            continue

        chosen, pt_v, ub_v, lb_v = _merge_metric_entries(
            m_key,
            entries,
            cid_label=cid_label,
            warnings=warnings,
            alarms=alarms,
        )
        affinity_metrics[m_key] = chosen
        metric_scalars[f"{m_key}_nm"] = pt_v
        metric_scalars[f"{m_key}_nm_upper_bound"] = ub_v
        metric_scalars[f"{m_key}_nm_lower_bound"] = lb_v
        if m_key == "xc50":
            warnings.append(
                "Generic 'xc50' column supplied without distinguishing IC50 vs EC50; prefer explicit 'ic50_nm' or 'ec50_nm'."
            )

    primary_affinity: dict[str, Any] | None = None
    for m_key in _METRIC_PRIORITY:
        if m_key in affinity_metrics:
            primary_affinity = affinity_metrics[m_key]
            break

    # Resolve QC strictly across ALL supplied QC columns (strictest severity wins; missing NA placeholders never mask FAIL)
    non_empty_qcs: list[tuple[str, str, str, str]] = []
    for col_name, raw_val in qc_candidates:
        st, raw_str, src = _normalize_qc(raw_val)
        if raw_str is not None:
            non_empty_qcs.append((col_name, st, raw_str, src))

    if non_empty_qcs:
        strictest = max(non_empty_qcs, key=lambda item: _QC_SEVERITY.get(item[1], -1))
        _, qc, qc_raw, qc_source = strictest
        non_unm = [item for item in non_empty_qcs if item[1] != "UNMEASURED"]
        distinct_non_unm = {item[1] for item in non_unm}
        if len(distinct_non_unm) > 1:
            warnings.append(
                f"Conflicting QC columns supplied ({', '.join(f'{c}={r}' for c, _, r, _ in non_empty_qcs)}); "
                f"retained strictest status '{qc}' ('{qc_raw}')."
            )
            alarms.append("QC:CONFLICTING_COLUMNS")
        if qc == "UNRECOGNIZED":
            warnings.append(
                f"Unrecognized QC status '{qc_raw}' preserved as UNRECOGNIZED (not promoted to PASS)."
            )
            alarms.append(f"QC:UNRECOGNIZED_STATUS({qc_raw})")
    else:
        qc_raw = None
        qc, qc_source, inf_alarms = _infer_qc_from_metrics(
            tm=tm,
            mono=mono,
            affinity_metrics=affinity_metrics,
        )
        alarms.extend(inf_alarms)

    aff_col, aff_lbl, _, aff_style = _affinity_style_and_color(primary_affinity)
    tm_col, tm_lbl = _tm_color(tm)
    mono_col, mono_lbl = _monomer_color(mono)

    colors: dict[str, str] = {
        "qc": _qc_color(qc),
        "affinity": aff_col,
        "tm": tm_col,
        "monomer": mono_col,
    }
    labels: dict[str, str] = {
        "affinity": aff_lbl,
        "tm": tm_lbl,
        "monomer": mono_lbl,
    }
    for m_key, m_info in affinity_metrics.items():
        colors[m_key] = str(m_info["color"])
        labels[m_key] = str(m_info["label"])

    return {
        "well": str(rec.get("well") or "").strip().upper() or None,
        "plate": str(rec.get("plate") or "").strip() or None,
        "construct_id": str(rec.get("construct_id") or "").strip(),
        "kd_nm": metric_scalars["kd_nm"],
        "kd_nm_upper_bound": metric_scalars["kd_nm_upper_bound"],
        "kd_nm_lower_bound": metric_scalars["kd_nm_lower_bound"],
        "ki_nm": metric_scalars["ki_nm"],
        "ki_nm_upper_bound": metric_scalars["ki_nm_upper_bound"],
        "ki_nm_lower_bound": metric_scalars["ki_nm_lower_bound"],
        "ic50_nm": metric_scalars["ic50_nm"],
        "ic50_nm_upper_bound": metric_scalars["ic50_nm_upper_bound"],
        "ic50_nm_lower_bound": metric_scalars["ic50_nm_lower_bound"],
        "ec50_nm": metric_scalars["ec50_nm"],
        "ec50_nm_upper_bound": metric_scalars["ec50_nm_upper_bound"],
        "ec50_nm_lower_bound": metric_scalars["ec50_nm_lower_bound"],
        "xc50_nm": metric_scalars["xc50_nm"],
        "xc50_nm_upper_bound": metric_scalars["xc50_nm_upper_bound"],
        "xc50_nm_lower_bound": metric_scalars["xc50_nm_lower_bound"],
        "affinity_metrics": affinity_metrics,
        "primary_affinity": primary_affinity,
        "tm_c": tm,
        "monomer_pct": mono,
        "expression_mg_l": expr,
        "qc_status": qc,
        "qc_status_raw": qc_raw,
        "qc_status_source": qc_source,
        "qc_alarms": alarms,
        "warnings": warnings,
        "colors": colors,
        "labels": labels,
        "styles": {
            "affinity": aff_style,
        },
    }


def _extract_row_inputs(
    row: dict[str, Any],
    *,
    default_xc50_metric: str | None = None,
) -> tuple[dict[str, Any], list[tuple[str, Any]], list[tuple[str, dict[str, Any]]]]:
    """Map a raw CSV/TSV/JSON row into canonical non-affinity fields, ordered QC candidates, and parsed affinity values."""
    low_items: list[tuple[str, str, Any]] = [(str(k), str(k).strip().lower(), v) for k, v in row.items() if k is not None]
    low_map: dict[str, Any] = {}
    for _, kl, v in low_items:
        if kl not in low_map or (low_map[kl] is None or str(low_map[kl]).strip() == ""):
            low_map[kl] = v

    mapped: dict[str, Any] = {}
    for canonical, aliases in _COL_ALIASES.items():
        for al in aliases:
            if al in low_map and low_map[al] is not None and str(low_map[al]).strip() != "":
                mapped[canonical] = low_map[al]
                break

    # AssayLink interoperability: route generic `xc50_*` column using explicit `xc50_metric` (IC50/EC50/Ki/Kd)
    xc50_metric_raw = str(low_map.get("xc50_metric") or default_xc50_metric or "").strip().lower()
    xc50_routed_metric = xc50_metric_raw if xc50_metric_raw in ("ic50", "ec50", "ki", "kd") else None

    # Collect all QC columns in canonical priority order
    qc_candidates: list[tuple[str, Any]] = []
    for al in _QC_COL_ALIASES:
        for orig_k, kl, v in low_items:
            if kl == al:
                qc_candidates.append((orig_k, v))

    # Classify and parse all affinity columns
    affinity_measurements: list[tuple[str, dict[str, Any]]] = []
    for orig_k, _, v in low_items:
        classified = _classify_affinity_column(orig_k)
        if classified is None:
            continue
        metric, col_unit, bound_hint = classified
        if metric == "xc50" and xc50_routed_metric is not None:
            metric = xc50_routed_metric
        meas = _parse_affinity_measurement(
            v,
            metric=metric,
            col_unit=col_unit,
            bound_hint=bound_hint,
            col_name=orig_k,
        )
        if meas is not None:
            affinity_measurements.append((orig_k, meas))

    return mapped, qc_candidates, affinity_measurements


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
        default_xc50_metric: str | None = None
        if isinstance(data, dict):
            schema_id = str(data.get("schema") or "")
            source_format = schema_id or "json_object"
            if data.get("xc50_metric"):
                default_xc50_metric = str(data.get("xc50_metric"))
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
            mapped, qc_cands, aff_meas = _extract_row_inputs(item, default_xc50_metric=default_xc50_metric)
            if mapped.get("construct_id") or mapped.get("well"):
                records.append(
                    _enrich_record(
                        mapped,
                        qc_candidates=qc_cands,
                        affinity_measurements=aff_meas,
                    )
                )
    else:
        # Auto-detect CSV vs TSV
        first_line = raw.splitlines()[0]
        delim = "\t" if first_line.count("\t") > first_line.count(",") else ","
        source_format = "tsv" if delim == "\t" else "csv"
        reader = csv.DictReader(io.StringIO(raw), delimiter=delim)
        if not reader.fieldnames:
            raise ValueError("Wet-lab CSV/TSV must include a header row.")
        has_id_or_well = any(
            fld.strip().lower() in _COL_ALIASES["construct_id"] or fld.strip().lower() in _COL_ALIASES["well"]
            for fld in reader.fieldnames
            if fld is not None
        )
        if not has_id_or_well:
            raise ValueError(
                "Wet-lab CSV/TSV must contain at least a construct identifier (`construct_id`/`construct`) or `well` column."
            )
        for row in reader:
            mapped, qc_cands, aff_meas = _extract_row_inputs(row)
            if (mapped.get("construct_id") or "").strip() or (mapped.get("well") or "").strip():
                records.append(
                    _enrich_record(
                        mapped,
                        qc_candidates=qc_cands,
                        affinity_measurements=aff_meas,
                    )
                )

    if not records:
        raise ValueError("No valid wet-lab assay rows parsed from input.")

    qc_counts = {"PASS": 0, "WARN": 0, "FAIL": 0, "UNMEASURED": 0, "UNRECOGNIZED": 0}
    all_warnings: list[str] = []
    for r in records:
        qc_counts[r["qc_status"]] = qc_counts.get(r["qc_status"], 0) + 1
        for w in r.get("warnings") or []:
            tag = r.get("construct_id") or r.get("well") or "row"
            all_warnings.append(f"{tag}: {w}")

    return {
        "source_format": source_format,
        "record_count": len(records),
        "qc_counts": qc_counts,
        "warnings": all_warnings,
        "records": records,
    }


def _collect_row_metric_entries(rec: dict[str, Any], m_key: str) -> list[dict[str, Any]]:
    """Collect primary metric entry plus any auxiliary upper/lower bounds preserving exact operators (<= vs <, >= vs >)."""
    out: list[dict[str, Any]] = []
    am = (rec.get("affinity_metrics") or {}).get(m_key)
    seen_bounds: set[tuple[str, float]] = set()
    if am is not None:
        out.append(am)
        if am.get("censoring") in ("upper_bound", "lower_bound"):
            seen_bounds.add((str(am["censoring"]), float(am["value_nm"])))
        for aux in (*(am.get("auxiliary_bounds") or []), *(am.get("conflicting_bounds") or [])):
            sig = (str(aux["censoring"]), float(aux["value_nm"]))
            if sig not in seen_bounds:
                seen_bounds.add(sig)
                out.append(aux)

    for bound_type, op, sort_prefix, sort_tie in (
        ("upper_bound", "<", 0, -1),
        ("lower_bound", ">", 1, 1),
    ):
        b_val = rec.get(f"{m_key}_nm_{bound_type}")
        if b_val is None:
            continue
        bf = float(b_val)
        if any(bt == bound_type and abs(bv - bf) <= 1e-12 * max(abs(bf), 1.0) for bt, bv in seen_bounds):
            continue
        seen_bounds.add((bound_type, bf))
        out.append(
            _style_affinity_entry(
                {
                    "metric": m_key,
                    "metric_label": _METRIC_LABELS[m_key],
                    "value_nm": bf,
                    "raw_value": f"{op}{bf}",
                    "source_unit": "nM",
                    "censored": True,
                    "censoring": bound_type,
                    "operator": op,
                    "sort_key": [sort_prefix, bf, sort_tie],
                }
            )
        )
    return out


def _merge_construct_records(recs: list[dict[str, Any]]) -> dict[str, Any]:
    """Merge multiple assay rows (e.g. cross-plate SPR + cell assay) for the same construct_id safely.

    Never lets a later row silently drop an earlier row's metrics or wash out FAIL/UNRECOGNIZED to PASS:
      - Explicit QC precedence: FAIL > UNRECOGNIZED > WARN > PASS (conflict flagged only across explicit QC rows)
      - When no row carries explicit non-UNMEASURED QC, QC is freshly inferred from the MERGED metrics + conflict flags
        (so compatible rows like 5000 + >50 or 10 + <100 never emit false QC:MERGED_ROW_CONFLICT warnings!)
      - Same-metric point replicates aggregate via geometric mean; compatible bounds defer to point estimates;
        contradictory bounds flag conflict, prevent inferred PASS, and preserve both scalars and `source_records`.
    """
    if len(recs) == 1:
        return recs[0]

    cid = next((str(r.get("construct_id") or "").strip() for r in recs if r.get("construct_id")), "")
    first = recs[0]
    cid_label = cid or str(first.get("well") or "construct")
    warnings: list[str] = []
    alarms: list[str] = []
    for r in recs:
        for w in r.get("warnings") or []:
            if w not in warnings:
                warnings.append(w)
        for a in r.get("qc_alarms") or []:
            # Drop stale single-row INFERRED_QC:* alarms; they will be recomputed from merged metrics if needed
            if str(a).startswith("INFERRED_QC:"):
                continue
            if a not in alarms:
                alarms.append(a)

    # 1. Merge affinity metrics independently per physical quantity (preserving auxiliary single-row bounds!)
    merged_affinity_metrics: dict[str, dict[str, Any]] = {}
    metric_scalars: dict[str, float | None] = {}
    for m_key in _METRIC_PRIORITY:
        entries: list[dict[str, Any]] = []
        for r in recs:
            entries.extend(_collect_row_metric_entries(r, m_key))
        if not entries:
            metric_scalars[f"{m_key}_nm"] = None
            metric_scalars[f"{m_key}_nm_upper_bound"] = None
            metric_scalars[f"{m_key}_nm_lower_bound"] = None
            continue

        chosen, pt_v, ub_v, lb_v = _merge_metric_entries(
            m_key,
            entries,
            cid_label=cid_label,
            warnings=warnings,
            alarms=alarms,
        )
        merged_affinity_metrics[m_key] = chosen
        metric_scalars[f"{m_key}_nm"] = pt_v
        metric_scalars[f"{m_key}_nm_upper_bound"] = ub_v
        metric_scalars[f"{m_key}_nm_lower_bound"] = lb_v

    primary_affinity: dict[str, Any] | None = None
    for m_key in _METRIC_PRIORITY:
        if m_key in merged_affinity_metrics:
            primary_affinity = merged_affinity_metrics[m_key]
            break

    # 2. Merge biophysical scalars conservatively (lower Tm / Monomer / Expression is worse)
    def _merge_min_scalar(field: str, label_name: str) -> float | None:
        vals = [float(r[field]) for r in recs if r.get(field) is not None]
        if not vals:
            return None
        if len(set(vals)) > 1:
            warnings.append(
                f"Conflicting {label_name} values across merged rows for construct '{cid_label}'; "
                f"retained conservative minimum ({min(vals)})."
            )
        return min(vals)

    tm = _merge_min_scalar("tm_c", "Tm")
    mono = _merge_min_scalar("monomer_pct", "Monomer%")
    expr = _merge_min_scalar("expression_mg_l", "Expression")

    # 3. Resolve QC:
    #    - Explicit non-UNMEASURED rows take strict precedence across explicit rows;
    #    - In mixed merges (e.g. SEC plate explicit PASS + Biacore plate with NO QC & kd_nm=5000),
    #      also infer conservatively on un-waived metrics from un-QC'd rows & any cross-row metric conflicts,
    #      retaining the stricter status so an un-QC'd FAIL plate is NEVER washed out to green PASS!
    #    - When no row carries explicit non-UNMEASURED QC, re-infer uniformly from all merged metrics.
    explicit_recs = [
        r for r in recs if r.get("qc_status_source") in ("explicit", "unrecognized_explicit")
    ]
    explicit_non_unm = [r for r in explicit_recs if r.get("qc_status") != "UNMEASURED"]
    inferred_only = [r for r in recs if r.get("qc_status_source") == "inferred_from_metrics"]

    if explicit_non_unm:
        strictest_rec = max(
            explicit_non_unm,
            key=lambda r: _QC_SEVERITY.get(str(r.get("qc_status") or "UNMEASURED"), -1),
        )
        qc = str(strictest_rec.get("qc_status") or "UNMEASURED")
        qc_raw = strictest_rec.get("qc_status_raw")
        qc_source = str(strictest_rec.get("qc_status_source") or "explicit")
        exp_statuses = [str(r.get("qc_status") or "UNMEASURED") for r in explicit_non_unm]
        if len(set(exp_statuses)) > 1:
            warnings.append(
                f"Merged {len(recs)} rows for construct '{cid_label}' with conflicting explicit QC statuses "
                f"({', '.join(exp_statuses)}); retained strictest '{qc}'."
            )
            if "QC:MERGED_ROW_CONFLICT" not in alarms:
                alarms.append("QC:MERGED_ROW_CONFLICT")

        unqcd_tm = min((float(r["tm_c"]) for r in inferred_only if r.get("tm_c") is not None), default=None)
        unqcd_mono = min(
            (float(r["monomer_pct"]) for r in inferred_only if r.get("monomer_pct") is not None), default=None
        )
        unqcd_aff: dict[str, dict[str, Any]] = {}
        for m_key, m_info in merged_affinity_metrics.items():
            if m_info.get("conflict") or any(
                m_key in (r.get("affinity_metrics") or {})
                or r.get(f"{m_key}_nm_upper_bound") is not None
                or r.get(f"{m_key}_nm_lower_bound") is not None
                for r in inferred_only
            ):
                unqcd_aff[m_key] = m_info
        if unqcd_tm is not None or unqcd_mono is not None or unqcd_aff:
            unqcd_qc, _, unqcd_alarms = _infer_qc_from_metrics(
                tm=unqcd_tm,
                mono=unqcd_mono,
                affinity_metrics=unqcd_aff,
            )
            if _QC_SEVERITY.get(unqcd_qc, -1) > _QC_SEVERITY.get(qc, -1):
                qc = unqcd_qc
                qc_raw = None
                qc_source = "inferred_from_metrics"
                for a in unqcd_alarms:
                    if a not in alarms:
                        alarms.append(a)
    elif explicit_recs and not inferred_only:
        qc = "UNMEASURED"
        qc_raw = explicit_recs[0].get("qc_status_raw")
        qc_source = "explicit"
    else:
        qc_raw = None
        qc, qc_source, inf_alarms = _infer_qc_from_metrics(
            tm=tm,
            mono=mono,
            affinity_metrics=merged_affinity_metrics,
        )
        for a in inf_alarms:
            if a not in alarms:
                alarms.append(a)

    aff_col, aff_lbl, _, aff_style = _affinity_style_and_color(primary_affinity)
    tm_col, tm_lbl = _tm_color(tm)
    mono_col, mono_lbl = _monomer_color(mono)

    colors: dict[str, str] = {
        "qc": _qc_color(qc),
        "affinity": aff_col,
        "tm": tm_col,
        "monomer": mono_col,
    }
    labels: dict[str, str] = {
        "affinity": aff_lbl,
        "tm": tm_lbl,
        "monomer": mono_lbl,
    }
    for m_key, m_info in merged_affinity_metrics.items():
        colors[m_key] = str(m_info["color"])
        labels[m_key] = str(m_info["label"])

    plates = list(dict.fromkeys(str(r["plate"]) for r in recs if r.get("plate")))
    wells = list(dict.fromkeys(str(r["well"]) for r in recs if r.get("well")))

    return {
        "well": first.get("well"),
        "plate": first.get("plate"),
        "plates": plates,
        "wells": wells,
        "construct_id": cid,
        "kd_nm": metric_scalars["kd_nm"],
        "kd_nm_upper_bound": metric_scalars["kd_nm_upper_bound"],
        "kd_nm_lower_bound": metric_scalars["kd_nm_lower_bound"],
        "ki_nm": metric_scalars["ki_nm"],
        "ki_nm_upper_bound": metric_scalars["ki_nm_upper_bound"],
        "ki_nm_lower_bound": metric_scalars["ki_nm_lower_bound"],
        "ic50_nm": metric_scalars["ic50_nm"],
        "ic50_nm_upper_bound": metric_scalars["ic50_nm_upper_bound"],
        "ic50_nm_lower_bound": metric_scalars["ic50_nm_lower_bound"],
        "ec50_nm": metric_scalars["ec50_nm"],
        "ec50_nm_upper_bound": metric_scalars["ec50_nm_upper_bound"],
        "ec50_nm_lower_bound": metric_scalars["ec50_nm_lower_bound"],
        "xc50_nm": metric_scalars["xc50_nm"],
        "xc50_nm_upper_bound": metric_scalars["xc50_nm_upper_bound"],
        "xc50_nm_lower_bound": metric_scalars["xc50_nm_lower_bound"],
        "affinity_metrics": merged_affinity_metrics,
        "primary_affinity": primary_affinity,
        "tm_c": tm,
        "monomer_pct": mono,
        "expression_mg_l": expr,
        "qc_status": qc,
        "qc_status_raw": qc_raw,
        "qc_status_source": qc_source,
        "qc_alarms": alarms,
        "warnings": warnings,
        "colors": colors,
        "labels": labels,
        "styles": {
            "affinity": aff_style,
        },
        "merged_row_count": len(recs),
        "source_records": recs,
    }


def map_wetlab_to_sequences(
    assay_parsed: dict[str, Any],
    sequence_ids: list[str],
    plate_map: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Join parsed wet-lab records onto MSA sequence IDs / phylogram taxa with plate-aware (plate, well) integrity.

    Never collapses duplicate wells across different plates (e.g. `P1:A1` vs `P2:A1`); merges multi-row / cross-plate
    records for the same `construct_id` using strictest QC precedence without silently dropping metrics.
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

    by_norm_groups: dict[str, list[dict[str, Any]]] = {}
    exact_to_norm: dict[str, str] = {}
    by_plate_well: dict[tuple[str, str], dict[str, Any]] = {}
    bare_well_records: dict[str, list[dict[str, Any]]] = {}
    grouped_record_ids: set[int] = set()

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
            nk = _norm_id_key(cid)
            by_norm_groups.setdefault(nk, []).append(rec)
            exact_to_norm[cid] = nk
            grouped_record_ids.add(id(rec))

    merged_by_norm: dict[str, dict[str, Any]] = {}
    merged_construct_ids: list[str] = []
    merge_warnings: list[str] = []
    for nk, grp in by_norm_groups.items():
        merged = _merge_construct_records(grp)
        merged_by_norm[nk] = merged
        if len(grp) > 1:
            mcid = merged.get("construct_id") or nk
            merged_construct_ids.append(mcid)
            for w in merged.get("warnings") or []:
                pref = f"{mcid}: {w}"
                if pref not in merge_warnings:
                    merge_warnings.append(pref)

    by_exact: dict[str, dict[str, Any]] = {cid: merged_by_norm[nk] for cid, nk in exact_to_norm.items()}
    ambiguous_wells = sorted(w for w, recs in bare_well_records.items() if len(recs) > 1)

    matched: dict[str, dict[str, Any]] = {}
    reverse_merged_records: list[dict[str, Any]] = []
    for sid in sequence_ids:
        hit = by_exact.get(sid)
        if hit is None:
            hit = merged_by_norm.get(_norm_id_key(sid))
        if hit is None:
            base_id = sid.split("|", 1)[0]
            hit = by_exact.get(base_id) or merged_by_norm.get(_norm_id_key(base_id))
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
            if candidates:
                hit = _merge_construct_records(candidates)
                reverse_merged_records.append(hit)
                for cand in candidates:
                    grouped_record_ids.add(id(cand))
                if len(candidates) > 1 and sid not in merged_construct_ids:
                    merged_construct_ids.append(sid)
        if hit is not None:
            matched[sid] = hit

    # Compute construct-level qc_counts strictly after multi-row / cross-plate merging
    qc_counts = {"PASS": 0, "WARN": 0, "FAIL": 0, "UNMEASURED": 0, "UNRECOGNIZED": 0}
    construct_level_records: list[dict[str, Any]] = [
        *merged_by_norm.values(),
        *reverse_merged_records,
        *(r for r in records if id(r) not in grouped_record_ids),
    ]
    for r in construct_level_records:
        st = str(r.get("qc_status") or "UNMEASURED")
        qc_counts[st] = qc_counts.get(st, 0) + 1

    all_warnings = list(dict.fromkeys([*(assay_parsed.get("warnings") or []), *merge_warnings]))

    return {
        "source_format": assay_parsed.get("source_format", "unknown"),
        "total_assay_records": len(records),
        "total_sequences": len(sequence_ids),
        "matched_count": len(matched),
        "ambiguous_wells": ambiguous_wells,
        "merged_construct_ids": sorted(merged_construct_ids),
        "qc_counts": qc_counts,
        "warnings": all_warnings,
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
