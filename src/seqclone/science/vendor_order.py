"""Dry-to-Wet Synthesis Complexity Pre-Screen, Official Twist/IDT OAuth API Adapter & 96/384-Well Plate Order Generator.

Compliance & Security:
  - Neutralizes Excel/CSV formula injection (`=`, `+`, `-`, `@`, `\t`, `\r`) on all exported order CSV cells.
  - Strict plating mode (`strict=True`) requires explicit boolean `orf_verified is True` and rejects `NOT_ACCEPTED_RISK`
    constructs instead of silently plating unverified or broken DNA!
  - Multi-plate AssayLink/FigMOL plate maps preserve plate-qualified coordinates (zero `A1` overwrite across plates!).
  - Official Twist Bioscience / IDT API calls strictly allowlist HTTPS vendor hosts (blocks SSRF), require user-provided
    OAuth token at runtime (never stored on disk), and are hard-blocked whenever `SEQCLONE_OFFLINE=1`.
"""

from __future__ import annotations

import csv
import io
import os
import re
from typing import Any, Literal
from urllib.parse import urlparse

import httpx

from seqclone.science.primers import (
    clean_dna,
    estimate_hairpin_dg,
    gc_content_pct,
    max_homopolymer_run,
    reverse_complement,
)

_CSV_FORMULA_PREFIXES = ("=", "+", "-", "@", "\t", "\r")
_SAFE_ORDER_ID_RE = re.compile(r"[^A-Za-z0-9_.-]+")

_ALLOWED_VENDOR_HOSTS: dict[str, set[str]] = {
    "twist": {"twist-api.twistbioscience.com", "twist-api.twistbioscience-staging.com"},
    "idt": {"www.idtdna.com", "sg.idtdna.com", "eu.idtdna.com"},
}


def sanitize_csv_cell(value: str) -> str:
    """Neutralize spreadsheet formula injection when researchers open exported order CSVs in Excel."""
    s = str(value).replace("\r", " ").replace("\n", " ")
    if s.startswith(_CSV_FORMULA_PREFIXES):
        return "'" + s
    return s


def sanitize_order_name(raw_name: str, fallback: str = "Construct") -> str:
    """Produce a vendor-safe, formula-injection-free construct identifier."""
    cleaned = _SAFE_ORDER_ID_RE.sub("_", str(raw_name).strip()).strip("._-")
    if not cleaned or cleaned[0] in _CSV_FORMULA_PREFIXES:
        cleaned = f"{fallback}_{cleaned}" if cleaned else fallback
    return cleaned[:48].rstrip("._-") or fallback


def _count_non_overlapping_direct_repeats(seq: str, k: int = 15) -> int:
    """Count non-overlapping k-mer direct repeat hits without overlapping-window inflation."""
    n = len(seq)
    if n < 2 * k:
        return 0
    last_pos: dict[str, int] = {}
    hits = 0
    for i in range(0, n - k + 1):
        kmer = seq[i : i + k]
        prev = last_pos.get(kmer)
        if prev is not None:
            if i - prev >= k:
                hits += 1
                last_pos[kmer] = i
        else:
            last_pos[kmer] = i
    return hits


def _count_inverted_repeats(seq: str, k: int = 12) -> int:
    """Count distinct k-mer inverted repeat pairs (hairpin/palindromic synthesis hazards)."""
    n = len(seq)
    if n < 2 * k + 3:
        return 0
    seen: dict[str, int] = {}
    hits = 0
    for i in range(0, n - k + 1):
        kmer = seq[i : i + k]
        rc = reverse_complement(kmer)
        prev_rc = seen.get(rc)
        if prev_rc is not None and i - prev_rc >= k + 3:
            hits += 1
            seen[rc] = i
        elif kmer not in seen:
            seen[kmer] = i
    return hits


def local_complexity_screen(dna_seq: str) -> dict[str, Any]:
    """Open-source deterministic synthesis complexity pre-screen (GC, 50bp GC window, homopolymers, repeats & hairpins)."""
    s = clean_dna(dna_seq)
    n = len(s)
    gc = gc_content_pct(s)
    homo = max_homopolymer_run(s)
    flags: list[str] = []
    score = 0

    if n < 300:
        flags.append(f"Short fragment ({n} bp < 300 bp standard gene fragment tier)")
        score += 1
    elif n > 5000:
        flags.append(f"Very long fragment ({n} bp > 5,000 bp)")
        score += 2

    if gc < 25.0 or gc > 70.0:
        flags.append(f"Global GC% ({gc}%) outside 25–70% synthesis window")
        score += 3
    elif gc < 30.0 or gc > 65.0:
        flags.append(f"Global GC% ({gc}%) near edge of 30–65% optimal window")
        score += 1

    win = 50
    min_w = max_w = gc
    worst_hp_dg = 0.0
    if n >= win:
        w_gcs = [gc_content_pct(s[i : i + win]) for i in range(0, n - win + 1)]
        max_w, min_w = max(w_gcs), min(w_gcs)
        if max_w > 78.0 or min_w < 20.0:
            flags.append(f"Extreme 50 bp GC window ({min_w:.0f}%–{max_w:.0f}%)")
            score += 2
        worst_hp_dg = min(estimate_hairpin_dg(s[i : i + win]) for i in range(0, n - win + 1, 10))
    else:
        worst_hp_dg = estimate_hairpin_dg(s)

    if worst_hp_dg <= -10.0:
        flags.append(f"Strong local hairpin secondary structure (ΔG = {worst_hp_dg:.1f} kcal/mol)")
        score += 2
    elif worst_hp_dg <= -8.0:
        flags.append(f"Moderate local hairpin secondary structure (ΔG = {worst_hp_dg:.1f} kcal/mol)")
        score += 1

    if homo >= 8:
        flags.append(f"Severe homopolymer run ({homo} nt >= 8)")
        score += 3
    elif homo >= 6:
        flags.append(f"Moderate homopolymer run ({homo} nt >= 6)")
        score += 1

    repeats = _count_non_overlapping_direct_repeats(s, k=15)
    if repeats >= 3:
        flags.append(f"Direct 15-mer repeats detected ({repeats} non-overlapping hits)")
        score += 2

    inv_repeats = _count_inverted_repeats(s, k=12)
    if inv_repeats >= 2:
        flags.append(f"Inverted 12-mer repeats detected ({inv_repeats} pairs)")
        score += 2

    tier = "STANDARD" if score <= 1 else ("COMPLEX" if score <= 3 else "NOT_ACCEPTED_RISK")
    return {
        "tier": tier,
        "risk_points": score,
        "length_bp": n,
        "gc_pct": gc,
        "window50_gc_min": round(min_w, 1),
        "window50_gc_max": round(max_w, 1),
        "worst_local_hairpin_dg": round(worst_hp_dg, 2),
        "max_homopolymer": homo,
        "repeat_15mer_hits": repeats,
        "inverted_12mer_hits": inv_repeats,
        "flags": flags,
        "source": "seqclone_open_heuristic",
    }


def build_plate_order(
    constructs: list[dict[str, Any]],
    plate_format: Literal[96, 384] = 96,
    fill_order: Literal["row", "col"] = "row",
    vendor: Literal["twist", "idt"] = "twist",
    plate_name: str = "Plate_01",
    vector_name: str = "pET-28a(+)",
    strict: bool = True,
) -> dict[str, Any]:
    """Assign 96/384-well plate coordinates, enforce strict ORF/complexity gating, and emit formula-safe Twist/IDT CSV."""
    if plate_format not in (96, 384):
        raise ValueError(f"Unsupported plate_format {plate_format!r}. Must be 96 or 384.")
    if fill_order not in ("row", "col"):
        raise ValueError(f"Unsupported fill_order {fill_order!r}. Must be 'row' or 'col'.")
    if vendor not in ("twist", "idt"):
        raise ValueError(f"Unsupported vendor {vendor!r}. Must be 'twist' or 'idt'.")
    if not isinstance(constructs, list):
        raise ValueError("constructs must be a list of construct records.")

    rows = list("ABCDEFGH") if plate_format == 96 else list("ABCDEFGHIJKLMNOP")
    cols = list(range(1, 13)) if plate_format == 96 else list(range(1, 25))
    well_order = (
        [f"{r}{c}" for r in rows for c in cols]
        if fill_order == "row"
        else [f"{r}{c}" for c in cols for r in rows]
    )

    wells: list[dict[str, Any]] = []
    rejected: list[dict[str, Any]] = []
    tier_counts = {"STANDARD": 0, "COMPLEX": 0, "NOT_ACCEPTED_RISK": 0}
    seen_safe_ids: dict[str, str] = {}
    well_idx = 0

    for idx, cons in enumerate(constructs, start=1):
        raw_id = str(cons.get("id") or f"Construct_{idx:03d}")
        seq = clean_dna(cons.get("order_fragment_dna") or cons.get("cds_dna") or "")
        cds_dna_raw = cons.get("cds_dna")
        cds_bp = int(cons["cds_bp"]) if isinstance(cons.get("cds_bp"), int) else (len(clean_dna(cds_dna_raw)) if cds_dna_raw else len(seq))
        screen = local_complexity_screen(seq)

        # Strict boolean verification: missing `orf_verified`, string `"false"`, or failed synthesis_qc MUST fail strict mode!
        raw_orf = cons.get("orf_verified", None)
        orf_ok = isinstance(raw_orf, bool) and raw_orf is True
        synth_flag = cons.get("synthesis_qc_passed", True)
        synth_ok = isinstance(synth_flag, bool) and synth_flag is True
        if strict and (not orf_ok or not synth_ok or screen["tier"] == "NOT_ACCEPTED_RISK"):
            if not isinstance(raw_orf, bool):
                reason = "Missing or non-boolean orf_verified metadata (strict mode requires verified boolean True)"
            elif not orf_ok:
                reason = "ORF/restriction verification failed"
            elif not synth_ok:
                reason = "Synthesis hazard QC failed (extreme GC/hairpin/homopolymer)"
            else:
                reason = "Synthesis complexity NOT_ACCEPTED_RISK"
            rejected.append(
                {
                    "construct_id": raw_id,
                    "orf_verified": orf_ok,
                    "synthesis_qc_passed": synth_ok,
                    "complexity_tier": screen["tier"],
                    "reason": reason,
                }
            )
            continue

        safe_id = sanitize_order_name(raw_id, fallback=f"C{idx:03d}")
        if safe_id in seen_safe_ids:
            raise ValueError(
                f"Sanitized construct ID collision: '{raw_id}' and '{seen_safe_ids[safe_id]}' both map to '{safe_id}'. "
                "Disambiguate construct identifiers before plating."
            )
        seen_safe_ids[safe_id] = raw_id

        tier_counts[screen["tier"]] += 1
        plate_idx = well_idx // plate_format + 1
        well_id = well_order[well_idx % plate_format]
        well_idx += 1

        raw_primers = cons.get("primers")
        primers_obj: dict[str, Any] = raw_primers if isinstance(raw_primers, dict) else {}
        raw_fwd = primers_obj.get("forward")
        raw_rev = primers_obj.get("reverse")
        fwd_p: dict[str, Any] = raw_fwd if isinstance(raw_fwd, dict) else {}
        rev_p: dict[str, Any] = raw_rev if isinstance(raw_rev, dict) else {}

        wells.append(
            {
                "plate_index": plate_idx,
                "plate": plate_name,  # Rewritten with suffix below only when >1 plate is actually produced
                "well": well_id,
                "row": well_id[0],
                "col": int(well_id[1:]),
                "construct_id": safe_id,
                "raw_id": raw_id,
                "cds_bp": cds_bp,
                "sequence_bp": len(seq),
                "order_fragment_bp": len(seq),
                "sequence": seq,
                "protein_sequence": str(cons.get("protein_sequence", "")),
                "host": str(cons.get("host", "")),
                "cai_score": cons.get("cai_score"),
                "gc_pct": screen["gc_pct"],
                "orf_verified": orf_ok,
                "complexity": screen,
                "vector_name": vector_name,
                "primer_fwd": str(fwd_p.get("full_sequence", "")),
                "primer_rev": str(rev_p.get("full_sequence", "")),
                "primer_fwd_tm_c": fwd_p.get("annealing_tm_c"),
                "primer_rev_tm_c": rev_p.get("annealing_tm_c"),
            }
        )

    num_plates = (len(wells) + plate_format - 1) // plate_format if wells else 0
    if num_plates > 1:
        for w in wells:
            w["plate"] = f"{plate_name}_P{w['plate_index']:02d}"

    plate_names = list(dict.fromkeys(w["plate"] for w in wells)) if wells else [plate_name]

    buf = io.StringIO()
    cw = csv.writer(buf, lineterminator="\n")
    if vendor == "twist":
        cw.writerow(["Name", "Sequence", "Plate", "Well", "Vector", "Complexity_PreCheck", "Length_bp"])
        for w in wells:
            cw.writerow(
                [
                    sanitize_csv_cell(w["construct_id"]),
                    w["sequence"],
                    sanitize_csv_cell(w["plate"]),
                    w["well"],
                    sanitize_csv_cell(w["vector_name"]),
                    w["complexity"]["tier"],
                    w["order_fragment_bp"],
                ]
            )
    else:
        cw.writerow(["Well Position", "Name", "Sequence", "Plate", "Complexity_PreCheck", "Length_bp"])
        for w in wells:
            cw.writerow(
                [
                    w["well"],
                    sanitize_csv_cell(w["construct_id"]),
                    w["sequence"],
                    sanitize_csv_cell(w["plate"]),
                    w["complexity"]["tier"],
                    w["order_fragment_bp"],
                ]
            )

    # Collision-free multi-plate AssayLink & FigMOL plate map
    plates_nested: dict[str, dict[str, Any]] = {pn: {} for pn in plate_names}
    wells_flat: dict[str, Any] = {}
    for w in wells:
        entry = {
            "plate": w["plate"],
            "well": w["well"],
            "construct_id": w["construct_id"],
            "raw_id": w["raw_id"],
            "protein_sequence": w["protein_sequence"],
            "cds_bp": w["cds_bp"],
            "order_fragment_bp": w["order_fragment_bp"],
            "vector_name": w["vector_name"],
            "host": w["host"],
            "cai_score": w["cai_score"],
            "gc_pct": w["gc_pct"],
            "orf_verified": w["orf_verified"],
            "complexity_tier": w["complexity"]["tier"],
            "primer_fwd": w["primer_fwd"],
            "primer_rev": w["primer_rev"],
        }
        plates_nested[w["plate"]][w["well"]] = entry
        # Single plate keeps bare well key (`A1`) for v1 AssayLink consumers; multi-plate uses `Plate_P01:A1` (zero overwrite!)
        flat_key = w["well"] if num_plates <= 1 else f"{w['plate']}:{w['well']}"
        wells_flat[flat_key] = entry

    return {
        "vendor": vendor,
        "plate_format": plate_format,
        "fill_order": fill_order,
        "plate_name": plate_name,
        "plate_names": plate_names,
        "num_plates": num_plates,
        "strict_mode": strict,
        "total_constructs": len(wells),
        "rejected_count": len(rejected),
        "rejected": rejected,
        "tier_counts": tier_counts,
        "wells": wells,
        "order_csv": buf.getvalue(),
        "assaylink_plate_map": {
            "schema": "seqclone_plate_map_v2",
            "plate_format": plate_format,
            "fill_order": fill_order,
            "plate_name": plate_name,
            "num_plates": num_plates,
            "vector_name": vector_name,
            "plates": plates_nested,
            "wells": wells_flat,
        },
    }


def _validate_vendor_endpoint(vendor: Literal["twist", "idt"], api_base_url: str | None) -> str:
    default_url = (
        "https://twist-api.twistbioscience.com/v1/users/me/constructs/"
        if vendor == "twist"
        else "https://www.idtdna.com/Restapi/v1/Complexities/ScreenGBlockSequences"
    )
    if not api_base_url:
        return default_url
    parsed = urlparse(api_base_url.strip())
    if parsed.scheme != "https" or (parsed.hostname or "").lower() not in _ALLOWED_VENDOR_HOSTS[vendor]:
        raise ValueError(
            f"Refused non-allowlisted vendor API URL '{api_base_url}'. "
            f"Allowed HTTPS hosts for {vendor}: {sorted(_ALLOWED_VENDOR_HOSTS[vendor])}"
        )
    return api_base_url.strip()


def check_vendor_api_complexity(
    vendor: Literal["twist", "idt"],
    constructs: list[dict[str, str]],
    oauth_token: str | None = None,
    api_base_url: str | None = None,
    dry_run: bool = True,
) -> dict[str, Any]:
    """Community adapter for Twist Bioscience / IDT official complexity APIs using strictly user-supplied OAuth token.

    Hard-blocked whenever `SEQCLONE_OFFLINE=1`. Allowlists official HTTPS vendor hosts only. Never stores tokens on disk.
    """
    if vendor not in ("twist", "idt"):
        raise ValueError(f"Unsupported vendor '{vendor}'. Must be 'twist' or 'idt'.")
    endpoint = _validate_vendor_endpoint(vendor, api_base_url)

    payload = (
        {
            "endpoint": endpoint,
            "items": [
                {"name": sanitize_order_name(c["id"]), "sequences": clean_dna(c["sequence"]), "type": "NON_CLONAL_GENE"}
                for c in constructs
            ],
        }
        if vendor == "twist"
        else {
            "endpoint": endpoint,
            "items": [{"Name": sanitize_order_name(c["id"]), "Sequence": clean_dna(c["sequence"])} for c in constructs],
        }
    )

    if dry_run:
        return {
            "mode": "dry_run",
            "adapter_notice": "Unverified community adapter — inspect payload against your Twist/IDT developer account.",
            "vendor": vendor,
            "endpoint": payload["endpoint"],
            "item_count": len(payload["items"]),
            "request_preview": payload["items"][:5],
            "local_precheck": [
                {"id": c["id"], **local_complexity_screen(c["sequence"])} for c in constructs
            ],
        }

    if os.environ.get("SEQCLONE_OFFLINE", "").strip().lower() in ("1", "true", "yes"):
        raise PermissionError("SEQCLONE_OFFLINE=1 is active: outbound Twist/IDT API calls are strictly blocked.")
    if not oauth_token or not oauth_token.strip():
        raise ValueError("Live vendor API check requires a user-supplied OAuth Bearer token.")

    headers = {
        "Authorization": f"Bearer {oauth_token.strip()}",
        "Content-Type": "application/json",
        "Accept": "application/json",
    }
    resp = httpx.post(payload["endpoint"], json=payload["items"], headers=headers, timeout=30.0)
    resp.raise_for_status()
    return {
        "mode": "live_oauth",
        "vendor": vendor,
        "endpoint": payload["endpoint"],
        "status_code": resp.status_code,
        "response": resp.json(),
    }
