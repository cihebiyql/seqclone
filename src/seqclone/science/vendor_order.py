"""Dry-to-Wet Synthesis Complexity Pre-Screen, Official Twist/IDT OAuth API Adapter & 96/384-Well Plate Order Generator.

Compliance & Security:
  - Neutralizes Excel/CSV formula injection (`=`, `+`, `-`, `@`, `\t`, `\r`) on all exported order CSV cells.
  - Strict plating mode (`strict=True`) rejects `orf_verified=False` and `NOT_ACCEPTED_RISK` constructs instead of silently plating broken DNA!
  - Official Twist Bioscience / IDT API calls use production endpoints (configurable), require user-provided OAuth token
    at runtime (never stored on disk), and are hard-blocked whenever `SEQCLONE_OFFLINE=1`.
"""

from __future__ import annotations

import csv
import io
import os
import re
from typing import Any, Literal

import httpx

from seqclone.science.primers import clean_dna, gc_content_pct, max_homopolymer_run

_CSV_FORMULA_PREFIXES = ("=", "+", "-", "@", "\t", "\r")
_SAFE_ORDER_ID_RE = re.compile(r"[^A-Za-z0-9_.-]+")


def sanitize_csv_cell(value: str) -> str:
    """Neutralize spreadsheet formula injection when researchers open exported order CSVs in Excel."""
    s = str(value)
    if s.startswith(_CSV_FORMULA_PREFIXES):
        return "'" + s
    return s


def sanitize_order_name(raw_name: str, fallback: str = "Construct") -> str:
    """Produce a vendor-safe, formula-injection-free construct identifier."""
    cleaned = _SAFE_ORDER_ID_RE.sub("_", str(raw_name).strip()).strip("._-")
    if not cleaned or cleaned[0] in _CSV_FORMULA_PREFIXES:
        cleaned = f"{fallback}_{cleaned}" if cleaned else fallback
    return cleaned[:48]


def local_complexity_screen(dna_seq: str) -> dict[str, Any]:
    """Open-source deterministic synthesis complexity pre-screen (GC, 1-bp-step 50bp GC window, homopolymers, 1-bp-step 15-mer repeats)."""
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
    if n >= win:
        # Exact 1-bp step single pass
        w_gcs = [gc_content_pct(s[i : i + win]) for i in range(0, n - win + 1)]
        max_w, min_w = max(w_gcs), min(w_gcs)
        if max_w > 78.0 or min_w < 20.0:
            flags.append(f"Extreme 50 bp GC window ({min_w:.0f}%–{max_w:.0f}%)")
            score += 2

    if homo >= 8:
        flags.append(f"Severe homopolymer run ({homo} nt >= 8)")
        score += 3
    elif homo >= 6:
        flags.append(f"Moderate homopolymer run ({homo} nt >= 6)")
        score += 1

    # Exact 1-bp step 15-mer direct repeat scan (catches non-frame-aligned tandem repeats too!)
    seen_15: dict[str, int] = {}
    repeats = 0
    for i in range(0, max(0, n - 14)):
        kmer = s[i : i + 15]
        prev = seen_15.get(kmer)
        if prev is not None and i - prev >= 15:
            repeats += 1
        elif prev is None:
            seen_15[kmer] = i
    if repeats >= 3:
        flags.append(f"Direct 15-mer repeats detected ({repeats} non-overlapping hits)")
        score += 2

    tier = "STANDARD" if score <= 1 else ("COMPLEX" if score <= 3 else "NOT_ACCEPTED_RISK")
    return {
        "tier": tier,
        "risk_points": score,
        "length_bp": n,
        "gc_pct": gc,
        "max_homopolymer": homo,
        "repeat_15mer_hits": repeats,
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
    well_idx = 0

    for idx, cons in enumerate(constructs, start=1):
        seq = clean_dna(cons.get("order_fragment_dna") or cons.get("cds_dna") or "")
        screen = local_complexity_screen(seq)
        orf_ok = bool(cons.get("orf_verified", True))
        if strict and (not orf_ok or screen["tier"] == "NOT_ACCEPTED_RISK"):
            rejected.append(
                {
                    "construct_id": cons["id"],
                    "orf_verified": orf_ok,
                    "complexity_tier": screen["tier"],
                    "reason": "ORF/restriction verification failed" if not orf_ok else "Synthesis complexity NOT_ACCEPTED_RISK",
                }
            )
            continue

        tier_counts[screen["tier"]] += 1
        plate_idx = well_idx // plate_format + 1
        well_id = well_order[well_idx % plate_format]
        well_idx += 1
        safe_id = sanitize_order_name(cons["id"], fallback=f"C{idx:03d}")
        wells.append(
            {
                "plate": f"{plate_name}_{plate_idx}" if len(constructs) > plate_format else plate_name,
                "well": well_id,
                "row": well_id[0],
                "col": int(well_id[1:]),
                "construct_id": safe_id,
                "raw_id": cons["id"],
                "sequence_bp": len(seq),
                "sequence": seq,
                "protein_sequence": cons.get("protein_sequence", ""),
                "orf_verified": orf_ok,
                "complexity": screen,
                "vector_name": vector_name,
            }
        )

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
                    w["sequence_bp"],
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
                    w["sequence_bp"],
                ]
            )

    return {
        "vendor": vendor,
        "plate_format": plate_format,
        "plate_name": plate_name,
        "strict_mode": strict,
        "total_constructs": len(wells),
        "rejected_count": len(rejected),
        "rejected": rejected,
        "tier_counts": tier_counts,
        "wells": wells,
        "order_csv": buf.getvalue(),
        "assaylink_plate_map": {
            "schema": "seqclone_plate_map_v1",
            "plate_format": plate_format,
            "plate_name": plate_name,
            "wells": {
                w["well"]: {
                    "construct_id": w["construct_id"],
                    "protein_sequence": w["protein_sequence"],
                    "cds_bp": w["sequence_bp"],
                    "complexity_tier": w["complexity"]["tier"],
                }
                for w in wells
            },
        },
    }


def check_vendor_api_complexity(
    vendor: Literal["twist", "idt"],
    constructs: list[dict[str, str]],
    oauth_token: str | None = None,
    api_base_url: str | None = None,
    dry_run: bool = True,
) -> dict[str, Any]:
    """Community adapter for Twist Bioscience / IDT official complexity APIs using strictly user-supplied OAuth token.

    Hard-blocked whenever `SEQCLONE_OFFLINE=1`. Never stores tokens on disk.
    """
    payload = (
        {
            "endpoint": api_base_url or "https://twist-api.twistbioscience.com/v1/users/me/constructs/",
            "items": [
                {"name": sanitize_order_name(c["id"]), "sequences": clean_dna(c["sequence"]), "type": "NON_CLONAL_GENE"}
                for c in constructs
            ],
        }
        if vendor == "twist"
        else {
            "endpoint": api_base_url or "https://www.idtdna.com/Restapi/v1/Complexities/ScreenGBlockSequences",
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
