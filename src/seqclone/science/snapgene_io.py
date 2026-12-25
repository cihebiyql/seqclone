"""Clean-room read-only SnapGene `.dna` binary TLV packet importer (MIT).

Compliance & Security:
  - 100% pure-Python MIT TLV parser (zero third-party `snapgene-reader` / GPL-3.0 `html2text` transitive dependency).
  - Rejects XML DTD / Entity-expansion payloads (`<!DOCTYPE`, `<!ENTITY`) prior to XML parsing (blocks XXE & Billion Laughs).
  - Enforces strict ASCII IUPAC DNA validation and rejects trailing truncated TLV bytes.
  - Preserves feature strand (`+`, `-`, `+/-`, `none`, `unknown`), ordered multi-segment circular coordinates, and bounds checks.
"""

from __future__ import annotations

import re
import struct
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

_XML_DANGER_RE = re.compile(rb"<!(?:DOCTYPE|ENTITY)\b", flags=re.IGNORECASE)
_VALID_DNA_RE = re.compile(r"^[ACGTN]+$")
_HEX_COLOR_RE = re.compile(r"^#(?:[0-9a-fA-F]{3}|[0-9a-fA-F]{6}|[0-9a-fA-F]{8})$")
_DIRECTIONALITY_MAP = {"0": "none", "1": "+", "2": "-", "3": "+/-"}


def _safe_xml_frombytes(xml_bytes: bytes) -> ET.Element:
    if _XML_DANGER_RE.search(xml_bytes):
        raise ValueError("Rejected SnapGene XML packet containing unsafe DOCTYPE/ENTITY declaration.")
    return ET.fromstring(xml_bytes.decode("utf-8", errors="strict"))


def read_snapgene_dna(path_or_bytes: str | Path | bytes) -> dict[str, Any]:
    """Read a SnapGene `.dna` binary (read-only import) into open sequence + features JSON via clean-room MIT TLV parser."""
    if isinstance(path_or_bytes, (bytes, bytearray)):
        raw = bytes(path_or_bytes)
        notes_name = "Imported_SnapGene"
    else:
        src_path = Path(path_or_bytes)
        raw = src_path.read_bytes()
        notes_name = src_path.stem or "Imported_SnapGene"

    if len(raw) < 19:
        raise ValueError("File too small to be a valid SnapGene .dna binary.")

    if raw[0] != 9:
        raise ValueError("Invalid SnapGene .dna header: missing initial cookie packet (type 9).")
    cookie_len = struct.unpack(">I", raw[1:5])[0]
    if 5 + cookie_len > len(raw):
        raise ValueError("Truncated SnapGene .dna cookie packet.")
    cookie_data = raw[5 : 5 + cookie_len]
    if b"SnapGene" not in cookie_data:
        raise ValueError("Invalid SnapGene .dna header: missing SnapGene signature.")
    offset = 5 + cookie_len

    dna_seq = ""
    is_circular = True
    raw_feature_packets: list[bytes] = []

    while offset + 5 <= len(raw):
        pkt_type = raw[offset]
        pkt_len = struct.unpack(">I", raw[offset + 1 : offset + 5])[0]
        body_start = offset + 5
        body_end = body_start + pkt_len
        if body_end > len(raw):
            raise ValueError("Truncated SnapGene .dna packet encountered.")
        body = raw[body_start:body_end]
        offset = body_end

        if pkt_type == 0 and len(body) >= 1:
            flags = body[0]
            is_circular = bool(flags & 0x01)
            try:
                decoded = body[1:].decode("ascii", errors="strict").upper()
            except UnicodeDecodeError as exc:
                raise ValueError("Corrupted non-ASCII bytes found inside SnapGene DNA packet.") from exc
            if not _VALID_DNA_RE.match(decoded):
                raise ValueError("SnapGene DNA packet contains invalid non-ACGTN characters.")
            dna_seq = decoded
        elif pkt_type == 10:
            raw_feature_packets.append(body)
        elif pkt_type == 6:
            root = _safe_xml_frombytes(body)
            desc = root.findtext(".//Description")
            if desc and desc.strip():
                notes_name = desc.strip()[:40]

    if offset != len(raw):
        raise ValueError(f"Trailing truncated TLV header ({len(raw) - offset} leftover byte(s)) in SnapGene .dna file.")

    if not dna_seq:
        raise ValueError("SnapGene .dna file contained no DNA sequence packet (type 0).")

    seq_len = len(dna_seq)
    features: list[dict[str, Any]] = []
    for body in raw_feature_packets:
        root = _safe_xml_frombytes(body)
        for feat in root.findall(".//Feature"):
            name = feat.attrib.get("name", "Feature")
            ftype = feat.attrib.get("type", "misc_feature")
            direction = feat.attrib.get("directionality", "")
            strand = _DIRECTIONALITY_MAP.get(direction, "unknown")
            segs = feat.findall("Segment")
            ordered_segments: list[tuple[int, int]] = []
            col = "#0B6BCB"
            for seg in segs:
                rng = (seg.attrib.get("range") or "").strip()
                if seg.attrib.get("color") and _HEX_COLOR_RE.match(seg.attrib["color"]):
                    col = seg.attrib["color"]
                parts = rng.split("-")
                if len(parts) != 2 or not parts[0].isdigit() or not parts[1].isdigit():
                    raise ValueError(f"Malformed SnapGene feature segment range '{rng}' on feature '{name}'.")
                s_i, e_i = int(parts[0]), int(parts[1])
                if not (1 <= s_i <= seq_len and 1 <= e_i <= seq_len):
                    raise ValueError(
                        f"SnapGene feature '{name}' coordinate {s_i}-{e_i} out of sequence bounds 1..{seq_len}."
                    )
                ordered_segments.append((s_i, e_i))
            if not ordered_segments:
                raise ValueError(f"SnapGene feature '{name}' contains no valid coordinate segments.")
            # Preserve true circular segment order (never destroy origin-wrapping coordinates with min/max!)
            first_start = ordered_segments[0][0]
            last_end = ordered_segments[-1][1]
            wraps_origin = first_start > last_end or any(s > e for s, e in ordered_segments)
            features.append(
                {
                    "label": name,
                    "type": ftype,
                    "start": first_start,
                    "end": last_end,
                    "wraps_origin": wraps_origin,
                    "strand": strand,
                    "segments": ordered_segments,
                    "color": col,
                }
            )

    return {
        "source_format": "snapgene_dna_readonly",
        "backend": "clean_room_tlv_reader_mit",
        "name": notes_name,
        "sequence": dna_seq,
        "length_bp": seq_len,
        "is_circular": is_circular,
        "features": features,
    }
