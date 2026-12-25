"""Clean-room read-only SnapGene `.dna` binary TLV packet importer (MIT).

Compliance & Security:
  - 100% pure-Python MIT TLV parser (zero third-party `snapgene-reader` / GPL-3.0 `html2text` transitive dependency).
  - Rejects XML DTD / Entity-expansion payloads (`<!DOCTYPE`, `<!ENTITY`) prior to XML parsing (blocks XXE & Billion Laughs).
  - Enforces strict ASCII DNA validation (rejects corrupted non-ACGTN bytes instead of silently dropping them).
  - Extracts feature `strand` (+/-) and multi-segment ranges cleanly; internal storage remains open GenBank/JSON.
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
    cookie_data = raw[5 : 5 + cookie_len]
    if b"SnapGene" not in cookie_data:
        raise ValueError("Invalid SnapGene .dna header: missing SnapGene signature.")
    offset = 5 + cookie_len

    dna_seq = ""
    is_circular = True
    features: list[dict[str, Any]] = []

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
            root = _safe_xml_frombytes(body)
            for feat in root.findall(".//Feature"):
                name = feat.attrib.get("name", "Feature")
                ftype = feat.attrib.get("type", "misc_feature")
                direction = feat.attrib.get("directionality", "1")
                strand = "-" if direction == "2" else "+"
                segs = feat.findall("Segment")
                starts: list[int] = []
                ends: list[int] = []
                col = "#0284C7"
                for seg in segs:
                    rng = seg.attrib.get("range", "")
                    if seg.attrib.get("color") and _HEX_COLOR_RE.match(seg.attrib["color"]):
                        col = seg.attrib["color"]
                    parts = rng.split("-")
                    if len(parts) == 2 and parts[0].isdigit() and parts[1].isdigit():
                        starts.append(int(parts[0]))
                        ends.append(int(parts[1]))
                features.append(
                    {
                        "label": name,
                        "type": ftype,
                        "start": min(starts) if starts else 1,
                        "end": max(ends) if ends else 1,
                        "strand": strand,
                        "segments": list(zip(starts, ends, strict=True)),
                        "color": col,
                    }
                )
        elif pkt_type == 6:
            root = _safe_xml_frombytes(body)
            desc = root.findtext(".//Description")
            if desc and desc.strip():
                notes_name = desc.strip()[:40]

    if not dna_seq:
        raise ValueError("SnapGene .dna file contained no DNA sequence packet (type 0).")

    return {
        "source_format": "snapgene_dna_readonly",
        "backend": "clean_room_tlv_reader_mit",
        "name": notes_name,
        "sequence": dna_seq,
        "length_bp": len(dna_seq),
        "is_circular": is_circular,
        "features": features,
    }
