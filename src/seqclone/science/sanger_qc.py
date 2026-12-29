"""Clean-room MIT Sanger Sequencing Clone Verification Engine (ABIF .ab1 + FASTA/FASTQ, Zero GPL).

Wet-lab closing loop for 96/384-well plasmid cloning QC:
  - Pure-Python ABIF `.ab1` binary parser (Applied Biosystems public specification; zero third-party GPL deps)
    extracting basecalls (`PBAS`), Phred qualities (`PCON`), and sample name (`SMPL`) with strict bounds guards
  - FASTA, FASTQ (Phred+33), and JSON read ingestion + Mott low-quality 5'/3' end trimming
  - Automatic forward / reverse-complement strand orientation + fast-path / banded semi-global alignment
  - Dual-read (Fwd + Rev) Phred-weighted consensus assembly across full target ORFs
  - Exact molecular QC classification:
      PASS_EXACT | SILENT_MUTATION | MISSENSE_MUTATION | FRAMESHIFT_OR_NONSENSE | INCOMPLETE_COVERAGE
  - Automatic antibody IMGT region annotation on missense/nonsense mutations (e.g. `CDR3 p.G102D (IMGT 110)`)
  - Per-construct best-colony cherry-pick recommendation + publication 96/384-well vector SVG verification heatmap
"""

from __future__ import annotations

import csv
import io
import json
import re
import struct
from typing import Any, Literal
from xml.sax.saxutils import escape

from seqclone.science.antibody import number_antibody_sequence
from seqclone.science.cloning import CODON_TO_AA, translate_dna
from seqclone.science.primers import clean_dna, reverse_complement
from seqclone.science.vendor_order import sanitize_csv_cell

MAX_AB1_BYTES = 20 * 1024 * 1024
MAX_SANGER_READS = 1536
MAX_SANGER_READ_BP = 5000
MAX_EXPECTED_CONSTRUCTS = 768
MAX_REFERENCE_ORF_BP = 15000
MAX_TOTAL_SANGER_BP = 4_000_000
MAX_INDEL_BAND_SPAN = 400
_WELL_TOKEN_RE = re.compile(r"(?:^|[_\-\s|])([A-P](?:0?[1-9]|1[0-9]|2[0-4]))(?:$|[_\-\s.|])", flags=re.IGNORECASE)
_WELL_EXACT_RE = re.compile(r"^([A-P])0*([1-9]|1[0-9]|2[0-4])$", flags=re.IGNORECASE)
_CLEAN_SANGER_BASE_RE = re.compile(r"^[ACGTN]+$")


def _normalize_well(well: str | None) -> str | None:
    """Normalize plate well coordinate (e.g. 'a01' -> 'A1'); return None if blank, or uppercased token."""
    if well is None:
        return None
    s = str(well).strip().upper()
    if not s:
        return None
    m = _WELL_EXACT_RE.match(s)
    if m:
        return f"{m.group(1).upper()}{int(m.group(2))}"
    return s


def _well_fits_plate(well: str | None, plate_format: Literal[96, 384]) -> bool:
    if not well:
        return False
    m = _WELL_EXACT_RE.match(well)
    if not m:
        return False
    row_ch = m.group(1).upper()
    col_n = int(m.group(2))
    if plate_format == 96:
        return row_ch in "ABCDEFGH" and 1 <= col_n <= 12
    return row_ch in "ABCDEFGHIJKLMNOP" and 1 <= col_n <= 24

STATUS_RANK: dict[str, int] = {
    "PASS_EXACT": 5,
    "SILENT_MUTATION": 4,
    "MISSENSE_MUTATION": 3,
    "INCOMPLETE_COVERAGE": 2,
    "FRAMESHIFT_OR_NONSENSE": 1,
}

STATUS_COLOR: dict[str, str] = {
    "PASS_EXACT": "#0B7A56",
    "SILENT_MUTATION": "#0B6BCB",
    "MISSENSE_MUTATION": "#D97706",
    "INCOMPLETE_COVERAGE": "#6638CC",
    "FRAMESHIFT_OR_NONSENSE": "#C21E43",
}


def _clean_sanger_dna(seq: str) -> str:
    """Normalize Sanger read sequence allowing IUPAC ambiguity `N` (mapping other IUPAC codes to `N`)."""
    raw = "".join(seq.upper().split())
    if not raw:
        raise ValueError("Sanger read sequence cannot be empty.")
    out_chars: list[str] = []
    for ch in raw:
        if ch in "ACGTN":
            out_chars.append(ch)
        elif ch in "RYSWKMBDHV":
            out_chars.append("N")
        else:
            raise ValueError(f"Invalid nucleotide character '{ch}' in Sanger read.")
    return "".join(out_chars)


def _reverse_complement_iupac(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def _validate_phred_vector(seq: str, phred: list[int] | None, read_id: str = "read") -> list[int] | None:
    """Strictly validate per-base Phred vector matches sequence length and bounds [0..93]."""
    if phred is None:
        return None
    if len(phred) != len(seq):
        raise ValueError(
            f"Phred quality length ({len(phred)}) does not match sequence length ({len(seq)}) on read '{read_id}'."
        )
    out: list[int] = []
    for q in phred:
        qi = int(q)
        if qi < 0 or qi > 93:
            raise ValueError(f"Phred quality value {qi} out of valid [0, 93] range on read '{read_id}'.")
        out.append(qi)
    return out


def trim_low_quality_ends(
    seq: str,
    phred: list[int] | None,
    q_cutoff: int = 20,
    min_len: int = 20,
    read_id: str = "read",
) -> tuple[str, list[int] | None, int, int]:
    """Mott algorithm 5'/3' low-quality Sanger end trimming (exact standard Phred error-limit trimming).

    When an entire chromatogram fails quality (no high-Q contiguous segment >= min_len and peak Q < q_cutoff),
    returns an empty trimmed sequence so failed reads cannot falsely align noise.
    """
    valid_phred = _validate_phred_vector(seq, phred, read_id=read_id)
    if not valid_phred:
        return seq, valid_phred, 0, 0
    if len(seq) < min_len:
        if (sum(valid_phred) / float(len(valid_phred))) < q_cutoff:
            return "", [], len(seq), 0
        return seq, valid_phred, 0, 0
    cutoff_err = 10.0 ** (-q_cutoff / 10.0)
    best_score = 0.0
    best_start = 0
    best_end = 0
    cur_score = 0.0
    cur_start = 0
    for i, q in enumerate(valid_phred):
        err = 10.0 ** (-q / 10.0)
        cur_score += cutoff_err - err
        if cur_score <= 0.0:
            cur_score = 0.0
            cur_start = i + 1
        elif cur_score > best_score:
            best_score = cur_score
            best_start = cur_start
            best_end = i + 1
    if best_end - best_start < min_len:
        # Strict Mott QC failure: NEVER pass an untrimmed noisy trace through when no >= min_len high-Q core exists!
        return "", [], len(seq), 0
    return seq[best_start:best_end], valid_phred[best_start:best_end], best_start, len(seq) - best_end


def parse_ab1_bytes(raw: bytes, filename_hint: str = "sample.ab1", q_cutoff: int = 20) -> dict[str, Any]:
    """Clean-room MIT binary parser for Applied Biosystems ABIF (`.ab1`) Sanger chromatogram files."""
    if not isinstance(raw, (bytes, bytearray)):
        raise ValueError("ABIF .ab1 input must be bytes.")
    data = bytes(raw)
    if len(data) < 128:
        raise ValueError(f"File '{filename_hint}' too small ({len(data)} bytes) to be a valid ABIF .ab1 file.")
    if len(data) > MAX_AB1_BYTES:
        raise ValueError(f"ABIF .ab1 file '{filename_hint}' exceeds 20 MB cap.")
    if data[:4] != b"ABIF":
        raise ValueError(f"Invalid ABIF .ab1 signature in '{filename_hint}': expected b'ABIF'.")

    version = struct.unpack(">H", data[4:6])[0]
    # Root directory entry sits at byte offset 6..34 (28 bytes)
    _name, _num, _etype, _esize, num_entries, _dsize, dir_offset, _handle = struct.unpack(">4sihhiiii", data[6:34])
    if num_entries <= 0 or num_entries > 10_000:
        raise ValueError(f"Invalid ABIF directory entry count ({num_entries}) in '{filename_hint}'.")
    dir_end = dir_offset + num_entries * 28
    if dir_offset < 34 or dir_end > len(data):
        raise ValueError(f"Corrupted/truncated ABIF directory table in '{filename_hint}'.")

    tags: dict[tuple[str, int], bytes] = {}
    for idx in range(num_entries):
        off = dir_offset + idx * 28
        raw_tag, tag_num, _et, _es, _ne, dsize, doff, _dh = struct.unpack(">4sihhiiii", data[off : off + 28])
        tag_name = raw_tag.decode("ascii", errors="replace")
        if dsize < 0 or dsize > MAX_AB1_BYTES:
            raise ValueError(f"Invalid ABIF tag size ({dsize}) for {tag_name}{tag_num}.")
        if dsize <= 4:
            # ABIF spec: payload <= 4 bytes is stored inline in the `dataoffset` 4-byte field!
            payload = data[off + 20 : off + 20 + dsize]
        else:
            if doff < 0 or doff + dsize > len(data):
                raise ValueError(f"Truncated ABIF payload for tag {tag_name}{tag_num} in '{filename_hint}'.")
            payload = data[doff : doff + dsize]
        tags[(tag_name, tag_num)] = payload

    pbas_raw = tags.get(("PBAS", 2))
    if not pbas_raw:
        pbas_raw = tags.get(("PBAS", 1))
    if not pbas_raw:
        raise ValueError(f"ABIF .ab1 file '{filename_hint}' contains no PBAS basecall tag.")
    if len(pbas_raw) > MAX_SANGER_READ_BP:
        raise ValueError(f"ABIF .ab1 basecall length ({len(pbas_raw)} bp) exceeds {MAX_SANGER_READ_BP} bp cap.")
    seq = _clean_sanger_dna(pbas_raw.decode("ascii", errors="strict"))

    pcon_raw = tags.get(("PCON", 2))
    if pcon_raw is None:
        pcon_raw = tags.get(("PCON", 1))
    phred: list[int] | None = None
    if pcon_raw is not None:
        if len(pcon_raw) != len(seq):
            raise ValueError(
                f"ABIF .ab1 '{filename_hint}' PCON length ({len(pcon_raw)}) does not match PBAS length ({len(seq)})."
            )
        # ABIF PCON is 1-byte per base; legacy callers occasionally encode signed int8 (<0 -> byte >= 128) as Q0
        phred = [0 if b >= 128 else min(93, int(b)) for b in pcon_raw]

    smpl_raw = tags.get(("SMPL", 1))
    sample_name = filename_hint.rsplit(".", 1)[0]
    if smpl_raw and len(smpl_raw) >= 2:
        p_len = smpl_raw[0]
        if 1 <= p_len <= len(smpl_raw) - 1:
            decoded_name = smpl_raw[1 : 1 + p_len].decode("utf-8", errors="replace").strip()
            if decoded_name:
                sample_name = decoded_name

    trimmed_seq, trimmed_phred, trim_5, trim_3 = trim_low_quality_ends(seq, phred, q_cutoff=q_cutoff, read_id=sample_name)
    mean_q = round(sum(trimmed_phred) / float(len(trimmed_phred)), 1) if trimmed_phred else None
    return {
        "source_format": "abif_ab1",
        "abif_version": version,
        "read_id": sample_name,
        "well": _infer_well_from_id(sample_name) or _infer_well_from_id(filename_hint),
        "raw_length_bp": len(seq),
        "trimmed_length_bp": len(trimmed_seq),
        "trimmed_5prime_bp": trim_5,
        "trimmed_3prime_bp": trim_3,
        "low_quality_failed": len(trimmed_seq) == 0,
        "sequence": trimmed_seq,
        "phred": trimmed_phred,
        "mean_phred_q": mean_q,
    }


def build_synthetic_ab1_bytes(sample_name: str, sequence: str, phred: list[int] | None = None) -> bytes:
    """Build a spec-compliant ABIF `.ab1` binary in memory (for clean-room roundtrip tests & demo fixtures)."""
    seq_b = _clean_sanger_dna(sequence).encode("ascii")
    q_vals = phred if (phred and len(phred) == len(seq_b)) else [45] * len(seq_b)
    pcon_b = bytes(max(0, min(93, int(q))) for q in q_vals)
    sname_b = sample_name.encode("utf-8")[:60]
    smpl_b = bytes([len(sname_b)]) + sname_b

    entries_spec = [
        (b"PBAS", 2, 2, 1, len(seq_b), seq_b),
        (b"PCON", 2, 2, 1, len(pcon_b), pcon_b),
        (b"SMPL", 1, 18, 1, len(smpl_b), smpl_b),
    ]

    header_size = 128
    payload_buf = bytearray()
    dir_entries = bytearray()
    cur_off = header_size

    for tag, num, etype, esize, nelem, payload in entries_spec:
        dsize = len(payload)
        if dsize <= 4:
            padded = payload.ljust(4, b"\x00")
            dir_entries.extend(struct.pack(">4sihhii", tag, num, etype, esize, nelem, dsize) + padded + struct.pack(">i", 0))
        else:
            dir_entries.extend(struct.pack(">4sihhiiii", tag, num, etype, esize, nelem, dsize, cur_off, 0))
            payload_buf.extend(payload)
            cur_off += dsize

    dir_offset = header_size + len(payload_buf)
    root_entry = struct.pack(">4sihhiiii", b"tdir", 1, 1023, 28, len(entries_spec), len(dir_entries), dir_offset, 0)
    header = b"ABIF" + struct.pack(">H", 101) + root_entry
    header = header.ljust(header_size, b"\x00")
    return bytes(header) + bytes(payload_buf) + bytes(dir_entries)


def _infer_well_from_id(read_id: str) -> str | None:
    m = _WELL_TOKEN_RE.search(read_id)
    if not m:
        return None
    w = m.group(1).upper()
    return f"{w[0]}{int(w[1:])}"


def parse_sanger_reads_text(text: str, q_cutoff: int = 20) -> list[dict[str, Any]]:
    """Parse Sanger reads from FASTA, FASTQ (Phred+33), or JSON list with automatic Mott quality trimming."""
    raw = text.replace("\r\n", "\n").strip()
    if not raw:
        raise ValueError("Sanger reads input cannot be empty.")
    if len(raw) > 25_000_000:
        raise ValueError("Sanger reads input exceeds 25 MB cap.")

    reads: list[dict[str, Any]] = []
    total_bp = 0

    def _append_read(rid: str, seq_raw: str, ph_raw: list[int] | None, well_raw: str | None, cid_raw: str | None) -> None:
        nonlocal total_bp
        if len(reads) >= MAX_SANGER_READS:
            raise ValueError(f"Sanger reads exceed maximum cap of {MAX_SANGER_READS} reads per batch.")
        seq = _clean_sanger_dna(seq_raw)
        if len(seq) > MAX_SANGER_READ_BP:
            raise ValueError(f"Sanger read '{rid}' length ({len(seq)} bp) exceeds {MAX_SANGER_READ_BP} bp cap.")
        total_bp += len(seq)
        if total_bp > MAX_TOTAL_SANGER_BP:
            raise ValueError(f"Aggregate Sanger read bases exceed {MAX_TOTAL_SANGER_BP:,} bp budget.")
        valid_ph = _validate_phred_vector(seq, ph_raw, read_id=rid)
        t_seq, t_ph, t5, t3 = trim_low_quality_ends(seq, valid_ph, q_cutoff=q_cutoff, read_id=rid)
        reads.append(
            {
                "read_id": rid,
                "well": _normalize_well(well_raw) if well_raw else _infer_well_from_id(rid),
                "construct_id": cid_raw.strip() if cid_raw else None,
                "sequence": t_seq,
                "phred": t_ph,
                "mean_phred_q": round(sum(t_ph) / float(len(t_ph)), 1) if t_ph else None,
                "trimmed_5prime_bp": t5,
                "trimmed_3prime_bp": t3,
            }
        )

    if raw.startswith("[") or raw.startswith("{"):
        obj = json.loads(raw)
        items = obj.get("reads", []) if isinstance(obj, dict) else obj
        if not isinstance(items, list):
            raise ValueError("JSON Sanger reads payload must be a list or `{reads: [...]}` object.")
        if len(items) > MAX_SANGER_READS:
            raise ValueError(f"JSON Sanger reads list ({len(items)}) exceeds {MAX_SANGER_READS} read cap.")
        for idx, it in enumerate(items, start=1):
            if not isinstance(it, dict):
                continue
            rid = str(it.get("read_id") or it.get("id") or f"Read_{idx:03d}").strip()
            ph = [int(x) for x in it["phred"]] if isinstance(it.get("phred"), list) else None
            _append_read(
                rid,
                str(it.get("sequence") or ""),
                ph,
                str(it["well"]) if it.get("well") else None,
                str(it["construct_id"]) if it.get("construct_id") else None,
            )
    elif raw.startswith("@"):
        lines = [ln.strip() for ln in raw.splitlines() if ln.strip()]
        if len(lines) % 4 != 0:
            raise ValueError("Malformed FASTQ input: non-empty line count is not a multiple of 4.")
        if len(lines) // 4 > MAX_SANGER_READS:
            raise ValueError(f"FASTQ read count ({len(lines) // 4}) exceeds {MAX_SANGER_READS} read cap.")
        for i in range(0, len(lines), 4):
            hdr, seq_ln, sep_ln, qual_ln = lines[i : i + 4]
            if not hdr.startswith("@") or not sep_ln.startswith("+"):
                raise ValueError(f"Malformed FASTQ record at line {i + 1}.")
            rid = hdr[1:].split()[0] or f"Read_{i // 4 + 1:03d}"
            ph = [min(93, max(0, ord(c) - 33)) for c in qual_ln]
            _append_read(rid, seq_ln, ph, None, None)
    else:
        cur_id: str | None = None
        buf: list[str] = []
        for ln in raw.splitlines():
            s = ln.strip()
            if not s:
                continue
            if s.startswith(">"):
                if cur_id is not None and buf:
                    _append_read(cur_id, "".join(buf), None, None, None)
                toks = s[1:].strip().split()
                cur_id = toks[0] if toks else f"Read_{len(reads) + 1:03d}"
                buf = []
            else:
                buf.append(s)
        if cur_id is not None and buf:
            _append_read(cur_id, "".join(buf), None, None, None)

    if not reads:
        raise ValueError("No valid Sanger reads found in input.")
    return reads


def _seed_diagonal_envelope(ref: str, query: str, k: int = 11) -> tuple[int, int, int, int]:
    """Find best alignment diagonal AND the multi-block diagonal span `(diag_min, diag_max, best_diag, total_votes)`.

    Capturing ALL significant seed diagonals lets banded Gotoh DP seamlessly span large insertions/deletions
    (>32 bp, e.g. 64 bp CDR/linker indels) without band drift or clipping!
    """
    if len(query) < k or len(ref) < k:
        return 0, 0, 0, 0
    ref_index: dict[str, list[int]] = {}
    for i in range(len(ref) - k + 1):
        km = ref[i : i + k]
        ref_index.setdefault(km, []).append(i)
    diag_votes: dict[int, int] = {}
    step = 1 if len(query) <= 400 else 2
    for j in range(0, len(query) - k + 1, step):
        km = query[j : j + k]
        if "N" in km:
            continue
        for ri in ref_index.get(km, ()):
            d = ri - j
            diag_votes[d] = diag_votes.get(d, 0) + 1
    if not diag_votes:
        return 0, 0, 0, 0
    best_d = max(diag_votes, key=lambda d: diag_votes[d])
    best_v = diag_votes[best_d]
    # Pool adjacent diagonals (±2) around peak to rank strand orientation accurately
    pooled = sum(diag_votes.get(best_d + dd, 0) for dd in range(-2, 3))
    # Include secondary diagonals supporting distinct anchored blocks across large indels (within MAX_INDEL_BAND_SPAN)
    min_sig_votes = max(3, int(best_v * 0.08))
    sig_diags = [
        d
        for d, v in diag_votes.items()
        if v >= min_sig_votes and abs(d - best_d) <= MAX_INDEL_BAND_SPAN
    ]
    if not sig_diags:
        sig_diags = [best_d]
    return min(sig_diags), max(sig_diags), best_d, max(pooled, sum(diag_votes[d] for d in sig_diags))


def _align_read_semi_global(
    ref: str,
    read_seq: str,
    phred: list[int] | None = None,
    band_radius: int = 24,
) -> dict[str, Any]:
    """Align a Sanger read (auto-detecting +/- strand) onto `ref` via fast exact-hit or banded semi-global DP.

    Returns exact reference-anchored base calls, per-ref-position Phred quality, and Phred-scored insertion events.
    """
    if len(read_seq) > MAX_SANGER_READ_BP:
        raise ValueError(f"Sanger read length ({len(read_seq)} bp) exceeds {MAX_SANGER_READ_BP} bp cap.")
    valid_phred = _validate_phred_vector(read_seq, phred)
    if len(read_seq) < 12:
        return {
            "strand": "+",
            "ref_start": 0,
            "ref_end": 0,
            "aligned_bases": {},
            "insertions": {},
            "mismatches": len(read_seq),
            "indels": 0,
            "identity_pct": 0.0,
        }
    rc_seq = _reverse_complement_iupac(read_seq)
    rc_ph = list(reversed(valid_phred)) if valid_phred else None

    # 1. Instant fast-path exact substring match (handles clean reads in ~0.01 ms!)
    p_fwd = ref.find(read_seq)
    if p_fwd >= 0:
        return {
            "strand": "+",
            "ref_start": p_fwd,
            "ref_end": p_fwd + len(read_seq),
            "aligned_bases": {p_fwd + i: (read_seq[i], valid_phred[i] if valid_phred else 40) for i in range(len(read_seq))},
            "insertions": {},
            "mismatches": 0,
            "indels": 0,
            "identity_pct": 100.0,
        }
    p_rev = ref.find(rc_seq)
    if p_rev >= 0:
        return {
            "strand": "-",
            "ref_start": p_rev,
            "ref_end": p_rev + len(rc_seq),
            "aligned_bases": {p_rev + i: (rc_seq[i], rc_ph[i] if rc_ph else 40) for i in range(len(rc_seq))},
            "insertions": {},
            "mismatches": 0,
            "indels": 0,
            "identity_pct": 100.0,
        }

    # 2. Strand selection + multi-block diagonal span by 11-mer (fallback 7-mer) seed voting
    dmin_f, dmax_f, _df, v_f = _seed_diagonal_envelope(ref, read_seq, k=11)
    dmin_r, dmax_r, _dr, v_r = _seed_diagonal_envelope(ref, rc_seq, k=11)
    if max(v_f, v_r) == 0:
        dmin_f, dmax_f, _df, v_f = _seed_diagonal_envelope(ref, read_seq, k=7)
        dmin_r, dmax_r, _dr, v_r = _seed_diagonal_envelope(ref, rc_seq, k=7)

    if v_r > v_f:
        strand, q_seq, q_ph, diag_min, diag_max, votes = "-", rc_seq, rc_ph, dmin_r, dmax_r, v_r
    else:
        strand, q_seq, q_ph, diag_min, diag_max, votes = "+", read_seq, valid_phred, dmin_f, dmax_f, v_f

    if votes == 0:
        return {
            "strand": strand,
            "ref_start": 0,
            "ref_end": 0,
            "aligned_bases": {},
            "insertions": {},
            "mismatches": len(q_seq),
            "indels": 0,
            "identity_pct": 0.0,
        }

    # 3. Slice BOTH ref and query to the full seeded multi-block diagonal envelope (+ band margin)
    #    so large insertions/deletions (up to MAX_INDEL_BAND_SPAN = 400 bp) stay 100% inside the DP band!
    band = max(band_radius, 32)
    ref_lo = max(0, diag_min - band)
    ref_hi = min(len(ref), diag_max + len(q_seq) + band)
    q_lo = max(0, -diag_max - band)
    q_hi = min(len(q_seq), len(ref) - diag_min + band)

    r_sub = ref[ref_lo:ref_hi]
    q_sub = q_seq[q_lo:q_hi]
    q_ph_sub = q_ph[q_lo:q_hi] if q_ph else None
    m, n = len(r_sub), len(q_sub)

    # Gotoh affine-gap Smith-Waterman DP (keeps multi-bp codon & large indels contiguous while clipping vector flanks!)
    match_s, mis_s, gap_open, gap_ext = 3, -3, -7, -1
    neg_inf = -10**9
    rel_diag_min = diag_min - ref_lo + q_lo
    rel_diag_max = diag_max - ref_lo + q_lo

    score_m: dict[tuple[int, int], int] = {}
    score_d: dict[tuple[int, int], int] = {}  # Deletion from query (up: i-1 -> i)
    score_i: dict[tuple[int, int], int] = {}  # Insertion in query (left: j-1 -> j)
    tb_m: dict[tuple[int, int], int] = {}  # 0=stop, 1=from M, 2=from D, 3=from I
    tb_d: dict[tuple[int, int], int] = {}  # 1=open from M, 2=extend from D
    tb_i: dict[tuple[int, int], int] = {}  # 1=open from M, 3=extend from I
    best_val = 0
    best_cell = (0, 0)

    for j in range(1, n + 1):
        i_lo = max(1, j + rel_diag_min - band)
        i_hi = min(m, j + rel_diag_max + band)
        qc = q_sub[j - 1]
        for i in range(i_lo, i_hi + 1):
            rc = r_sub[i - 1]
            # Deletion state D(i, j): gap in query consuming ref[i-1]
            d_open = score_m.get((i - 1, j), neg_inf) + gap_open
            d_ext = score_d.get((i - 1, j), neg_inf) + gap_ext
            if d_ext >= d_open and d_ext > 0:
                score_d[(i, j)] = d_ext
                tb_d[(i, j)] = 2
            elif d_open > 0:
                score_d[(i, j)] = d_open
                tb_d[(i, j)] = 1

            # Insertion state I(i, j): gap in ref consuming query[j-1]
            i_open = score_m.get((i, j - 1), neg_inf) + gap_open
            i_ext = score_i.get((i, j - 1), neg_inf) + gap_ext
            if i_ext >= i_open and i_ext > 0:
                score_i[(i, j)] = i_ext
                tb_i[(i, j)] = 3
            elif i_open > 0:
                score_i[(i, j)] = i_open
                tb_i[(i, j)] = 1

            # Match/mismatch state M(i, j)
            sub_s = match_s if (rc == qc or qc == "N") else mis_s
            prev_m = score_m.get((i - 1, j - 1), 0)
            prev_d = score_d.get((i - 1, j - 1), neg_inf)
            prev_i = score_i.get((i - 1, j - 1), neg_inf)
            best_prev = prev_m
            prev_state = 1
            if prev_d > best_prev:
                best_prev = prev_d
                prev_state = 2
            if prev_i > best_prev:
                best_prev = prev_i
                prev_state = 3
            val = best_prev + sub_s
            if val > 0:
                score_m[(i, j)] = val
                tb_m[(i, j)] = prev_state
                if val > best_val:
                    best_val = val
                    best_cell = (i, j)

    # Traceback from best_cell starting in Match state (1=M, 2=D, 3=I)
    aligned_bases: dict[int, tuple[str, int]] = {}
    insertions: dict[int, list[tuple[str, int]]] = {}
    mismatches = 0
    indels = 0
    matches = 0
    ci, cj = best_cell
    r_end = ref_lo + ci
    state = 1 if best_val > 0 else 0
    while ci > 0 and cj > 0 and state != 0:
        if state == 1:
            prev_st = tb_m.get((ci, cj), 0)
            if prev_st == 0:
                break
            r_abs = ref_lo + ci - 1
            qb = q_sub[cj - 1]
            qq = q_ph_sub[cj - 1] if q_ph_sub else 40
            aligned_bases[r_abs] = (qb, qq)
            if qb == ref[r_abs]:
                matches += 1
            else:
                mismatches += 1
            ci -= 1
            cj -= 1
            if score_m.get((ci, cj), 0) == 0 and prev_st == 1:
                break
            state = prev_st
        elif state == 2:
            prev_st = tb_d.get((ci, cj), 0)
            if prev_st == 0:
                break
            r_abs = ref_lo + ci - 1
            qq = q_ph_sub[max(0, cj - 1)] if q_ph_sub else 40
            aligned_bases[r_abs] = ("-", qq)
            indels += 1
            ci -= 1
            state = prev_st
        else:
            prev_st = tb_i.get((ci, cj), 0)
            if prev_st == 0:
                break
            r_anchor = ref_lo + ci - 1
            qb = q_sub[cj - 1]
            qq = q_ph_sub[cj - 1] if q_ph_sub else 40
            insertions.setdefault(r_anchor, []).append((qb, qq))
            indels += 1
            cj -= 1
            state = prev_st

    r_start = ref_lo + ci
    # Reverse insertion lists collected during backward traceback and compute mean Phred Q per insertion
    ins_clean: dict[int, tuple[str, int]] = {}
    for k, v in insertions.items():
        rev_v = list(reversed(v))
        ins_seq = "".join(b for b, _ in rev_v)
        mean_iq = max(1, int(round(sum(q for _, q in rev_v) / float(len(rev_v)))))
        ins_clean[k] = (ins_seq, mean_iq)
    total_aln = matches + mismatches + indels
    ident = round(100.0 * matches / float(max(1, total_aln)), 2)

    return {
        "strand": strand,
        "ref_start": r_start,
        "ref_end": r_end,
        "aligned_bases": aligned_bases,
        "insertions": ins_clean,
        "mismatches": mismatches,
        "indels": indels,
        "identity_pct": ident,
    }


def _annotate_ab_positions(expected_protein: str) -> dict[int, tuple[str, str]]:
    """Map 1-based AA index -> (IMGT region, IMGT number) if expected protein is a recognized antibody/VHH."""
    if len(expected_protein) < 80:
        return {}
    try:
        res = number_antibody_sequence(expected_protein, scheme="imgt")
        if not res.get("is_antibody"):
            return {}
        return {int(n["seq_pos"]): (str(n["region"]), str(n["number"])) for n in res["numbering"]}
    except Exception:
        return {}


def verify_single_clone(
    *,
    clone_id: str,
    well: str | None,
    construct_id: str,
    reference_orf_dna: str,
    reads: list[dict[str, Any]],
    ab_pos_map: dict[int, tuple[str, str]] | None = None,
) -> dict[str, Any]:
    """Verify one Sanger-sequenced clone (1 or more Fwd/Rev reads) against its expected reference ORF DNA."""
    ref_dna = clean_dna(reference_orf_dna)
    if len(ref_dna) < 24 or len(ref_dna) % 3 != 0:
        raise ValueError(f"Reference ORF DNA for '{construct_id}' must be >= 24 bp and divisible by 3 (got {len(ref_dna)} bp).")
    if len(ref_dna) > MAX_REFERENCE_ORF_BP:
        raise ValueError(f"Reference ORF DNA for '{construct_id}' ({len(ref_dna)} bp) exceeds {MAX_REFERENCE_ORF_BP} bp cap.")
    if len(reads) > 64:
        raise ValueError(f"Single clone '{clone_id}' has {len(reads)} reads (exceeds 64-read per-clone cap).")

    exp_prot_full = translate_dna(ref_dna, require_triplet=True)
    has_term_stop = exp_prot_full.endswith("*")
    exp_prot = exp_prot_full[:-1] if has_term_stop else exp_prot_full
    pos_map = ab_pos_map if ab_pos_map is not None else _annotate_ab_positions(exp_prot)

    alignments: list[dict[str, Any]] = []
    total_phred_sum = 0
    total_phred_bases = 0
    for r in reads:
        rid = str(r.get("read_id") or "read")
        r_seq = _clean_sanger_dna(str(r["sequence"])) if r.get("sequence") else ""
        r_ph = _validate_phred_vector(r_seq, r.get("phred"), read_id=rid)
        r_mean_q = round(sum(r_ph) / float(len(r_ph)), 1) if r_ph else None
        if r_ph:
            total_phred_sum += sum(r_ph)
            total_phred_bases += len(r_ph)
        alignments.append(
            {
                "read_id": rid,
                "mean_phred_q": r_mean_q,
                **_align_read_semi_global(ref_dna, r_seq, r_ph),
            }
        )

    # Build Phred-weighted consensus across every reference position 0..len(ref_dna)-1
    ref_len = len(ref_dna)
    consensus_chars: list[str] = []
    coverage_depth: list[int] = []
    dual_strand_bp = 0
    uncovered_positions: list[int] = []
    dna_variants: list[dict[str, Any]] = []
    deletion_positions: list[int] = []
    insertion_events: dict[int, str] = {}
    has_ambiguous_indel = False

    for pos in range(ref_len):
        calls: list[tuple[str, int, str]] = []  # (base, phred, strand)
        ins_votes: dict[str, int] = {}
        for aln in alignments:
            hit = aln["aligned_bases"].get(pos)
            if hit is not None:
                calls.append((hit[0], hit[1], aln["strand"]))
            # Phred-weighted voting for inter-base insertion after `pos` across reads spanning both `pos` and `pos+1`
            if pos < ref_len - 1 and hit is not None and (pos + 1) in aln["aligned_bases"]:
                ins_entry = aln["insertions"].get(pos)
                if ins_entry is not None:
                    ins_seq, ins_q = ins_entry
                    ins_votes[ins_seq] = ins_votes.get(ins_seq, 0) + max(1, int(ins_q))
                else:
                    next_hit = aln["aligned_bases"][pos + 1]
                    flank_q = max(1, min(int(hit[1]), int(next_hit[1])))
                    ins_votes[""] = ins_votes.get("", 0) + flank_q

        if ins_votes:
            sorted_ins = sorted(ins_votes.items(), key=lambda kv: (-kv[1], kv[0]))
            if len(sorted_ins) >= 2 and sorted_ins[0][1] == sorted_ins[1][1]:
                # Exact Phred tie on whether an insertion exists -> unresolved ambiguity!
                has_ambiguous_indel = True
            elif sorted_ins[0][0]:
                insertion_events[pos] = sorted_ins[0][0]

        coverage_depth.append(len(calls))
        if not calls:
            uncovered_positions.append(pos + 1)
            consensus_chars.append("?")
            continue

        strands_here = {c[2] for c in calls}
        if len(strands_here) >= 2:
            dual_strand_bp += 1

        # Weighted Phred voting per base call (including '-' deletions!)
        base_weights: dict[str, int] = {}
        for base, q, _ in calls:
            if base == "N":
                continue
            base_weights[base] = base_weights.get(base, 0) + max(1, int(q))

        if not base_weights:
            chosen = "N"
        else:
            sorted_w = sorted(base_weights.items(), key=lambda kv: (-kv[1], kv[0]))
            if len(sorted_w) >= 2 and sorted_w[0][1] == sorted_w[1][1]:
                # Exact Phred tie between two conflicting reads -> flag unresolved N (never blindly force reference!)
                chosen = "N"
            else:
                chosen = sorted_w[0][0]

        consensus_chars.append(chosen)
        if chosen != ref_dna[pos]:
            if chosen == "-":
                deletion_positions.append(pos)
            else:
                dna_variants.append({"pos_1based": pos + 1, "type": "substitution", "ref": ref_dna[pos], "alt": chosen, "hgvs": f"c.{pos + 1}{ref_dna[pos]}>{chosen}"})

    # Collapse contiguous deleted reference positions into single deletion blocks (so 3-bp in-frame deletions aren't misread as 3x 1-bp frameshifts!)
    if deletion_positions:
        ds = de = deletion_positions[0]
        del_blocks: list[tuple[int, int]] = []
        for dp in deletion_positions[1:]:
            if dp == de + 1:
                de = dp
            else:
                del_blocks.append((ds, de))
                ds = de = dp
        del_blocks.append((ds, de))
        for ds, de in del_blocks:
            del_ref = ref_dna[ds : de + 1]
            hgvs = f"c.{ds + 1}del{del_ref}" if ds == de else f"c.{ds + 1}_{de + 1}del{del_ref}"
            dna_variants.append(
                {
                    "pos_1based": ds + 1,
                    "type": "deletion",
                    "ref": del_ref,
                    "alt": "-",
                    "length_bp": len(del_ref),
                    "hgvs": hgvs,
                }
            )

    for ins_anchor, ins_seq in sorted(insertion_events.items()):
        if 0 <= ins_anchor < ref_len - 1:
            dna_variants.append(
                {
                    "pos_1based": ins_anchor + 1,
                    "type": "insertion",
                    "ref": "-",
                    "alt": ins_seq,
                    "length_bp": len(ins_seq),
                    "hgvs": f"c.{ins_anchor + 1}_{ins_anchor + 2}ins{ins_seq}",
                }
            )
    dna_variants.sort(key=lambda v: (int(v["pos_1based"]), str(v["type"])))

    covered_bp = ref_len - len(uncovered_positions)
    coverage_pct = round(100.0 * covered_bp / float(ref_len), 1)
    dual_strand_pct = round(100.0 * dual_strand_bp / float(ref_len), 1)

    # Collapse uncovered 1-based positions into compact intervals
    uncovered_ranges: list[str] = []
    if uncovered_positions:
        rs = re_p = uncovered_positions[0]
        for p in uncovered_positions[1:]:
            if p == re_p + 1:
                re_p = p
            else:
                uncovered_ranges.append(f"{rs}-{re_p}" if rs != re_p else f"{rs}")
                rs = re_p = p
        uncovered_ranges.append(f"{rs}-{re_p}" if rs != re_p else f"{rs}")

    # Reconstruct full ungapped consensus ORF DNA (incorporating deletions & insertions!)
    obs_chunks: list[str] = []
    for pos, ch in enumerate(consensus_chars):
        if ch not in ("-", "?"):
            obs_chunks.append(ch)
        if pos in insertion_events and pos < ref_len - 1:
            obs_chunks.append(insertion_events[pos])
    observed_dna = "".join(obs_chunks)

    has_unresolved_n = ("N" in observed_dna) or has_ambiguous_indel
    net_indel_bp = len(observed_dna) - ref_len if covered_bp == ref_len else sum(
        int(v.get("length_bp", len(v["alt"]))) if v["type"] == "insertion" else (-int(v.get("length_bp", len(v["ref"]))) if v["type"] == "deletion" else 0)
        for v in dna_variants
    )

    # Classify clone status strictly in priority order!
    aa_mutations: list[dict[str, Any]] = []
    silent_mutations: list[dict[str, Any]] = []
    status: Literal["PASS_EXACT", "SILENT_MUTATION", "MISSENSE_MUTATION", "FRAMESHIFT_OR_NONSENSE", "INCOMPLETE_COVERAGE"]

    has_frameshift = (net_indel_bp % 3 != 0) or any(
        (v["type"] in ("deletion", "insertion") and int(v.get("length_bp", 1)) % 3 != 0)
        for v in dna_variants
    )

    if has_frameshift:
        status = "FRAMESHIFT_OR_NONSENSE"
        first_fs = next(
            (v for v in dna_variants if v["type"] in ("deletion", "insertion") and int(v.get("length_bp", 1)) % 3 != 0),
            next(v for v in dna_variants if v["type"] in ("deletion", "insertion")),
        )
        aa_pos = (first_fs["pos_1based"] - 1) // 3 + 1
        ab_ctx = pos_map.get(aa_pos)
        aa_mutations.append(
            {
                "type": "frameshift",
                "aa_pos": aa_pos,
                "label": f"{ab_ctx[0]} p.fs@{aa_pos} (IMGT {ab_ctx[1]}, {first_fs['hgvs']})" if ab_ctx else f"p.fs@{aa_pos} ({first_fs['hgvs']})",
                "imgt_region": ab_ctx[0] if ab_ctx else None,
                "imgt_number": ab_ctx[1] if ab_ctx else None,
            }
        )
    elif covered_bp < ref_len or has_unresolved_n:
        status = "INCOMPLETE_COVERAGE"
    else:
        # Full ORF covered with in-frame consensus -> translate codon-by-codon & detect nonsense / stop-loss / missense / silent!
        obs_prot_full = "".join(CODON_TO_AA.get(observed_dna[i : i + 3], "X") for i in range(0, len(observed_dna) - 2, 3))
        obs_prot = obs_prot_full[:-1] if (has_term_stop and obs_prot_full.endswith("*")) else obs_prot_full

        premature_stop_idx = (obs_prot_full[:-1] if has_term_stop else obs_prot_full).find("*")
        stop_lost = has_term_stop and (not obs_prot_full.endswith("*"))
        if premature_stop_idx >= 0:
            status = "FRAMESHIFT_OR_NONSENSE"
            aa_pos = premature_stop_idx + 1
            wt_aa = exp_prot[premature_stop_idx] if premature_stop_idx < len(exp_prot) else "?"
            ab_ctx = pos_map.get(aa_pos)
            aa_mutations.append(
                {
                    "type": "nonsense",
                    "aa_pos": aa_pos,
                    "wt_aa": wt_aa,
                    "mut_aa": "*",
                    "label": f"{ab_ctx[0]} p.{wt_aa}{aa_pos}* (IMGT {ab_ctx[1]})" if ab_ctx else f"p.{wt_aa}{aa_pos}*",
                    "imgt_region": ab_ctx[0] if ab_ctx else None,
                    "imgt_number": ab_ctx[1] if ab_ctx else None,
                }
            )
        elif stop_lost:
            status = "FRAMESHIFT_OR_NONSENSE"
            aa_pos = len(exp_prot_full)
            mut_aa = obs_prot_full[-1] if obs_prot_full else "?"
            aa_mutations.append(
                {
                    "type": "stop_loss",
                    "aa_pos": aa_pos,
                    "wt_aa": "*",
                    "mut_aa": mut_aa,
                    "label": f"p.*{aa_pos}{mut_aa} (stop-loss readthrough)",
                    "imgt_region": None,
                    "imgt_number": None,
                }
            )
        elif observed_dna == ref_dna:
            status = "PASS_EXACT"
        elif obs_prot == exp_prot:
            status = "SILENT_MUTATION"
            for ci in range(0, ref_len, 3):
                rcod, ocod = ref_dna[ci : ci + 3], observed_dna[ci : ci + 3]
                if rcod != ocod:
                    aa_pos = ci // 3 + 1
                    aa = CODON_TO_AA[rcod]
                    silent_mutations.append(
                        {"aa_pos": aa_pos, "aa": aa, "ref_codon": rcod, "obs_codon": ocod, "label": f"p.{aa}{aa_pos}= ({rcod}>{ocod})"}
                    )
        else:
            status = "MISSENSE_MUTATION"
            if len(obs_prot) == len(exp_prot):
                for idx, (wa, oa) in enumerate(zip(exp_prot, obs_prot, strict=True), start=1):
                    if wa != oa:
                        ab_ctx = pos_map.get(idx)
                        aa_mutations.append(
                            {
                                "type": "missense",
                                "aa_pos": idx,
                                "wt_aa": wa,
                                "mut_aa": oa,
                                "label": f"{ab_ctx[0]} p.{wa}{idx}{oa} (IMGT {ab_ctx[1]})" if ab_ctx else f"p.{wa}{idx}{oa}",
                                "imgt_region": ab_ctx[0] if ab_ctx else None,
                                "imgt_number": ab_ctx[1] if ab_ctx else None,
                            }
                        )
            else:
                first_ind = next((v for v in dna_variants if v["type"] in ("deletion", "insertion")), None)
                aa_pos = ((int(first_ind["pos_1based"]) - 1) // 3 + 1) if first_ind else 1
                ab_ctx = pos_map.get(aa_pos)
                hgvs_s = f", {first_ind['hgvs']}" if first_ind else ""
                aa_mutations.append(
                    {
                        "type": "inframe_indel",
                        "aa_pos": aa_pos,
                        "label": (
                            f"{ab_ctx[0]} in-frame indel @{aa_pos} (IMGT {ab_ctx[1]}{hgvs_s}; {len(exp_prot)}->{len(obs_prot)} aa)"
                            if ab_ctx
                            else f"in-frame indel @{aa_pos} ({len(exp_prot)}->{len(obs_prot)} aa{hgvs_s})"
                        ),
                        "imgt_region": ab_ctx[0] if ab_ctx else None,
                        "imgt_number": ab_ctx[1] if ab_ctx else None,
                    }
                )

    mean_q = round(total_phred_sum / float(total_phred_bases), 1) if total_phred_bases > 0 else None

    return {
        "clone_id": clone_id,
        "well": well,
        "construct_id": construct_id,
        "status": status,
        "usable_clone": status in ("PASS_EXACT", "SILENT_MUTATION"),
        "read_count": len(reads),
        "strands": sorted({a["strand"] for a in alignments if a["aligned_bases"]}),
        "coverage_pct": coverage_pct,
        "dual_strand_pct": dual_strand_pct,
        "mean_phred_q": mean_q,
        "uncovered_ranges": uncovered_ranges,
        "dna_variant_count": len(dna_variants),
        "dna_variants": dna_variants[:25],
        "aa_mutations": aa_mutations[:25],
        "silent_mutations": silent_mutations[:25],
        "color": STATUS_COLOR[status],
        "read_summaries": [
            {
                "read_id": a["read_id"],
                "strand": a["strand"],
                "ref_span": f"{a['ref_start'] + 1}-{a['ref_end']}" if a["aligned_bases"] else "unmapped",
                "identity_pct": a["identity_pct"],
                "mean_phred_q": a["mean_phred_q"],
            }
            for a in alignments
        ],
    }


def render_sanger_plate_svg(
    clone_results: list[dict[str, Any]],
    plate_format: Literal[96, 384] = 96,
    title: str = "Sanger Clone Verification Plate QC",
) -> str:
    """Render a publication-grade 96/384-well Sanger verification plate heatmap SVG."""
    rows = list("ABCDEFGH") if plate_format == 96 else list("ABCDEFGHIJKLMNOP")
    cols = list(range(1, 13)) if plate_format == 96 else list(range(1, 25))
    by_well: dict[str, dict[str, Any]] = {}
    for cr in clone_results:
        if cr.get("well"):
            by_well[str(cr["well"]).upper()] = cr

    cell = 34.0 if plate_format == 96 else 20.0
    rad = 12.5 if plate_format == 96 else 7.5
    pad_l = 36.0
    pad_t = 58.0
    pad_r = 28.0
    pad_b = 52.0
    w = max(504, int(pad_l + len(cols) * cell + pad_r))
    h = int(pad_t + len(rows) * cell + pad_b)

    counts = {k: sum(1 for c in clone_results if c["status"] == k) for k in STATUS_COLOR}
    usable = counts["PASS_EXACT"] + counts["SILENT_MUTATION"]
    total = len(clone_results)

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        f'<rect width="{w}" height="{h}" fill="#FFFFFF"/>',
        '<g id="layer-sanger-header">',
        f'<text x="16" y="22" font-family="Arial, Helvetica, sans-serif" font-size="13.5" font-weight="700" fill="#141518">{escape(title)}</text>',
        f'<text x="16" y="38" font-family="Arial, Helvetica, sans-serif" font-size="8.6" fill="#4B4F58">'
        f'Sequenced: {total} · Usable: {usable}/{total} ({round(100.0 * usable / max(1, total), 1)}%) · '
        f'Missense: {counts["MISSENSE_MUTATION"]} · FS/Stop: {counts["FRAMESHIFT_OR_NONSENSE"]} · Incomplete: {counts["INCOMPLETE_COVERAGE"]}</text>',
        "</g>",
        '<g id="layer-sanger-grid">',
    ]

    # Column numbers
    for ci, col_n in enumerate(cols):
        cx = pad_l + (ci + 0.5) * cell
        parts.append(
            f'<text x="{cx:.1f}" y="{pad_t - 6:.1f}" text-anchor="middle" font-family="Arial, sans-serif" font-size="8.5" font-weight="700" fill="#767A86">{col_n}</text>'
        )

    for ri, r_ch in enumerate(rows):
        cy = pad_t + (ri + 0.5) * cell
        parts.append(
            f'<text x="{pad_l - 12:.1f}" y="{cy + 3.2:.1f}" text-anchor="end" font-family="Arial, sans-serif" font-size="9" font-weight="700" fill="#4B4F58">{r_ch}</text>'
        )
        for ci, col_n in enumerate(cols):
            cx = pad_l + (ci + 0.5) * cell
            wid = f"{r_ch}{col_n}"
            rec = by_well.get(wid)
            if rec is None:
                parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{rad:.1f}" fill="#F1EFE9" stroke="#CBD5E1" stroke-width="0.8"/>')
            else:
                col = rec["color"]
                parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{rad:.1f}" fill="{col}" stroke="#141518" stroke-opacity="0.2" stroke-width="0.8"/>')
                if plate_format == 96:
                    parts.append(
                        f'<text x="{cx:.1f}" y="{cy + 3.0:.1f}" text-anchor="middle" font-family="Arial, sans-serif" font-size="7.6" font-weight="700" fill="#FFFFFF">{wid}</text>'
                    )

    parts.append("</g>")
    parts.append('<g id="layer-sanger-legend">')
    ly = h - 18
    legend = [
        ("#0B7A56", "PASS Exact"),
        ("#0B6BCB", "Silent Mut"),
        ("#D97706", "Missense"),
        ("#C21E43", "Frameshift/Stop"),
        ("#6638CC", "Incomplete"),
    ]
    lx = 16.0
    for col, lbl in legend:
        parts.append(f'<circle cx="{lx + 4:.1f}" cy="{ly - 3:.1f}" r="4.5" fill="{col}"/>')
        parts.append(f'<text x="{lx + 12:.1f}" y="{ly:.1f}" font-family="Arial, sans-serif" font-size="8.2" fill="#141518">{escape(lbl)}</text>')
        lx += 12.0 + len(lbl) * 5.0 + 12.0
    parts.append("</g></svg>")
    return "\n".join(parts)


def parse_expected_constructs_text(text: str) -> list[dict[str, Any]]:
    """Parse expected reference ORF constructs from JSON (list or `{expected_constructs/constructs: [...]}`) or DNA FASTA."""
    raw = text.replace("\r\n", "\n").strip()
    if not raw:
        raise ValueError("Expected constructs input cannot be empty.")
    if raw.startswith("[") or raw.startswith("{"):
        obj = json.loads(raw)
        if isinstance(obj, dict):
            items = obj.get("expected_constructs") or obj.get("constructs") or obj.get("wells") or []
        else:
            items = obj
        if not isinstance(items, list) or not items:
            raise ValueError("Expected constructs JSON must contain a non-empty list.")
        if len(items) > MAX_EXPECTED_CONSTRUCTS:
            raise ValueError(f"Expected constructs count ({len(items)}) exceeds {MAX_EXPECTED_CONSTRUCTS} cap.")
        out: list[dict[str, Any]] = []
        for idx, it in enumerate(items, start=1):
            if not isinstance(it, dict):
                continue
            cid = str(it.get("construct_id") or it.get("id") or f"Construct_{idx:03d}").strip()
            dna = clean_dna(str(it.get("reference_dna") or it.get("cds_dna") or it.get("sequence") or ""))
            if len(dna) > MAX_REFERENCE_ORF_BP:
                raise ValueError(f"Expected ORF DNA for '{cid}' ({len(dna)} bp) exceeds {MAX_REFERENCE_ORF_BP} bp cap.")
            well = _normalize_well(str(it["well"])) if it.get("well") else _infer_well_from_id(cid)
            out.append({"construct_id": cid, "well": well, "cds_dna": dna})
        if not out:
            raise ValueError("No valid construct entries found in JSON.")
        return out

    # Multi-FASTA format (headers like `>A1|VHH_Lead_01` or `>VHH_Lead_01`)
    records: list[dict[str, Any]] = []
    cur_hdr: str | None = None
    buf: list[str] = []

    def _push(hdr: str, seq_raw: str) -> None:
        if len(records) >= MAX_EXPECTED_CONSTRUCTS:
            raise ValueError(f"Expected constructs FASTA exceeds {MAX_EXPECTED_CONSTRUCTS} cap.")
        tok = hdr.strip().split()[0]
        well: str | None = None
        cid = tok
        if "|" in tok:
            p0, p1 = tok.split("|", 1)
            if _WELL_EXACT_RE.match(p0):
                well = _normalize_well(p0)
                cid = p1 or tok
        if well is None:
            well = _infer_well_from_id(tok)
        dna = clean_dna(seq_raw)
        if len(dna) > MAX_REFERENCE_ORF_BP:
            raise ValueError(f"Expected ORF DNA for '{cid}' ({len(dna)} bp) exceeds {MAX_REFERENCE_ORF_BP} bp cap.")
        records.append({"construct_id": cid, "well": well, "cds_dna": dna})

    for ln in raw.splitlines():
        s = ln.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur_hdr is not None and buf:
                _push(cur_hdr, "".join(buf))
            cur_hdr = s[1:].strip() or f"Construct_{len(records) + 1:03d}"
            buf = []
        else:
            buf.append(s)
    if cur_hdr is not None and buf:
        _push(cur_hdr, "".join(buf))
    if not records:
        raise ValueError("No expected DNA FASTA records found.")
    return records


def verify_sanger_plate(
    *,
    expected_constructs: list[dict[str, Any]],
    sanger_reads: list[dict[str, Any]],
    plate_format: Literal[96, 384] = 96,
    plate_name: str = "Sanger_QC_Plate",
) -> dict[str, Any]:
    """Verify a full 96/384-well batch of Sanger reads (merging Fwd+Rev per well/clone) against expected ORFs."""
    if plate_format not in (96, 384):
        raise ValueError(f"plate_format must be 96 or 384, got {plate_format!r}.")
    if not expected_constructs:
        raise ValueError("Provide at least 1 expected construct with `id` and `cds_dna` (or `reference_dna`).")
    if len(expected_constructs) > MAX_EXPECTED_CONSTRUCTS:
        raise ValueError(f"Expected constructs ({len(expected_constructs)}) exceed {MAX_EXPECTED_CONSTRUCTS} cap.")
    if not sanger_reads:
        raise ValueError("Provide at least 1 Sanger sequencing read.")
    if len(sanger_reads) > MAX_SANGER_READS:
        raise ValueError(f"Sanger reads ({len(sanger_reads)}) exceed {MAX_SANGER_READS} cap.")
    total_read_bp = sum(len(str(r.get("sequence") or "")) for r in sanger_reads)
    if total_read_bp > MAX_TOTAL_SANGER_BP:
        raise ValueError(f"Aggregate Sanger read bases ({total_read_bp:,} bp) exceed {MAX_TOTAL_SANGER_BP:,} bp budget.")

    # Index expected constructs by construct_id AND optional well coordinate
    ref_by_id: dict[str, dict[str, Any]] = {}
    ref_by_well: dict[str, dict[str, Any]] = {}
    ab_map_cache: dict[str, dict[int, tuple[str, str]]] = {}

    for idx, c in enumerate(expected_constructs, start=1):
        cid = str(c.get("construct_id") or c.get("id") or f"Construct_{idx:03d}").strip()
        ref_dna = clean_dna(str(c.get("reference_dna") or c.get("cds_dna") or c.get("sequence") or ""))
        if len(ref_dna) > MAX_REFERENCE_ORF_BP:
            raise ValueError(f"Reference ORF DNA for '{cid}' ({len(ref_dna)} bp) exceeds {MAX_REFERENCE_ORF_BP} bp cap.")
        well = _normalize_well(str(c["well"])) if c.get("well") else None
        entry = {"construct_id": cid, "reference_dna": ref_dna, "well": well}
        ref_by_id[cid] = entry
        ref_by_id[cid.lower()] = entry
        if well:
            ref_by_well[well] = entry

    # Group Sanger reads by clone key (well if present, else construct_id + colony prefix)
    grouped: dict[str, tuple[str | None, dict[str, Any], list[dict[str, Any]]]] = {}
    unmatched_reads: list[str] = []

    for r in sanger_reads:
        rid = str(r["read_id"])
        w = _normalize_well(str(r["well"])) if r.get("well") else _infer_well_from_id(rid)
        cid_hint = str(r["construct_id"]).strip() if r.get("construct_id") else None

        target_ref: dict[str, Any] | None = None
        if w and w in ref_by_well:
            target_ref = ref_by_well[w]
        elif cid_hint and (cid_hint in ref_by_id or cid_hint.lower() in ref_by_id):
            target_ref = ref_by_id.get(cid_hint) or ref_by_id.get(cid_hint.lower())
        else:
            # Prefix substring match against known construct IDs (longest match wins)
            rid_low = rid.lower()
            for known_cid, ref_entry in sorted(ref_by_id.items(), key=lambda kv: -len(kv[0])):
                if known_cid and known_cid.lower() in rid_low:
                    target_ref = ref_entry
                    break
        if target_ref is None and len(expected_constructs) == 1:
            target_ref = next(iter(ref_by_id.values()))
        if target_ref is None:
            unmatched_reads.append(rid)
            continue

        # Merge Fwd/Rev reads sharing the same well (or same stripped read stem) into one clone verification group
        stem = re.sub(r"[_\-\s]+(?:fwd|rev|forward|reverse|f|r|t7|t7term|cmv|bgh)$", "", rid, flags=re.IGNORECASE)
        clone_key = f"{w}:{target_ref['construct_id']}" if w else f"{stem}:{target_ref['construct_id']}"
        if clone_key not in grouped:
            grouped[clone_key] = (w or target_ref["well"], target_ref, [])
        grouped[clone_key][2].append(r)

    clone_results: list[dict[str, Any]] = []
    off_plate_wells: list[str] = []
    for clone_key, (w, ref_entry, r_list) in grouped.items():
        if w and not _well_fits_plate(w, plate_format):
            off_plate_wells.append(w)
        cid = ref_entry["construct_id"]
        if cid not in ab_map_cache:
            exp_p = translate_dna(ref_entry["reference_dna"], require_triplet=True).rstrip("*")
            ab_map_cache[cid] = _annotate_ab_positions(exp_p)
        res = verify_single_clone(
            clone_id=clone_key.split(":", 1)[0] if ":" in clone_key else clone_key,
            well=w,
            construct_id=cid,
            reference_orf_dna=ref_entry["reference_dna"],
            reads=r_list,
            ab_pos_map=ab_map_cache[cid],
        )
        clone_results.append(res)

    # Pick best recommended colony per construct_id!
    by_construct: dict[str, list[dict[str, Any]]] = {}
    for cr in clone_results:
        by_construct.setdefault(cr["construct_id"], []).append(cr)

    recommended_clones: list[dict[str, Any]] = []
    for cid, cands in by_construct.items():
        cands_sorted = sorted(
            cands,
            key=lambda x: (
                STATUS_RANK[x["status"]],
                x["coverage_pct"],
                x["dual_strand_pct"],
                x["mean_phred_q"] or 0.0,
            ),
            reverse=True,
        )
        best = cands_sorted[0]
        recommended_clones.append(
            {
                "construct_id": cid,
                "best_clone_id": best["clone_id"],
                "best_well": best["well"],
                "status": best["status"],
                "usable": best["usable_clone"],
                "colonies_tested": len(cands),
                "coverage_pct": best["coverage_pct"],
                "dual_strand_pct": best["dual_strand_pct"],
                "summary": (
                    "Exact ORF match — ready for expression"
                    if best["status"] == "PASS_EXACT"
                    else (
                        "Synonymous mutation only — protein 100% intact"
                        if best["status"] == "SILENT_MUTATION"
                        else f"No clean colony found (best: {best['status']})"
                    )
                ),
            }
        )

    status_counts = {k: sum(1 for c in clone_results if c["status"] == k) for k in STATUS_COLOR}
    usable_clones = status_counts["PASS_EXACT"] + status_counts["SILENT_MUTATION"]
    usable_constructs = sum(1 for rc in recommended_clones if rc["usable"])

    # Formula-safe CSV export
    buf = io.StringIO()
    cw = csv.writer(buf, lineterminator="\n")
    cw.writerow(["Well", "Clone_ID", "Construct_ID", "Status", "Usable", "Reads", "Coverage_pct", "DualStrand_pct", "Mean_Q", "AA_Mutations", "Silent_Mutations", "Uncovered"])
    for cr in clone_results:
        cw.writerow(
            [
                cr["well"] or "",
                sanitize_csv_cell(cr["clone_id"]),
                sanitize_csv_cell(cr["construct_id"]),
                cr["status"],
                cr["usable_clone"],
                cr["read_count"],
                cr["coverage_pct"],
                cr["dual_strand_pct"],
                "" if cr["mean_phred_q"] is None else cr["mean_phred_q"],
                sanitize_csv_cell("; ".join(m["label"] for m in cr["aa_mutations"])),
                sanitize_csv_cell("; ".join(m["label"] for m in cr["silent_mutations"])),
                sanitize_csv_cell("; ".join(cr["uncovered_ranges"])),
            ]
        )

    plate_svg = render_sanger_plate_svg(clone_results, plate_format=plate_format, title=f"{plate_name} — Sanger Verification QC")
    return {
        "plate_name": plate_name,
        "plate_format": plate_format,
        "total_reads_ingested": len(sanger_reads),
        "unmatched_reads": unmatched_reads,
        "off_plate_wells": sorted(set(off_plate_wells)),
        "clones_verified": len(clone_results),
        "usable_clones": usable_clones,
        "pass_rate_pct": round(100.0 * usable_clones / float(max(1, len(clone_results))), 1),
        "constructs_with_usable_clone": usable_constructs,
        "total_constructs_tested": len(recommended_clones),
        "status_counts": status_counts,
        "recommended_clones": recommended_clones,
        "clones": clone_results,
        "report_csv": buf.getvalue(),
        "plate_svg": plate_svg,
    }


def generate_demo_sanger_qc_fixture() -> dict[str, Any]:
    """Generate a realistic 8-well VHH clone Sanger QC demo (exact, dual-read, silent, CDR3 missense, frameshift, stop, incomplete)."""
    from seqclone.science.cloning import optimize_and_derisk_cds

    wt_vhh = (
        "QVQLVESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISWSGGSTYYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYCAADRRGYYGSGSYDYWGQGTQVTVSS"
    )
    ref_dna = optimize_and_derisk_cds(wt_vhh, host="e_coli", add_stop_codon=True)["cds_dna"]

    # Mutate specific positions deterministically to demonstrate EVERY QC classification!
    # 1. Silent mutation at codon 10 (GGG -> GGT / GGC)
    c10 = ref_dna[27:30]
    silent_dna = ref_dna[:27] + ("GGT" if c10 != "GGT" else "GGA") + ref_dna[30:]

    # 2. CDR3 missense mutation at AA pos 102 (G -> D: GGC/GGT -> GAT)
    cdr3_idx = 101 * 3  # 0-based start of residue 102
    missense_dna = ref_dna[:cdr3_idx] + "GAT" + ref_dna[cdr3_idx + 3 :]

    # 3. 1-bp deletion frameshift at bp 140
    frameshift_dna = ref_dna[:139] + ref_dna[140:]

    # 4. Premature nonsense stop codon at AA pos 45 (TAA)
    nonsense_dna = ref_dna[: 44 * 3] + "TAA" + ref_dna[45 * 3 :]

    # 5. Incomplete coverage (only covers first 240 bp)
    partial_dna = ref_dna[:240]

    expected = [
        {"well": "A1", "construct_id": "VHH_Lead_01", "cds_dna": ref_dna},
        {"well": "A2", "construct_id": "VHH_Lead_01", "cds_dna": ref_dna},
        {"well": "A3", "construct_id": "VHH_Lead_02", "cds_dna": ref_dna},
        {"well": "A4", "construct_id": "VHH_Lead_03", "cds_dna": ref_dna},
        {"well": "A5", "construct_id": "VHH_Lead_04", "cds_dna": ref_dna},
        {"well": "A6", "construct_id": "VHH_Lead_05", "cds_dna": ref_dna},
        {"well": "A7", "construct_id": "VHH_Lead_06", "cds_dna": ref_dna},
        {"well": "A8", "construct_id": "VHH_Lead_02", "cds_dna": ref_dna},
    ]

    # Dual-strand Fwd + Rev reads for A1 and A8 (with flanking vector sequence clipped automatically!)
    flank5 = "TAAGAAGGAGATATACC"
    flank3 = "GATCCGGCTGCTAACAA"
    reads_fasta = "\n".join(
        [
            f">A1_VHH_Lead_01_Fwd\n{flank5}{ref_dna[:250]}",
            f">A1_VHH_Lead_01_Rev\n{reverse_complement(ref_dna[140:] + flank3)}",
            f">A2_VHH_Lead_01_Fwd\n{flank5}{silent_dna}{flank3}",
            f">A3_VHH_Lead_02_Fwd\n{flank5}{missense_dna}{flank3}",
            f">A4_VHH_Lead_03_Fwd\n{flank5}{frameshift_dna}{flank3}",
            f">A5_VHH_Lead_04_Fwd\n{flank5}{nonsense_dna}{flank3}",
            f">A6_VHH_Lead_05_Fwd\n{flank5}{partial_dna}",
            f">A7_VHH_Lead_06_Rev\n{reverse_complement(ref_dna)}",
            f">A8_VHH_Lead_02_Fwd\n{flank5}{ref_dna[:260]}",
            f">A8_VHH_Lead_02_Rev\n{reverse_complement(ref_dna[150:] + flank3)}",
        ]
    ) + "\n"

    return {
        "plate_name": "VHH_Sanger_Demo_96",
        "expected_constructs": expected,
        "reads_fasta": reads_fasta,
    }
