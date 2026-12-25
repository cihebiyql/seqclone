"""High-speed Multi-Sequence Alignment (MSA) parser, conservation/entropy engine, AI/PLM tracks & FigMOL 3D link."""

from __future__ import annotations

import math
import re
from typing import Any
from urllib.parse import urlencode

import numpy as np

# Risler / physicochemical similarity groups used for ESPript-style red-in-frame similarity scoring
SIMILARITY_GROUPS = [
    set("ILVM"),
    set("FYW"),
    set("KRH"),
    set("DE"),
    set("NQ"),
    set("ST"),
    set("AG"),
    set("C"),
    set("P"),
]
AA_TO_GROUP: dict[str, int] = {}
for _gi, _grp in enumerate(SIMILARITY_GROUPS):
    for _aa in _grp:
        AA_TO_GROUP[_aa] = _gi

GAP_CHARS = {"-", "."}
_SS_ALLOWED = set("HETCGIBS-.")


def _clean_seq_chunk(chunk: str) -> str:
    """Remove all embedded whitespace inside sequence lines so spaces are never counted as residues."""
    return "".join(chunk.split())


def parse_msa_text(text: str, fmt: str = "auto") -> dict[str, Any]:
    """Parse FASTA, A3M (ColabFold/MMseqs2), Stockholm (.sto), or Clustal (.aln) into canonical aligned rows."""
    raw = text.replace("\r\n", "\n").strip()
    if not raw:
        raise ValueError("Empty MSA input.")

    detected = fmt.lower().strip()
    detection_reason = "explicit"
    if detected == "auto":
        first = raw.splitlines()[0].strip()
        if first.startswith("# STOCKHOLM"):
            detected = "stockholm"
            detection_reason = "stockholm_header"
        elif first.upper().startswith("CLUSTAL") or first.upper().startswith("MUSCLE"):
            detected = "clustal"
            detection_reason = "clustal_header"
        elif first.startswith(">"):
            # Structural A3M detection (never conflate soft-masked lowercase FASTA with A3M!)
            raw_recs: list[str] = []
            buf_r: list[str] = []
            for ln in raw.splitlines():
                s = ln.strip()
                if not s or s.startswith(";"):
                    continue
                if s.startswith(">"):
                    if buf_r:
                        raw_recs.append("".join(buf_r))
                        buf_r = []
                else:
                    buf_r.append(_clean_seq_chunk(s))
            if buf_r:
                raw_recs.append("".join(buf_r))

            any_lower = any(any("a" <= ch <= "z" for ch in r) for r in raw_recs)
            if not any_lower or not raw_recs:
                detected = "fasta"
                detection_reason = "uppercase_fasta"
            else:
                query_has_lower = any("a" <= ch <= "z" for ch in raw_recs[0])
                raw_lens = {len(r) for r in raw_recs}
                stripped_lens = {sum(1 for ch in r if not ("a" <= ch <= "z")) for r in raw_recs}
                if (not query_has_lower) and len(raw_lens) > 1 and len(stripped_lens) == 1 and next(iter(stripped_lens)) > 0:
                    detected = "a3m"
                    detection_reason = "structural_a3m_lowercase_insertions"
                elif len(raw_lens) == 1:
                    detected = "fasta"
                    detection_reason = "soft_masked_equal_length_fasta"
                else:
                    raise ValueError(
                        "Ambiguous alignment: sequences contain lowercase letters with unequal lengths that do not "
                        "equalize after stripping lowercase insertions. Specify fmt='a3m' or fmt='fasta' explicitly."
                    )
        else:
            detected = "fasta"
            detection_reason = "fallback_fasta"

    records: list[tuple[str, str]] = []
    if detected in ("fasta", "a3m"):
        cur_id: str | None = None
        buf: list[str] = []
        for line in raw.splitlines():
            s = line.strip()
            if not s or s.startswith(";"):
                continue
            if s.startswith(">"):
                if cur_id is not None:
                    records.append((cur_id, "".join(buf)))
                tokens = s[1:].strip().split()
                cur_id = tokens[0] if tokens else f"seq_{len(records) + 1}"
                buf = []
            else:
                chunk = _clean_seq_chunk(s)
                if detected == "a3m":
                    chunk = "".join(ch for ch in chunk if not ("a" <= ch <= "z"))
                buf.append(chunk.upper())
        if cur_id is not None:
            records.append((cur_id, "".join(buf)))
    elif detected == "stockholm":
        seq_map: dict[str, list[str]] = {}
        order: list[str] = []
        for line in raw.splitlines():
            s = line.strip()
            if not s or s.startswith("#") or s == "//":
                continue
            parts = s.split()
            if len(parts) >= 2:
                sid, chunk = parts[0], parts[1].replace(".", "-").upper()
                if sid not in seq_map:
                    seq_map[sid] = []
                    order.append(sid)
                seq_map[sid].append(chunk)
        records = [(sid, "".join(seq_map[sid])) for sid in order]
    elif detected == "clustal":
        seq_map = {}
        order = []
        for line in raw.splitlines()[1:]:
            if not line.strip() or line[0].isspace():
                continue
            parts = line.strip().split()
            if len(parts) >= 2 and re.match(r"^[A-Za-z0-9_./|:-]+$", parts[0]):
                sid, chunk = parts[0], parts[1].upper()
                if sid not in seq_map:
                    seq_map[sid] = []
                    order.append(sid)
                seq_map[sid].append(chunk)
        records = [(sid, "".join(seq_map[sid])) for sid in order]
    else:
        raise ValueError(f"Unsupported MSA format: {fmt}")

    if not records:
        raise ValueError("No sequences parsed from MSA input.")

    lengths = [len(seq) for _, seq in records]
    max_len = max(lengths)
    if max_len == 0:
        raise ValueError("Parsed alignment has 0 columns (check if all characters were stripped in A3M mode).")

    padded_rows = sum(1 for ln in lengths if ln < max_len)
    aligned = [{"id": sid, "sequence": seq.ljust(max_len, "-")} for sid, seq in records]
    return {
        "format": detected,
        "format_detection": {"detected": detected, "reason": detection_reason},
        "num_sequences": len(aligned),
        "alignment_length": max_len,
        "padded_rows": padded_rows,
        "records": aligned,
    }


def _validate_numeric_track(
    name: str,
    values: list[float] | None,
    aln_len: int,
    lo: float,
    hi: float,
) -> list[float]:
    if not values:
        return []
    if len(values) != aln_len:
        raise ValueError(
            f"Track '{name}' length ({len(values)}) does not match alignment length ({aln_len})."
        )
    out: list[float] = []
    for idx, v in enumerate(values):
        fv = float(v)
        if not math.isfinite(fv) or fv < lo or fv > hi:
            raise ValueError(f"Track '{name}' value {v!r} at index {idx} outside [{lo}, {hi}].")
        out.append(round(fv, 3))
    return out


def analyze_msa(
    text: str,
    fmt: str = "auto",
    secondary_structure: str | None = None,
    plddt_track: list[float] | None = None,
    esmc_entropy_track: list[float] | None = None,
    mpnn_recovery_track: list[float] | None = None,
    cdr_ranges: list[dict[str, Any]] | None = None,
    similarity_threshold: float = 0.70,
    max_preview_sequences: int = 500,
) -> dict[str, Any]:
    """Vectorized MSA statistics supporting 10,000+ sequences in milliseconds."""
    if not (0.0 < similarity_threshold <= 1.0):
        raise ValueError(f"similarity_threshold must be in (0, 1], got {similarity_threshold}.")
    if max_preview_sequences < 1:
        raise ValueError(f"max_preview_sequences must be >= 1, got {max_preview_sequences}.")

    parsed = parse_msa_text(text, fmt=fmt)
    records = parsed["records"]
    n_seq = len(records)
    aln_len = parsed["alignment_length"]

    # Validate optional tracks before heavy computation
    ss_norm = _clean_seq_chunk(secondary_structure or "").upper()
    if ss_norm:
        bad_ss = sorted({c for c in ss_norm if c not in _SS_ALLOWED})
        if bad_ss:
            raise ValueError(f"Secondary structure track contains invalid symbol(s) {bad_ss}. Allowed: H, E, T, C, G, I, B, S, -.")
        # Normalize DSSP 8-state codes to 4-state ESPript (G/I->H, B->E, S/-/.->C)
        ss_norm = ss_norm.translate(str.maketrans("GIBS-.", "HHECCC"))
        if len(ss_norm) < aln_len:
            ss_norm = ss_norm.ljust(aln_len, "C")
        elif len(ss_norm) > aln_len:
            ss_norm = ss_norm[:aln_len]

    valid_plddt = _validate_numeric_track("plddt_track", plddt_track, aln_len, 0.0, 100.0)
    valid_esmc = _validate_numeric_track("esmc_entropy_track", esmc_entropy_track, aln_len, 0.0, 1.0)
    valid_mpnn = _validate_numeric_track("mpnn_recovery_track", mpnn_recovery_track, aln_len, 0.0, 1.0)

    mat = np.frombuffer("".join(r["sequence"] for r in records).encode("ascii", errors="replace"), dtype=np.uint8).reshape(
        n_seq, aln_len
    )

    consensus_chars: list[str] = []
    conservation: list[float] = []
    shannon_entropy: list[float] = []
    gap_fraction: list[float] = []
    espript_class: list[str] = []

    gap_code = ord("-")
    dot_code = ord(".")
    group_lut = np.full(128, -1, dtype=np.int16)
    for aa, gid in AA_TO_GROUP.items():
        group_lut[ord(aa)] = gid

    for col_i in range(aln_len):
        col = mat[:, col_i]
        is_gap = (col == gap_code) | (col == dot_code)
        g_cnt = int(np.sum(is_gap))
        g_frac = g_cnt / float(n_seq)
        gap_fraction.append(round(g_frac, 3))
        non_gap = col[~is_gap]
        if len(non_gap) == 0:
            consensus_chars.append("-")
            conservation.append(0.0)
            shannon_entropy.append(0.0)
            espript_class.append("none")
            continue

        vals, counts = np.unique(non_gap, return_counts=True)
        top_idx = int(np.argmax(counts))
        top_char = chr(int(vals[top_idx]))
        top_count = int(counts[top_idx])
        top_freq = float(top_count) / float(n_seq)
        top_nongap_freq = float(top_count) / float(len(non_gap))

        probs = counts.astype(float) / float(len(non_gap))
        ent = min(1.0, float(-np.sum(probs * np.log2(probs))) / math.log2(20.0))
        shannon_entropy.append(round(ent, 3))

        safe_codes = np.minimum(non_gap, 127)
        g_ids = group_lut[safe_codes]
        valid_g = g_ids[g_ids >= 0]
        if len(valid_g) > 0:
            _, g_counts = np.unique(valid_g, return_counts=True)
            grp_sim = float(np.max(g_counts)) / float(n_seq)
        else:
            grp_sim = top_freq

        consensus_chars.append(top_char if top_freq >= 0.35 else top_char.lower())
        conservation.append(round(top_freq, 3))

        if top_count == n_seq and g_cnt == 0:
            espript_class.append("strict")
        elif (grp_sim >= similarity_threshold and g_frac <= 0.25) or (top_nongap_freq >= 0.85 and g_frac <= 0.15):
            espript_class.append("similar")
        else:
            espript_class.append("none")

    ref_row = mat[0]
    ref_valid = (ref_row != gap_code) & (ref_row != dot_code)
    ref_len = max(1, int(np.sum(ref_valid)))
    matches = np.sum((mat == ref_row[None, :]) & ref_valid[None, :], axis=1)
    identities = [round(100.0 * float(m) / float(ref_len), 1) for m in matches]

    master_seq_pos: list[int | None] = []
    pos_cursor = 0
    for ch in records[0]["sequence"]:
        if ch in GAP_CHARS:
            master_seq_pos.append(None)
        else:
            pos_cursor += 1
            master_seq_pos.append(pos_cursor)

    auto_cdrs = cdr_ranges
    if auto_cdrs is None:
        from seqclone.science.antibody import number_antibody_sequence

        master_ungapped = records[0]["sequence"].replace("-", "").replace(".", "")
        try:
            ab = number_antibody_sequence(master_ungapped, scheme="imgt")
            auto_cdrs = ab["cdrs"] if ab["is_antibody"] else []
        except ValueError:
            auto_cdrs = []

    esmc_provenance = "user_esmc_track" if valid_esmc else "msa_entropy_proxy"
    effective_esmc = valid_esmc if valid_esmc else [round(1.0 - e, 3) for e in shannon_entropy]

    mean_id = round(float(np.mean(identities[1:])) if len(identities) > 1 else 100.0, 1)
    strict_cnt = sum(1 for c in espript_class if c == "strict")
    similar_cnt = sum(1 for c in espript_class if c == "similar")

    return {
        "format": parsed["format"],
        "padded_rows": parsed["padded_rows"],
        "num_sequences": n_seq,
        "alignment_length": aln_len,
        "mean_identity_to_master_pct": mean_id,
        "strict_conserved_columns": strict_cnt,
        "similar_columns": similar_cnt,
        "consensus": "".join(consensus_chars),
        "conservation": conservation,
        "shannon_entropy": shannon_entropy,
        "gap_fraction": gap_fraction,
        "espript_class": espript_class,
        "master_seq_positions": master_seq_pos,
        "tracks_provenance": {
            "secondary_structure": "user_supplied" if ss_norm else "none",
            "plddt": "user_supplied" if valid_plddt else "none",
            "esmc_conservation": esmc_provenance,
            "mpnn_recovery": "user_supplied" if valid_mpnn else "none",
        },
        "tracks": {
            "secondary_structure": ss_norm,
            "plddt": valid_plddt,
            "esmc_conservation": effective_esmc,
            "mpnn_recovery": valid_mpnn,
            "cdrs": auto_cdrs,
        },
        "sequences": [
            {
                "index": i,
                "id": records[i]["id"],
                "identity_pct": identities[i],
                "sequence": records[i]["sequence"],
            }
            for i in range(min(n_seq, max_preview_sequences))
        ],
        "truncated_preview": n_seq > max_preview_sequences,
    }


def build_figmol_3d_deep_link(
    chain: str,
    residue_seq: int,
    structure_path: str | None = None,
    figmol_base_url: str = "http://127.0.0.1:8765",
) -> dict[str, Any]:
    """Generate both an HTTP deep link and equivalent MCP/NL instruction to focus a residue in FigMOL Studio."""
    clean_chain = re.sub(r"[^A-Za-z0-9]", "", chain or "A")[:4] or "A"
    params: dict[str, str] = {"focus": f"{clean_chain}:{int(residue_seq)}"}
    if structure_path:
        params["structure"] = structure_path
    url = f"{figmol_base_url.rstrip('/')}/?{urlencode(params)}"
    return {
        "chain": clean_chain,
        "auth_seq_id": int(residue_seq),
        "deep_link_url": url,
        "figmol_nl_command": f"高亮残基 {clean_chain}:{int(residue_seq)}",
        "figmol_mcp_call": {
            "server": "figmol",
            "tool": "natural_language_edit",
            "arguments": {"instruction": f"highlight residue {clean_chain}:{int(residue_seq)}"},
        },
    }


def generate_benchmark_msa_fasta(num_sequences: int = 10000, length: int = 120, seed: int = 42) -> str:
    """Generate a realistic synthetic MSA benchmark (e.g. 10,000 sequences) for Web Canvas 60fps stress testing."""
    rng = np.random.default_rng(seed)
    alphabet = np.array(list("ACDEFGHIKLMNPQRSTVWY"))
    base = list(
        "QVQLVESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISWSGGSTYYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYCAADRRGYYGSGSYDYWGQGTQVTV"
    )
    if length <= len(base):
        master = np.array(base[:length])
    else:
        extra = rng.choice(alphabet, size=length - len(base))
        master = np.concatenate([np.array(base), extra])

    conserved_mask = np.zeros(length, dtype=bool)
    for pos in (0, 2, 3, 21, 35, 36, 46, 77, 91, 92, 95, 108, 109, 111):
        if pos < length:
            conserved_mask[pos] = True

    lines = [f">Master_VHH_0\n{''.join(master.tolist())}"]
    mut_rate = 0.14
    for i in range(1, num_sequences):
        arr = master.copy()
        muts = (rng.random(length) < mut_rate) & (~conserved_mask)
        n_mut = int(np.sum(muts))
        if n_mut > 0:
            arr[muts] = rng.choice(alphabet, size=n_mut)
        lines.append(f">Variant_{i:05d}\n{''.join(arr.tolist())}")
    return "\n".join(lines) + "\n"
