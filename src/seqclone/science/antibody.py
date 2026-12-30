"""Commercial-compliant Antibody / VHH Numbering & CDR Annotation Engine.

License compliance:
  - IMGT germline/CDR boundary definitions (CC BY-4.0 effective 2026-07-01)
  - Optional dynamic adapter for ANARCI (BSD-3-Clause) and AbNumber (MIT) when installed
  - Clean-room Ig-fold validated IMGT / Chothia / Kabat engine branching explicitly on Heavy (VH/VHH) vs Light (VL)
    with true IMGT VHH FR2/FR4 hallmark discrimination, N-terminal leader & C-terminal constant-region boundary clipping,
    ultra-long CDR3 symmetrical IMGT numbering (111.x / 112.x), and FR4 truncation recovery
  - STRICTLY excludes AntPack (ASL non-commercial) and RIOT (CC BY-NC 4.0)
"""

from __future__ import annotations

import importlib.util
import math
import re
from collections import Counter
from typing import Any, Literal

from seqclone.science.germline_pssm import evaluate_germline_and_humanness

CANONICAL_AA = set("ACDEFGHIKLMNPQRSTVWY")
_VALID_SCHEMES = {"imgt", "chothia", "kabat"}

# Conserved FR2 Trp41 motif (Heavy: WVRQ/WIRQ/WFRQ/WYRQ/WVKQ/WLKQ/WLRQ; Light: WYQQ/WYLQ/WFQQ/WLQQ/WYQR/WYRQ)
_FR2_TRP_STRICT_RE = re.compile(r"W[VIFYLMACST][RQLKHV][QKE]")
_FR2_TRP_RELAXED_RE = re.compile(r"W[A-Z][RQLKHV][QKE]")

# Canonical FR3 beta-strand D/E anchor motifs
_HEAVY_FR3_ANCHOR_RE = re.compile(r"[RKQ][FVILMY][TSAN][ILVMF]")
_LIGHT_FR3_GVP_RE = re.compile(r"G[VI][PS][DSA]RFSG|G[VI][PS][DN]RFS|RFSGS[KG]SG")

# J-region motifs in descending confidence order
_J_TIER1_RE = re.compile(r"([WF])G[A-Z]G(?=T[A-Z][VLIKM])")
_J_TIER2_VHH_RE = re.compile(r"([RQKL])G[A-Z]G(?=T[QKLAM][VLIK])")
_J_TIER3_RE = re.compile(r"([WF])G[A-Z]G")


def detect_antibody_backends() -> dict[str, dict[str, Any]]:
    """Probe commercial-safe antibody numbering libraries (never AntPack or RIOT)."""
    return {
        "anarci": {"installed": importlib.util.find_spec("anarci") is not None, "license": "BSD-3-Clause"},
        "abnumber": {"installed": importlib.util.find_spec("abnumber") is not None, "license": "MIT"},
        "clean_room_imgt_anchors": {"installed": True, "license": "MIT + IMGT CC-BY-4.0"},
    }


def _validate_protein_sequence(sequence: str) -> str:
    """Strictly validate a plain amino-acid sequence (rejects FASTA headers, punctuation, digits & non-canonical AAs)."""
    if not isinstance(sequence, str) or not sequence.strip():
        raise ValueError("Antibody sequence must be a non-empty amino acid string.")
    if ">" in sequence:
        raise ValueError(
            "FASTA header '>' detected. Pass a single amino acid sequence without FASTA headers to number_antibody_sequence."
        )
    cleaned = re.sub(r"\s+", "", sequence).upper()
    bad = sorted({c for c in cleaned if c not in CANONICAL_AA})
    if bad:
        raise ValueError(
            f"Sequence contains invalid or ambiguous residue character(s) {bad}. "
            "Only the 20 canonical amino acids (ACDEFGHIKLMNPQRSTVWY) are accepted."
        )
    return cleaned


def _classify_heavy_vh_vs_vhh(seq: str, trp41: int, j_pos: int = -1) -> tuple[str, dict[str, Any]]:
    """Classify Heavy chain as VH vs camelid VHH using canonical IMGT FR2 hallmarks (42, 49, 50, 52) & camelid FR4."""
    if trp41 + 11 >= len(seq):
        return "VH", {"hallmark_hits": 0, "matched": [], "residues": {}}
    p42 = seq[trp41 + 1]
    p49 = seq[trp41 + 8]
    p50 = seq[trp41 + 9]
    p52 = seq[trp41 + 11]

    hits: list[str] = []
    if p42 in ("F", "Y"):
        hits.append(f"42:{p42}")
    if p49 in ("E", "Q", "D"):
        hits.append(f"49:{p49}")
    if p50 in ("R", "C"):
        hits.append(f"50:{p50}")
    if p52 in ("G", "F", "L", "S"):
        hits.append(f"52:{p52}")

    # VH-like camelid VHH (e.g. Ty1 6ZXN: WVRQAPGKGPEWVS ... RGQGTQVTVSS) carries non-Trp J118 (R/Q/K/L) + FR4 Q123
    fr4_slice = seq[j_pos : j_pos + 11] if j_pos >= 0 else ""
    camelid_j118 = bool(fr4_slice) and fr4_slice[0] in ("R", "Q", "K", "L")
    camelid_q123 = len(fr4_slice) >= 6 and fr4_slice[5] == "Q"
    if camelid_j118 and camelid_q123:
        hits.append(f"118:{fr4_slice[0]}")
        hits.append("123:Q")
        if p50 == "P":
            hits.append("50:P")

    has_core = any(h.startswith(("49:", "50:", "52:", "118:")) for h in hits)
    is_vhh = len(hits) >= 2 and has_core
    return ("VHH" if is_vhh else "VH"), {
        "hallmark_hits": len(hits),
        "matched": hits,
        "residues": {"IMGT42": p42, "IMGT49": p49, "IMGT50": p50, "IMGT52": p52},
    }


def _normalize_external_chain_type(raw_chain_type: str, seq: str) -> str:
    up = str(raw_chain_type).strip().upper()
    if up in ("K", "L", "VL", "KAPPA", "LAMBDA"):
        return "VL"
    if up in ("H", "VH", "VHH"):
        # Distinguish VH vs VHH consistently even when an external HMM backend returns generic 'H'
        m = _FR2_TRP_STRICT_RE.search(seq, 25, min(len(seq), 85))
        if m:
            ctype, _ = _classify_heavy_vh_vs_vhh(seq, m.start())
            return ctype
        return "VH"
    return up or "unknown"


def _try_abnumber(sequence: str, scheme: str) -> dict[str, Any] | None:
    if importlib.util.find_spec("abnumber") is None:
        return None
    try:
        from abnumber import Chain

        chain = Chain(sequence, scheme=scheme)
        numbering: list[dict[str, Any]] = []
        region_spans: dict[str, list[int]] = {}
        for pos_idx, (pos, aa) in enumerate(chain, start=1):
            reg = str(pos.get_region()).upper()
            numbering.append({"seq_pos": pos_idx, "number": str(pos), "aa": aa, "region": reg})
            if reg in ("CDR1", "CDR2", "CDR3"):
                region_spans.setdefault(reg, []).append(pos_idx)
        cdrs = []
        for name in ("CDR1", "CDR2", "CDR3"):
            idxs = region_spans.get(name, [])
            if idxs:
                s_p, e_p = min(idxs), max(idxs)
                cdrs.append(
                    {
                        "name": name,
                        "start": s_p,
                        "end": e_p,
                        "length": e_p - s_p + 1,
                        "sequence": "".join(numbering[i - 1]["aa"] for i in range(s_p, e_p + 1)),
                    }
                )
        v_range = {"start": 1, "end": len(numbering)}
        res_out: dict[str, Any] = {
            "is_antibody": True,
            "chain_type": _normalize_external_chain_type(chain.chain_type, sequence),
            "scheme": scheme,
            "backend": "abnumber_anarci_bsd3",
            "approximate_numbering": False,
            "numbering_policy": f"HMM-backed {scheme.upper()} via AbNumber/ANARCI",
            "fr4_truncated": False,
            "v_domain_range": v_range,
            "cdrs": cdrs,
            "numbering": numbering,
        }
        if scheme == "imgt":
            res_out["germline_analysis"] = evaluate_germline_and_humanness(
                numbering, chain_type=res_out["chain_type"], cdrs=cdrs
            )
        return res_out
    except Exception:
        return None


def _try_anarci(sequence: str, scheme: str) -> dict[str, Any] | None:
    """Invoke ANARCI (BSD-3-Clause) directly when installed without AbNumber."""
    if importlib.util.find_spec("anarci") is None:
        return None
    try:
        from anarci import anarci as run_anarci

        numbered, alignment_details, _ = run_anarci([("query", sequence)], scheme=scheme, output=False)
        if not numbered or not numbered[0]:
            return None
        domain_num, _start, _end = numbered[0][0]
        raw_ct = alignment_details[0][0].get("chain_type", "H") if alignment_details and alignment_details[0] else "H"
        chain_type = _normalize_external_chain_type(raw_ct, sequence)
        numbering: list[dict[str, Any]] = []
        region_spans: dict[str, list[int]] = {}
        seq_pos = 0
        for (pos_i, ins), aa in domain_num:
            if aa == "-":
                continue
            seq_pos += 1
            num_lbl = f"{pos_i}{ins.strip()}" if ins and ins.strip() else str(pos_i)
            if scheme == "imgt":
                if pos_i <= 26:
                    reg = "FR1"
                elif pos_i <= 38:
                    reg = "CDR1"
                elif pos_i <= 55:
                    reg = "FR2"
                elif pos_i <= 65:
                    reg = "CDR2"
                elif pos_i <= 104:
                    reg = "FR3"
                elif pos_i <= 117:
                    reg = "CDR3"
                else:
                    reg = "FR4"
            else:
                if chain_type == "VL":
                    if pos_i < 24:
                        reg = "FR1"
                    elif pos_i <= 34:
                        reg = "CDR1"
                    elif pos_i < 50:
                        reg = "FR2"
                    elif pos_i <= 56:
                        reg = "CDR2"
                    elif pos_i < 89:
                        reg = "FR3"
                    elif pos_i <= 97:
                        reg = "CDR3"
                    else:
                        reg = "FR4"
                else:
                    c1_s, c1_e = (26, 32) if scheme == "chothia" else (31, 35)
                    c2_s, c2_e = (52, 56) if scheme == "chothia" else (50, 65)
                    if pos_i < c1_s:
                        reg = "FR1"
                    elif pos_i <= c1_e:
                        reg = "CDR1"
                    elif pos_i < c2_s:
                        reg = "FR2"
                    elif pos_i <= c2_e:
                        reg = "CDR2"
                    elif pos_i < 95:
                        reg = "FR3"
                    elif pos_i <= 102:
                        reg = "CDR3"
                    else:
                        reg = "FR4"
            numbering.append({"seq_pos": seq_pos, "number": num_lbl, "aa": aa, "region": reg})
            if reg in ("CDR1", "CDR2", "CDR3"):
                region_spans.setdefault(reg, []).append(seq_pos)
        cdrs = []
        for name in ("CDR1", "CDR2", "CDR3"):
            idxs = region_spans.get(name, [])
            if idxs:
                s_p, e_p = min(idxs), max(idxs)
                cdrs.append(
                    {
                        "name": name,
                        "start": s_p,
                        "end": e_p,
                        "length": e_p - s_p + 1,
                        "sequence": "".join(numbering[i - 1]["aa"] for i in range(s_p, e_p + 1)),
                    }
                )
        v_range = {"start": 1, "end": len(numbering)}
        res_out: dict[str, Any] = {
            "is_antibody": True,
            "chain_type": chain_type,
            "scheme": scheme,
            "backend": "anarci_bsd3",
            "approximate_numbering": False,
            "numbering_policy": f"HMM-backed {scheme.upper()} via ANARCI",
            "fr4_truncated": False,
            "v_domain_range": v_range,
            "cdrs": cdrs,
            "numbering": numbering,
        }
        if scheme == "imgt":
            res_out["germline_analysis"] = evaluate_germline_and_humanness(
                numbering, chain_type=chain_type, cdrs=cdrs
            )
        return res_out
    except Exception:
        return None


def _score_cys23_trp41_pair(seq: str, c_idx: int, w_idx: int) -> float:
    """Score a candidate (Cys23, Trp41) pair using conserved FR1 beta-strand B and FR2 motifs."""
    score = 0.0
    dist = w_idx - c_idx
    if 12 <= dist <= 18:
        score += 3.0
    elif 11 <= dist <= 22:
        score += 1.5
    else:
        score -= 2.0

    # Canonical FR1 tripeptide ending at Cys23 (LSC/VSC/ITC/ISC/VTC/FSC/LTC/KSC/CTC/TGC)
    tri = seq[max(0, c_idx - 2) : c_idx + 1]
    if len(tri) == 3:
        if tri[2] == "C" and tri[1] in ("S", "T", "A", "K", "R", "V", "I", "L", "F"):
            score += 2.0
        if tri[0] in ("L", "V", "I", "T", "S", "F", "M", "K", "R"):
            score += 1.5
        if tri in ("LSC", "VSC", "ITC", "ISC", "VTC", "FSC", "LTC", "KSC", "MSC", "TSC", "ATC", "CTC", "RVC", "KTC", "ASC"):
            score += 3.5

    # Strict FR2 Trp41 motif + conserved FR2 Pro/Gly downstream
    if _FR2_TRP_STRICT_RE.match(seq, w_idx):
        score += 3.0
    if w_idx + 12 < len(seq):
        fr2_tail = seq[w_idx + 1 : w_idx + 13]
        if any(p in fr2_tail[3:7] for p in ("P", "T", "S")):
            score += 1.5
        if "G" in fr2_tail[5:10]:
            score += 2.0
        if any(h in fr2_tail[8:12] for h in ("L", "I", "V", "W", "F", "M", "E", "R")):
            score += 1.5
    # Slight preference for canonical V-domain start (Cys23 near 21..25) over deep shifted positions when tied
    if 18 <= c_idx <= 27:
        score += 1.2
    return score


def _score_cys104(seq: str, idx: int) -> float:
    """Score candidate Cys104 using conserved Ig beta-strand F motif `[DE][STAGDN][AVIGLM][VIMFYL][YF][YF]C`."""
    if idx < 6 or seq[idx] != "C":
        return -10.0
    w = seq[idx - 6 : idx + 1]  # 7 chars ending with C
    s = 0.0
    if w[5] in ("Y", "F", "H"):
        s += 3.0
    else:
        return -10.0
    if w[4] in ("Y", "F", "V", "L", "I", "T", "M", "H", "C"):
        s += 2.5
    if w[3] in ("V", "I", "M", "L", "F", "A", "T"):
        s += 1.5
    if w[2] in ("A", "V", "I", "G", "T", "L", "F", "S"):
        s += 1.5
    if w[1] in ("T", "S", "A", "D", "N", "E", "G", "V"):
        s += 1.5
    if w[0] in ("D", "E", "N", "Q"):
        s += 2.0
    return s


def _ig_fold_validation_score(
    seq: str,
    v_start: int,
    cys23: int,
    trp41: int,
    cys104: int,
    j_pos: int,
    fr4_end: int,
    fr4_truncated: bool,
) -> tuple[int, dict[str, Any]]:
    """Verify genuine Ig variable-domain composition & conserved framework hallmarks (blocks poly-A / synthetic decoys)."""
    v_domain = seq[v_start:fr4_end]
    v_len = max(1, len(v_domain))
    counts = Counter(v_domain)
    distinct_aa = len(counts)
    max_aa_frac = max(counts.values()) / float(v_len)
    shannon_bits = -sum((c / v_len) * math.log2(c / v_len) for c in counts.values())

    checks: dict[str, bool | None] = {}
    checks["aa_diversity"] = distinct_aa >= 13 and max_aa_frac <= 0.24 and shannon_bits >= 3.25
    checks["spacing_valid"] = (11 <= (trp41 - cys23) <= 24) and (42 <= (cys104 - trp41) <= 75) and (4 <= (j_pos - cys104) <= 70)

    # FR1 conserved Gly/Pro/Ser/Thr/Val structural residues + Ig beta-strand A/B profile before Cys23
    fr1_seg = seq[v_start:cys23]
    checks["fr1_conserved"] = (
        len(fr1_seg) >= 12
        and sum(fr1_seg.count(x) for x in ("G", "S", "T", "P", "V", "L", "Q", "E")) >= int(len(fr1_seg) * 0.50)
        and (cys23 >= 2 and seq[cys23 - 1] in ("S", "T", "A", "K", "R", "V", "I", "L", "F"))
        and ("G" in fr1_seg or "P" in fr1_seg)
    )

    # FR2 conserved Pro/Gly/hydrophobic fold core + canonical Q at Trp41+3
    fr2_seg = seq[trp41 : min(len(seq), trp41 + 14)]
    checks["fr2_pro_gly"] = (
        len(fr2_seg) >= 10
        and fr2_seg[3] in ("Q", "K", "E")
        and ("P" in fr2_seg[3:8] or "T" in fr2_seg[3:8])
        and ("G" in fr2_seg[5:11] or "S" in fr2_seg[5:11])
    )
    checks["fr2_hydrophobic"] = len(fr2_seg) >= 12 and any(c in fr2_seg[9:13] for c in ("L", "I", "V", "W", "F", "M", "Y"))

    # FR3 conserved strand D/E anchor (RFTI/RVTI/KATL or GVPSRFS/GIPDRFS/RFSGS)
    fr3_seg = seq[trp41 + 14 : cys104]
    checks["fr3_anchor_motif"] = bool(_HEAVY_FR3_ANCHOR_RE.search(fr3_seg) or _LIGHT_FR3_GVP_RE.search(fr3_seg))

    # FR3 strand F conserved motif before Cys104
    checks["fr3_strand_f"] = _score_cys104(seq, cys104) >= 8.5

    # FR3 conserved Leu/Ile/Val/Met/Phe hydrophobic core ~10..20 aa before Cys104
    fr3_core = seq[max(trp41 + 14, cys104 - 22) : max(trp41 + 14, cys104 - 8)]
    checks["fr3_hydrophobic_core"] = sum(fr3_core.count(x) for x in ("L", "I", "V", "M", "F", "S", "T")) >= 4

    # FR4 beta-strand G (`TxV` / `TxL` / `TxI` / `TKxE`) — excluded from denominator when FR4 is truncated
    # so missing FR4 evidence NEVER awards a free pass or lowers the required validation threshold.
    fr4_seg = seq[j_pos:fr4_end]
    checks["fr4_strand_g"] = None if fr4_truncated else bool(re.search(r"T[A-Z][VLIKM]|K[VLI][ED][IL]", fr4_seg))

    applicable_checks = {k: v for k, v in checks.items() if v is not None}
    passed = sum(1 for v in applicable_checks.values() if v)
    max_applicable = len(applicable_checks)
    min_required = math.ceil(7 * max_applicable / len(checks))
    return passed, {
        "score": passed,
        "max_score": max_applicable,
        "min_required": min_required,
        "applicable_checks": list(applicable_checks.keys()),
        "distinct_aa": distinct_aa,
        "shannon_bits": round(shannon_bits, 2),
        "max_aa_fraction": round(max_aa_frac, 3),
        "checks": checks,
    }


def _imgt_symmetrical_loop(start_num: int, end_num: int, length: int) -> list[str]:
    """Official IMGT symmetrical gap/insertion numbering for CDR1 (27-38), CDR2 (56-65), CDR3 (105-117)."""
    span = end_num - start_num + 1
    if length <= 0:
        return []
    if length <= span:
        left_n = math.ceil(length / 2)
        right_n = length - left_n
        left_nums = [str(start_num + k) for k in range(left_n)]
        right_nums = [str(end_num - right_n + 1 + k) for k in range(right_n)]
        return left_nums + right_nums

    # Insertions placed symmetrically around the midpoint (e.g. 111.1, 111.2, ..., 112.2, 112.1 for CDR3)
    mid_left = start_num + (span - 1) // 2  # 32 for CDR1, 60 for CDR2, 111 for CDR3
    mid_right = mid_left + 1                # 33 for CDR1, 61 for CDR2, 112 for CDR3
    extra = length - span
    ins_left_n = math.ceil(extra / 2)
    ins_right_n = extra - ins_left_n

    out = [str(n) for n in range(start_num, mid_left + 1)]
    out.extend(f"{mid_left}.{k}" for k in range(1, ins_left_n + 1))
    out.extend(f"{mid_right}.{k}" for k in range(ins_right_n, 0, -1))
    out.extend(str(n) for n in range(mid_right, end_num + 1))
    return out


def _kabat_insert_labels(base_num: int, count: int) -> list[str]:
    """Generate standard Kabat/Chothia insertion labels: A, B, ..., Z, AA, AB, ..."""
    labels: list[str] = []
    for k in range(count):
        if k < 26:
            suf = chr(ord("A") + k)
        else:
            suf = chr(ord("A") + (k // 26) - 1) + chr(ord("A") + (k % 26))
        labels.append(f"{base_num}{suf}")
    return labels


def _assign_imgt_numbering(
    seq: str,
    v_start: int,
    cys23: int,
    trp41: int,
    cys104: int,
    j_pos: int,
    fr4_end: int,
    cdr1_s: int,
    cdr1_e: int,
    cdr2_s: int,
    cdr2_e: int,
    cdr3_s: int,
    cdr3_e: int,
) -> list[dict[str, Any]]:
    """Assign authentic IMGT residue numbers across FR1..FR4 with LEADER_OR_NTAG and C_REGION_OR_TAG separation."""
    out: list[dict[str, Any]] = []

    # Pre-V-domain leader / N-tag
    for i in range(0, v_start):
        out.append({"seq_pos": i + 1, "number": f"N-{v_start - i}", "aa": seq[i], "region": "LEADER_OR_NTAG"})

    # FR1 up to Cys23 (1..23, inserting standard IMGT pos 10 gap when 21 residues precede Cys23)
    pre_cys = cys23 - v_start
    if pre_cys == 21:
        fr1_pre_nums = [str(n) for n in range(1, 10)] + [str(n) for n in range(11, 23)]
    elif pre_cys == 22:
        fr1_pre_nums = [str(n) for n in range(1, 23)]
    elif pre_cys < 21:
        fr1_pre_nums = [str(23 - pre_cys + k) for k in range(pre_cys)]
    else:
        fr1_pre_nums = [str(k + 1) for k in range(22)] + [f"22.{k + 1}" for k in range(pre_cys - 22)]
    for offset, num_s in enumerate(fr1_pre_nums):
        idx = v_start + offset
        out.append({"seq_pos": idx + 1, "number": num_s, "aa": seq[idx], "region": "FR1"})

    # Cys23 + FR1 24..26
    for idx in range(cys23, cdr1_s):
        out.append({"seq_pos": idx + 1, "number": str(23 + (idx - cys23)), "aa": seq[idx], "region": "FR1"})

    # CDR1 (27..38 symmetrical)
    cdr1_nums = _imgt_symmetrical_loop(27, 38, cdr1_e - cdr1_s)
    for offset, num_s in enumerate(cdr1_nums):
        idx = cdr1_s + offset
        out.append({"seq_pos": idx + 1, "number": num_s, "aa": seq[idx], "region": "CDR1"})

    # FR2 (39..55 anchored strictly at Trp41 = 41)
    for idx in range(cdr1_e, cdr2_s):
        out.append({"seq_pos": idx + 1, "number": str(41 + (idx - trp41)), "aa": seq[idx], "region": "FR2"})

    # CDR2 (56..65 symmetrical)
    cdr2_nums = _imgt_symmetrical_loop(56, 65, cdr2_e - cdr2_s)
    for offset, num_s in enumerate(cdr2_nums):
        idx = cdr2_s + offset
        out.append({"seq_pos": idx + 1, "number": num_s, "aa": seq[idx], "region": "CDR2"})

    # FR3 (66..104 anchored strictly at Cys104 = 104)
    fr3_len_pre_cys = cys104 - cdr2_e
    if fr3_len_pre_cys == 37:
        # Canonical Heavy (VH/VHH) FR3: IMGT gap at 73 (66..72 + 74..104)
        fr3_nums = [str(n) for n in range(66, 73)] + [str(n) for n in range(74, 105)]
    elif fr3_len_pre_cys == 38:
        fr3_nums = [str(n) for n in range(66, 105)]
    elif fr3_len_pre_cys == 35:
        # Canonical Light (IGKV/IGLV) FR3: IMGT gaps at 73, 81, 82 (66..72 + 74..80 + 83..104)
        fr3_nums = [str(n) for n in range(66, 73)] + [str(n) for n in range(74, 81)] + [str(n) for n in range(83, 105)]
    elif fr3_len_pre_cys < 37:
        head_n = min(7, fr3_len_pre_cys)
        tail_n = fr3_len_pre_cys - head_n
        fr3_nums = [str(66 + k) for k in range(head_n)] + [str(104 - tail_n + k) for k in range(tail_n)] + ["104"]
    else:
        extra = fr3_len_pre_cys - 38
        fr3_nums = [str(n) for n in range(66, 85)] + [f"84.{k + 1}" for k in range(extra)] + [str(n) for n in range(85, 105)]
    for offset, num_s in enumerate(fr3_nums):
        idx = cdr2_e + offset
        out.append({"seq_pos": idx + 1, "number": num_s, "aa": seq[idx], "region": "FR3"})

    # CDR3 (105..117 official IMGT symmetrical numbering)
    cdr3_nums = _imgt_symmetrical_loop(105, 117, cdr3_e - cdr3_s)
    for offset, num_s in enumerate(cdr3_nums):
        idx = cdr3_s + offset
        out.append({"seq_pos": idx + 1, "number": num_s, "aa": seq[idx], "region": "CDR3"})

    # FR4 (118..128 for VH/VHH, 118..127 for VL)
    for idx in range(j_pos, fr4_end):
        out.append({"seq_pos": idx + 1, "number": str(118 + (idx - j_pos)), "aa": seq[idx], "region": "FR4"})

    # Trailing constant domain / purification tag
    for idx in range(fr4_end, len(seq)):
        out.append({"seq_pos": idx + 1, "number": f"C+{idx - fr4_end + 1}", "aa": seq[idx], "region": "C_REGION_OR_TAG"})

    return out


def _assign_kabat_chothia_numbering(
    seq: str,
    scheme: Literal["kabat", "chothia"],
    chain_type: str,
    v_start: int,
    cys23: int,
    trp41: int,
    cys104: int,
    j_pos: int,
    fr4_end: int,
    cdr1_s: int,
    cdr1_e: int,
    cdr2_s: int,
    cdr2_e: int,
    cdr3_s: int,
    cdr3_e: int,
) -> list[dict[str, Any]]:
    """Assign genuine scheme-specific Kabat or Chothia residue numbers (distinct from IMGT)."""
    out: list[dict[str, Any]] = []
    for i in range(0, v_start):
        out.append({"seq_pos": i + 1, "number": f"N-{v_start - i}", "aa": seq[i], "region": "LEADER_OR_NTAG"})

    def _region_at(idx: int) -> str:
        if idx < cdr1_s:
            return "FR1"
        if idx < cdr1_e:
            return "CDR1"
        if idx < cdr2_s:
            return "FR2"
        if idx < cdr2_e:
            return "CDR2"
        if idx < cdr3_s:
            return "FR3"
        if idx < cdr3_e:
            return "CDR3"
        return "FR4"

    if chain_type == "VL":
        # Light chain: Cys23 = 23, CDR-L1 = 24..34 (insertions at 27A.. for Kabat, 30A.. for Chothia), Trp = 35
        pre_cys = cys23 - v_start
        for k in range(pre_cys):
            idx = v_start + k
            out.append({"seq_pos": idx + 1, "number": str(23 - pre_cys + k), "aa": seq[idx], "region": _region_at(idx)})
        out.append({"seq_pos": cys23 + 1, "number": "23", "aa": seq[cys23], "region": _region_at(cys23)})

        l1_span = trp41 - (cys23 + 1)
        ins_pt = 27 if scheme == "kabat" else 30
        if l1_span <= 11:
            l1_nums = [str(24 + k) for k in range(l1_span)]
        else:
            extra = l1_span - 11
            l1_nums = (
                [str(n) for n in range(24, ins_pt + 1)]
                + _kabat_insert_labels(ins_pt, extra)
                + [str(n) for n in range(ins_pt + 1, 35)]
            )
        for k, num_s in enumerate(l1_nums):
            idx = cys23 + 1 + k
            out.append({"seq_pos": idx + 1, "number": num_s, "aa": seq[idx], "region": _region_at(idx)})

        # FR2 + CDR-L2 (35..56) anchored at Trp35
        for idx in range(trp41, cdr2_e):
            out.append({"seq_pos": idx + 1, "number": str(35 + (idx - trp41)), "aa": seq[idx], "region": _region_at(idx)})

        # FR3 (57..88) anchored at Cys88
        fr3_n = cys104 - cdr2_e + 1
        for k in range(fr3_n):
            idx = cdr2_e + k
            out.append({"seq_pos": idx + 1, "number": str(88 - (cys104 - idx)), "aa": seq[idx], "region": _region_at(idx)})

        # CDR-L3 (89..97, insertions at 95A.. before 96, 97)
        l3_len = j_pos - (cys104 + 1)
        if l3_len <= 9:
            l3_nums = [str(89 + k) for k in range(l3_len)]
        else:
            extra = l3_len - 9
            l3_nums = [str(n) for n in range(89, 96)] + _kabat_insert_labels(95, extra) + ["96", "97"]
        for k, num_s in enumerate(l3_nums):
            idx = cys104 + 1 + k
            out.append({"seq_pos": idx + 1, "number": num_s, "aa": seq[idx], "region": _region_at(idx)})

        # FR4 (98..107)
        for idx in range(j_pos, fr4_end):
            out.append({"seq_pos": idx + 1, "number": str(98 + (idx - j_pos)), "aa": seq[idx], "region": "FR4"})
    else:
        # Heavy chain (VH/VHH): Cys = 22, Trp = 36, CDR-H1 31..35 (Kabat) / 26..32 (Chothia)
        pre_cys = cys23 - v_start
        for k in range(pre_cys):
            idx = v_start + k
            out.append({"seq_pos": idx + 1, "number": str(22 - pre_cys + k), "aa": seq[idx], "region": _region_at(idx)})
        out.append({"seq_pos": cys23 + 1, "number": "22", "aa": seq[cys23], "region": _region_at(cys23)})

        # 23..35 (13 positions normally; insertions at 35A/35B in Kabat or 31A/31B in Chothia)
        h1_seg_len = trp41 - (cys23 + 1)
        if h1_seg_len <= 13:
            h1_nums = [str(23 + k) for k in range(h1_seg_len)]
        else:
            extra = h1_seg_len - 13
            ins_pt = 35 if scheme == "kabat" else 31
            h1_nums = (
                [str(n) for n in range(23, ins_pt + 1)]
                + _kabat_insert_labels(ins_pt, extra)
                + [str(n) for n in range(ins_pt + 1, 36)]
            )
        for k, num_s in enumerate(h1_nums):
            idx = cys23 + 1 + k
            out.append({"seq_pos": idx + 1, "number": num_s, "aa": seq[idx], "region": _region_at(idx)})

        # FR2 (36..49, Trp = 36)
        kabat_h2_start = trp41 + 14  # Kabat 50
        for idx in range(trp41, kabat_h2_start):
            out.append({"seq_pos": idx + 1, "number": str(36 + (idx - trp41)), "aa": seq[idx], "region": _region_at(idx)})

        # Kabat H2 region 50..65 (16 canonical residues; extra residues inserted at 52A, 52B, 52C)
        # Anchor Kabat 66 (RFTI/RVTI/KATL) at cys104 - 29 when available
        kabat_fr3_start = cys104 - 29 if (cys104 - 29 >= kabat_h2_start + 14) else (kabat_h2_start + 16)
        h2_full_len = kabat_fr3_start - kabat_h2_start
        if h2_full_len <= 16:
            h2_nums = [str(50 + k) for k in range(h2_full_len)]
        else:
            extra = h2_full_len - 16
            h2_nums = ["50", "51", "52"] + _kabat_insert_labels(52, extra) + [str(n) for n in range(53, 66)]
        for k, num_s in enumerate(h2_nums):
            idx = kabat_h2_start + k
            out.append({"seq_pos": idx + 1, "number": num_s, "aa": seq[idx], "region": _region_at(idx)})

        # FR3 (66..94, canonical 32 residues including 82A, 82B, 82C with Cys92 = cys104)
        fr3_end = cys104 + 3  # Kabat 94 (two residues after Cys92: 93, 94)
        fr3_len = fr3_end - kabat_fr3_start
        canonical_fr3 = [str(n) for n in range(66, 83)] + ["82A", "82B", "82C"] + [str(n) for n in range(83, 95)]
        if fr3_len == len(canonical_fr3):
            fr3_nums = canonical_fr3
        elif fr3_len < len(canonical_fr3):
            diff = len(canonical_fr3) - fr3_len
            fr3_nums = canonical_fr3[:17] + canonical_fr3[17 + diff :]
        else:
            extra = fr3_len - len(canonical_fr3)
            fr3_nums = canonical_fr3[:20] + _kabat_insert_labels(82, 3 + extra)[3:] + canonical_fr3[20:]
        for k, num_s in enumerate(fr3_nums[: max(0, min(len(fr3_nums), j_pos - kabat_fr3_start))]):
            idx = kabat_fr3_start + k
            out.append({"seq_pos": idx + 1, "number": num_s, "aa": seq[idx], "region": _region_at(idx)})

        # CDR-H3 (95..102, insertions 100A, 100B, ... before 101, 102)
        h3_start = min(fr3_end, j_pos)
        h3_len = max(0, j_pos - h3_start)
        if h3_len <= 8:
            h3_nums = [str(95 + k) for k in range(h3_len)]
        else:
            extra = h3_len - 8
            h3_nums = [str(n) for n in range(95, 101)] + _kabat_insert_labels(100, extra) + ["101", "102"]
        for k, num_s in enumerate(h3_nums):
            idx = h3_start + k
            out.append({"seq_pos": idx + 1, "number": num_s, "aa": seq[idx], "region": _region_at(idx)})

        # FR4 (103..113)
        for idx in range(j_pos, fr4_end):
            out.append({"seq_pos": idx + 1, "number": str(103 + (idx - j_pos)), "aa": seq[idx], "region": "FR4"})

    for idx in range(fr4_end, len(seq)):
        out.append({"seq_pos": idx + 1, "number": f"C+{idx - fr4_end + 1}", "aa": seq[idx], "region": "C_REGION_OR_TAG"})

    return out


def number_antibody_sequence(
    sequence: str,
    scheme: Literal["imgt", "chothia", "kabat"] = "imgt",
) -> dict[str, Any]:
    """Number a VH / VL / VHH variable domain and extract chain-type-specific CDR1/CDR2/CDR3."""
    if scheme not in _VALID_SCHEMES:
        raise ValueError(f"Unsupported numbering scheme '{scheme}'. Supported: {sorted(_VALID_SCHEMES)}")

    seq = _validate_protein_sequence(sequence)
    if len(seq) < 80:
        return {
            "is_antibody": False,
            "chain_type": "non_antibody",
            "scheme": scheme,
            "backend": "clean_room_imgt_anchors",
            "reason": "Sequence shorter than 80 aa variable domain threshold.",
            "cdrs": [],
            "numbering": [],
        }

    ab_res = _try_abnumber(seq, scheme=scheme) or _try_anarci(seq, scheme=scheme)
    if ab_res is not None:
        return ab_res

    # 1. Find best conserved (Cys23, Trp41) anchor pair (tolerates N-terminal signal peptides/tags up to ~55 aa
    #    and resolves double-Cys FR1 motifs like PGT145 VL `SCKC` cleanly!)
    best_pair: tuple[float, int, int] | None = None
    c_hi = min(80, len(seq) - 55)
    for c_idx in range(12, max(12, c_hi)):
        if seq[c_idx] != "C":
            continue
        win_start = c_idx + 11
        win_end = min(c_idx + 25, len(seq))
        m_fr2 = _FR2_TRP_STRICT_RE.search(seq, win_start, win_end) or _FR2_TRP_RELAXED_RE.search(seq, win_start, win_end)
        if m_fr2 is None:
            continue
        w_idx = m_fr2.start()
        sc = _score_cys23_trp41_pair(seq, c_idx, w_idx)
        if best_pair is None or sc > best_pair[0]:
            best_pair = (sc, c_idx, w_idx)

    if best_pair is None:
        return {
            "is_antibody": False,
            "chain_type": "non_antibody",
            "scheme": scheme,
            "backend": "clean_room_imgt_anchors",
            "reason": "Conserved FR1 Cys23 and FR2 Trp41 anchors not found.",
            "cdrs": [],
            "numbering": [],
        }

    _, cys23, trp41 = best_pair

    # 2. Best conserved FR3 Cys104 using Ig beta-strand F motif `[DE][STAGDN][AVIGLM][VIMFYL][YF][YF]C`
    search_lo = trp41 + 42
    search_hi = min(len(seq) - 4, trp41 + 78)
    best_c104: tuple[float, int] | None = None
    for i in range(search_lo, search_hi):
        if seq[i] == "C":
            sc = _score_cys104(seq, i)
            if sc > 0 and (best_c104 is None or sc > best_c104[0]):
                best_c104 = (sc, i)
    cys104 = best_c104[1] if best_c104 is not None else -1

    if cys104 < 0:
        return {
            "is_antibody": False,
            "chain_type": "non_antibody",
            "scheme": scheme,
            "backend": "clean_room_imgt_anchors",
            "reason": "Conserved FR3 Cys104 (YYC/YFC strand-F anchor) not found.",
            "cdrs": [],
            "numbering": [],
        }

    # 3. Conserved FR4 J-motif Trp118 (VH/VHH: WGxG or camelid RGxG+TxV) or Phe118 (VL: FGxG) + FR4 truncation recovery
    j_pos = -1
    j_char = ""
    fr4_truncated = False
    j_lo = cys104 + 4
    j_hi = min(len(seq), cys104 + 75)

    m_j = _J_TIER1_RE.search(seq, j_lo, j_hi)
    if m_j is None:
        m_j = _J_TIER2_VHH_RE.search(seq, j_lo, j_hi)
    if m_j is None:
        m_j = _J_TIER3_RE.search(seq, j_lo, j_hi)

    if m_j is not None:
        j_pos = m_j.start()
        j_char = m_j.group(1)
    else:
        # Recover truncated FR4 at sequence terminus (e.g. ...YAMDYWGQ / ...YAMDYWG / ...PPTFGQ)
        tail_lo = max(j_lo, len(seq) - 5)
        tail = seq[tail_lo:]
        m_trunc = re.search(r"([WF])G[A-Z]?$|([WF])$|(R)GQ$", tail)
        if m_trunc is not None and (tail_lo + m_trunc.start() - cys104) <= 40:
            j_pos = tail_lo + m_trunc.start()
            j_char = m_trunc.group(1) or m_trunc.group(2) or m_trunc.group(3) or "W"
            fr4_truncated = True

    if j_pos < 0:
        return {
            "is_antibody": False,
            "chain_type": "non_antibody",
            "scheme": scheme,
            "backend": "clean_room_imgt_anchors",
            "reason": "Conserved FR4 J-motif (WGxG / FGxG / camelid RGxG) not found.",
            "cdrs": [],
            "numbering": [],
        }

    vhh_diag: dict[str, Any] = {}
    if j_char == "F":
        chain_type = "VL"
    else:
        chain_type, vhh_diag = _classify_heavy_vh_vs_vhh(seq, trp41, j_pos=j_pos)

    # Determine clean V-domain start (handles 1-3 aa cloning scars like M/MA/TG/STG AND 19-25 aa signal peptides!)
    canonical_pre_cys = 22 if chain_type == "VL" else 21
    v_start = max(0, cys23 - canonical_pre_cys) if cys23 > canonical_pre_cys else 0

    # Determine exact FR4 end (11 aa for VH/VHH, 10 aa for VL) so constant regions/tags are NOT labeled FR4
    expected_fr4_len = 10 if chain_type == "VL" else 11
    fr4_end = min(len(seq), j_pos + expected_fr4_len)
    if (fr4_end - j_pos) < expected_fr4_len:
        fr4_truncated = True

    # 4. Ig-fold composition & framework hallmark gate (rejects poly-A and synthetic motif decoys!)
    ig_score, ig_diag = _ig_fold_validation_score(
        seq=seq,
        v_start=v_start,
        cys23=cys23,
        trp41=trp41,
        cys104=cys104,
        j_pos=j_pos,
        fr4_end=fr4_end,
        fr4_truncated=fr4_truncated,
    )
    if not ig_diag["checks"]["aa_diversity"] or not ig_diag["checks"]["spacing_valid"] or ig_score < ig_diag["min_required"]:
        return {
            "is_antibody": False,
            "chain_type": "non_antibody",
            "scheme": scheme,
            "backend": "clean_room_imgt_anchors",
            "reason": (
                f"Failed Ig variable-domain structural/composition validation "
                f"(score {ig_score}/{ig_diag['max_score']}, distinct AAs={ig_diag['distinct_aa']})."
            ),
            "ig_validation": ig_diag,
            "cdrs": [],
            "numbering": [],
        }

    # 5. Family-aware CDR1 / CDR2 / CDR3 boundaries (IMGT, Chothia, Kabat)
    if chain_type == "VL":
        # Detect conserved VL FR3 motif `GVPDRFSGS` / `GIPDRFSGS` (starts 4 aa after IMGT CDR-L2 end -> supports both 3-aa & 7-aa VL CDR2!)
        m_gvp = _LIGHT_FR3_GVP_RE.search(seq, trp41 + 19, min(cys104, trp41 + 36))
        if m_gvp is not None:
            gvp_pos = m_gvp.start()
            # If the match started at `RFSGS`, step back 4 aa to the `GVPx` start
            if seq[gvp_pos : gvp_pos + 3] == "RFS":
                gvp_pos = max(trp41 + 22, gvp_pos - 4)
            imgt_l2_e = gvp_pos - 4
            if not (trp41 + 18 <= imgt_l2_e <= trp41 + 23):
                imgt_l2_e = trp41 + 18
        else:
            imgt_l2_e = trp41 + 18

        if scheme == "imgt":
            cdr1_s, cdr1_e = cys23 + 4, trp41 - 2
            cdr2_s, cdr2_e = trp41 + 15, imgt_l2_e
            cdr3_s, cdr3_e = cys104 + 1, j_pos
        else:  # Kabat & Chothia Light: CDR-L1 (24-34), CDR-L2 (50-56), CDR-L3 (89-97)
            cdr1_s, cdr1_e = cys23 + 1, trp41
            cdr2_s, cdr2_e = trp41 + 15, imgt_l2_e + 4
            cdr3_s, cdr3_e = cys104 + 1, j_pos
    else:
        # Heavy chain (VH / VHH): anchor FR3 IMGT 75 (`RFTI`/`RVTI`/`RITI`/`KATL`) or canonical `cys104 - 29`
        fr3_75 = cys104 - 29
        m_fr3 = _HEAVY_FR3_ANCHOR_RE.search(seq, max(trp41 + 24, cys104 - 33), min(cys104 - 22, cys104 - 25))
        if m_fr3 is not None:
            fr3_75 = m_fr3.start()
        imgt_h2_s = trp41 + 15
        # IMGT FR3 66..74 is canonically 8 residues (with IMGT gap at 73), so IMGT CDR-H2 ends at `fr3_75 - 8` (handles 7, 8, 9, 10 aa!)
        imgt_h2_e = fr3_75 - 8
        if not (imgt_h2_s + 6 <= imgt_h2_e <= imgt_h2_s + 11):
            imgt_h2_e = min(cys104 - 37, imgt_h2_s + 10)
            if imgt_h2_e < imgt_h2_s + 6:
                imgt_h2_e = imgt_h2_s + 8

        if scheme == "imgt":
            cdr1_s, cdr1_e = cys23 + 4, trp41 - 2
            cdr2_s, cdr2_e = imgt_h2_s, imgt_h2_e
            cdr3_s, cdr3_e = cys104 + 1, j_pos
        elif scheme == "chothia":
            cdr1_s, cdr1_e = cys23 + 4, trp41 - 3
            # Canonical Chothia H2 = Kabat 52..56 == IMGT CDR-H2[1:-1] across 7, 8, 9, 10 aa H2 loops!
            cdr2_s, cdr2_e = imgt_h2_s + 1, max(imgt_h2_s + 4, imgt_h2_e - 1)
            cdr3_s, cdr3_e = cys104 + 3, j_pos
        else:  # Kabat Heavy
            cdr1_s, cdr1_e = cys23 + 9, trp41
            cdr2_s, cdr2_e = trp41 + 14, fr3_75
            cdr3_s, cdr3_e = cys104 + 3, j_pos

    cdr1_s = max(v_start, min(cdr1_s, trp41 - 1))
    cdr1_e = max(cdr1_s + 1, min(cdr1_e, trp41))
    cdr2_s = max(trp41 + 10, min(cdr2_s, cys104 - 5))
    cdr2_e = max(cdr2_s + 1, min(cdr2_e, cys104 - 2))
    cdr3_s = max(cys104 + 1, min(cdr3_s, j_pos))
    cdr3_e = max(cdr3_s + 1, min(cdr3_e, len(seq)))

    cdrs = [
        {"name": "CDR1", "start": cdr1_s + 1, "end": cdr1_e, "length": cdr1_e - cdr1_s, "sequence": seq[cdr1_s:cdr1_e]},
        {"name": "CDR2", "start": cdr2_s + 1, "end": cdr2_e, "length": cdr2_e - cdr2_s, "sequence": seq[cdr2_s:cdr2_e]},
        {"name": "CDR3", "start": cdr3_s + 1, "end": cdr3_e, "length": cdr3_e - cdr3_s, "sequence": seq[cdr3_s:cdr3_e]},
    ]

    # Always compute IMGT framework alignment to run the pure-MIT Germline PSSM gate (closes AB-02 decoy ceiling!)
    if chain_type == "VL":
        imgt_c1_s, imgt_c1_e = max(v_start, min(cys23 + 4, trp41 - 1)), max(cys23 + 5, min(trp41 - 2, trp41))
        imgt_c2_s, imgt_c2_e = max(trp41 + 10, min(trp41 + 15, cys104 - 5)), max(trp41 + 16, min(imgt_l2_e, cys104 - 2))
    else:
        imgt_c1_s, imgt_c1_e = max(v_start, min(cys23 + 4, trp41 - 1)), max(cys23 + 5, min(trp41 - 2, trp41))
        imgt_c2_s, imgt_c2_e = max(trp41 + 10, min(imgt_h2_s, cys104 - 5)), max(trp41 + 16, min(imgt_h2_e, cys104 - 2))
    imgt_c3_s, imgt_c3_e = max(cys104 + 1, min(cys104 + 1, j_pos)), max(cys104 + 2, min(j_pos, len(seq)))

    imgt_numbering = _assign_imgt_numbering(
        seq,
        v_start,
        cys23,
        trp41,
        cys104,
        j_pos,
        fr4_end,
        imgt_c1_s,
        imgt_c1_e,
        imgt_c2_s,
        imgt_c2_e,
        imgt_c3_s,
        imgt_c3_e,
    )
    germline_res = evaluate_germline_and_humanness(imgt_numbering, chain_type=chain_type, cdrs=cdrs)
    if not germline_res["passed_pssm_gate"]:
        return {
            "is_antibody": False,
            "chain_type": "non_antibody",
            "scheme": scheme,
            "backend": "clean_room_imgt_anchors",
            "reason": (
                f"Failed IMGT germline PSSM validation "
                f"(PSSM={germline_res['pssm_bits_per_pos']:.2f} bits/pos, "
                f"best germline ID={germline_res['best_germline_identity_pct']:.1f}%)."
            ),
            "ig_validation": ig_diag,
            "germline_analysis": germline_res,
            "cdrs": [],
            "numbering": [],
        }

    if scheme == "imgt":
        numbering = imgt_numbering
        policy_note = "IMGT symmetrical gap/insertion numbering (CDR1 27-38, CDR2 56-65, CDR3 105-117 with 111.x/112.x)"
    else:
        numbering = _assign_kabat_chothia_numbering(
            seq, scheme, chain_type, v_start, cys23, trp41, cys104, j_pos, fr4_end, cdr1_s, cdr1_e, cdr2_s, cdr2_e, cdr3_s, cdr3_e
        )
        policy_note = f"{scheme.capitalize()} framework/CDR anchor numbering with lettered insertions"

    return {
        "is_antibody": True,
        "chain_type": chain_type,
        "scheme": scheme,
        "backend": "clean_room_imgt_anchors",
        "approximate_numbering": True,
        "numbering_policy": policy_note,
        "fr4_truncated": fr4_truncated,
        "v_domain_range": {"start": v_start + 1, "end": fr4_end},
        "license_notice": (
            "IMGT CDR & germline definitions (CC BY-4.0) + clean-room MIT PSSM anchor engine; "
            "install optional ANARCI (BSD-3) / AbNumber (MIT) for HMM-gapped numbering. Zero AntPack/RIOT."
        ),
        "anchors": {
            "cys23_pos": cys23 + 1,
            "trp41_pos": trp41 + 1,
            "cys104_pos": cys104 + 1,
            "j_motif_pos": j_pos + 1,
        },
        "ig_validation": ig_diag,
        "germline_analysis": germline_res,
        "vhh_hallmarks": vhh_diag,
        "cdrs": cdrs,
        "numbering": numbering,
    }
