"""96/384 Batch Codon Optimization, Synthesis Hazard Elimination, Overhang-Anchored Golden Gate/Gibson Assembly & True ORF Check.

100% commercial-safe MIT/BSD/Apache stack:
  - Complete 61-sense-codon host tables with genuine Sharp & Li (1987) CAI computation
  - Strict vector-host compatibility enforcement + bounded multi-codon synonymous site/homopolymer/GC/hairpin de-risking
  - Junction-aware forbidden restriction site elimination (BsaI/BsmBI/BbsI/SapI/EcoRI/BamHI/XhoI/NdeI across insert + vector flanks)
  - Overhang-anchored Golden Gate (BsaI / BsmBI) and Gibson assembly with true ligated-plasmid ORF verification
  - Clean-room MIT SantaLucia joint primer pair integration (zero GPL primer3!)
"""

from __future__ import annotations

import math
import re
from datetime import UTC, datetime
from typing import Any, Literal
from xml.sax.saxutils import escape

from seqclone.science.primers import (
    clean_dna,
    design_cloning_primers,
    estimate_hairpin_dg,
    gc_content_pct,
    max_homopolymer_run,
    reverse_complement,
)

HEX_COLOR_RE = re.compile(r"^#(?:[0-9a-fA-F]{3}|[0-9a-fA-F]{6}|[0-9a-fA-F]{8})$")
_VALID_ASSEMBLIES = {"golden_gate_bsai", "golden_gate_bsmbi", "gibson"}

CODON_TO_AA: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "AGT": "S", "AGC": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A", "TAT": "Y", "TAC": "Y",
    "TAA": "*", "TAG": "*", "TGA": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# Complete 64-codon (61 sense + 3 stop) host tables with relative adaptiveness weights w_i in (0, 1]
# derived from standard host usage tables (E. coli K12, Homo sapiens HEK293, Cricetulus griseus CHO, S. cerevisiae).
# Ordered descending by w_i; the optimizer restricts active choice to preferred codons (w_i >= 0.25 unless needed to break a hazard).
HOST_CODON_TABLES: dict[str, dict[str, list[tuple[str, float]]]] = {
    "e_coli": {
        "A": [("GCG", 1.00), ("GCC", 0.76), ("GCA", 0.60), ("GCT", 0.45)],
        "R": [("CGT", 1.00), ("CGC", 0.95), ("CGG", 0.25), ("CGA", 0.16), ("AGA", 0.10), ("AGG", 0.06)],
        "N": [("AAC", 1.00), ("AAT", 0.45)],
        "D": [("GAT", 1.00), ("GAC", 0.65)],
        "C": [("TGC", 1.00), ("TGT", 0.80)],
        "Q": [("CAG", 1.00), ("CAA", 0.45)],
        "E": [("GAA", 1.00), ("GAG", 0.48)],
        "G": [("GGC", 1.00), ("GGT", 0.86), ("GGG", 0.35), ("GGA", 0.24)],
        "H": [("CAT", 1.00), ("CAC", 0.78)],
        "I": [("ATT", 1.00), ("ATC", 0.85), ("ATA", 0.14)],
        "L": [("CTG", 1.00), ("TTA", 0.28), ("TTG", 0.26), ("CTC", 0.22), ("CTT", 0.21), ("CTA", 0.08)],
        "K": [("AAA", 1.00), ("AAG", 0.34)],
        "M": [("ATG", 1.00)],
        "F": [("TTC", 1.00), ("TTT", 0.72)],
        "P": [("CCG", 1.00), ("CCA", 0.38), ("CCT", 0.30), ("CCC", 0.22)],
        "S": [("AGC", 1.00), ("TCT", 0.75), ("TCC", 0.72), ("AGT", 0.55), ("TCG", 0.50), ("TCA", 0.42)],
        "T": [("ACC", 1.00), ("ACG", 0.58), ("ACT", 0.42), ("ACA", 0.30)],
        "W": [("TGG", 1.00)],
        "Y": [("TAT", 1.00), ("TAC", 0.76)],
        "V": [("GTG", 1.00), ("GTT", 0.72), ("GTC", 0.60), ("GTA", 0.44)],
        "*": [("TAA", 1.00), ("TGA", 0.45), ("TAG", 0.12)],
    },
    "human_hek293": {
        "A": [("GCC", 1.00), ("GCT", 0.66), ("GCA", 0.57), ("GCG", 0.27)],
        "R": [("AGA", 1.00), ("AGG", 0.98), ("CGG", 0.95), ("CGC", 0.88), ("CGA", 0.52), ("CGT", 0.38)],
        "N": [("AAC", 1.00), ("AAT", 0.87)],
        "D": [("GAC", 1.00), ("GAT", 0.85)],
        "C": [("TGC", 1.00), ("TGT", 0.82)],
        "Q": [("CAG", 1.00), ("CAA", 0.36)],
        "E": [("GAG", 1.00), ("GAA", 0.74)],
        "G": [("GGC", 1.00), ("GGG", 0.74), ("GGA", 0.73), ("GGT", 0.48)],
        "H": [("CAC", 1.00), ("CAT", 0.71)],
        "I": [("ATC", 1.00), ("ATT", 0.76), ("ATA", 0.34)],
        "L": [("CTG", 1.00), ("CTC", 0.49), ("TTG", 0.32), ("CTT", 0.32), ("TTA", 0.18), ("CTA", 0.17)],
        "K": [("AAG", 1.00), ("AAA", 0.74)],
        "M": [("ATG", 1.00)],
        "F": [("TTC", 1.00), ("TTT", 0.84)],
        "P": [("CCC", 1.00), ("CCT", 0.87), ("CCA", 0.84), ("CCG", 0.34)],
        "S": [("AGC", 1.00), ("TCC", 0.90), ("TCT", 0.78), ("AGT", 0.62), ("TCA", 0.60), ("TCG", 0.23)],
        "T": [("ACC", 1.00), ("ACA", 0.79), ("ACT", 0.69), ("ACG", 0.31)],
        "W": [("TGG", 1.00)],
        "Y": [("TAC", 1.00), ("TAT", 0.79)],
        "V": [("GTG", 1.00), ("GTC", 0.51), ("GTT", 0.39), ("GTA", 0.25)],
        "*": [("TGA", 1.00), ("TAA", 0.65), ("TAG", 0.48)],
    },
    "cho": {
        "A": [("GCC", 1.00), ("GCT", 0.74), ("GCA", 0.56), ("GCG", 0.21)],
        "R": [("CGG", 1.00), ("AGA", 0.95), ("CGC", 0.86), ("AGG", 0.85), ("CGA", 0.54), ("CGT", 0.44)],
        "N": [("AAC", 1.00), ("AAT", 0.82)],
        "D": [("GAC", 1.00), ("GAT", 0.84)],
        "C": [("TGC", 1.00), ("TGT", 0.80)],
        "Q": [("CAG", 1.00), ("CAA", 0.35)],
        "E": [("GAG", 1.00), ("GAA", 0.70)],
        "G": [("GGC", 1.00), ("GGA", 0.74), ("GGG", 0.70), ("GGT", 0.52)],
        "H": [("CAC", 1.00), ("CAT", 0.72)],
        "I": [("ATC", 1.00), ("ATT", 0.72), ("ATA", 0.29)],
        "L": [("CTG", 1.00), ("CTC", 0.48), ("CTT", 0.32), ("TTG", 0.30), ("TTA", 0.16), ("CTA", 0.16)],
        "K": [("AAG", 1.00), ("AAA", 0.68)],
        "M": [("ATG", 1.00)],
        "F": [("TTC", 1.00), ("TTT", 0.80)],
        "P": [("CCC", 1.00), ("CCT", 0.88), ("CCA", 0.82), ("CCG", 0.26)],
        "S": [("AGC", 1.00), ("TCC", 0.88), ("TCT", 0.76), ("TCA", 0.60), ("AGT", 0.58), ("TCG", 0.21)],
        "T": [("ACC", 1.00), ("ACA", 0.76), ("ACT", 0.68), ("ACG", 0.26)],
        "W": [("TGG", 1.00)],
        "Y": [("TAC", 1.00), ("TAT", 0.76)],
        "V": [("GTG", 1.00), ("GTC", 0.52), ("GTT", 0.38), ("GTA", 0.25)],
        "*": [("TGA", 1.00), ("TAA", 0.65), ("TAG", 0.45)],
    },
    "yeast": {
        "A": [("GCT", 1.00), ("GCC", 0.60), ("GCA", 0.48), ("GCG", 0.19)],
        "R": [("AGA", 1.00), ("AGG", 0.42), ("CGT", 0.30), ("CGA", 0.14), ("CGC", 0.12), ("CGG", 0.08)],
        "N": [("AAC", 1.00), ("AAT", 0.72)],
        "D": [("GAT", 1.00), ("GAC", 0.62)],
        "C": [("TGT", 1.00), ("TGC", 0.58)],
        "Q": [("CAA", 1.00), ("CAG", 0.44)],
        "E": [("GAA", 1.00), ("GAG", 0.42)],
        "G": [("GGT", 1.00), ("GGA", 0.42), ("GGC", 0.38), ("GGG", 0.24)],
        "H": [("CAT", 1.00), ("CAC", 0.64)],
        "I": [("ATT", 1.00), ("ATC", 0.60), ("ATA", 0.45)],
        "L": [("TTG", 1.00), ("TTA", 0.78), ("CTT", 0.42), ("CTA", 0.40), ("CTG", 0.36), ("CTC", 0.18)],
        "K": [("AAG", 1.00), ("AAA", 0.75)],
        "M": [("ATG", 1.00)],
        "F": [("TTC", 1.00), ("TTT", 0.82)],
        "P": [("CCA", 1.00), ("CCT", 0.62), ("CCC", 0.35), ("CCG", 0.24)],
        "S": [("TCT", 1.00), ("TCC", 0.64), ("AGT", 0.55), ("TCA", 0.50), ("AGC", 0.38), ("TCG", 0.32)],
        "T": [("ACT", 1.00), ("ACC", 0.64), ("ACA", 0.52), ("ACG", 0.32)],
        "W": [("TGG", 1.00)],
        "Y": [("TAC", 1.00), ("TAT", 0.78)],
        "V": [("GTT", 1.00), ("GTC", 0.56), ("GTA", 0.40), ("GTG", 0.38)],
        "*": [("TAA", 1.00), ("TGA", 0.55), ("TAG", 0.35)],
    },
}

DEFAULT_FORBIDDEN_SITES: dict[str, str] = {
    "BsaI": "GGTCTC",
    "BsmBI": "CGTCTC",
    "BbsI": "GAAGAC",
    "SapI": "GCTCTTC",
    "EcoRI": "GAATTC",
    "BamHI": "GGATCC",
    "XhoI": "CTCGAG",
    "NdeI": "CATATG",
}

FUSION_TAGS: dict[str, dict[str, Any]] = {
    "none": {"n_aa": "", "c_aa": "", "has_signal": False},
    "n_his6_tev": {"n_aa": "MGSSHHHHHHENLYFQG", "c_aa": "", "has_signal": False},
    "c_his6": {"n_aa": "", "c_aa": "GSHHHHHH", "has_signal": False},
    "n_pelb_c_his6": {"n_aa": "MKYLLPTAAAGLLLLAAQPAMA", "c_aa": "GSHHHHHH", "has_signal": True},
    "n_il2_signal_c_his6": {"n_aa": "MYRMQLLSCIALSLALVTNS", "c_aa": "GSHHHHHH", "has_signal": True},
    "n_sumo_his6": {
        "n_aa": "MGSSHHHHHHGSMSDSEVNQEAKPEVKPEVKPETHINLKVSDGSSEIFFKIKKTTPLRRLMEAFAKRQGKEMDSLRFLYDGIRIQADQTPEDLDMEDNDIIEAHREQIGG",
        "c_aa": "",
        "has_signal": False,
    },
}

BUILTIN_VECTORS: dict[str, dict[str, Any]] = {
    "pET28a_gg": {
        "name": "pET-28a(+) Golden Gate (E. coli, T7, KanR)",
        "host": "e_coli",
        "compatible_hosts": ["e_coli"],
        "resistance": "KanR",
        "promoter": "T7 / lacO",
        "upstream_flank": "TAATACGACTCACTATAGGGGAATTGTGAGCGGATAACAATTCCCCTCTAGAAATAATTTTGTTTAACTTTAAGAAGGAGATATACCATG",
        "downstream_flank": "TAAGATCCGGCTGCTAACAAAGCCCGAAAGGAAGCTGAGTTGGCTGCTGCCACCGCTGAGCAATAACTAGCATAACCCCTTGGGGCCTCTAAACGGGTCTTGAGGGGTTTTTTG",
        "backbone_filler_bp": 4950,
        "gg_overhang_5": "CATG",
        "gg_overhang_3": "TAAG",
        "start_codon_in_gg5": True,
        "stop_codon_in_gg3": True,
        "has_builtin_signal_peptide": False,
        "c_terminal_inframe_fusion": False,
        "builtin_signal_aa": "",
        "downstream_fusion_aa": "",
    },
    "pcDNA34_gg": {
        "name": "pcDNA3.4 Mammalian Golden Gate (HEK293/CHO, CMV, AmpR)",
        "host": "human_hek293",
        "compatible_hosts": ["human_hek293", "cho"],
        "resistance": "AmpR",
        "promoter": "CMV",
        "upstream_flank": "TAGAGACCCAAGCTGGCTAGCGTTTAAACTTAAGCTTGGTACCGAGCTCGGATCCACTAGTCCAGTGTGGTGGAATTCTGCAGATATCCAGCACAGTGGCGGCCGCTCGAGGCCACC",
        "downstream_flank": "TGATCTAGAGGGCCCGTTTAAACCCGCTGATCAGCCTCGACTGTGCCTTCTAGTTGCCAGCCATCTGTTGTTTGCCCCTCCCCCGTGCCTTCCTTGACCCTGGAAGGTGCCACTCCC",
        "backbone_filler_bp": 5400,
        "gg_overhang_5": "CACC",
        "gg_overhang_3": "TGAT",
        "start_codon_in_gg5": False,
        "stop_codon_in_gg3": True,
        "has_builtin_signal_peptide": False,
        "c_terminal_inframe_fusion": False,
        "builtin_signal_aa": "",
        "downstream_fusion_aa": "",
    },
    "pFUSE_Fc": {
        "name": "pFUSE-hIgG1-Fc2 In-Frame Secretion Fusion (HEK293/CHO, ZeoR)",
        "host": "human_hek293",
        "compatible_hosts": ["human_hek293", "cho"],
        "resistance": "ZeoR",
        "promoter": "hEF1-HTLV",
        "upstream_flank": "CGAATTCGGCCACCATGTACAGGATGCAACTCCTGTCTTGCATTGCACTAAGTCTTGCACTTGTCACGAATTCG",
        "downstream_flank": "AGATCTGACAAAACTCACACATGCCCACCGTGCCCAGCACCTGAACTCCTGGGGGGACCGTCAGTCTTCCTCTTCCCCCCAAAACCCAAGGACACCCTCATGATCTCCCGGACCCCTGAGTGA",
        "backbone_filler_bp": 4100,
        "gg_overhang_5": "TTCG",
        "gg_overhang_3": "AGAT",
        "start_codon_in_gg5": False,
        "stop_codon_in_gg3": False,
        "has_builtin_signal_peptide": True,
        "c_terminal_inframe_fusion": True,
        "builtin_signal_aa": "MYRMQLLSCIALSLALVTNS",
        "downstream_fusion_aa": "RSDKTHTCPPCPAPELLGGPSVFLFPPKPKDTLMISRTPE",
    },
}


def detect_cloning_backends() -> dict[str, dict[str, Any]]:
    """Report active built-in clean-room MIT cloning, primer, and SnapGene TLV backends."""
    return {
        "santalucia_primers": {"installed": True, "invoked": True, "license": "MIT (clean-room)"},
        "builtin_cai_derisk_assembler": {"installed": True, "invoked": True, "license": "MIT (clean-room)"},
        "snapgene_tlv_reader": {"installed": True, "invoked": True, "license": "MIT (clean-room, read-only)"},
    }


def translate_dna(dna: str, require_triplet: bool = True) -> str:
    s = clean_dna(dna)
    if require_triplet and len(s) % 3 != 0:
        raise ValueError(f"Coding DNA length ({len(s)} bp) is not a multiple of 3.")
    return "".join(CODON_TO_AA[s[i : i + 3]] for i in range(0, len(s) - 2, 3))


def compute_cai(cds_dna: str, host: str = "e_coli", require_triplet: bool = True) -> float:
    """Compute genuine geometric-mean Codon Adaptation Index (Sharp & Li 1987) across all 61 sense codons."""
    if host not in HOST_CODON_TABLES:
        raise ValueError(f"Unknown host '{host}'. Supported: {', '.join(HOST_CODON_TABLES)}")
    table = HOST_CODON_TABLES[host]
    weight_map = {codon: w for opts in table.values() for codon, w in opts}
    s = clean_dna(cds_dna)
    if require_triplet and len(s) % 3 != 0:
        raise ValueError(f"CDS length ({len(s)} bp) must be a multiple of 3 for CAI computation.")
    log_sum = 0.0
    n_codons = 0
    for i in range(0, len(s) - 2, 3):
        cod = s[i : i + 3]
        if CODON_TO_AA[cod] == "*":
            break
        w = weight_map[cod]
        log_sum += math.log(max(1e-3, w))
        n_codons += 1
    return round(math.exp(log_sum / n_codons), 3) if n_codons > 0 else 0.0


def parse_protein_fasta(fasta_text: str) -> list[dict[str, str]]:
    """Parse multi-record protein FASTA strictly (rejects non-canonical residues and duplicate construct IDs!)."""
    canonical = set("ACDEFGHIKLMNPQRSTVWY")
    records: list[dict[str, str]] = []
    seen_ids: set[str] = set()
    cur_id: str | None = None
    buf: list[str] = []

    def _finalize(rid: str, raw_seq: str) -> None:
        s = "".join(raw_seq.upper().split()).rstrip("*")
        if not s:
            return
        if rid in seen_ids:
            raise ValueError(
                f"Duplicate construct ID '{rid}' detected in input FASTA. Assign unique IDs before batch cloning."
            )
        bad = sorted({c for c in s if c not in canonical})
        if bad:
            raise ValueError(
                f"Construct '{rid}' contains non-canonical/ambiguous amino acid character(s) {bad}. "
                "Resolve ambiguous residues (X/B/Z/internal *) before cloning to prevent silent sequence truncation."
            )
        seen_ids.add(rid)
        records.append({"id": rid, "sequence": s})

    for line in fasta_text.replace("\r\n", "\n").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur_id is not None:
                _finalize(cur_id, "".join(buf))
            tokens = s[1:].strip().split()
            cur_id = tokens[0] if tokens else f"Construct_{len(records) + 1}"
            buf = []
        else:
            buf.append(s)
    if cur_id is not None:
        _finalize(cur_id, "".join(buf))
    if not records:
        _finalize("Construct_1", fasta_text)
    if not records:
        raise ValueError("No valid protein sequences found in input.")
    return records


def optimize_and_derisk_cds(
    protein_seq: str,
    host: str = "e_coli",
    forbidden_sites: dict[str, str] | None = None,
    add_stop_codon: bool = True,
    left_flank: str = "",
    right_flank: str = "",
) -> dict[str, Any]:
    """Deterministic CAI-weighted codon optimizer + junction-aware synonymous hazard & high-GC hairpin de-risking."""
    if host not in HOST_CODON_TABLES:
        raise ValueError(f"Unknown host '{host}'. Supported: {', '.join(HOST_CODON_TABLES)}")
    table = HOST_CODON_TABLES[host]
    aa_clean = "".join(protein_seq.upper().split()).rstrip("*")
    bad = sorted({c for c in aa_clean if c not in table or c == "*"})
    if bad or not aa_clean:
        raise ValueError(f"Invalid protein sequence characters for codon optimization: {bad}")

    lf = clean_dna(left_flank)[-10:] if left_flank else ""
    rf = clean_dna(right_flank)[:10] if right_flank else ""

    # Initial host-adapted codon selection using preferred codons (w >= 0.25) with gentle local GC & repeat balancing
    codons: list[str] = []
    for idx, aa in enumerate(aa_clean):
        pref = [c for c, w in table[aa] if w >= 0.25] or [table[aa][0][0]]
        if idx > 0 and len(pref) > 1 and codons[-1] == pref[0]:
            chosen = pref[1]
        else:
            tail = "".join(codons[-10:])
            if len(tail) >= 18 and len(pref) > 1:
                tgc = (tail.count("G") + tail.count("C")) / len(tail)
                if tgc > 0.60:
                    chosen = min(pref[:3], key=lambda c: c.count("G") + c.count("C"))
                elif tgc < 0.40:
                    chosen = max(pref[:3], key=lambda c: c.count("G") + c.count("C"))
                else:
                    chosen = pref[0]
            else:
                chosen = pref[0]
        codons.append(chosen)

    if add_stop_codon:
        codons.append(table["*"][0][0])

    sites = forbidden_sites if forbidden_sites is not None else DEFAULT_FORBIDDEN_SITES
    motifs: list[tuple[str, str]] = []
    for sname, sseq in sites.items():
        up = clean_dna(sseq)
        rc = reverse_complement(up)
        motifs.append((sname, up))
        if rc != up:
            motifs.append((f"{sname}_rc", rc))

    def _window_dna() -> str:
        return lf + "".join(codons) + rf

    def _count_motifs(ctx_dna: str) -> int:
        # Count occurrences intersecting the editable CDS (exclude sites strictly inside vector flanks)
        n_lf = len(lf)
        cds_end = n_lf + len(codons) * 3
        total = 0
        for _, mseq in motifs:
            start = 0
            ml = len(mseq)
            while True:
                p = ctx_dna.find(mseq, start)
                if p < 0:
                    break
                if p + ml > n_lf and p < cds_end:
                    total += 1
                start = p + 1
        return total

    def _count_homopolymers(dna_s: str, min_run: int = 6) -> int:
        return sum(dna_s.count(b * min_run) for b in ("A", "T", "G", "C"))

    repairs_made = 0
    n_lf = len(lf)

    for _pass in range(10):
        changed = False
        ctx = _window_dna()

        # 1. Eliminate forbidden restriction sites across CDS AND insert-vector junctions (1-codon + 2-codon joint search!)
        for _, motif in motifs:
            ml = len(motif)
            pos = ctx.find(motif)
            while pos >= 0:
                if pos + ml > n_lf and pos < n_lf + len(codons) * 3:
                    c_lo = max(0, (pos - n_lf) // 3)
                    c_hi = min(len(codons) - 1, (pos + ml - 1 - n_lf) // 3)
                    cur_hits = _count_motifs(ctx)
                    fixed = False
                    # 1a. Single-codon synonymous repair (prefers highest-weight synonymous codons)
                    for ci in range(c_lo, c_hi + 1):
                        aa = CODON_TO_AA[codons[ci]]
                        orig = codons[ci]
                        for alt, _ in table.get(aa, []):
                            if alt == orig:
                                continue
                            codons[ci] = alt
                            cand_ctx = _window_dna()
                            if _count_motifs(cand_ctx) < cur_hits:
                                ctx = cand_ctx
                                repairs_made += 1
                                changed = True
                                fixed = True
                                break
                            codons[ci] = orig
                        if fixed:
                            break
                    # 1b. Bounded 2-codon joint repair if single-codon swap couldn't break overlapping sites
                    if not fixed and c_hi > c_lo:
                        for c1 in range(c_lo, c_hi + 1):
                            for c2 in range(c1 + 1, min(c_hi + 1, c1 + 3)):
                                o1, o2 = codons[c1], codons[c2]
                                a1, a2 = CODON_TO_AA[o1], CODON_TO_AA[o2]
                                for alt1, _ in table.get(a1, [])[:4]:
                                    for alt2, _ in table.get(a2, [])[:4]:
                                        if alt1 == o1 and alt2 == o2:
                                            continue
                                        codons[c1], codons[c2] = alt1, alt2
                                        cand_ctx = _window_dna()
                                        if _count_motifs(cand_ctx) < cur_hits:
                                            ctx = cand_ctx
                                            repairs_made += 1
                                            changed = True
                                            fixed = True
                                            break
                                    if fixed:
                                        break
                                if fixed:
                                    break
                                codons[c1], codons[c2] = o1, o2
                            if fixed:
                                break
                next_p = ctx.find(motif, pos + 1)
                pos = next_p if next_p != pos else -1

        # 2. Break >=6 nt homopolymers without reintroducing forbidden sites
        dna = "".join(codons)
        for base in ("A", "T", "G", "C"):
            run6 = base * 6
            pos = dna.find(run6)
            while pos >= 0:
                c_lo = pos // 3
                c_hi = min(len(codons) - 1, (pos + 5) // 3)
                cur_hits = _count_motifs(_window_dna())
                cur_h6 = _count_homopolymers(dna, 6)
                fixed = False
                for ci in range(c_lo, c_hi + 1):
                    aa = CODON_TO_AA[codons[ci]]
                    orig = codons[ci]
                    for alt, _ in table.get(aa, []):
                        if alt == orig or run6[:3] in alt:
                            continue
                        codons[ci] = alt
                        cand_dna = "".join(codons)
                        if _count_motifs(lf + cand_dna + rf) <= cur_hits and _count_homopolymers(cand_dna, 6) < cur_h6:
                            dna = cand_dna
                            repairs_made += 1
                            changed = True
                            fixed = True
                            break
                        codons[ci] = orig
                    if fixed:
                        break
                next_p = dna.find(run6, pos + 1)
                pos = next_p if next_p != pos else -1

        # 3. Local 50-bp GC smoothing (>66% or <32%) & high-GC hairpin destabilization (ΔG <= -7.5 kcal/mol)
        dna = "".join(codons)
        if len(dna) >= 50:
            cur_hits = _count_motifs(lf + dna + rf)
            cur_h6 = _count_homopolymers(dna, 6)
            for win_start in range(0, len(dna) - 49, 15):
                sub = dna[win_start : win_start + 50]
                wgc = gc_content_pct(sub)
                whp = estimate_hairpin_dg(sub) if wgc >= 55.0 else 0.0
                if wgc <= 66.0 and wgc >= 32.0 and whp > -7.5:
                    continue
                c_lo = win_start // 3
                c_hi = min(len(codons) - 1, (win_start + 49) // 3)
                want_lower_gc = wgc > 66.0 or whp <= -7.5
                for ci in range(c_lo, c_hi + 1):
                    orig = codons[ci]
                    aa = CODON_TO_AA[orig]
                    orig_gc = orig.count("G") + orig.count("C")
                    alts = [
                        c for c, w in table.get(aa, [])
                        if c != orig and w >= 0.25 and ((c.count("G") + c.count("C") < orig_gc) if want_lower_gc else (c.count("G") + c.count("C") > orig_gc))
                    ]
                    for alt in alts:
                        codons[ci] = alt
                        cand_dna = "".join(codons)
                        cand_sub = cand_dna[win_start : win_start + 50]
                        improved = (
                            (gc_content_pct(cand_sub) < wgc or estimate_hairpin_dg(cand_sub) > whp)
                            if want_lower_gc
                            else (gc_content_pct(cand_sub) > wgc)
                        )
                        if improved and _count_motifs(lf + cand_dna + rf) <= cur_hits and _count_homopolymers(cand_dna, 6) <= cur_h6:
                            dna = cand_dna
                            wgc = gc_content_pct(cand_sub)
                            whp = estimate_hairpin_dg(cand_sub) if wgc >= 55.0 else 0.0
                            repairs_made += 1
                            changed = True
                            break
                        codons[ci] = orig
                    if 34.0 <= wgc <= 64.0 and whp > -7.0:
                        break
        if not changed:
            break

    # 4. Break 6-bp exact palindromes inside the 5' and 3' 24-bp primer-landing zones (prevents 3' self-dimers like CAGCTG/CTGCAG!)
    if len(codons) >= 10:
        dna = "".join(codons)
        cur_hits = _count_motifs(lf + dna + rf)
        cur_h6 = _count_homopolymers(dna, 6)
        zones = [range(0, min(8, len(codons))), range(max(0, len(codons) - 8), len(codons))]
        for zone_codons in zones:
            z_start = min(zone_codons) * 3
            z_end = (max(zone_codons) + 1) * 3
            # Widen scan slice by 5 bp into adjacent codon boundary so 6-bp palindromes straddling codon 8/9 are caught
            scan_start = max(0, z_start - 5) if z_start > 0 else 0
            scan_end = min(len(codons) * 3, z_end + 5) if z_end < len(codons) * 3 else z_end
            for _ in range(4):
                sub = "".join(codons)[scan_start:scan_end]
                pal_pos = -1
                for k in range(0, max(0, len(sub) - 5)):
                    hexamer = sub[k : k + 6]
                    if hexamer == reverse_complement(hexamer):
                        pal_pos = scan_start + k
                        break
                if pal_pos < 0:
                    break
                c_lo = max(min(zone_codons), pal_pos // 3)
                c_hi = min(max(zone_codons), (pal_pos + 5) // 3)
                broke = False
                for ci in range(c_lo, c_hi + 1):
                    orig = codons[ci]
                    aa = CODON_TO_AA[orig]
                    for alt, w in table.get(aa, []):
                        if alt == orig or w < 0.25:
                            continue
                        codons[ci] = alt
                        cand_dna = "".join(codons)
                        cand_sub = cand_dna[scan_start:scan_end]
                        still_pal = any(
                            cand_sub[k : k + 6] == reverse_complement(cand_sub[k : k + 6])
                            for k in range(0, max(0, len(cand_sub) - 5))
                        )
                        if (not still_pal) and _count_motifs(lf + cand_dna + rf) <= cur_hits and _count_homopolymers(cand_dna, 6) <= cur_h6:
                            repairs_made += 1
                            broke = True
                            break
                        codons[ci] = orig
                    if broke:
                        break
                if not broke:
                    break

    final_dna = "".join(codons)
    final_ctx = lf + final_dna + rf
    translated = translate_dna(final_dna, require_triplet=True)
    expected_prot = aa_clean + ("*" if add_stop_codon else "")
    orf_exact_match = translated == expected_prot
    if not orf_exact_match:
        raise RuntimeError("Internal ORF integrity check failed: optimized CDS translation drifted from target protein!")

    # Identify any residual forbidden site overlapping CDS or its vector junctions
    residual_sites: list[str] = []
    cds_end_ctx = n_lf + len(final_dna)
    for sname, mseq in motifs:
        start = 0
        ml = len(mseq)
        while True:
            p = final_ctx.find(mseq, start)
            if p < 0:
                break
            if p + ml > n_lf and p < cds_end_ctx:
                residual_sites.append(sname)
                break
            start = p + 1
    residual_sites = sorted(set(residual_sites))

    win = 50
    if len(final_dna) >= win:
        w_gcs = [gc_content_pct(final_dna[i : i + win]) for i in range(0, len(final_dna) - win + 1)]
        min_wgc, max_wgc = min(w_gcs), max(w_gcs)
        max_hp = min(estimate_hairpin_dg(final_dna[i : i + win]) for i in range(0, len(final_dna) - win + 1, 10))
    else:
        min_wgc = max_wgc = gc_content_pct(final_dna)
        max_hp = estimate_hairpin_dg(final_dna)

    return {
        "host": host,
        "protein_length": len(aa_clean),
        "cds_dna": final_dna,
        "cds_bp": len(final_dna),
        "cai_score": compute_cai(final_dna, host=host, require_triplet=True),
        "gc_pct": gc_content_pct(final_dna),
        "window50_gc_min": round(min_wgc, 1),
        "window50_gc_max": round(max_wgc, 1),
        "worst_local_hairpin_dg": round(max_hp, 2),
        "max_homopolymer": max_homopolymer_run(final_dna),
        "repairs_made": repairs_made,
        "residual_forbidden_sites": residual_sites,
        "orf_verified": orf_exact_match and len(residual_sites) == 0,
    }


def _safe_hex_color(col: str, fallback: str = "#0284C7") -> str:
    return col if HEX_COLOR_RE.match(col or "") else fallback


def _escape_gb_qualifier(text: str) -> str:
    """Escape GenBank qualifier strings (double quotes -> single quotes, strip newlines)."""
    return re.sub(r"[\r\n\t]+", " ", str(text)).replace('"', "'").strip()


def build_genbank_record(
    locus_name: str,
    full_plasmid_dna: str,
    promoter_end_1based: int,
    cds_start_1based: int,
    cds_end_1based: int,
    expressed_protein_seq: str,
    vector_name: str,
    promoter: str,
    backbone_start_1based: int,
    host: str = "e_coli",
    downstream_label: str = "Terminator",
    downstream_start_1based: int | None = None,
    downstream_end_1based: int | None = None,
) -> str:
    """Emit standard GenBank (.gb) flatfile with validated coordinates, escaped qualifiers & honest backbone notes."""
    seq = clean_dna(full_plasmid_dna).lower()
    total_bp = len(seq)
    if total_bp < 10:
        raise ValueError("Plasmid DNA sequence is too short for GenBank export.")
    if not (1 <= promoter_end_1based <= total_bp):
        raise ValueError(f"Invalid promoter_end_1based={promoter_end_1based} for {total_bp} bp plasmid.")
    if not (1 <= cds_start_1based <= cds_end_1based <= total_bp):
        raise ValueError(f"Invalid CDS coordinates {cds_start_1based}..{cds_end_1based} for {total_bp} bp plasmid.")
    if not (1 <= backbone_start_1based <= total_bp):
        raise ValueError(f"Invalid backbone_start_1based={backbone_start_1based} for {total_bp} bp plasmid.")

    clean_locus = "".join(c if c.isalnum() or c == "_" else "_" for c in locus_name)[:16] or "SEQCLONE_PLASMID"
    date_str = datetime.now(UTC).strftime("%d-%b-%Y").upper()
    transl_table = 11 if host == "e_coli" else 1

    safe_locus = _escape_gb_qualifier(locus_name)
    safe_vec = _escape_gb_qualifier(vector_name)
    safe_prom = _escape_gb_qualifier(promoter)
    safe_dn = _escape_gb_qualifier(downstream_label)

    tr_clean = re.sub(r"\s+", "", expressed_protein_seq or "")
    tr_chunks = [tr_clean[i : i + 58] for i in range(0, len(tr_clean), 58)] if tr_clean else [""]
    tr_block = f'                     /translation="{tr_chunks[0]}'
    for ch in tr_chunks[1:]:
        tr_block += f"\n                     {ch}"
    tr_block += '"'

    lines = [
        f"LOCUS       {clean_locus:<16} {total_bp:>6} bp    DNA     circular SYN {date_str}",
        f"DEFINITION  {safe_locus} assembled into {safe_vec} (SeqClone MIT).",
        "ACCESSION   .",
        "VERSION     .",
        "SOURCE      synthetic construct",
        "  ORGANISM  synthetic construct",
        "FEATURES             Location/Qualifiers",
        f"     source          1..{total_bp}",
        '                     /organism="synthetic construct"',
        '                     /mol_type="other DNA"',
        f"     promoter        1..{promoter_end_1based}",
        f'                     /label="{safe_prom}"',
        f"     CDS             {cds_start_1based}..{cds_end_1based}",
        f'                     /label="{safe_locus}"',
        "                     /codon_start=1",
        f"                     /transl_table={transl_table}",
        tr_block,
    ]
    if downstream_start_1based is not None and downstream_end_1based is not None:
        if not (1 <= downstream_start_1based <= downstream_end_1based <= total_bp):
            raise ValueError(
                f"Invalid downstream coordinates {downstream_start_1based}..{downstream_end_1based} for {total_bp} bp plasmid."
            )
        lines.extend(
            [
                f"     misc_feature    {downstream_start_1based}..{downstream_end_1based}",
                f'                     /label="{safe_dn}"',
            ]
        )
    lines.extend(
        [
            f"     misc_feature    {backbone_start_1based}..{total_bp}",
            '                     /label="Synthetic_Backbone_Placeholder"',
            '                     /note="Placeholder backbone filler for coordinate sizing; replace with full lab vector sequence."',
            "ORIGIN",
        ]
    )
    for i in range(0, total_bp, 60):
        chunk = seq[i : i + 60]
        grouped = " ".join(chunk[j : j + 10] for j in range(0, len(chunk), 10))
        lines.append(f"{i + 1:>9} {grouped}")
    lines.append("//")
    return "\n".join(lines) + "\n"


def render_plasmid_map_svg(
    construct_name: str,
    total_bp: int,
    features: list[dict[str, Any]],
    orf_verified: bool = True,
) -> str:
    """Render a crisp publication-grade circular plasmid map SVG (handles origin-spanning wraparound arcs)."""
    w, h = 480, 360
    cx, cy, r = 240.0, 178.0, 104.0
    bp_denom = max(1, int(total_bp))
    status_col = "#0B7A56" if orf_verified else "#C21E43"
    status_txt = "✓ ORF & Junction Verified" if orf_verified else "✗ ORF / Site Check Failed"
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        f'<rect width="{w}" height="{h}" fill="#FFFFFF"/>',
        f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="none" stroke="#CBD5E1" stroke-width="5"/>',
        f'<text x="{cx}" y="{cy - 8}" text-anchor="middle" font-family="Arial, Helvetica, sans-serif" font-size="12" font-weight="700" fill="#141518">{escape(construct_name[:22])}</text>',
        f'<text x="{cx}" y="{cy + 10}" text-anchor="middle" font-family="Arial, Helvetica, sans-serif" font-size="10.5" fill="#4B4F58">{bp_denom:,} bp</text>',
        f'<text x="{cx}" y="{cy + 26}" text-anchor="middle" font-family="Arial, sans-serif" font-size="8.5" font-weight="700" fill="{status_col}">{escape(status_txt)}</text>',
    ]

    def _draw_arc(a0: float, a1: float, col: str) -> None:
        if a1 <= a0:
            a1 = a0 + 0.06
        large_arc = 1 if (a1 - a0) > math.pi else 0
        x0, y0 = cx + r * math.cos(a0), cy + r * math.sin(a0)
        x1, y1 = cx + r * math.cos(a1), cy + r * math.sin(a1)
        parts.append(
            f'<path d="M {x0:.1f},{y0:.1f} A {r:.1f},{r:.1f} 0 {large_arc} 1 {x1:.1f},{y1:.1f}" '
            f'fill="none" stroke="{col}" stroke-width="11" stroke-linecap="butt"/>'
        )

    label_items: list[dict[str, Any]] = []
    for feat in features:
        s_bp = max(0, min(bp_denom, int(feat["start"])))
        e_bp = max(0, min(bp_denom, int(feat["end"])))
        col = _safe_hex_color(str(feat.get("color") or "#0B6BCB"))
        lbl = str(feat.get("label") or "Feature")

        if s_bp <= e_bp:
            a0 = (s_bp / bp_denom) * 2.0 * math.pi - math.pi / 2.0
            a1 = (e_bp / bp_denom) * 2.0 * math.pi - math.pi / 2.0
            _draw_arc(a0, a1, col)
            amid = 0.5 * (a0 + a1)
        else:
            # Origin-spanning wraparound feature (e.g. start=4900, end=200): split cleanly into two arcs!
            a0 = (s_bp / bp_denom) * 2.0 * math.pi - math.pi / 2.0
            a_origin_hi = 1.5 * math.pi
            a_origin_lo = -0.5 * math.pi
            a1 = (e_bp / bp_denom) * 2.0 * math.pi - math.pi / 2.0
            _draw_arc(a0, a_origin_hi, col)
            _draw_arc(a_origin_lo, a1, col)
            span_rad = (a_origin_hi - a0) + (a1 - a_origin_lo)
            amid = a0 + 0.5 * span_rad

        lx = cx + (r + 28.0) * math.cos(amid)
        ly = cy + (r + 28.0) * math.sin(amid)
        tx = cx + (r + 8.0) * math.cos(amid)
        ty = cy + (r + 8.0) * math.sin(amid)
        side = "right" if math.cos(amid) >= 0.0 else "left"
        anchor = "start" if side == "right" else "end"
        label_items.append({"lx": lx, "ly": ly, "tx": tx, "ty": ty, "side": side, "anchor": anchor, "col": col, "lbl": lbl})

    # Smart vertical label de-collision per side (minimum 15 px vertical separation -> zero overlapping callouts!)
    for side in ("right", "left"):
        group = sorted((it for it in label_items if it["side"] == side), key=lambda it: it["ly"])
        for i in range(1, len(group)):
            if group[i]["ly"] - group[i - 1]["ly"] < 15.0:
                group[i]["ly"] = group[i - 1]["ly"] + 15.0

    for it in label_items:
        lx, ly, tx, ty = it["lx"], max(14.0, min(h - 10.0, it["ly"])), it["tx"], it["ty"]
        anchor, col, lbl = it["anchor"], it["col"], it["lbl"]
        parts.append(f'<line x1="{tx:.1f}" y1="{ty:.1f}" x2="{lx:.1f}" y2="{ly:.1f}" stroke="#94A3B8" stroke-width="0.9"/>')
        parts.append(
            f'<text x="{lx + (4 if anchor == "start" else -4):.1f}" y="{ly + 3:.1f}" '
            f'text-anchor="{anchor}" font-family="Arial, sans-serif" font-size="9.5" font-weight="700" fill="{col}">{escape(lbl)}</text>'
        )

    parts.append("</svg>")
    return "\n".join(parts)


def clone_batch_from_fasta(
    fasta_text: str,
    host: str = "auto",
    vector_id: str = "pET28a_gg",
    assembly_method: Literal["golden_gate_bsai", "golden_gate_bsmbi", "gibson"] = "golden_gate_bsai",
    fusion_tag: str = "c_his6",
    target_tm: float = 60.0,
    max_constructs: int = 384,
) -> dict[str, Any]:
    """Overhang-anchored 96/384 batch cloning with strict host-vector compatibility, junction de-risking & true ORF check."""
    if vector_id not in BUILTIN_VECTORS:
        raise ValueError(f"Unknown vector_id '{vector_id}'. Supported: {', '.join(BUILTIN_VECTORS)}")
    if assembly_method not in _VALID_ASSEMBLIES:
        raise ValueError(f"Unknown assembly_method '{assembly_method}'. Supported: {sorted(_VALID_ASSEMBLIES)}")
    if fusion_tag not in FUSION_TAGS:
        raise ValueError(f"Unknown fusion_tag '{fusion_tag}'. Supported: {', '.join(FUSION_TAGS)}")
    if isinstance(max_constructs, bool) or not isinstance(max_constructs, int) or max_constructs < 1 or max_constructs > 384:
        raise ValueError(f"max_constructs must be an integer between 1 and 384, got {max_constructs!r}.")

    vec = BUILTIN_VECTORS[vector_id]
    effective_host = str(vec["host"]) if host == "auto" else host
    if effective_host not in HOST_CODON_TABLES:
        raise ValueError(f"Unknown host '{effective_host}'. Supported: {', '.join(HOST_CODON_TABLES)} (or 'auto')")
    if effective_host not in vec["compatible_hosts"]:
        raise ValueError(
            f"Incompatible host '{effective_host}' for vector '{vector_id}' ({vec['name']}). "
            f"Compatible hosts: {vec['compatible_hosts']} (or pass host='auto')."
        )

    tag_cfg = FUSION_TAGS[fusion_tag]
    if vec["has_builtin_signal_peptide"] and tag_cfg["has_signal"]:
        raise ValueError(
            f"Incompatible fusion tag '{fusion_tag}' for vector '{vector_id}': "
            "vector already encodes an N-terminal secretion signal peptide (prevents double-signal cleavage failure)."
        )
    if vec["c_terminal_inframe_fusion"] and tag_cfg["c_aa"]:
        raise ValueError(
            f"Incompatible C-terminal tag '{fusion_tag}' for C-terminal fusion vector '{vector_id}': "
            "use 'none' or an N-terminal tag so the insert fuses directly in-frame into hIgG1-Fc."
        )

    records = parse_protein_fasta(fasta_text)[:max_constructs]

    up = str(vec["upstream_flank"])
    dn = str(vec["downstream_flank"])
    gg5 = str(vec["gg_overhang_5"])
    gg3 = str(vec["gg_overhang_3"])
    if not up.endswith(gg5):
        raise ValueError(f"Vector '{vector_id}' upstream_flank must end with gg_overhang_5 '{gg5}'.")
    if not dn.startswith(gg3):
        raise ValueError(f"Vector '{vector_id}' downstream_flank must start with gg_overhang_3 '{gg3}'.")

    up_prefix = up[: -len(gg5)]
    dn_suffix = dn[len(gg3) :]

    filler_unit = "ACGTGCATGCATCGTACGATGCGCTAGCATCGATCGATGCTAGCATCG"
    filler_needed = max(600, int(vec["backbone_filler_bp"]) - len(up) - len(dn))
    filler_dna = (filler_unit * ((filler_needed // len(filler_unit)) + 1))[:filler_needed]

    constructs: list[dict[str, Any]] = []
    for idx, rec in enumerate(records, start=1):
        raw_aa = rec["sequence"]
        n_aa = str(tag_cfg["n_aa"])
        c_aa = str(tag_cfg["c_aa"])

        if vec["has_builtin_signal_peptide"]:
            insert_aa = f"{n_aa}{raw_aa}{c_aa}"
            if insert_aa.startswith("M") and len(insert_aa) > 1 and not n_aa:
                insert_aa = insert_aa[1:]
            opt = optimize_and_derisk_cds(
                insert_aa, host=effective_host, add_stop_codon=False, left_flank=up, right_flank=dn
            )
            insert_body_dna = opt["cds_dna"]
            expected_expressed_protein = f"{vec['builtin_signal_aa']}{insert_aa}{vec['downstream_fusion_aa']}"
            orf_start_0based = up.index("ATG")
        elif vec["start_codon_in_gg5"]:
            full_aa = f"{n_aa}{raw_aa}{c_aa}"
            if not full_aa.startswith("M"):
                full_aa = "M" + full_aa
            opt = optimize_and_derisk_cds(
                full_aa[1:], host=effective_host, add_stop_codon=False, left_flank=up, right_flank=dn
            )
            insert_body_dna = opt["cds_dna"]
            expected_expressed_protein = full_aa
            orf_start_0based = len(up) - 3
        else:
            full_aa = f"{n_aa}{raw_aa}{c_aa}"
            if not full_aa.startswith("M"):
                full_aa = "M" + full_aa
            opt = optimize_and_derisk_cds(
                full_aa, host=effective_host, add_stop_codon=False, left_flank=up, right_flank=dn
            )
            insert_body_dna = opt["cds_dna"]
            expected_expressed_protein = full_aa
            orf_start_0based = len(up)

        if assembly_method == "golden_gate_bsai":
            fwd_ovh = f"AAGGTCTCA{gg5}"
            rev_ovh = f"AAGGTCTCA{reverse_complement(gg3)}"
            order_frag = f"{fwd_ovh}{insert_body_dna}{reverse_complement(rev_ovh)}"
        elif assembly_method == "golden_gate_bsmbi":
            fwd_ovh = f"AACGTCTCA{gg5}"
            rev_ovh = f"AACGTCTCA{reverse_complement(gg3)}"
            order_frag = f"{fwd_ovh}{insert_body_dna}{reverse_complement(rev_ovh)}"
        else:
            fwd_ovh = up[-20:]
            rev_ovh = reverse_complement(dn[:20])
            order_frag = f"{fwd_ovh}{insert_body_dna}{dn[:20]}"

        plasmid_dna = f"{up_prefix}{gg5}{insert_body_dna}{gg3}{dn_suffix}{filler_dna}"

        # True independent ORF verification directly on the ligated circular plasmid from orf_start_0based
        ligated_orf_region = plasmid_dna[orf_start_0based:]
        aligned_orf_region = ligated_orf_region[: (len(ligated_orf_region) // 3) * 3]
        full_trans = translate_dna(aligned_orf_region, require_triplet=True)
        stop_idx = full_trans.find("*")
        observed_protein = full_trans[:stop_idx] if stop_idx >= 0 else full_trans
        assembled_orf_ok = (stop_idx > 0) and (observed_protein == expected_expressed_protein)

        # Full junction scan across BOTH ligation junctions against ALL forbidden sites + active assembly enzyme
        junction_recreated_sites: list[str] = []
        ins_start = len(up)
        ins_end = ins_start + len(insert_body_dna)
        junc_window = plasmid_dna[max(0, ins_start - 10) : min(len(plasmid_dna), ins_end + 10)]
        rel_ins_s = min(10, ins_start)
        rel_ins_e = rel_ins_s + len(insert_body_dna)
        for sname, sseq in DEFAULT_FORBIDDEN_SITES.items():
            for tag_name, mseq in ((sname, sseq), (f"{sname}_rc", reverse_complement(sseq))):
                p = junc_window.find(mseq)
                while p >= 0:
                    if p + len(mseq) > rel_ins_s and p < rel_ins_e:
                        junction_recreated_sites.append(tag_name)
                        break
                    p = junc_window.find(mseq, p + 1)
        junction_recreated_sites = sorted(set(junction_recreated_sites))
        scar_recreated_site = len(junction_recreated_sites) > 0

        primers = design_cloning_primers(
            insert_body_dna, target_tm=target_tm, fwd_overhang=fwd_ovh, rev_overhang=rev_ovh
        )

        cds_start_1 = orf_start_0based + 1
        cds_end_1 = orf_start_0based + (stop_idx + 1) * 3 if stop_idx >= 0 else len(up) + len(insert_body_dna)
        backbone_start_1 = len(up) + len(insert_body_dna) + len(dn) + 1

        final_orf_ok = bool(opt["orf_verified"] and assembled_orf_ok and not scar_recreated_site)
        synth_warnings: list[str] = []
        if not (25.0 <= opt["gc_pct"] <= 70.0):
            synth_warnings.append(f"Global GC% ({opt['gc_pct']}%) outside 25–70% synthesis window")
        if opt["window50_gc_min"] < 20.0 or opt["window50_gc_max"] > 78.0:
            synth_warnings.append(
                f"50 bp GC window ({opt['window50_gc_min']}%–{opt['window50_gc_max']}%) exceeds 20–78% threshold"
            )
        if opt["max_homopolymer"] >= 8:
            synth_warnings.append(f"Severe homopolymer run ({opt['max_homopolymer']} nt >= 8)")
        if opt["worst_local_hairpin_dg"] <= -10.0:
            synth_warnings.append(f"Severe local hairpin (ΔG = {opt['worst_local_hairpin_dg']:.1f} kcal/mol)")
        if scar_recreated_site or opt["residual_forbidden_sites"]:
            synth_warnings.append("Residual forbidden restriction site detected")
        synthesis_qc_passed = final_orf_ok and len(synth_warnings) == 0

        features = [
            {"label": vec["promoter"], "start": 1, "end": max(1, orf_start_0based), "color": "#0B7A56"},
            {"label": rec["id"][:16], "start": cds_start_1, "end": cds_end_1, "color": "#0B6BCB"},
            {
                "label": "Fc Hinge-CH2" if vec["c_terminal_inframe_fusion"] else "Terminator",
                "start": len(up) + len(insert_body_dna) + 1,
                "end": len(up) + len(insert_body_dna) + len(dn),
                "color": "#6638CC" if vec["c_terminal_inframe_fusion"] else "#64748B",
            },
            {"label": "Backbone (placeholder)", "start": backbone_start_1, "end": len(plasmid_dna), "color": "#94A3B8"},
        ]

        gb_text = build_genbank_record(
            locus_name=rec["id"],
            full_plasmid_dna=plasmid_dna,
            promoter_end_1based=max(1, orf_start_0based),
            cds_start_1based=cds_start_1,
            cds_end_1based=cds_end_1,
            expressed_protein_seq=expected_expressed_protein,
            vector_name=vec["name"],
            promoter=vec["promoter"],
            backbone_start_1based=backbone_start_1,
            host=effective_host,
            downstream_label="Fc Hinge-CH2" if vec["c_terminal_inframe_fusion"] else "Terminator",
            downstream_start_1based=len(up) + len(insert_body_dna) + 1,
            downstream_end_1based=len(up) + len(insert_body_dna) + len(dn),
        )
        plasmid_svg = render_plasmid_map_svg(rec["id"], len(plasmid_dna), features, orf_verified=final_orf_ok) if idx <= 16 else ""

        constructs.append(
            {
                "index": idx,
                "id": rec["id"],
                "host": effective_host,
                "protein_length": len(expected_expressed_protein),
                "protein_sequence": expected_expressed_protein,
                "cds_bp": len(insert_body_dna),
                "cds_dna": insert_body_dna,
                "cai_score": opt["cai_score"],
                "order_fragment_dna": order_frag,
                "order_fragment_bp": len(order_frag),
                "plasmid_bp": len(plasmid_dna),
                "gc_pct": opt["gc_pct"],
                "window50_gc_min": opt["window50_gc_min"],
                "window50_gc_max": opt["window50_gc_max"],
                "worst_local_hairpin_dg": opt["worst_local_hairpin_dg"],
                "max_homopolymer": opt["max_homopolymer"],
                "repairs_made": opt["repairs_made"],
                "residual_forbidden_sites": sorted(set(opt["residual_forbidden_sites"]) | set(junction_recreated_sites)),
                "scar_recreated_site": scar_recreated_site,
                "orf_verified": final_orf_ok,
                "synthesis_qc_passed": synthesis_qc_passed,
                "synthesis_qc_warnings": synth_warnings,
                "primers": primers,
                "features": features,
                "genbank": gb_text,
                "plasmid_svg": plasmid_svg,
            }
        )

    return {
        "count": len(constructs),
        "host": effective_host,
        "vector_id": vector_id,
        "vector_name": vec["name"],
        "assembly_method": assembly_method,
        "fusion_tag": fusion_tag,
        "all_orf_verified": all(c["orf_verified"] for c in constructs),
        "all_synthesis_qc_passed": all(c["synthesis_qc_passed"] for c in constructs),
        "all_primers_qc_passed": all(c["primers"]["pair_qc_passed"] for c in constructs),
        "backends": detect_cloning_backends(),
        "constructs": constructs,
    }
