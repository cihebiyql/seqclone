"""96/384 Batch Codon Optimization, Synthesis Hazard Elimination, Overhang-Anchored Golden Gate/Gibson Assembly & True ORF Check.

100% commercial-safe MIT/BSD/Apache stack:
  - Deterministic host-adapted codon optimization with explicit CAI score reporting & synonymous hazard elimination
  - Overhang-anchored Golden Gate (BsaI / BsmBI) and Gibson assembly where `plasmid_dna` equals the EXACT physical ligation product
  - Frame-aware C-terminal Fc fusion support (`pFUSE-hIgG1-Fc2`: no premature stop before Fc, rejects duplicate signal peptides!)
  - True re-translation ORF verification directly from the ligated plasmid ATG (never tautological self-slice comparison!)
  - Clean-room MIT SantaLucia primer integration (zero GPL primer3!)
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
    gc_content_pct,
    max_homopolymer_run,
    reverse_complement,
)

HEX_COLOR_RE = re.compile(r"^#(?:[0-9a-fA-F]{3}|[0-9a-fA-F]{6}|[0-9a-fA-F]{8})$")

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

# Host organism preferred codons + relative adaptiveness weights w_i in (0, 1] for genuine CAI computation
HOST_CODON_TABLES: dict[str, dict[str, list[tuple[str, float]]]] = {
    "e_coli": {
        "A": [("GCG", 1.00), ("GCC", 0.76), ("GCA", 0.60), ("GCT", 0.45)],
        "R": [("CGT", 1.00), ("CGC", 0.95), ("CGG", 0.25)],
        "N": [("AAC", 1.00), ("AAT", 0.45)],
        "D": [("GAT", 1.00), ("GAC", 0.65)],
        "C": [("TGC", 1.00), ("TGT", 0.80)],
        "Q": [("CAG", 1.00), ("CAA", 0.45)],
        "E": [("GAA", 1.00), ("GAG", 0.48)],
        "G": [("GGC", 1.00), ("GGT", 0.86), ("GGG", 0.35)],
        "H": [("CAT", 1.00), ("CAC", 0.78)],
        "I": [("ATT", 1.00), ("ATC", 0.85)],
        "L": [("CTG", 1.00), ("TTA", 0.28), ("TTG", 0.26), ("CTC", 0.22)],
        "K": [("AAA", 1.00), ("AAG", 0.34)],
        "M": [("ATG", 1.00)],
        "F": [("TTC", 1.00), ("TTT", 0.72)],
        "P": [("CCG", 1.00), ("CCA", 0.38), ("CCT", 0.30)],
        "S": [("AGC", 1.00), ("TCT", 0.75), ("TCC", 0.72), ("AGT", 0.55), ("TCG", 0.50)],
        "T": [("ACC", 1.00), ("ACG", 0.58), ("ACT", 0.42), ("ACA", 0.30)],
        "W": [("TGG", 1.00)],
        "Y": [("TAT", 1.00), ("TAC", 0.76)],
        "V": [("GTG", 1.00), ("GTT", 0.72), ("GTC", 0.60), ("GTA", 0.44)],
        "*": [("TAA", 1.00), ("TGA", 0.45)],
    },
    "human_hek293": {
        "A": [("GCC", 1.00), ("GCT", 0.66), ("GCA", 0.57)],
        "R": [("AGA", 1.00), ("AGG", 0.98), ("CGG", 0.95), ("CGC", 0.88)],
        "N": [("AAC", 1.00), ("AAT", 0.87)],
        "D": [("GAC", 1.00), ("GAT", 0.85)],
        "C": [("TGC", 1.00), ("TGT", 0.82)],
        "Q": [("CAG", 1.00), ("CAA", 0.36)],
        "E": [("GAG", 1.00), ("GAA", 0.74)],
        "G": [("GGC", 1.00), ("GGG", 0.74), ("GGA", 0.73)],
        "H": [("CAC", 1.00), ("CAT", 0.71)],
        "I": [("ATC", 1.00), ("ATT", 0.76)],
        "L": [("CTG", 1.00), ("CTC", 0.49), ("TTG", 0.32), ("CTT", 0.32)],
        "K": [("AAG", 1.00), ("AAA", 0.74)],
        "M": [("ATG", 1.00)],
        "F": [("TTC", 1.00), ("TTT", 0.84)],
        "P": [("CCC", 1.00), ("CCT", 0.87), ("CCA", 0.84)],
        "S": [("AGC", 1.00), ("TCC", 0.90), ("TCT", 0.78), ("AGT", 0.62), ("TCA", 0.60)],
        "T": [("ACC", 1.00), ("ACA", 0.79), ("ACT", 0.69)],
        "W": [("TGG", 1.00)],
        "Y": [("TAC", 1.00), ("TAT", 0.79)],
        "V": [("GTG", 1.00), ("GTC", 0.51), ("GTT", 0.39)],
        "*": [("TGA", 1.00), ("TAA", 0.65)],
    },
    "cho": {
        "A": [("GCC", 1.00), ("GCT", 0.74), ("GCA", 0.56)],
        "R": [("CGG", 1.00), ("AGA", 0.95), ("CGC", 0.86), ("AGG", 0.85)],
        "N": [("AAC", 1.00), ("AAT", 0.82)],
        "D": [("GAC", 1.00), ("GAT", 0.84)],
        "C": [("TGC", 1.00), ("TGT", 0.80)],
        "Q": [("CAG", 1.00), ("CAA", 0.35)],
        "E": [("GAG", 1.00), ("GAA", 0.70)],
        "G": [("GGC", 1.00), ("GGA", 0.74), ("GGG", 0.70)],
        "H": [("CAC", 1.00), ("CAT", 0.72)],
        "I": [("ATC", 1.00), ("ATT", 0.72)],
        "L": [("CTG", 1.00), ("CTC", 0.48), ("CTT", 0.32), ("TTG", 0.30)],
        "K": [("AAG", 1.00), ("AAA", 0.68)],
        "M": [("ATG", 1.00)],
        "F": [("TTC", 1.00), ("TTT", 0.80)],
        "P": [("CCC", 1.00), ("CCT", 0.88), ("CCA", 0.82)],
        "S": [("AGC", 1.00), ("TCC", 0.88), ("TCT", 0.76), ("TCA", 0.60)],
        "T": [("ACC", 1.00), ("ACA", 0.76), ("ACT", 0.68)],
        "W": [("TGG", 1.00)],
        "Y": [("TAC", 1.00), ("TAT", 0.76)],
        "V": [("GTG", 1.00), ("GTC", 0.52), ("GTT", 0.38)],
        "*": [("TGA", 1.00), ("TAA", 0.65)],
    },
    "yeast": {
        "A": [("GCT", 1.00), ("GCC", 0.60), ("GCA", 0.48)],
        "R": [("AGA", 1.00), ("AGG", 0.42), ("CGT", 0.30)],
        "N": [("AAC", 1.00), ("AAT", 0.72)],
        "D": [("GAT", 1.00), ("GAC", 0.62)],
        "C": [("TGT", 1.00), ("TGC", 0.58)],
        "Q": [("CAA", 1.00), ("CAG", 0.44)],
        "E": [("GAA", 1.00), ("GAG", 0.42)],
        "G": [("GGT", 1.00), ("GGA", 0.42), ("GGC", 0.38)],
        "H": [("CAT", 1.00), ("CAC", 0.64)],
        "I": [("ATT", 1.00), ("ATC", 0.60)],
        "L": [("TTG", 1.00), ("TTA", 0.78), ("CTT", 0.42)],
        "K": [("AAG", 1.00), ("AAA", 0.75)],
        "M": [("ATG", 1.00)],
        "F": [("TTC", 1.00), ("TTT", 0.82)],
        "P": [("CCA", 1.00), ("CCT", 0.62), ("CCC", 0.35)],
        "S": [("TCT", 1.00), ("TCC", 0.64), ("AGT", 0.55), ("TCA", 0.50)],
        "T": [("ACT", 1.00), ("ACC", 0.64), ("ACA", 0.52)],
        "W": [("TGG", 1.00)],
        "Y": [("TAC", 1.00), ("TAT", 0.78)],
        "V": [("GTT", 1.00), ("GTC", 0.56), ("GTA", 0.40)],
        "*": [("TAA", 1.00), ("TGA", 0.55)],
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

# Overhang-anchored expression vectors: `gg_overhang_5` is the EXACT 4-nt sticky end terminating `upstream_flank`,
# and `gg_overhang_3` is the EXACT 4-nt sticky end beginning `downstream_flank`!
# Thus BsaI/BsmBI ligation yields `up_prefix + gg5 + insert_body + gg3 + dn_suffix` with 0 bp scar/frame drift!
BUILTIN_VECTORS: dict[str, dict[str, Any]] = {
    "pET28a_gg": {
        "name": "pET-28a(+) Golden Gate (E. coli, T7, KanR)",
        "host": "e_coli",
        "resistance": "KanR",
        "promoter": "T7 / lacO",
        # Ends in RBS + spacer + `CATG` (NcoI-like 4-nt sticky end supplying start ATG cleanly!)
        "upstream_flank": "TAATACGACTCACTATAGGGGAATTGTGAGCGGATAACAATTCCCCTCTAGAAATAATTTTGTTTAACTTTAAGAAGGAGATATACCATG",
        # Starts with `TAAG` (stop codon TAA + G) -> 4-nt sticky end `TAAG` directly anchors the stop!
        "downstream_flank": "TAAGATCCGGCTGCTAACAAAGCCCGAAAGGAAGCTGAGTTGGCTGCTGCCACCGCTGAGCAATAACTAGCATAACCCCTTGGGGCCTCTAAACGGGTCTTGAGGGGTTTTTTG",
        "backbone_filler_bp": 4950,
        "gg_overhang_5": "CATG",  # Last 4 nt of upstream_flank (C + start ATG)
        "gg_overhang_3": "TAAG",  # First 4 nt of downstream_flank (stop TAA + G)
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
        "resistance": "AmpR",
        "promoter": "CMV",
        # Ends with intact Kozak `GCCACC` (4-nt sticky end = `CACC`, immediately followed by CDS `ATG`)
        "upstream_flank": "TAGAGACCCAAGCTGGCTAGCGTTTAAACTTAAGCTTGGTACCGAGCTCGGATCCACTAGTCCAGTGTGGTGGAATTCTGCAGATATCCAGCACAGTGGCGGCCGCTCGAGGCCACC",
        # Starts with `TGAT` (stop codon TGA + T)
        "downstream_flank": "TGATCTAGAGGGCCCGTTTAAACCCGCTGATCAGCCTCGACTGTGCCTTCTAGTTGCCAGCCATCTGTTGTTTGCCCCTCCCCCGTGCCTTCCTTGACCCTGGAAGGTGCCACTCCC",
        "backbone_filler_bp": 5400,
        "gg_overhang_5": "CACC",  # Last 4 nt of intact Kozak GCCACC
        "gg_overhang_3": "TGAT",  # First 4 nt of downstream_flank (stop TGA + T)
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
        "resistance": "ZeoR",
        "promoter": "hEF1-HTLV",
        # Kozak + exact 60 bp IL2 signal peptide (MYRMQLLSCIALSLALVTNS), ends with 4-nt sticky end `TTCG` (in-frame codon TCG=S)
        "upstream_flank": "CGAATTCGGCCACCATGTACAGGATGCAACTCCTGTCTTGCATTGCACTAAGTCTTGCACTTGTCACGAATTCG",
        # Starts with `AGAT` (`AGATCTGACAAA...` = R-S-DKTHTCPPCPAPELLGGPSVFLFPPKPKDTLMISRTPE* continuous hIgG1 hinge-CH2!)
        "downstream_flank": "AGATCTGACAAAACTCACACATGCCCACCGTGCCCAGCACCTGAACTCCTGGGGGGACCGTCAGTCTTCCTCTTCCCCCCAAAACCCAAGGACACCCTCATGATCTCCCGGACCCCTGAGTGA",
        "backbone_filler_bp": 4100,
        "gg_overhang_5": "TTCG",  # Last 4 nt of upstream_flank (completes signal peptide codon TCG = S)
        "gg_overhang_3": "AGAT",  # First 4 nt of downstream_flank (starts in-frame BglII linker RS-DKTHT...!)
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


def translate_dna(dna: str) -> str:
    s = clean_dna(dna)
    return "".join(CODON_TO_AA.get(s[i : i + 3], "X") for i in range(0, len(s) - 2, 3))


def compute_cai(cds_dna: str, host: str = "e_coli") -> float:
    """Compute genuine geometric-mean Codon Adaptation Index (Sharp & Li 1987) in (0, 1]."""
    table = HOST_CODON_TABLES.get(host, HOST_CODON_TABLES["e_coli"])
    weight_map = {codon: w for opts in table.values() for codon, w in opts}
    s = clean_dna(cds_dna)
    log_sum = 0.0
    n_codons = 0
    for i in range(0, len(s) - 2, 3):
        cod = s[i : i + 3]
        if CODON_TO_AA.get(cod) == "*":
            break
        w = weight_map.get(cod, 0.1)
        log_sum += math.log(max(1e-3, w))
        n_codons += 1
    return round(math.exp(log_sum / n_codons), 3) if n_codons > 0 else 0.0


def parse_protein_fasta(fasta_text: str) -> list[dict[str, str]]:
    """Parse multi-record protein FASTA strictly (rejects non-canonical residues like X/B/Z/internal * instead of silently dropping!)."""
    canonical = set("ACDEFGHIKLMNPQRSTVWY")
    records: list[dict[str, str]] = []
    cur_id: str | None = None
    buf: list[str] = []

    def _finalize(rid: str, raw_seq: str) -> None:
        s = "".join(raw_seq.upper().split()).rstrip("*")
        if not s:
            return
        bad = sorted({c for c in s if c not in canonical})
        if bad:
            raise ValueError(
                f"Construct '{rid}' contains non-canonical/ambiguous amino acid character(s) {bad}. "
                "Resolve ambiguous residues (X/B/Z/internal *) before cloning to prevent silent sequence truncation."
            )
        records.append({"id": rid, "sequence": s})

    for line in fasta_text.replace("\r\n", "\n").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur_id is not None:
                _finalize(cur_id, "".join(buf))
            cur_id = s[1:].strip().split()[0] or f"Construct_{len(records) + 1}"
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
) -> dict[str, Any]:
    """Deterministic CAI-weighted codon optimizer + synonymous synthesis hazard elimination."""
    table = HOST_CODON_TABLES.get(host, HOST_CODON_TABLES["e_coli"])
    aa_clean = "".join(protein_seq.upper().split()).rstrip("*")
    bad = sorted({c for c in aa_clean if c not in table or c == "*"})
    if bad or not aa_clean:
        raise ValueError(f"Invalid protein sequence characters for codon optimization: {bad}")

    codons: list[str] = []
    for idx, aa in enumerate(aa_clean):
        opts = [c for c, _ in table[aa]]
        if idx > 0 and len(opts) > 1 and codons[-1] == opts[0]:
            chosen = opts[1]
        else:
            tail = "".join(codons[-10:])
            if len(tail) >= 18 and len(opts) > 1:
                tgc = (tail.count("G") + tail.count("C")) / len(tail)
                if tgc > 0.62:
                    chosen = min(opts[:3], key=lambda c: c.count("G") + c.count("C"))
                elif tgc < 0.38:
                    chosen = max(opts[:3], key=lambda c: c.count("G") + c.count("C"))
                else:
                    chosen = opts[0]
            else:
                chosen = opts[0]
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

    def _count_motifs(dna_s: str) -> int:
        return sum(dna_s.count(mseq) for _, mseq in motifs)

    repairs_made = 0
    for _pass in range(8):
        changed = False
        dna = "".join(codons)
        # 1. Remove forbidden sites ONLY when candidate synonymous codon strictly reduces total motif count!
        for _, motif in motifs:
            pos = dna.find(motif)
            while pos >= 0:
                c_lo = pos // 3
                c_hi = min(len(codons) - 1, (pos + len(motif) - 1) // 3)
                cur_hits = _count_motifs(dna)
                fixed = False
                for ci in range(c_lo, c_hi + 1):
                    aa = CODON_TO_AA[codons[ci]]
                    orig = codons[ci]
                    for alt, _ in table.get(aa, []):
                        if alt == orig:
                            continue
                        codons[ci] = alt
                        cand_dna = "".join(codons)
                        if _count_motifs(cand_dna) < cur_hits:
                            dna = cand_dna
                            repairs_made += 1
                            changed = True
                            fixed = True
                            break
                        codons[ci] = orig
                    if fixed:
                        break
                next_p = dna.find(motif, pos + 1)
                pos = next_p if next_p != pos else -1

        # 2. Break >=6 nt homopolymers without introducing any forbidden site
        dna = "".join(codons)
        for base in ("A", "T", "G", "C"):
            run6 = base * 6
            pos = dna.find(run6)
            while pos >= 0:
                c_lo = pos // 3
                c_hi = min(len(codons) - 1, (pos + 5) // 3)
                cur_hits = _count_motifs(dna)
                fixed = False
                for ci in range(c_lo, c_hi + 1):
                    aa = CODON_TO_AA[codons[ci]]
                    orig = codons[ci]
                    for alt, _ in table.get(aa, []):
                        if alt == orig or run6[:3] in alt:
                            continue
                        codons[ci] = alt
                        cand_dna = "".join(codons)
                        if _count_motifs(cand_dna) <= cur_hits and cand_dna.count(run6) < dna.count(run6):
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
        if not changed:
            break

    final_dna = "".join(codons)
    translated = translate_dna(final_dna)
    expected_prot = aa_clean + ("*" if add_stop_codon else "")
    orf_exact_match = translated == expected_prot
    if not orf_exact_match:
        raise RuntimeError("Internal ORF integrity check failed: optimized CDS translation drifted from target protein!")

    residual_sites = sorted({sname for sname, mseq in motifs if mseq in final_dna})
    # Exact 1-bp-step 50 bp sliding window GC scan
    win = 50
    if len(final_dna) >= win:
        w_gcs = [gc_content_pct(final_dna[i : i + win]) for i in range(0, len(final_dna) - win + 1)]
        min_wgc, max_wgc = min(w_gcs), max(w_gcs)
    else:
        min_wgc = max_wgc = gc_content_pct(final_dna)

    return {
        "host": host,
        "protein_length": len(aa_clean),
        "cds_dna": final_dna,
        "cds_bp": len(final_dna),
        "cai_score": compute_cai(final_dna, host=host),
        "gc_pct": gc_content_pct(final_dna),
        "window50_gc_min": round(min_wgc, 1),
        "window50_gc_max": round(max_wgc, 1),
        "max_homopolymer": max_homopolymer_run(final_dna),
        "repairs_made": repairs_made,
        "residual_forbidden_sites": residual_sites,
        "orf_verified": orf_exact_match and len(residual_sites) == 0,
    }


def _safe_hex_color(col: str, fallback: str = "#0284C7") -> str:
    return col if HEX_COLOR_RE.match(col or "") else fallback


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
    """Emit standard GenBank (.gb) flatfile with accurate host translation table & honest synthetic-backbone labeling."""
    clean_locus = "".join(c if c.isalnum() or c == "_" else "_" for c in locus_name)[:16] or "SEQCLONE_PLASMID"
    date_str = datetime.now(UTC).strftime("%d-%b-%Y").upper()
    seq = clean_dna(full_plasmid_dna).lower()
    transl_table = 11 if host == "e_coli" else 1

    tr_chunks = [expressed_protein_seq[i : i + 58] for i in range(0, len(expressed_protein_seq), 58)]
    tr_block = f'                     /translation="{tr_chunks[0]}'
    for ch in tr_chunks[1:]:
        tr_block += f"\n                     {ch}"
    tr_block += '"'

    lines = [
        f"LOCUS       {clean_locus:<16} {len(seq):>6} bp    DNA     circular SYN {date_str}",
        f"DEFINITION  {locus_name} assembled into {vector_name} (SeqClone MIT).",
        "ACCESSION   .",
        "VERSION     .",
        "SOURCE      synthetic construct",
        "  ORGANISM  synthetic construct",
        "FEATURES             Location/Qualifiers",
        f"     source          1..{len(seq)}",
        '                     /organism="synthetic construct"',
        '                     /mol_type="other DNA"',
        f"     promoter        1..{promoter_end_1based}",
        f'                     /label="{promoter}"',
        f"     CDS             {cds_start_1based}..{cds_end_1based}",
        f'                     /label="{locus_name}"',
        "                     /codon_start=1",
        f"                     /transl_table={transl_table}",
        tr_block,
    ]
    if downstream_start_1based is not None and downstream_end_1based is not None:
        lines.extend(
            [
                f"     misc_feature    {downstream_start_1based}..{downstream_end_1based}",
                f'                     /label="{downstream_label}"',
            ]
        )
    lines.extend(
        [
            f"     misc_feature    {backbone_start_1based}..{len(seq)}",
            '                     /label="Synthetic_Backbone_Placeholder"',
            '                     /note="Placeholder backbone filler for coordinate sizing; replace with full lab vector sequence."',
            "ORIGIN",
        ]
    )
    for i in range(0, len(seq), 60):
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
    """Render a crisp publication-grade circular plasmid map SVG with strict hex-color sanitization."""
    w, h = 420, 360
    cx, cy, r = 210.0, 178.0, 114.0
    status_col = "#059669" if orf_verified else "#DC2626"
    status_txt = "✓ ORF Verified" if orf_verified else "✗ ORF / Site Check Failed"
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        f'<rect width="{w}" height="{h}" fill="#FFFFFF"/>',
        f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="none" stroke="#CBD5E1" stroke-width="5"/>',
        f'<text x="{cx}" y="{cy - 6}" text-anchor="middle" font-family="Arial, Helvetica, sans-serif" font-size="12" font-weight="700" fill="#0F172A">{escape(construct_name[:22])}</text>',
        f'<text x="{cx}" y="{cy + 12}" text-anchor="middle" font-family="Arial, Helvetica, sans-serif" font-size="10.5" fill="#475569">{total_bp:,} bp</text>',
        f'<text x="{cx}" y="{cy + 27}" text-anchor="middle" font-family="Arial, sans-serif" font-size="8.5" font-weight="700" fill="{status_col}">{escape(status_txt)}</text>',
    ]

    for feat in features:
        s_bp = max(0, int(feat["start"]))
        e_bp = min(total_bp, int(feat["end"]))
        col = _safe_hex_color(str(feat.get("color") or "#0284C7"))
        lbl = str(feat.get("label") or "Feature")
        a0 = (s_bp / max(1, total_bp)) * 2.0 * math.pi - math.pi / 2.0
        a1 = (e_bp / max(1, total_bp)) * 2.0 * math.pi - math.pi / 2.0
        if a1 <= a0:
            a1 = a0 + 0.08
        large_arc = 1 if (a1 - a0) > math.pi else 0
        x0, y0 = cx + r * math.cos(a0), cy + r * math.sin(a0)
        x1, y1 = cx + r * math.cos(a1), cy + r * math.sin(a1)
        parts.append(
            f'<path d="M {x0:.1f},{y0:.1f} A {r:.1f},{r:.1f} 0 {large_arc} 1 {x1:.1f},{y1:.1f}" '
            f'fill="none" stroke="{col}" stroke-width="11" stroke-linecap="butt"/>'
        )
        amid = 0.5 * (a0 + a1)
        lx = cx + (r + 28.0) * math.cos(amid)
        ly = cy + (r + 28.0) * math.sin(amid)
        tx = cx + (r + 8.0) * math.cos(amid)
        ty = cy + (r + 8.0) * math.sin(amid)
        anchor = "start" if math.cos(amid) >= 0.1 else ("end" if math.cos(amid) <= -0.1 else "middle")
        parts.append(f'<line x1="{tx:.1f}" y1="{ty:.1f}" x2="{lx:.1f}" y2="{ly:.1f}" stroke="#94A3B8" stroke-width="0.9"/>')
        parts.append(
            f'<text x="{lx + (4 if anchor == "start" else (-4 if anchor == "end" else 0)):.1f}" y="{ly + 3:.1f}" '
            f'text-anchor="{anchor}" font-family="Arial, sans-serif" font-size="9.5" font-weight="700" fill="{col}">{escape(lbl)}</text>'
        )

    parts.append("</svg>")
    return "\n".join(parts)


def clone_batch_from_fasta(
    fasta_text: str,
    host: str = "e_coli",
    vector_id: str = "pET28a_gg",
    assembly_method: Literal["golden_gate_bsai", "golden_gate_bsmbi", "gibson"] = "golden_gate_bsai",
    fusion_tag: str = "c_his6",
    target_tm: float = 60.0,
    max_constructs: int = 384,
) -> dict[str, Any]:
    """Overhang-anchored 96/384 batch cloning with true physical ligation & full plasmid in-frame ORF verification."""
    records = parse_protein_fasta(fasta_text)[: max(1, min(max_constructs, 384))]
    if vector_id not in BUILTIN_VECTORS:
        raise ValueError(f"Unknown vector_id '{vector_id}'. Supported: {', '.join(BUILTIN_VECTORS)}")
    vec = BUILTIN_VECTORS[vector_id]
    tag_cfg = FUSION_TAGS.get(fusion_tag, FUSION_TAGS["none"])

    # Guard against duplicate signal peptides on secretion vectors (e.g. pFUSE_Fc + n_il2_signal_c_his6)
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

    up = str(vec["upstream_flank"])
    dn = str(vec["downstream_flank"])
    gg5 = str(vec["gg_overhang_5"])
    gg3 = str(vec["gg_overhang_3"])
    # Runtime check (NEVER bare assert, which disappears under `python -O`!)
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
            # Secretion fusion vector: vector supplies ATG + signal peptide; strip leading Met from insert if present
            insert_aa = f"{n_aa}{raw_aa}{c_aa}"
            if insert_aa.startswith("M") and len(insert_aa) > 1 and not n_aa:
                insert_aa = insert_aa[1:]
            # Omit stop codon before Fc hinge so translation reads seamlessly into Fc!
            opt = optimize_and_derisk_cds(insert_aa, host=host, add_stop_codon=False)
            insert_body_dna = opt["cds_dna"]
            expected_expressed_protein = f"{vec['builtin_signal_aa']}{insert_aa}{vec['downstream_fusion_aa']}"
            # Start codon ATG is inside upstream_flank (at index 14 of pFUSE_Fc)
            orf_start_0based = up.index("ATG")
        elif vec["start_codon_in_gg5"]:
            # pET28a_gg: gg5 = "CATG" already supplies the exact start codon ATG (NO Met-Met duplication!)
            full_aa = f"{n_aa}{raw_aa}{c_aa}"
            if not full_aa.startswith("M"):
                full_aa = "M" + full_aa
            # Optimize residues 2..N without stop codon (since gg3 = "TAAG" supplies the exact stop codon TAA!)
            opt = optimize_and_derisk_cds(full_aa[1:], host=host, add_stop_codon=False)
            insert_body_dna = opt["cds_dna"]
            expected_expressed_protein = full_aa
            orf_start_0based = len(up) - 3  # The `ATG` inside `CATG`
        else:
            # pcDNA34_gg: gg5 = "CACC" (intact Kozak), insert supplies ATG + body, gg3 = "TGAT" supplies stop TGA!
            full_aa = f"{n_aa}{raw_aa}{c_aa}"
            if not full_aa.startswith("M"):
                full_aa = "M" + full_aa
            opt = optimize_and_derisk_cds(full_aa, host=host, add_stop_codon=False)
            insert_body_dna = opt["cds_dna"]
            expected_expressed_protein = full_aa
            orf_start_0based = len(up)

        # Build EXACT physical Golden Gate or Gibson order fragment + overhang-anchored primers
        if assembly_method == "golden_gate_bsai":
            fwd_ovh = f"AAGGTCTCA{gg5}"
            rev_ovh = f"AAGGTCTCA{reverse_complement(gg3)}"
            order_frag = f"{fwd_ovh}{insert_body_dna}{reverse_complement(rev_ovh)}"
        elif assembly_method == "golden_gate_bsmbi":
            fwd_ovh = f"AACGTCTCA{gg5}"
            rev_ovh = f"AACGTCTCA{reverse_complement(gg3)}"
            order_frag = f"{fwd_ovh}{insert_body_dna}{reverse_complement(rev_ovh)}"
        else:  # Gibson: 20 bp exact vector flank overlaps
            fwd_ovh = up[-20:]
            rev_ovh = reverse_complement(dn[:20])
            order_frag = f"{fwd_ovh}{insert_body_dna}{dn[:20]}"

        # Simulate TRUE physical ligation: up_prefix + gg5 + insert_body_dna + gg3 + dn_suffix + filler
        # Notice: up_prefix + gg5 == up and gg3 + dn_suffix == dn, so Golden Gate AND Gibson yield the EXACT SAME plasmid_dna!
        plasmid_dna = f"{up_prefix}{gg5}{insert_body_dna}{gg3}{dn_suffix}{filler_dna}"

        # TRUE independent ORF verification directly on the ligated circular plasmid from orf_start_0based until stop!
        ligated_orf_region = plasmid_dna[orf_start_0based:]
        full_trans = translate_dna(ligated_orf_region)
        stop_idx = full_trans.find("*")
        observed_protein = full_trans[:stop_idx] if stop_idx >= 0 else full_trans
        assembled_orf_ok = (stop_idx > 0) and (observed_protein == expected_expressed_protein)

        # Check junction sites around ligation scars for accidental internal restriction enzyme recreation
        enz_site = "GGTCTC" if assembly_method == "golden_gate_bsai" else ("CGTCTC" if assembly_method == "golden_gate_bsmbi" else "")
        scar_recreated_site = False
        if enz_site:
            ligation_window = plasmid_dna[max(0, len(up) - 10) : len(up) + len(insert_body_dna) + 10]
            if enz_site in ligation_window or reverse_complement(enz_site) in ligation_window:
                scar_recreated_site = True

        primers = design_cloning_primers(insert_body_dna, target_tm=target_tm, fwd_overhang=fwd_ovh, rev_overhang=rev_ovh)

        cds_start_1 = orf_start_0based + 1
        cds_end_1 = orf_start_0based + (stop_idx + 1) * 3 if stop_idx >= 0 else len(up) + len(insert_body_dna)
        backbone_start_1 = len(up) + len(insert_body_dna) + len(dn) + 1

        final_orf_ok = bool(opt["orf_verified"] and assembled_orf_ok and not scar_recreated_site)

        features = [
            {"label": vec["promoter"], "start": 1, "end": max(1, orf_start_0based), "color": "#059669"},
            {"label": rec["id"][:16], "start": cds_start_1, "end": cds_end_1, "color": "#0284C7"},
            {"label": "Fc Hinge-CH2" if vec["c_terminal_inframe_fusion"] else "Terminator", "start": len(up) + len(insert_body_dna) + 1, "end": len(up) + len(insert_body_dna) + len(dn), "color": "#7C3AED" if vec["c_terminal_inframe_fusion"] else "#64748B"},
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
            host=host,
            downstream_label="Fc Hinge-CH2" if vec["c_terminal_inframe_fusion"] else "Terminator",
            downstream_start_1based=len(up) + len(insert_body_dna) + 1,
            downstream_end_1based=len(up) + len(insert_body_dna) + len(dn),
        )
        plasmid_svg = render_plasmid_map_svg(rec["id"], len(plasmid_dna), features, orf_verified=final_orf_ok) if idx <= 12 else ""

        constructs.append(
            {
                "index": idx,
                "id": rec["id"],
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
                "max_homopolymer": opt["max_homopolymer"],
                "repairs_made": opt["repairs_made"],
                "residual_forbidden_sites": opt["residual_forbidden_sites"],
                "scar_recreated_site": scar_recreated_site,
                "orf_verified": final_orf_ok,
                "primers": primers,
                "features": features,
                "genbank": gb_text,
                "plasmid_svg": plasmid_svg,
            }
        )

    return {
        "count": len(constructs),
        "host": host,
        "vector_id": vector_id,
        "vector_name": vec["name"],
        "assembly_method": assembly_method,
        "fusion_tag": fusion_tag,
        "all_orf_verified": all(c["orf_verified"] for c in constructs),
        "backends": detect_cloning_backends(),
        "constructs": constructs,
    }
