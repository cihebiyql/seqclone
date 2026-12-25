"""Clean-room MIT SantaLucia (1998/2004) Nearest-Neighbor Thermodynamic Primer Calculator & Designer.

100% original MIT implementation from published biophysical equations — STRICTLY ZERO GPL-2.0 primer3/primer3-py!
References:
  - SantaLucia, J. (1998) Proc. Natl. Acad. Sci. USA 95(4):1460-1465
  - SantaLucia, J. & Hicks, D. (2004) Annu. Rev. Biophys. Biomol. Struct. 33:415-440
  - Owczarzy, R. et al. (2008) Biochemistry 47(19):5336-5353 (Mg2+/Na+/dNTP salt correction)
"""

from __future__ import annotations

import math
from typing import Any

R_KCAL = 1.98720425864083e-3

# Unified DNA/DNA nearest-neighbor enthalpy (kcal/mol) and entropy (cal/(mol*K)) at 1 M NaCl
# (SantaLucia & Hicks 2004, Table 1)
NN_PARAMS: dict[str, tuple[float, float]] = {
    "AA": (-7.6, -21.3),
    "TT": (-7.6, -21.3),
    "AT": (-7.2, -20.4),
    "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7),
    "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4),
    "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0),
    "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2),
    "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2),
    "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9),
    "CC": (-8.0, -19.9),
}

INIT_DH = 0.2      # kcal/mol
INIT_DS = -5.7     # cal/(mol*K)
TERM_AT_DH = 2.2   # kcal/mol
TERM_AT_DS = 6.9   # cal/(mol*K)
SYMMETRY_DS = -1.4 # cal/(mol*K)

_COMP_STRICT = str.maketrans("ACGT", "TGCA")


def clean_dna(seq: str) -> str:
    """Strictly validate and normalize DNA sequence (ignores whitespace; rejects non-ACGT bases like U/N!)."""
    stripped = "".join(seq.upper().split())
    for idx, ch in enumerate(stripped, start=1):
        if ch not in "ACGT":
            raise ValueError(
                f"Invalid non-ACGT DNA base '{ch}' at position {idx}. "
                "Convert RNA (U->T) or resolve ambiguous bases (N/R/Y) explicitly before primer/cloning calculation."
            )
    return stripped


def reverse_complement(seq: str) -> str:
    return clean_dna(seq).translate(_COMP_STRICT)[::-1]


def gc_content_pct(seq: str) -> float:
    s = clean_dna(seq)
    if not s:
        return 0.0
    return round(100.0 * (s.count("G") + s.count("C")) / len(s), 1)


def max_homopolymer_run(seq: str) -> int:
    s = clean_dna(seq)
    if not s:
        return 0
    best = 1
    cur = 1
    for i in range(1, len(s)):
        if s[i] == s[i - 1]:
            cur += 1
            best = max(best, cur)
        else:
            cur = 1
    return best


def calculate_tm_santalucia(
    seq: str,
    oligo_conc_nm: float = 250.0,
    na_conc_mm: float = 50.0,
    mg_conc_mm: float = 1.5,
    dntp_conc_mm: float = 0.2,
    temp_c: float = 37.0,
) -> dict[str, Any]:
    """Calculate duplex Tm (°C), ΔH° (kcal/mol), 1M & salt-adjusted ΔS° (cal/mol·K) & ΔG° via SantaLucia 2004 + Owczarzy 2008."""
    s = clean_dna(seq)
    n = len(s)
    if n < 2:
        raise ValueError("Oligo sequence must contain at least 2 DNA bases (A/C/G/T).")

    dh = INIT_DH
    ds = INIT_DS
    for i in range(n - 1):
        step_dh, step_ds = NN_PARAMS[s[i : i + 2]]
        dh += step_dh
        ds += step_ds

    if s[0] in ("A", "T"):
        dh += TERM_AT_DH
        ds += TERM_AT_DS
    if s[-1] in ("A", "T"):
        dh += TERM_AT_DH
        ds += TERM_AT_DS

    is_self_comp = s == reverse_complement(s)
    if is_self_comp:
        ds += SYMMETRY_DS

    ct_m = max(1e-12, oligo_conc_nm * 1e-9)
    c_eff = ct_m if is_self_comp else (ct_m / 4.0)
    ds_kcal = ds / 1000.0
    tm_1m_k = dh / (ds_kcal + R_KCAL * math.log(c_eff))

    monovalent_m = max(1e-6, na_conc_mm * 1e-3)
    free_mg_m = max(0.0, (mg_conc_mm - dntp_conc_mm) * 1e-3)
    f_gc = (s.count("G") + s.count("C")) / float(n)

    if free_mg_m <= 1e-9:
        inv_tm = (1.0 / tm_1m_k) + (4.29 * f_gc - 3.95) * 1e-5 * math.log(monovalent_m) + 9.40e-6 * (
            math.log(monovalent_m) ** 2
        )
        tm_k = 1.0 / inv_tm
    else:
        ratio = math.sqrt(free_mg_m) / monovalent_m
        if ratio < 0.22:
            inv_tm = (1.0 / tm_1m_k) + (4.29 * f_gc - 3.95) * 1e-5 * math.log(monovalent_m) + 9.40e-6 * (
                math.log(monovalent_m) ** 2
            )
            tm_k = 1.0 / inv_tm
        else:
            a = 3.92e-5
            b = -9.11e-6
            c = 6.26e-5
            d = 1.42e-5
            e = -4.82e-4
            f = 5.25e-4
            g = 8.31e-5
            if ratio < 6.0:
                a *= 0.843 - 0.352 * math.sqrt(monovalent_m) * math.log(monovalent_m)
                d *= 1.279 - 4.03e-3 * math.log(monovalent_m) - 8.03e-3 * (math.log(monovalent_m) ** 2)
                g *= 0.486 - 0.258 * math.log(monovalent_m) + 5.25e-3 * (math.log(monovalent_m) ** 3)
            ln_mg = math.log(free_mg_m)
            inv_tm = (
                (1.0 / tm_1m_k)
                + a
                + b * ln_mg
                + f_gc * (c + d * ln_mg)
                + (1.0 / (2.0 * (n - 1))) * (e + f * ln_mg + g * (ln_mg**2))
            )
            tm_k = 1.0 / inv_tm

    tm_c = tm_k - 273.15
    na_eq = monovalent_m + 3.3 * math.sqrt(free_mg_m)
    ds_salt = ds + 0.368 * (n - 1) * math.log(max(1e-6, na_eq))
    dg_temp = dh - (temp_c + 273.15) * (ds_salt / 1000.0)

    return {
        "sequence": s,
        "length": n,
        "gc_pct": gc_content_pct(s),
        "tm_c": round(tm_c, 2),
        "tm_1m_na_c": round(tm_1m_k - 273.15, 2),
        "dh_kcal_mol": round(dh, 2),
        "ds_1m_cal_mol_k": round(ds, 2),
        "ds_salt_cal_mol_k": round(ds_salt, 2),
        "dg_37c_kcal_mol": round(dg_temp, 2),
        "gc_clamp_3prime": sum(1 for ch in s[-5:] if ch in ("G", "C")),
        "max_homopolymer": max_homopolymer_run(s),
        "method": "SantaLucia_2004_Owczarzy_2008_MIT",
    }


def _duplex_best_dg(seq1: str, seq2: str, temp_c: float = 37.0, require_3prime: bool = False) -> float:
    """Estimate strongest ungapped antiparallel duplex ΔG (kcal/mol); optionally restricted to 3'-extensible dimers."""
    s1 = clean_dna(seq1)
    s2_rev = clean_dna(seq2)[::-1]
    comp_map = {"A": "T", "T": "A", "C": "G", "G": "C"}
    t_k = temp_c + 273.15
    best_dg = 0.0
    n1, n2 = len(s1), len(s2_rev)
    for shift in range(-(n2 - 2), n1 - 1):
        cur_dh = 0.0
        cur_ds = 0.0
        run_len = 0
        touches_3p = False
        for i in range(n1):
            j = i - shift
            if 0 <= j < n2 and comp_map.get(s1[i]) == s2_rev[j]:
                if run_len == 0:
                    cur_dh = INIT_DH
                    cur_ds = INIT_DS
                    touches_3p = False
                else:
                    step = s1[i - 1 : i + 1]
                    sdh, sds = NN_PARAMS[step]
                    cur_dh += sdh
                    cur_ds += sds
                run_len += 1
                # Last 4 bases of 3' end of seq1 (i >= n1-4) or 3' end of seq2 (j <= 3 in reversed s2)
                if i >= n1 - 4 or j <= 3:
                    touches_3p = True
                if run_len >= 3 and (not require_3prime or touches_3p):
                    dg = cur_dh - t_k * (cur_ds / 1000.0)
                    if dg < best_dg:
                        best_dg = dg
            else:
                run_len = 0
                cur_dh = 0.0
                cur_ds = 0.0
                touches_3p = False
    return round(best_dg, 2)


def estimate_hairpin_dg(seq: str, min_loop: int = 3, temp_c: float = 37.0) -> float:
    """Estimate strongest intramolecular hairpin stem-loop ΔG (kcal/mol) at temp_c."""
    s = clean_dna(seq)
    n = len(s)
    if n < 2 * 3 + min_loop:
        return 0.0
    comp_map = {"A": "T", "T": "A", "C": "G", "G": "C"}
    t_k = temp_c + 273.15
    # Temperature-scaled loop entropy penalty relative to 310.15 K (37 C)
    loop_dg37 = {3: 3.5, 4: 3.5, 5: 3.3, 6: 4.0, 7: 4.2, 8: 4.3}
    t_scale = t_k / 310.15
    best_dg = 0.0
    for i in range(n - min_loop - 2):
        for loop_len in range(min_loop, min(9, n - i - 2)):
            left = i
            right = i + loop_len + 1
            stem_dh = 0.0
            stem_ds = 0.0
            stem_len = 0
            while left >= 0 and right < n and comp_map.get(s[left]) == s[right]:
                if stem_len >= 1:
                    step = s[left : left + 2]
                    sdh, sds = NN_PARAMS[step]
                    stem_dh += sdh
                    stem_ds += sds
                stem_len += 1
                if stem_len >= 3:
                    dg = (stem_dh - t_k * (stem_ds / 1000.0)) + loop_dg37.get(loop_len, 4.5) * t_scale
                    if dg < best_dg:
                        best_dg = dg
                left -= 1
                right += 1
    return round(best_dg, 2)


def evaluate_primer(
    seq: str,
    oligo_conc_nm: float = 250.0,
    na_conc_mm: float = 50.0,
    mg_conc_mm: float = 1.5,
    dntp_conc_mm: float = 0.2,
) -> dict[str, Any]:
    """Full clean-room MIT thermodynamic + secondary-structure + 3'-extensible dimer audit of a single primer."""
    thermo = calculate_tm_santalucia(
        seq,
        oligo_conc_nm=oligo_conc_nm,
        na_conc_mm=na_conc_mm,
        mg_conc_mm=mg_conc_mm,
        dntp_conc_mm=dntp_conc_mm,
    )
    self_dimer = _duplex_best_dg(thermo["sequence"], thermo["sequence"], require_3prime=False)
    self_dimer_3p = _duplex_best_dg(thermo["sequence"], thermo["sequence"], require_3prime=True)
    hairpin = estimate_hairpin_dg(thermo["sequence"])
    warnings: list[str] = []
    if thermo["gc_pct"] < 35.0 or thermo["gc_pct"] > 68.0:
        warnings.append(f"GC% ({thermo['gc_pct']}%) outside 35–68% target window")
    if thermo["max_homopolymer"] >= 5:
        warnings.append(f"Long homopolymer run ({thermo['max_homopolymer']} nt)")
    if self_dimer <= -6.5:
        warnings.append(f"Self-dimer risk (ΔG = {self_dimer:.1f} kcal/mol)")
    if self_dimer_3p <= -3.5:
        warnings.append(f"3'-end extensible self-dimer risk (ΔG = {self_dimer_3p:.1f} kcal/mol)")
    if hairpin <= -3.5:
        warnings.append(f"Hairpin risk (ΔG = {hairpin:.1f} kcal/mol)")
    if thermo["gc_clamp_3prime"] == 0 or thermo["gc_clamp_3prime"] >= 4:
        warnings.append(f"Suboptimal 3' GC clamp ({thermo['gc_clamp_3prime']} G/C in last 5 nt)")
    return {
        **thermo,
        "self_dimer_dg": self_dimer,
        "self_dimer_3prime_dg": self_dimer_3p,
        "hairpin_dg": hairpin,
        "warnings": warnings,
    }


def _pick_best_annealing_primer(
    template_5_to_3: str,
    target_tm: float = 60.0,
    min_len: int = 15,
    max_len: int = 32,
    oligo_conc_nm: float = 250.0,
    na_conc_mm: float = 50.0,
    mg_conc_mm: float = 1.5,
    dntp_conc_mm: float = 0.2,
) -> dict[str, Any]:
    best_eval: dict[str, Any] | None = None
    best_penalty = float("inf")
    hi = min(max_len, len(template_5_to_3))
    lo = min(min_len, hi)
    for length in range(lo, hi + 1):
        cand = template_5_to_3[:length]
        ev = evaluate_primer(
            cand,
            oligo_conc_nm=oligo_conc_nm,
            na_conc_mm=na_conc_mm,
            mg_conc_mm=mg_conc_mm,
            dntp_conc_mm=dntp_conc_mm,
        )
        gc_pen = abs(ev["gc_pct"] - 50.0) * 0.08
        tm_pen = abs(ev["tm_c"] - target_tm) * 1.2
        clamp_pen = 0.0 if (1 <= ev["gc_clamp_3prime"] <= 3 and cand[-1] in ("G", "C")) else 1.5
        sec_pen = (
            max(0.0, -ev["self_dimer_dg"] - 5.0) * 1.4
            + max(0.0, -ev["self_dimer_3prime_dg"] - 3.0) * 2.2
            + max(0.0, -ev["hairpin_dg"] - 2.5) * 1.8
        )
        homo_pen = max(0, ev["max_homopolymer"] - 3) * 2.0
        penalty = tm_pen + gc_pen + clamp_pen + sec_pen + homo_pen
        if penalty < best_penalty:
            best_penalty = penalty
            best_eval = ev
    assert best_eval is not None
    return best_eval


def design_cloning_primers(
    insert_dna: str,
    target_tm: float = 60.0,
    min_len: int = 15,
    max_len: int = 32,
    fwd_overhang: str = "",
    rev_overhang: str = "",
    oligo_conc_nm: float = 250.0,
    na_conc_mm: float = 50.0,
    mg_conc_mm: float = 1.5,
    dntp_conc_mm: float = 0.2,
) -> dict[str, Any]:
    """Design forward & reverse amplification / Gibson / Golden Gate primers for a DNA insert (100% MIT clean-room)."""
    dna = clean_dna(insert_dna)
    if len(dna) < 24:
        raise ValueError("Insert DNA must be at least 24 bp to design a primer pair.")

    fwd_anneal = _pick_best_annealing_primer(
        dna,
        target_tm=target_tm,
        min_len=min_len,
        max_len=max_len,
        oligo_conc_nm=oligo_conc_nm,
        na_conc_mm=na_conc_mm,
        mg_conc_mm=mg_conc_mm,
        dntp_conc_mm=dntp_conc_mm,
    )
    rc_dna = reverse_complement(dna)
    rev_anneal = _pick_best_annealing_primer(
        rc_dna,
        target_tm=target_tm,
        min_len=min_len,
        max_len=max_len,
        oligo_conc_nm=oligo_conc_nm,
        na_conc_mm=na_conc_mm,
        mg_conc_mm=mg_conc_mm,
        dntp_conc_mm=dntp_conc_mm,
    )

    ovh_f = clean_dna(fwd_overhang) if fwd_overhang else ""
    ovh_r = clean_dna(rev_overhang) if rev_overhang else ""
    fwd_full = ovh_f + fwd_anneal["sequence"]
    rev_full = ovh_r + rev_anneal["sequence"]
    hetero_dg = _duplex_best_dg(fwd_full, rev_full)
    hetero_3p_dg = _duplex_best_dg(fwd_full, rev_full, require_3prime=True)

    return {
        "method": "SantaLucia_2004_Owczarzy_2008_MIT",
        "buffer_conditions": {"oligo_nm": oligo_conc_nm, "na_mm": na_conc_mm, "mg_mm": mg_conc_mm, "dntp_mm": dntp_conc_mm},
        "amplicon_bp": len(dna) + len(ovh_f) + len(ovh_r),
        "target_tm_c": target_tm,
        "tm_diff_c": round(abs(fwd_anneal["tm_c"] - rev_anneal["tm_c"]), 2),
        "hetero_dimer_dg": hetero_dg,
        "hetero_dimer_3prime_dg": hetero_3p_dg,
        "forward": {
            "full_sequence": fwd_full,
            "overhang": ovh_f,
            "annealing_sequence": fwd_anneal["sequence"],
            "annealing_tm_c": fwd_anneal["tm_c"],
            "full_tm_c": calculate_tm_santalucia(
                fwd_full, oligo_conc_nm=oligo_conc_nm, na_conc_mm=na_conc_mm, mg_conc_mm=mg_conc_mm, dntp_conc_mm=dntp_conc_mm
            )["tm_c"]
            if ovh_f
            else fwd_anneal["tm_c"],
            "gc_pct": fwd_anneal["gc_pct"],
            "self_dimer_dg": fwd_anneal["self_dimer_dg"],
            "self_dimer_3prime_dg": fwd_anneal["self_dimer_3prime_dg"],
            "hairpin_dg": fwd_anneal["hairpin_dg"],
            "warnings": fwd_anneal["warnings"],
        },
        "reverse": {
            "full_sequence": rev_full,
            "overhang": ovh_r,
            "annealing_sequence": rev_anneal["sequence"],
            "annealing_tm_c": rev_anneal["tm_c"],
            "full_tm_c": calculate_tm_santalucia(
                rev_full, oligo_conc_nm=oligo_conc_nm, na_conc_mm=na_conc_mm, mg_conc_mm=mg_conc_mm, dntp_conc_mm=dntp_conc_mm
            )["tm_c"]
            if ovh_r
            else rev_anneal["tm_c"],
            "gc_pct": rev_anneal["gc_pct"],
            "self_dimer_dg": rev_anneal["self_dimer_dg"],
            "self_dimer_3prime_dg": rev_anneal["self_dimer_3prime_dg"],
            "hairpin_dg": rev_anneal["hairpin_dg"],
            "warnings": rev_anneal["warnings"],
        },
    }
