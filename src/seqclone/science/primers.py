"""Clean-room MIT SantaLucia (1998/2004) Nearest-Neighbor Thermodynamic Primer Calculator & Joint Pair Designer.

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
_COMP_MAP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def _check_finite(name: str, val: float) -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(float(val)):
        raise ValueError(f"Parameter '{name}' must be a finite number, got {val!r}.")
    return float(val)


def _validate_thermo_params(
    oligo_conc_nm: float,
    na_conc_mm: float,
    mg_conc_mm: float,
    dntp_conc_mm: float,
    temp_c: float = 37.0,
) -> tuple[float, float, float, float, float]:
    oligo = _check_finite("oligo_conc_nm", oligo_conc_nm)
    na = _check_finite("na_conc_mm", na_conc_mm)
    mg = _check_finite("mg_conc_mm", mg_conc_mm)
    dntp = _check_finite("dntp_conc_mm", dntp_conc_mm)
    tc = _check_finite("temp_c", temp_c)
    if oligo <= 0.0:
        raise ValueError(f"oligo_conc_nm must be > 0, got {oligo}.")
    if na <= 0.0:
        raise ValueError(f"na_conc_mm must be > 0, got {na}.")
    if mg < 0.0:
        raise ValueError(f"mg_conc_mm must be >= 0, got {mg}.")
    if dntp < 0.0:
        raise ValueError(f"dntp_conc_mm must be >= 0, got {dntp}.")
    if tc <= -273.15 or tc > 150.0:
        raise ValueError(f"temp_c must be within (-273.15, 150.0] °C, got {tc}.")
    return oligo, na, mg, dntp, tc


def clean_dna(seq: str) -> str:
    """Strictly validate and normalize DNA sequence (ignores whitespace; rejects non-ACGT bases like U/N!)."""
    if not isinstance(seq, str):
        raise ValueError("DNA sequence must be a string.")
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


def calculate_3prime_stability_dg(
    seq: str,
    na_conc_mm: float = 50.0,
    mg_conc_mm: float = 1.5,
    dntp_conc_mm: float = 0.2,
    window: int = 5,
) -> float:
    """Compute salt-adjusted 3'-terminal pentamer ΔG°37 (kcal/mol) for non-specific mispriming risk."""
    s = clean_dna(seq)
    if len(s) < 2:
        return 0.0
    tail = s[-min(window, len(s)) :]
    dh = INIT_DH
    ds = INIT_DS
    for i in range(len(tail) - 1):
        sdh, sds = NN_PARAMS[tail[i : i + 2]]
        dh += sdh
        ds += sds
    if tail[0] in ("A", "T"):
        dh += TERM_AT_DH
        ds += TERM_AT_DS
    if tail[-1] in ("A", "T"):
        dh += TERM_AT_DH
        ds += TERM_AT_DS
    monovalent_m = max(1e-6, na_conc_mm * 1e-3)
    free_mg_m = max(0.0, (mg_conc_mm - dntp_conc_mm) * 1e-3)
    na_eq = monovalent_m + 3.3 * math.sqrt(free_mg_m)
    ds_salt = ds + 0.368 * (len(tail) - 1) * math.log(max(1e-6, na_eq))
    return round(dh - 310.15 * (ds_salt / 1000.0), 2)


def calculate_tm_santalucia(
    seq: str,
    oligo_conc_nm: float = 250.0,
    na_conc_mm: float = 50.0,
    mg_conc_mm: float = 1.5,
    dntp_conc_mm: float = 0.2,
    temp_c: float = 37.0,
) -> dict[str, Any]:
    """Calculate duplex Tm (°C), ΔH° (kcal/mol), 1M & salt-adjusted ΔS° (cal/mol·K) & ΔG° via SantaLucia 2004 + Owczarzy 2008."""
    oligo_nm, na_mm, mg_mm, dntp_mm, eval_temp_c = _validate_thermo_params(
        oligo_conc_nm, na_conc_mm, mg_conc_mm, dntp_conc_mm, temp_c
    )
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

    ct_m = oligo_nm * 1e-9
    c_eff = ct_m if is_self_comp else (ct_m / 4.0)
    ds_kcal = ds / 1000.0
    tm_1m_k = dh / (ds_kcal + R_KCAL * math.log(c_eff))

    monovalent_m = na_mm * 1e-3
    free_mg_m = max(0.0, (mg_mm - dntp_mm) * 1e-3)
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
    dg_37 = dh - 310.15 * (ds_salt / 1000.0)
    dg_eval = dh - (eval_temp_c + 273.15) * (ds_salt / 1000.0)

    return {
        "sequence": s,
        "length": n,
        "gc_pct": gc_content_pct(s),
        "tm_c": round(tm_c, 2),
        "tm_1m_na_c": round(tm_1m_k - 273.15, 2),
        "dh_kcal_mol": round(dh, 2),
        "ds_1m_cal_mol_k": round(ds, 2),
        "ds_salt_cal_mol_k": round(ds_salt, 2),
        "dg_37c_kcal_mol": round(dg_37, 2),
        "dg_at_temp_kcal_mol": round(dg_eval, 2),
        "eval_temp_c": eval_temp_c,
        "gc_clamp_3prime": sum(1 for ch in s[-5:] if ch in ("G", "C")),
        "end_3prime_stability_dg": calculate_3prime_stability_dg(
            s, na_conc_mm=na_mm, mg_conc_mm=mg_mm, dntp_conc_mm=dntp_mm
        ),
        "max_homopolymer": max_homopolymer_run(s),
        "method": "SantaLucia_2004_Owczarzy_2008_MIT",
    }


def _duplex_best_dg(seq1: str, seq2: str, temp_c: float = 37.0, require_3prime: bool = False) -> float:
    """Estimate strongest ungapped antiparallel duplex ΔG (kcal/mol).

    When `require_3prime=True`, strictly requires the contiguous Watson-Crick run to anchor on the
    actual 3'-terminal nucleotide of `seq1` (`i == n1 - 1`) or `seq2` (`j == 0` in reversed `seq2`),
    eliminating false positives from mismatched 3' overhangs!
    """
    tc = _check_finite("temp_c", temp_c)
    if tc <= -273.15 or tc > 150.0:
        raise ValueError(f"temp_c must be within (-273.15, 150.0] °C, got {tc}.")
    s1 = clean_dna(seq1)
    s2_rev = clean_dna(seq2)[::-1]
    t_k = tc + 273.15
    best_dg = 0.0
    n1, n2 = len(s1), len(s2_rev)

    for shift in range(-(n2 - 2), n1 - 1):
        cur_dh = 0.0
        cur_ds = 0.0
        run_len = 0
        run_start_i = -1
        run_start_j = -1
        for i in range(n1 + 1):
            j = i - shift
            is_match = (i < n1) and (0 <= j < n2) and (_COMP_MAP.get(s1[i]) == s2_rev[j])
            if is_match:
                if run_len == 0:
                    cur_dh = INIT_DH
                    cur_ds = INIT_DS
                    run_start_i = i
                    run_start_j = j
                else:
                    step = s1[i - 1 : i + 1]
                    sdh, sds = NN_PARAMS[step]
                    cur_dh += sdh
                    cur_ds += sds
                run_len += 1
            else:
                if run_len >= 3:
                    run_end_i = i - 1
                    # True 3'-terminal anchoring: seq1 3' base is run_end_i == n1-1; seq2 3' base is run_start_j == 0
                    anchored_3p = (run_end_i == n1 - 1) or (run_start_j == 0)
                    if not require_3prime or anchored_3p:
                        adj_dh = cur_dh
                        adj_ds = cur_ds
                        if s1[run_start_i] in ("A", "T"):
                            adj_dh += TERM_AT_DH
                            adj_ds += TERM_AT_DS
                        if s1[run_end_i] in ("A", "T"):
                            adj_dh += TERM_AT_DH
                            adj_ds += TERM_AT_DS
                        dg = adj_dh - t_k * (adj_ds / 1000.0)
                        if dg < best_dg:
                            best_dg = dg
                run_len = 0
                cur_dh = 0.0
                cur_ds = 0.0
    return round(best_dg, 2)


def estimate_hairpin_dg(seq: str, min_loop: int = 3, temp_c: float = 37.0) -> float:
    """Estimate strongest intramolecular hairpin stem-loop ΔG (kcal/mol) at temp_c (ungapped stem-loop NN model)."""
    if not isinstance(min_loop, int) or isinstance(min_loop, bool) or min_loop < 3:
        raise ValueError(f"min_loop must be an integer >= 3, got {min_loop!r}.")
    tc = _check_finite("temp_c", temp_c)
    if tc <= -273.15 or tc > 150.0:
        raise ValueError(f"temp_c must be within (-273.15, 150.0] °C, got {tc}.")
    s = clean_dna(seq)
    n = len(s)
    if n < 2 * 3 + min_loop:
        return 0.0
    t_k = tc + 273.15
    # Published SantaLucia (2004) DNA hairpin loop initiation penalties ΔG°37 (kcal/mol)
    loop_dg37 = {3: 3.5, 4: 3.5, 5: 3.3, 6: 4.0, 7: 4.2, 8: 4.3, 9: 4.5}
    t_scale = t_k / 310.15
    best_dg = 0.0
    for i in range(n - min_loop - 2):
        for loop_len in range(min_loop, min(10, n - i - 2)):
            left = i
            right = i + loop_len + 1
            stem_dh = 0.0
            stem_ds = 0.0
            stem_len = 0
            while left >= 0 and right < n and _COMP_MAP.get(s[left]) == s[right]:
                if stem_len >= 1:
                    step = s[left : left + 2]
                    sdh, sds = NN_PARAMS[step]
                    stem_dh += sdh
                    stem_ds += sds
                stem_len += 1
                if stem_len >= 3:
                    # Include terminal AT penalty for the stem-closing external base pair
                    ext_dh = TERM_AT_DH if s[left] in ("A", "T") else 0.0
                    ext_ds = TERM_AT_DS if s[left] in ("A", "T") else 0.0
                    dg = ((stem_dh + ext_dh) - t_k * ((stem_ds + ext_ds) / 1000.0)) + loop_dg37.get(loop_len, 4.7) * t_scale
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
    """Full clean-room MIT thermodynamic + secondary-structure + 3'-anchored dimer + 3' stability audit of a primer."""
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
    if thermo["end_3prime_stability_dg"] < -9.5:
        warnings.append(f"Excessive 3' stability (ΔG°37 = {thermo['end_3prime_stability_dg']:.1f} kcal/mol < -9.5)")
    return {
        **thermo,
        "self_dimer_dg": self_dimer,
        "self_dimer_3prime_dg": self_dimer_3p,
        "hairpin_dg": hairpin,
        "warnings": warnings,
    }


def _score_single_candidate(
    anneal_ev: dict[str, Any],
    full_ev: dict[str, Any] | None,
    target_tm: float,
) -> float:
    cand = anneal_ev["sequence"]
    gc_pen = abs(anneal_ev["gc_pct"] - 50.0) * 0.08
    tm_pen = abs(anneal_ev["tm_c"] - target_tm) * 1.25
    clamp_pen = 0.0 if (1 <= anneal_ev["gc_clamp_3prime"] <= 3 and cand[-1] in ("G", "C")) else 1.4
    stab_pen = max(0.0, -anneal_ev["end_3prime_stability_dg"] - 9.0) * 1.2
    qc = full_ev if full_ev is not None else anneal_ev
    sec_pen = (
        max(0.0, -qc["self_dimer_dg"] - 5.5) * 1.4
        + max(0.0, -qc["self_dimer_3prime_dg"] - 3.0) * 4.5
        + max(0.0, -qc["hairpin_dg"] - 2.5) * 1.8
    )
    homo_pen = max(0, qc["max_homopolymer"] - 3) * 1.8
    return tm_pen + gc_pen + clamp_pen + stab_pen + sec_pen + homo_pen


def _rank_primer_candidates(
    template_5_to_3: str,
    overhang: str,
    target_tm: float,
    min_len: int,
    max_len: int,
    oligo_conc_nm: float,
    na_conc_mm: float,
    mg_conc_mm: float,
    dntp_conc_mm: float,
    top_k: int = 8,
) -> list[tuple[float, dict[str, Any], dict[str, Any]]]:
    hi = min(max_len, len(template_5_to_3))
    lo = min_len
    if lo > hi:
        raise ValueError(
            f"Cannot pick annealing primer: min_len ({min_len}) exceeds available template length ({hi})."
        )
    ranked: list[tuple[float, dict[str, Any], dict[str, Any]]] = []
    for length in range(lo, hi + 1):
        cand = template_5_to_3[:length]
        ev = evaluate_primer(
            cand,
            oligo_conc_nm=oligo_conc_nm,
            na_conc_mm=na_conc_mm,
            mg_conc_mm=mg_conc_mm,
            dntp_conc_mm=dntp_conc_mm,
        )
        full_seq = overhang + cand
        full_ev = (
            evaluate_primer(
                full_seq,
                oligo_conc_nm=oligo_conc_nm,
                na_conc_mm=na_conc_mm,
                mg_conc_mm=mg_conc_mm,
                dntp_conc_mm=dntp_conc_mm,
            )
            if overhang
            else ev
        )
        sc = _score_single_candidate(ev, full_ev if overhang else None, target_tm=target_tm)
        ranked.append((sc, ev, full_ev))
    if not ranked:
        raise ValueError("No valid primer candidates generated for the requested length range.")
    ranked.sort(key=lambda item: item[0])
    return ranked[:top_k]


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
    """Design forward & reverse amplification / Gibson / Golden Gate primers via joint pair optimization (100% MIT)."""
    t_tm = _check_finite("target_tm", target_tm)
    if not (20.0 <= t_tm <= 95.0):
        raise ValueError(f"target_tm must be within [20.0, 95.0] °C, got {t_tm}.")
    if (
        isinstance(min_len, bool)
        or isinstance(max_len, bool)
        or not isinstance(min_len, int)
        or not isinstance(max_len, int)
        or min_len < 10
        or max_len < min_len
        or max_len > 120
    ):
        raise ValueError(f"Invalid primer length bounds: require 10 <= min_len <= max_len <= 120, got {min_len}..{max_len}.")
    oligo_nm, na_mm, mg_mm, dntp_mm, _ = _validate_thermo_params(
        oligo_conc_nm, na_conc_mm, mg_conc_mm, dntp_conc_mm, 37.0
    )

    dna = clean_dna(insert_dna)
    if len(dna) < max(24, min_len):
        raise ValueError(f"Insert DNA must be at least {max(24, min_len)} bp to design a primer pair.")

    ovh_f = clean_dna(fwd_overhang) if fwd_overhang else ""
    ovh_r = clean_dna(rev_overhang) if rev_overhang else ""

    fwd_cands = _rank_primer_candidates(
        dna, ovh_f, t_tm, min_len, max_len, oligo_nm, na_mm, mg_mm, dntp_mm, top_k=8
    )
    rc_dna = reverse_complement(dna)
    rev_cands = _rank_primer_candidates(
        rc_dna, ovh_r, t_tm, min_len, max_len, oligo_nm, na_mm, mg_mm, dntp_mm, top_k=8
    )

    # Jointly select (fwd, rev) pair minimizing individual penalty + ΔTm + full-oligo hetero-dimer & 3'-anchored hetero-dimer
    best_joint: tuple[float, dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any], float, float] | None = None
    for f_sc, f_ann, f_full in fwd_cands:
        for r_sc, r_ann, r_full in rev_cands:
            hdg = _duplex_best_dg(f_full["sequence"], r_full["sequence"], require_3prime=False)
            h3dg = _duplex_best_dg(f_full["sequence"], r_full["sequence"], require_3prime=True)
            dtm = abs(f_ann["tm_c"] - r_ann["tm_c"])
            joint_pen = (
                f_sc
                + r_sc
                + dtm * 1.5
                + max(0.0, -hdg - 6.0) * 1.6
                + max(0.0, -h3dg - 3.0) * 3.0
            )
            if best_joint is None or joint_pen < best_joint[0]:
                best_joint = (joint_pen, f_ann, f_full, r_ann, r_full, hdg, h3dg)

    if best_joint is None:
        raise ValueError("Unable to identify an acceptable forward/reverse primer pair.")

    _, fwd_anneal, fwd_full_ev, rev_anneal, rev_full_ev, hetero_dg, hetero_3p_dg = best_joint
    tm_diff = round(abs(fwd_anneal["tm_c"] - rev_anneal["tm_c"]), 2)

    pair_warnings: list[str] = []
    if tm_diff > 4.0:
        pair_warnings.append(f"Annealing ΔTm ({tm_diff} °C) exceeds 4.0 °C recommended threshold")
    if hetero_dg <= -8.0:
        pair_warnings.append(f"Full-oligo heterodimer risk (ΔG = {hetero_dg:.1f} kcal/mol)")
    if hetero_3p_dg <= -4.0:
        pair_warnings.append(f"3'-anchored heterodimer risk (ΔG = {hetero_3p_dg:.1f} kcal/mol)")

    def _pack_side(ann: dict[str, Any], full_ev: dict[str, Any], ovh: str) -> dict[str, Any]:
        # Combine annealing warnings and overhang-induced full-oligo secondary structure warnings
        combined_warn = list(ann["warnings"])
        if ovh:
            if full_ev["self_dimer_dg"] <= -7.5:
                combined_warn.append(f"Full-oligo self-dimer risk (ΔG = {full_ev['self_dimer_dg']:.1f} kcal/mol)")
            if full_ev["self_dimer_3prime_dg"] <= -3.5:
                combined_warn.append(f"Full-oligo 3'-anchored self-dimer risk (ΔG = {full_ev['self_dimer_3prime_dg']:.1f} kcal/mol)")
            if full_ev["hairpin_dg"] <= -4.0:
                combined_warn.append(f"Full-oligo hairpin risk (ΔG = {full_ev['hairpin_dg']:.1f} kcal/mol)")
        uniq_warn: list[str] = []
        for w in combined_warn:
            if w not in uniq_warn:
                uniq_warn.append(w)
        return {
            "full_sequence": full_ev["sequence"],
            "overhang": ovh,
            "annealing_sequence": ann["sequence"],
            "annealing_tm_c": ann["tm_c"],
            "full_oligo_duplex_tm_c": full_ev["tm_c"],
            "full_tm_c": full_ev["tm_c"],
            "gc_pct": ann["gc_pct"],
            "full_gc_pct": full_ev["gc_pct"],
            "end_3prime_stability_dg": ann["end_3prime_stability_dg"],
            "self_dimer_dg": full_ev["self_dimer_dg"],
            "self_dimer_3prime_dg": full_ev["self_dimer_3prime_dg"],
            "hairpin_dg": full_ev["hairpin_dg"],
            "annealing_self_dimer_dg": ann["self_dimer_dg"],
            "annealing_hairpin_dg": ann["hairpin_dg"],
            "warnings": uniq_warn,
        }

    fwd_out = _pack_side(fwd_anneal, fwd_full_ev, ovh_f)
    rev_out = _pack_side(rev_anneal, rev_full_ev, ovh_r)
    pair_qc_passed = (
        tm_diff <= 5.0
        and hetero_3p_dg > -4.5
        and fwd_out["self_dimer_3prime_dg"] > -4.5
        and rev_out["self_dimer_3prime_dg"] > -4.5
    )

    return {
        "method": "SantaLucia_2004_Owczarzy_2008_MIT",
        "buffer_conditions": {"oligo_nm": oligo_nm, "na_mm": na_mm, "mg_mm": mg_mm, "dntp_mm": dntp_mm},
        "amplicon_bp": len(dna) + len(ovh_f) + len(ovh_r),
        "target_tm_c": t_tm,
        "tm_diff_c": tm_diff,
        "hetero_dimer_dg": hetero_dg,
        "hetero_dimer_3prime_dg": hetero_3p_dg,
        "pair_warnings": pair_warnings,
        "pair_qc_passed": pair_qc_passed,
        "forward": fwd_out,
        "reverse": rev_out,
    }
