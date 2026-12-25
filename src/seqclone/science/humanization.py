"""Deterministic Antibody Humanization & Vernier Back-Mutation Advisor (Pure MIT, Zero GPL).

Scientific foundations:
  - IMGT unique numbering & human germline framework library (CC BY-4.0, offline pure-NumPy PSSM)
  - Foote & Winter (1992) J. Mol. Biol. 224:487-499 Vernier zone canonical CDR support residues mapped to IMGT
  - Chothia et al. (1985) VH/VL interface packing residues
  - Vincke et al. (2009) J. Biol. Chem. 284:3273-3284 camelid VHH FR2 hallmark preservation (IMGT 42/49/50/52)
  - Direct dry-to-wet relay: outputs verified multi-tier cloning FASTA ready for 96-well batch cloning & primers
"""

from __future__ import annotations

import re
from typing import Any

from seqclone.science.antibody import number_antibody_sequence
from seqclone.science.germline_pssm import (
    HEAVY_GERMLINES,
    LIGHT_GERMLINES,
    VHH_HALLMARK_IMGT_POS,
    GermlineRef,
    evaluate_germline_and_humanness,
)

# Foote & Winter (1992) Vernier zone FR1-FR3 IMGT positions -> (Kabat label, structural rationale)
HEAVY_VERNIER_IMGT: dict[str, tuple[str, str]] = {
    "2": ("H2", "N-terminal hydrophobic core packing under CDR-H1/H3"),
    "4": ("H4", "Conserved FR1 beta-strand A core anchor"),
    "25": ("H24", "FR1 canonical CDR-H1 loop stem support"),
    "26": ("H25", "FR1 canonical CDR-H1 loop stem support"),
    "52": ("H47", "FR2 CDR-H2/H3 foundation & VH/VL packing (also VHH hallmark)"),
    "53": ("H48", "FR2 buried sidechain directly behind CDR-H2"),
    "54": ("H49", "FR2 beta-strand C' base supporting CDR-H2"),
    "76": ("H67", "FR3 hydrophobic packing beneath CDR-H2 loop"),
    "78": ("H69", "FR3 buried Vernier residue contacting CDR-H2 stem"),
    "80": ("H71", "Critical Tramontano-Chothia H71 canonical CDR-H2 conformation switch"),
    "82": ("H73", "FR3 loop D/E residue stabilizing CDR-H1/H2 orientation"),
    "87": ("H78", "FR3 buried core supporting CDR-H1 canonical structure"),
}

LIGHT_VERNIER_IMGT: dict[str, tuple[str, str]] = {
    "2": ("L2", "N-terminal Vernier packing under CDR-L1/L3"),
    "4": ("L4", "Conserved FR1 hydrophobic core anchor"),
    "42": ("L36", "FR2 VH/VL interface & CDR-L3 base packing"),
    "52": ("L46", "FR2 VH/VL interface & CDR-L2 foundation"),
    "53": ("L47", "FR2 buried Vernier core behind CDR-L2"),
    "54": ("L48", "FR2 canonical CDR-L2 support residue"),
    "55": ("L49", "FR2 CDR-L2/H3 contact position"),
    "78": ("L64", "FR3 canonical CDR-L1 support"),
    "80": ("L66", "FR3 CDR-L1 stem packing"),
    "84": ("L68", "FR3 conserved beta-turn support"),
    "85": ("L69", "FR3 loop conformation support"),
    "87": ("L71", "Critical canonical CDR-L1 conformation switch (F/Y)"),
}

HEAVY_INTERFACE_IMGT = {"42", "44", "49", "50", "52", "103"}
LIGHT_INTERFACE_IMGT = {"42", "44", "49", "50", "52", "55", "103"}

# Physicochemical conservative substitution groups (Risler / BLOSUM-consistent)
_CONSERVATIVE_GROUPS: tuple[set[str], ...] = (
    set("ILVM"),
    set("FYW"),
    set("KRH"),
    set("DE"),
    set("NQ"),
    set("ST"),
    set("AG"),
)


def _is_conservative_sub(aa1: str, aa2: str) -> bool:
    if aa1 == aa2:
        return True
    return any(aa1 in grp and aa2 in grp for grp in _CONSERVATIVE_GROUPS)


def _lookup_human_germline(chain_type: str, allele_name: str | None, default_allele: str) -> GermlineRef:
    pool = LIGHT_GERMLINES if chain_type == "VL" else HEAVY_GERMLINES
    human_pool = [g for g in pool if g.species == "human"]
    target = (allele_name or default_allele).strip()
    for g in human_pool:
        if g.allele.lower() == target.lower():
            return g
    if allele_name:
        valid = [g.allele for g in human_pool]
        raise ValueError(f"Unknown human germline '{allele_name}' for chain_type='{chain_type}'. Supported: {valid}")
    return human_pool[0]


def advise_humanization(
    sequence: str,
    name: str = "Query_Ab",
    target_germline: str | None = None,
    preserve_vhh_hallmarks: bool = True,
) -> dict[str, Any]:
    """Generate a deterministic, explainable multi-tier antibody/VHH humanization plan & cloning FASTA.

    Produces:
      - Exact FR1-FR3 framework diff table annotated with Vernier zone (Foote & Winter 1992), VH/VL interface,
        and camelid VHH hallmark (Vincke et al. 2009) back-mutation risk classifications.
      - Three verified tiered variants (`conservative`, `balanced`, `aggressive`) independently re-scored via
        IMGT numbering + PSSM humanness + developability liability delta, guaranteeing 100% CDR preservation.
      - Ready-to-clone multi-record FASTA (`cloning_fasta`) for direct 96-well batch cloning & primer design.
    """
    clean_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(name or "Query_Ab").strip()).strip("._-") or "Query_Ab"
    wt_num = number_antibody_sequence(sequence, scheme="imgt")
    if not wt_num["is_antibody"]:
        raise ValueError(
            f"Input sequence failed antibody variable-domain validation: {wt_num.get('reason', 'not an antibody')}."
        )

    chain_type = str(wt_num["chain_type"])
    is_light = chain_type == "VL"
    is_vhh = chain_type == "VHH"
    # Defensive fallback if an external backend (e.g. AbNumber/ANARCI) omitted germline_analysis or v_domain_range (HUM-01)
    wt_ga = wt_num.get("germline_analysis") or evaluate_germline_and_humanness(
        wt_num["numbering"], chain_type=chain_type, cdrs=wt_num.get("cdrs")
    )
    wt_cdrs = {c["name"]: c["sequence"] for c in wt_num["cdrs"]}

    g_ref = _lookup_human_germline(chain_type, target_germline, str(wt_ga["closest_human_germline"]))
    g_map = g_ref.fw_map()
    # Rank top-3 human germline candidates on WT framework identity for interactive user switching
    wt_fw_map = {n["number"]: n["aa"] for n in wt_num["numbering"] if n["region"] in ("FR1", "FR2", "FR3")}
    human_pool = [g for g in (LIGHT_GERMLINES if is_light else HEAVY_GERMLINES) if g.species == "human"]
    scored_germlines: list[dict[str, Any]] = []
    for cand_g in human_pool:
        cm = cand_g.fw_map()
        shared = [p for p in wt_fw_map if p in cm]
        if shared:
            pct = round(100.0 * sum(1 for p in shared if wt_fw_map[p] == cm[p]) / float(len(shared)), 1)
            scored_germlines.append({"allele": cand_g.allele, "family": cand_g.family, "wt_identity_pct": pct})
    scored_germlines.sort(key=lambda x: -x["wt_identity_pct"])
    top_human_germlines = scored_germlines[:5]
    vernier_map = LIGHT_VERNIER_IMGT if is_light else HEAVY_VERNIER_IMGT
    iface_set = LIGHT_INTERFACE_IMGT if is_light else HEAVY_INTERFACE_IMGT

    # Extract full sequence chars & locate every FR1-FR3 framework difference against target human germline
    v_range = wt_num.get("v_domain_range") or {"start": 1, "end": len(wt_num["numbering"])}
    v_start = max(0, int(v_range["start"]) - 1)
    v_end = min(len(wt_num["numbering"]), int(v_range["end"]))
    full_seq = "".join(n["aa"] for n in wt_num["numbering"])
    v_seq_wt = full_seq[v_start:v_end]

    site_annotations: list[dict[str, Any]] = []
    for entry in wt_num["numbering"]:
        if entry["region"] not in ("FR1", "FR2", "FR3"):
            continue
        imgt_pos = str(entry["number"])
        g_aa = g_map.get(imgt_pos)
        if not g_aa or g_aa == entry["aa"]:
            continue
        q_aa = str(entry["aa"])
        is_vernier = imgt_pos in vernier_map
        is_iface = (not is_vhh) and (imgt_pos in iface_set)
        is_vhh_hm = is_vhh and (imgt_pos in VHH_HALLMARK_IMGT_POS)
        is_cons_sub = _is_conservative_sub(q_aa, g_aa)

        kabat_lbl, rationale = vernier_map.get(imgt_pos, ("", ""))
        if is_vhh_hm:
            risk = "CRITICAL_VHH_HALLMARK"
            note = f"Camelid VHH solubilizing hallmark (IMGT {imgt_pos}); mutating to human '{g_aa}' risks hydrophobic aggregation."
            rec_tier = "preserve_for_vhh" if preserve_vhh_hallmarks else "aggressive_only"
        elif is_vernier and not is_cons_sub:
            risk = "HIGH_VERNIER"
            note = f"Vernier zone ({kabat_lbl}): {rationale}. Non-conservative {q_aa}→{g_aa}; retain as back-mutation in Conservative/Balanced."
            rec_tier = "aggressive_only"
        elif is_vernier and is_cons_sub:
            risk = "MEDIUM_VERNIER_CONSERVATIVE"
            note = f"Vernier zone ({kabat_lbl}): {rationale}. Conservative substitution {q_aa}→{g_aa}; safe to humanize in Balanced."
            rec_tier = "balanced"
        elif is_iface and not is_cons_sub:
            risk = "HIGH_INTERFACE"
            note = f"VH/VL packing interface (IMGT {imgt_pos}); non-conservative {q_aa}→{g_aa} may shift VH-VL angle."
            rec_tier = "aggressive_only"
        elif is_iface:
            risk = "MEDIUM_INTERFACE_CONSERVATIVE"
            note = f"VH/VL packing interface (IMGT {imgt_pos}); conservative {q_aa}→{g_aa} permitted in Balanced."
            rec_tier = "balanced"
        else:
            risk = "LOW_SURFACE"
            note = f"Non-Vernier {entry['region']} framework position (IMGT {imgt_pos}); safe surface/core humanization target."
            rec_tier = "conservative"

        site_annotations.append(
            {
                "seq_pos": int(entry["seq_pos"]),
                "v_domain_pos": int(entry["seq_pos"]) - v_start,
                "imgt_pos": imgt_pos,
                "kabat_equiv": kabat_lbl or None,
                "region": str(entry["region"]),
                "query_aa": q_aa,
                "human_germline_aa": g_aa,
                "mutation_label": f"{entry['region']}_{imgt_pos}:{q_aa}>{g_aa}",
                "is_vernier": is_vernier,
                "is_interface": is_iface,
                "is_vhh_hallmark": is_vhh_hm,
                "is_conservative_sub": is_cons_sub,
                "risk_level": risk,
                "recommended_tier": rec_tier,
                "rationale": note,
            }
        )

    # Build 3 deterministic tiered variants (preserving 100% of CDR1/CDR2/CDR3 and FR4!)
    tier_defs = [
        (
            "conservative",
            "Conservative (Vernier-Preserved)",
            lambda s: s["recommended_tier"] == "conservative",
            "Preserves all Foote-Winter Vernier sites, VH/VL interface contacts, and camelid VHH hallmarks.",
        ),
        (
            "balanced",
            "Balanced (Recommended Clinical)",
            lambda s: s["recommended_tier"] in ("conservative", "balanced"),
            "Humanizes surface FRs + conservative Vernier/interface substitutions while retaining key back-mutations & VHH hallmarks.",
        ),
        (
            "aggressive",
            "Aggressive (Max-Humanness Graft)",
            lambda s: (not s["is_vhh_hallmark"]) if (is_vhh and preserve_vhh_hallmarks) else True,
            "Maximizes human germline framework identity across FR1-FR3"
            + (" (VHH hallmarks preserved to avoid aggregation)." if (is_vhh and preserve_vhh_hallmarks) else " (full germline graft; monitor stability/aggregation!)."),
        ),
    ]

    wt_liab_set = {(lb["region"], lb["type"], lb["motif"]) for lb in wt_ga["developability_liabilities"]}
    variants: list[dict[str, Any]] = []
    fasta_entries: list[str] = [f">{clean_name}_WT\n{v_seq_wt}"]
    seen_seqs: set[str] = {v_seq_wt}

    for tier_id, tier_label, predicate, summary in tier_defs:
        chars = list(full_seq)
        applied_sites = [s for s in site_annotations if predicate(s)]
        for s in applied_sites:
            chars[s["seq_pos"] - 1] = s["human_germline_aa"]
        var_full = "".join(chars)
        var_v = var_full[v_start:v_end]

        # Independently verify generated variant via live IMGT numbering + PSSM humanness + CDR preservation!
        v_num = number_antibody_sequence(var_v, scheme="imgt")
        if not v_num["is_antibody"]:
            raise RuntimeError(f"Generated humanization variant '{tier_id}' failed Ig-fold verification.")
        v_cdrs = {c["name"]: c["sequence"] for c in v_num["cdrs"]}
        cdr_preserved = v_cdrs == wt_cdrs
        if not cdr_preserved:
            raise RuntimeError(f"Internal invariant violated: humanization variant '{tier_id}' altered CDR sequence!")

        v_ga = v_num.get("germline_analysis") or evaluate_germline_and_humanness(
            v_num["numbering"], chain_type=str(v_num["chain_type"]), cdrs=v_num.get("cdrs")
        )
        # Recompute exact identity specifically against the chosen target germline `g_ref`
        v_fw_map = {n["number"]: n["aa"] for n in v_num["numbering"] if n["region"] in ("FR1", "FR2", "FR3")}
        shared_p = [p for p in g_map if p in v_fw_map]
        target_id_pct = round(100.0 * sum(1 for p in shared_p if v_fw_map[p] == g_map[p]) / max(1, len(shared_p)), 1)

        v_liab_set = {(lb["region"], lb["type"], lb["motif"]) for lb in v_ga["developability_liabilities"]}
        warnings: list[str] = []
        if is_vhh and any(s["is_vhh_hallmark"] for s in applied_sites):
            warnings.append("Mutated camelid VHH FR2 hallmark(s); high risk of hydrophobic aggregation without VL partner.")
        if any(s["is_vernier"] and not s["is_conservative_sub"] for s in applied_sites):
            vern_list = [s["mutation_label"] for s in applied_sites if s["is_vernier"] and not s["is_conservative_sub"]]
            warnings.append(f"Non-conservative Vernier mutation(s) ({', '.join(vern_list[:4])}); verify affinity by SPR/BLI.")

        var_id = f"{clean_name}_Hum_{tier_id.capitalize()}"
        is_distinct_from_wt = var_v != v_seq_wt
        if var_v not in seen_seqs:
            seen_seqs.add(var_v)
            fasta_entries.append(f">{var_id}\n{var_v}")

        applied_ids = {id(s) for s in applied_sites}
        variants.append(
            {
                "tier": tier_id,
                "label": tier_label,
                "construct_id": var_id,
                "summary": summary,
                "sequence": var_v,
                "length_aa": len(var_v),
                "mutation_count": len(applied_sites),
                "mutations": [s["mutation_label"] for s in applied_sites],
                "preserved_back_mutations": [s["mutation_label"] for s in site_annotations if id(s) not in applied_ids],
                "cdr_100pct_preserved": cdr_preserved,
                "humanness_pct": v_ga["humanness_pct"],
                "target_germline_identity_pct": target_id_pct,
                "delta_humanness_pct": round(v_ga["humanness_pct"] - wt_ga["humanness_pct"], 1),
                "pssm_bits_per_pos": v_ga["pssm_bits_per_pos"],
                "humanization_tier": v_ga["humanization_tier"],
                "liability_count": len(v_ga["developability_liabilities"]),
                "new_liabilities": [f"{r}:{t}({m})" for r, t, m in sorted(v_liab_set - wt_liab_set)],
                "resolved_liabilities": [f"{r}:{t}({m})" for r, t, m in sorted(wt_liab_set - v_liab_set)],
                "warnings": warnings,
                "distinct_from_wt": is_distinct_from_wt,
            }
        )

    vernier_hits = [s for s in site_annotations if s["is_vernier"]]
    vhh_hm_hits = [s for s in site_annotations if s["is_vhh_hallmark"]]

    # Rebase WT liabilities with explicit 1-based `v_domain_pos` inside `v_seq_wt` so downstream FigMOL
    # mapping never double-shifts coordinates when the input sequence carried a leader/signal peptide!
    v_start_1based = int(v_range["start"])
    v_end_1based = int(v_range["end"])
    wt_liabs_rebased: list[dict[str, Any]] = []
    for lb in wt_ga["developability_liabilities"]:
        sp = int(lb["seq_pos"])
        v_pos = sp - v_start_1based + 1 if v_start_1based <= sp <= v_end_1based else None
        wt_liabs_rebased.append({**lb, "v_domain_pos": v_pos})

    return {
        "name": clean_name,
        "chain_type": chain_type,
        "target_human_germline": g_ref.allele,
        "target_germline_family": g_ref.family,
        "top_human_germlines": top_human_germlines,
        "preserve_vhh_hallmarks": preserve_vhh_hallmarks,
        "wt": {
            "sequence": v_seq_wt,
            "length_aa": len(v_seq_wt),
            "humanness_pct": wt_ga["humanness_pct"],
            "pssm_bits_per_pos": wt_ga["pssm_bits_per_pos"],
            "humanization_tier": wt_ga["humanization_tier"],
            "cdrs": wt_num["cdrs"],
            "liability_count": len(wt_liabs_rebased),
            "developability_liabilities": wt_liabs_rebased,
        },
        "total_framework_diffs": len(site_annotations),
        "vernier_risk_count": len(vernier_hits),
        "vhh_hallmark_diff_count": len(vhh_hm_hits),
        "framework_sites": site_annotations,
        "variants": variants,
        "cloning_fasta": "\n".join(fasta_entries) + "\n",
        "method": "IMGT_CCBY4_FooteWinter1992_Vincke2009_MIT",
    }
