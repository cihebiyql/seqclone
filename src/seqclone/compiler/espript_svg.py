"""ESPript-grade Publication Vector SVG Compiler with secondary structure ribbons & AI/PLM overlay tracks.

Features:
  - Multi-row wrapped publication layout (configurable residues per block, default 60)
  - Strict 100% conserved columns rendered in white bold text on crimson-red (#C81E1E) solid boxes
  - Physicochemically similar columns rendered in bold crimson text inside crisp frames
  - Top secondary-structure ribbon track: vector alpha-helix coils, beta-strand arrows, and turn arcs (TT)
  - Optional AI/PLM tracks: pLDDT color bands, ESMC conservation sparkbars, ProteinMPNN recovery & Antibody CDR brackets
  - Editable Arial/Helvetica typography suitable for direct import into Adobe Illustrator / Inkscape / Affinity
"""

from __future__ import annotations

from typing import Any
from xml.sax.saxutils import escape


def _plddt_color(val: float) -> str:
    if val >= 90.0:
        return "#0053D6"
    if val >= 70.0:
        return "#65CBF3"
    if val >= 50.0:
        return "#FFDB13"
    return "#FF7D45"


def render_espript_svg(
    msa_analysis: dict[str, Any],
    title: str = "Sequence Alignment",
    block_width: int = 60,
    max_sequences: int = 24,
    show_plm_tracks: bool = True,
) -> str:
    """Render an ESPript-grade publication vector SVG from `analyze_msa(...)` output."""
    seqs = msa_analysis.get("sequences", [])[:max_sequences]
    aln_len = int(msa_analysis.get("alignment_length", 0))
    esp_cls = msa_analysis.get("espript_class", [])
    master_pos = msa_analysis.get("master_seq_positions", [])
    tracks = msa_analysis.get("tracks") or {}
    ss_str: str = tracks.get("secondary_structure") or ""
    plddt: list[float] = tracks.get("plddt") or []
    esmc: list[float] = tracks.get("esmc_conservation") or []
    mpnn: list[float] = tracks.get("mpnn_recovery") or []
    cdrs: list[dict[str, Any]] = tracks.get("cdrs") or []

    if not seqs or aln_len == 0:
        return (
            '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 600 100">'
            '<rect width="600" height="100" fill="#FFFFFF"/>'
            '<text x="300" y="54" text-anchor="middle" font-family="Arial, sans-serif" font-size="12" fill="#64748B">'
            "Empty alignment.</text></svg>"
        )

    # Map master residue position -> CDR name
    cdr_by_master_pos: dict[int, str] = {}
    for cdr in cdrs:
        for p in range(int(cdr["start"]), int(cdr["end"]) + 1):
            cdr_by_master_pos[p] = str(cdr["name"])

    left_margin = 148
    right_margin = 44
    char_w = 10.2
    row_h = 15.0
    n_blocks = (aln_len + block_width - 1) // block_width

    has_ss = bool(ss_str)
    has_cdr = bool(cdr_by_master_pos)
    has_plddt = show_plm_tracks and len(plddt) >= aln_len
    has_esmc = show_plm_tracks and len(esmc) >= aln_len
    has_mpnn = show_plm_tracks and len(mpnn) >= aln_len

    header_track_h = (
        18  # Ruler ticks
        + (16 if has_ss else 0)
        + (13 if has_cdr else 0)
    )
    footer_track_h = (
        (10 if has_plddt else 0)
        + (14 if has_esmc else 0)
        + (12 if has_mpnn else 0)
    )
    block_h = header_track_h + len(seqs) * row_h + footer_track_h + 26

    svg_w = int(round(left_margin + min(block_width, aln_len) * char_w + right_margin))
    top_title_h = 46
    legend_h = 34
    svg_h = int(round(top_title_h + n_blocks * block_h + legend_h))

    total_seqs = int(msa_analysis.get("num_sequences", len(seqs)))
    shown_note = f" (showing {len(seqs)} of {total_seqs})" if len(seqs) < total_seqs else ""
    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w}" height="{svg_h}" viewBox="0 0 {svg_w} {svg_h}">',
        f'<rect width="{svg_w}" height="{svg_h}" fill="#FFFFFF"/>',
        f'<text x="16" y="24" font-family="Arial, Helvetica, sans-serif" font-size="14" font-weight="700" fill="#0F172A">{escape(title)}</text>',
        '<text x="16" y="39" font-family="Arial, Helvetica, sans-serif" font-size="9.5" fill="#475569">'
        f'{total_seqs} sequences{shown_note} · {aln_len} columns · '
        f'{msa_analysis.get("strict_conserved_columns", 0)} strict identical · '
        f'{msa_analysis.get("similar_columns", 0)} similar · Mean ID {msa_analysis.get("mean_identity_to_master_pct", 100.0)}%</text>',
    ]

    for bi in range(n_blocks):
        c0 = bi * block_width
        c1 = min(aln_len, c0 + block_width)
        y_top = top_title_h + bi * block_h
        cur_y = y_top

        # 1. Ruler ticks (every 10 columns)
        for ci in range(c0, c1):
            local_i = ci - c0
            x_center = left_margin + (local_i + 0.5) * char_w
            col_num = ci + 1
            if col_num == 1 or col_num % 10 == 0:
                parts.append(
                    f'<text x="{x_center:.1f}" y="{cur_y + 10:.1f}" text-anchor="middle" '
                    f'font-family="Arial, Helvetica, sans-serif" font-size="8.2" font-weight="600" fill="#475569">{col_num}</text>'
                )
                parts.append(
                    f'<line x1="{x_center:.1f}" y1="{cur_y + 12:.1f}" x2="{x_center:.1f}" y2="{cur_y + 16:.1f}" stroke="#94A3B8" stroke-width="0.8"/>'
                )
        cur_y += 18

        # 2. Secondary structure ribbon (alpha-helix squiggles + beta-strand arrows)
        if has_ss:
            parts.append(
                f'<text x="{left_margin - 8}" y="{cur_y + 10:.1f}" text-anchor="end" '
                'font-family="Arial, sans-serif" font-size="8.5" font-weight="700" fill="#334155">2° Struct</text>'
            )
            ci = c0
            mid_y = cur_y + 7.5
            while ci < c1:
                ch = ss_str[ci]
                j = ci + 1
                while j < c1 and ss_str[j] == ch:
                    j += 1
                x_start = left_margin + (ci - c0) * char_w
                x_end = left_margin + (j - c0) * char_w
                if ch == "H":
                    # Vector alpha-helix sinusoidal coil
                    pts_d = [f"M {x_start:.1f},{mid_y:.1f}"]
                    n_waves = max(2, int((x_end - x_start) / 6.5))
                    step_w = (x_end - x_start) / n_waves
                    for w_i in range(n_waves):
                        wx0 = x_start + w_i * step_w
                        wxm = wx0 + step_w * 0.5
                        wx1 = wx0 + step_w
                        pts_d.append(f"Q {wx0 + step_w * 0.25:.1f},{mid_y - 5.2:.1f} {wxm:.1f},{mid_y:.1f}")
                        pts_d.append(f"Q {wxm + step_w * 0.25:.1f},{mid_y + 5.2:.1f} {wx1:.1f},{mid_y:.1f}")
                    parts.append(f'<path d="{" ".join(pts_d)}" fill="none" stroke="#C81E1E" stroke-width="1.5"/>')
                elif ch == "E":
                    # Vector beta-strand arrow
                    arrow_head = min(8.0, (x_end - x_start) * 0.45)
                    body_end = max(x_start + 1.0, x_end - arrow_head)
                    poly = (
                        f"{x_start:.1f},{mid_y - 2.6:.1f} {body_end:.1f},{mid_y - 2.6:.1f} "
                        f"{body_end:.1f},{mid_y - 5.2:.1f} {x_end:.1f},{mid_y:.1f} "
                        f"{body_end:.1f},{mid_y + 5.2:.1f} {body_end:.1f},{mid_y + 2.6:.1f} "
                        f"{x_start:.1f},{mid_y + 2.6:.1f}"
                    )
                    parts.append(f'<polygon points="{poly}" fill="#0284C7" stroke="#0369A1" stroke-width="0.6"/>')
                elif ch == "T":
                    parts.append(
                        f'<text x="{(x_start + x_end) * 0.5:.1f}" y="{mid_y + 3:.1f}" text-anchor="middle" '
                        'font-family="Arial, sans-serif" font-size="7.5" font-weight="700" fill="#64748B">TT</text>'
                    )
                else:
                    parts.append(
                        f'<line x1="{x_start:.1f}" y1="{mid_y:.1f}" x2="{x_end:.1f}" y2="{mid_y:.1f}" stroke="#CBD5E1" stroke-width="1.1"/>'
                    )
                ci = j
            cur_y += 16

        # 3. Antibody CDR highlight bar
        if has_cdr:
            parts.append(
                f'<text x="{left_margin - 8}" y="{cur_y + 9:.1f}" text-anchor="end" '
                'font-family="Arial, sans-serif" font-size="8.2" font-weight="700" fill="#7C3AED">IMGT CDR</text>'
            )
            ci = c0
            while ci < c1:
                mp = master_pos[ci] if ci < len(master_pos) else None
                cname = cdr_by_master_pos.get(mp) if mp is not None else None
                if not cname:
                    ci += 1
                    continue
                j = ci + 1
                while j < c1:
                    mpj = master_pos[j] if j < len(master_pos) else None
                    if (cdr_by_master_pos.get(mpj) if mpj is not None else None) != cname:
                        break
                    j += 1
                x0 = left_margin + (ci - c0) * char_w
                w_bar = (j - ci) * char_w
                col_cdr = "#7C3AED" if "3" in cname else ("#0D9488" if "2" in cname else "#0284C7")
                parts.append(f'<rect x="{x0:.1f}" y="{cur_y + 1:.1f}" width="{w_bar:.1f}" height="10" rx="2.5" fill="{col_cdr}" fill-opacity="0.18" stroke="{col_cdr}" stroke-width="0.8"/>')
                parts.append(
                    f'<text x="{x0 + w_bar * 0.5:.1f}" y="{cur_y + 8.8:.1f}" text-anchor="middle" '
                    f'font-family="Arial, sans-serif" font-size="7.2" font-weight="700" fill="{col_cdr}">{escape(cname)}</text>'
                )
                ci = j
            cur_y += 13

        # 4. Sequence rows with ESPript strict red blocks & framed similarity boxes
        seq_y0 = cur_y
        # Draw column backgrounds first for ultra-clean vector grouping
        for ci in range(c0, c1):
            cls = esp_cls[ci] if ci < len(esp_cls) else "none"
            x0 = left_margin + (ci - c0) * char_w
            if cls == "strict":
                parts.append(
                    f'<rect x="{x0:.1f}" y="{seq_y0:.1f}" width="{char_w:.1f}" height="{len(seqs) * row_h:.1f}" fill="#C81E1E"/>'
                )
            elif cls == "similar":
                parts.append(
                    f'<rect x="{x0 + 0.3:.1f}" y="{seq_y0:.1f}" width="{char_w - 0.6:.1f}" height="{len(seqs) * row_h:.1f}" '
                    'fill="#FEF2F2" stroke="#1D4ED8" stroke-width="0.45"/>'
                )

        for ri, srec in enumerate(seqs):
            ry = seq_y0 + ri * row_h
            sid = str(srec["id"])[:20]
            parts.append(
                f'<text x="{left_margin - 8}" y="{ry + 11.2:.1f}" text-anchor="end" '
                f'font-family="Arial, Helvetica, sans-serif" font-size="9" font-weight="{"700" if ri == 0 else "500"}" '
                f'fill="{"#0F172A" if ri == 0 else "#334155"}">{escape(sid)}</text>'
            )
            seg = srec["sequence"][c0:c1]
            # Cumulative residue count at end of row
            end_res = sum(1 for ch in srec["sequence"][:c1] if ch not in ("-", "."))
            for li, ch in enumerate(seg):
                ci = c0 + li
                cls = esp_cls[ci] if ci < len(esp_cls) else "none"
                cx = left_margin + (li + 0.5) * char_w
                if cls == "strict":
                    fill, wt = "#FFFFFF", "700"
                elif cls == "similar":
                    fill, wt = "#B91C1C", "700"
                else:
                    fill, wt = "#1E293B", "400"
                parts.append(
                    f'<text x="{cx:.1f}" y="{ry + 11.4:.1f}" text-anchor="middle" '
                    f'font-family="Courier New, Consolas, monospace" font-size="10.2" font-weight="{wt}" fill="{fill}">{escape(ch)}</text>'
                )
            parts.append(
                f'<text x="{left_margin + (c1 - c0) * char_w + 6:.1f}" y="{ry + 11.2:.1f}" '
                f'font-family="Arial, sans-serif" font-size="8.2" fill="#64748B">{end_res}</text>'
            )

        cur_y = seq_y0 + len(seqs) * row_h + 4

        # 5. Optional AI / PLM tracks underneath each alignment block
        if has_plddt:
            parts.append(
                f'<text x="{left_margin - 8}" y="{cur_y + 7.5:.1f}" text-anchor="end" '
                'font-family="Arial, sans-serif" font-size="7.8" font-weight="700" fill="#0369A1">pLDDT</text>'
            )
            for ci in range(c0, c1):
                x0 = left_margin + (ci - c0) * char_w
                col = _plddt_color(float(plddt[ci]))
                parts.append(f'<rect x="{x0 + 0.4:.1f}" y="{cur_y:.1f}" width="{char_w - 0.8:.1f}" height="7.5" fill="{col}"/>')
            cur_y += 10

        if has_esmc:
            esmc_src = (msa_analysis.get("tracks_provenance") or {}).get("esmc_conservation", "msa_entropy_proxy")
            esmc_lbl = "ESMC" if esmc_src == "user_esmc_track" else "MSA Cons."
            parts.append(
                f'<text x="{left_margin - 8}" y="{cur_y + 10:.1f}" text-anchor="end" '
                f'font-family="Arial, sans-serif" font-size="7.8" font-weight="700" fill="#0F766E">{esmc_lbl}</text>'
            )
            for ci in range(c0, c1):
                x0 = left_margin + (ci - c0) * char_w
                v = max(0.05, min(1.0, float(esmc[ci])))
                bh = v * 11.0
                parts.append(
                    f'<rect x="{x0 + 1.2:.1f}" y="{cur_y + 11.0 - bh:.1f}" width="{char_w - 2.4:.1f}" height="{bh:.1f}" fill="#0D9488" fill-opacity="0.8"/>'
                )
            cur_y += 14

        if has_mpnn:
            parts.append(
                f'<text x="{left_margin - 8}" y="{cur_y + 9:.1f}" text-anchor="end" '
                'font-family="Arial, sans-serif" font-size="7.8" font-weight="700" fill="#D97706">MPNN Rec.</text>'
            )
            for ci in range(c0, c1):
                x0 = left_margin + (ci - c0) * char_w
                v = max(0.05, min(1.0, float(mpnn[ci])))
                bh = v * 9.5
                parts.append(
                    f'<rect x="{x0 + 1.2:.1f}" y="{cur_y + 9.5 - bh:.1f}" width="{char_w - 2.4:.1f}" height="{bh:.1f}" fill="#D97706" fill-opacity="0.8"/>'
                )

    # Bottom crisp legend
    ly = svg_h - 12
    parts.extend(
        [
            f'<rect x="16" y="{ly - 9}" width="12" height="10" rx="2" fill="#C81E1E"/>',
            f'<text x="33" y="{ly}" font-family="Arial, sans-serif" font-size="9" fill="#334155">Strict Identity (100%)</text>',
            f'<rect x="150" y="{ly - 9}" width="12" height="10" rx="2" fill="#FEF2F2" stroke="#1D4ED8" stroke-width="0.8"/>',
            f'<text x="167" y="{ly}" font-family="Arial, sans-serif" font-size="9" fill="#334155">Physicochemical Similarity (≥70%)</text>',
            f'<text x="{svg_w - 16}" y="{ly}" text-anchor="end" font-family="Arial, sans-serif" font-size="8.5" fill="#94A3B8">Generated by SeqClone (MIT, Zero GPL)</text>',
            "</svg>",
        ]
    )
    return "\n".join(parts)
