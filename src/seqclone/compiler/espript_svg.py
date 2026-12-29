"""ESPript-grade Publication Vector SVG Compiler with secondary structure ribbons & AI/PLM overlay tracks.

Publication Editorial Craft (harmonized with FigMOL Studio):
  - Multi-row wrapped publication layout with editable `<g id="layer-...">` vector layers (Illustrator / Inkscape ready)
  - Strict 100% conserved residues rendered in white bold monospace on ESPript crimson (#C81E1E) solid cells
  - Physicochemically similar residues rendered in crimson bold inside merged hairline frames (gaps NEVER falsely styled!)
  - Top secondary-structure ribbon track: smooth vector alpha-helix coils, tapered Prussian Cobalt beta-strand arrows & TT turns
  - Non-clipping smart CDR bracket callouts (handles narrow 3-aa VL CDR2 spans without text overflow or overlap!)
  - Consensus track + optional AI/PLM tracks (pLDDT color bands, ESMC / MSA conservation sparkbars, MPNN recovery)
"""

from __future__ import annotations

from typing import Any
from xml.sax.saxutils import escape

from seqclone._version import __version__
from seqclone.science.msa import STANDARD_AA, _align_secondary_structure

_GAP_CHARS = {"-", "."}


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
    if isinstance(block_width, bool) or not isinstance(block_width, int) or block_width < 10 or block_width > 200:
        raise ValueError(f"block_width must be an integer between 10 and 200, got {block_width!r}.")
    if isinstance(max_sequences, bool) or not isinstance(max_sequences, int) or max_sequences < 1 or max_sequences > 200:
        raise ValueError(f"max_sequences must be an integer between 1 and 200, got {max_sequences!r}.")

    seqs = msa_analysis.get("sequences", [])[:max_sequences]
    aln_len = int(msa_analysis.get("alignment_length", 0))
    esp_cls = msa_analysis.get("espript_class", [])
    consensus = str(msa_analysis.get("consensus", ""))
    master_pos = msa_analysis.get("master_seq_positions", [])
    tracks = msa_analysis.get("tracks") or {}
    raw_ss = str(tracks.get("secondary_structure") or "")
    if raw_ss.strip():
        if master_pos and len(master_pos) == aln_len:
            ss_str, _ = _align_secondary_structure(raw_ss, master_pos, aln_len)
        else:
            clean_ss = "".join(raw_ss.split()).upper()
            if len(clean_ss) != aln_len:
                raise ValueError(
                    f"Secondary structure track length ({len(clean_ss)}) does not match alignment length ({aln_len})."
                )
            ss_str = clean_ss
    else:
        ss_str = ""
    plddt: list[float] = tracks.get("plddt") or []
    esmc: list[float] = tracks.get("esmc_conservation") or []
    mpnn: list[float] = tracks.get("mpnn_recovery") or []
    cdrs: list[dict[str, Any]] = tracks.get("cdrs") or []

    if not seqs or aln_len == 0:
        return (
            '<svg xmlns="http://www.w3.org/2000/svg" width="600" height="100" viewBox="0 0 600 100">'
            '<rect width="600" height="100" fill="#FFFFFF"/>'
            '<text x="300" y="54" text-anchor="middle" font-family="Arial, Helvetica, sans-serif" font-size="12" fill="#64748B">'
            "Empty alignment.</text></svg>"
        )

    cdr_by_master_pos: dict[int, str] = {}
    for cdr in cdrs:
        for p in range(int(cdr["start"]), int(cdr["end"]) + 1):
            cdr_by_master_pos[p] = str(cdr["name"])

    left_margin = 156
    right_margin = 52
    char_w = 10.6
    row_h = 15.6
    n_blocks = (aln_len + block_width - 1) // block_width

    has_ss = bool(ss_str)
    has_cdr = bool(cdr_by_master_pos)
    has_consensus = len(consensus) >= aln_len
    has_plddt = show_plm_tracks and len(plddt) >= aln_len
    has_esmc = show_plm_tracks and len(esmc) >= aln_len
    has_mpnn = show_plm_tracks and len(mpnn) >= aln_len

    header_track_h = (
        20  # Ruler ticks & labels
        + (20 if has_ss else 0)
        + (19 if has_cdr else 0)
    )
    footer_track_h = (
        (16 if has_consensus else 0)
        + (12 if has_plddt else 0)
        + (16 if has_esmc else 0)
        + (14 if has_mpnn else 0)
    )
    block_h = header_track_h + len(seqs) * row_h + footer_track_h + 26

    svg_w = int(round(left_margin + min(block_width, aln_len) * char_w + right_margin))
    top_title_h = 54
    legend_h = 40
    svg_h = int(round(top_title_h + n_blocks * block_h + legend_h))

    total_seqs = int(msa_analysis.get("num_sequences", len(seqs)))
    shown_note = f" (showing {len(seqs)} of {total_seqs})" if len(seqs) < total_seqs else ""

    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w}" height="{svg_h}" viewBox="0 0 {svg_w} {svg_h}">',
        f'<rect width="{svg_w}" height="{svg_h}" fill="#FFFFFF"/>',
        '<g id="layer-header">',
        f'<text x="18" y="24" font-family="Arial, Helvetica, sans-serif" font-size="14.5" font-weight="700" fill="#141518">{escape(title)}</text>',
        '<text x="18" y="40" font-family="Arial, Helvetica, sans-serif" font-size="9.5" fill="#4B4F58">'
        f'{total_seqs} sequences{shown_note} · {aln_len} columns · '
        f'{msa_analysis.get("strict_conserved_columns", 0)} strict identical · '
        f'{msa_analysis.get("similar_columns", 0)} similar · Mean ID {msa_analysis.get("mean_identity_to_master_pct", 100.0)}%</text>',
        f'<line x1="18" y1="48" x2="{svg_w - 18}" y2="48" stroke="#E2E4E9" stroke-width="0.9"/>',
        "</g>",
    ]

    for bi in range(n_blocks):
        c0 = bi * block_width
        c1 = min(aln_len, c0 + block_width)
        y_top = top_title_h + bi * block_h
        cur_y = y_top
        parts.append(f'<g id="layer-block-{bi + 1}">')

        # 1. Precision ruler (block-start col + major ticks every 10 cols + minor ticks every 5 cols; avoid col 1/10 crowding)
        parts.append('<g class="ruler">')
        for ci in range(c0, c1):
            local_i = ci - c0
            x_center = left_margin + (local_i + 0.5) * char_w
            col_num = ci + 1
            is_block_start = ci == c0 and ((col_num % 10 != 9) and (col_num % 10 != 0))
            is_major = is_block_start or (col_num % 10 == 0)
            is_minor = (col_num % 5 == 0) and not is_major
            if is_major:
                parts.append(
                    f'<text x="{x_center:.1f}" y="{cur_y + 10.5:.1f}" text-anchor="middle" '
                    f'font-family="Arial, Helvetica, sans-serif" font-size="8.3" font-weight="700" fill="#4B4F58">{col_num}</text>'
                )
                parts.append(
                    f'<line x1="{x_center:.1f}" y1="{cur_y + 13:.1f}" x2="{x_center:.1f}" y2="{cur_y + 18:.1f}" stroke="#64748B" stroke-width="0.9"/>'
                )
            elif is_minor:
                parts.append(
                    f'<line x1="{x_center:.1f}" y1="{cur_y + 15:.1f}" x2="{x_center:.1f}" y2="{cur_y + 18:.1f}" stroke="#CBD5E1" stroke-width="0.7"/>'
                )
        parts.append("</g>")
        cur_y += 20

        # 2. Secondary structure ribbon (classic ESPript vector alpha-helix coils + Prussian Cobalt beta-strand arrows)
        if has_ss:
            parts.append('<g class="secondary-structure">')
            parts.append(
                f'<text x="{left_margin - 10}" y="{cur_y + 12:.1f}" text-anchor="end" '
                'font-family="Arial, Helvetica, sans-serif" font-size="8.4" font-weight="700" fill="#4B4F58">2° Struct</text>'
            )
            ci = c0
            mid_y = cur_y + 9.0
            while ci < c1:
                ch = ss_str[ci]
                j = ci + 1
                while j < c1 and ss_str[j] == ch:
                    j += 1
                x_start = left_margin + (ci - c0) * char_w
                x_end = left_margin + (j - c0) * char_w
                if ch == "H":
                    pts_d = [f"M {x_start:.1f},{mid_y:.1f}"]
                    n_waves = max(2, int(round((x_end - x_start) / 6.2)))
                    step_w = (x_end - x_start) / n_waves
                    for w_i in range(n_waves):
                        wx0 = x_start + w_i * step_w
                        wxm = wx0 + step_w * 0.5
                        wx1 = wx0 + step_w
                        pts_d.append(f"Q {wx0 + step_w * 0.25:.1f},{mid_y - 5.8:.1f} {wxm:.1f},{mid_y:.1f}")
                        pts_d.append(f"Q {wxm + step_w * 0.25:.1f},{mid_y + 5.8:.1f} {wx1:.1f},{mid_y:.1f}")
                    parts.append(
                        f'<path d="{" ".join(pts_d)}" fill="none" stroke="#C81E1E" stroke-width="1.55" stroke-linecap="round"/>'
                    )
                elif ch == "E":
                    arrow_head = min(8.5, (x_end - x_start) * 0.42)
                    body_end = max(x_start + 1.2, x_end - arrow_head)
                    poly = (
                        f"{x_start:.1f},{mid_y - 2.8:.1f} {body_end:.1f},{mid_y - 2.8:.1f} "
                        f"{body_end:.1f},{mid_y - 5.8:.1f} {x_end:.1f},{mid_y:.1f} "
                        f"{body_end:.1f},{mid_y + 5.8:.1f} {body_end:.1f},{mid_y + 2.8:.1f} "
                        f"{x_start:.1f},{mid_y + 2.8:.1f}"
                    )
                    parts.append(f'<polygon points="{poly}" fill="#0B6BCB" stroke="#084E96" stroke-width="0.6"/>')
                elif ch == "T":
                    parts.append(
                        f'<text x="{(x_start + x_end) * 0.5:.1f}" y="{mid_y + 3:.1f}" text-anchor="middle" '
                        'font-family="Arial, Helvetica, sans-serif" font-size="7.6" font-weight="700" fill="#4B4F58">TT</text>'
                    )
                elif ch in _GAP_CHARS:
                    parts.append(
                        f'<line class="ss-gap" x1="{x_start:.1f}" y1="{mid_y:.1f}" x2="{x_end:.1f}" y2="{mid_y:.1f}" '
                        'stroke="#CBD5E1" stroke-width="0.9" stroke-dasharray="2,2"/>'
                    )
                else:
                    parts.append(
                        f'<line x1="{x_start:.1f}" y1="{mid_y:.1f}" x2="{x_end:.1f}" y2="{mid_y:.1f}" stroke="#CBD5E1" stroke-width="1.15"/>'
                    )
                ci = j
            parts.append("</g>")
            cur_y += 20

        # 3. Non-clipping IMGT CDR bracket callouts (only emit label when this block actually contains a CDR span)
        if has_cdr:
            block_has_cdr = any(
                (master_pos[ci] in cdr_by_master_pos)
                for ci in range(c0, c1)
                if ci < len(master_pos) and master_pos[ci] is not None
            )
            if block_has_cdr:
                parts.append('<g class="cdr-track">')
                parts.append(
                    f'<text x="{left_margin - 10}" y="{cur_y + 12:.1f}" text-anchor="end" '
                    'font-family="Arial, Helvetica, sans-serif" font-size="8.2" font-weight="700" fill="#6638CC">IMGT CDR</text>'
                )
                ci = c0
                last_label_right = -1e9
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
                    col_cdr = "#6638CC" if "3" in cname else ("#0B7A56" if "2" in cname else "#0B6BCB")
                    parts.append(
                        f'<path d="M {x0 + 0.8:.1f},{cur_y + 15.5:.1f} L {x0 + 0.8:.1f},{cur_y + 12.5:.1f} '
                        f'L {x0 + w_bar - 0.8:.1f},{cur_y + 12.5:.1f} L {x0 + w_bar - 0.8:.1f},{cur_y + 15.5:.1f}" '
                        f'fill="none" stroke="{col_cdr}" stroke-width="1.25"/>'
                    )
                    pill_w = max(w_bar, len(cname) * 5.2 + 8.0)
                    pill_x = max(left_margin, x0 + 0.5 * w_bar - 0.5 * pill_w)
                    if pill_x < last_label_right + 2.0:
                        pill_x = last_label_right + 2.0
                    last_label_right = pill_x + pill_w
                    parts.append(
                        f'<rect x="{pill_x:.1f}" y="{cur_y + 0.8:.1f}" width="{pill_w:.1f}" height="10.2" rx="2.5" '
                        f'fill="{col_cdr}" fill-opacity="0.14" stroke="{col_cdr}" stroke-width="0.7"/>'
                    )
                    parts.append(
                        f'<text x="{pill_x + pill_w * 0.5:.1f}" y="{cur_y + 8.4:.1f}" text-anchor="middle" '
                        f'font-family="Arial, Helvetica, sans-serif" font-size="7.3" font-weight="700" fill="{col_cdr}">{escape(cname)}</text>'
                    )
                    ci = j
                parts.append("</g>")
            cur_y += 19

        # 4. Sequence rows with clean merged similarity frames & gap-aware cell backgrounds
        seq_y0 = cur_y
        block_seq_h = len(seqs) * row_h

        parts.append('<g class="backgrounds">')
        # Subtle alternating horizontal guide stripes on non-highlighted areas
        for ri in range(len(seqs)):
            if ri % 2 == 1:
                ry = seq_y0 + ri * row_h
                parts.append(
                    f'<rect x="{left_margin:.1f}" y="{ry:.1f}" width="{(c1 - c0) * char_w:.1f}" height="{row_h:.1f}" fill="#FAF9F5"/>'
                )

        # Render strict-conserved solid crimson cells (skipping any gap characters!)
        for ci in range(c0, c1):
            cls = esp_cls[ci] if ci < len(esp_cls) else "none"
            x0 = left_margin + (ci - c0) * char_w
            if cls == "strict":
                parts.append(
                    f'<rect x="{x0:.1f}" y="{seq_y0:.1f}" width="{char_w:.1f}" height="{block_seq_h:.1f}" fill="#C81E1E"/>'
                )

        # Render merged contiguous similar-column blocks with crisp ESPript hairline blue frame
        ci = c0
        while ci < c1:
            cls = esp_cls[ci] if ci < len(esp_cls) else "none"
            if cls != "similar":
                ci += 1
                continue
            j = ci + 1
            while j < c1 and (esp_cls[j] if j < len(esp_cls) else "none") == "similar":
                j += 1
            x0 = left_margin + (ci - c0) * char_w
            w_run = (j - ci) * char_w
            # Per-cell fill ONLY for standard AA cells inside similar columns
            for sub_c in range(ci, j):
                sx = left_margin + (sub_c - c0) * char_w
                for ri, srec in enumerate(seqs):
                    ch = srec["sequence"][sub_c] if sub_c < len(srec["sequence"]) else "-"
                    if ch in STANDARD_AA:
                        ry = seq_y0 + ri * row_h
                        parts.append(
                            f'<rect x="{sx + 0.25:.1f}" y="{ry:.1f}" width="{char_w - 0.5:.1f}" height="{row_h:.1f}" fill="#FFF1F2"/>'
                        )
            # Outer merged frame enclosing the similar run
            parts.append(
                f'<rect x="{x0 + 0.35:.1f}" y="{seq_y0 + 0.35:.1f}" width="{w_run - 0.7:.1f}" height="{block_seq_h - 0.7:.1f}" '
                'fill="none" stroke="#1D4ED8" stroke-width="0.65"/>'
            )
            ci = j
        parts.append("</g>")

        parts.append('<g class="sequences">')
        for ri, srec in enumerate(seqs):
            ry = seq_y0 + ri * row_h
            sid = str(srec["id"])[:21]
            parts.append(
                f'<text x="{left_margin - 10}" y="{ry + 11.4:.1f}" text-anchor="end" '
                f'font-family="Arial, Helvetica, sans-serif" font-size="9.1" font-weight="{"700" if ri == 0 else "500"}" '
                f'fill="{"#141518" if ri == 0 else "#4B4F58"}">{escape(sid)}</text>'
            )
            seg = srec["sequence"][c0:c1]
            end_res = sum(1 for ch in srec["sequence"][:c1] if ch not in _GAP_CHARS)
            for li, ch in enumerate(seg):
                ci = c0 + li
                cls = esp_cls[ci] if ci < len(esp_cls) else "none"
                cx = left_margin + (li + 0.5) * char_w
                if ch in _GAP_CHARS:
                    fill, wt = "#94A3B8", "400"
                elif ch not in STANDARD_AA:
                    fill, wt = "#64748B", "400"
                elif cls == "strict":
                    fill, wt = "#FFFFFF", "700"
                elif cls == "similar":
                    fill, wt = "#B91C1C", "700"
                else:
                    fill, wt = "#1E293B", "400"
                parts.append(
                    f'<text x="{cx:.1f}" y="{ry + 11.7:.1f}" text-anchor="middle" '
                    f'font-family="Courier New, Consolas, monospace" font-size="10.3" font-weight="{wt}" fill="{fill}">{escape(ch)}</text>'
                )
            parts.append(
                f'<text x="{left_margin + (c1 - c0) * char_w + 8:.1f}" y="{ry + 11.4:.1f}" '
                f'font-family="Arial, Helvetica, sans-serif" font-size="8.3" fill="#767A86">{end_res}</text>'
            )
        parts.append("</g>")

        cur_y = seq_y0 + block_seq_h + 4

        # 5. Consensus row + optional AI / PLM tracks underneath each alignment block
        parts.append('<g class="tracks">')
        if has_consensus:
            parts.append(
                f'<line x1="{left_margin:.1f}" y1="{cur_y - 1:.1f}" x2="{left_margin + (c1 - c0) * char_w:.1f}" y2="{cur_y - 1:.1f}" stroke="#E2E4E9" stroke-width="0.6"/>'
            )
            parts.append(
                f'<text x="{left_margin - 10}" y="{cur_y + 10.5:.1f}" text-anchor="end" '
                'font-family="Arial, Helvetica, sans-serif" font-size="8.0" font-weight="700" fill="#767A86">Consensus</text>'
            )
            for li, ch in enumerate(consensus[c0:c1]):
                cx = left_margin + (li + 0.5) * char_w
                ci = c0 + li
                is_strict = (esp_cls[ci] if ci < len(esp_cls) else "none") == "strict"
                parts.append(
                    f'<text x="{cx:.1f}" y="{cur_y + 10.8:.1f}" text-anchor="middle" '
                    f'font-family="Courier New, Consolas, monospace" font-size="9.0" font-weight="{"700" if is_strict else "400"}" '
                    f'fill="{"#C81E1E" if is_strict else "#64748B"}">{escape(ch)}</text>'
                )
            cur_y += 16

        if has_plddt:
            parts.append(
                f'<text x="{left_margin - 10}" y="{cur_y + 8:.1f}" text-anchor="end" '
                'font-family="Arial, Helvetica, sans-serif" font-size="7.8" font-weight="700" fill="#0B6BCB">pLDDT</text>'
            )
            for ci in range(c0, c1):
                x0 = left_margin + (ci - c0) * char_w
                col = _plddt_color(float(plddt[ci]))
                parts.append(f'<rect x="{x0 + 0.5:.1f}" y="{cur_y + 0.5:.1f}" width="{char_w - 1.0:.1f}" height="8.0" rx="1" fill="{col}"/>')
            cur_y += 12

        if has_esmc:
            esmc_src = (msa_analysis.get("tracks_provenance") or {}).get("esmc_conservation", "msa_entropy_proxy")
            esmc_lbl = "ESMC" if esmc_src == "user_esmc_track" else "MSA Cons."
            parts.append(
                f'<text x="{left_margin - 10}" y="{cur_y + 11:.1f}" text-anchor="end" '
                f'font-family="Arial, Helvetica, sans-serif" font-size="7.8" font-weight="700" fill="#0B7A56">{esmc_lbl}</text>'
            )
            for ci in range(c0, c1):
                x0 = left_margin + (ci - c0) * char_w
                v_raw = max(0.0, min(1.0, float(esmc[ci])))
                if v_raw <= 0.0:
                    continue
                v = max(0.06, v_raw)
                bh = v * 12.0
                parts.append(
                    f'<rect x="{x0 + 1.3:.1f}" y="{cur_y + 12.0 - bh:.1f}" width="{char_w - 2.6:.1f}" height="{bh:.1f}" rx="1" fill="#0D9488" fill-opacity="0.82"/>'
                )
            cur_y += 16

        if has_mpnn:
            parts.append(
                f'<text x="{left_margin - 10}" y="{cur_y + 10:.1f}" text-anchor="end" '
                'font-family="Arial, Helvetica, sans-serif" font-size="7.8" font-weight="700" fill="#A65209">MPNN Rec.</text>'
            )
            for ci in range(c0, c1):
                x0 = left_margin + (ci - c0) * char_w
                v = max(0.06, min(1.0, float(mpnn[ci])))
                bh = v * 10.5
                parts.append(
                    f'<rect x="{x0 + 1.3:.1f}" y="{cur_y + 10.5 - bh:.1f}" width="{char_w - 2.6:.1f}" height="{bh:.1f}" rx="1" fill="#D97706" fill-opacity="0.82"/>'
                )
        parts.append("</g>")
        parts.append("</g>")

    # Bottom crisp publication legend
    sim_thresh = float(msa_analysis.get("similarity_threshold", 0.70))
    sim_pct = sim_thresh * 100.0
    sim_pct_str = f"{sim_pct:.0f}" if abs(sim_pct - round(sim_pct)) < 1e-6 else f"{sim_pct:.1f}"
    ly = svg_h - 14
    parts.extend(
        [
            '<g id="layer-legend">',
            f'<line x1="18" y1="{ly - 18}" x2="{svg_w - 18}" y2="{ly - 18}" stroke="#E2E4E9" stroke-width="0.8"/>',
            f'<rect x="18" y="{ly - 9.5}" width="12" height="10" rx="2" fill="#C81E1E"/>',
            f'<text x="35" y="{ly}" font-family="Arial, Helvetica, sans-serif" font-size="9" fill="#141518">Strict Identity (100%)</text>',
            f'<rect x="152" y="{ly - 9.5}" width="12" height="10" rx="2" fill="#FFF1F2" stroke="#1D4ED8" stroke-width="0.8"/>',
            f'<text x="169" y="{ly}" font-family="Arial, Helvetica, sans-serif" font-size="9" fill="#141518">Physicochemical Similarity (≥{sim_pct_str}%)</text>',
            f'<text x="{svg_w - 18}" y="{ly}" text-anchor="end" font-family="Arial, Helvetica, sans-serif" font-size="8.5" fill="#767A86">Generated by SeqClone v{escape(__version__)} (MIT, Zero GPL)</text>',
            "</g>",
            "</svg>",
        ]
    )
    return "\n".join(parts)
