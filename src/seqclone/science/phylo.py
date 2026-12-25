"""Clean-room Phylogenetic Tree engine: Saitou-Nei Neighbor-Joining (default) & UPGMA + Poisson-corrected distances + Newick + SVG."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from typing import Any, Literal
from xml.sax.saxutils import escape

import numpy as np

from seqclone.science.msa import parse_msa_text

_NEWICK_NEEDS_QUOTE_RE = re.compile(r"[:;,()\[\]'\"\s]")
_VALID_METHODS = {"nj", "upgma"}


def format_newick_label(label: str) -> str:
    """RFC/standard Newick label quoting: single-quote and escape apostrophes if any reserved delimiter appears."""
    clean = re.sub(r"[\r\n]+", " ", str(label)).strip() or "taxon"
    if _NEWICK_NEEDS_QUOTE_RE.search(clean):
        return "'" + clean.replace("'", "''") + "'"
    return clean


@dataclass
class PhyloNode:
    name: str
    branch_length: float = 0.0
    children: list[PhyloNode] = field(default_factory=list)

    def to_newick(self) -> str:
        if not self.children:
            return f"{format_newick_label(self.name)}:{self.branch_length:.4f}"
        inner = ",".join(c.to_newick() for c in self.children)
        return f"({inner}):{self.branch_length:.4f}"


def _corrected_distance_matrix(records: list[dict[str, str]]) -> tuple[np.ndarray, int]:
    """Pairwise Poisson-corrected evolutionary distance `-ln(1 - p)` (handles both '-' and '.' gaps)."""
    n = len(records)
    aln_len = len(records[0]["sequence"])
    mat = np.frombuffer("".join(r["sequence"] for r in records).encode("ascii", errors="replace"), dtype=np.uint8).reshape(
        n, aln_len
    )
    gap1, gap2 = ord("-"), ord(".")
    dist = np.zeros((n, n), dtype=float)
    no_overlap_pairs = 0
    for i in range(n):
        for j in range(i + 1, n):
            valid = (mat[i] != gap1) & (mat[i] != gap2) & (mat[j] != gap1) & (mat[j] != gap2)
            denom = int(np.sum(valid))
            if denom == 0:
                no_overlap_pairs += 1
                d = 3.0  # Saturated Poisson upper bound when two taxa share zero aligned residue columns
            else:
                p = min(0.95, float(np.sum((mat[i] != mat[j]) & valid)) / float(denom))
                d = -math.log(1.0 - p)
            dist[i, j] = dist[j, i] = d
    return dist, no_overlap_pairs


def _neighbor_joining(records: list[dict[str, str]], dmat: np.ndarray) -> PhyloNode:
    """Saitou & Nei (1987) Neighbor-Joining algorithm (does NOT assume a strict molecular clock)."""
    n = len(records)
    nodes: dict[int, PhyloNode] = {i: PhyloNode(name=records[i]["id"]) for i in range(n)}
    dists: dict[tuple[int, int], float] = {
        (i, j): float(dmat[i, j]) for i in range(n) for j in range(i + 1, n)
    }

    def _d(u: int, v: int) -> float:
        return 0.0 if u == v else dists[(min(u, v), max(u, v))]

    next_id = n
    while len(nodes) > 2:
        active = sorted(nodes.keys())
        k = len(active)
        row_sum = {u: sum(_d(u, v) for v in active if v != u) for u in active}
        best_pair = (active[0], active[1])
        best_q = float("inf")
        for ia in range(k):
            u = active[ia]
            for ib in range(ia + 1, k):
                v = active[ib]
                q = (k - 2) * _d(u, v) - row_sum[u] - row_sum[v]
                if q < best_q:
                    best_q = q
                    best_pair = (u, v)

        u, v = best_pair
        duv = _d(u, v)
        bu = max(0.0, 0.5 * duv + (row_sum[u] - row_sum[v]) / (2.0 * (k - 2)))
        bv = max(0.0, duv - bu)
        nu = nodes.pop(u)
        nv = nodes.pop(v)
        nu.branch_length = bu
        nv.branch_length = bv
        parent = PhyloNode(name=f"node_{next_id}", branch_length=0.0, children=[nu, nv])

        for w in list(nodes.keys()):
            duw = _d(u, w)
            dvw = _d(v, w)
            dists[(min(w, next_id), max(w, next_id))] = max(0.0, 0.5 * (duw + dvw - duv))
            dists.pop((min(u, w), max(u, w)), None)
            dists.pop((min(v, w), max(v, w)), None)
        dists.pop((min(u, v), max(u, v)), None)
        nodes[next_id] = parent
        next_id += 1

    rem = sorted(nodes.keys())
    if len(rem) == 2:
        u, v = rem
        duv = _d(u, v)
        nodes[u].branch_length = max(0.0, 0.5 * duv)
        nodes[v].branch_length = max(0.0, 0.5 * duv)
        return PhyloNode(name="root", branch_length=0.0, children=[nodes[u], nodes[v]])
    return nodes[rem[0]]


def build_upgma_tree(
    msa_text: str,
    max_taxa: int = 80,
    method: Literal["nj", "upgma"] = "nj",
    wetlab_by_taxon: dict[str, dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Build a Poisson-corrected Neighbor-Joining (default) or UPGMA phylogram + Newick + SVG."""
    if method not in _VALID_METHODS:
        raise ValueError(f"Unsupported phylogenetic method '{method}'. Supported: {sorted(_VALID_METHODS)}")
    if isinstance(max_taxa, bool) or not isinstance(max_taxa, int) or max_taxa < 2 or max_taxa > 200:
        raise ValueError(f"max_taxa must be an integer between 2 and 200, got {max_taxa!r}.")

    parsed = parse_msa_text(msa_text)
    all_records = parsed["records"]
    truncated = len(all_records) > max_taxa
    records = all_records[:max_taxa]
    n = len(records)
    if n < 2:
        raise ValueError("Phylogenetic tree requires at least 2 aligned sequences.")

    dmat, no_overlap_pairs = _corrected_distance_matrix(records)
    if method == "nj":
        root = _neighbor_joining(records, dmat)
        algo_label = "Neighbor-Joining (Poisson)"
    else:
        clusters: dict[int, tuple[PhyloNode, float, int]] = {
            i: (PhyloNode(name=records[i]["id"]), 0.0, 1) for i in range(n)
        }
        dists = {(i, j): float(dmat[i, j]) for i in range(n) for j in range(i + 1, n)}
        next_id = n
        while len(clusters) > 1:
            active = sorted(clusters.keys())
            best_pair = (active[0], active[1])
            best_d = float("inf")
            for idx_a in range(len(active)):
                a = active[idx_a]
                for idx_b in range(idx_a + 1, len(active)):
                    b = active[idx_b]
                    d = dists[(min(a, b), max(a, b))]
                    if d < best_d:
                        best_d = d
                        best_pair = (a, b)
            a, b = best_pair
            node_a, h_a, sz_a = clusters.pop(a)
            node_b, h_b, sz_b = clusters.pop(b)
            new_h = 0.5 * best_d
            node_a.branch_length = max(0.0, new_h - h_a)
            node_b.branch_length = max(0.0, new_h - h_b)
            parent = PhyloNode(name=f"node_{next_id}", branch_length=0.0, children=[node_a, node_b])
            for other in list(clusters.keys()):
                da = dists.pop((min(a, other), max(a, other)))
                db = dists.pop((min(b, other), max(b, other)))
                dists[(min(other, next_id), max(other, next_id))] = (da * sz_a + db * sz_b) / float(sz_a + sz_b)
            dists.pop((min(a, b), max(a, b)), None)
            clusters[next_id] = (parent, new_h, sz_a + sz_b)
            next_id += 1
        root = next(iter(clusters.values()))[0]
        algo_label = "UPGMA (Poisson)"

    newick = root.to_newick() + ";"
    svg = render_phylo_svg(
        root, leaf_count=n, title=f"{algo_label} ({n}/{len(all_records)} taxa)", wetlab_by_taxon=wetlab_by_taxon
    )
    return {
        "method": algo_label,
        "taxa_count": n,
        "original_taxa_count": len(all_records),
        "truncated": truncated,
        "no_overlap_pairs": no_overlap_pairs,
        "no_overlap_policy": "saturated_distance_3.0_subs_per_site",
        "wetlab_matched_taxa": sum(1 for r in records if wetlab_by_taxon and r["id"] in wetlab_by_taxon),
        "newick": newick,
        "svg": svg,
    }


def render_phylo_svg(
    root: PhyloNode,
    leaf_count: int,
    title: str = "Phylogram",
    wetlab_by_taxon: dict[str, dict[str, Any]] | None = None,
) -> str:
    has_wetlab = bool(wetlab_by_taxon)
    row_h = 21.0
    pad_l = 24.0
    pad_r = 190.0 + (216.0 if has_wetlab else 0.0)
    pad_t = 44.0 if has_wetlab else 34.0
    pad_b = 34.0
    plot_w = 390.0 if has_wetlab else 420.0
    wetlab_col_x = (pad_l + plot_w + 175.0) if has_wetlab else None
    w = int(pad_l + plot_w + pad_r)
    h = int(pad_t + max(2, leaf_count) * row_h + pad_b)

    coords: dict[int, tuple[float, float]] = {}
    leaf_cursor = 0
    max_depth = 0.0

    def _assign_depth(node: PhyloNode, depth: float) -> float:
        nonlocal leaf_cursor, max_depth
        max_depth = max(max_depth, depth)
        if not node.children:
            y = pad_t + leaf_cursor * row_h + row_h * 0.5
            leaf_cursor += 1
            coords[id(node)] = (depth, y)
            return y
        ys = [_assign_depth(c, depth + c.branch_length) for c in node.children]
        y_mid = 0.5 * (min(ys) + max(ys))
        coords[id(node)] = (depth, y_mid)
        return y_mid

    _assign_depth(root, 0.0)
    scale_x = plot_w / max(max_depth, 1e-4)

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        f'<rect width="{w}" height="{h}" fill="#FFFFFF"/>',
        f'<text x="16" y="20" font-family="Arial, Helvetica, sans-serif" font-size="13" font-weight="700" fill="#141518">{escape(title)}</text>',
    ]
    if has_wetlab and wetlab_col_x is not None:
        bx = wetlab_col_x
        parts.extend(
            [
                f'<text x="{bx + 18:.1f}" y="35" text-anchor="middle" font-family="Arial, sans-serif" font-size="8" font-weight="700" fill="#767A86">QC</text>',
                f'<text x="{bx + 69:.1f}" y="35" text-anchor="middle" font-family="Arial, sans-serif" font-size="8" font-weight="700" fill="#767A86">KD / XC50</text>',
                f'<text x="{bx + 125:.1f}" y="35" text-anchor="middle" font-family="Arial, sans-serif" font-size="8" font-weight="700" fill="#767A86">Tm</text>',
                f'<text x="{bx + 175:.1f}" y="35" text-anchor="middle" font-family="Arial, sans-serif" font-size="8" font-weight="700" fill="#767A86">Monomer</text>',
                f'<line x1="{bx:.1f}" y1="39" x2="{bx + 196:.1f}" y2="39" stroke="#E2E4E9" stroke-width="0.8"/>',
            ]
        )

    def _draw(node: PhyloNode) -> None:
        dx, y = coords[id(node)]
        x = pad_l + dx * scale_x
        if not node.children:
            w_rec = wetlab_by_taxon.get(node.name) if wetlab_by_taxon else None
            dot_col = w_rec["colors"]["qc"] if w_rec else "#0B6BCB"
            parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="{dot_col}"/>')
            parts.append(
                f'<text x="{x + 8:.1f}" y="{y + 3.5:.1f}" font-family="Arial, Helvetica, sans-serif" font-size="9.5" fill="#141518">'
                f"{escape(node.name[:26])}</text>"
            )
            if w_rec and wetlab_col_x is not None:
                # Aligned wet-lab activity/stability/purity heatmap badges beside every leaf taxon!
                qc_c = w_rec["colors"]["qc"]
                aff_c = w_rec["colors"]["affinity"]
                tm_c = w_rec["colors"]["tm"]
                mo_c = w_rec["colors"]["monomer"]
                aff_l = w_rec["labels"]["affinity"]
                tm_l = w_rec["labels"]["tm"]
                mo_l = w_rec["labels"]["monomer"]
                bx = wetlab_col_x
                parts.append(f'<rect x="{bx:.1f}" y="{y - 6.5:.1f}" width="36" height="13" rx="3" fill="{qc_c}" fill-opacity="0.16" stroke="{qc_c}" stroke-width="0.7"/>')
                parts.append(f'<text x="{bx + 18:.1f}" y="{y + 3.2:.1f}" text-anchor="middle" font-family="Arial, sans-serif" font-size="7.5" font-weight="700" fill="{qc_c}">{escape(w_rec["qc_status"][:4])}</text>')
                parts.append(f'<rect x="{bx + 42:.1f}" y="{y - 6.5:.1f}" width="54" height="13" rx="3" fill="{aff_c}" fill-opacity="0.16" stroke="{aff_c}" stroke-width="0.7"/>')
                parts.append(f'<text x="{bx + 69:.1f}" y="{y + 3.2:.1f}" text-anchor="middle" font-family="Arial, sans-serif" font-size="7.5" font-weight="700" fill="{aff_c}">{escape(aff_l)}</text>')
                parts.append(f'<rect x="{bx + 102:.1f}" y="{y - 6.5:.1f}" width="46" height="13" rx="3" fill="{tm_c}" fill-opacity="0.16" stroke="{tm_c}" stroke-width="0.7"/>')
                parts.append(f'<text x="{bx + 125:.1f}" y="{y + 3.2:.1f}" text-anchor="middle" font-family="Arial, sans-serif" font-size="7.5" font-weight="700" fill="{tm_c}">{escape(tm_l)}</text>')
                parts.append(f'<rect x="{bx + 154:.1f}" y="{y - 6.5:.1f}" width="42" height="13" rx="3" fill="{mo_c}" fill-opacity="0.16" stroke="{mo_c}" stroke-width="0.7"/>')
                parts.append(f'<text x="{bx + 175:.1f}" y="{y + 3.2:.1f}" text-anchor="middle" font-family="Arial, sans-serif" font-size="7.5" font-weight="700" fill="{mo_c}">{escape(mo_l)}</text>')
            return
        child_ys = [coords[id(c)][1] for c in node.children]
        parts.append(
            f'<line x1="{x:.1f}" y1="{min(child_ys):.1f}" x2="{x:.1f}" y2="{max(child_ys):.1f}" stroke="#4B4F58" stroke-width="1.35"/>'
        )
        for c in node.children:
            cdx, cy = coords[id(c)]
            cx = pad_l + cdx * scale_x
            parts.append(
                f'<line x1="{x:.1f}" y1="{cy:.1f}" x2="{cx:.1f}" y2="{cy:.1f}" stroke="#4B4F58" stroke-width="1.35"/>'
            )
            _draw(c)

    _draw(root)
    bar_val = round(max(0.02, max_depth * 0.25), 2)
    bar_px = bar_val * scale_x
    sy = h - 16
    parts.append(f'<line x1="{pad_l:.1f}" y1="{sy:.1f}" x2="{pad_l + bar_px:.1f}" y2="{sy:.1f}" stroke="#141518" stroke-width="1.8"/>')
    parts.append(
        f'<text x="{pad_l + bar_px * 0.5:.1f}" y="{sy - 5:.1f}" text-anchor="middle" font-family="Arial, sans-serif" font-size="8.5" fill="#4B4F58">'
        f"{bar_val:.2f} subs/site (Poisson)</text>"
    )
    parts.append("</svg>")
    return "\n".join(parts)
