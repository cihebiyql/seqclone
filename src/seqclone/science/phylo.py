"""Clean-room Vectorized Phylogenetic Tree Engine: Saitou-Nei NJ & UPGMA + Felsenstein Bootstrap + Publication Wet-Lab SVG.

Performance & scientific accuracy:
  - BLAS/NumPy vectorized Poisson-corrected pairwise distance matrix (`-ln(1 - p)`, ~100x faster than nested Python loops!)
  - Matrix-vectorized Saitou-Nei Neighbor-Joining (1987) and UPGMA
  - Deterministic Felsenstein (1985) column-resampling Bootstrap clade support (%) embedded in Newick & publication SVG
  - Aligned AssayLink wet-lab QC / KD / Tm / Monomer heatmap badges + publication color-scale legend in SVG
"""

from __future__ import annotations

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
    bootstrap_pct: int | None = None

    def to_newick(self) -> str:
        if not self.children:
            return f"{format_newick_label(self.name)}:{self.branch_length:.4f}"
        inner = ",".join(c.to_newick() for c in self.children)
        sup = f"{self.bootstrap_pct}" if self.bootstrap_pct is not None else ""
        return f"({inner}){sup}:{self.branch_length:.4f}"


def _records_to_matrix(records: list[dict[str, str]]) -> np.ndarray:
    n = len(records)
    aln_len = len(records[0]["sequence"])
    return np.frombuffer("".join(r["sequence"] for r in records).encode("ascii"), dtype=np.uint8).reshape(
        n, aln_len
    )


def _corrected_distance_matrix_from_mat(mat: np.ndarray) -> tuple[np.ndarray, int]:
    """BLAS-vectorized pairwise Poisson-corrected evolutionary distance `-ln(1 - p)` (handles '-' and '.' gaps)."""
    n = mat.shape[0]
    gap1, gap2 = ord("-"), ord(".")
    valid = ((mat != gap1) & (mat != gap2)).astype(np.float32)
    denom = valid @ valid.T  # (n, n) exact pairwise non-gap shared column counts

    matches = np.zeros((n, n), dtype=np.float32)
    for code in np.unique(mat):
        ic = int(code)
        if ic in (gap1, gap2):
            continue
        ind = (mat == code).astype(np.float32)
        matches += ind @ ind.T

    safe_denom = np.maximum(1.0, denom)
    p = np.minimum(0.95, np.maximum(0.0, denom - matches) / safe_denom)
    dist = np.where(denom > 0.0, -np.log(1.0 - p), 3.0).astype(np.float64)
    np.fill_diagonal(dist, 0.0)
    # Symmetrize floating-point rounding noise strictly
    dist = 0.5 * (dist + dist.T)
    no_overlap_pairs = int(np.sum(np.triu(denom == 0.0, k=1)))
    return dist, no_overlap_pairs


def _corrected_distance_matrix(records: list[dict[str, str]]) -> tuple[np.ndarray, int]:
    return _corrected_distance_matrix_from_mat(_records_to_matrix(records))


def _neighbor_joining(taxa_names: list[str], dmat: np.ndarray) -> PhyloNode:
    """Matrix-vectorized Saitou & Nei (1987) Neighbor-Joining algorithm (zero molecular clock assumption)."""
    n = len(taxa_names)
    active_nodes: list[PhyloNode] = [PhyloNode(name=name) for name in taxa_names]
    D = np.array(dmat, dtype=np.float64, copy=True)
    next_id = n

    while len(active_nodes) > 2:
        k = len(active_nodes)
        r = D.sum(axis=1)
        Q = (k - 2) * D - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        flat_idx = int(np.argmin(Q))
        u, v = divmod(flat_idx, k)
        if u > v:
            u, v = v, u

        duv = float(D[u, v])
        bu = max(0.0, 0.5 * duv + (float(r[u]) - float(r[v])) / (2.0 * (k - 2)))
        bv = max(0.0, duv - bu)

        nu = active_nodes[u]
        nv = active_nodes[v]
        nu.branch_length = bu
        nv.branch_length = bv
        parent = PhyloNode(name=f"node_{next_id}", branch_length=0.0, children=[nu, nv])
        next_id += 1

        # Compute new distances from merged node to all remaining nodes in 1 vectorized op
        new_d = np.maximum(0.0, 0.5 * (D[u, :] + D[v, :] - duv))
        # Replace row/col `u` with merged node, drop row/col `v`
        D[u, :] = new_d
        D[:, u] = new_d
        D[u, u] = 0.0
        D = np.delete(np.delete(D, v, axis=0), v, axis=1)
        active_nodes[u] = parent
        active_nodes.pop(v)

    if len(active_nodes) == 2:
        duv = max(0.0, float(D[0, 1]))
        active_nodes[0].branch_length = 0.5 * duv
        active_nodes[1].branch_length = 0.5 * duv
        return PhyloNode(name="root", branch_length=0.0, children=[active_nodes[0], active_nodes[1]])
    return active_nodes[0]


def _upgma(taxa_names: list[str], dmat: np.ndarray) -> PhyloNode:
    """Matrix-vectorized UPGMA ultrametric clustering."""
    n = len(taxa_names)
    active_nodes: list[PhyloNode] = [PhyloNode(name=name) for name in taxa_names]
    heights = np.zeros(n, dtype=np.float64)
    sizes = np.ones(n, dtype=np.float64)
    D = np.array(dmat, dtype=np.float64, copy=True)
    next_id = n

    while len(active_nodes) > 1:
        k = len(active_nodes)
        masked = D.copy()
        np.fill_diagonal(masked, np.inf)
        flat_idx = int(np.argmin(masked))
        a, b = divmod(flat_idx, k)
        if a > b:
            a, b = b, a

        best_d = float(D[a, b])
        new_h = 0.5 * best_d
        na, nb = active_nodes[a], active_nodes[b]
        na.branch_length = max(0.0, new_h - float(heights[a]))
        nb.branch_length = max(0.0, new_h - float(heights[b]))
        parent = PhyloNode(name=f"node_{next_id}", branch_length=0.0, children=[na, nb])
        next_id += 1

        sza, szb = float(sizes[a]), float(sizes[b])
        new_d = (D[a, :] * sza + D[b, :] * szb) / (sza + szb)
        D[a, :] = new_d
        D[:, a] = new_d
        D[a, a] = 0.0
        D = np.delete(np.delete(D, b, axis=0), b, axis=1)
        active_nodes[a] = parent
        active_nodes.pop(b)
        heights[a] = new_h
        heights = np.delete(heights, b)
        sizes[a] = sza + szb
        sizes = np.delete(sizes, b)

    return active_nodes[0]


def _collect_splits(root: PhyloNode, all_leaves: frozenset[str]) -> list[tuple[PhyloNode, frozenset[str]]]:
    """Map every non-root internal node to its canonical unrooted bipartition split (smaller side of leaf set)."""
    node_splits: list[tuple[PhyloNode, frozenset[str]]] = []
    total_n = len(all_leaves)

    def _dfs(node: PhyloNode) -> frozenset[str]:
        if not node.children:
            return frozenset((node.name,))
        leaves: set[str] = set()
        for c in node.children:
            leaves.update(_dfs(c))
        fs = frozenset(leaves)
        if node is not root and 1 < len(fs) < total_n - 1:
            comp = all_leaves - fs
            canon = fs if (len(fs) < len(comp) or (len(fs) == len(comp) and min(fs) < min(comp))) else comp
            node_splits.append((node, canon))
        return fs

    _dfs(root)
    return node_splits


def _annotate_bootstrap(
    root: PhyloNode,
    taxa_names: list[str],
    mat: np.ndarray,
    method: Literal["nj", "upgma"],
    replicates: int,
    seed: int,
) -> dict[str, Any]:
    """Run Felsenstein (1985) column-resampling bootstrap and annotate internal clade support (%) on `root`."""
    all_leaves = frozenset(taxa_names)
    ref_splits = _collect_splits(root, all_leaves)
    if not ref_splits or replicates <= 0:
        return {"replicates": 0, "mean_support_pct": None}

    counts: dict[frozenset[str], int] = {sp: 0 for _, sp in ref_splits}
    rng = np.random.default_rng(seed)
    aln_len = mat.shape[1]

    for _ in range(replicates):
        cols = rng.integers(0, aln_len, size=aln_len)
        b_dmat, _ = _corrected_distance_matrix_from_mat(mat[:, cols])
        b_root = _neighbor_joining(taxa_names, b_dmat) if method == "nj" else _upgma(taxa_names, b_dmat)
        b_splits = {sp for _, sp in _collect_splits(b_root, all_leaves)}
        for sp in counts:
            if sp in b_splits:
                counts[sp] += 1

    supports: list[int] = []
    for node, sp in ref_splits:
        pct = int(round(100.0 * counts[sp] / float(replicates)))
        node.bootstrap_pct = pct
        supports.append(pct)

    return {
        "replicates": replicates,
        "seed": seed,
        "internal_clades_scored": len(supports),
        "mean_support_pct": round(sum(supports) / float(len(supports)), 1) if supports else None,
        "high_support_clades_ge70": sum(1 for s in supports if s >= 70),
    }


def build_upgma_tree(
    msa_text: str,
    max_taxa: int = 80,
    method: Literal["nj", "upgma"] = "nj",
    wetlab_by_taxon: dict[str, dict[str, Any]] | None = None,
    bootstrap_replicates: int = 0,
    bootstrap_seed: int = 42,
) -> dict[str, Any]:
    """Build a vectorized Poisson-corrected NJ (default) or UPGMA phylogram + optional Bootstrap + Newick + SVG."""
    if method not in _VALID_METHODS:
        raise ValueError(f"Unsupported phylogenetic method '{method}'. Supported: {sorted(_VALID_METHODS)}")
    if isinstance(max_taxa, bool) or not isinstance(max_taxa, int) or max_taxa < 2 or max_taxa > 200:
        raise ValueError(f"max_taxa must be an integer between 2 and 200, got {max_taxa!r}.")
    if (
        isinstance(bootstrap_replicates, bool)
        or not isinstance(bootstrap_replicates, int)
        or bootstrap_replicates < 0
        or bootstrap_replicates > 200
    ):
        raise ValueError(f"bootstrap_replicates must be an integer in [0, 200], got {bootstrap_replicates!r}.")

    parsed = parse_msa_text(msa_text)
    all_records = parsed["records"]
    truncated = len(all_records) > max_taxa
    records = all_records[:max_taxa]
    n = len(records)
    if n < 2:
        raise ValueError("Phylogenetic tree requires at least 2 aligned sequences.")

    taxa_names = [r["id"] for r in records]
    mat = _records_to_matrix(records)
    dmat, no_overlap_pairs = _corrected_distance_matrix_from_mat(mat)
    if method == "nj":
        root = _neighbor_joining(taxa_names, dmat)
        algo_label = "Neighbor-Joining (Poisson)"
    else:
        root = _upgma(taxa_names, dmat)
        algo_label = "UPGMA (Poisson)"

    if bootstrap_replicates > 0 and n < 4:
        raise ValueError(
            f"Bootstrap resampling requires at least 4 taxa to form non-trivial bipartition splits (got {n} taxa). "
            "Pass bootstrap_replicates=0 for 2-3 taxa trees."
        )

    boot_summary = (
        _annotate_bootstrap(root, taxa_names, mat, method, bootstrap_replicates, bootstrap_seed)
        if bootstrap_replicates > 0
        else {"replicates": 0, "mean_support_pct": None}
    )

    n_boot_done = int(boot_summary.get("replicates") or 0)
    boot_suffix = f" · {bootstrap_replicates}x Bootstrap" if n_boot_done > 0 else ""
    newick = root.to_newick() + ";"
    svg = render_phylo_svg(
        root,
        leaf_count=n,
        title=f"{algo_label} ({n}/{len(all_records)} taxa{boot_suffix})",
        wetlab_by_taxon=wetlab_by_taxon,
    )
    return {
        "method": algo_label,
        "taxa_count": n,
        "original_taxa_count": len(all_records),
        "truncated": truncated,
        "no_overlap_pairs": no_overlap_pairs,
        "no_overlap_policy": "saturated_distance_3.0_subs_per_site",
        "bootstrap": boot_summary,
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
    row_h = 22.0
    pad_l = 24.0
    pad_r = 190.0 + (244.0 if has_wetlab else 0.0)
    pad_t = 44.0 if has_wetlab else 34.0
    pad_b = 54.0 if has_wetlab else 36.0
    plot_w = 390.0 if has_wetlab else 420.0
    wetlab_col_x = (pad_l + plot_w + 178.0) if has_wetlab else None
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
        '<g id="layer-phylo-header">',
        f'<text x="16" y="20" font-family="Arial, Helvetica, sans-serif" font-size="13" font-weight="700" fill="#141518">{escape(title)}</text>',
    ]
    if has_wetlab and wetlab_col_x is not None:
        bx = wetlab_col_x
        parts.extend(
            [
                f'<text x="{bx + 18:.1f}" y="35" text-anchor="middle" font-family="Arial, sans-serif" font-size="8" font-weight="700" fill="#767A86">QC</text>',
                f'<text x="{bx + 80:.1f}" y="35" text-anchor="middle" font-family="Arial, sans-serif" font-size="8" font-weight="700" fill="#767A86">Affinity</text>',
                f'<text x="{bx + 147:.1f}" y="35" text-anchor="middle" font-family="Arial, sans-serif" font-size="8" font-weight="700" fill="#767A86">Tm</text>',
                f'<text x="{bx + 198:.1f}" y="35" text-anchor="middle" font-family="Arial, sans-serif" font-size="8" font-weight="700" fill="#767A86">Monomer</text>',
                f'<line x1="{bx:.1f}" y1="39" x2="{bx + 220:.1f}" y2="39" stroke="#E2E4E9" stroke-width="0.8"/>',
            ]
        )
    parts.append("</g>")
    parts.append('<g id="layer-phylo-tree">')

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
                qc_c = w_rec["colors"]["qc"]
                aff_c = w_rec["colors"]["affinity"]
                tm_c = w_rec["colors"]["tm"]
                mo_c = w_rec["colors"]["monomer"]
                aff_l = w_rec["labels"]["affinity"]
                tm_l = w_rec["labels"]["tm"]
                mo_l = w_rec["labels"]["monomer"]
                aff_style = (w_rec.get("styles") or {}).get("affinity", "solid")
                aff_dash = ' stroke-dasharray="2.5,1.5"' if aff_style == "censored_dashed" else ""
                qc_txt = {"UNRECOGNIZED": "UNK", "UNMEASURED": "N/A"}.get(w_rec["qc_status"], w_rec["qc_status"][:4])
                bx = wetlab_col_x
                parts.append(f'<rect x="{bx:.1f}" y="{y - 6.5:.1f}" width="36" height="13" rx="3" fill="{qc_c}" fill-opacity="0.16" stroke="{qc_c}" stroke-width="0.7"/>')
                parts.append(f'<text x="{bx + 18:.1f}" y="{y + 3.2:.1f}" text-anchor="middle" font-family="Arial, sans-serif" font-size="7.5" font-weight="700" fill="{qc_c}">{escape(qc_txt)}</text>')
                parts.append(f'<rect x="{bx + 42:.1f}" y="{y - 6.5:.1f}" width="76" height="13" rx="3" fill="{aff_c}" fill-opacity="0.16" stroke="{aff_c}" stroke-width="0.8"{aff_dash}/>')
                parts.append(f'<text x="{bx + 80:.1f}" y="{y + 3.2:.1f}" text-anchor="middle" font-family="Arial, sans-serif" font-size="7.2" font-weight="700" fill="{aff_c}">{escape(aff_l)}</text>')
                parts.append(f'<rect x="{bx + 124:.1f}" y="{y - 6.5:.1f}" width="46" height="13" rx="3" fill="{tm_c}" fill-opacity="0.16" stroke="{tm_c}" stroke-width="0.7"/>')
                parts.append(f'<text x="{bx + 147:.1f}" y="{y + 3.2:.1f}" text-anchor="middle" font-family="Arial, sans-serif" font-size="7.5" font-weight="700" fill="{tm_c}">{escape(tm_l)}</text>')
                parts.append(f'<rect x="{bx + 176:.1f}" y="{y - 6.5:.1f}" width="44" height="13" rx="3" fill="{mo_c}" fill-opacity="0.16" stroke="{mo_c}" stroke-width="0.7"/>')
                parts.append(f'<text x="{bx + 198:.1f}" y="{y + 3.2:.1f}" text-anchor="middle" font-family="Arial, sans-serif" font-size="7.5" font-weight="700" fill="{mo_c}">{escape(mo_l)}</text>')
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
        # Render crisp Bootstrap support % pill right on the internal branch fork without overlapping horizontal lines
        if node.bootstrap_pct is not None:
            b_col = "#0B7A56" if node.bootstrap_pct >= 70 else "#767A86"
            bx_lbl = max(pad_l + 6.0, x - 4.0)
            parts.append(
                f'<text x="{bx_lbl:.1f}" y="{y - 4.5:.1f}" text-anchor="end" '
                f'font-family="Arial, sans-serif" font-size="7.5" font-weight="700" fill="{b_col}">{node.bootstrap_pct}%</text>'
            )

    _draw(root)
    parts.append("</g>")

    # Scale bar + Wet-Lab Legend footer
    parts.append('<g id="layer-phylo-legend">')
    bar_val = round(max(0.02, max_depth * 0.25), 2)
    bar_px = bar_val * scale_x
    sy = h - (32 if has_wetlab else 16)
    parts.append(f'<line x1="{pad_l:.1f}" y1="{sy:.1f}" x2="{pad_l + bar_px:.1f}" y2="{sy:.1f}" stroke="#141518" stroke-width="1.8"/>')
    parts.append(
        f'<text x="{pad_l + bar_px * 0.5:.1f}" y="{sy - 5:.1f}" text-anchor="middle" font-family="Arial, sans-serif" font-size="8.5" fill="#4B4F58">'
        f"{bar_val:.2f} subs/site (Poisson)</text>"
    )
    if has_wetlab:
        ly = h - 10
        legend_items = [
            ("#047857", "KD ≤1 nM", False),
            ("#0B7A56", "≤10 nM / PASS / Mono ≥95%", False),
            ("#0B6BCB", "Tm ≥70 °C", False),
            ("#4F46E5", "IC50/EC50", False),
            ("#D97706", "WARN / Mod.", False),
            ("#C21E43", "FAIL / Weak", False),
            ("#78716C", "Dashed = Censored", True),
        ]
        lx = 16.0
        for col, lbl, is_dashed in legend_items:
            if is_dashed:
                parts.append(
                    f'<rect x="{lx:.1f}" y="{ly - 8:.1f}" width="8" height="8" rx="2" fill="{col}" fill-opacity="0.2" '
                    f'stroke="{col}" stroke-width="0.9" stroke-dasharray="2,1"/>'
                )
            else:
                parts.append(f'<rect x="{lx:.1f}" y="{ly - 8:.1f}" width="8" height="8" rx="2" fill="{col}"/>')
            parts.append(f'<text x="{lx + 11:.1f}" y="{ly - 1:.1f}" font-family="Arial, sans-serif" font-size="7.8" fill="#4B4F58">{escape(lbl)}</text>')
            lx += 11.0 + len(lbl) * 4.7 + 10.0
    parts.append("</g>")
    parts.append("</svg>")
    return "\n".join(parts)
