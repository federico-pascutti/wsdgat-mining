"""One SVG per sub-clade: a figure that shows who sits next to whom.

These figures are **informative only**. They carry no branch support, and
nothing is claimed from the shape they show: the global tree they are cut out
of is an approximate-likelihood tree over thousands of homologues, and the
prediction this project is building rests on the residue table, not on the
phylogeny. Petronikolou 2018 makes the reason concrete: A144F alone shifts the
product profile 6.5-fold, so a distance that averages over 450 positions
cannot resolve a signal that lives in a handful of them.

What each figure is for is reading a clade next to its residues. Every leaf
carries its provenance tag and what it has at the literature positions, so the
question "are the sequences near a characterized enzyme the ones that share
its pocket?" can be looked at directly.

Support is deliberately not drawn, even though FastTree writes a value on
every internal node. Quoting it would be quoting the global tree. If one of
these clades is ever published as a figure, IQ-TREE is run on that clade at
that moment, and the support belongs to it alone.

SVG is written here by hand because `src/wsdgat` carries no dependencies and
the alternative is an R or ETE toolchain for what is a few hundred lines
segments and some text. This is drawing, not analysis: no number in the figure
is computed here that is not also in the TSVs.
"""
from __future__ import annotations

from .clades import Node

# Layout only. No number below changes a value in any table; they set how
# wide a column is and how tall a row is. The one number that does decide
# something — how many leaves are still legible on a page, and so which
# clades get drawn at all — is a CLI argument of `wsdgat clades` and has a row
# in data/parameters.csv.
ROW = 16          # px per leaf
TREE_WIDTH = 240  # px for the branches
LEFT = 10
LABEL_GAP = 12
CHAR = 6.2        # px per character of the monospace label font
CELL = 15         # px per annotation column
TOP = 140         # px of title and of the rotated annotation header
FONT = 11


NOT_DRAWN = "NOT DRAWN"


def _esc(text: str) -> str:
    return (text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
            .replace('"', "&quot;"))


def _leaf_order(node: Node) -> list[Node]:
    out: list[Node] = []

    def walk(n: Node) -> None:
        if n.is_leaf:
            out.append(n)
            return
        for c in n.children:
            walk(c)

    walk(node)
    return out


def _depths(node: Node) -> dict[int, float]:
    """Cumulative branch length from the clade root, by node identity."""
    out = {id(node): 0.0}
    stack = [node]
    while stack:
        n = stack.pop()
        for c in n.children:
            out[id(c)] = out[id(n)] + (c.length if c.length else 0.0)
            stack.append(c)
    return out


def clade_svg(node: Node, title: str, *, labels: dict[str, str] | None = None,
              annotations: dict[str, dict[str, str]] | None = None,
              positions: list[str] | None = None,
              highlight: str | None = None,
              subtitle: str = "") -> str:
    """Draw one clade. `node` is the subtree; no minimum size.

    `labels` maps a leaf name to the text to print for it (accession and
    provenance tag). `annotations` maps a leaf name to {position label ->
    residue}, and `positions` fixes the column order. `highlight` is the leaf
    of the characterized enzyme the clade was walked from: its row is marked,
    and a residue that differs from its residue is shaded, which is the
    comparison the figure exists for.
    """
    labels = labels or {}
    annotations = annotations or {}
    positions = positions or []
    leaves = _leaf_order(node)
    depth = _depths(node)
    span = max(depth.values()) or 1.0

    def x_of(n: Node) -> float:
        return LEFT + depth[id(n)] / span * TREE_WIDTH

    y: dict[int, float] = {}
    for i, lf in enumerate(leaves):
        y[id(lf)] = TOP + i * ROW + ROW / 2

    def y_of(n: Node) -> float:
        if id(n) not in y:
            y[id(n)] = sum(y_of(c) for c in n.children) / len(n.children)
        return y[id(n)]

    y_of(node)

    label_width = max((len(labels.get(lf.name, lf.name)) for lf in leaves), default=10)
    ann_x = LEFT + TREE_WIDTH + LABEL_GAP + label_width * CHAR + 10
    width = ann_x + max(len(positions), 0) * CELL + 20
    height = TOP + len(leaves) * ROW + 24

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0f}" '
        f'height="{height:.0f}" viewBox="0 0 {width:.0f} {height:.0f}" '
        f'font-family="DejaVu Sans Mono, monospace" font-size="{FONT}">',
        f'<rect width="{width:.0f}" height="{height:.0f}" fill="white"/>',
        f'<text x="{LEFT}" y="20" font-size="13" font-weight="bold">{_esc(title)}</text>',
        f'<text x="{LEFT}" y="36" fill="#555">{_esc(subtitle)}</text>',
        f'<text x="{LEFT}" y="52" fill="#a00">informative only: no branch support, '
        f'no sisterhood claimed. Residues come from the alignment, not the tree.</text>',
    ]

    # branches
    def draw(n: Node) -> None:
        if n.is_leaf:
            return
        ys = [y_of(c) for c in n.children]
        parts.append(f'<line x1="{x_of(n):.1f}" y1="{min(ys):.1f}" '
                     f'x2="{x_of(n):.1f}" y2="{max(ys):.1f}" stroke="#333"/>')
        for c in n.children:
            parts.append(f'<line x1="{x_of(n):.1f}" y1="{y_of(c):.1f}" '
                         f'x2="{x_of(c):.1f}" y2="{y_of(c):.1f}" stroke="#333"/>')
            draw(c)

    draw(node)

    # annotation header: the position labels, rotated so the columns stay narrow
    for j, p in enumerate(positions):
        cx = ann_x + j * CELL + CELL / 2
        parts.append(f'<text x="{cx:.1f}" y="{TOP - 6}" fill="#333" '
                     f'transform="rotate(-90 {cx:.1f} {TOP - 6})" '
                     f'text-anchor="start">{_esc(p)}</text>')

    ref_residues = annotations.get(highlight or "", {})
    for lf in leaves:
        row_y = y_of(lf)
        if lf.name == highlight:
            parts.append(f'<rect x="{LEFT + TREE_WIDTH + 4:.1f}" y="{row_y - ROW / 2:.1f}" '
                         f'width="{width - LEFT - TREE_WIDTH - 24:.0f}" height="{ROW}" '
                         f'fill="#fff3cd"/>')
        text = labels.get(lf.name, lf.name)
        weight = ' font-weight="bold"' if lf.name == highlight else ""
        parts.append(f'<text x="{LEFT + TREE_WIDTH + LABEL_GAP:.1f}" y="{row_y + 4:.1f}"'
                     f'{weight}>{_esc(text)}</text>')
        obs = annotations.get(lf.name, {})
        for j, p in enumerate(positions):
            aa = obs.get(p, "")
            if not aa:
                continue
            cx = ann_x + j * CELL
            if ref_residues and aa != ref_residues.get(p):
                parts.append(f'<rect x="{cx:.1f}" y="{row_y - ROW / 2 + 1:.1f}" '
                             f'width="{CELL - 1}" height="{ROW - 2}" fill="#e3e3e3"/>')
            parts.append(f'<text x="{cx + CELL / 2:.1f}" y="{row_y + 4:.1f}" '
                         f'text-anchor="middle">{_esc(aa)}</text>')

    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def not_drawn_svg(title: str, subtitle: str, n_leaves: int, limit: int) -> str:
    """A placeholder for a clade too large to draw, which says so on its face.

    The alternative considered was drawing the clade anyway with only the
    first `limit` leaves. That was rejected: a subtree drawn from part of its
    leaves is a different topology, and a figure that misreports a shape is
    worse than a figure that is missing. So nothing is truncated — what is
    produced is a card in the clade's place, carrying its size and where its
    numbers are. Browsing figures/ therefore cannot leave the impression that
    the drawn clades are all of them.
    """
    width, height = 520, 150
    return "\n".join([
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
        f'height="{height}" viewBox="0 0 {width} {height}" '
        f'font-family="DejaVu Sans Mono, monospace" font-size="{FONT}">',
        f'<rect width="{width}" height="{height}" fill="white" '
        f'stroke="#a00" stroke-dasharray="6 4"/>',
        f'<text x="{LEFT}" y="24" font-size="13" font-weight="bold">'
        f'{_esc(title)}</text>',
        f'<text x="{LEFT}" y="42" fill="#555">{_esc(subtitle)}</text>',
        f'<text x="{LEFT}" y="70" fill="#a00" font-weight="bold">{NOT_DRAWN}: '
        f'{n_leaves} leaves, over the legibility limit of {limit}.</text>',
        f'<text x="{LEFT}" y="90" fill="#333">No part of this clade is shown. '
        f'It is not a truncated figure;</text>',
        f'<text x="{LEFT}" y="106" fill="#333">drawing some of its leaves '
        f'would draw a different topology.</text>',
        f'<text x="{LEFT}" y="128" fill="#333">The clade is analysed like any '
        f'other: see 10_clade_levels.tsv,</text>',
        f'<text x="{LEFT}" y="144" fill="#333">11_clade_conservation.tsv and '
        f'09_key_residues.tsv.</text>',
        "</svg>",
    ]) + "\n"
