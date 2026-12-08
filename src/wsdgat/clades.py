"""Nested clades around each characterized enzyme.

The tree over all representatives is an analytic object, not a figure. What it
is asked for here is one number per characterized enzyme: the phylogenetic
radius at which it meets another enzyme of known function.

The procedure has no size threshold, on purpose. Walking up from a leaf, level
1 is the smallest clade that contains it, level 2 the smallest that contains
that one, and so on. If level 1 holds four leaves, it holds four and is
reported as four; a minimum size would be a parameter chosen to make the
output look substantial, and it would decide the answer.

The walk stops when a clade absorbs a second characterized enzyme. That level,
and which enzyme was met, is the result. The only other reason to stop is the
root, or a compute budget — and a budget is a limitation of the run, recorded
as such, never as a biological criterion.

No branch support is claimed here. Support comes from running IQ-TREE on one
clade (see pipeline.sh), per clade, with the number of leaves it covers.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field

STOP_MET = "met another characterized enzyme"
STOP_ROOT = "reached the root"
STOP_BUDGET = "stopped by the level budget of this run, not by biology"


# ----------------------------------------------------------------- newick ---
@dataclass
class Node:
    name: str = ""
    length: float | None = None
    children: list["Node"] = field(default_factory=list)
    parent: "Node | None" = None

    @property
    def is_leaf(self) -> bool:
        return not self.children

    def leaves(self) -> list[str]:
        if self.is_leaf:
            return [self.name] if self.name else []
        out: list[str] = []
        stack = [self]
        while stack:
            n = stack.pop()
            if n.is_leaf:
                if n.name:
                    out.append(n.name)
            else:
                stack.extend(n.children)
        return out


def parse_newick(text: str) -> Node:
    """Parse one Newick tree. Branch lengths and internal labels are kept.

    Written here rather than taken from a library because `src/wsdgat` carries
    no dependencies; it is ~40 lines and the format is fixed.
    """
    s = text.strip()
    if ";" in s:
        s = s[:s.index(";")]
    if not s:
        raise ValueError("empty Newick string")
    pos = 0

    def label(node: Node) -> None:
        nonlocal pos
        start = pos
        while pos < len(s) and s[pos] not in "(),:;":
            pos += 1
        node.name = s[start:pos].strip().strip("'\"")
        if pos < len(s) and s[pos] == ":":
            pos += 1
            start = pos
            while pos < len(s) and s[pos] not in "(),;":
                pos += 1
            try:
                node.length = float(s[start:pos])
            except ValueError:
                node.length = None

    def node() -> Node:
        nonlocal pos
        n = Node()
        if pos < len(s) and s[pos] == "(":
            pos += 1
            while True:
                child = node()
                child.parent = n
                n.children.append(child)
                if pos < len(s) and s[pos] == ",":
                    pos += 1
                    continue
                if pos < len(s) and s[pos] == ")":
                    pos += 1
                break
        label(n)
        return n

    root = node()
    if not root.children and not root.name:
        raise ValueError("could not parse a tree from this text")
    return root


def read_tree(path) -> Node:
    with open(path) as fh:
        return parse_newick(fh.read())


def leaf_index(root: Node) -> dict[str, Node]:
    out: dict[str, Node] = {}
    stack = [root]
    while stack:
        n = stack.pop()
        if n.is_leaf:
            if n.name:
                out[n.name] = n
        else:
            stack.extend(n.children)
    return out


# ------------------------------------------------------------------ clades ---
@dataclass
class Level:
    """One nested clade around one characterized enzyme."""

    enzyme_id: str
    leaf: str                       # the accession the walk started from
    level: int                      # 1 is the smallest clade containing it
    leaves: list[str]
    characterized: dict[str, str]   # enzyme_id -> accession, inside this clade
    stop_reason: str = ""           # set on the last level only
    #: The subtree itself, for drawing it. Not compared and not printed: the
    #: nodes carry parent links, so a repr would walk the whole tree.
    node: "Node | None" = field(default=None, repr=False, compare=False)

    @property
    def n_leaves(self) -> int:
        return len(self.leaves)

    @property
    def n_characterized(self) -> int:
        return len(self.characterized)

    @property
    def met(self) -> list[str]:
        """Characterized enzymes in this clade other than the one walked from."""
        return sorted(e for e in self.characterized if e != self.enzyme_id)


def nested_clades(root: Node, leaf: str, enzyme_of: dict[str, str], *,
                  enzyme_id: str | None = None,
                  max_levels: int | None = None) -> list[Level]:
    """Walk up from `leaf`, stopping when a second characterized enzyme appears.

    `enzyme_of` maps accession -> enzyme_id, so that two accessions of the same
    protein do not count as a meeting. `max_levels` is a compute budget: when
    it stops the walk, the last level says so.
    """
    index = leaf_index(root)
    if leaf not in index:
        raise ValueError(f"{leaf} is not a leaf of this tree")
    eid = enzyme_id or enzyme_of.get(leaf, leaf)

    out: list[Level] = []
    node = index[leaf].parent
    level = 0
    while node is not None:
        level += 1
        names = node.leaves()
        found: dict[str, str] = {}
        for n in names:
            if n in enzyme_of:
                found.setdefault(enzyme_of[n], n)
        lv = Level(eid, leaf, level, names, found, node=node)
        out.append(lv)
        if lv.met:
            lv.stop_reason = STOP_MET
            return out
        if node.parent is None:
            lv.stop_reason = STOP_ROOT
            return out
        if max_levels is not None and level >= max_levels:
            lv.stop_reason = STOP_BUDGET
            return out
        node = node.parent
    return out


# ------------------------------------------------------------ conservation ---
@dataclass
class Conservation:
    """What a set of leaves has at one alignment column."""

    column: int
    residues: Counter
    n: int

    @property
    def without_data(self) -> int:
        """Leaves the alignment is silent about here. Not leaves without a
        residue at this site: a gap is not an absence (see mapping.py)."""
        return self.residues.get("-", 0)

    @property
    def fraction_without_data(self) -> float:
        return self.without_data / self.n if self.n else 0.0

    @property
    def majority(self) -> tuple[str, float]:
        """Most common non-gap residue and its fraction of the non-gap ones."""
        non_gap = Counter({a: c for a, c in self.residues.items() if a != "-"})
        total = sum(non_gap.values())
        if not total:
            return "-", 0.0
        aa, c = non_gap.most_common(1)[0]
        return aa, c / total

    def text(self) -> str:
        return ";".join(f"{a}:{c}" for a, c in self.residues.most_common())


def conservation(alignment: dict[str, str], leaves: list[str], column: int) -> Conservation:
    """Residue counts at one 0-based alignment column, over the leaves present."""
    res = Counter(alignment[a][column] for a in leaves
                  if a in alignment and column < len(alignment[a]))
    return Conservation(column, res, sum(res.values()))


# --------------------------------------------------------------- support ---
def support_values(root: Node) -> list[float]:
    """Branch support read off internal node labels, as IQ-TREE writes them.

    Only internal nodes with two or more descendant leaves carry support, and
    the root carries none.
    """
    out: list[float] = []
    stack = [root]
    while stack:
        n = stack.pop()
        stack.extend(n.children)
        if n.is_leaf or n.parent is None or not n.name:
            continue
        try:
            out.append(float(n.name))
        except ValueError:
            continue
    return out


def median(values: list[float]) -> float | None:
    if not values:
        return None
    s = sorted(values)
    mid = len(s) // 2
    return s[mid] if len(s) % 2 else (s[mid - 1] + s[mid]) / 2
