"""Epitope grouping, ported from R/indexGroups.R.

Modes:
- ``"any"`` (default): inclusive groups; members align to at least one
  other member (connected components of the alignment graph).
- ``"all"``: exclusive groups; all members align to all other members
  (greedy clique subdivision, as in R).
- ``"any-old"``: legacy R implementation of ``"any"``; same components,
  accepted for compatibility.

Deviation: the R ``"any"`` implementation finds groups containing a
member with ``grep(x, groups, fixed=TRUE)`` -- a substring search, so an
epitope id that is a substring of another id can false-match and merge
unrelated groups. This port uses exact membership (see CHANGELOG.md).
"""

from __future__ import annotations

from .blast import Alignment
from .fasta import Peptide, unmerge_fasta_duplicates

GroupRow = dict  # {"ID": str, "Seq": str, "Group": int}


def _alignment_pairs(
    blast: list[Alignment], epitope_ids: set[str], aln_size: int
) -> list[tuple[str, str]]:
    pairs: list[tuple[str, str]] = []
    seen: set[tuple[str, str]] = set()
    for r in blast:
        if (r.qEnd - r.qStart) < aln_size - 1:
            continue
        if (r.sEnd - r.sStart) < aln_size - 1:
            continue
        q = f"{r.qID}.{r.qStart}.{r.qEnd}"
        s = f"{r.sID}.{r.sStart}.{r.sEnd}"
        if q in epitope_ids and s in epitope_ids and (q, s) not in seen:
            seen.add((q, s))
            pairs.append((q, s))
    return pairs


def _groups_any(
    epitopes: list[Peptide], pairs: list[tuple[str, str]]
) -> list[list[str]]:
    neighbors: dict[str, list[str]] = {}
    for q, s in pairs:
        neighbors.setdefault(q, []).append(s)

    groups: list[list[str]] = []
    for name, _ in epitopes:
        current_plus = sorted({name, *neighbors.get(name, [])})
        aligning = [
            i for i, g in enumerate(groups)
            if any(member in g for member in current_plus)
        ]
        if aligning:
            merged = sorted(
                set(current_plus).union(*(groups[i] for i in aligning))
            )
            groups = [g for i, g in enumerate(groups) if i not in aligning]
            groups.append(merged)
        else:
            groups.append(current_plus)
    # Longest groups first; stable for equal lengths (creation order),
    # matching R's order(-len).
    return sorted(groups, key=lambda g: -len(g))


def _groups_all(
    epitopes: list[Peptide], pairs: list[tuple[str, str]]
) -> list[list[str]]:
    ids = [name for name, _ in epitopes]
    aligns: dict[str, set[str]] = {i: {i} for i in ids}
    for q, s in pairs:
        aligns[q].add(s)

    def is_clique(members: list[str]) -> bool:
        return all(b in aligns[a] for a in members for b in members)

    aln: list[list[str]] = []
    for name in ids:
        g1 = [m for m in ids if m in aligns[name]]
        if not is_clique(g1):
            for member in g1:
                g2 = [member]
                for cand in g1:
                    trial = sorted(set(g2) | {cand}, key=g1.index)
                    if is_clique(trial):
                        g2 = trial
                aln.append([m for m in g1 if m in g2])
        else:
            aln.append(g1)

    unique = list(dict.fromkeys(tuple(g) for g in aln))
    groups = sorted((list(g) for g in unique), key=lambda g: -len(g))
    kept: list[list[str]] = []
    for i, g in enumerate(groups):
        if any(set(g) <= set(other) for j, other in enumerate(groups) if j < i):
            continue
        kept.append(g)
    return kept


def index_groups(
    blast: list[Alignment],
    fasta: list[Peptide],
    mode: str = "any",
    aln_size: int = 7,
) -> list[GroupRow]:
    """Port of indexGroups(). Returns rows {ID, Seq, Group} for epitopes
    in groups of at least two members, in epitope (fasta) order.
    Group numbers run 1..N, largest group first."""
    epitopes = unmerge_fasta_duplicates(fasta)
    pairs = _alignment_pairs(blast, {n for n, _ in epitopes}, aln_size)

    if mode in ("any", "any-old"):
        groups = _groups_any(epitopes, pairs)
    elif mode == "all":
        groups = _groups_all(epitopes, pairs)
    else:
        raise ValueError(f"unknown grouping mode: {mode!r}")

    group_of: dict[str, int] = {}
    for i, group in enumerate(groups, start=1):
        for member in group:
            group_of[member] = i

    sizes: dict[int, int] = {}
    for name, _ in epitopes:
        if name in group_of:
            sizes[group_of[name]] = sizes.get(group_of[name], 0) + 1

    return [
        {"ID": name, "Seq": seq, "Group": group_of[name]}
        for name, seq in epitopes
        if name in group_of and sizes[group_of[name]] > 1
    ]
