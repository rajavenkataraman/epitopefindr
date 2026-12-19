"""Phase 2: MSA consensus sequences and sequence-logo figures.

Python replacement for R ``groupMSA()`` (which chained Biostrings +
``msa``/ClustalW + ``msaPrettyPrint`` LaTeX + pdflatex + pdftk/pdfuniter).
This module is dependency-free for alignment/consensus (matplotlib is
imported lazily, only for logo figures) and writes PNG logos directly.

Alignment: deterministic progressive alignment. A k-mer Jaccard guide
tree (UPGMA-style nearest merging) orders profile-profile
Needleman-Wunsch alignments with affine gaps and a simple
identity/conservative-substitution score. That is adequate for the
short, similar epitope fragments epitopefindr groups; it is *not* a
ClustalW/MAFFT replacement for long divergent sequences, and consensus
strings will differ in detail from ``msa::msaConsensusSequence``.

Consensus semantics (documented, not claimed R-identical):

- ``"upperlower"`` (R ``consensus.type`` of the same name, thresholds
  ``consensus.thresh=c(upper, lower)`` in percent, default ``(100, 49)``):
  the modal residue is uppercase when its frequency among non-gap
  residues is >= upper %, lowercase when >= lower %, else ``-``.
  Columns that are majority-gap are ``-``.
- ``"majority"`` (alias ``"Biostrings"``, the R default type): modal
  residue uppercase when it holds > 50% of non-gap residues, else
  ``X``; majority-gap columns are ``-``. Ties for modal residue break
  by first occurrence in row order (deterministic).

Upstream TODO bugs fixed here: peptides with NA/None group are skipped
and counted instead of breaking ``groupMSA``, and groups above the
130-sequence R pretty-print cap are aligned in full (no silent trim).
"""

from __future__ import annotations

import math
import os
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

AA20 = "ACDEFGHIKLMNPQRSTVWY"
_CONSERVATIVE = [set(s) for s in ("DE", "KRH", "ST", "ILMV", "FYW", "NQ", "AG")]
AA_COLORS = {}
for _aas, _col in [
    ("DE", "#c0392b"),          # acidic
    ("KRH", "#2471a3"),         # basic
    ("STNQ", "#1e8449"),        # polar
    ("AVILMFWY", "#2c3e50"),    # hydrophobic
    ("CGP", "#b7950b"),         # special
]:
    for _a in _aas:
        AA_COLORS[_a] = _col


def _sub_score(a: str, b: str) -> float:
    if a == b:
        return 2.0
    if any(a in g and b in g for g in _CONSERVATIVE):
        return 0.5
    return -1.0


# ---------------------------------------------------------------- alignment
def _profile(columns: list[str]) -> list[Counter]:
    """Aligned rows -> per-column residue counters (gaps excluded)."""
    if not columns:
        return []
    return [Counter(c for c in col if c != "-") for col in zip(*columns)]


def _column_score(ca: Counter, cb: Counter) -> float:
    na, nb = sum(ca.values()), sum(cb.values())
    if not na or not nb:
        return -1.0
    return sum(
        _sub_score(a, b) * xa * xb for a, xa in ca.items() for b, xb in cb.items()
    ) / (na * nb)


def _align_profiles(rows_a: list[str], rows_b: list[str],
                    gap_open: float = -3.0, gap_extend: float = -0.5) -> list[str]:
    """Profile-profile Needleman-Wunsch (affine gaps, Gotoh)."""
    pa, pb = _profile(rows_a), _profile(rows_b)
    la, lb = len(pa), len(pb)
    neg = float("-inf")
    # M: end aligned, Ix: gap in b, Iy: gap in a
    M = [[neg] * (lb + 1) for _ in range(la + 1)]
    Ix = [[neg] * (lb + 1) for _ in range(la + 1)]
    Iy = [[neg] * (lb + 1) for _ in range(la + 1)]
    M[0][0] = 0.0
    for i in range(1, la + 1):
        Ix[i][0] = gap_open + gap_extend * (i - 1)
    for j in range(1, lb + 1):
        Iy[0][j] = gap_open + gap_extend * (j - 1)
    for i in range(1, la + 1):
        for j in range(1, lb + 1):
            s = _column_score(pa[i - 1], pb[j - 1])
            M[i][j] = max(M[i - 1][j - 1], Ix[i - 1][j - 1],
                           Iy[i - 1][j - 1]) + s
            Ix[i][j] = max(M[i - 1][j] + gap_open,
                           Ix[i - 1][j] + gap_extend,
                           Iy[i - 1][j] + gap_open)
            Iy[i][j] = max(M[i][j - 1] + gap_open,
                           Iy[i][j - 1] + gap_extend,
                           Ix[i][j - 1] + gap_open)
    # traceback
    state = max((("M", M[la][lb]), ("Ix", Ix[la][lb]), ("Iy", Iy[la][lb])),
                key=lambda t: t[1])[0]
    i, j, cols_a, cols_b = la, lb, [], []
    while i > 0 or j > 0:
        if state == "M" and i > 0 and j > 0:
            cols_a.append(i - 1); cols_b.append(j - 1)
            prev = M[i][j] - _column_score(pa[i - 1], pb[j - 1])
            state = ("M" if abs(prev - M[i - 1][j - 1]) < 1e-9 else
                     "Ix" if abs(prev - Ix[i - 1][j - 1]) < 1e-9 else "Iy")
            i -= 1; j -= 1
        elif state == "Ix" and i > 0:
            cols_a.append(i - 1); cols_b.append(None)
            cur = Ix[i][j]
            state = ("Ix" if abs(cur - (Ix[i - 1][j] + gap_extend)) < 1e-9 else
                     "M" if abs(cur - (M[i - 1][j] + gap_open)) < 1e-9 else "Iy")
            i -= 1
        elif j > 0:
            cols_a.append(None); cols_b.append(j - 1)
            cur = Iy[i][j]
            state = ("Iy" if abs(cur - (Iy[i][j - 1] + gap_extend)) < 1e-9 else
                     "M" if abs(cur - (M[i][j - 1] + gap_open)) < 1e-9 else "Ix")
            j -= 1
        else:  # pragma: no cover - defensive
            break
    cols_a.reverse(); cols_b.reverse()

    def build(rows: list[str], cols: list[int | None]) -> list[str]:
        return ["".join(row[c] if c is not None else "-" for c in cols)
                for row in rows]

    return build(rows_a, cols_a) + build(rows_b, cols_b)


def _kmer_jaccard(a: str, b: str, k: int = 3) -> float:
    ka = {a[i:i + k] for i in range(max(0, len(a) - k + 1))} or {a}
    kb = {b[i:i + k] for i in range(max(0, len(b) - k + 1))} or {b}
    return len(ka & kb) / len(ka | kb)


def align_sequences(sequences: list[str]) -> list[str]:
    """Progressively align sequences; returns gapped rows, input order.

    Guide order: repeatedly merge the two clusters with the highest
    mean pairwise k-mer Jaccard similarity (ties broken by cluster
    index, so the result is deterministic). Identical sequences are
    collapsed before alignment and expanded afterwards.
    """
    seqs = [s.upper().replace("-", "").replace("*", "") for s in sequences]
    if not seqs:
        return []
    if len(seqs) == 1:
        return seqs
    uniq = list(dict.fromkeys(seqs))
    # cluster = (member indices into uniq, aligned rows in member order)
    clusters: list[tuple[list[int], list[str]]] = [([i], [s])
                                                    for i, s in enumerate(uniq)]
    while len(clusters) > 1:
        best, best_sim = None, -1.0
        for x in range(len(clusters)):
            for y in range(x + 1, len(clusters)):
                sims = [_kmer_jaccard(uniq[i], uniq[j])
                        for i in clusters[x][0] for j in clusters[y][0]]
                sim = sum(sims) / len(sims)
                if sim > best_sim:
                    best, best_sim = (x, y), sim
        x, y = best
        merged_rows = _align_profiles(clusters[x][1], clusters[y][1])
        merged = (clusters[x][0] + clusters[y][0], merged_rows)
        clusters = [c for k, c in enumerate(clusters) if k not in (x, y)]
        clusters.append(merged)
    members, rows = clusters[0]
    aligned_uniq = {uniq[i]: rows[k] for k, i in enumerate(members)}
    return [aligned_uniq[s] for s in seqs]


# ---------------------------------------------------------------- consensus
def consensus_sequence(aligned: list[str], consensus_type: str = "upperlower",
                       thresh: tuple[float, float] = (100, 49)) -> str:
    """Consensus of aligned (equal-length, gapped) rows. See module
    docstring for the exact semantics of each type."""
    if not aligned:
        return ""
    if len({len(r) for r in aligned}) != 1:
        raise ValueError("consensus_sequence: rows must be aligned (equal length)")
    ctype = consensus_type.lower()
    if ctype not in ("upperlower", "majority", "biostrings"):
        raise ValueError(f"unknown consensus_type: {consensus_type!r}")
    upper, lower = thresh
    out = []
    for col in zip(*aligned):
        counts = Counter(c for c in col if c != "-")
        if not counts or len(col) - sum(counts.values()) > len(col) / 2:
            out.append("-")
            continue
        aa, n = counts.most_common(1)[0]
        pct = 100.0 * n / sum(counts.values())
        if ctype == "upperlower":
            out.append(aa if pct >= upper else aa.lower() if pct >= lower else "-")
        else:
            out.append(aa if pct > 50 else "X")
    return "".join(out)


def position_frequencies(aligned: list[str],
                         weights: list[float] | None = None) -> list[dict[str, float]]:
    """Per-column amino-acid frequencies (non-gap denominator).

    Works for aligned rows and for fixed-width windows alike; ``weights``
    gives per-row weights (e.g. 1/n_anchors per source tile)."""
    if not aligned:
        return []
    if len({len(r) for r in aligned}) != 1:
        raise ValueError("position_frequencies: rows must have equal length")
    w = weights or [1.0] * len(aligned)
    if len(w) != len(aligned):
        raise ValueError("position_frequencies: weights length mismatch")
    cols = []
    for col in zip(*aligned):
        tot: Counter = Counter()
        for c, wi in zip(col, w):
            if c != "-":
                tot[c] += wi
        s = sum(tot.values())
        cols.append({aa: tot.get(aa, 0.0) / s if s else 0.0 for aa in AA20})
    return cols


def information_content(freqs: list[dict[str, float]],
                        background: dict[str, float] | None = None) -> list[float]:
    """Per-column relative entropy vs background, in bits.

    Default background is uniform over 20 aa (classic Schneider logo
    height, max log2(20) ~= 4.32 bits)."""
    bg = background or {aa: 1.0 / 20 for aa in AA20}
    out = []
    for col in freqs:
        out.append(sum(p * math.log2(p / bg[aa])
                       for aa, p in col.items() if p > 0))
    return out


# ---------------------------------------------------------------- logos
def _draw_letter(ax, letter: str, x: float, y: float, height: float,
                 width: float = 0.9, color: str | None = None) -> None:
    from matplotlib.patches import PathPatch
    from matplotlib.textpath import TextPath
    from matplotlib.transforms import Affine2D

    if height <= 0:
        return
    path = TextPath((0, 0), letter, size=1)
    bb = path.get_extents()
    if bb.width == 0 or bb.height == 0:
        return
    scale = Affine2D().scale(width / bb.width, height / bb.height)
    move = Affine2D().translate(x - width / 2 - bb.x0 * width / bb.width, y)
    ax.add_patch(PathPatch(path.transformed(scale + move), linewidth=0,
                           facecolor=color or AA_COLORS.get(letter, "#2c3e50")))


def plot_logo(freqs: list[dict[str, float]], ax=None, *,
              background: dict[str, float] | None = None,
              labels: list[str] | None = None, title: str | None = None,
              ylabel: str = "bits"):
    """Draw a sequence logo (stack height = information content,
    letter height = frequency x stack height). Returns the Axes."""
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(max(4.0, 0.55 * len(freqs)), 2.6))
    heights = information_content(freqs, background)
    for i, (col, total) in enumerate(zip(freqs, heights)):
        y = 0.0
        for aa, p in sorted(col.items(), key=lambda kv: kv[1]):
            if p > 0:
                _draw_letter(ax, aa, i + 1, y, p * total)
                y += p * total
    ax.set_xlim(0.4, len(freqs) + 0.6)
    ax.set_ylim(0, max(0.5, max(heights, default=0) * 1.15))
    ax.set_xticks(range(1, len(freqs) + 1))
    ax.set_xticklabels(labels or [str(i + 1) for i in range(len(freqs))],
                       fontsize=8)
    ax.set_ylabel(ylabel, fontsize=9)
    if title:
        ax.set_title(title, fontsize=10, loc="left")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    return ax


def plot_enrichment_logo(freqs: list[dict[str, float]],
                         background_freqs: list[dict[str, float]], ax=None, *,
                         labels: list[str] | None = None,
                         title: str | None = None, min_log2: float = 0.25):
    """Two-sided enrichment logo. Enriched letters stack above the axis
    with height freq * log2(freq/background) (their KL-divergence
    contribution in bits, so stack height = relative entropy vs
    background); depleted letters (background >= 2%) stack below with
    height background * |log2(freq/background)|. Unlike a plain
    composition logo this does not reward residues that are merely
    common in the background library. ``min_log2`` filters letters by
    |log2(freq/background)|."""
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(max(4.0, 0.55 * len(freqs)), 2.8))
    eps = 1e-4
    ymax = 0.5
    for i, (col, bg) in enumerate(zip(freqs, background_freqs)):
        up = sorted(((aa, math.log2((p + eps) / (bg[aa] + eps)))
                     for aa, p in col.items() if p > 0),
                    key=lambda kv: kv[1])
        y = 0.0
        for aa, v in up:
            if v >= min_log2:
                h = col[aa] * v
                _draw_letter(ax, aa, i + 1, y, h)
                y += h
        ymax = max(ymax, y)
        y = 0.0
        for aa, v in reversed(up):
            if v <= -min_log2 and bg[aa] >= 0.02:
                h = bg[aa] * -v
                _draw_letter(ax, aa, i + 1, y - h, h)
                y -= h
        ymax = max(ymax, -y)
    ax.axhline(0, color="#888888", linewidth=0.8)
    ax.set_xlim(0.4, len(freqs) + 0.6)
    ax.set_ylim(-ymax * 1.1, ymax * 1.1)
    ax.set_xticks(range(1, len(freqs) + 1))
    ax.set_xticklabels(labels or [str(i + 1) for i in range(len(freqs))],
                       fontsize=8)
    ax.set_ylabel("enrichment (bits, KL contribution)", fontsize=9)
    if title:
        ax.set_title(title, fontsize=10, loc="left")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    return ax


# ---------------------------------------------------------------- group MSA
@dataclass
class GroupMSA:
    group: int
    ids: list[str]
    aligned: list[str]
    consensus: str
    n_consensus_pos: int          # uppercase positions, as R counts [A-Z]
    printed: bool                 # passed min_groupsize/min_consensus_pos
    logo_path: str | None = None

    @property
    def size(self) -> int:
        return len(self.ids)


@dataclass
class GroupMSAResult:
    groups: list[GroupMSA] = field(default_factory=list)
    n_ungrouped: int = 0          # NA/None-group rows skipped (R: crashed)

    def consensus_by_group(self) -> dict[int, str]:
        return {g.group: g.consensus for g in self.groups}


def group_msa(groups, output_dir: str | Path | None = None, *,
              min_groupsize: int = 2, min_consensus_pos: int = 1,
              consensus_type: str = "upperlower",
              consensus_thresh: tuple[float, float] = (100, 49),
              make_logos: bool = True) -> GroupMSAResult:
    """Port of R ``groupMSA()`` without the LaTeX/pdftk chain.

    ``groups`` is an iterable of mappings with ``ID``/``Seq``/``Group``
    keys (the shape ``index_groups`` returns and R's groups table has).
    With ``output_dir``, writes ``consensusSequences.txt`` (one line per
    group, group order, as R does) and ``msa-<group>.png`` logos for
    groups passing ``min_groupsize``/``min_consensus_pos``.
    """
    by_group: dict[int, list[tuple[str, str]]] = {}
    n_ungrouped = 0
    for row in groups:
        g = row.get("Group")
        if g is None or (isinstance(g, float) and math.isnan(g)) or str(g) == "NA":
            n_ungrouped += 1
            continue
        by_group.setdefault(int(g), []).append((str(row["ID"]), str(row["Seq"])))

    out = Path(output_dir) if output_dir is not None else None
    if out:
        out.mkdir(parents=True, exist_ok=True)
    width = len(str(max(by_group, default=0)))

    result = GroupMSAResult(n_ungrouped=n_ungrouped)
    for g in sorted(by_group):
        members = by_group[g]
        aligned = align_sequences([s for _, s in members])
        consensus = consensus_sequence(aligned, consensus_type, consensus_thresh)
        n_pos = sum(c.isupper() for c in consensus)
        printed = len(members) >= min_groupsize and n_pos >= min_consensus_pos
        logo_path = None
        if out and printed and make_logos:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt

            fig, ax = plt.subplots(
                figsize=(max(4.0, 0.32 * len(consensus)), 2.6))
            plot_logo(position_frequencies(aligned), ax=ax,
                      title=f"group {g} (n={len(members)})  {consensus}")
            fig.tight_layout()
            logo_path = str(out / f"msa-{g:0{width}d}.png")
            fig.savefig(logo_path, dpi=200)
            plt.close(fig)
        result.groups.append(GroupMSA(
            group=g, ids=[i for i, _ in members], aligned=aligned,
            consensus=consensus, n_consensus_pos=n_pos,
            printed=printed, logo_path=logo_path))
    if out:
        (out / "consensusSequences.txt").write_text(
            "".join(g.consensus + "\n" for g in result.groups))
    return result
