"""Minimal-overlap epitope identification, ported from
R/chooseIndex.R, R/indexEpitopes.R, R/epitopeBLAST.R, R/cycleBLAST.R,
R/pbCycleBLAST.R and R/trimEpitopes.R.

The indexEpitopes() overlap cycle is ported statement-by-statement,
including its cropping arithmetic, so epitope boundaries match the R
package on identical BLAST input.
"""

from __future__ import annotations

from dataclasses import replace

from .blast import (
    Alignment,
    num_alignments,
    qs_swap,
    remove_small_aln,
    unique_alignments,
)
from .fasta import DUP_SEP, Peptide, merge_fasta_duplicates
from .intervals import count_overlaps, find_overlaps, is_overlapping


def choose_index(rows: list[Alignment], method: str = "min") -> str:
    """Port of chooseIndex(): full peptide (no '.' in qID) with the
    fewest (or most) alignments; first such peptide in table order."""
    seen: dict[str, int] = {}
    for r in rows:
        if "." not in r.qID and r.qID not in seen:
            seen[r.qID] = r.nAlign
    if not seen:
        raise ValueError("choose_index: no full peptides remain")
    if method == "min":
        target = min(seen.values())
    elif method == "max":
        target = max(seen.values())
    else:
        raise ValueError("choose_index: improper selection method")
    return next(qid for qid, n in seen.items() if n == target)


def index_epitopes(
    blast: list[Alignment], index: str, aln_size: int
) -> tuple[list[Alignment], list[Peptide]]:
    """Port of indexEpitopes(). Returns (updated blast table, index
    epitopes as (id, seq) pairs)."""
    blast_index = unique_alignments(
        sorted((r for r in blast if r.qID == index),
               key=lambda r: -r.nAlign)
        + qs_swap(sorted((r for r in blast if r.sID == index),
                         key=lambda r: -r.nAlign))
    )
    if not blast_index:
        return blast, []

    # Unique query intervals of the index peptide, earliest end first.
    pos00 = sorted(
        {(r.qStart, r.qEnd) for r in blast_index
         if r.qEnd - r.qStart >= aln_size - 1},
        key=lambda p: (p[1], p[0]),
    )
    # R: pos00 <- unique(...) then order(qEnd, qStart). Sorting the set
    # directly is equivalent.
    pos0 = [list(p) for p in pos00]
    pos1: list[tuple[int, int]] = []
    overlaps = find_overlaps(pos00, pos00, aln_size)
    prev: dict[int, list[int]] = {}
    sh0: list[int] = []

    for i in range(len(pos0)):
        if pos0[i][1] - pos0[i][0] < aln_size - 1:
            continue
        if i == 0:
            sh0 = sorted(overlaps[i])
            psd = [pos0[j] for j in sh0]
            pos1.append((max(p[0] for p in psd), min(p[1] for p in psd)))
            minst = min(p[1] for p in psd) - (aln_size - 2)
            for p in pos0:
                if p[0] < minst:
                    p[0] = minst
            for p in pos0:
                if p[1] - p[0] < aln_size - 2:
                    p[0] = p[1] = 0
        else:
            prev[i - 1] = list(sh0)
            sh0 = sorted(overlaps[i])
            sh = list(sh0)
            for j in [j for j in sh0 if j < i]:
                excluded = set(prev.get(j, []))
                sh = [x for x in sh if x not in excluded]
            if not any(j < i for j in sh0):
                sh = sorted(set(sh) | {i})
            if sh:
                sh_new = sorted(set(sh) | {i})
                psd = [pos00[j] for j in sh_new]
                pos1.append((max(p[0] for p in psd), min(p[1] for p in psd)))
                minst = min(p[1] for p in psd) - (aln_size - 2)
                for p in pos0:
                    if p[0] < minst:
                        p[0] = minst
                for p in pos0:
                    if p[1] - p[0] <= aln_size - 2:
                        p[0] = p[1] = 0

    # Alignments not covered by any minimal epitope are kept whole.
    uncovered = [
        pos00[i]
        for i, c in enumerate(count_overlaps(pos00, pos1, aln_size))
        if c == 0
    ]
    gpos = list(dict.fromkeys(pos1 + uncovered))

    # Trim blast rows for the index peptide to the epitope intervals,
    # shifting subject coordinates by the same deltas (ungapped diagonal
    # assumption, as in R).
    blast = list(blast)
    for row in blast_index:
        if (row.qStart, row.qEnd) in gpos:
            continue
        pos = [
            i for i, r in enumerate(blast)
            if (r.qID, r.sID, r.qStart, r.qEnd, r.sStart, r.sEnd)
            in (
                (row.qID, row.sID, row.qStart, row.qEnd, row.sStart, row.sEnd),
                (row.sID, row.qID, row.sStart, row.sEnd, row.qStart, row.qEnd),
            )
        ]
        if not pos:
            continue
        if row.qStart > 0 and row.qStart < row.qEnd:
            for j in is_overlapping((row.qStart, row.qEnd), gpos, aln_size):
                dstart = gpos[j][0] - row.qStart
                dend = gpos[j][1] - row.qEnd
                for p in pos:
                    r = blast[p]
                    blast.append(replace(
                        r,
                        qStart=r.qStart + dstart, qEnd=r.qEnd + dend,
                        sStart=r.sStart + dstart, sEnd=r.sEnd + dend,
                    ))
        blast = unique_alignments(
            [r for i, r in enumerate(blast) if i not in set(pos)]
        )

    blast = remove_small_aln(blast, aln_size)
    seen: set[tuple] = set()
    deduped: list[Alignment] = []
    for r in blast:
        if r.coord_key() not in seen:
            seen.add(r.coord_key())
            deduped.append(r)
    blast = num_alignments(deduped)

    index_id = blast_index[0].qID
    index_seq = blast_index[0].qSeq
    indexep = [
        (f"{index_id}.{start}.{end}", index_seq[start - 1 : end])
        for start, end in gpos
    ]
    return blast, indexep


def epitope_blast(
    blast: list[Alignment],
    fasta: list[Peptide],
    index_order: list[str],
    aln_size: int,
) -> tuple[list[Alignment], list[Peptide], list[str]]:
    """Port of epitopeBLAST(): process one index peptide."""
    epitopes = [(n, s) for n, s in fasta if "." in n]
    if epitopes:
        ep_genes = {
            part.split(".")[0]
            for name, _ in epitopes
            for part in name.split(DUP_SEP)
        }
        blast_current = [r for r in blast if r.qID not in ep_genes]
    else:
        blast_current = list(blast)

    if not blast_current:
        return blast, fasta, index_order
    index = choose_index(blast_current)
    index_order = index_order + [index]

    new_blast, indexep = index_epitopes(blast, index, aln_size)

    blast_remain = [r for r in blast_current if r.qID != index]
    ep_list = list(dict.fromkeys(
        [(r.qID, r.qSeq) for r in blast_remain] + indexep + epitopes
    ))
    ep_list = merge_fasta_duplicates(ep_list)
    return new_blast, ep_list, index_order


def cycle_blast(
    blast: list[Alignment], fasta: list[Peptide], aln_size: int
) -> tuple[list[Alignment], list[Peptide], list[str]]:
    """Port of pbCycleBLAST()/cycleBLAST(): process index peptides until
    only epitope fragments remain or the initial peptide count is used up."""
    n_pep = len({r.qID for r in blast})
    index_order: list[str] = []
    n = n_pep
    while n > 0 and any("." not in name for name, _ in fasta):
        blast, fasta, index_order = epitope_blast(
            blast, fasta, index_order, aln_size
        )
        n -= 1
    return blast, fasta, index_order


def trim_epitopes(
    blast: list[Alignment],
    fasta: list[Peptide],
    index_order: list[str],
    aln_size: int,
) -> tuple[list[Alignment], list[Peptide]]:
    """Port of trimEpitopes(): re-run indexEpitopes in reverse index
    order on the symmetrized table, then collect final epitope fragments."""
    blast = unique_alignments(blast + qs_swap(blast))
    blast = remove_small_aln(blast, aln_size)

    for index in reversed(index_order):
        if any(r.qID == index for r in blast):
            blast, _ = index_epitopes(blast, index, aln_size)

    final = sorted(
        {(r.qID, r.qStart, r.qEnd, r.qSeq) for r in blast},
        key=lambda t: (t[0], t[1], t[2]),
    )
    finalep = [
        (f"{qid}.{start}.{end}", qseq[start - 1 : end])
        for qid, start, end, qseq in final
    ]
    return blast, merge_fasta_duplicates(finalep)
