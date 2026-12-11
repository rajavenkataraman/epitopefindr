"""Interval overlap helpers, ported from R/isOverlapping.R and R/makeIR.R
(IRanges::findOverlaps with minoverlap). Intervals are 1-based inclusive
``(start, end)`` pairs, as in IRanges."""

from __future__ import annotations

Interval = tuple[int, int]


def overlap_length(a: Interval, b: Interval) -> int:
    return min(a[1], b[1]) - max(a[0], b[0]) + 1


def find_overlaps(
    query: list[Interval], subject: list[Interval], minoverlap: int
) -> list[list[int]]:
    """For each query interval, the sorted 0-based indices of subject
    intervals overlapping it by at least ``minoverlap`` positions."""
    return [
        [j for j, s in enumerate(subject) if overlap_length(q, s) >= minoverlap]
        for q in query
    ]


def is_overlapping(
    pattern: Interval, table: list[Interval], aln_size: int = 7
) -> list[int]:
    """Port of isOverlapping(): indices of table intervals overlapping
    ``pattern`` by at least ``aln_size``."""
    return find_overlaps([pattern], table, aln_size)[0]


def count_overlaps(
    query: list[Interval], subject: list[Interval], minoverlap: int
) -> list[int]:
    return [len(hits) for hits in find_overlaps(query, subject, minoverlap)]
