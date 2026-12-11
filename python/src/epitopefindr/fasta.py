"""FASTA handling, ported from R/tidyFasta.R, R/writeFastaAA.R,
R/mergeFastaDuplicates.R, R/unmergeFastaDuplicates.R and R/renameFasta.R.

A peptide set is represented as a list of ``(id, sequence)`` tuples, in
input order, mirroring Biostrings::AAStringSet semantics closely enough
for this pipeline (order matters for output parity with the R package).
"""

from __future__ import annotations

import re
from pathlib import Path

Peptide = tuple[str, str]

DUP_SEP = "__________"  # ten underscores, as in the R package


def read_fasta(path: str | Path) -> list[Peptide]:
    """Read a FASTA file. The full header line is the peptide id
    (Biostrings::readAAStringSet keeps the whole header, unlike BLAST)."""
    peptides: list[Peptide] = []
    name: str | None = None
    seq_parts: list[str] = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    peptides.append((name, "".join(seq_parts)))
                name = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line.replace(" ", ""))
    if name is not None:
        peptides.append((name, "".join(seq_parts)))
    return peptides


def write_fasta(peptides: list[Peptide], path: str | Path, width: int = 90) -> None:
    with open(path, "w") as fh:
        for name, seq in peptides:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i : i + width] + "\n")


def tidy_fasta(peptides: list[Peptide]) -> list[Peptide]:
    """Port of tidyFasta(): coerce ids to alphanumeric/hyphen form so they
    survive BLAST round-trips, truncate sequences at the first '.', and
    strip '*' characters."""
    ids = [p[0] for p in peptides]
    if len(set(ids)) < len(ids):
        raise ValueError("all input peptides should have unique names")
    if any(DUP_SEP in i for i in ids):
        raise ValueError(
            "input peptide names must not contain 10 consecutive underscores"
        )

    out: list[Peptide] = []
    for name, seq in peptides:
        tidy_id = re.sub(r"[^A-Za-z0-9]", "-", name)
        tidy_id = re.sub(r"-+", "-", tidy_id).strip("-")
        tidy_seq = seq.split(".")[0].replace("*", "")
        out.append((tidy_id, tidy_seq))

    tidy_ids = [p[0] for p in out]
    if len(set(tidy_ids)) < len(tidy_ids):
        raise ValueError(
            "epitopefindr coerces non-alphanumeric characters in peptide "
            "names to hyphens '-'. All peptides must have unique names "
            "when only alphanumeric characters are retained."
        )
    return out


def merge_fasta_duplicates(peptides: list[Peptide], sep: str = DUP_SEP) -> list[Peptide]:
    """Port of mergeFastaDuplicates(): collapse identical sequences into a
    single entry whose id is the member ids joined by ``sep``."""
    # unique() in R keeps first occurrence order
    unique = list(dict.fromkeys(peptides))
    order: list[str] = []
    ids_by_seq: dict[str, list[str]] = {}
    for name, seq in unique:
        if seq not in ids_by_seq:
            ids_by_seq[seq] = []
            order.append(seq)
        ids_by_seq[seq].append(name)
    return [(sep.join(ids_by_seq[seq]), seq) for seq in order]


def unmerge_fasta_duplicates(peptides: list[Peptide], sep: str = DUP_SEP) -> list[Peptide]:
    """Port of unmergeFastaDuplicates(): expand merged ids back into one
    entry per original id, each with the shared sequence."""
    out: list[Peptide] = []
    for name, seq in peptides:
        for part in name.split(sep):
            out.append((part, seq))
    return out


def rename_fasta(
    peptides: list[Peptide], name_map: list[tuple[str, str]]
) -> list[Peptide]:
    """Port of renameFasta(): epitope ids are ``modified.start.end``;
    restore the original peptide name in place of ``modified``."""
    original_by_modified = {modified: original for original, modified in name_map}
    out: list[Peptide] = []
    for name, seq in unmerge_fasta_duplicates(peptides):
        parts = name.rsplit(".", 2)
        if len(parts) != 3:
            raise ValueError(f"cannot parse epitope id: {name!r}")
        basename, start, end = parts
        out.append((f"{original_by_modified[basename]}.{start}.{end}", seq))
    return out
