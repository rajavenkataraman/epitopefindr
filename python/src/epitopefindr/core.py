"""Pipeline entry point, ported from R/epfind.R (steps 1-4 and 6,
plus step 5 MSA consensus/logo figures via epitopefindr.msa)."""

from __future__ import annotations

import shutil
from dataclasses import dataclass, field
from pathlib import Path

from .blast import (
    Alignment,
    blast_version,
    parse_blast_output,
    prepare_blast,
    rename_blast,
    self_blast,
    thresh_blast,
)
from .epitopes import cycle_blast, trim_epitopes
from .fasta import Peptide, read_fasta, rename_fasta, tidy_fasta, write_fasta
from .groups import GroupRow, index_groups
from .msa import GroupMSAResult, group_msa
from .output import alignment_rows, output_tables, write_output_tables


@dataclass
class EpfindResult:
    """Tables returned by epfind() (the R version writes files only;
    returning them in memory is upstream TODO item 'add return of the
    three spreadsheets')."""

    final_alignments: list[dict]
    epitope_key: list[dict]
    epitope_summary: dict
    groups: list[GroupRow]
    epitopes: list[Peptide]
    index_order: list[str] = field(default_factory=list)
    blast_version: str | None = None
    msa: GroupMSAResult | None = None


def _coerce_peptides(data) -> list[Peptide]:
    if isinstance(data, (str, Path)):
        return read_fasta(data)
    if isinstance(data, dict):
        return list(data.items())
    return [(str(name), str(seq)) for name, seq in data]


def epfind(
    data,
    output_dir: str | Path | None = None,
    *,
    e_thresh: float = 0.01,
    g_method: str = "any",
    aln_size: int = 7,
    min_groupsize: int = 2,
    min_consensus_pos: int = 1,
    name_alignments: str = "finalAlignments.csv",
    name_epitopekey: str = "epitopeKey.csv",
    name_epitopesum: str = "epitopeSummary.csv",
    delete_intermediates: bool = False,
    msa: bool = True,
    consensus_type: str = "upperlower",
    consensus_thresh: tuple[float, float] = (100, 49),
    blast_output: str | Path | None = None,
    verbose: bool = False,
) -> EpfindResult:
    """Identify minimal-overlap epitopes among a set of peptides.

    Parameters mirror R epfind(): ``e_thresh`` maximum BLAST E-value
    (strict), ``g_method`` grouping mode ("any"/"all"), ``aln_size``
    minimum alignment length. ``min_groupsize``/``min_consensus_pos``
    gate MSA logo printing (R groupMSA step). With ``msa=True``
    (default) each group's consensus fills ``msa_consensus`` in the
    epitope key and, when ``output_dir`` is given, consensus sequences
    and PNG logos are written to ``intermediate_files/msa/``;
    ``msa=False`` restores the Phase 1 ``NA`` consensus.

    ``data`` is a FASTA path, a dict {id: seq}, or a list of (id, seq).
    ``output_dir`` may be None to run in memory only. ``blast_output``
    supplies recorded blastp outfmt-6 output instead of running BLAST+
    (for testing / reproducibility).
    """
    peptides = _coerce_peptides(data)
    if not peptides:
        raise ValueError("epfind: zero peptides input to data parameter")

    out = Path(output_dir) if output_dir is not None else None
    temp_dir = out / "intermediate_files" if out else None
    if temp_dir:
        temp_dir.mkdir(parents=True, exist_ok=True)

    def log(msg: str) -> None:
        if verbose:
            print(msg)

    # Step 1: prepare BLAST alignment data.
    log("Step 1 of 4: Preparing BLAST alignment data from input sequences.")
    tidy = tidy_fasta(peptides)
    name_map = [(orig, mod) for (orig, _), (mod, _) in zip(peptides, tidy)]
    if temp_dir:
        write_fasta(peptides, temp_dir / "fasta0.fasta")
        write_fasta(tidy, temp_dir / "fasta1.fasta")
        (temp_dir / "peptide_name_map.txt").write_text(
            "original\tmodified\n"
            + "".join(f"{o}\t{m}\n" for o, m in name_map)
        )

    if blast_output is not None:
        blast1 = parse_blast_output(Path(blast_output).read_text())
        version = None
    else:
        blast1 = self_blast(tidy, workdir=temp_dir)
        version = blast_version()
    if not blast1:
        raise ValueError("epfind: no BLAST alignments found among input peptides")

    blast2 = thresh_blast(blast1, e_thresh)
    if not blast2:
        raise ValueError(
            f"epfind: no BLAST alignments with e value below: {e_thresh}"
        )
    blast3 = prepare_blast(blast2, tidy, aln_size)
    if not blast3:
        raise ValueError(
            "epfind: no BLAST alignments after removing self-alignments"
        )

    # Step 2: simplify alignments to minimal overlapping intervals.
    log("Step 2 of 4: Simplifying alignments to minimal overlapping intervals.")
    blast4, fasta4, index_order = cycle_blast(blast3, tidy, aln_size)

    # Step 3: trim interval sequences.
    log("Step 3 of 4: Trimming interval sequences.")
    blast5, fasta5 = trim_epitopes(blast4, fasta4, index_order, aln_size)

    blast6 = rename_blast(blast5, name_map)
    fasta6 = rename_fasta(fasta5, name_map)

    # Step 4: group aligning sequences.
    log("Step 4 of 4: Grouping aligning sequences.")
    groups = index_groups(blast6, fasta6, mode=g_method, aln_size=aln_size)

    # Step 5: MSA consensus + logos per group (R groupMSA).
    msa_result = None
    consensus = None
    if msa:
        msa_result = group_msa(
            groups,
            output_dir=(temp_dir / "msa") if temp_dir else None,
            min_groupsize=min_groupsize,
            min_consensus_pos=min_consensus_pos,
            consensus_type=consensus_type,
            consensus_thresh=consensus_thresh,
        )
        by_group = msa_result.consensus_by_group()
        consensus = [by_group.get(g) for g in range(1, max(by_group, default=0) + 1)]

    epitope_key, epitope_summary = output_tables(blast6, peptides, groups,
                                                 consensus=consensus)

    if out:
        if temp_dir:
            _write_intermediates(temp_dir, blast1, blast2, blast3, blast4,
                                 fasta4, blast5, fasta5, blast6, fasta6,
                                 groups)
        write_output_tables(out, blast6, epitope_key, epitope_summary,
                            name_alignments, name_epitopekey, name_epitopesum)
        if delete_intermediates and temp_dir:
            shutil.rmtree(temp_dir)

    return EpfindResult(
        final_alignments=alignment_rows(blast6),
        epitope_key=epitope_key,
        epitope_summary=epitope_summary,
        groups=groups,
        epitopes=fasta6,
        index_order=index_order,
        blast_version=version,
        msa=msa_result,
    )


# R-compatible alias (epFind2 <- epfind in R/epfind.R)
epFind2 = epfind


def _write_intermediates(temp_dir, blast1, blast2, blast3, blast4, fasta4,
                         blast5, fasta5, blast6, fasta6, groups) -> None:
    import csv

    from .output import ALIGNMENT_COLUMNS, alignment_rows

    for name, rows in [
        ("blast1.csv", blast1), ("blast2.csv", blast2),
        ("blast3.csv", blast3), ("blast4.csv", blast4),
        ("blast5.csv", blast5), ("blast6.csv", blast6),
    ]:
        with open(temp_dir / name, "w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=ALIGNMENT_COLUMNS,
                                    lineterminator="\n", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(alignment_rows(rows))
    write_fasta(fasta4, temp_dir / "fasta4.fasta")
    write_fasta(fasta5, temp_dir / "fasta5.fasta")
    write_fasta(fasta6, temp_dir / "fasta6.fasta")
    with open(temp_dir / "groups.csv", "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["ID", "Seq", "Group"],
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(groups)
