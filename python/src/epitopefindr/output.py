"""Output tables, ported from R/outputTable.R.

Phase 1 note: MSA consensus sequences come from groupMSA() in the R
package, which is Phase 2 of the Python rewrite. Until then
``msa_consensus`` is written as ``NA``. The R outputTable() drops
epitope-key rows with NA consensus via na.omit(); this port keeps them
so group_number/group_size remain available (see CHANGELOG.md).
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

from .blast import Alignment
from .fasta import Peptide
from .groups import GroupRow

ALIGNMENT_COLUMNS = [
    "qID", "sID", "Gaps", "qStart", "qEnd", "sStart", "sEnd",
    "E", "Bits", "nAlign", "qSeq", "sSeq",
]


def _fmt_num(value: float) -> str:
    """Format like R data.table::fwrite (110 -> '110', 3.34e-05 stays)."""
    return format(value, ".15g")


def alignment_rows(blast: list[Alignment]) -> list[dict]:
    return [
        {
            "qID": r.qID, "sID": r.sID, "Gaps": r.Gaps,
            "qStart": r.qStart, "qEnd": r.qEnd,
            "sStart": r.sStart, "sEnd": r.sEnd,
            "E": r.E, "Bits": r.Bits, "nAlign": r.nAlign,
            "qSeq": r.qSeq, "sSeq": r.sSeq,
        }
        for r in blast
    ]


def output_tables(
    blast: list[Alignment],
    initial_peptides: list[Peptide],
    groups: list[GroupRow],
    consensus: list[str] | None = None,
) -> tuple[list[dict], dict]:
    """Port of outputTable(). Returns (epitope_key, epitope_summary);
    summary is {"columns": [...], "rows": [dict, ...]} because its
    columns are data-dependent (one per group, plus '<NA>')."""
    ep_peptides = {
        re.sub(r"\.[0-9]+\.[0-9]+", "", row["ID"]) for row in groups
    }
    full: list[dict] = list(groups)
    for name, seq in initial_peptides:
        if name not in ep_peptides:
            full.append(
                {"ID": f"{name}.1.{len(seq)}", "Seq": seq, "Group": None}
            )

    seq_by_id = dict(initial_peptides)
    group_sizes: dict[int, int] = {}
    for row in groups:
        group_sizes[row["Group"]] = group_sizes.get(row["Group"], 0) + 1

    records = []
    for row in full:
        m = re.search(r"([0-9]+)\.([0-9]+)$", row["ID"])
        start, end = int(m.group(1)), int(m.group(2))
        pid = re.sub(r"\.[0-9]+\.[0-9]+$", "", row["ID"])
        group = row["Group"]
        records.append({
            "id": pid, "start": start, "end": end,
            "ep_seq": row["Seq"],
            "peptide_seq": seq_by_id.get(pid, ""),
            "group_number": group,
            "group_size": group_sizes.get(group) if group else None,
            "msa_consensus": (
                consensus[group - 1]
                if consensus and group and group - 1 < len(consensus)
                else None
            ),
            "position": f"{start}_{end}",
        })
    records.sort(key=lambda r: (r["id"], r["start"], r["end"]))

    # epitope_key: one row per group, numeric group order.
    key_by_group: dict[int, dict] = {}
    for r in records:
        if r["group_number"] is not None:
            key_by_group.setdefault(r["group_number"], {
                "group_number": r["group_number"],
                "group_size": r["group_size"],
                "msa_consensus": r["msa_consensus"],
            })
    epitope_key = [key_by_group[g] for g in sorted(key_by_group)]

    # epitope_summary: positions per (id, group), spread to one column
    # per group. Column order is lexicographic by group number with the
    # singleton column '<NA>' last, matching the R/tidyr output.
    positions: dict[tuple[str, int | None], list[str]] = {}
    for r in records:
        positions.setdefault((r["id"], r["group_number"]), []).append(
            r["position"]
        )
    group_numbers = sorted(
        {g for _, g in positions if g is not None}, key=lambda g: str(g)
    )
    columns = ["id"] + [str(g) for g in group_numbers] + ["<NA>"]
    summary_rows = []
    for pid in sorted({pid for pid, _ in positions}):
        row: dict[str, str] = {"id": pid}
        for g in group_numbers:
            row[str(g)] = "_".join(positions.get((pid, g), []))
        row["<NA>"] = "_".join(positions.get((pid, None), []))
        summary_rows.append(row)

    return epitope_key, {"columns": columns, "rows": summary_rows}


def _write_csv(path: Path, columns: list[str], rows: list[dict]) -> None:
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow([
                "NA" if row.get(c) is None
                else _fmt_num(row[c]) if isinstance(row.get(c), float)
                else row.get(c, "")
                for c in columns
            ])


def write_output_tables(
    output_dir: str | Path,
    blast: list[Alignment],
    epitope_key: list[dict],
    epitope_summary: dict,
    name_alignments: str = "finalAlignments.csv",
    name_epitopekey: str = "epitopeKey.csv",
    name_epitopesum: str = "epitopeSummary.csv",
) -> None:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    _write_csv(output_dir / name_alignments, ALIGNMENT_COLUMNS,
               alignment_rows(blast))
    _write_csv(output_dir / name_epitopekey,
               ["group_number", "group_size", "msa_consensus"], epitope_key)
    _write_csv(output_dir / name_epitopesum,
               epitope_summary["columns"], epitope_summary["rows"])
