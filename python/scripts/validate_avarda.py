#!/usr/bin/env python3
"""Golden validation against the R package's AVARDA vignette output.

Runs the Python pipeline on pairwise_viral_hits (159 peptides, extracted
from data/pairwise_viral_hits.rda into tests/fixtures/) with the
vignette parameters (e_thresh=0.0001, min_groupsize=6) and compares
against vignettes/AVARDA_vignette_data/*.csv.

Caveat: the golden CSVs were generated in 2019 (commit c94d47b) and the
R code has changed since (outputTable, indexEpitopes, groupMSA), so
exact parity is not expected even from current R. This script reports
overlap metrics rather than asserting equality.

Usage: PYTHONPATH=src python3 scripts/validate_avarda.py [output_dir]
"""

from __future__ import annotations

import csv
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from epitopefindr import epfind  # noqa: E402
from epitopefindr.blast import blast_version  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
GOLDEN = ROOT / "vignettes" / "AVARDA_vignette_data"
FIXTURE = Path(__file__).resolve().parent.parent / "tests" / "fixtures" / "pairwise_viral_hits.fasta"


def alignment_set(path: Path) -> set[tuple]:
    return {
        (r["qID"], r["sID"], int(r["qStart"]), int(r["qEnd"]),
         int(r["sStart"]), int(r["sEnd"]))
        for r in csv.DictReader(open(path))
    }


def group_sets(path: Path) -> set[frozenset]:
    rows = list(csv.DictReader(open(path)))
    cols = [c for c in rows[0] if c not in ("id", "<NA>")]
    out = set()
    for c in cols:
        members = set()
        for r in rows:
            if r[c]:
                parts = r[c].split("_")
                for i in range(0, len(parts) - 1, 2):
                    members.add((r["id"], parts[i], parts[i + 1]))
        if members:
            out.add(frozenset(members))
    return out


def main() -> int:
    out_dir = sys.argv[1] if len(sys.argv) > 1 else tempfile.mkdtemp()
    print(f"BLAST: {blast_version()}")
    result = epfind(FIXTURE, out_dir, e_thresh=0.0001, min_groupsize=6)
    print(f"output: {out_dir}")

    mine = alignment_set(Path(out_dir) / "finalAlignments.csv")
    gold = alignment_set(GOLDEN / "finalAlignments.csv")
    print(f"finalAlignments: python={len(mine)} golden={len(gold)} "
          f"intersection={len(mine & gold)} "
          f"jaccard={len(mine & gold) / len(mine | gold):.3f}")

    mf = {(q, qs, qe) for q, _, qs, qe, _, _ in mine}
    gf = {(q, qs, qe) for q, _, qs, qe, _, _ in gold}
    print(f"epitope fragments: python={len(mf)} golden={len(gf)} "
          f"intersection={len(mf & gf)}")

    mg = group_sets(Path(out_dir) / "epitopeSummary.csv")
    gg = group_sets(GOLDEN / "epitopeSummary.csv")
    print(f"groups: python={len(mg)} golden={len(gg)} "
          f"exact-match={len(mg & gg)}")
    print(f"epitope_key rows: python={len(result.epitope_key)} "
          f"golden=76 (msa_consensus is NA in Phase 1)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
