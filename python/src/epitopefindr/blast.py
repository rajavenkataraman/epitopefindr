"""BLAST table handling, ported from R/selfBLASTaa.R, R/queryBLASTaa.R,
R/prepareBLAST.R, R/tidyBLAST.R, R/filterBLAST.R, R/threshBLAST.R,
R/removeSmallAln.R, R/qsSwap.R, R/numAlignments.R, R/addPepSeq.R,
R/decipherGaps.R and R/renameBLAST.R.

Unlike the R package (which goes through rBLAST), BLAST+ is invoked
directly via subprocess. The aligned query/subject strings (qseq/sseq)
are requested as extra outfmt columns so gapped alignments can be split
into ungapped fragments from the BLAST alignment itself; the R code
re-aligns fragments with ClustalW (msa::msaClustalW) instead. See
CHANGELOG.md for this and other documented deviations.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from dataclasses import dataclass, replace
from pathlib import Path

from .fasta import Peptide, write_fasta

OUTFMT = (
    "6 qseqid sseqid pident length mismatch gapopen "
    "qstart qend sstart send evalue bitscore qseq sseq"
)


@dataclass
class Alignment:
    qID: str
    sID: str
    Gaps: int
    qStart: int
    qEnd: int
    sStart: int
    sEnd: int
    E: float
    Bits: float
    nAlign: int = 0
    qSeq: str = ""
    sSeq: str = ""
    # Aligned strings including '-' gap characters (internal; not written
    # to finalAlignments.csv). Empty when parsed from a fixture without them.
    qAln: str = ""
    sAln: str = ""

    def key(self) -> tuple:
        """Full-row identity, as R's unique() on the blast data.table."""
        return (
            self.qID, self.sID, self.Gaps, self.qStart, self.qEnd,
            self.sStart, self.sEnd, self.E, self.Bits, self.nAlign,
            self.qSeq, self.sSeq,
        )

    def coord_key(self) -> tuple:
        return (self.qID, self.sID, self.qStart, self.qEnd, self.sStart, self.sEnd)


def unique_alignments(rows: list[Alignment]) -> list[Alignment]:
    seen: set[tuple] = set()
    out: list[Alignment] = []
    for row in rows:
        k = row.key()
        if k not in seen:
            seen.add(k)
            out.append(row)
    return out


def qs_swap(rows: list[Alignment]) -> list[Alignment]:
    """Port of qsSwap(): swap query/subject fields to symmetrize the table."""
    return [
        replace(
            r,
            qID=r.sID, sID=r.qID,
            qStart=r.sStart, qEnd=r.sEnd, sStart=r.qStart, sEnd=r.qEnd,
            qSeq=r.sSeq, sSeq=r.qSeq, qAln=r.sAln, sAln=r.qAln,
        )
        for r in rows
    ]


def num_alignments(rows: list[Alignment]) -> list[Alignment]:
    """Port of numAlignments(): nAlign = rows sharing this row's qID."""
    counts: dict[str, int] = {}
    for r in rows:
        counts[r.qID] = counts.get(r.qID, 0) + 1
    for r in rows:
        r.nAlign = counts[r.qID]
    return rows


def thresh_blast(rows: list[Alignment], e_thresh: float) -> list[Alignment]:
    """Port of threshBLAST(): keep E < e_thresh (strict, as in R)."""
    return [r for r in rows if r.E < e_thresh]


def remove_small_aln(rows: list[Alignment], aln_size: int) -> list[Alignment]:
    """Port of removeSmallAln(): drop alignments shorter than aln_size
    on the query side (qEnd - qStart < aln_size - 1)."""
    return [r for r in rows if (r.qEnd - r.qStart) >= (aln_size - 1)]


def filter_blast(rows: list[Alignment]) -> list[Alignment]:
    """Port of filterBLAST(): remove self-alignments, except rows whose
    qID contains '.' (epitope fragments, in later pipeline stages)."""
    return [r for r in rows if r.qID != r.sID or "." in r.qID]


def add_pep_seq(rows: list[Alignment], peptides: list[Peptide]) -> list[Alignment]:
    """Port of addPepSeq(): attach full peptide sequences."""
    seq_by_id = dict(peptides)
    for r in rows:
        r.qSeq = seq_by_id.get(r.qID, "")
        r.sSeq = seq_by_id.get(r.sID, "")
    return rows


def decipher_gaps(rows: list[Alignment]) -> list[Alignment]:
    """Split gapped alignments into ungapped fragments.

    Deviation from R decipherGaps(): fragments are derived from the BLAST
    alignment strings rather than a ClustalW re-alignment, and *all*
    fragments are kept. The R code returns from inside its fragment loop
    (``return(bn)`` in decipherGaps_row), so only the first fragment of
    each gapped alignment survives there. Rows without alignment strings
    (e.g. from a recorded fixture) are kept unchanged.
    """
    out: list[Alignment] = []
    for r in rows:
        if r.Gaps <= 0 or not r.qAln or not r.sAln:
            out.append(r)
            continue
        fragments = _ungapped_fragments(r)
        out.extend(fragments if fragments else [r])
    return out


def _ungapped_fragments(r: Alignment) -> list[Alignment]:
    frags: list[Alignment] = []
    qpos = r.qStart  # 1-based position of next query residue
    spos = r.sStart
    start_q = start_s = None
    last_q = last_s = None
    for qc, sc in zip(r.qAln, r.sAln):
        if qc != "-" and sc != "-":
            if start_q is None:
                start_q, start_s = qpos, spos
            last_q, last_s = qpos, spos
        else:
            if start_q is not None:
                frags.append(
                    replace(r, Gaps=0, qStart=start_q, qEnd=last_q,
                            sStart=start_s, sEnd=last_s, qAln="", sAln="")
                )
                start_q = start_s = None
        if qc != "-":
            qpos += 1
        if sc != "-":
            spos += 1
    if start_q is not None:
        frags.append(
            replace(r, Gaps=0, qStart=start_q, qEnd=last_q,
                    sStart=start_s, sEnd=last_s, qAln="", sAln="")
        )
    return frags


def prepare_blast(
    rows: list[Alignment], peptides: list[Peptide], aln_size: int
) -> list[Alignment]:
    """Port of prepareBLAST() + tidyBLAST() (serial path only)."""
    merged = unique_alignments(rows + qs_swap(rows))
    if not merged:
        return merged
    merged = num_alignments(merged)
    merged = add_pep_seq(merged, peptides)
    merged = decipher_gaps(merged)
    merged = remove_small_aln(merged, aln_size)
    return filter_blast(merged)


def rename_blast(
    rows: list[Alignment], name_map: list[tuple[str, str]]
) -> list[Alignment]:
    """Port of renameBLAST(): restore original peptide names."""
    original_by_modified = {modified: original for original, modified in name_map}
    for r in rows:
        r.qID = original_by_modified.get(r.qID, r.qID)
        r.sID = original_by_modified.get(r.sID, r.sID)
    return rows


def parse_blast_output(text: str) -> list[Alignment]:
    """Parse blastp outfmt-6 output in OUTFMT column order. Fixtures with
    only the 12 standard columns (no qseq/sseq) are also accepted."""
    rows: list[Alignment] = []
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 12:
            raise ValueError(f"malformed BLAST output line: {line!r}")
        rows.append(
            Alignment(
                qID=f[0], sID=f[1], Gaps=int(f[5]),
                qStart=int(f[6]), qEnd=int(f[7]),
                sStart=int(f[8]), sEnd=int(f[9]),
                E=float(f[10]), Bits=float(f[11]),
                qAln=f[12] if len(f) > 12 else "",
                sAln=f[13] if len(f) > 13 else "",
            )
        )
    return rows


def blast_version() -> str | None:
    exe = shutil.which("blastp")
    if exe is None:
        return None
    out = subprocess.run([exe, "-version"], capture_output=True, text=True)
    return out.stdout.strip().splitlines()[0] if out.stdout.strip() else None


def self_blast(peptides: list[Peptide], workdir: str | Path | None = None) -> list[Alignment]:
    """Port of selfBLASTaa(): BLAST the peptide set against itself with
    blastp defaults (as rBLAST::predict does), via makeblastdb/blastp."""
    for exe in ("makeblastdb", "blastp"):
        if shutil.which(exe) is None:
            raise RuntimeError(
                f"{exe} not found on PATH; install NCBI BLAST+ or pass "
                "recorded BLAST output via blast_output="
            )
    tmp_ctx = None
    if workdir is None:
        tmp_ctx = tempfile.TemporaryDirectory()
        workdir = Path(tmp_ctx.name)
    else:
        workdir = Path(workdir)
        workdir.mkdir(parents=True, exist_ok=True)
    try:
        fasta_path = workdir / "peptides.fasta"
        write_fasta(peptides, fasta_path)
        db_path = workdir / "peptides_db"
        subprocess.run(
            ["makeblastdb", "-in", str(fasta_path), "-dbtype", "prot",
             "-out", str(db_path)],
            check=True, capture_output=True, text=True,
        )
        proc = subprocess.run(
            ["blastp", "-query", str(fasta_path), "-db", str(db_path),
             "-outfmt", OUTFMT],
            check=True, capture_output=True, text=True,
        )
        return parse_blast_output(proc.stdout)
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()
