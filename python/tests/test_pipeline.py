import shutil
import tempfile
import unittest
from pathlib import Path

from epitopefindr import epfind
from epitopefindr.cli import main as cli_main

FIXTURES = Path(__file__).parent / "fixtures"
PEPTIDES = [
    ("pepA", "AAAAACDEFGHIKLMNPQRSTVWYAAAA"),
    ("pepB", "CCCCACDEFGHIKLMNPQRSTVWYCCCC"),
    ("pepC", "GGGGGTTTTTTTTTTGGGGG"),
]


class TestPipelineFixture(unittest.TestCase):
    """Pipeline driven by recorded BLAST output: no BLAST+ required."""

    def test_epfind_with_blast_fixture(self):
        result = epfind(PEPTIDES, blast_output=FIXTURES / "synthetic_blast.tsv")
        self.assertEqual(len(result.epitope_key), 1)
        self.assertEqual(result.epitope_key[0]["group_size"], 2)
        pairs = {(r["qID"], r["sID"]) for r in result.final_alignments}
        self.assertEqual(pairs, {("pepA", "pepB"), ("pepB", "pepA")})
        rows = {r["id"]: r for r in result.epitope_summary["rows"]}
        self.assertEqual(rows["pepC"]["<NA>"], "1_20")

    def test_epfind_writes_tables(self):
        with tempfile.TemporaryDirectory() as d:
            epfind(PEPTIDES, d, blast_output=FIXTURES / "synthetic_blast.tsv")
            for name in ("finalAlignments.csv", "epitopeKey.csv",
                         "epitopeSummary.csv"):
                self.assertTrue((Path(d) / name).exists(), name)
            header = (Path(d) / "finalAlignments.csv").read_text().splitlines()[0]
            self.assertEqual(
                header,
                "qID,sID,Gaps,qStart,qEnd,sStart,sEnd,E,Bits,nAlign,qSeq,sSeq",
            )

    def test_empty_input_rejected(self):
        with self.assertRaises(ValueError):
            epfind([], blast_output=FIXTURES / "synthetic_blast.tsv")

    def test_no_alignments_below_threshold_rejected(self):
        with self.assertRaises(ValueError):
            epfind(PEPTIDES, e_thresh=1e-30,
                   blast_output=FIXTURES / "synthetic_blast.tsv")


@unittest.skipUnless(shutil.which("blastp"), "BLAST+ not installed")
class TestPipelineBlast(unittest.TestCase):
    def test_epfind_runs_blastp(self):
        result = epfind(PEPTIDES)
        self.assertEqual(len(result.epitope_key), 1)
        self.assertIsNotNone(result.blast_version)


class TestCli(unittest.TestCase):
    def test_cli_run_with_fixture(self):
        with tempfile.TemporaryDirectory() as d:
            fasta = Path(d) / "peps.fasta"
            fasta.write_text(
                "".join(f">{n}\n{s}\n" for n, s in PEPTIDES)
            )
            out = Path(d) / "out"
            rc = cli_main([
                "run", str(fasta), "-o", str(out),
                "--blast-output", str(FIXTURES / "synthetic_blast.tsv"),
            ])
            self.assertEqual(rc, 0)
            self.assertTrue((out / "epitopeKey.csv").exists())


if __name__ == "__main__":
    unittest.main()
