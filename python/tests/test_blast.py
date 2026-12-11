import unittest

from epitopefindr.blast import (
    Alignment,
    decipher_gaps,
    parse_blast_output,
    prepare_blast,
    qs_swap,
    remove_small_aln,
    thresh_blast,
)


def aln(**kw):
    base = dict(qID="a", sID="b", Gaps=0, qStart=1, qEnd=20,
                sStart=1, sEnd=20, E=1e-5, Bits=40.0)
    base.update(kw)
    return Alignment(**base)


class TestParse(unittest.TestCase):
    def test_parse_with_aligned_strings(self):
        text = "a\tb\t90.0\t20\t2\t1\t1\t20\t3\t21\t1e-05\t40.5\tACDE-FGH\tACDEYFGH\n"
        rows = parse_blast_output(text)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0].Gaps, 1)
        self.assertEqual(rows[0].qAln, "ACDE-FGH")

    def test_parse_standard_12_columns(self):
        text = "a\tb\t100\t20\t0\t0\t1\t20\t1\t20\t0.0\t44\n"
        rows = parse_blast_output(text)
        self.assertEqual(rows[0].qAln, "")


class TestDecipherGaps(unittest.TestCase):
    def test_splits_into_ungapped_fragments(self):
        row = aln(Gaps=1, qStart=1, qEnd=7, sStart=3, sEnd=10,
                  qAln="ACDE-FGH", sAln="ACDEYFGH")
        frags = decipher_gaps([row])
        self.assertEqual(
            [(f.qStart, f.qEnd, f.sStart, f.sEnd, f.Gaps) for f in frags],
            [(1, 4, 3, 6, 0), (5, 7, 8, 10, 0)],
        )

    def test_ungapped_row_unchanged(self):
        row = aln()
        self.assertEqual(decipher_gaps([row]), [row])

    def test_gapped_row_without_strings_kept(self):
        row = aln(Gaps=2)
        self.assertEqual(decipher_gaps([row]), [row])


class TestPrepare(unittest.TestCase):
    def test_symmetrizes_and_removes_self(self):
        peps = [("a", "A" * 30), ("b", "A" * 30)]
        rows = [aln(), aln(qID="a", sID="a")]
        out = prepare_blast(rows, peps, aln_size=7)
        self.assertEqual({(r.qID, r.sID) for r in out}, {("a", "b"), ("b", "a")})
        self.assertTrue(all(r.qSeq == "A" * 30 for r in out))

    def test_thresh_is_strict(self):
        rows = [aln(E=0.01), aln(E=0.009)]
        self.assertEqual(len(thresh_blast(rows, 0.01)), 1)

    def test_remove_small(self):
        rows = [aln(qStart=1, qEnd=7), aln(qStart=1, qEnd=6)]
        self.assertEqual(len(remove_small_aln(rows, 7)), 1)

    def test_qs_swap(self):
        swapped = qs_swap([aln(qStart=2, qEnd=9, sStart=5, sEnd=12)])[0]
        self.assertEqual(
            (swapped.qID, swapped.sID, swapped.qStart, swapped.sEnd),
            ("b", "a", 5, 9),
        )


if __name__ == "__main__":
    unittest.main()
