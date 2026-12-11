import unittest

from epitopefindr.blast import Alignment, num_alignments
from epitopefindr.epitopes import choose_index, index_epitopes
from epitopefindr.intervals import find_overlaps, is_overlapping, overlap_length


class TestIntervals(unittest.TestCase):
    def test_overlap_length_inclusive(self):
        self.assertEqual(overlap_length((1, 10), (5, 20)), 6)
        self.assertEqual(overlap_length((1, 10), (11, 20)), 0)
        self.assertEqual(overlap_length((1, 10), (10, 20)), 1)

    def test_find_overlaps_minoverlap(self):
        query = [(1, 20)]
        subject = [(1, 20), (15, 30), (14, 30), (30, 40)]
        self.assertEqual(find_overlaps(query, subject, 7), [[0, 2]])
        self.assertEqual(is_overlapping((1, 20), subject, 7), [0, 2])


def aln(q, s, qs, qe, ss, se, qseq="", sseq=""):
    return Alignment(qID=q, sID=s, Gaps=0, qStart=qs, qEnd=qe,
                     sStart=ss, sEnd=se, E=1e-9, Bits=50.0,
                     qSeq=qseq, sSeq=sseq)


class TestChooseIndex(unittest.TestCase):
    def test_fewest_alignments_first(self):
        rows = num_alignments([
            aln("a", "b", 1, 20, 1, 20), aln("a", "c", 1, 20, 1, 20),
            aln("b", "a", 1, 20, 1, 20), aln("c", "a", 1, 20, 1, 20),
            aln("d.1.9", "a", 1, 9, 1, 9),
        ])
        # b and c tie at 1; b appears first. Epitope fragment d ignored.
        self.assertEqual(choose_index(rows), "b")


class TestIndexEpitopes(unittest.TestCase):
    def test_minimal_overlap_epitope(self):
        # Index peptide x aligns to y over 1-20 and to z over 10-29;
        # the two alignments overlap by 11, so the minimal epitope
        # covering both is their intersection 10-20.
        xseq = "A" * 40
        rows = num_alignments([
            aln("x", "y", 1, 20, 1, 20, xseq, "A" * 40),
            aln("x", "z", 10, 29, 1, 20, xseq, "A" * 40),
            aln("y", "x", 1, 20, 1, 20, "A" * 40, xseq),
            aln("z", "x", 1, 20, 10, 29, "A" * 40, xseq),
        ])
        blast, indexep = index_epitopes(rows, "x", aln_size=7)
        self.assertEqual(indexep, [("x.10.20", "A" * 11)])
        # x rows trimmed to the epitope interval.
        x_rows = {(r.qID, r.sID, r.qStart, r.qEnd) for r in blast
                  if r.qID == "x"}
        self.assertEqual(x_rows, {("x", "y", 10, 20), ("x", "z", 10, 20)})

    def test_disjoint_alignments_kept_whole(self):
        xseq = "A" * 60
        rows = num_alignments([
            aln("x", "y", 1, 15, 1, 15, xseq, "A" * 60),
            aln("x", "z", 40, 55, 1, 16, xseq, "A" * 60),
        ])
        _, indexep = index_epitopes(rows, "x", aln_size=7)
        self.assertEqual(
            indexep, [("x.1.15", "A" * 15), ("x.40.55", "A" * 16)]
        )


if __name__ == "__main__":
    unittest.main()
