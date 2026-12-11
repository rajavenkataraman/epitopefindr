import unittest

from epitopefindr.fasta import (
    merge_fasta_duplicates,
    read_fasta,
    rename_fasta,
    tidy_fasta,
    unmerge_fasta_duplicates,
)


class TestTidyFasta(unittest.TestCase):
    def test_coerces_names_and_sequences(self):
        out = tidy_fasta([
            ("Virus A (type 1)_123", "ACDE.FGH*"),
            ("Virus_B", "ACDE"),
        ])
        self.assertEqual(out[0], ("Virus-A-type-1-123", "ACDE"))
        self.assertEqual(out[1], ("Virus-B", "ACDE"))

    def test_duplicate_names_rejected(self):
        with self.assertRaises(ValueError):
            tidy_fasta([("a", "ACDE"), ("a", "ACDE")])

    def test_names_colliding_after_tidy_rejected(self):
        with self.assertRaises(ValueError):
            tidy_fasta([("a b", "ACDE"), ("a-b", "ACDE")])

    def test_ten_underscores_rejected(self):
        with self.assertRaises(ValueError):
            tidy_fasta([("a__________b", "ACDE")])


class TestMergeUnmerge(unittest.TestCase):
    def test_round_trip(self):
        peps = [("a.1.7", "ACDEFGH"), ("b.2.8", "ACDEFGH"), ("c.1.7", "TTTTTTT")]
        merged = merge_fasta_duplicates(peps)
        self.assertEqual(merged[0][0], "a.1.7__________b.2.8")
        self.assertEqual(len(merged), 2)
        self.assertEqual(unmerge_fasta_duplicates(merged), peps)

    def test_exact_duplicates_collapsed(self):
        peps = [("a", "ACDE"), ("a", "ACDE")]
        self.assertEqual(merge_fasta_duplicates(peps), [("a", "ACDE")])


class TestRenameFasta(unittest.TestCase):
    def test_restores_original_names(self):
        name_map = [("Virus A_1", "Virus-A-1"), ("Virus B_2", "Virus-B-2")]
        epitopes = [("Virus-A-1.3.9__________Virus-B-2.1.7", "ACDEFGH")]
        out = rename_fasta(epitopes, name_map)
        self.assertEqual(
            out,
            [("Virus A_1.3.9", "ACDEFGH"), ("Virus B_2.1.7", "ACDEFGH")],
        )


class TestReadFasta(unittest.TestCase):
    def test_fixture_has_159_peptides(self):
        from pathlib import Path

        path = Path(__file__).parent / "fixtures" / "pairwise_viral_hits.fasta"
        peps = read_fasta(path)
        self.assertEqual(len(peps), 159)
        self.assertEqual(len({n for n, _ in peps}), 159)


if __name__ == "__main__":
    unittest.main()
