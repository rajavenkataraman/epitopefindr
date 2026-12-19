import os
import tempfile
import unittest

from epitopefindr.msa import (
    align_sequences, consensus_sequence, group_msa, information_content,
    position_frequencies,
)


class TestAlign(unittest.TestCase):
    def test_identical_and_single(self):
        self.assertEqual(align_sequences(["WEHD"]), ["WEHD"])
        self.assertEqual(align_sequences(["WEHD", "WEHD"]), ["WEHD", "WEHD"])
        self.assertEqual(align_sequences([]), [])

    def test_gap_inserted_for_deletion(self):
        aligned = align_sequences(["ACDEFG", "ACDFG"])
        self.assertEqual(len({len(r) for r in aligned}), 1)
        self.assertEqual(aligned[0].replace("-", ""), "ACDEFG")
        self.assertEqual(aligned[1].replace("-", ""), "ACDFG")
        self.assertIn("-", aligned[1])

    def test_input_order_preserved_with_duplicates(self):
        aligned = align_sequences(["YEHD", "WEHD", "WEHD"])
        self.assertEqual(aligned[1], aligned[2])
        self.assertTrue(aligned[0].endswith("EHD"))

    def test_deterministic(self):
        seqs = ["DCADGSDE", "DCTDGSDE", "AAAAWEHD", "DCADGSDE"]
        self.assertEqual(align_sequences(seqs), align_sequences(seqs))


class TestConsensus(unittest.TestCase):
    def test_upperlower_thresholds(self):
        # col1: W 2/3 = 67% -> lowercase at thresh (100, 49)
        self.assertEqual(consensus_sequence(["WEHD", "WEHD", "YEHD"]), "wEHD")
        # stricter lower threshold drops it to '-'
        self.assertEqual(
            consensus_sequence(["WEHD", "WEHD", "YEHD"], thresh=(100, 70)),
            "-EHD")
        self.assertEqual(
            consensus_sequence(["WEHD", "YEHD"], thresh=(50, 49)), "WEHD")

    def test_majority_and_gap_columns(self):
        self.assertEqual(
            consensus_sequence(["ACD", "AYD", "ACD"], "majority"), "ACD")
        self.assertEqual(
            consensus_sequence(["ACD", "AYD"], "majority"), "AXD")
        self.assertEqual(consensus_sequence(["A-D", "A-D", "ACD"]), "A-D")

    def test_unaligned_rows_rejected(self):
        with self.assertRaises(ValueError):
            consensus_sequence(["ACD", "AC"])


class TestFrequencies(unittest.TestCase):
    def test_position_frequencies_weighted(self):
        freqs = position_frequencies(["AD", "GD"], weights=[3.0, 1.0])
        self.assertAlmostEqual(freqs[0]["A"], 0.75)
        self.assertAlmostEqual(freqs[1]["D"], 1.0)

    def test_information_content(self):
        conserved = position_frequencies(["D", "D", "D"])
        self.assertAlmostEqual(information_content(conserved)[0], 4.3219,
                               places=3)
        uniform = [{aa: 1 / 20 for aa in "ACDEFGHIKLMNPQRSTVWY"}]
        self.assertAlmostEqual(information_content(uniform)[0], 0.0, places=9)


class TestGroupMSA(unittest.TestCase):
    ROWS = [
        {"ID": "a.1.4", "Seq": "WEHD", "Group": 1},
        {"ID": "b.1.4", "Seq": "YEHD", "Group": 1},
        {"ID": "c.1.4", "Seq": "DEVD", "Group": 2},
        {"ID": "d.1.4", "Seq": "AAAA", "Group": None},   # R: broke groupMSA
        {"ID": "e.1.4", "Seq": "CCCC", "Group": "NA"},
    ]

    def test_na_groups_skipped_and_counted(self):
        result = group_msa(self.ROWS)
        self.assertEqual(result.n_ungrouped, 2)
        self.assertEqual([g.group for g in result.groups], [1, 2])
        # W/Y tie at 50%: lowercase modal residue (thresh 100/49)
        self.assertEqual(result.consensus_by_group()[1], "wEHD")
        # singleton group below min_groupsize: consensus kept, not printed
        self.assertFalse(result.groups[1].printed)

    def test_writes_consensus_and_logo(self):
        try:
            import matplotlib  # noqa: F401
        except ImportError:
            self.skipTest("matplotlib not installed")
        with tempfile.TemporaryDirectory() as tmp:
            result = group_msa(self.ROWS, output_dir=tmp)
            with open(os.path.join(tmp, "consensusSequences.txt")) as fh:
                self.assertEqual(fh.read().splitlines(), ["wEHD", "DEVD"])
            logo = result.groups[0].logo_path
            self.assertTrue(logo and os.path.getsize(logo) > 0)
            self.assertIsNone(result.groups[1].logo_path)


if __name__ == "__main__":
    unittest.main()
