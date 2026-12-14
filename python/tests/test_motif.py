import unittest

from epitopefindr.motif import MotifPattern, PWM, bh_qvalues, score_motifs


class TestMotifScoring(unittest.TestCase):
    def setUp(self):
        # 100 peptides, 10 carry WEHD; mock uniform, protease enriches WEHD 8x
        self.seqs = [f"AAAAWEHD{'A'*i}" for i in range(10)] + \
                    [f"CCCCCCCC{'C'*i}" for i in range(90)]
        self.mock = [10.0 + (i % 7) for i in range(100)]
        self.prot = [80.0] * 10 + [10.0] * 90

    def test_enriched_motif_scores_positive(self):
        [r] = score_motifs(self.seqs, self.mock, self.prot,
                           [MotifPattern("WEHD")], n_permutations=99)
        self.assertGreater(r.score, 2.0)
        self.assertEqual(r.n_matching, 10)
        self.assertLess(r.p_value, 0.05)

    def test_absent_motif_scores_near_zero_or_negative(self):
        [r] = score_motifs(self.seqs, self.mock, self.prot,
                           [MotifPattern("PXHD")], n_permutations=19)
        self.assertEqual(r.n_matching, 0)
        self.assertLessEqual(r.score, 0.0)

    def test_per_replicate_and_descriptive_label(self):
        [r] = score_motifs(self.seqs, self.mock, self.prot,
                           [MotifPattern("[WY]EHD", name="canonical")],
                           protease_replicates=[self.prot, self.mock],
                           n_permutations=19, derived_from_same_data=True)
        self.assertEqual(len(r.per_replicate_scores), 2)
        self.assertGreater(r.per_replicate_scores[0], 2.0)
        self.assertAlmostEqual(r.per_replicate_scores[1], 0.0, places=6)
        self.assertTrue(r.descriptive_only)

    def test_pwm_from_fragments(self):
        pwm = PWM.from_fragments(["WEHD", "WEHD", "WLHD", "WEHD"])
        self.assertTrue(pwm.matches("AAAAWEHDAAAA"))
        self.assertFalse(pwm.matches("CCCCCCCCCCCC"))

    def test_bh_qvalues_monotone(self):
        q = bh_qvalues([0.001, 0.01, 0.5])
        self.assertLessEqual(q[0], q[1])
        self.assertLessEqual(q[1], q[2])
        self.assertTrue(all(0 <= x <= 1 for x in q))


if __name__ == "__main__":
    unittest.main()
