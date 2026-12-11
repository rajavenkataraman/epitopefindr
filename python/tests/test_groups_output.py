import unittest

from epitopefindr.blast import Alignment
from epitopefindr.groups import index_groups
from epitopefindr.output import output_tables


def aln(q, s, qs=1, qe=10, ss=1, se=10):
    return Alignment(qID=q, sID=s, Gaps=0, qStart=qs, qEnd=qe,
                     sStart=ss, sEnd=se, E=1e-9, Bits=50.0)


EPITOPES = [
    ("a.1.10", "A" * 10), ("b.1.10", "A" * 10),
    ("c.1.10", "A" * 10), ("d.1.10", "A" * 10),
    ("e.1.10", "A" * 10),
]
# a-b, b-c chain; d-e pair. a does not align c directly.
BLAST = [
    aln("a", "b"), aln("b", "a"), aln("b", "c"), aln("c", "b"),
    aln("d", "e"), aln("e", "d"),
]


class TestIndexGroups(unittest.TestCase):
    def test_any_groups_are_components(self):
        rows = index_groups(BLAST, EPITOPES, mode="any", aln_size=7)
        by_group = {}
        for r in rows:
            by_group.setdefault(r["Group"], set()).add(r["ID"])
        self.assertEqual(
            by_group,
            {1: {"a.1.10", "b.1.10", "c.1.10"}, 2: {"d.1.10", "e.1.10"}},
        )

    def test_all_groups_are_cliques(self):
        rows = index_groups(BLAST, EPITOPES, mode="all", aln_size=7)
        by_group = {}
        for r in rows:
            by_group.setdefault(r["Group"], set()).add(r["ID"])
        # a-b-c is not a clique, so it subdivides; no group contains
        # both a and c.
        for members in by_group.values():
            self.assertFalse({"a.1.10", "c.1.10"} <= members)
        self.assertIn({"d.1.10", "e.1.10"}, by_group.values())

    def test_singleton_epitope_dropped(self):
        rows = index_groups(BLAST, EPITOPES + [("f.1.10", "A" * 10)],
                            mode="any", aln_size=7)
        self.assertNotIn("f.1.10", {r["ID"] for r in rows})


class TestOutputTables(unittest.TestCase):
    def test_key_and_summary_with_singleton(self):
        groups = index_groups(BLAST, EPITOPES, mode="any", aln_size=7)
        initial = [(n.split(".")[0], "A" * 20) for n, _ in EPITOPES]
        initial.append(("solo", "T" * 18))
        key, summary = output_tables(BLAST, initial, groups)
        self.assertEqual(
            [(k["group_number"], k["group_size"]) for k in key],
            [(1, 3), (2, 2)],
        )
        self.assertTrue(all(k["msa_consensus"] is None for k in key))
        self.assertEqual(summary["columns"], ["id", "1", "2", "<NA>"])
        rows = {r["id"]: r for r in summary["rows"]}
        self.assertEqual(rows["a"]["1"], "1_10")
        self.assertEqual(rows["solo"]["<NA>"], "1_18")
        self.assertEqual(rows["solo"]["1"], "")


if __name__ == "__main__":
    unittest.main()
