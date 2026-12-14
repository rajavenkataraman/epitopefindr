"""Motif enrichment scoring against no-protease (mock) abundance.

Design (SEPARATE reanalysis, 2026-12): a motif's score is how much
more of the protease-sample count mass it carries than expected from
its share of mock counts:

    score = log2( (protease motif share) / (mock motif share) )

with a pseudocount on shares. Also reported: unweighted peptide-level
enrichment, per-replicate scores, and a permutation p-value obtained
by shuffling motif labels within mock-abundance bins (raw read-count
Fisher tests are anti-conservative under PCR overdispersion).
Benjamini-Hochberg q-values are computed across motifs.

Selection-bias guard: a motif derived from hits and scored on the
same data is inflated. Pass ``derived_from_same_data=True`` (or use
held-out replicates) and the result is labelled descriptive.
"""
from __future__ import annotations

import csv
import math
import random
import re
from dataclasses import dataclass, field

AA = "ACDEFGHIKLMNPQRSTVWY"


@dataclass
class MotifPattern:
    """Regex motif, e.g. MotifPattern('DC.D.SDE') or '[WYFL]E[HTA]D'."""
    pattern: str
    name: str = ""

    def __post_init__(self):
        self.name = self.name or self.pattern
        self._re = re.compile(self.pattern)

    def matches(self, seq: str) -> bool:
        return self._re.search(seq.upper()) is not None


@dataclass
class PWM:
    """Position weight matrix: list of {aa: probability} dicts.

    A sequence matches if its best window log-odds score (vs uniform
    background) is >= threshold (bits). Build from aligned fragments
    with PWM.from_fragments().
    """
    matrix: list[dict[str, float]]
    threshold: float = 0.0
    name: str = "PWM"

    @classmethod
    def from_fragments(cls, fragments, pseudocount=0.5, threshold=None,
                       name="PWM"):
        frags = [f.upper() for f in fragments if f]
        if not frags:
            raise ValueError("no fragments")
        width = min(len(f) for f in frags)
        matrix = []
        for i in range(width):
            counts = {a: pseudocount for a in AA}
            for f in frags:
                if f[i] in counts:
                    counts[f[i]] += 1
            total = sum(counts.values())
            matrix.append({a: c / total for a, c in counts.items()})
        pwm = cls(matrix=matrix, name=name)
        if threshold is None:
            scores = sorted(pwm.best_score(f) for f in frags)
            threshold = scores[len(scores) // 4]  # lower quartile
        pwm.threshold = threshold
        return pwm

    def best_score(self, seq: str) -> float:
        seq = seq.upper()
        width = len(self.matrix)
        if len(seq) < width:
            return -math.inf
        best = -math.inf
        for start in range(len(seq) - width + 1):
            score = 0.0
            for i, col in enumerate(self.matrix):
                p = col.get(seq[start + i], 1e-6)
                score += math.log2(p / (1 / len(AA)))
            best = max(best, score)
        return best

    def matches(self, seq: str) -> bool:
        return self.best_score(seq) >= self.threshold


@dataclass
class MotifScore:
    name: str
    score: float                 # abundance-weighted log2 enrichment
    unweighted_log2: float       # peptide-level log2 enrichment
    prevalence: float            # fraction of library peptides matching
    n_matching: int
    mock_share: float
    protease_share: float
    per_replicate_scores: list[float] = field(default_factory=list)
    p_value: float = math.nan
    q_value: float = math.nan
    descriptive_only: bool = False


def _share(counts, mask):
    total = sum(counts)
    return (sum(c for c, m in zip(counts, mask) if m) / total) if total else 0.0


def _log2_ratio(a, b, pseudocount=1e-6):
    return math.log2((a + pseudocount) / (b + pseudocount))


def bh_qvalues(pvals):
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [1.0] * n
    prev = 1.0
    for rank, i in enumerate(reversed(order)):
        prev = min(prev, pvals[i] * n / (n - rank))
        q[i] = min(1.0, prev)
    return q


def score_motifs(sequences, mock_counts, protease_counts, motifs,
                 protease_replicates=None, n_permutations=200,
                 n_bins=10, seed=1, derived_from_same_data=False):
    """Score motifs against mock abundance.

    sequences: list[str] library peptide sequences.
    mock_counts / protease_counts: list[float] aligned with sequences
        (summed or mean counts per peptide).
    motifs: list[MotifPattern | PWM].
    protease_replicates: optional list of count lists for per-replicate
        scores.
    Returns list[MotifScore] with BH q-values across motifs.
    """
    if not (len(sequences) == len(mock_counts) == len(protease_counts)):
        raise ValueError("sequences/mock/protease lengths differ")
    rng = random.Random(seed)
    # abundance bins by mock count quantile
    order = sorted(range(len(sequences)), key=lambda i: mock_counts[i])
    bins = [[] for _ in range(n_bins)]
    for rank, i in enumerate(order):
        bins[min(n_bins - 1, rank * n_bins // max(1, len(order)))].append(i)

    results = []
    for motif in motifs:
        mask = [motif.matches(s) for s in sequences]
        n_match = sum(mask)
        mock_share = _share(mock_counts, mask)
        prot_share = _share(protease_counts, mask)
        score = _log2_ratio(prot_share, mock_share)
        prevalence = n_match / len(sequences) if sequences else 0.0
        # unweighted: fraction of protease count-positive peptides matching
        pos = [i for i, c in enumerate(protease_counts) if c > 0]
        pos_frac = (sum(mask[i] for i in pos) / len(pos)) if pos else 0.0
        unweighted = _log2_ratio(pos_frac, prevalence)
        per_rep = []
        for rep in protease_replicates or []:
            per_rep.append(_log2_ratio(_share(rep, mask), mock_share))
        # permutation: shuffle mask within abundance bins
        exceed = 0
        for _ in range(n_permutations):
            perm_mask = [False] * len(sequences)
            for b in bins:
                labels = [mask[i] for i in b]
                rng.shuffle(labels)
                for i, lab in zip(b, labels):
                    perm_mask[i] = lab
            perm_score = _log2_ratio(_share(protease_counts, perm_mask),
                                     _share(mock_counts, perm_mask))
            if perm_score >= score:
                exceed += 1
        p = (exceed + 1) / (n_permutations + 1)
        results.append(MotifScore(
            name=motif.name, score=score, unweighted_log2=unweighted,
            prevalence=prevalence, n_matching=n_match,
            mock_share=mock_share, protease_share=prot_share,
            per_replicate_scores=per_rep, p_value=p,
            descriptive_only=derived_from_same_data))
    for r, q in zip(results, bh_qvalues([r.p_value for r in results])):
        r.q_value = q
    return results


def score_motifs_csv(counts_csv, motifs, sequence_col="sequence",
                     mock_cols=("mock",), protease_cols=("protease",),
                     **kwargs):
    """CSV wrapper: columns peptide_id, sequence, mock*, protease*."""
    with open(counts_csv, newline="") as fh:
        rows = list(csv.DictReader(fh))
    seqs = [r[sequence_col] for r in rows]
    mock = [sum(float(r[c] or 0) for c in mock_cols) for r in rows]
    prot = [sum(float(r[c] or 0) for c in protease_cols) for r in rows]
    reps = [[float(r[c] or 0) for r in rows] for c in protease_cols]
    return score_motifs(seqs, mock, prot, motifs,
                        protease_replicates=reps, **kwargs)
