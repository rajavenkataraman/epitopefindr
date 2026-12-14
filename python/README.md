# epitopefindr (Python)

Minimal-overlap epitope identification from BLAST alignments: input a set
of peptides (e.g. PhIP-Seq enriched tiles), self-BLAST them, trim the
alignments to minimal overlapping intervals, and group the resulting
epitope fragments.

This is a Python port of the R package
[epitopefindr](https://github.com/brandonsie/epitopefindr) by **Brandon
Sie, Ben Larman, Daniel Monaco and Athena Chen**, developed in the
`python-rewrite` branch of this fork. The R package in the repository
root is unchanged. License: **GPL-3**, same as upstream (see `LICENSE`).

## Status: Phase 1 (core pipeline)

Implemented:

- FASTA input, name tidying, duplicate-sequence merging
- Self-BLASTp via direct `makeblastdb`/`blastp` subprocess calls
  (no rBLAST/Bioconductor dependency; Python stdlib only)
- Minimal-overlap trimming (`indexEpitopes` cycle, ported
  statement-by-statement)
- Grouping, `g_method="any"` (inclusive) and `"all"` (exclusive)
- `finalAlignments.csv`, `epitopeKey.csv`, `epitopeSummary.csv` output,
  plus `intermediate_files/` mirroring the R package
- Python API returning the tables in memory, and a CLI

Not yet ported (Phase 2): MSA consensus sequences and sequence-logo
figures (`groupMSA`). Until then `msa_consensus` in `epitopeKey.csv` is
`NA`, and `min_groupsize`/`min_consensus_pos` are accepted but only
affect figure printing in R, so they do not change the tables.

Intentional deviations from R behavior (bug fixes) are listed in
`CHANGELOG.md`.

## Requirements

- Python >= 3.11
- NCBI BLAST+ (`blastp`, `makeblastdb`) on `PATH`, unless recorded
  BLAST output is supplied via `blast_output=`

## Install (from this branch)

```bash
pip install ./python        # from the repository root
# or, for development:
cd python && pip install -e .
```

Not yet published to PyPI.

## Usage

CLI:

```bash
epitopefindr run peptides.fasta -o out/
epitopefindr run peptides.fasta -o out/ --e-thresh 0.0001 --g-method any
```

Python API:

```python
from epitopefindr import epfind

result = epfind("peptides.fasta", "out/", e_thresh=0.0001)
result.final_alignments   # list of dicts
result.epitope_key        # group_number, group_size, msa_consensus
result.epitope_summary    # {"columns": [...], "rows": [...]}
result.groups             # epitope fragments with group assignments
```

Defaults mirror R `epfind()`: `e_thresh=0.01`, `aln_size=7`,
`g_method="any"`, `min_groupsize=2`, `min_consensus_pos=1`.
`output_dir=None` runs in memory only. `blast_output=path` replays
recorded `blastp -outfmt 6` output instead of running BLAST+ (used by
the test suite; the 12 standard columns are enough, the extra
`qseq`/`sseq` columns this package requests enable exact gap splitting).

## Tests and validation

```bash
cd python
PYTHONPATH=src python3 -m unittest discover -s tests -v
PYTHONPATH=src python3 scripts/validate_avarda.py
```

The validation script runs the AVARDA vignette dataset
(`pairwise_viral_hits`, 159 peptides) and compares against the R
package's golden CSVs in `../vignettes/AVARDA_vignette_data/`. Those
goldens date from 2019 and the R code has changed since, so the script
reports overlap metrics (alignment Jaccard, exact-match groups) rather
than expecting exact parity. With BLAST+ 2.12.0 on 2026-12-11:
882 vs 848 final alignments (Jaccard 0.61), 312 vs 295 epitope
fragments (215 shared), 80 vs 76 groups (57 exact matches).


## Motif scoring

Score how enriched a motif is in protease data relative to its
abundance in no-protease mock controls:

```python
from epitopefindr import MotifPattern, PWM, score_motifs
results = score_motifs(sequences, mock_counts, protease_counts,
                       [MotifPattern("WEHD"), MotifPattern("DC.D.SDE")])
```

Score = log2(protease count share / mock count share) for matching
peptides, with abundance-bin permutation p-values and BH q-values.
CLI: `epitopefindr motif-score counts.csv --motif WEHD --motif DC.D.SDE`
(CSV columns: `sequence`, `mock`, `protease`; see `--mock-cols` /
`--protease-cols` for replicates). Motifs derived from the same hits
being scored are inflated — pass `derived_from_same_data=True` /
`--derived-from-same-data` to label them descriptive, or score on
held-out replicates.
