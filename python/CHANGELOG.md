# Changelog — Python port

## 0.1.0 (Phase 1, 2026-12-11)

Initial Python port of epitopefindr R v1.1.31 (upstream
brandonsie/epitopefindr @ 7fc2da4), in `python/` on the
`python-rewrite` branch. Core pipeline only; MSA consensus/logo
figures (`groupMSA`) are Phase 2, so `msa_consensus` is `NA`.

### Intentional deviations from R behavior

1. **Gap splitting** (`decipherGaps`): fragments are derived from the
   BLAST alignment strings (`qseq`/`sseq` outfmt columns) instead of a
   ClustalW re-alignment via `msa::msaClustalW`, and **all** ungapped
   fragments are kept. R `decipherGaps_row()` returns from inside its
   fragment loop, so only the first fragment of each gapped alignment
   survives there. Rows from recorded BLAST output without alignment
   strings are kept unsplit.
2. **Grouping substring match** (`indexGroups`, mode `"any"`): R finds
   groups containing a member with `grep(x, groups, fixed=TRUE)`, a
   substring search that can false-match when one epitope id is a
   substring of another and merge unrelated groups. This port uses
   exact membership (connected components).
3. **Epitope key NA handling** (`outputTable`): R drops epitope-key
   rows whose `msa_consensus` is NA (`na.omit()`). With consensus not
   yet ported that would empty the key, so rows are kept with
   `msa_consensus = NA` until Phase 2.
4. **In-memory results**: `epfind()` returns the three tables (upstream
   TODO: "add return of the three spreadsheets") and `output_dir` is
   optional. R requires an output directory and returns nothing.
5. **BLAST invocation**: `makeblastdb`/`blastp` are called directly
   with blastp defaults (matching `rBLAST::predict` with no extra
   args), plus `qseq`/`sseq` output columns. BLAST+ version is
   recorded on the result object (`result.blast_version`).
6. **Summary row order**: `epitopeSummary.csv` rows are sorted by
   peptide id. (The 2019 golden file's row order and `_NA`-suffixed
   singleton ids come from a superseded `outputTable()`; current R
   behavior differs from the golden file itself.)

### Validation

AVARDA vignette data (159 peptides, `e_thresh=0.0001`), BLAST+ 2.12.0,
vs the 2019 golden CSVs: 882 vs 848 final alignments (intersection
654, Jaccard 0.61), 312 vs 295 epitope fragments (215 shared),
80 vs 76 groups (57 exact matches). Drift sources: R code changes
since the goldens were generated (2019), BLAST+ version, and
deviation 1 above. See `scripts/validate_avarda.py`.

## Unreleased

- Motif enrichment scoring (`epitopefindr.motif`): regex/PWM motifs,
  abundance-weighted log2 score vs no-protease mock share, unweighted
  enrichment, per-replicate scores, mock-abundance-bin permutation
  p-values, BH q-values, selection-bias (`descriptive_only`) labelling.
  CLI: `epitopefindr motif-score counts.csv --motif WEHD`.
