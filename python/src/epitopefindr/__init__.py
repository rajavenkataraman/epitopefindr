"""epitopefindr: minimal overlaps from BLAST alignments.

Python port of the R package epitopefindr by Brandon Sie, Ben Larman,
Daniel Monaco and Athena Chen (GPL-3). Phase 1: core pipeline
(FASTA -> self-BLASTp -> minimal-overlap trimming -> grouping ->
finalAlignments/epitopeKey/epitopeSummary tables). Phase 2: MSA
consensus sequences and sequence-logo figures (``epitopefindr.msa``,
replacing the R groupMSA LaTeX/pdftk chain with PNG logos).
"""

from .core import EpfindResult, epFind2, epfind
from .motif import MotifPattern, MotifScore, PWM, score_motifs, score_motifs_csv
from .msa import (GroupMSA, GroupMSAResult, align_sequences,
                  consensus_sequence, group_msa, plot_enrichment_logo,
                  plot_logo, position_frequencies)

__version__ = "0.2.0"
__all__ = ["epfind", "epFind2", "EpfindResult", "MotifPattern", "MotifScore",
           "PWM", "score_motifs", "score_motifs_csv", "align_sequences",
           "consensus_sequence", "group_msa", "GroupMSA", "GroupMSAResult",
           "position_frequencies", "plot_logo", "plot_enrichment_logo",
           "__version__"]
