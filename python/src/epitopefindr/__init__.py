"""epitopefindr: minimal overlaps from BLAST alignments.

Python port of the R package epitopefindr by Brandon Sie, Ben Larman,
Daniel Monaco and Athena Chen (GPL-3). Phase 1: core pipeline
(FASTA -> self-BLASTp -> minimal-overlap trimming -> grouping ->
finalAlignments/epitopeKey/epitopeSummary tables). MSA consensus and
sequence-logo figures are Phase 2.
"""

from .core import EpfindResult, epFind2, epfind

__version__ = "0.1.0"
__all__ = ["epfind", "epFind2", "EpfindResult", "__version__"]
