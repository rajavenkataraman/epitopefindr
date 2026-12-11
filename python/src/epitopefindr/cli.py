"""Command-line interface: ``epitopefindr run peptides.fasta -o out/``."""

from __future__ import annotations

import argparse
import sys

from . import __version__
from .core import epfind


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="epitopefindr",
        description=(
            "Identify minimal-overlap epitopes among peptide sequences "
            "from self-BLASTp alignments (Python port of the R package "
            "by Brandon Sie et al.)."
        ),
    )
    parser.add_argument("--version", action="version",
                        version=f"epitopefindr {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    run = sub.add_parser("run", help="run the epitope-finding pipeline")
    run.add_argument("fasta", help="input peptide FASTA file")
    run.add_argument("-o", "--output-dir", required=True,
                     help="output directory")
    run.add_argument("--e-thresh", type=float, default=0.01,
                     help="maximum BLAST E-value (default 0.01)")
    run.add_argument("--aln-size", type=int, default=7,
                     help="minimum alignment length (default 7)")
    run.add_argument("--g-method", choices=["any", "all", "any-old"],
                     default="any", help="grouping mode (default any)")
    run.add_argument("--min-groupsize", type=int, default=2,
                     help="minimum group size for MSA figures (Phase 2)")
    run.add_argument("--blast-output",
                     help="recorded blastp outfmt-6 output to use "
                          "instead of running BLAST+")
    run.add_argument("--delete-intermediates", action="store_true",
                     help="delete intermediate_files/ after the run")
    run.add_argument("-v", "--verbose", action="store_true")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.command == "run":
        try:
            result = epfind(
                args.fasta,
                args.output_dir,
                e_thresh=args.e_thresh,
                g_method=args.g_method,
                aln_size=args.aln_size,
                min_groupsize=args.min_groupsize,
                blast_output=args.blast_output,
                delete_intermediates=args.delete_intermediates,
                verbose=args.verbose,
            )
        except (ValueError, RuntimeError) as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 1
        print(
            f"{len(result.epitopes)} epitope sequences, "
            f"{len(result.epitope_key)} groups, "
            f"{len(result.final_alignments)} final alignments "
            f"-> {args.output_dir}"
        )
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
