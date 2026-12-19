"""Command-line interface: ``epitopefindr run peptides.fasta -o out/``."""

from __future__ import annotations

import argparse
import sys

from . import __version__
from .core import epfind
from .motif import MotifPattern, score_motifs_csv
from .msa import group_msa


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
                     help="minimum group size for MSA logo figures")
    run.add_argument("--min-consensus-pos", type=int, default=1,
                     help="minimum uppercase consensus positions for a logo")
    run.add_argument("--no-msa", action="store_true",
                     help="skip MSA consensus/logos (msa_consensus = NA)")
    run.add_argument("--blast-output",
                     help="recorded blastp outfmt-6 output to use "
                          "instead of running BLAST+")
    run.add_argument("--delete-intermediates", action="store_true",
                     help="delete intermediate_files/ after the run")
    run.add_argument("-v", "--verbose", action="store_true")

    ms = sub.add_parser("motif-score",
                        help="score motifs vs no-protease mock abundance")
    ms.add_argument("counts_csv",
                    help="CSV with sequence, mock and protease count columns")
    ms.add_argument("--motif", action="append", required=True,
                    help="regex motif, repeatable (e.g. --motif WEHD)")
    ms.add_argument("--mock-cols", default="mock",
                    help="comma-separated mock column names")
    ms.add_argument("--protease-cols", default="protease",
                    help="comma-separated protease column names")
    ms.add_argument("--permutations", type=int, default=200)
    gm = sub.add_parser("group-msa",
                        help="MSA consensus + logos for a groups CSV "
                             "(ID,Seq,Group columns, as in groups.csv)")
    gm.add_argument("groups_csv")
    gm.add_argument("-o", "--output-dir", required=True)
    gm.add_argument("--min-groupsize", type=int, default=2)
    gm.add_argument("--min-consensus-pos", type=int, default=1)
    gm.add_argument("--consensus-type", choices=["upperlower", "majority"],
                    default="upperlower")
    ms.add_argument("--derived-from-same-data", action="store_true",
                    help="label scores descriptive (selection bias)")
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
                msa=not args.no_msa,
                min_consensus_pos=args.min_consensus_pos,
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
    if args.command == "group-msa":
        import csv
        with open(args.groups_csv, newline="") as fh:
            rows = [{"ID": r["ID"], "Seq": r["Seq"],
                     "Group": None if r["Group"] in ("", "NA") else int(r["Group"])}
                    for r in csv.DictReader(fh)]
        result = group_msa(rows, output_dir=args.output_dir,
                           min_groupsize=args.min_groupsize,
                           min_consensus_pos=args.min_consensus_pos,
                           consensus_type=args.consensus_type)
        for g in result.groups:
            print(f"group {g.group}\tn={g.size}\t{g.consensus}"
                  f"\tlogo={g.logo_path or '-'}")
        if result.n_ungrouped:
            print(f"skipped {result.n_ungrouped} ungrouped (NA) rows",
                  file=sys.stderr)
        return 0
    if args.command == "motif-score":
        motifs = [MotifPattern(m) for m in args.motif]
        results = score_motifs_csv(
            args.counts_csv, motifs,
            mock_cols=tuple(args.mock_cols.split(",")),
            protease_cols=tuple(args.protease_cols.split(",")),
            n_permutations=args.permutations,
            derived_from_same_data=args.derived_from_same_data)
        print("motif,score,unweighted_log2,prevalence,n_matching,p_value,q_value,descriptive_only")
        for r in results:
            print(f"{r.name},{r.score:.3f},{r.unweighted_log2:.3f},"
                  f"{r.prevalence:.4f},{r.n_matching},{r.p_value:.4f},"
                  f"{r.q_value:.4f},{r.descriptive_only}")
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
