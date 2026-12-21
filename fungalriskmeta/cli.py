"""CLI for the EukDetect2/AFR/VF workflow and standalone AFR screening."""
from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import Optional, Sequence

from .translated_afr import run_translated_afr


def setup_logging(verbosity: int) -> None:
    level = logging.WARNING
    if verbosity == 1:
        level = logging.INFO
    elif verbosity >= 2:
        level = logging.DEBUG
    logging.basicConfig(
        level=level,
        format="%(asctime)s [%(levelname)s] %(name)s - %(message)s",
    )



def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Standalone AFR sequence screening; use option-first arguments for the complete EukDetect2/AFR/VF workflow.")
    parser.add_argument("-v", "--verbose", action="count", default=0, help="Increase log verbosity (-v, -vv).")
    subparsers = parser.add_subparsers(dest="command", required=True)

    translated_p = subparsers.add_parser(
        "translated-amr",
        help="Detect known protein-level AFR-associated substitutions directly from short reads with DIAMOND blastx.",
    )
    translated_p.add_argument("--reads1", help="FASTQ R1 file.")
    translated_p.add_argument("--reads2", help="FASTQ R2 file.")
    translated_p.add_argument("--single", help="Single-end FASTQ file.")
    translated_p.add_argument(
        "--alignment",
        nargs="*",
        default=None,
        help="Precomputed DIAMOND tabular alignment(s) for parser-only mode.",
    )
    translated_p.add_argument(
        "--db",
        required=True,
        help="AFR reference directory containing afr_grouped_targets.faa, species_gene_manifest.tsv and protein_mutations.tsv.",
    )
    translated_p.add_argument("--outdir", required=True, help="Output directory for translated AFR tables.")
    translated_p.add_argument("--sample", required=True, help="Sample name for output tables.")
    translated_p.add_argument("--threads", type=int, default=4, help="DIAMOND threads (default: 4).")
    translated_p.add_argument(
        "--min-orf",
        type=int,
        default=40,
        dest="min_orf",
        help="DIAMOND minimum ORF length in amino acids (default: 40; suitable for 150-bp reads).",
    )
    translated_p.add_argument(
        "--min-query-cover",
        type=float,
        default=50.0,
        dest="min_query_cover",
        help="DIAMOND initial-screen minimum query coverage percent (default: 50).",
    )
    translated_p.add_argument(
        "--min-pident",
        type=float,
        default=70.0,
        dest="min_pident",
        help="DIAMOND initial-screen minimum percent identity (default: 70).",
    )
    translated_p.add_argument("--evalue", default="1e-5", help="DIAMOND e-value threshold.")
    translated_p.add_argument(
        "--near-best-percent",
        type=float,
        default=5.0,
        help=(
            "Retain mutation-bearing targets whose bit score is within this percentage of the "
            "best target for each read end (default: 5, equivalent to >=95%% of the best score)."
        ),
    )
    translated_p.add_argument(
        "--strict-min-pident",
        type=float,
        default=80.0,
        help="Minimum identity for a translated read to support a scored mutation (default: 80).",
    )
    translated_p.add_argument(
        "--strict-min-alignment-aa",
        type=int,
        default=30,
        help="Minimum aligned amino-acid length for strict translated support (default: 30).",
    )
    translated_p.add_argument(
        "--strict-min-bitscore",
        type=float,
        default=50.0,
        help="Minimum bit score for strict translated support (default: 50).",
    )
    translated_p.add_argument(
        "--diamond-bin",
        dest="diamond_bin",
        help="Optional path to the DIAMOND executable; also accepts DIAMOND environment variable.",
    )
    translated_p.add_argument(
        "--force-makedb",
        action="store_true",
        dest="force_makedb",
        help="Rebuild the AFR DIAMOND index in the result directory even if it exists.",
    )
    translated_p.add_argument(
        "--discard-alignments",
        action="store_true",
        dest="discard_alignments",
        help="Remove generated DIAMOND alignment files after parsing.",
    )
    translated_p.set_defaults(func=cmd_translated_afr)


    return parser


def cmd_translated_afr(args: argparse.Namespace) -> int:
    if args.alignment:
        if args.reads1 or args.reads2 or args.single:
            raise SystemExit("--alignment parser-only mode cannot be combined with read inputs.")
    elif args.single:
        if args.reads1 or args.reads2:
            raise SystemExit("--single cannot be combined with --reads1/--reads2.")
    elif not (args.reads1 and args.reads2):
        raise SystemExit("Provide either --single, both --reads1/--reads2, or --alignment.")

    paths = run_translated_afr(
        reads1=Path(args.reads1) if args.reads1 else None,
        reads2=Path(args.reads2) if args.reads2 else None,
        single=Path(args.single) if args.single else None,
        db_dir=Path(args.db),
        outdir=Path(args.outdir),
        sample=args.sample,
        threads=args.threads,
        min_orf=args.min_orf,
        min_query_cover=args.min_query_cover,
        min_pident=args.min_pident,
        evalue=args.evalue,
        force_makedb=args.force_makedb,
        keep_alignments=not args.discard_alignments,
        alignment_files=[Path(path) for path in args.alignment] if args.alignment else None,
        diamond_bin=args.diamond_bin,
        strict_min_pident=args.strict_min_pident,
        strict_min_alignment_aa=args.strict_min_alignment_aa,
        strict_min_bitscore=args.strict_min_bitscore,
        near_best_percent=args.near_best_percent,
    )
    logger = logging.getLogger("fungalriskmeta.cli")
    logger.info("Translated AFR hits: %s", paths.get("hits"))
    logger.info("Translated AFR summary: %s", paths.get("summary"))
    return 0



def main(argv: Optional[Sequence[str]] = None) -> int:
    import sys
    values = list(sys.argv[1:] if argv is None else argv)
    first = next((x for x in values if x not in ("-v", "-vv", "--verbose")), "")
    if not first or first.startswith("-"):
        from .workflow import main as workflow_main
        return workflow_main(values)
    parser = build_parser()
    args = parser.parse_args(values)
    setup_logging(args.verbose)
    return args.func(args)


__all__ = ["main", "build_parser"]
