#!/usr/bin/env python3
"""Verify debarcoded FASTQs have residual rapid-flank adapter rate below threshold."""

from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path

import pandas as pd
import sassy
from Bio.SeqIO.QualityIO import FastqGeneralIterator

RAPID_FLANK_SEQ = "GTTTTCGCATTTATCGTGAAACGCTTTCGCGTTTTTCGTGCGCCGCTTCA"


def _open_fastq(path: Path):
    with open(path, "rb") as probe:
        magic = probe.read(2)
    if magic == b"\x1f\x8b" or str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "rt", encoding="utf-8")


def _barcode_name_from_path(path: Path) -> str:
    name = path.name
    for suffix in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return path.stem


def check_fastq_residual_adapters(
    fastq_path: Path | str,
    pattern: bytes = RAPID_FLANK_SEQ.encode("ascii"),
    max_edit_dist: int = 8,
    searcher: sassy.Searcher | None = None,
) -> tuple[int, int]:
    """Return `(n_reads, n_residual_hits)` for one FASTQ using `sassy.Searcher`."""
    path = Path(fastq_path)
    active_searcher = searcher if searcher is not None else sassy.Searcher("dna", rc=True)
    n_reads = 0
    n_hits = 0
    with _open_fastq(path) as handle:
        for _title, seq, _qual in FastqGeneralIterator(handle):
            n_reads += 1
            seq_bytes = seq.upper().encode("ascii", errors="ignore")
            if seq_bytes and active_searcher.search(pattern, seq_bytes, max_edit_dist):
                n_hits += 1
    return n_reads, n_hits


def verify_debarcoded(
    fastq_paths: list[Path | str],
    out_tsv: Path | str,
    max_rate: float = 0.01,
    max_edit_dist: int = 8,
    pattern: str = RAPID_FLANK_SEQ,
) -> tuple[pd.DataFrame, bool]:
    """Scan debarcoded FASTQs, write `out_tsv`, and return `(df, passed)`."""
    pat_bytes = pattern.strip().upper().encode("ascii")
    searcher = sassy.Searcher("dna", rc=True)

    rows: list[dict] = []
    total_reads = 0
    total_hits = 0

    for fq in sorted((Path(p) for p in fastq_paths), key=lambda p: p.name):
        n_reads, n_hits = check_fastq_residual_adapters(
            fq, pattern=pat_bytes, max_edit_dist=max_edit_dist, searcher=searcher
        )
        total_reads += n_reads
        total_hits += n_hits
        rate = (n_hits / n_reads) if n_reads > 0 else 0.0
        rows.append(
            {
                "barcode": _barcode_name_from_path(fq),
                "n_reads": n_reads,
                "n_residual_hits": n_hits,
                "residual_rate": rate,
            }
        )

    overall_rate = (total_hits / total_reads) if total_reads > 0 else 0.0
    rows.append(
        {
            "barcode": "TOTAL",
            "n_reads": total_reads,
            "n_residual_hits": total_hits,
            "residual_rate": overall_rate,
        }
    )

    df = pd.DataFrame(
        rows, columns=["barcode", "n_reads", "n_residual_hits", "residual_rate"]
    )
    out_path = Path(out_tsv)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, sep="\t", index=False, lineterminator="\n")

    passed = overall_rate <= max_rate
    return df, passed


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Check debarcoded FASTQs for residual rapid-flank adapters using sassy."
    )
    parser.add_argument(
        "--fastqs",
        nargs="*",
        default=[],
        help="Input debarcoded FASTQ files",
    )
    parser.add_argument("--output", "-o", required=True, help="Output TSV report path")
    parser.add_argument(
        "--max-rate",
        type=float,
        default=0.01,
        help="Maximum allowed overall residual adapter rate (default: 0.01)",
    )
    parser.add_argument(
        "--max-edit-dist",
        type=int,
        default=8,
        help="Maximum Levenshtein edit distance k for sassy search (default: 8)",
    )
    parser.add_argument(
        "--pattern",
        default=RAPID_FLANK_SEQ,
        help="Rapid-flank adapter sequence to search",
    )
    args = parser.parse_args(argv)

    df, passed = verify_debarcoded(
        fastq_paths=[Path(p) for p in args.fastqs],
        out_tsv=args.output,
        max_rate=args.max_rate,
        max_edit_dist=args.max_edit_dist,
        pattern=args.pattern,
    )
    total_row = df.loc[df["barcode"] == "TOTAL"].iloc[0]
    print(
        f"Residual adapter check: {int(total_row['n_residual_hits'])}/"
        f"{int(total_row['n_reads'])} reads ({total_row['residual_rate']:.6f}); "
        f"threshold={args.max_rate}; passed={passed}"
    )
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
