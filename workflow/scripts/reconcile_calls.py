#!/usr/bin/env python3
"""Reconcile Dorado and Barbell demultiplexing calls into three disjoint bins.

Bin 1 (bin1_agreed): Dorado and Barbell agree on a single clean barcode.
Bin 2 (bin2_conflict): Disagreement, single-tool call, or mixed/chimeric read.
Bin 3 (bin3_both_unclassified): Both tools classify the read as unclassified.
"""

from __future__ import annotations

import argparse
import gzip
import re
import sys
from pathlib import Path
from typing import Iterable

import pandas as pd
from Bio.SeqIO.QualityIO import FastqGeneralIterator

_BARCODE_RE = re.compile(
    r"^(?:[A-Za-z0-9-]+_)?(?:barcode|BC|RBK|RB|NB)[_-]?0*(\d+)$",
    re.IGNORECASE,
)
_UNCLASSIFIED_TOKENS = {
    "",
    "unclassified",
    "none",
    "na",
    "n/a",
    "nan",
    "null",
    "unknown",
    "flank",
}


def normalize_barcode(raw_label: object) -> str:
    """Normalize tool-specific barcode labels to canonical `barcodeXX` or `unclassified`."""
    if raw_label is None:
        return "unclassified"
    try:
        if pd.isna(raw_label):
            return "unclassified"
    except (TypeError, ValueError):
        pass

    text = str(raw_label).strip()
    if text.lower() in _UNCLASSIFIED_TOKENS:
        return "unclassified"

    match = _BARCODE_RE.match(text)
    if match:
        num = int(match.group(1))
        return f"barcode{num:02d}"

    return "unclassified"


def _open_fastq(path: Path):
    """Open plain or gzip-compressed FASTQ file in text mode."""
    with open(path, "rb") as probe:
        magic = probe.read(2)
    if magic == b"\x1f\x8b" or str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "rt", encoding="utf-8")


def iter_fastq_reads(fastq_path: Path | str) -> list[tuple[str, int]]:
    """Return ordered `(read_id, read_len)` pairs for 100% of reads in `fastq_path`."""
    path = Path(fastq_path)
    reads: list[tuple[str, int]] = []
    seen: set[str] = set()
    with _open_fastq(path) as handle:
        for title, seq, _qual in FastqGeneralIterator(handle):
            tokens = title.lstrip("@").strip().split()
            if not tokens:
                raise ValueError(f"Empty FASTQ header encountered in {path}")
            read_id = tokens[0]
            if read_id in seen:
                raise ValueError(f"Duplicate read_id {read_id!r} in FASTQ {path}")
            seen.add(read_id)
            reads.append((read_id, len(seq)))
    return reads


def parse_dorado_summary(path: Path | str) -> dict[str, str]:
    """Parse Dorado `sequencing_summary.txt` (or barcoding summary) into `{read_id: call}`."""
    summary_path = Path(path)
    df = pd.read_csv(summary_path, sep="\t", dtype=str, keep_default_na=False)
    if "read_id" not in df.columns:
        raise ValueError(
            f"Dorado summary {summary_path} missing required 'read_id' column; "
            f"found {list(df.columns)}"
        )

    barcode_col = None
    for candidate in ("barcode_arrangement", "barcode", "alias"):
        if candidate in df.columns:
            barcode_col = candidate
            break
    if barcode_col is None:
        raise ValueError(
            f"Dorado summary {summary_path} missing barcode column "
            f"('barcode_arrangement', 'barcode', or 'alias'); found {list(df.columns)}"
        )

    calls: dict[str, str] = {}
    for raw_rid, raw_bc in zip(df["read_id"], df[barcode_col]):
        tokens = str(raw_rid).strip().split()
        if not tokens:
            raise ValueError(f"Blank read_id in Dorado summary {summary_path}")
        read_id = tokens[0]
        if read_id in calls:
            raise ValueError(f"Duplicate read_id {read_id!r} in Dorado summary {summary_path}")
        calls[read_id] = normalize_barcode(raw_bc)
    return calls


def _safe_min_float(values: Iterable[str]) -> float | None:
    nums: list[float] = []
    for val in values:
        text = str(val).strip()
        if not text:
            continue
        try:
            nums.append(float(text))
        except ValueError:
            continue
    return min(nums) if nums else None


def _read_tsv_or_empty(path: Path) -> pd.DataFrame:
    """Read a TSV file into a DataFrame, returning an empty DataFrame for 0-byte files."""
    if not path.exists() or path.stat().st_size == 0:
        return pd.DataFrame()
    try:
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def parse_barbell_calls(anno_tsv: Path | str, filtered_tsv: Path | str) -> dict[str, dict]:
    """Aggregate Barbell `anno.tsv` and `filtered.tsv` per `read_id`."""
    anno_path = Path(anno_tsv)
    filt_path = Path(filtered_tsv)

    anno_df = _read_tsv_or_empty(anno_path)
    filt_df = _read_tsv_or_empty(filt_path)

    if len(anno_df) > 0 and "read_id" not in anno_df.columns:
        raise ValueError(f"Barbell anno TSV {anno_path} missing 'read_id' column")
    if len(filt_df) > 0 and "read_id" not in filt_df.columns:
        raise ValueError(f"Barbell filtered TSV {filt_path} missing 'read_id' column")

    anno_groups: dict[str, list[dict[str, str]]] = {}
    if len(anno_df) > 0:
        for row in anno_df.to_dict(orient="records"):
            tokens = str(row["read_id"]).strip().split()
            if not tokens:
                continue
            rid = tokens[0]
            anno_groups.setdefault(rid, []).append(row)

    filt_label_col = "label" if "label" in filt_df.columns else (
        "barcode" if "barcode" in filt_df.columns else None
    )
    if len(filt_df) > 0 and filt_label_col is None:
        raise ValueError(
            f"Barbell filtered TSV {filt_path} missing 'label' or 'barcode' column; "
            f"found {list(filt_df.columns)}"
        )

    filt_groups: dict[str, list[str]] = {}
    if len(filt_df) > 0 and filt_label_col is not None:
        for row in filt_df.to_dict(orient="records"):
            tokens = str(row["read_id"]).strip().split()
            if not tokens:
                continue
            rid = tokens[0]
            filt_groups.setdefault(rid, []).append(normalize_barcode(row[filt_label_col]))

    all_read_ids = set(anno_groups.keys()) | set(filt_groups.keys())
    results: dict[str, dict] = {}

    for rid in all_read_ids:
        arows = anno_groups.get(rid, [])
        fcalls = filt_groups.get(rid, [])

        n_anno_rows = len(arows)
        tag_labels: list[str] = []
        tag_bar_costs: list[str] = []
        all_bar_costs: list[str] = []
        all_flank_costs: list[str] = []
        n_flank_only_hits = 0

        for row in arows:
            match_type = str(row.get("match_type", "")).strip()
            norm_lbl = normalize_barcode(row.get("label", ""))
            bcost = row.get("barcode_cost", "")
            fcost = row.get("flank_cost", "")
            all_bar_costs.append(bcost)
            all_flank_costs.append(fcost)

            if match_type == "Fflank" or norm_lbl == "unclassified":
                n_flank_only_hits += 1
            else:
                tag_labels.append(norm_lbl)
                tag_bar_costs.append(bcost)

        n_tag_hits = len(tag_labels)
        filt_non_uncl = [c for c in fcalls if c != "unclassified"]
        distinct_barcodes = sorted(set(tag_labels) | set(filt_non_uncl))

        min_barcode_cost = (
            _safe_min_float(tag_bar_costs) if n_tag_hits > 0 else _safe_min_float(all_bar_costs)
        )
        min_flank_cost = _safe_min_float(all_flank_costs)

        n_filt_rows = len(fcalls)

        if n_anno_rows == 0 and n_filt_rows == 0:
            barbell_call = "unclassified"
            barbell_status = "unclassified"
        elif len(distinct_barcodes) > 1:
            barbell_call = "unclassified"
            barbell_status = "mixed_distinct_barcodes"
        elif (
            n_filt_rows == 1
            and len(filt_non_uncl) == 1
            and n_tag_hits <= 1
            and n_flank_only_hits == 0
        ):
            barbell_call = filt_non_uncl[0]
            barbell_status = "clean_single"
        elif (
            n_filt_rows > 1
            or n_tag_hits >= 2
            or (n_tag_hits == 1 and n_flank_only_hits >= 1)
        ):
            barbell_call = "unclassified"
            barbell_status = "chimeric_same_barcode"
        else:
            barbell_call = "unclassified"
            barbell_status = "flank_only_or_filtered_out"

        results[rid] = {
            "n_anno_rows": n_anno_rows,
            "n_tag_hits": n_tag_hits,
            "n_flank_only_hits": n_flank_only_hits,
            "distinct_barcodes": distinct_barcodes,
            "min_barcode_cost": min_barcode_cost,
            "min_flank_cost": min_flank_cost,
            "barbell_call": barbell_call,
            "barbell_status": barbell_status,
        }

    return results


def _classify_read(dorado_call: str, barbell_info: dict) -> tuple[str, str, str]:
    """Return `(category, conflict_detail, bin_name)` for one read."""
    b_call = barbell_info["barbell_call"]
    b_status = barbell_info["barbell_status"]

    if b_status in ("mixed_distinct_barcodes", "chimeric_same_barcode"):
        detail = (
            f"{b_status}_dorado_called"
            if dorado_call != "unclassified"
            else f"{b_status}_dorado_unclassified"
        )
        return "mixed_or_chimeric", detail, "bin2_conflict"

    if dorado_call != "unclassified" and b_status == "clean_single" and b_call != "unclassified":
        if dorado_call == b_call:
            return "agreement", "agreed_single", "bin1_agreed"
        return "conflict_different_barcode", "dorado_vs_barbell_mismatch", "bin2_conflict"

    if dorado_call != "unclassified" and b_call == "unclassified":
        return "conflict_dorado_only", b_status, "bin2_conflict"

    if dorado_call == "unclassified" and b_status == "clean_single" and b_call != "unclassified":
        return "conflict_barbell_only", "dorado_unclassified", "bin2_conflict"

    return "both_unclassified", b_status, "bin3_both_unclassified"


def _write_id_list(path: Path, read_ids: Iterable[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for rid in read_ids:
            fh.write(f"{rid}\n")


def reconcile(
    input_fastq: Path | str,
    dorado_summary: Path | str,
    anno_tsv: Path | str,
    filtered_tsv: Path | str,
    outdir: Path | str,
    min_agreed_reads: int = 5,
) -> pd.DataFrame:
    """Left-join Dorado and Barbell calls onto all FASTQ reads and write reconciliation outputs."""
    out_path = Path(outdir)
    out_path.mkdir(parents=True, exist_ok=True)
    agreed_dir = out_path / "agreed_ids"
    agreed_dir.mkdir(parents=True, exist_ok=True)
    for stale in agreed_dir.glob("*.txt"):
        stale.unlink()

    fastq_reads = iter_fastq_reads(input_fastq)
    dorado_calls = parse_dorado_summary(dorado_summary)
    barbell_calls = parse_barbell_calls(anno_tsv, filtered_tsv)

    default_barbell = {
        "n_anno_rows": 0,
        "n_tag_hits": 0,
        "n_flank_only_hits": 0,
        "distinct_barcodes": [],
        "min_barcode_cost": None,
        "min_flank_cost": None,
        "barbell_call": "unclassified",
        "barbell_status": "unclassified",
    }

    records: list[dict] = []
    agreed_by_bc: dict[str, list[str]] = {}
    conflict_ids: list[str] = []
    both_unclassified_ids: list[str] = []

    for read_id, read_len in fastq_reads:
        d_call = dorado_calls.get(read_id, "unclassified")
        b_info = barbell_calls.get(read_id, default_barbell)
        category, conflict_detail, bin_name = _classify_read(d_call, b_info)

        if bin_name == "bin1_agreed":
            agreed_by_bc.setdefault(d_call, []).append(read_id)
        elif bin_name == "bin2_conflict":
            conflict_ids.append(read_id)
        else:
            both_unclassified_ids.append(read_id)

        records.append(
            {
                "read_id": read_id,
                "read_len": read_len,
                "dorado_call": d_call,
                "barbell_call": b_info["barbell_call"],
                "barbell_status": b_info["barbell_status"],
                "n_anno_rows": b_info["n_anno_rows"],
                "n_tag_hits": b_info["n_tag_hits"],
                "n_flank_only_hits": b_info["n_flank_only_hits"],
                "distinct_barcodes": ",".join(b_info["distinct_barcodes"]),
                "min_barcode_cost": (
                    "" if b_info["min_barcode_cost"] is None else b_info["min_barcode_cost"]
                ),
                "min_flank_cost": (
                    "" if b_info["min_flank_cost"] is None else b_info["min_flank_cost"]
                ),
                "category": category,
                "conflict_detail": conflict_detail,
                "bin": bin_name,
            }
        )

    active_barcodes = sorted(
        bc for bc, ids in agreed_by_bc.items() if len(ids) >= min_agreed_reads
    )
    active_set = set(active_barcodes)

    for rec in records:
        rec["below_min_agreed_reads"] = (
            rec["bin"] == "bin1_agreed" and rec["dorado_call"] not in active_set
        )

    columns = [
        "read_id",
        "read_len",
        "dorado_call",
        "barbell_call",
        "barbell_status",
        "n_anno_rows",
        "n_tag_hits",
        "n_flank_only_hits",
        "distinct_barcodes",
        "min_barcode_cost",
        "min_flank_cost",
        "category",
        "conflict_detail",
        "bin",
        "below_min_agreed_reads",
    ]
    df = pd.DataFrame(records, columns=columns)
    df.to_csv(out_path / "read_calls.tsv", sep="\t", index=False, lineterminator="\n")

    total_reads = len(df)
    summary_rows: list[dict] = []
    if total_reads > 0:
        grouped = (
            df.groupby(["bin", "category"], sort=True)
            .size()
            .reset_index(name="count")
        )
        for row in grouped.to_dict(orient="records"):
            summary_rows.append(
                {
                    "bin": row["bin"],
                    "category": row["category"],
                    "count": int(row["count"]),
                    "fraction": int(row["count"]) / total_reads,
                }
            )
    summary_df = pd.DataFrame(summary_rows, columns=["bin", "category", "count", "fraction"])
    summary_df.to_csv(
        out_path / "reconcile_summary.tsv", sep="\t", index=False, lineterminator="\n"
    )

    if total_reads > 0:
        matrix_df = pd.crosstab(df["dorado_call"], df["barbell_call"])
        matrix_df.index.name = "dorado_call"
    else:
        matrix_df = pd.DataFrame()
        matrix_df.index.name = "dorado_call"
    matrix_df.to_csv(
        out_path / "dorado_vs_barbell_matrix.tsv", sep="\t", lineterminator="\n"
    )

    _write_id_list(out_path / "active_barcodes.txt", active_barcodes)
    for bc in active_barcodes:
        _write_id_list(agreed_dir / f"{bc}.txt", agreed_by_bc[bc])
    _write_id_list(out_path / "conflict_ids.txt", conflict_ids)
    _write_id_list(out_path / "both_unclassified_ids.txt", both_unclassified_ids)

    return df


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Reconcile Dorado and Barbell calls.")
    parser.add_argument("--fastq", required=True, help="Raw input FASTQ (.fastq or .fastq.gz)")
    parser.add_argument("--dorado-summary", required=True, help="Dorado sequencing_summary.txt")
    parser.add_argument("--anno-tsv", required=True, help="Barbell anno.tsv")
    parser.add_argument("--filtered-tsv", required=True, help="Barbell filtered.tsv")
    parser.add_argument("--outdir", required=True, help="Output reconciliation directory")
    parser.add_argument(
        "--min-agreed-reads",
        type=int,
        default=5,
        help="Minimum agreed reads required to activate a barcode (default: 5)",
    )
    args = parser.parse_args(argv)

    df = reconcile(
        input_fastq=args.fastq,
        dorado_summary=args.dorado_summary,
        anno_tsv=args.anno_tsv,
        filtered_tsv=args.filtered_tsv,
        outdir=args.outdir,
        min_agreed_reads=args.min_agreed_reads,
    )
    print(f"Reconciled {len(df)} reads into {args.outdir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
