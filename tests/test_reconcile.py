"""Unit and edge-case tests for reconciliation and residual-adapter verification."""

from __future__ import annotations

import gzip
import math
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "workflow" / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import reconcile_calls as rc  # noqa: E402
import verify_debarcoded as vd  # noqa: E402

ANNO_COLS = [
    "read_id",
    "read_len",
    "rel_dist_to_end",
    "read_start_bar",
    "read_end_bar",
    "read_start_flank",
    "read_end_flank",
    "bar_start",
    "bar_end",
    "match_type",
    "flank_cost",
    "barcode_cost",
    "label",
    "strand",
    "cuts",
]


def _write_fastq(path: Path, records: list[tuple[str, str]], gzipped: bool = False) -> None:
    opener = gzip.open if gzipped else open
    with opener(path, "wt", encoding="utf-8", newline="\n") as fh:
        for header, seq in records:
            qual = "I" * len(seq)
            fh.write(f"@{header}\n{seq}\n+\n{qual}\n")


def _write_tsv(path: Path, columns: list[str], rows: list[list[object]]) -> None:
    df = pd.DataFrame(rows, columns=columns)
    df.to_csv(path, sep="\t", index=False, lineterminator="\n")


def _anno_row(
    read_id: str,
    match_type: str,
    label: str,
    flank_cost: int = 2,
    barcode_cost: int = 1,
    cuts: str = "",
) -> list[object]:
    return [
        read_id,
        1000,
        25,
        40,
        64,
        25,
        114,
        40,
        64,
        match_type,
        flank_cost,
        barcode_cost,
        label,
        "Fwd",
        cuts,
    ]


def _revcomp(seq: str) -> str:
    trans = str.maketrans("ACGTacgt", "TGCAtgca")
    return seq.translate(trans)[::-1]


# ---------------------------------------------------------------------------
# normalize_barcode
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("raw", "expected"),
    [
        ("SQK-RBK114-96_barcode01", "barcode01"),
        ("SQK-RBK114-96_barcode9", "barcode09"),
        ("barcode1", "barcode01"),
        ("barcode13", "barcode13"),
        ("BC01", "barcode01"),
        ("bc7", "barcode07"),
        ("RBK26", "barcode26"),
        ("RBK39", "barcode39"),
        ("RBK40", "barcode40"),
        ("RBK48", "barcode48"),
        ("RBK54", "barcode54"),
        ("rbk60", "barcode60"),
        ("RB13", "barcode13"),
        ("NB05", "barcode05"),
        ("", "unclassified"),
        ("   ", "unclassified"),
        ("unclassified", "unclassified"),
        ("UNCLASSIFIED", "unclassified"),
        ("none", "unclassified"),
        ("NA", "unclassified"),
        ("N/A", "unclassified"),
        ("flank", "unclassified"),
        (None, "unclassified"),
        (float("nan"), "unclassified"),
        (math.nan, "unclassified"),
    ],
)
def test_normalize_barcode_variants(raw: object, expected: str) -> None:
    assert rc.normalize_barcode(raw) == expected


# ---------------------------------------------------------------------------
# parse_dorado_summary
# ---------------------------------------------------------------------------


def test_parse_dorado_summary_primary_and_fallbacks(tmp_path: Path) -> None:
    p1 = tmp_path / "seq_sum.txt"
    _write_tsv(
        p1,
        ["read_id", "barcode_arrangement", "alias"],
        [["r1", "SQK-RBK114-96_barcode03", "barcode03"], ["r2", "unclassified", "unclassified"]],
    )
    assert rc.parse_dorado_summary(p1) == {"r1": "barcode03", "r2": "unclassified"}

    p2 = tmp_path / "fallback_barcode.txt"
    _write_tsv(p2, ["read_id", "barcode"], [["r1", "BC12"]])
    assert rc.parse_dorado_summary(p2) == {"r1": "barcode12"}

    p3 = tmp_path / "fallback_alias.txt"
    _write_tsv(p3, ["read_id", "alias"], [["r1", "RBK54"]])
    assert rc.parse_dorado_summary(p3) == {"r1": "barcode54"}


def test_parse_dorado_summary_rejects_duplicate_read_ids(tmp_path: Path) -> None:
    p = tmp_path / "dup.txt"
    _write_tsv(
        p,
        ["read_id", "barcode_arrangement"],
        [["r1", "barcode01"], ["r1", "barcode02"]],
    )
    with pytest.raises(ValueError, match="Duplicate read_id"):
        rc.parse_dorado_summary(p)


# ---------------------------------------------------------------------------
# parse_barbell_calls
# ---------------------------------------------------------------------------


def test_parse_barbell_calls_statuses(tmp_path: Path) -> None:
    anno = tmp_path / "anno.tsv"
    filt = tmp_path / "filtered.tsv"

    _write_tsv(
        anno,
        ANNO_COLS,
        [
            _anno_row("r_clean", "Ftag", "RBK54", flank_cost=3, barcode_cost=0),
            _anno_row("r_mixed_anno", "Ftag", "BC01", flank_cost=2, barcode_cost=1),
            _anno_row("r_mixed_anno", "Ftag", "BC02", flank_cost=4, barcode_cost=2),
            _anno_row("r_chim_same", "Ftag", "BC07", flank_cost=1, barcode_cost=0),
            _anno_row("r_chim_same", "Ftag", "BC07", flank_cost=5, barcode_cost=3),
            _anno_row("r_tag_plus_flank", "Ftag", "BC10", flank_cost=2, barcode_cost=1),
            _anno_row("r_tag_plus_flank", "Fflank", "flank", flank_cost=4, barcode_cost=44),
            _anno_row("r_flank_only", "Fflank", "flank", flank_cost=5, barcode_cost=44),
            _anno_row("r_filtered_out", "Ftag", "BC15", flank_cost=2, barcode_cost=1),
            _anno_row("r_split_filt_diff", "Ftag", "BC20", flank_cost=1, barcode_cost=0),
            _anno_row("r_split_filt_diff", "Ftag", "BC21", flank_cost=2, barcode_cost=0),
            _anno_row("r_split_filt_same", "Ftag", "BC30", flank_cost=1, barcode_cost=0),
            _anno_row("r_split_filt_same", "Ftag", "BC30", flank_cost=2, barcode_cost=1),
        ],
    )
    _write_tsv(
        filt,
        ANNO_COLS,
        [
            _anno_row("r_clean", "Ftag", "RBK54", cuts="After(0):0"),
            _anno_row("r_split_filt_diff", "Ftag", "BC20", cuts="After(0):0"),
            _anno_row("r_split_filt_diff", "Ftag", "BC21", cuts="After(1):500"),
            _anno_row("r_split_filt_same", "Ftag", "BC30", cuts="After(0):0"),
            _anno_row("r_split_filt_same", "Ftag", "BC30", cuts="After(1):500"),
        ],
    )

    calls = rc.parse_barbell_calls(anno, filt)

    assert calls["r_clean"]["barbell_call"] == "barcode54"
    assert calls["r_clean"]["barbell_status"] == "clean_single"
    assert calls["r_clean"]["min_barcode_cost"] == 0.0

    assert calls["r_mixed_anno"]["barbell_call"] == "unclassified"
    assert calls["r_mixed_anno"]["barbell_status"] == "mixed_distinct_barcodes"
    assert calls["r_mixed_anno"]["distinct_barcodes"] == ["barcode01", "barcode02"]

    assert calls["r_chim_same"]["barbell_call"] == "unclassified"
    assert calls["r_chim_same"]["barbell_status"] == "chimeric_same_barcode"
    assert calls["r_chim_same"]["n_tag_hits"] == 2

    assert calls["r_tag_plus_flank"]["barbell_call"] == "unclassified"
    assert calls["r_tag_plus_flank"]["barbell_status"] == "chimeric_same_barcode"
    assert calls["r_tag_plus_flank"]["n_flank_only_hits"] == 1

    assert calls["r_flank_only"]["barbell_call"] == "unclassified"
    assert calls["r_flank_only"]["barbell_status"] == "flank_only_or_filtered_out"

    assert calls["r_filtered_out"]["barbell_call"] == "unclassified"
    assert calls["r_filtered_out"]["barbell_status"] == "flank_only_or_filtered_out"

    assert calls["r_split_filt_diff"]["barbell_status"] == "mixed_distinct_barcodes"
    assert calls["r_split_filt_same"]["barbell_status"] == "chimeric_same_barcode"


def test_parse_barbell_calls_empty_filtered(tmp_path: Path) -> None:
    anno = tmp_path / "anno.tsv"
    filt = tmp_path / "filtered.tsv"
    _write_tsv(anno, ANNO_COLS, [_anno_row("r1", "Fflank", "flank")])
    _write_tsv(filt, ANNO_COLS, [])
    calls = rc.parse_barbell_calls(anno, filt)
    assert calls["r1"]["barbell_status"] == "flank_only_or_filtered_out"


def test_parse_barbell_calls_zero_byte_files(tmp_path: Path) -> None:
    anno = tmp_path / "anno.tsv"
    filt = tmp_path / "filtered.tsv"
    anno.write_text("", encoding="utf-8")
    filt.write_text("", encoding="utf-8")
    assert rc.parse_barbell_calls(anno, filt) == {}


def test_reconcile_zero_byte_barbell_outputs(tmp_path: Path) -> None:
    fq = tmp_path / "reads.fastq"
    _write_fastq(fq, [("r1", "ACGT" * 20), ("r2", "TGCA" * 20)])

    dor_sum = tmp_path / "sequencing_summary.txt"
    _write_tsv(
        dor_sum,
        ["read_id", "barcode_arrangement"],
        [["r1", "unclassified"], ["r2", "unclassified"]],
    )
    anno = tmp_path / "anno.tsv"
    filt = tmp_path / "filtered.tsv"
    anno.write_text("", encoding="utf-8")
    filt.write_text("", encoding="utf-8")

    outdir = tmp_path / "reconcile_zero_barbell"
    df = rc.reconcile(fq, dor_sum, anno, filt, outdir, min_agreed_reads=1)

    assert len(df) == 2
    assert set(df["bin"]) == {"bin3_both_unclassified"}
    assert (outdir / "active_barcodes.txt").read_text(encoding="utf-8") == ""
    assert (outdir / "conflict_ids.txt").read_text(encoding="utf-8") == ""
    assert (outdir / "both_unclassified_ids.txt").read_text(encoding="utf-8").splitlines() == [
        "r1",
        "r2",
    ]


# ---------------------------------------------------------------------------
# reconcile() end-to-end 3-bin partition, edge cases, gzip, min_agreed_reads
# ---------------------------------------------------------------------------


def test_reconcile_three_bin_partition_and_min_agreed_reads(tmp_path: Path) -> None:
    fq = tmp_path / "reads.fastq.gz"
    records = [
        ("r_ag1 runid=1 ch=2", "ACGT" * 20),
        ("r_ag2\tPU:Z:UNKNOWN", "ACGT" * 25),
        ("r_ag_low", "ACGT" * 15),
        ("r_diff", "ACGT" * 10),
        ("r_dor_only", "ACGT" * 10),
        ("r_bar_only", "ACGT" * 10),
        ("r_mixed_d_call", "ACGT" * 10),
        ("r_mixed_d_uncl", "ACGT" * 10),
        ("r_both_uncl_anno_absent", "ACGT" * 10),
        ("r_both_uncl_flank", "ACGT" * 10),
    ]
    _write_fastq(fq, records, gzipped=True)

    dor_sum = tmp_path / "sequencing_summary.txt"
    _write_tsv(
        dor_sum,
        ["read_id", "barcode_arrangement"],
        [
            ["r_ag1", "barcode54"],
            ["r_ag2", "SQK-RBK114-96_barcode54"],
            ["r_ag_low", "barcode02"],
            ["r_diff", "barcode03"],
            ["r_dor_only", "barcode04"],
            ["r_bar_only", "unclassified"],
            ["r_mixed_d_call", "barcode05"],
            ["r_mixed_d_uncl", "unclassified"],
            ["r_both_uncl_anno_absent", "unclassified"],
            ["r_both_uncl_flank", "unclassified"],
        ],
    )

    anno = tmp_path / "anno.tsv"
    filt = tmp_path / "filtered.tsv"
    _write_tsv(
        anno,
        ANNO_COLS,
        [
            _anno_row("r_ag1", "Ftag", "RBK54"),
            _anno_row("r_ag2", "Ftag", "RBK54"),
            _anno_row("r_ag_low", "Ftag", "BC02"),
            _anno_row("r_diff", "Ftag", "BC09"),
            _anno_row("r_bar_only", "Ftag", "BC06"),
            _anno_row("r_mixed_d_call", "Ftag", "BC05"),
            _anno_row("r_mixed_d_call", "Ftag", "BC11"),
            _anno_row("r_mixed_d_uncl", "Ftag", "BC12"),
            _anno_row("r_mixed_d_uncl", "Ftag", "BC12"),
            _anno_row("r_both_uncl_flank", "Fflank", "flank"),
        ],
    )
    _write_tsv(
        filt,
        ANNO_COLS,
        [
            _anno_row("r_ag1", "Ftag", "RBK54", cuts="After(0):0"),
            _anno_row("r_ag2", "Ftag", "RBK54", cuts="After(0):0"),
            _anno_row("r_ag_low", "Ftag", "BC02", cuts="After(0):0"),
            _anno_row("r_diff", "Ftag", "BC09", cuts="After(0):0"),
            _anno_row("r_bar_only", "Ftag", "BC06", cuts="After(0):0"),
        ],
    )

    outdir = tmp_path / "reconcile"
    df = rc.reconcile(fq, dor_sum, anno, filt, outdir, min_agreed_reads=2)

    assert len(df) == 10
    by_id = df.set_index("read_id")

    assert by_id.loc["r_ag1", "bin"] == "bin1_agreed"
    assert by_id.loc["r_ag1", "category"] == "agreement"
    assert not bool(by_id.loc["r_ag1", "below_min_agreed_reads"])

    assert by_id.loc["r_ag_low", "bin"] == "bin1_agreed"
    assert bool(by_id.loc["r_ag_low", "below_min_agreed_reads"])

    assert by_id.loc["r_diff", "category"] == "conflict_different_barcode"
    assert by_id.loc["r_dor_only", "category"] == "conflict_dorado_only"
    assert by_id.loc["r_bar_only", "category"] == "conflict_barbell_only"
    assert by_id.loc["r_mixed_d_call", "category"] == "mixed_or_chimeric"
    assert by_id.loc["r_mixed_d_uncl", "category"] == "mixed_or_chimeric"
    assert by_id.loc["r_both_uncl_anno_absent", "bin"] == "bin3_both_unclassified"
    assert by_id.loc["r_both_uncl_flank", "bin"] == "bin3_both_unclassified"

    # Active barcodes & ID files
    active = (outdir / "active_barcodes.txt").read_text(encoding="utf-8").splitlines()
    assert active == ["barcode54"]
    assert not (outdir / "agreed_ids" / "barcode02.txt").exists()

    raw_agreed = (outdir / "agreed_ids" / "barcode54.txt").read_bytes()
    assert b"\r" not in raw_agreed
    agreed_54 = set(raw_agreed.decode("utf-8").splitlines())
    conflict_ids = set((outdir / "conflict_ids.txt").read_text(encoding="utf-8").splitlines())
    both_uncl_ids = set(
        (outdir / "both_unclassified_ids.txt").read_text(encoding="utf-8").splitlines()
    )

    assert agreed_54 == {"r_ag1", "r_ag2"}
    assert conflict_ids == {"r_diff", "r_dor_only", "r_bar_only", "r_mixed_d_call", "r_mixed_d_uncl"}
    assert both_uncl_ids == {"r_both_uncl_anno_absent", "r_both_uncl_flank"}

    # Disjointness and partition completeness (including below_min_agreed_reads)
    assert agreed_54.isdisjoint(conflict_ids)
    assert agreed_54.isdisjoint(both_uncl_ids)
    assert conflict_ids.isdisjoint(both_uncl_ids)
    assert (
        len(agreed_54)
        + int(df["below_min_agreed_reads"].sum())
        + len(conflict_ids)
        + len(both_uncl_ids)
        == len(df)
    )

    summary = pd.read_csv(outdir / "reconcile_summary.tsv", sep="\t")
    assert int(summary["count"].sum()) == 10
    assert math.isclose(float(summary["fraction"].sum()), 1.0, rel_tol=1e-9)

    matrix = pd.read_csv(outdir / "dorado_vs_barbell_matrix.tsv", sep="\t", index_col=0)
    assert int(matrix.to_numpy().sum()) == 10


def test_reconcile_empty_bins(tmp_path: Path) -> None:
    fq = tmp_path / "reads.fastq"
    _write_fastq(fq, [("r1", "ACGT" * 20), ("r2", "TGCA" * 20)])

    dor_sum = tmp_path / "sequencing_summary.txt"
    _write_tsv(
        dor_sum,
        ["read_id", "barcode_arrangement"],
        [["r1", "barcode01"], ["r2", "barcode01"]],
    )
    anno = tmp_path / "anno.tsv"
    filt = tmp_path / "filtered.tsv"
    _write_tsv(anno, ANNO_COLS, [_anno_row("r1", "Ftag", "BC01"), _anno_row("r2", "Ftag", "BC01")])
    _write_tsv(filt, ANNO_COLS, [_anno_row("r1", "Ftag", "BC01"), _anno_row("r2", "Ftag", "BC01")])

    outdir = tmp_path / "reconcile_empty"
    rc.reconcile(fq, dor_sum, anno, filt, outdir, min_agreed_reads=1)

    assert (outdir / "conflict_ids.txt").read_text(encoding="utf-8") == ""
    assert (outdir / "both_unclassified_ids.txt").read_text(encoding="utf-8") == ""
    assert (outdir / "active_barcodes.txt").read_text(encoding="utf-8").splitlines() == ["barcode01"]


# ---------------------------------------------------------------------------
# verify_debarcoded.py
# ---------------------------------------------------------------------------


def test_verify_debarcoded_clean_and_residual_hits(tmp_path: Path) -> None:
    flank = vd.RAPID_FLANK_SEQ
    flank_rc = _revcomp(flank)
    # 2-mismatch mutated rapid flank
    flank_mut = "AA" + flank[2:]

    clean_fq = tmp_path / "barcode01.fastq"
    _write_fastq(
        clean_fq,
        [
            ("c1", "ATATGCGC" * 20),
            ("c2", "GGCCTTAAG" * 20),
        ],
    )

    dirty_fq = tmp_path / "barcode02.fastq.gz"
    _write_fastq(
        dirty_fq,
        [
            ("d1_fwd", "ACGTACGT" * 5 + flank + "TTTTAAAA"),
            ("d2_rc", "GGGGCCCC" * 4 + flank_rc + "AAAATTTT"),
            ("d3_mut", "ACGT" * 10 + flank_mut + "ACGT" * 5),
            ("d4_clean", "ATATGCGC" * 20),
        ],
        gzipped=True,
    )

    out_pass = tmp_path / "qc_pass.tsv"
    df_pass, passed_pass = vd.verify_debarcoded([clean_fq], out_pass, max_rate=0.01)
    assert passed_pass is True
    total_row = df_pass.loc[df_pass["barcode"] == "TOTAL"].iloc[0]
    assert int(total_row["n_reads"]) == 2
    assert int(total_row["n_residual_hits"]) == 0
    assert float(total_row["residual_rate"]) == 0.0

    out_fail = tmp_path / "qc_fail.tsv"
    rc_code = vd.main(
        [
            "--fastqs",
            str(clean_fq),
            str(dirty_fq),
            "--output",
            str(out_fail),
            "--max-rate",
            "0.01",
            "--max-edit-dist",
            "8",
        ]
    )
    assert rc_code == 1
    assert out_fail.exists()
    df_fail = pd.read_csv(out_fail, sep="\t")
    by_bc = df_fail.set_index("barcode")
    assert int(by_bc.loc["barcode01", "n_residual_hits"]) == 0
    assert int(by_bc.loc["barcode02", "n_residual_hits"]) == 3
    assert int(by_bc.loc["TOTAL", "n_reads"]) == 6
    assert int(by_bc.loc["TOTAL", "n_residual_hits"]) == 3
    assert math.isclose(float(by_bc.loc["TOTAL", "residual_rate"]), 0.5, rel_tol=1e-9)


def test_verify_debarcoded_empty_fastqs(tmp_path: Path) -> None:
    out_empty = tmp_path / "qc_empty.tsv"
    rc_code = vd.main(["--output", str(out_empty), "--fastqs"])
    assert rc_code == 0
    df = pd.read_csv(out_empty, sep="\t")
    assert len(df) == 1
    assert df.iloc[0]["barcode"] == "TOTAL"
    assert int(df.iloc[0]["n_reads"]) == 0
