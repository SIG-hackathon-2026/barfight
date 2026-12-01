"""Unit, edge-case, and synthetic spike-in integration tests for quantify_contamination.py."""

from __future__ import annotations

import csv
import json
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "workflow" / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import quantify_contamination as qc  # noqa: E402


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _rand_dna(rng: random.Random, length: int = 900) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def test_assign_verdict_all_five_categories() -> None:
    assert qc.assign_verdict("barcode01", "barcode02", ["barcode01"]) == "matches_dorado_only"
    assert qc.assign_verdict("barcode01", "unclassified", ["barcode01"]) == "matches_dorado_only"

    assert qc.assign_verdict("barcode01", "barcode02", ["barcode02"]) == "matches_barbell_only"
    assert qc.assign_verdict("unclassified", "barcode02", ["barcode02"]) == "matches_barbell_only"

    assert qc.assign_verdict("barcode01", "barcode02", ["barcode03"]) == "matches_other_barcode"
    assert qc.assign_verdict("unclassified", "unclassified", ["barcode03"]) == "matches_other_barcode"
    assert qc.assign_verdict("barcode99", "unclassified", ["barcode03"]) == "matches_other_barcode"

    assert qc.assign_verdict("barcode01", "barcode02", ["barcode01", "barcode02"]) == "multi_barcode_match"
    assert qc.assign_verdict("unclassified", "unclassified", ["barcode01", "barcode03"]) == "multi_barcode_match"

    assert qc.assign_verdict("barcode01", "barcode02", []) == "unmatched"
    assert qc.assign_verdict("barcode99", "barcode01", []) == "unmatched"

    # Chimeric same-barcode edge case where both tools share label in bin2_conflict
    assert qc.assign_verdict("barcode01", "barcode01", ["barcode01"]) == "matches_dorado_only"


def test_baseline_homologous_pair_flagging() -> None:
    rates = {
        ("barcode01", "barcode01"): 1.0,
        ("barcode02", "barcode02"): 1.0,
        ("barcode03", "barcode03"): 1.0,
        ("barcode01", "barcode02"): 0.12,
        ("barcode02", "barcode01"): 0.03,
        ("barcode01", "barcode03"): 0.01,
        ("barcode03", "barcode01"): 0.01,
        ("barcode02", "barcode03"): 0.08,
    }
    # Self-match must NOT flag homologous
    assert not qc.is_baseline_homologous("barcode01", "unclassified", ["barcode01"], rates, 0.05)

    # Asymmetric direction above warn_rate (>0.05) should flag in either direction
    assert qc.is_baseline_homologous("barcode01", "unclassified", ["barcode02"], rates, 0.05)
    assert qc.is_baseline_homologous("barcode02", "unclassified", ["barcode01"], rates, 0.05)

    # Below warn_rate -> False
    assert not qc.is_baseline_homologous("barcode01", "unclassified", ["barcode03"], rates, 0.05)

    # Multi-match between homologous pair flags True even when calls are unclassified
    assert qc.is_baseline_homologous("unclassified", "unclassified", ["barcode02", "barcode03"], rates, 0.05)
    assert not qc.is_baseline_homologous("unclassified", "unclassified", ["barcode01", "barcode03"], rates, 0.05)


def test_count_conservation_and_inactive_barcodes(tmp_path: Path) -> None:
    read_calls_path = tmp_path / "reconcile" / "read_calls.tsv"
    active_barcodes_path = tmp_path / "reconcile" / "active_barcodes.txt"
    hits_dir = tmp_path / "deacon" / "hits"
    baseline_path = tmp_path / "deacon" / "baseline_similarity.tsv"
    qc_path = tmp_path / "qc" / "residual_adapter_check.tsv"
    outdir = tmp_path / "quantify"

    active_barcodes_path.parent.mkdir(parents=True, exist_ok=True)
    active_barcodes_path.write_text("barcode01\nbarcode02\n", encoding="utf-8")

    hits_dir.mkdir(parents=True, exist_ok=True)
    (hits_dir / "barcode01.matched_ids.txt").write_text("c2\nc4\nc5\n", encoding="utf-8")
    (hits_dir / "barcode02.matched_ids.txt").write_text("c1\nc4\n", encoding="utf-8")

    _write_tsv(
        baseline_path,
        ["src_barcode", "target_barcode", "n_queried", "n_matched", "match_rate"],
        [
            {"src_barcode": "barcode01", "target_barcode": "barcode01", "n_queried": 10, "n_matched": 10, "match_rate": 1.0},
            {"src_barcode": "barcode01", "target_barcode": "barcode02", "n_queried": 10, "n_matched": 2, "match_rate": 0.2},
            {"src_barcode": "barcode02", "target_barcode": "barcode01", "n_queried": 10, "n_matched": 0, "match_rate": 0.0},
            {"src_barcode": "barcode02", "target_barcode": "barcode02", "n_queried": 10, "n_matched": 10, "match_rate": 1.0},
        ],
    )

    _write_tsv(
        qc_path,
        ["barcode", "n_reads", "n_residual_hits", "residual_rate"],
        [
            {"barcode": "barcode01", "n_reads": 5, "n_residual_hits": 0, "residual_rate": 0.0},
            {"barcode": "barcode02", "n_reads": 5, "n_residual_hits": 0, "residual_rate": 0.0},
            {"barcode": "TOTAL", "n_reads": 10, "n_residual_hits": 0, "residual_rate": 0.0},
        ],
    )

    read_rows = []
    # 5 agreed barcode01, 5 agreed barcode02
    for i in range(5):
        read_rows.append(
            {
                "read_id": f"a1_{i}",
                "read_len": 1000,
                "dorado_call": "barcode01",
                "barbell_call": "barcode01",
                "barbell_status": "clean_single",
                "category": "agreement",
                "bin": "bin1_agreed",
            }
        )
        read_rows.append(
            {
                "read_id": f"a2_{i}",
                "read_len": 1000,
                "dorado_call": "barcode02",
                "barbell_call": "barcode02",
                "barbell_status": "clean_single",
                "category": "agreement",
                "bin": "bin1_agreed",
            }
        )
    # 6 bin2_conflict reads including inactive barcode99
    read_rows.extend(
        [
            # c1: Dorado=barcode01, Barbell=barcode02, Deacon=barcode02 -> matches_barbell_only, homologous=True (0.2>0.05)
            {
                "read_id": "c1",
                "read_len": 800,
                "dorado_call": "barcode01",
                "barbell_call": "barcode02",
                "barbell_status": "clean_single",
                "category": "conflict_different_barcode",
                "bin": "bin2_conflict",
            },
            # c2: Dorado=barcode99 (inactive), Barbell=unclassified, Deacon=barcode01 -> matches_other_barcode, homologous=False
            {
                "read_id": "c2",
                "read_len": 850,
                "dorado_call": "barcode99",
                "barbell_call": "unclassified",
                "barbell_status": "unclassified",
                "category": "conflict_dorado_only",
                "bin": "bin2_conflict",
            },
            # c3: Dorado=unclassified, Barbell=barcode02, Deacon=none -> unmatched
            {
                "read_id": "c3",
                "read_len": 700,
                "dorado_call": "unclassified",
                "barbell_call": "barcode02",
                "barbell_status": "clean_single",
                "category": "conflict_barbell_only",
                "bin": "bin2_conflict",
            },
            # c4: Dorado=barcode01, Barbell=mixed, Deacon=barcode01,barcode02 -> multi_barcode_match, homologous=True
            {
                "read_id": "c4",
                "read_len": 1500,
                "dorado_call": "barcode01",
                "barbell_call": "mixed",
                "barbell_status": "mixed_distinct_barcodes",
                "category": "mixed_or_chimeric",
                "bin": "bin2_conflict",
            },
            # c5: Dorado=unclassified, Barbell=barcode01, Deacon=barcode01 -> matches_barbell_only
            {
                "read_id": "c5",
                "read_len": 900,
                "dorado_call": "unclassified",
                "barbell_call": "barcode01",
                "barbell_status": "clean_single",
                "category": "conflict_barbell_only",
                "bin": "bin2_conflict",
            },
            # c6: Dorado=barcode02, Barbell=unclassified, Deacon=none -> unmatched
            {
                "read_id": "c6",
                "read_len": 600,
                "dorado_call": "barcode02",
                "barbell_call": "unclassified",
                "barbell_status": "unclassified",
                "category": "conflict_dorado_only",
                "bin": "bin2_conflict",
            },
        ]
    )
    # 2 bin3 reads
    for i in range(2):
        read_rows.append(
            {
                "read_id": f"u_{i}",
                "read_len": 500,
                "dorado_call": "unclassified",
                "barbell_call": "unclassified",
                "barbell_status": "unclassified",
                "category": "both_unclassified",
                "bin": "bin3_both_unclassified",
            }
        )

    _write_tsv(
        read_calls_path,
        ["read_id", "read_len", "dorado_call", "barbell_call", "barbell_status", "category", "bin"],
        read_rows,
    )

    rc = qc.run_cli(
        [
            "--read-calls",
            str(read_calls_path),
            "--active-barcodes",
            str(active_barcodes_path),
            "--hits-dir",
            str(hits_dir),
            "--baseline",
            str(baseline_path),
            "--qc",
            str(qc_path),
            "--baseline-warn-rate",
            "0.05",
            "--max-residual-adapter-rate",
            "0.01",
            "--outdir",
            str(outdir),
        ]
    )
    assert rc == 0

    per_read = _read_tsv(outdir / "per_read_contamination.tsv")
    assert len(per_read) == 6
    by_id = {r["read_id"]: r for r in per_read}
    assert by_id["c1"]["verdict"] == "matches_barbell_only"
    assert by_id["c1"]["baseline_homologous_pair"] == "True"
    assert by_id["c2"]["verdict"] == "matches_other_barcode"
    assert by_id["c2"]["baseline_homologous_pair"] == "False"
    assert by_id["c3"]["verdict"] == "unmatched"
    assert by_id["c4"]["verdict"] == "multi_barcode_match"
    assert by_id["c4"]["baseline_homologous_pair"] == "True"
    assert by_id["c5"]["verdict"] == "matches_barbell_only"
    assert by_id["c6"]["verdict"] == "unmatched"

    # Matrix count conservation: sum of all cells == len(bin2_conflict) == 6
    for mat_name in ("contamination_matrix_dorado.tsv", "contamination_matrix_barbell.tsv"):
        mat_rows = _read_tsv(outdir / mat_name)
        total_cells = 0
        for mr in mat_rows:
            for k, v in mr.items():
                if k != "called_barcode":
                    total_cells += int(v)
        assert total_cells == 6, f"Count mismatch in {mat_name}: {total_cells} != 6"

    summary = {r["barcode"]: r for r in _read_tsv(outdir / "barcode_contamination_summary.tsv")}
    assert set(summary.keys()) == {"barcode01", "barcode02", "barcode99"}

    # barcode01: 5 agreed, Dorado assigned 7 (5 agreed + c1 + c4), discordant 2, confirmed contam 1 (c1), non-homologous 0
    assert int(summary["barcode01"]["agreed_reads"]) == 5
    assert int(summary["barcode01"]["dorado_total_assigned"]) == 7
    assert int(summary["barcode01"]["dorado_discordant_reads"]) == 2
    assert int(summary["barcode01"]["dorado_confirmed_contaminants"]) == 1
    assert int(summary["barcode01"]["dorado_confirmed_contaminants_non_homologous"]) == 0
    assert float(summary["barcode01"]["dorado_contamination_rate"]) == pytest.approx(1 / 7, rel=1e-5)

    # barcode99 (inactive): 0 agreed, 1 Dorado assigned (c2), 1 confirmed contaminant (Deacon=barcode01)
    assert int(summary["barcode99"]["agreed_reads"]) == 0
    assert int(summary["barcode99"]["dorado_confirmed_contaminants"]) == 1
    assert int(summary["barcode99"]["dorado_confirmed_contaminants_non_homologous"]) == 1
    assert float(summary["barcode99"]["dorado_contamination_rate"]) == pytest.approx(1.0)

    run_sum = json.loads((outdir / "run_summary.json").read_text(encoding="utf-8"))
    assert run_sum["total_reads"] == 18
    assert run_sum["bins"]["bin1_agreed"]["count"] == 10
    assert run_sum["bins"]["bin2_conflict"]["count"] == 6
    assert run_sum["bins"]["bin3_both_unclassified"]["count"] == 2
    assert run_sum["baseline_similarity"]["self_match_min_rate"] == 1.0
    assert run_sum["baseline_similarity"]["max_off_diagonal_rate"] == 0.2
    assert run_sum["baseline_similarity"]["off_diagonal_pairs_above_warn"] == 1
    assert run_sum["residual_adapter_qc"]["passed"] is True


def test_empty_bin2_and_zero_hits_edge_case(tmp_path: Path) -> None:
    read_calls_path = tmp_path / "reconcile" / "read_calls.tsv"
    active_barcodes_path = tmp_path / "reconcile" / "active_barcodes.txt"
    hits_dir = tmp_path / "deacon" / "hits"
    baseline_path = tmp_path / "deacon" / "baseline_similarity.tsv"
    outdir = tmp_path / "quantify"

    active_barcodes_path.parent.mkdir(parents=True, exist_ok=True)
    active_barcodes_path.write_text("barcode01\n", encoding="utf-8")
    hits_dir.mkdir(parents=True, exist_ok=True)
    (hits_dir / "barcode01.matched_ids.txt").write_text("", encoding="utf-8")

    _write_tsv(
        baseline_path,
        ["src_barcode", "target_barcode", "n_queried", "n_matched", "match_rate"],
        [],
    )
    _write_tsv(
        read_calls_path,
        ["read_id", "read_len", "dorado_call", "barbell_call", "barbell_status", "category", "bin"],
        [
            {
                "read_id": "r1",
                "read_len": 1000,
                "dorado_call": "barcode01",
                "barbell_call": "barcode01",
                "barbell_status": "clean_single",
                "category": "agreement",
                "bin": "bin1_agreed",
            }
        ],
    )

    rc = qc.run_cli(
        [
            "--read-calls",
            str(read_calls_path),
            "--active-barcodes",
            str(active_barcodes_path),
            "--hits-dir",
            str(hits_dir),
            "--baseline",
            str(baseline_path),
            "--outdir",
            str(outdir),
        ]
    )
    assert rc == 0

    per_read = _read_tsv(outdir / "per_read_contamination.tsv")
    assert per_read == []
    # Header must still be present
    header_line = (outdir / "per_read_contamination.tsv").read_text(encoding="utf-8").splitlines()[0]
    assert header_line.startswith("read_id\tread_len\tdorado_call\t")

    for mat_name in ("contamination_matrix_dorado.tsv", "contamination_matrix_barbell.tsv"):
        mat_rows = _read_tsv(outdir / mat_name)
        assert sum(int(v) for mr in mat_rows for k, v in mr.items() if k != "called_barcode") == 0

    run_sum = json.loads((outdir / "run_summary.json").read_text(encoding="utf-8"))
    assert run_sum["total_reads"] == 1
    assert run_sum["bins"]["bin2_conflict"]["count"] == 0
    assert run_sum["residual_adapter_qc"]["checked"] is False


def test_synthetic_spike_in_deacon_integration(tmp_path: Path) -> None:
    """Build real Deacon indexes, spike barcode01 reads into bad_barcode.fastq, screen, and quantify."""
    if shutil.which("deacon") is None:
        pytest.skip("deacon binary not found on PATH")

    rng = random.Random(2026)
    bc1_ref_reads = [_rand_dna(rng, 1000) for _ in range(6)]
    bc2_ref_reads = [_rand_dna(rng, 1000) for _ in range(6)]
    unrelated_seq = _rand_dna(rng, 1000)

    dbfq_dir = tmp_path / "dbfq"
    idx_dir = tmp_path / "deacon" / "indexes"
    hits_dir = tmp_path / "deacon" / "hits"
    bad_dir = tmp_path / "bad"
    reconcile_dir = tmp_path / "reconcile"
    quantify_dir = tmp_path / "quantify"
    for d in (dbfq_dir, idx_dir, hits_dir, bad_dir, reconcile_dir):
        d.mkdir(parents=True, exist_ok=True)

    # Write agreed reference FASTQs for barcode01 and barcode02
    for bc, seqs in (("barcode01", bc1_ref_reads), ("barcode02", bc2_ref_reads)):
        fq_path = dbfq_dir / f"{bc}.fastq"
        with open(fq_path, "w", encoding="utf-8") as fh:
            for i, seq in enumerate(seqs):
                fh.write(f"@{bc}_ref_{i}\tSM:Z:{bc}\n{seq}\n+\n{'I'*len(seq)}\n")
        subprocess.run(
            [
                "deacon",
                "index",
                "build",
                "-k",
                "31",
                "-w",
                "15",
                "-t",
                "1",
                "-o",
                str(idx_dir / f"{bc}.idx"),
                str(fq_path),
            ],
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )

    # Spike barcode01 sequences into bad_barcode.fastq with simulated discordant calls
    bad_fq = bad_dir / "bad_barcode.fastq"
    spiked_records = [
        # Dorado mis-assigned barcode01 sequence to barcode02; Barbell left unclassified -> matches_other_barcode
        ("spike_other", bc1_ref_reads[0], "barcode02", "unclassified", "unclassified", "conflict_dorado_only"),
        # Dorado unclassified; Barbell rightly called barcode01 -> matches_barbell_only
        ("spike_barbell", bc1_ref_reads[1], "unclassified", "barcode01", "clean_single", "conflict_barbell_only"),
        # Chimeric fusion of barcode01 + barcode02 -> multi_barcode_match
        (
            "spike_chimera",
            bc1_ref_reads[2][:500] + bc2_ref_reads[2][500:],
            "barcode01",
            "mixed",
            "mixed_distinct_barcodes",
            "mixed_or_chimeric",
        ),
        # Unrelated sequence -> unmatched
        ("spike_unmatched", unrelated_seq, "barcode02", "unclassified", "unclassified", "conflict_dorado_only"),
    ]
    with open(bad_fq, "w", encoding="utf-8") as fh:
        for rid, seq, *_ in spiked_records:
            fh.write(f"@{rid}\tPU:Z:UNKNOWN\n{seq}\n+\n{'I'*len(seq)}\n")

    # Screen bad_barcode.fastq against both Deacon indexes in retain mode
    for bc in ("barcode01", "barcode02"):
        res = subprocess.run(
            [
                "deacon",
                "filter",
                "-q",
                "-t",
                "1",
                "-a",
                "2",
                "-r",
                "0.01",
                "-s",
                str(hits_dir / f"{bc}.summary.json"),
                str(idx_dir / f"{bc}.idx"),
                str(bad_fq),
            ],
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        matched_ids = []
        lines = res.stdout.splitlines()
        for i in range(0, len(lines), 4):
            header = lines[i].lstrip("@").split()[0]
            matched_ids.append(header)
        (hits_dir / f"{bc}.matched_ids.txt").write_text(
            "\n".join(matched_ids) + ("\n" if matched_ids else ""),
            encoding="utf-8",
        )

    # Write active_barcodes.txt, baseline_similarity.tsv (0 off-diagonal similarity), and read_calls.tsv
    (reconcile_dir / "active_barcodes.txt").write_text("barcode01\nbarcode02\n", encoding="utf-8")
    baseline_path = tmp_path / "deacon" / "baseline_similarity.tsv"
    _write_tsv(
        baseline_path,
        ["src_barcode", "target_barcode", "n_queried", "n_matched", "match_rate"],
        [
            {"src_barcode": "barcode01", "target_barcode": "barcode01", "n_queried": 6, "n_matched": 6, "match_rate": 1.0},
            {"src_barcode": "barcode01", "target_barcode": "barcode02", "n_queried": 6, "n_matched": 0, "match_rate": 0.0},
            {"src_barcode": "barcode02", "target_barcode": "barcode01", "n_queried": 6, "n_matched": 0, "match_rate": 0.0},
            {"src_barcode": "barcode02", "target_barcode": "barcode02", "n_queried": 6, "n_matched": 6, "match_rate": 1.0},
        ],
    )

    read_calls_rows = []
    for bc, seqs in (("barcode01", bc1_ref_reads), ("barcode02", bc2_ref_reads)):
        for i, seq in enumerate(seqs):
            read_calls_rows.append(
                {
                    "read_id": f"{bc}_ref_{i}",
                    "read_len": len(seq),
                    "dorado_call": bc,
                    "barbell_call": bc,
                    "barbell_status": "clean_single",
                    "category": "agreement",
                    "bin": "bin1_agreed",
                }
            )
    for rid, seq, d_call, b_call, b_stat, cat in spiked_records:
        read_calls_rows.append(
            {
                "read_id": rid,
                "read_len": len(seq),
                "dorado_call": d_call,
                "barbell_call": b_call,
                "barbell_status": b_stat,
                "category": cat,
                "bin": "bin2_conflict",
            }
        )

    read_calls_path = reconcile_dir / "read_calls.tsv"
    _write_tsv(
        read_calls_path,
        ["read_id", "read_len", "dorado_call", "barbell_call", "barbell_status", "category", "bin"],
        read_calls_rows,
    )

    rc = qc.run_cli(
        [
            "--read-calls",
            str(read_calls_path),
            "--active-barcodes",
            str(reconcile_dir / "active_barcodes.txt"),
            "--hits-dir",
            str(hits_dir),
            "--baseline",
            str(baseline_path),
            "--outdir",
            str(quantify_dir),
        ]
    )
    assert rc == 0

    per_read = {r["read_id"]: r for r in _read_tsv(quantify_dir / "per_read_contamination.tsv")}
    assert per_read["spike_other"]["matched_barcodes"] == "barcode01"
    assert per_read["spike_other"]["verdict"] == "matches_other_barcode"

    assert per_read["spike_barbell"]["matched_barcodes"] == "barcode01"
    assert per_read["spike_barbell"]["verdict"] == "matches_barbell_only"

    assert per_read["spike_chimera"]["matched_barcodes"] == "barcode01,barcode02"
    assert per_read["spike_chimera"]["verdict"] == "multi_barcode_match"

    assert per_read["spike_unmatched"]["matched_barcodes"] == ""
    assert per_read["spike_unmatched"]["verdict"] == "unmatched"

    summary = {r["barcode"]: r for r in _read_tsv(quantify_dir / "barcode_contamination_summary.tsv")}
    assert int(summary["barcode02"]["dorado_confirmed_contaminants"]) == 1
    assert float(summary["barcode02"]["dorado_contamination_rate"]) == pytest.approx(1 / 8, rel=1e-5)
    assert int(summary["barcode01"]["barbell_confirmed_contaminants"]) == 0
