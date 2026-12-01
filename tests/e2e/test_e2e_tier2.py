"""Tier 2 E2E Tests: Boundary, Corner-Case & Error-Handling Coverage (58 tests across F1-F11).

Strictly opaque-box: invokes Snakemake/CLI tools in isolated tmp_path directories
and verifies documented contracts, empty-input safety, error handling, and boundaries.
"""

from __future__ import annotations

import os
import re
from pathlib import Path

from .conftest import (
    RAPID_RIGHT_FLANK,
    count_fastq_records,
    deterministic_dna,
    ensure_workflow_exists,
    make_chimeric_rapid_read,
    make_rapid_read,
    make_unclassified_read,
    parse_bool,
    prepare_isolated_workdir,
    read_fastq_ids,
    read_fastq_records,
    read_id_list,
    read_json,
    read_tsv,
    read_tsv_headers,
    revcomp,
    run_conda,
    run_snakemake,
    slice_10k_fastq,
    write_fastq,
)


def _inject_flank_into_last_dbfq_record(dbfq_path: Path, flank_seq: str) -> None:
    """Replace the last record's sequence in dbfq_path with flank-containing DNA."""
    records = read_fastq_records(dbfq_path)
    assert records, f"Expected >=1 record in {dbfq_path}"
    hdr, _seq, _qual = records[-1]
    new_seq = deterministic_dna(120, seed=909) + flank_seq + deterministic_dna(120, seed=910)
    records[-1] = (hdr, new_seq, "I" * len(new_seq))
    write_fastq(dbfq_path, records)


# ===========================================================================
# F1: Tooling boundary & empty-input safety (5 tests)
# ===========================================================================


def test_f1_missing_tool_in_minimal_path_fails() -> None:
    proc = run_conda(
        ["/bin/sh", "-c", "barbell --version"],
        env_override={"PATH": "/bin:/usr/bin"},
        check=False,
    )
    assert proc.returncode != 0


def test_f1_sassy_empty_text_or_zero_edit() -> None:
    code = (
        "import sassy; "
        "s = sassy.Searcher('dna', rc=True); "
        "assert s.search(b'ACGT', b'', 0) == []"
    )
    proc = run_conda(["python", "-c", code])
    assert proc.returncode == 0


def test_f1_seqtk_subseq_empty_id_list_produces_empty_file(tmp_path: Path) -> None:
    fq = slice_10k_fastq(range(10), tmp_path / "ten.fastq")
    ids = tmp_path / "empty_ids.txt"
    ids.write_text("", encoding="utf-8")
    proc = run_conda(["seqtk", "subseq", str(fq), str(ids)])
    assert proc.returncode == 0
    assert proc.stdout == ""


def test_f1_deacon_filter_empty_query_produces_zero_seqs(tmp_path: Path) -> None:
    ref = write_fastq(
        tmp_path / "ref.fastq",
        [make_rapid_read(f"r_{i}", "BC01", deterministic_dna(300, seed=10 + i)) for i in range(3)],
    )
    empty_q = write_fastq(tmp_path / "empty.fastq", [])
    idx = tmp_path / "ref.idx"
    out_fq = tmp_path / "out.fastq"
    sum_json = tmp_path / "sum.json"

    run_conda(["deacon", "index", "build", "-q", str(ref), "-o", str(idx)])
    proc = run_conda(
        [
            "bash",
            "-c",
            f"set -euo pipefail; deacon filter -q --summary '{sum_json}' '{idx}' '{empty_q}' -o '{out_fq}'",
        ]
    )
    assert proc.returncode == 0
    summary = read_json(sum_json)
    assert int(summary["seqs_in"]) == 0
    assert int(summary["seqs_out"]) == 0


def test_f1_barbell_annotate_unclassified_only_fastq(tmp_path: Path) -> None:
    un_fq = write_fastq(
        tmp_path / "unclass.fastq",
        [make_unclassified_read(f"u_{i}", length=300, seed=50 + i) for i in range(5)],
    )
    anno = tmp_path / "anno.tsv"
    proc = run_conda(
        ["barbell", "annotate", "--kit", "SQK-RBK114-96", "-i", str(un_fq), "-t", "2", "-o", str(anno)]
    )
    assert proc.returncode == 0
    assert read_tsv(anno) == []


# ===========================================================================
# F2: Config validation, missing inputs & CLI overrides (5 tests)
# ===========================================================================


def test_f2_missing_input_fastq_fails_cleanly(tmp_path: Path) -> None:
    ensure_workflow_exists()
    missing = tmp_path / "does_not_exist.fastq"
    res = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=missing,
        run_name="missing_fq",
        dry_run=True,
        cores=1,
        check=False,
    )
    assert res.returncode != 0
    combined = (res.stdout + res.stderr).lower()
    assert "does_not_exist" in combined or "input_fastq" in combined or "exist" in combined


def test_f2_invalid_dorado_bin_fails_cleanly(tmp_path: Path) -> None:
    ensure_workflow_exists()
    fq = slice_10k_fastq(range(5), tmp_path / "five.fastq")
    res = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="bad_dorado",
        overrides={"dorado": {"bin": "/nonexistent/dorado_missing_binary"}},
        dry_run=True,
        cores=1,
        check=False,
    )
    assert res.returncode != 0


def test_f2_missing_configfile_fails(tmp_path: Path) -> None:
    ensure_workflow_exists()
    fq = slice_10k_fastq(range(5), tmp_path / "five.fastq")
    _cfg, workdir, _ = prepare_isolated_workdir(tmp_path, fq, run_name="missing_cfg")
    missing_cfg = tmp_path / "no_such_config.yaml"
    proc = run_conda(
        [
            "snakemake",
            "--snakefile",
            str(workdir / "workflow" / "Snakefile"),
            "--directory",
            str(workdir),
            "--configfile",
            str(missing_cfg),
            "-n",
        ],
        cwd=workdir,
        check=False,
    )
    assert proc.returncode != 0


def test_f2_config_override_via_cli_changes_outdir(tmp_path: Path) -> None:
    ensure_workflow_exists()
    fq = slice_10k_fastq(range(5), tmp_path / "five.fastq")
    custom_out = str(tmp_path / "cli_override_out")
    res = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="cli_override",
        dry_run=True,
        cores=1,
        extra_args=["--config", f"outdir={custom_out}"],
    )
    assert res.returncode == 0
    assert custom_out in (res.stdout + res.stderr)


def test_f2_outdir_with_nested_nonexistent_parent(tmp_path: Path) -> None:
    ensure_workflow_exists()
    fq = slice_10k_fastq(range(5), tmp_path / "five.fastq")
    nested_out = tmp_path / "deep" / "nested" / "dir" / "run_out"
    res = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="nested_out",
        outdir=nested_out,
        dry_run=True,
        cores=1,
    )
    assert res.returncode == 0
    assert str(nested_out) in (res.stdout + res.stderr)


# ===========================================================================
# F3: Dorado demux edge cases (5 tests)
# ===========================================================================


def test_f3_dorado_single_read_fastq(single_read_run) -> None:
    rows = read_tsv(single_read_run.run_dir / "dorado" / "sequencing_summary.txt")
    assert len(rows) == 1
    assert rows[0]["barcode_arrangement"] == "barcode01"
    pass_fqs = list((single_read_run.run_dir / "dorado").rglob("fastq_pass/barcode01/*.fastq*"))
    assert sum(count_fastq_records(p) for p in pass_fqs) == 1


def test_f3_dorado_all_unclassified_reads(all_unclassified_run) -> None:
    rows = read_tsv(all_unclassified_run.run_dir / "dorado" / "sequencing_summary.txt")
    assert len(rows) == 10
    assert all(r["barcode_arrangement"] == "unclassified" for r in rows)
    bc_dirs = [
        p
        for p in (all_unclassified_run.run_dir / "dorado").rglob("fastq_pass/barcode*")
        if p.is_dir()
    ]
    assert bc_dirs == []


def test_f3_dorado_multitoken_fastq_header(gz_multitoken_rbk_run) -> None:
    rows = read_tsv(gz_multitoken_rbk_run.run_dir / "dorado" / "sequencing_summary.txt")
    assert rows
    for r in rows:
        assert not any(ch.isspace() for ch in r["read_id"])
        assert "runid=" not in r["read_id"]


def test_f3_dorado_compressed_fastq_gz_input(gz_multitoken_rbk_run) -> None:
    input_count = count_fastq_records(Path(gz_multitoken_rbk_run.config["input_fastq"]))
    rows = read_tsv(gz_multitoken_rbk_run.run_dir / "dorado" / "sequencing_summary.txt")
    assert len(rows) == input_count == 35


def test_f3_dorado_rbk54_maps_to_barcode54(gz_multitoken_rbk_run) -> None:
    rows = {
        r["read_id"]: r["barcode_arrangement"]
        for r in read_tsv(gz_multitoken_rbk_run.run_dir / "dorado" / "sequencing_summary.txt")
    }
    for i in range(5):
        assert rows[f"gz_RBK54_{i}"] == "barcode54"


# ===========================================================================
# F4: Barbell 3-stage edge cases (5 tests)
# ===========================================================================


def test_f4_barbell_empty_filtered_on_all_unclassified(all_unclassified_run) -> None:
    bb_dir = all_unclassified_run.run_dir / "barbell"
    assert (bb_dir / "anno.tsv").is_file()
    assert (bb_dir / "filtered.tsv").is_file()
    assert read_tsv(bb_dir / "anno.tsv") == []
    assert read_tsv(bb_dir / "filtered.tsv") == []


def test_f4_barbell_tandem_chimeric_tags_dropped_from_filtered(zero_hit_deacon_run) -> None:
    bb_dir = zero_hit_deacon_run.run_dir / "barbell"
    anno = [r for r in read_tsv(bb_dir / "anno.tsv") if r["read_id"] == "zh_chim_unrelated"]
    filtered_ids = {r["read_id"] for r in read_tsv(bb_dir / "filtered.tsv")}
    assert len([r for r in anno if r["match_type"] == "Ftag"]) == 2
    assert "zh_chim_unrelated" not in filtered_ids


def test_f4_barbell_same_barcode_chimera_flagged(zero_hit_deacon_run) -> None:
    bb_dir = zero_hit_deacon_run.run_dir / "barbell"
    anno = [r for r in read_tsv(bb_dir / "anno.tsv") if r["read_id"] == "zh_chim_same"]
    assert len([r for r in anno if r["label"] == "BC01"]) == 2
    calls = {
        r["read_id"]: r
        for r in read_tsv(zero_hit_deacon_run.run_dir / "reconcile" / "read_calls.tsv")
    }
    assert calls["zh_chim_same"]["bin"] == "bin2_conflict"
    assert "chimeric_same" in calls["zh_chim_same"]["barbell_status"]


def test_f4_barbell_internal_flank_only_dropped(zero_hit_deacon_run) -> None:
    bb_dir = zero_hit_deacon_run.run_dir / "barbell"
    anno = [r for r in read_tsv(bb_dir / "anno.tsv") if r["read_id"] == "zh_internal_flank"]
    match_types = {r["match_type"] for r in anno}
    assert {"Ftag", "Fflank"}.issubset(match_types)
    filtered_ids = {r["read_id"] for r in read_tsv(bb_dir / "filtered.tsv")}
    assert "zh_internal_flank" not in filtered_ids


def test_f4_barbell_rbk_labels_emitted_as_rbkxx(gz_multitoken_rbk_run) -> None:
    labels = {
        r["label"] for r in read_tsv(gz_multitoken_rbk_run.run_dir / "barbell" / "anno.tsv")
    }
    for expected in ("RBK26", "RBK48", "RBK54", "RBK60"):
        assert expected in labels


# ===========================================================================
# F5: Barcode normalization edge cases (5 tests)
# ===========================================================================


def test_f5_normalize_rbk26_48_54_60_end_to_end(gz_multitoken_rbk_run) -> None:
    run_dir = gz_multitoken_rbk_run.run_dir
    active = set(read_id_list(run_dir / "reconcile" / "active_barcodes.txt"))
    for expected in ("barcode26", "barcode48", "barcode54", "barcode60"):
        assert expected in active
    calls = {
        r["read_id"]: r for r in read_tsv(run_dir / "reconcile" / "read_calls.tsv")
    }
    assert calls["gz_RBK54_0"]["barbell_call"] == "barcode54"
    assert calls["gz_RBK26_0"]["barbell_call"] == "barcode26"


def test_f5_normalize_bc01_to_bc09_zero_padded(gz_multitoken_rbk_run) -> None:
    calls = {
        r["read_id"]: r
        for r in read_tsv(gz_multitoken_rbk_run.run_dir / "reconcile" / "read_calls.tsv")
    }
    assert calls["gz_BC01_0"]["barbell_call"] == "barcode01"
    assert calls["gz_BC09_0"]["barbell_call"] == "barcode09"


def test_f5_normalize_mixed_case_or_kit_prefixed_dorado_label(gz_multitoken_rbk_run) -> None:
    calls = read_tsv(gz_multitoken_rbk_run.run_dir / "reconcile" / "read_calls.tsv")
    for r in calls:
        dc = r["dorado_call"]
        assert dc == "unclassified" or re.fullmatch(r"barcode\d{2}", dc)
        assert "SQK-RBK114-96" not in dc


def test_f5_normalize_unclassified_when_barbell_0_rows(all_unclassified_run) -> None:
    calls = read_tsv(all_unclassified_run.run_dir / "reconcile" / "read_calls.tsv")
    assert len(calls) == 10
    for r in calls:
        assert r["barbell_call"] == "unclassified"
        assert r["barbell_status"] == "unclassified"


def test_f5_normalize_flank_only_not_treated_as_barcode(zero_hit_deacon_run) -> None:
    calls = {
        r["read_id"]: r
        for r in read_tsv(zero_hit_deacon_run.run_dir / "reconcile" / "read_calls.tsv")
    }
    row = calls["zh_flank_only"]
    assert row["barbell_call"] == "unclassified"
    assert "flank" in row["barbell_status"]


# ===========================================================================
# F6: 3-bin reconciliation boundary cases (6 tests)
# ===========================================================================


def test_f6_empty_bin2_all_agreed_or_unclassified(empty_bin2_run) -> None:
    rec_dir = empty_bin2_run.run_dir / "reconcile"
    assert read_id_list(rec_dir / "conflict_ids.txt") == []
    calls = read_tsv(rec_dir / "read_calls.tsv")
    assert sum(1 for r in calls if r["bin"] == "bin2_conflict") == 0


def test_f6_empty_bin3_zero_unclassified(empty_bin3_run) -> None:
    rec_dir = empty_bin3_run.run_dir / "reconcile"
    assert read_id_list(rec_dir / "both_unclassified_ids.txt") == []
    calls = read_tsv(rec_dir / "read_calls.tsv")
    assert sum(1 for r in calls if r["bin"] == "bin3_both_unclassified") == 0


def test_f6_below_min_agreed_reads_excluded_from_active(low_abundance_run) -> None:
    rec_dir = low_abundance_run.run_dir / "reconcile"
    active = read_id_list(rec_dir / "active_barcodes.txt")
    assert active == ["barcode01"]
    assert not (rec_dir / "agreed_ids" / "barcode05.txt").exists()
    assert not (rec_dir / "agreed_ids" / "barcode09.txt").exists()
    calls = {r["read_id"]: r for r in read_tsv(rec_dir / "read_calls.tsv")}
    assert parse_bool(calls["la_bc05_0"]["below_min_agreed_reads"]) is True
    assert parse_bool(calls["la_bc01_0"]["below_min_agreed_reads"]) is False


def test_f6_exact_boundary_min_agreed_reads_included(tmp_path: Path) -> None:
    g1 = deterministic_dna(400, seed=721)
    g2 = deterministic_dna(400, seed=722)
    records = [make_rapid_read(f"b1_{i}", "BC01", g1) for i in range(2)] + [
        make_rapid_read(f"b5_{i}", "BC05", g2) for i in range(1)
    ]
    fq = write_fastq(tmp_path / "exact_min.fastq", records)
    res = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="exact_min",
        overrides={"reconcile": {"min_agreed_reads": 2}, "deacon": {"baseline_subsample_reads": 2}},
        cores=4,
    )
    active = read_id_list(res.run_dir / "reconcile" / "active_barcodes.txt")
    assert active == ["barcode01"]


def test_f6_multitoken_header_and_gz_left_join_100pct(gz_multitoken_rbk_run) -> None:
    calls = read_tsv(gz_multitoken_rbk_run.run_dir / "reconcile" / "read_calls.tsv")
    assert len(calls) == 35
    for r in calls:
        assert not any(ch.isspace() for ch in r["read_id"])


def test_f6_single_read_input_partition_total_one(single_read_run) -> None:
    rec_dir = single_read_run.run_dir / "reconcile"
    calls = read_tsv(rec_dir / "read_calls.tsv")
    assert len(calls) == 1
    assert calls[0]["bin"] == "bin1_agreed"
    assert read_id_list(rec_dir / "active_barcodes.txt") == ["barcode01"]


# ===========================================================================
# F7: 3-bin FASTQ extraction boundary cases (5 tests)
# ===========================================================================


def test_f7_empty_bin2_produces_zero_read_bad_fastq(empty_bin2_run) -> None:
    bad_fq = empty_bin2_run.run_dir / "bad" / "bad_barcode.fastq"
    assert bad_fq.is_file()
    assert count_fastq_records(bad_fq) == 0


def test_f7_empty_bin3_produces_zero_read_unclassified_fastq(empty_bin3_run) -> None:
    un_fq = empty_bin3_run.run_dir / "unclassified" / "both_unclassified.fastq"
    assert un_fq.is_file()
    assert count_fastq_records(un_fq) == 0


def test_f7_gz_input_extracts_valid_uncompressed_bins(gz_multitoken_rbk_run) -> None:
    run_dir = gz_multitoken_rbk_run.run_dir
    for bc in read_id_list(run_dir / "reconcile" / "active_barcodes.txt"):
        dbfq = run_dir / "dbfq" / f"{bc}.fastq"
        assert dbfq.is_file()
        assert dbfq.read_bytes()[:2] != b"\x1f\x8b"
        assert count_fastq_records(dbfq) > 0
    bad_fq = run_dir / "bad" / "bad_barcode.fastq"
    un_fq = run_dir / "unclassified" / "both_unclassified.fastq"
    assert bad_fq.read_bytes()[:2] != b"\x1f\x8b"
    assert un_fq.read_bytes()[:2] != b"\x1f\x8b"


def test_f7_multitoken_header_seqtk_subseq_parity(gz_multitoken_rbk_run) -> None:
    run_dir = gz_multitoken_rbk_run.run_dir
    for bc in read_id_list(run_dir / "reconcile" / "active_barcodes.txt"):
        ids = read_id_list(run_dir / "reconcile" / "agreed_ids" / f"{bc}.txt")
        assert read_fastq_ids(run_dir / "dbfq" / f"{bc}.fastq") and (
            set(read_fastq_ids(run_dir / "dbfq" / f"{bc}.fastq")) == set(ids)
        )
    conflict_ids = read_id_list(run_dir / "reconcile" / "conflict_ids.txt")
    assert set(read_fastq_ids(run_dir / "bad" / "bad_barcode.fastq")) == set(conflict_ids)


def test_f7_below_min_agreed_barcode_has_no_dbfq_file(low_abundance_run) -> None:
    run_dir = low_abundance_run.run_dir
    assert (run_dir / "dbfq" / "barcode01.fastq").is_file()
    assert not (run_dir / "dbfq" / "barcode05.fastq").exists()
    assert not (run_dir / "dbfq" / "barcode09.fastq").exists()


# ===========================================================================
# F8: Residual rapid-flank QC boundaries (5 tests)
# ===========================================================================


def test_f8_residual_adapter_rate_exceeded_fails_pipeline(tmp_path: Path) -> None:
    ensure_workflow_exists()
    payload = deterministic_dna(400, seed=920)
    fq = write_fastq(
        tmp_path / "clean10.fastq",
        [make_rapid_read(f"qc_fwd_{i}", "BC01", payload) for i in range(10)],
    )
    cfg_path, workdir, cfg = prepare_isolated_workdir(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="qc_fail_fwd",
        overrides={"reconcile": {"min_agreed_reads": 5, "max_residual_adapter_rate": 0.01}},
    )
    target_dbfq = workdir / "results" / "qc_fail_fwd" / "dbfq" / "barcode01.fastq"
    step1 = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="qc_fail_fwd",
        targets=[str(target_dbfq)],
        cores=4,
        existing_workdir=workdir,
        existing_config_path=cfg_path,
    )
    assert step1.returncode == 0
    _inject_flank_into_last_dbfq_record(step1.run_dir / "dbfq" / "barcode01.fastq", RAPID_RIGHT_FLANK)
    step2 = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="qc_fail_fwd",
        cores=4,
        check=False,
        existing_workdir=workdir,
        existing_config_path=cfg_path,
    )
    assert step2.returncode != 0


def test_f8_residual_adapter_rc_flank_also_detected(tmp_path: Path) -> None:
    ensure_workflow_exists()
    payload = deterministic_dna(400, seed=921)
    fq = write_fastq(
        tmp_path / "clean10_rc.fastq",
        [make_rapid_read(f"qc_rc_{i}", "BC01", payload) for i in range(10)],
    )
    cfg_path, workdir, _cfg = prepare_isolated_workdir(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="qc_fail_rc",
        overrides={"reconcile": {"min_agreed_reads": 5, "max_residual_adapter_rate": 0.01}},
    )
    target_dbfq = workdir / "results" / "qc_fail_rc" / "dbfq" / "barcode01.fastq"
    step1 = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="qc_fail_rc",
        targets=[str(target_dbfq)],
        cores=4,
        existing_workdir=workdir,
        existing_config_path=cfg_path,
    )
    assert step1.returncode == 0
    _inject_flank_into_last_dbfq_record(
        step1.run_dir / "dbfq" / "barcode01.fastq", revcomp(RAPID_RIGHT_FLANK)
    )
    step2 = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="qc_fail_rc",
        cores=4,
        check=False,
        existing_workdir=workdir,
        existing_config_path=cfg_path,
    )
    assert step2.returncode != 0


def test_f8_residual_adapter_exact_threshold_boundary_passes(tmp_path: Path) -> None:
    ensure_workflow_exists()
    payload = deterministic_dna(400, seed=922)
    fq = write_fastq(
        tmp_path / "clean10_exact.fastq",
        [make_rapid_read(f"qc_ex_{i}", "BC01", payload) for i in range(10)],
    )
    cfg_path, workdir, _cfg = prepare_isolated_workdir(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="qc_exact_pass",
        overrides={
            "reconcile": {"min_agreed_reads": 5, "max_residual_adapter_rate": 0.10},
            "deacon": {"baseline_subsample_reads": 5},
        },
    )
    target_dbfq = workdir / "results" / "qc_exact_pass" / "dbfq" / "barcode01.fastq"
    step1 = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="qc_exact_pass",
        targets=[str(target_dbfq)],
        cores=4,
        existing_workdir=workdir,
        existing_config_path=cfg_path,
    )
    assert step1.returncode == 0
    _inject_flank_into_last_dbfq_record(
        step1.run_dir / "dbfq" / "barcode01.fastq", RAPID_RIGHT_FLANK
    )
    step2 = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="qc_exact_pass",
        cores=4,
        existing_workdir=workdir,
        existing_config_path=cfg_path,
    )
    assert step2.returncode == 0


def test_f8_residual_adapter_zero_threshold_clean_reads_passes(tmp_path: Path) -> None:
    payload = deterministic_dna(400, seed=923)
    fq = write_fastq(
        tmp_path / "clean_zero.fastq",
        [make_rapid_read(f"qc_z_{i}", "BC01", payload) for i in range(6)],
    )
    res = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="qc_zero_thresh",
        overrides={
            "reconcile": {"min_agreed_reads": 5, "max_residual_adapter_rate": 0.0},
            "deacon": {"baseline_subsample_reads": 5},
        },
        cores=4,
    )
    rows = [
        r
        for r in read_tsv(res.run_dir / "qc" / "residual_adapter_check.tsv")
        if r.get("barcode", "").upper() != "TOTAL"
    ]
    assert rows
    assert all(int(r["n_residual_hits"]) == 0 for r in rows)


def test_f8_residual_adapter_empty_active_barcodes_safe(all_unclassified_run) -> None:
    qc_path = all_unclassified_run.run_dir / "qc" / "residual_adapter_check.tsv"
    assert qc_path.is_file()
    rows = [r for r in read_tsv(qc_path) if r.get("barcode", "").upper() != "TOTAL"]
    assert rows == []


# ===========================================================================
# F9: Deacon indexing & screening boundary cases (5 tests)
# ===========================================================================


def test_f9_deacon_zero_hits_on_unrelated_conflict_read(zero_hit_deacon_run) -> None:
    run_dir = zero_hit_deacon_run.run_dir
    for bc in ("barcode01", "barcode05"):
        matched = read_id_list(run_dir / "deacon" / "hits" / f"{bc}.matched_ids.txt")
        assert "zh_chim_unrelated" not in matched


def test_f9_deacon_empty_bin2_screening_safe(empty_bin2_run) -> None:
    run_dir = empty_bin2_run.run_dir
    for bc in read_id_list(run_dir / "reconcile" / "active_barcodes.txt"):
        assert read_id_list(run_dir / "deacon" / "hits" / f"{bc}.matched_ids.txt") == []
        summary = read_json(run_dir / "deacon" / "hits" / f"{bc}.summary.json")
        assert int(summary["seqs_in"]) == 0
        assert int(summary["seqs_out"]) == 0


def test_f9_deacon_below_min_agreed_has_no_index_or_hits(low_abundance_run) -> None:
    run_dir = low_abundance_run.run_dir
    assert (run_dir / "deacon" / "indexes" / "barcode01.idx").is_file()
    assert not (run_dir / "deacon" / "indexes" / "barcode05.idx").exists()
    assert not (run_dir / "deacon" / "hits" / "barcode05.matched_ids.txt").exists()


def test_f9_deacon_single_read_index_builds_and_retains_match(tmp_path: Path) -> None:
    g_bc01 = deterministic_dna(500, seed=940)
    fq = write_fastq(
        tmp_path / "single_idx.fastq",
        [
            make_rapid_read("sidx_ref", "BC01", g_bc01),
            make_chimeric_rapid_read("sidx_chim", "BC05", "BC01", g_bc01),
        ],
    )
    res = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="single_idx",
        overrides={"reconcile": {"min_agreed_reads": 1}, "deacon": {"baseline_subsample_reads": 1}},
        cores=4,
    )
    assert (res.run_dir / "deacon" / "indexes" / "barcode01.idx").stat().st_size > 0
    matched = read_id_list(res.run_dir / "deacon" / "hits" / "barcode01.matched_ids.txt")
    assert matched == ["sidx_chim"]


def test_f9_deacon_retain_mode_not_deplete(zero_hit_deacon_run) -> None:
    run_dir = zero_hit_deacon_run.run_dir
    for bc in read_id_list(run_dir / "reconcile" / "active_barcodes.txt"):
        summary = read_json(run_dir / "deacon" / "hits" / f"{bc}.summary.json")
        assert summary["deplete"] is False


# ===========================================================================
# F10: Baseline cross-check boundary cases (6 tests)
# ===========================================================================


def test_f10_baseline_subsample_exceeds_agreed_reads(low_abundance_run) -> None:
    rows = read_tsv(low_abundance_run.run_dir / "deacon" / "baseline_similarity.tsv")
    assert len(rows) == 1
    assert int(rows[0]["n_queried"]) == 6


def test_f10_baseline_seed_determinism(tmp_path: Path) -> None:
    g1 = deterministic_dna(500, seed=960)
    g2 = deterministic_dna(500, seed=961)
    records = (
        [make_rapid_read(f"det_bc01_{i}", "BC01", g1) for i in range(8)]
        + [make_rapid_read(f"det_bc05_{i}", "BC05", g2) for i in range(8)]
        + [make_chimeric_rapid_read("det_chim", "BC01", "BC05", g2)]
    )
    fq = write_fastq(tmp_path / "det.fastq", records)
    overrides = {
        "reconcile": {"min_agreed_reads": 5},
        "deacon": {"baseline_subsample_reads": 5, "baseline_seed": 42},
    }
    r1 = run_snakemake(tmp_path / "a", fq, run_name="det_a", overrides=overrides, cores=4)
    r2 = run_snakemake(tmp_path / "b", fq, run_name="det_b", overrides=overrides, cores=4)
    b1 = (r1.run_dir / "deacon" / "baseline_similarity.tsv").read_bytes()
    b2 = (r2.run_dir / "deacon" / "baseline_similarity.tsv").read_bytes()
    assert b1 == b2


def test_f10_baseline_single_active_barcode_1x1_matrix(low_abundance_run) -> None:
    rows = read_tsv(low_abundance_run.run_dir / "deacon" / "baseline_similarity.tsv")
    assert len(rows) == 1
    assert rows[0]["src_barcode"] == "barcode01"
    assert rows[0]["target_barcode"] == "barcode01"
    assert float(rows[0]["match_rate"]) >= 0.90


def test_f10_baseline_zero_active_barcodes_empty_table(all_unclassified_run) -> None:
    base_path = all_unclassified_run.run_dir / "deacon" / "baseline_similarity.tsv"
    assert base_path.is_file()
    assert read_tsv(base_path) == []


def test_f10_baseline_homologous_pair_high_off_diagonal(homologous_run) -> None:
    rows = read_tsv(homologous_run.run_dir / "deacon" / "baseline_similarity.tsv")
    pair = [
        r
        for r in rows
        if r["src_barcode"] == "barcode01" and r["target_barcode"] == "barcode05"
    ]
    assert len(pair) == 1
    assert float(pair[0]["match_rate"]) > 0.50


def test_f10_baseline_subsample_exact_boundary(single_read_run) -> None:
    rows = read_tsv(single_read_run.run_dir / "deacon" / "baseline_similarity.tsv")
    assert len(rows) == 1
    assert int(rows[0]["n_queried"]) == 1
    assert float(rows[0]["match_rate"]) == 1.0


# ===========================================================================
# F11: Quantification boundary & edge cases (6 tests)
# ===========================================================================


def test_f11_quantify_empty_bin2_zero_rows_and_zero_rates(empty_bin2_run) -> None:
    q_dir = empty_bin2_run.run_dir / "quantify"
    assert read_tsv(q_dir / "per_read_contamination.tsv") == []
    bcs_headers = read_tsv_headers(q_dir / "barcode_contamination_summary.tsv")
    for r in read_tsv(q_dir / "barcode_contamination_summary.tsv"):
        if r.get(bcs_headers[0], "").upper() == "TOTAL":
            continue
        assert float(r["dorado_contamination_rate"]) == 0.0
        assert float(r["barbell_contamination_rate"]) == 0.0


def test_f11_quantify_zero_hit_conflict_verdict_unmatched(zero_hit_deacon_run) -> None:
    rows = {
        r["read_id"]: r
        for r in read_tsv(zero_hit_deacon_run.run_dir / "quantify" / "per_read_contamination.tsv")
    }
    row = rows["zh_chim_unrelated"]
    assert int(row["n_matched_barcodes"]) == 0
    verdict = row["verdict"].lower()
    assert "unmatched" in verdict or "unknown" in verdict or "no_hit" in verdict


def test_f11_quantify_multi_match_read_recorded(zero_hit_deacon_run) -> None:
    q_dir = zero_hit_deacon_run.run_dir / "quantify"
    rows = {r["read_id"]: r for r in read_tsv(q_dir / "per_read_contamination.tsv")}
    row = rows["zh_chim_multimatch"]
    assert int(row["n_matched_barcodes"]) == 2
    assert "barcode01" in row["matched_barcodes"]
    assert "barcode05" in row["matched_barcodes"]

    mat_headers = read_tsv_headers(q_dir / "contamination_matrix_dorado.tsv")
    assert any("multi" in h.lower() for h in mat_headers)


def test_f11_quantify_below_min_agreed_discordant_read_handled(low_abundance_run) -> None:
    q_dir = low_abundance_run.run_dir / "quantify"
    prc = {r["read_id"]: r for r in read_tsv(q_dir / "per_read_contamination.tsv")}
    assert prc["la_chim_bc05_bc01"]["dorado_call"] == "barcode05"
    mat_rows = read_tsv(q_dir / "contamination_matrix_dorado.tsv")
    first_col = read_tsv_headers(q_dir / "contamination_matrix_dorado.tsv")[0]
    assert any(r[first_col] == "barcode05" for r in mat_rows)


def test_f11_quantify_zero_active_barcodes_graceful(all_unclassified_run) -> None:
    q_dir = all_unclassified_run.run_dir / "quantify"
    for fname in (
        "per_read_contamination.tsv",
        "barcode_contamination_summary.tsv",
        "contamination_matrix_dorado.tsv",
        "contamination_matrix_barbell.tsv",
        "run_summary.json",
    ):
        assert (q_dir / fname).is_file()
    summary = read_json(q_dir / "run_summary.json")
    assert isinstance(summary, dict)


def test_f11_quantify_assigned_equals_agreed_plus_discordant(low_abundance_run) -> None:
    bcs_path = low_abundance_run.run_dir / "quantify" / "barcode_contamination_summary.tsv"
    headers = read_tsv_headers(bcs_path)
    key_col = headers[0]
    for r in read_tsv(bcs_path):
        if r[key_col].upper() == "TOTAL":
            continue
        agreed = int(r["agreed_reads"])
        assert int(r["dorado_total_assigned"]) == agreed + int(r["dorado_discordant_reads"])
        assert int(r["barbell_total_assigned"]) == agreed + int(r["barbell_discordant_reads"])
