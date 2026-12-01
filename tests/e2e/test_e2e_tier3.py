"""Tier 3 E2E Tests: Pairwise Cross-Feature Combinations (14 tests).

Exercises pairwise interactions across F1-F11 using strictly opaque-box
Snakemake execution and documented file/schema contracts.
"""

from __future__ import annotations

from pathlib import Path

from .conftest import (
    RAPID_RIGHT_FLANK,
    count_fastq_records,
    deterministic_dna,
    ensure_workflow_exists,
    extract_run_summary_bins,
    make_chimeric_rapid_read,
    make_rapid_read,
    parse_bool,
    prepare_isolated_workdir,
    read_fastq_ids,
    read_fastq_records,
    read_id_list,
    read_json,
    read_tsv,
    read_tsv_headers,
    run_conda,
    run_snakemake,
    slice_10k_fastq,
    write_fastq,
)


def test_t3_f1_f2_conda_snakemake_tilde_dry_run(tmp_path: Path) -> None:
    ensure_workflow_exists()
    fq = slice_10k_fastq(range(10), tmp_path / "mini.fastq")
    res = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="t3_f1_f2",
        overrides={"dorado": {"bin": "~/dorado-2.2.0-linux-x64/bin/dorado"}},
        dry_run=True,
        cores=1,
    )
    assert res.returncode == 0
    assert "sequencing_summary.txt" in (res.stdout + res.stderr)


def test_t3_f2_f3_config_kit_and_threads_propagate_to_dorado(tmp_path: Path) -> None:
    ensure_workflow_exists()
    fq = slice_10k_fastq(range(30), tmp_path / "thirty.fastq")
    cfg_path, workdir, _cfg = prepare_isolated_workdir(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="t3_f2_f3",
        overrides={"kit": "SQK-RBK114-96", "dorado": {"threads": 2}},
    )
    target = str(workdir / "results" / "t3_f2_f3" / "dorado" / "sequencing_summary.txt")
    res = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="t3_f2_f3",
        targets=[target],
        cores=2,
        existing_workdir=workdir,
        existing_config_path=cfg_path,
    )
    rows = read_tsv(res.run_dir / "dorado" / "sequencing_summary.txt")
    assert len(rows) == 30
    classified = [r for r in rows if r["barcode_arrangement"] != "unclassified"]
    assert classified
    assert all(r["barcode_kit"] == "SQK-RBK114-96" for r in classified)


def test_t3_f3_f4_dorado_trimmed_vs_barbell_dropped_conflict(zero_hit_deacon_run) -> None:
    run_dir = zero_hit_deacon_run.run_dir
    dorado_rows = {
        r["read_id"]: r for r in read_tsv(run_dir / "dorado" / "sequencing_summary.txt")
    }
    filtered_ids = {r["read_id"] for r in read_tsv(run_dir / "barbell" / "filtered.tsv")}
    calls = {r["read_id"]: r for r in read_tsv(run_dir / "reconcile" / "read_calls.tsv")}

    assert dorado_rows["zh_chim_unrelated"]["barcode_arrangement"] == "barcode01"
    assert "zh_chim_unrelated" not in filtered_ids
    assert calls["zh_chim_unrelated"]["bin"] == "bin2_conflict"
    assert calls["zh_chim_unrelated"]["dorado_call"] == "barcode01"


def test_t3_f4_f5_barbell_rbk_and_bc_labels_normalized(gz_multitoken_rbk_run) -> None:
    run_dir = gz_multitoken_rbk_run.run_dir
    anno_labels = {r["label"] for r in read_tsv(run_dir / "barbell" / "anno.tsv")}
    assert {"BC01", "BC09", "RBK26", "RBK54"}.issubset(anno_labels)
    calls = {r["read_id"]: r for r in read_tsv(run_dir / "reconcile" / "read_calls.tsv")}
    assert calls["gz_BC01_0"]["barbell_call"] == "barcode01"
    assert calls["gz_RBK26_0"]["barbell_call"] == "barcode26"
    assert calls["gz_RBK54_0"]["barbell_call"] == "barcode54"


def test_t3_f5_f6_normalized_agreement_and_min_agreed_threshold(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    active = read_id_list(run_dir / "reconcile" / "active_barcodes.txt")
    assert "barcode26" in active
    assert "barcode54" in active
    agreed_26 = read_id_list(run_dir / "reconcile" / "agreed_ids" / "barcode26.txt")
    assert len(agreed_26) >= int(tier1_real_300_run.config["reconcile"]["min_agreed_reads"])


def test_t3_f6_f7_checkpoint_dynamic_wildcards_drive_3bin_extraction(low_abundance_run) -> None:
    run_dir = low_abundance_run.run_dir
    assert read_id_list(run_dir / "reconcile" / "active_barcodes.txt") == ["barcode01"]
    dbfq_files = sorted(p.name for p in (run_dir / "dbfq").glob("*.fastq"))
    assert dbfq_files == ["barcode01.fastq"]
    assert (run_dir / "bad" / "bad_barcode.fastq").is_file()
    assert (run_dir / "unclassified" / "both_unclassified.fastq").is_file()


def test_t3_f7_f8_dorado_trimmed_dbfq_passes_sassy_qc_while_bad_retains_flanks(
    tier1_real_300_run,
) -> None:
    run_dir = tier1_real_300_run.run_dir
    qc_rows = [
        r
        for r in read_tsv(run_dir / "qc" / "residual_adapter_check.tsv")
        if r.get("barcode", "").upper() != "TOTAL"
    ]
    tot_reads = sum(int(r["n_reads"]) for r in qc_rows)
    tot_hits = sum(int(r["n_residual_hits"]) for r in qc_rows)
    assert tot_hits / tot_reads <= float(
        tier1_real_300_run.config["reconcile"]["max_residual_adapter_rate"]
    )

    bad_fq = run_dir / "bad" / "bad_barcode.fastq"
    code = (
        "import sassy, sys; "
        "s = sassy.Searcher('dna', rc=True); "
        "pat = sys.argv[1].encode(); "
        "hits = 0\n"
        "with open(sys.argv[2]) as fh:\n"
        "  while fh.readline():\n"
        "    seq = fh.readline().strip().encode()\n"
        "    fh.readline(); fh.readline()\n"
        "    if s.search(pat, seq, 5): hits += 1\n"
        "assert hits > 0, 'Expected rapid flanks in raw Bin 2 FASTQ'\n"
    )
    run_conda(["python", "-c", code, RAPID_RIGHT_FLANK, str(bad_fq)])


def test_t3_f7_f9_dbfq_indexes_screen_raw_bad_fastq(gz_multitoken_rbk_run) -> None:
    run_dir = gz_multitoken_rbk_run.run_dir
    assert (run_dir / "deacon" / "indexes" / "barcode01.idx").is_file()
    matched_bc01 = read_id_list(run_dir / "deacon" / "hits" / "barcode01.matched_ids.txt")
    assert "gz_chim_rbk54_bc01_0" in matched_bc01


def test_t3_f8_f2_config_max_residual_adapter_rate_controls_gate(tmp_path: Path) -> None:
    ensure_workflow_exists()
    payload = deterministic_dna(400, seed=930)
    fq = write_fastq(
        tmp_path / "gate10.fastq",
        [make_rapid_read(f"gate_{i}", "BC01", payload) for i in range(10)],
    )

    def _run_with_threshold(label: str, thresh: float) -> int:
        sub = tmp_path / label
        sub.mkdir()
        cfg_path, workdir, _ = prepare_isolated_workdir(
            tmp_path=sub,
            input_fastq=fq,
            run_name=label,
            overrides={
                "reconcile": {"min_agreed_reads": 5, "max_residual_adapter_rate": thresh},
                "deacon": {"baseline_subsample_reads": 5},
            },
        )
        target_dbfq = workdir / "results" / label / "dbfq" / "barcode01.fastq"
        run_snakemake(
            tmp_path=sub,
            input_fastq=fq,
            run_name=label,
            targets=[str(target_dbfq)],
            cores=4,
            existing_workdir=workdir,
            existing_config_path=cfg_path,
        )
        records = read_fastq_records(target_dbfq)
        hdr, _, _ = records[-1]
        flank_seq = deterministic_dna(120, seed=931) + RAPID_RIGHT_FLANK + deterministic_dna(120, seed=932)
        records[-1] = (hdr, flank_seq, "I" * len(flank_seq))
        write_fastq(target_dbfq, records)
        res = run_snakemake(
            tmp_path=sub,
            input_fastq=fq,
            run_name=label,
            cores=4,
            check=False,
            existing_workdir=workdir,
            existing_config_path=cfg_path,
        )
        return res.returncode

    assert _run_with_threshold("gate_pass", 0.15) == 0
    assert _run_with_threshold("gate_fail", 0.05) != 0


def test_t3_f9_f10_deacon_thresholds_consistent_across_screen_and_baseline(
    tmp_path: Path, homologous_run
) -> None:
    fq = Path(homologous_run.config["input_fastq"])
    strict_res = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="strict_deacon",
        overrides={
            "reconcile": {"min_agreed_reads": 5},
            "deacon": {
                "baseline_subsample_reads": 10,
                "abs_threshold": 2,
                "rel_threshold": 0.85,
            },
        },
        cores=4,
    )

    def _off_diag_rate(run_dir: Path) -> float:
        for r in read_tsv(run_dir / "deacon" / "baseline_similarity.tsv"):
            if r["src_barcode"] == "barcode01" and r["target_barcode"] == "barcode05":
                return float(r["match_rate"])
        raise AssertionError("Missing (barcode01, barcode05) pair")

    perm_rate = _off_diag_rate(homologous_run.run_dir)
    strict_rate = _off_diag_rate(strict_res.run_dir)
    assert strict_rate <= perm_rate

    perm_hits = len(read_id_list(homologous_run.run_dir / "deacon" / "hits" / "barcode05.matched_ids.txt"))
    strict_hits = len(read_id_list(strict_res.run_dir / "deacon" / "hits" / "barcode05.matched_ids.txt"))
    assert strict_hits <= perm_hits


def test_t3_f6_f11_reconcile_3bin_counts_conserved_in_run_summary(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    calls = read_tsv(run_dir / "reconcile" / "read_calls.tsv")
    c_b1 = sum(1 for r in calls if r["bin"] == "bin1_agreed")
    c_b2 = sum(1 for r in calls if r["bin"] == "bin2_conflict")
    c_b3 = sum(1 for r in calls if r["bin"] == "bin3_both_unclassified")

    summary = read_json(run_dir / "quantify" / "run_summary.json")
    b1, b2, b3 = extract_run_summary_bins(summary)
    assert b1 == c_b1
    assert b2 == c_b2
    assert b3 == c_b3


def test_t3_f9_f11_deacon_hits_populate_matrices_and_per_read_table(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    prc = {
        r["read_id"]: r
        for r in read_tsv(run_dir / "quantify" / "per_read_contamination.tsv")
    }
    for bc in read_id_list(run_dir / "reconcile" / "active_barcodes.txt"):
        for rid in read_id_list(run_dir / "deacon" / "hits" / f"{bc}.matched_ids.txt"):
            assert bc in prc[rid]["matched_barcodes"]


def test_t3_f10_f11_baseline_homology_propagates_to_non_homologous_metrics(
    homologous_run,
) -> None:
    run_dir = homologous_run.run_dir
    prc = {
        r["read_id"]: r
        for r in read_tsv(run_dir / "quantify" / "per_read_contamination.tsv")
    }
    assert parse_bool(prc["hom_chim_shared"]["baseline_homologous_pair"]) is True
    assert parse_bool(prc["hom_chim_true_xtalk"]["baseline_homologous_pair"]) is False

    bcs_path = run_dir / "quantify" / "barcode_contamination_summary.tsv"
    key_col = read_tsv_headers(bcs_path)[0]
    by_bc = {r[key_col]: r for r in read_tsv(bcs_path)}
    bc01 = by_bc["barcode01"]
    assert int(bc01["dorado_confirmed_contaminants_non_homologous"]) < int(
        bc01["dorado_confirmed_contaminants"]
    )


def test_t3_f3_f7_gz_multitoken_dorado_tags_preserved_through_seqtk(
    gz_multitoken_rbk_run,
) -> None:
    run_dir = gz_multitoken_rbk_run.run_dir
    pass_fqs = list((run_dir / "dorado").rglob("fastq_pass/barcode01/*.fastq*"))
    assert pass_fqs
    pass_count = sum(count_fastq_records(p) for p in pass_fqs)
    assert pass_count >= count_fastq_records(run_dir / "dbfq" / "barcode01.fastq")
    assert set(read_fastq_ids(run_dir / "dbfq" / "barcode01.fastq")) == set(
        read_id_list(run_dir / "reconcile" / "agreed_ids" / "barcode01.txt")
    )
