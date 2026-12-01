"""Tier 4 E2E Tests: Real-World Application Scenarios (6 comprehensive scenarios).

Covers real ONT dataset execution + Snakemake idempotency, synthetic crosstalk
spike-ins, homologous genome disambiguation, compressed multi-token RBKxx runs,
multi-run isolation & deterministic seeding, and noisy low-abundance runs.
"""

from __future__ import annotations

from pathlib import Path

from .conftest import (
    count_fastq_records,
    deterministic_dna,
    extract_run_summary_baseline_max_off_diag,
    extract_run_summary_bins,
    extract_run_summary_qc_passed,
    extract_run_summary_tool_rate,
    make_chimeric_rapid_read,
    make_rapid_read,
    make_unclassified_read,
    parse_bool,
    read_id_list,
    read_json,
    read_tsv,
    read_tsv_headers,
    run_snakemake,
    slice_10k_fastq,
    write_fastq,
)


def test_t4_s1_real_subset_full_pipeline_and_snakemake_idempotency(tmp_path: Path) -> None:
    fq = slice_10k_fastq(range(500), tmp_path / "real_500.fastq")
    res = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="t4_s1_500",
        overrides={
            "reconcile": {"min_agreed_reads": 5},
            "deacon": {"baseline_subsample_reads": 20, "baseline_seed": 42},
        },
        cores=4,
    )
    run_dir = res.run_dir

    for fname in (
        "per_read_contamination.tsv",
        "barcode_contamination_summary.tsv",
        "contamination_matrix_dorado.tsv",
        "contamination_matrix_barbell.tsv",
        "run_summary.json",
    ):
        assert (run_dir / "quantify" / fname).is_file()

    calls = read_tsv(run_dir / "reconcile" / "read_calls.tsv")
    assert len(calls) == 500
    b1 = sum(1 for r in calls if r["bin"] == "bin1_agreed")
    b2 = sum(1 for r in calls if r["bin"] == "bin2_conflict")
    b3 = sum(1 for r in calls if r["bin"] == "bin3_both_unclassified")
    assert b1 + b2 + b3 == 500

    base_rows = read_tsv(run_dir / "deacon" / "baseline_similarity.tsv")
    diag = [r for r in base_rows if r["src_barcode"] == r["target_barcode"]]
    assert diag and all(float(r["match_rate"]) >= 0.90 for r in diag)

    qc_rows = [
        r
        for r in read_tsv(run_dir / "qc" / "residual_adapter_check.tsv")
        if r.get("barcode", "").upper() != "TOTAL"
    ]
    assert sum(int(r["n_residual_hits"]) for r in qc_rows) / sum(
        int(r["n_reads"]) for r in qc_rows
    ) <= float(res.config["reconcile"]["max_residual_adapter_rate"])

    # Snakemake idempotency check
    dry = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="t4_s1_500",
        dry_run=True,
        cores=4,
        existing_workdir=res.workdir,
        existing_config_path=res.config_path,
    )
    assert dry.returncode == 0
    assert "nothing to be done" in (dry.stdout + dry.stderr).lower()


def test_t4_s2_synthetic_crosstalk_and_chimeric_spikein(tmp_path: Path) -> None:
    g_a = deterministic_dna(500, seed=1101)
    g_b = deterministic_dna(500, seed=1102)
    g_c = deterministic_dna(500, seed=1103)
    unrelated = deterministic_dna(500, seed=1104)

    records = (
        [make_rapid_read(f"s2_bc01_{i}", "BC01", g_a) for i in range(20)]
        + [make_rapid_read(f"s2_bc05_{i}", "BC05", g_b) for i in range(20)]
        + [make_rapid_read(f"s2_bc09_{i}", "BC09", g_c) for i in range(10)]
        + [make_unclassified_read(f"s2_un_{i}", length=400, seed=1200 + i) for i in range(5)]
        + [make_chimeric_rapid_read(f"s2_xtalk_1_5_{i}", "BC01", "BC05", g_b) for i in range(4)]
        + [make_chimeric_rapid_read(f"s2_xtalk_5_9_{i}", "BC05", "BC09", g_c) for i in range(3)]
        + [make_chimeric_rapid_read(f"s2_multi_{i}", "BC01", "BC05", g_a + g_b) for i in range(2)]
        + [make_chimeric_rapid_read("s2_unmatched_0", "BC01", "BC05", unrelated)]
    )
    fq = write_fastq(tmp_path / "s2_crosstalk.fastq", records)
    res = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="t4_s2",
        overrides={
            "reconcile": {"min_agreed_reads": 5},
            "deacon": {"baseline_subsample_reads": 10},
        },
        cores=4,
    )
    run_dir = res.run_dir
    prc = {
        r["read_id"]: r for r in read_tsv(run_dir / "quantify" / "per_read_contamination.tsv")
    }
    assert len(prc) == 10
    for i in range(4):
        assert "barcode05" in prc[f"s2_xtalk_1_5_{i}"]["matched_barcodes"]
    for i in range(3):
        assert "barcode09" in prc[f"s2_xtalk_5_9_{i}"]["matched_barcodes"]
    for i in range(2):
        assert int(prc[f"s2_multi_{i}"]["n_matched_barcodes"]) == 2
    assert int(prc["s2_unmatched_0"]["n_matched_barcodes"]) == 0

    bcs_path = run_dir / "quantify" / "barcode_contamination_summary.tsv"
    key_col = read_tsv_headers(bcs_path)[0]
    by_bc = {r[key_col]: r for r in read_tsv(bcs_path)}
    assert float(by_bc["barcode01"]["dorado_contamination_rate"]) > 0.0
    assert float(by_bc["barcode01"]["barbell_contamination_rate"]) == 0.0

    mat_path = run_dir / "quantify" / "contamination_matrix_dorado.tsv"
    m_hdrs = read_tsv_headers(mat_path)
    m_rows = {r[m_hdrs[0]]: r for r in read_tsv(mat_path)}
    assert int(m_rows["barcode01"]["barcode05"]) == 4
    assert int(m_rows["barcode05"]["barcode09"]) == 3


def test_t4_s3_homologous_genome_vs_true_crosstalk(homologous_run) -> None:
    run_dir = homologous_run.run_dir
    base_rows = read_tsv(run_dir / "deacon" / "baseline_similarity.tsv")
    off_pair = next(
        r
        for r in base_rows
        if r["src_barcode"] == "barcode01" and r["target_barcode"] == "barcode05"
    )
    assert float(off_pair["match_rate"]) > 0.50

    summary = read_json(run_dir / "quantify" / "run_summary.json")
    max_off_diag = extract_run_summary_baseline_max_off_diag(summary)
    assert max_off_diag is not None and max_off_diag > 0.50

    prc = {
        r["read_id"]: r for r in read_tsv(run_dir / "quantify" / "per_read_contamination.tsv")
    }
    assert parse_bool(prc["hom_chim_shared"]["baseline_homologous_pair"]) is True
    assert parse_bool(prc["hom_chim_true_xtalk"]["baseline_homologous_pair"]) is False

    bcs_path = run_dir / "quantify" / "barcode_contamination_summary.tsv"
    key_col = read_tsv_headers(bcs_path)[0]
    bc01 = {r[key_col]: r for r in read_tsv(bcs_path)}["barcode01"]
    assert int(bc01["dorado_confirmed_contaminants_non_homologous"]) < int(
        bc01["dorado_confirmed_contaminants"]
    )


def test_t4_s4_compressed_multitoken_rbk_workflow(gz_multitoken_rbk_run) -> None:
    run_dir = gz_multitoken_rbk_run.run_dir
    active = set(read_id_list(run_dir / "reconcile" / "active_barcodes.txt"))
    assert {"barcode26", "barcode48", "barcode54", "barcode60"}.issubset(active)

    calls = read_tsv(run_dir / "reconcile" / "read_calls.tsv")
    assert len(calls) == 35
    prc = {
        r["read_id"]: r for r in read_tsv(run_dir / "quantify" / "per_read_contamination.tsv")
    }
    assert "barcode01" in prc["gz_chim_rbk54_bc01_0"]["matched_barcodes"]

    summary = read_json(run_dir / "quantify" / "run_summary.json")
    b1, b2, b3 = extract_run_summary_bins(summary)
    assert b1 + b2 + b3 == 35


def test_t4_s5_multi_run_isolation_and_deterministic_seed(tmp_path: Path) -> None:
    fq = slice_10k_fastq(range(40), tmp_path / "shared_40.fastq")
    overrides = {
        "reconcile": {"min_agreed_reads": 2},
        "deacon": {"baseline_subsample_reads": 5, "baseline_seed": 123},
    }
    alpha = run_snakemake(
        tmp_path=tmp_path / "alpha",
        input_fastq=fq,
        run_name="run_alpha",
        overrides=overrides,
        cores=4,
    )
    beta = run_snakemake(
        tmp_path=tmp_path / "beta",
        input_fastq=fq,
        run_name="run_beta",
        overrides=overrides,
        cores=4,
    )
    assert alpha.run_dir != beta.run_dir
    assert (
        alpha.run_dir / "reconcile" / "read_calls.tsv"
    ).read_bytes() == (beta.run_dir / "reconcile" / "read_calls.tsv").read_bytes()
    assert (
        alpha.run_dir / "deacon" / "baseline_similarity.tsv"
    ).read_bytes() == (beta.run_dir / "deacon" / "baseline_similarity.tsv").read_bytes()

    s_a = read_json(alpha.run_dir / "quantify" / "run_summary.json")
    s_b = read_json(beta.run_dir / "quantify" / "run_summary.json")
    assert int(s_a["total_reads"]) == int(s_b["total_reads"]) == 40
    assert extract_run_summary_bins(s_a) == extract_run_summary_bins(s_b)
    assert extract_run_summary_tool_rate(s_a, "dorado") == extract_run_summary_tool_rate(s_b, "dorado")
    assert extract_run_summary_tool_rate(s_a, "barbell") == extract_run_summary_tool_rate(s_b, "barbell")
    assert extract_run_summary_qc_passed(s_a) == extract_run_summary_qc_passed(s_b)
    assert extract_run_summary_baseline_max_off_diag(s_a) == extract_run_summary_baseline_max_off_diag(s_b)


def test_t4_s6_noisy_low_abundance_high_unclassified_run(tmp_path: Path) -> None:
    g_01 = deterministic_dna(500, seed=1301)
    g_05 = deterministic_dna(500, seed=1302)
    g_09 = deterministic_dna(500, seed=1303)
    g_54 = deterministic_dna(500, seed=1304)

    records = (
        [make_rapid_read(f"s6_bc01_{i}", "BC01", g_01) for i in range(15)]
        + [make_rapid_read(f"s6_bc05_{i}", "BC05", g_05) for i in range(12)]
        + [make_rapid_read(f"s6_bc09_{i}", "BC09", g_09) for i in range(3)]
        + [make_rapid_read(f"s6_rbk54_{i}", "RBK54", g_54) for i in range(2)]
        + [make_chimeric_rapid_read(f"s6_conf_09_{i}", "BC09", "BC01", g_01) for i in range(4)]
        + [make_chimeric_rapid_read(f"s6_conf_01_{i}", "BC01", "BC05", g_05) for i in range(4)]
        + [make_unclassified_read(f"s6_un_{i}", length=400, seed=1400 + i) for i in range(40)]
    )
    assert len(records) == 80
    fq = write_fastq(tmp_path / "noisy_80.fastq", records)

    res = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="t4_s6",
        overrides={
            "reconcile": {"min_agreed_reads": 5},
            "deacon": {"baseline_subsample_reads": 10},
        },
        cores=4,
    )
    run_dir = res.run_dir
    assert read_id_list(run_dir / "reconcile" / "active_barcodes.txt") == [
        "barcode01",
        "barcode05",
    ]
    assert not (run_dir / "deacon" / "indexes" / "barcode09.idx").exists()
    assert not (run_dir / "deacon" / "indexes" / "barcode54.idx").exists()

    calls = read_tsv(run_dir / "reconcile" / "read_calls.tsv")
    assert len(calls) == 80
    assert count_fastq_records(run_dir / "unclassified" / "both_unclassified.fastq") == 40
    assert len(read_tsv(run_dir / "quantify" / "per_read_contamination.tsv")) == 8
