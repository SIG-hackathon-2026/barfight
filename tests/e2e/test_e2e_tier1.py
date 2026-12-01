"""Tier 1 E2E Tests: Core Feature Coverage (57 tests across F1-F11).

All tests are strictly opaque-box: invoked via Snakemake / conda subprocesses and
asserted exclusively against documented outputs, configs, and schemas.
"""

from __future__ import annotations

import os
import re
from pathlib import Path

import pytest

from .conftest import (
    CONFIG_DEFAULT_YAML,
    CONFIG_TEST_10K_YAML,
    DORADO_DEFAULT,
    ENV_YAML,
    FIRST_10K_FASTQ,
    GITIGNORE_PATH,
    REPO_ROOT,
    _import_yaml,
    count_fastq_records,
    ensure_workflow_exists,
    extract_run_summary_bins,
    extract_run_summary_qc_passed,
    extract_run_summary_tool_rate,
    load_base_config,
    parse_bool,
    read_fastq_ids,
    read_fastq_lengths,
    read_fastq_records,
    read_id_list,
    read_json,
    read_tsv,
    read_tsv_headers,
    run_conda,
    run_snakemake,
    slice_10k_fastq,
)


def _data_rows_excluding_total(rows: list[dict[str, str]], key_col: str) -> list[dict[str, str]]:
    return [r for r in rows if r.get(key_col, "").strip().upper() != "TOTAL"]


def _numeric_col(row: dict[str, str], *candidates: str) -> float:
    for col in candidates:
        if col in row and row[col] != "":
            return float(row[col])
    raise KeyError(f"None of columns {candidates} found in row keys {list(row.keys())}")


# ===========================================================================
# F1: Conda environment (barfight) & env.yaml tool availability (5 tests)
# ===========================================================================


def test_f1_env_yaml_name_and_dependencies() -> None:
    assert ENV_YAML.is_file(), f"Missing {ENV_YAML}"
    yaml = _import_yaml()
    data = yaml.safe_load(ENV_YAML.read_text(encoding="utf-8"))
    assert data["name"] == "barfight"

    deps_raw: list[str] = []
    for item in data.get("dependencies", []):
        if isinstance(item, str):
            deps_raw.append(item)
        elif isinstance(item, dict) and "pip" in item:
            deps_raw.extend(str(x) for x in item["pip"])

    joined = "\n".join(deps_raw)
    required = [
        "python>=3.10",
        "snakemake>=8",
        "barbell>=0.4.0,<0.5",
        "deacon",
        "seqtk",
        "pandas",
        "biopython",
        "pyyaml",
        "pytest",
        "jupyter",
        "sassy-rs",
    ]
    for dep in required:
        pkg = re.split(r"[<>=!~]", dep)[0]
        assert any(re.split(r"[<>=!~ ]", d)[0] == pkg for d in deps_raw), (
            f"Missing dependency {dep!r} in env.yaml:\n{joined}"
        )
    assert "snakemake>=8" in joined
    assert "barbell>=0.4.0,<0.5" in joined
    assert "python>=3.10" in joined


def test_f1_core_cli_tools_executable() -> None:
    for cmd in (
        ["snakemake", "--version"],
        ["barbell", "--version"],
        ["deacon", "--version"],
        ["pytest", "--version"],
    ):
        proc = run_conda(cmd)
        combined = (proc.stdout + proc.stderr).strip()
        assert combined != "", f"Empty version output for {cmd}"


def test_f1_seqtk_executable(tmp_path: Path) -> None:
    empty_fq = tmp_path / "empty.fq"
    empty_ids = tmp_path / "ids.txt"
    empty_fq.write_text("", encoding="utf-8")
    empty_ids.write_text("", encoding="utf-8")
    proc = run_conda(["seqtk", "subseq", str(empty_fq), str(empty_ids)])
    assert proc.stdout == ""
    usage_proc = run_conda(["seqtk"], check=False)
    assert "seqtk" in (usage_proc.stdout + usage_proc.stderr).lower()


def test_f1_python_libraries_importable() -> None:
    code = (
        "import pandas, Bio, yaml, sassy, pytest; "
        "s = sassy.Searcher('dna', rc=True); "
        "assert hasattr(s, 'search')"
    )
    proc = run_conda(["python", "-c", code])
    assert proc.returncode == 0


def test_f1_dorado_binary_executable() -> None:
    cfg = load_base_config()
    raw_bin = cfg.get("dorado", {}).get("bin", str(DORADO_DEFAULT))
    dorado_bin = Path(os.path.expanduser(str(raw_bin)))
    assert dorado_bin.is_file(), f"Dorado binary missing: {dorado_bin}"
    proc = run_conda([str(dorado_bin), "--version"], env_override=dict(os.environ))
    assert proc.returncode == 0
    assert "2.2.0" in (proc.stdout + proc.stderr)


# ===========================================================================
# F2: Snakemake config, validation, tilde expansion & dry-run DAG (5 tests)
# ===========================================================================


def test_f2_config_files_valid_yaml_and_keys() -> None:
    yaml = _import_yaml()
    for cfg_path in (CONFIG_DEFAULT_YAML, CONFIG_TEST_10K_YAML):
        assert cfg_path.is_file(), f"Missing config file: {cfg_path}"
        cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
        assert isinstance(cfg, dict)
        for key in ("input_fastq", "outdir", "run_name", "kit", "dorado", "reconcile", "deacon"):
            assert key in cfg, f"Missing {key!r} in {cfg_path}"
        assert "bin" in cfg["dorado"]
        assert "min_agreed_reads" in cfg["reconcile"]
        assert "max_residual_adapter_rate" in cfg["reconcile"]
        assert "baseline_subsample_reads" in cfg["deacon"]
        assert "baseline_seed" in cfg["deacon"]


def test_f2_gitignore_excludes_runtime_artifacts() -> None:
    assert GITIGNORE_PATH.is_file(), f"Missing {GITIGNORE_PATH}"
    content = GITIGNORE_PATH.read_text(encoding="utf-8")
    for pattern in (
        "results/",
        ".snakemake/",
        "demux_dorado_out/",
        "logs/",
        "__pycache__/",
        ".pytest_cache/",
        "*.idx",
    ):
        assert pattern in content, f".gitignore missing pattern {pattern!r}"


def test_f2_snakefile_expands_tilde_in_dorado_bin(tmp_path: Path) -> None:
    ensure_workflow_exists()
    fq = slice_10k_fastq(range(10), tmp_path / "mini.fastq")
    res = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="tilde_dry",
        overrides={"dorado": {"bin": "~/dorado-2.2.0-linux-x64/bin/dorado"}},
        dry_run=True,
        cores=1,
    )
    assert res.returncode == 0


def test_f2_snakemake_dry_run_dag_builds(tmp_path: Path) -> None:
    ensure_workflow_exists()
    fq = slice_10k_fastq(range(10), tmp_path / "mini.fastq")
    res = run_snakemake(
        tmp_path=tmp_path,
        input_fastq=fq,
        run_name="dag_dry",
        dry_run=True,
        cores=1,
    )
    assert res.returncode == 0
    combined = res.stdout + "\n" + res.stderr
    for target_name in (
        "sequencing_summary.txt",
        "read_calls.tsv",
        "per_read_contamination.tsv",
        "run_summary.json",
    ):
        assert target_name in combined, (
            f"Planned dry-run DAG output missing documented target {target_name!r}"
        )


def test_f2_config_test_10k_points_to_existing_fastq() -> None:
    yaml = _import_yaml()
    assert CONFIG_TEST_10K_YAML.is_file()
    cfg = yaml.safe_load(CONFIG_TEST_10K_YAML.read_text(encoding="utf-8"))
    fq_path = Path(os.path.expanduser(str(cfg["input_fastq"])))
    if not fq_path.is_absolute():
        fq_path = REPO_ROOT / fq_path
    assert fq_path.is_file(), f"test_10k.yaml input_fastq does not exist: {fq_path}"
    assert fq_path.resolve() == FIRST_10K_FASTQ.resolve()
    assert cfg["kit"] == "SQK-RBK114-96"


# ===========================================================================
# F3: Dorado demux (5 tests)
# ===========================================================================


def test_f3_dorado_done_sentinel_and_summary_exist(tier1_real_300_run) -> None:
    dorado_dir = tier1_real_300_run.run_dir / "dorado"
    assert (dorado_dir / ".dorado.done").is_file()
    summary = dorado_dir / "sequencing_summary.txt"
    assert summary.is_file() and summary.stat().st_size > 0


def test_f3_dorado_summary_row_count_matches_input(tier1_real_300_run) -> None:
    summary = tier1_real_300_run.run_dir / "dorado" / "sequencing_summary.txt"
    headers = read_tsv_headers(summary)
    for col in ("read_id", "barcode_arrangement", "alias", "sequence_length_template"):
        assert col in headers, f"Missing Dorado summary column {col!r}"
    rows = read_tsv(summary)
    assert len(rows) == 300


def test_f3_dorado_summary_barcode_values_valid(tier1_real_300_run) -> None:
    rows = read_tsv(tier1_real_300_run.run_dir / "dorado" / "sequencing_summary.txt")
    assert rows
    for r in rows:
        val = r["barcode_arrangement"]
        assert val == "unclassified" or re.fullmatch(r"barcode\d{2}", val), (
            f"Unexpected barcode_arrangement: {val!r}"
        )


def test_f3_dorado_trimmed_fastqs_present_under_fastq_pass(tier1_real_300_run) -> None:
    dorado_dir = tier1_real_300_run.run_dir / "dorado"
    fastqs = [
        p
        for p in dorado_dir.rglob("*.fastq*")
        if "fastq_pass" in p.parts and p.parent.name.startswith("barcode")
    ]
    assert fastqs, f"No barcode trimmed FASTQs found under {dorado_dir}/**/fastq_pass"
    non_empty = [p for p in fastqs if count_fastq_records(p) > 0]
    assert non_empty
    for hdr, seq, qual in read_fastq_records(non_empty[0])[:10]:
        assert hdr.startswith("@")
        assert len(seq) == len(qual) > 0


def test_f3_dorado_trimming_shortened_barcoded_reads(tier1_real_300_run) -> None:
    raw_lengths = read_fastq_lengths(Path(tier1_real_300_run.config["input_fastq"]))
    rows = read_tsv(tier1_real_300_run.run_dir / "dorado" / "sequencing_summary.txt")
    classified = [r for r in rows if r["barcode_arrangement"] != "unclassified"]
    assert classified
    shortened = sum(
        1
        for r in classified
        if int(r["sequence_length_template"]) < raw_lengths[r["read_id"]]
    )
    assert shortened == len(classified)


# ===========================================================================
# F4: Barbell 3-stage demux (5 tests)
# ===========================================================================


def test_f4_barbell_annotate_outputs_15_column_schema(tier1_real_300_run) -> None:
    anno_path = tier1_real_300_run.run_dir / "barbell" / "anno.tsv"
    expected_cols = [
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
    assert read_tsv_headers(anno_path) == expected_cols
    rows = read_tsv(anno_path)
    assert len(rows) > 0


def test_f4_barbell_inspect_output_nonempty(tier1_real_300_run) -> None:
    inspect_path = tier1_real_300_run.run_dir / "barbell" / "inspect.txt"
    assert inspect_path.is_file()
    text = inspect_path.read_text(encoding="utf-8")
    assert len(text.strip()) > 0


def test_f4_barbell_filter_produces_filtered_tsv(tier1_real_300_run) -> None:
    anno_rows = read_tsv(tier1_real_300_run.run_dir / "barbell" / "anno.tsv")
    filtered_path = tier1_real_300_run.run_dir / "barbell" / "filtered.tsv"
    assert filtered_path.is_file()
    filtered_rows = read_tsv(filtered_path)
    assert 0 < len(filtered_rows) <= len(anno_rows)
    anno_ids = {r["read_id"] for r in anno_rows}
    assert {r["read_id"] for r in filtered_rows}.issubset(anno_ids)


def test_f4_barbell_trim_sentinel_and_fastqs_exist(tier1_real_300_run) -> None:
    bb_dir = tier1_real_300_run.run_dir / "barbell"
    assert (bb_dir / ".trim.done").is_file()
    trimmed_dir = bb_dir / "trimmed"
    assert trimmed_dir.is_dir()
    trimmed_fastqs = list(trimmed_dir.glob("*.fastq*"))
    assert any(count_fastq_records(p) > 0 for p in trimmed_fastqs)


def test_f4_barbell_anno_labels_include_valid_prefixes(tier1_real_300_run) -> None:
    anno_rows = read_tsv(tier1_real_300_run.run_dir / "barbell" / "anno.tsv")
    assert anno_rows
    labels = {r["label"] for r in anno_rows}
    for lbl in labels:
        assert re.fullmatch(r"(BC\d+|RBK\d+|flank)", lbl), f"Unexpected Barbell label: {lbl!r}"
    assert any(lbl.startswith("RBK") for lbl in labels)


# ===========================================================================
# F5: Barcode label normalization (5 tests)
# ===========================================================================


def test_f5_reconcile_calls_normalizes_dorado_and_barbell(tier1_real_300_run) -> None:
    rows = read_tsv(tier1_real_300_run.run_dir / "reconcile" / "read_calls.tsv")
    assert len(rows) == 300
    for r in rows:
        for col in ("dorado_call", "barbell_call"):
            val = r[col]
            assert val == "unclassified" or re.fullmatch(r"barcode\d{2}", val), (
                f"Non-canonical {col}={val!r} for read {r['read_id']}"
            )


def test_f5_rbk_labels_normalized_to_canonical_barcode(tier1_real_300_run) -> None:
    filtered = read_tsv(tier1_real_300_run.run_dir / "barbell" / "filtered.tsv")
    rbk_reads = {
        r["read_id"]: f"barcode{int(r['label'][3:]):02d}"
        for r in filtered
        if r["label"].startswith("RBK")
    }
    assert rbk_reads, "Expected kept RBKxx reads in filtered.tsv"
    calls = {
        r["read_id"]: r["barbell_call"]
        for r in read_tsv(tier1_real_300_run.run_dir / "reconcile" / "read_calls.tsv")
    }
    for rid, expected_bc in rbk_reads.items():
        assert calls[rid] == expected_bc


def test_f5_bc_labels_normalized_to_canonical_barcode(tier1_real_300_run) -> None:
    filtered = read_tsv(tier1_real_300_run.run_dir / "barbell" / "filtered.tsv")
    bc_reads = {
        r["read_id"]: f"barcode{int(r['label'][2:]):02d}"
        for r in filtered
        if r["label"].startswith("BC")
    }
    assert bc_reads
    calls = {
        r["read_id"]: r["barbell_call"]
        for r in read_tsv(tier1_real_300_run.run_dir / "reconcile" / "read_calls.tsv")
    }
    for rid, expected_bc in bc_reads.items():
        assert calls[rid] == expected_bc


def test_f5_active_barcodes_canonical_and_sorted(tier1_real_300_run) -> None:
    active = read_id_list(tier1_real_300_run.run_dir / "reconcile" / "active_barcodes.txt")
    assert len(active) > 0
    for bc in active:
        assert re.fullmatch(r"barcode\d{2}", bc), f"Non-canonical active barcode: {bc!r}"
    assert active == sorted(set(active))


def test_f5_unclassified_normalized_consistently(tier1_real_300_run) -> None:
    anno_ids = {
        r["read_id"] for r in read_tsv(tier1_real_300_run.run_dir / "barbell" / "anno.tsv")
    }
    calls = read_tsv(tier1_real_300_run.run_dir / "reconcile" / "read_calls.tsv")
    unanno = [r for r in calls if r["read_id"] not in anno_ids]
    assert unanno
    for r in unanno:
        assert r["barbell_call"] == "unclassified"
    for r in calls:
        for col in ("dorado_call", "barbell_call"):
            assert r[col] not in ("", "NA", "na", "none", "None")


# ===========================================================================
# F6: 3-bin reconciliation (5 tests)
# ===========================================================================


def test_f6_read_calls_accounts_for_100pct_input_reads(tier1_real_300_run) -> None:
    input_ids = read_fastq_ids(Path(tier1_real_300_run.config["input_fastq"]))
    calls = read_tsv(tier1_real_300_run.run_dir / "reconcile" / "read_calls.tsv")
    call_ids = [r["read_id"] for r in calls]
    assert len(call_ids) == len(set(call_ids)) == len(input_ids) == 300
    assert set(call_ids) == set(input_ids)


def test_f6_three_bins_mutually_exclusive_and_exhaustive(tier1_real_300_run) -> None:
    rec_dir = tier1_real_300_run.run_dir / "reconcile"
    input_ids = set(read_fastq_ids(Path(tier1_real_300_run.config["input_fastq"])))
    calls = read_tsv(rec_dir / "read_calls.tsv")
    assert len(calls) == len(input_ids) == 300

    valid_bins = {"bin1_agreed", "bin2_conflict", "bin3_both_unclassified"}
    assert all(r["bin"] in valid_bins for r in calls)

    bin1_ids = {r["read_id"] for r in calls if r["bin"] == "bin1_agreed"}
    bin2_ids = {r["read_id"] for r in calls if r["bin"] == "bin2_conflict"}
    bin3_ids = {r["read_id"] for r in calls if r["bin"] == "bin3_both_unclassified"}
    assert len(bin1_ids) + len(bin2_ids) + len(bin3_ids) == 300
    assert bin1_ids.isdisjoint(bin2_ids)
    assert bin1_ids.isdisjoint(bin3_ids)
    assert bin2_ids.isdisjoint(bin3_ids)
    assert (bin1_ids | bin2_ids | bin3_ids) == input_ids

    below_min_ids = {r["read_id"] for r in calls if parse_bool(r["below_min_agreed_reads"])}
    assert below_min_ids.issubset(bin1_ids)

    active = read_id_list(rec_dir / "active_barcodes.txt")
    agreed_sets = {bc: set(read_id_list(rec_dir / "agreed_ids" / f"{bc}.txt")) for bc in active}
    conflict_set = set(read_id_list(rec_dir / "conflict_ids.txt"))
    unclass_set = set(read_id_list(rec_dir / "both_unclassified_ids.txt"))

    all_bin_sets = [*agreed_sets.values(), conflict_set, unclass_set]
    total_count = sum(len(s) for s in all_bin_sets)
    union_set = set().union(*all_bin_sets)
    assert total_count == len(union_set) == 300 - len(below_min_ids)
    assert union_set.isdisjoint(below_min_ids)
    assert (union_set | below_min_ids) == input_ids
    assert set().union(*agreed_sets.values()) == bin1_ids - below_min_ids
    assert conflict_set == bin2_ids
    assert unclass_set == bin3_ids


def test_f6_reconcile_summary_counts_sum_to_total(tier1_real_300_run) -> None:
    summary_path = tier1_real_300_run.run_dir / "reconcile" / "reconcile_summary.tsv"
    rows = read_tsv(summary_path)
    assert rows
    headers = read_tsv_headers(summary_path)
    count_col = next(c for c in ("count", "n_reads", "reads") if c in headers)
    frac_col = next((c for c in ("fraction", "frac", "proportion") if c in headers), None)
    group_col = next(
        (c for c in ("level", "group", "summary_type", "section", "type") if c in headers),
        None,
    )

    if group_col:
        groups: dict[str, list[dict[str, str]]] = {}
        for r in rows:
            groups.setdefault(r[group_col], []).append(r)
        for gname, grows in groups.items():
            assert sum(int(r[count_col]) for r in grows) == 300, f"Group {gname} != 300"
            if frac_col:
                assert abs(sum(float(r[frac_col]) for r in grows) - 1.0) < 1e-4
    else:
        filtered = [
            r
            for r in rows
            if all(r.get(k, "").strip().upper() != "TOTAL" for k in headers[:2])
        ]
        assert sum(int(r[count_col]) for r in filtered) == 300
        if frac_col:
            assert abs(sum(float(r[frac_col]) for r in filtered) - 1.0) < 1e-4


def test_f6_dorado_vs_barbell_matrix_conservation(tier1_real_300_run) -> None:
    mat_path = tier1_real_300_run.run_dir / "reconcile" / "dorado_vs_barbell_matrix.tsv"
    headers = read_tsv_headers(mat_path)
    rows = read_tsv(mat_path)
    assert rows and len(headers) >= 2
    row_key = headers[0]
    val_cols = [c for c in headers[1:] if c.lower() not in {"total", "row_total", "sum"}]
    data_rows = [r for r in rows if r[row_key].lower() not in {"total", "col_total", "sum"}]
    grand_total = sum(int(r[c]) for r in data_rows for c in val_cols)
    assert grand_total == 300


def test_f6_id_lists_bare_ids_no_crlf(tier1_real_300_run) -> None:
    rec_dir = tier1_real_300_run.run_dir / "reconcile"
    id_files = [
        rec_dir / "conflict_ids.txt",
        rec_dir / "both_unclassified_ids.txt",
        *sorted((rec_dir / "agreed_ids").glob("*.txt")),
    ]
    assert id_files
    for p in id_files:
        raw = p.read_bytes()
        assert b"\r" not in raw, f"CR byte found in {p}"
        for line in read_id_list(p):
            assert not any(ch.isspace() for ch in line), f"Whitespace in ID line {line!r} in {p}"


# ===========================================================================
# F7: 3-bin FASTQ extraction & count parity (5 tests)
# ===========================================================================


def test_f7_dbfq_files_exist_for_every_active_barcode(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    active = set(read_id_list(run_dir / "reconcile" / "active_barcodes.txt"))
    dbfq_files = {p.stem for p in (run_dir / "dbfq").glob("*.fastq")}
    assert dbfq_files == active


def test_f7_dbfq_record_counts_match_agreed_ids(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    for bc in read_id_list(run_dir / "reconcile" / "active_barcodes.txt"):
        ids = read_id_list(run_dir / "reconcile" / "agreed_ids" / f"{bc}.txt")
        fq_ids = read_fastq_ids(run_dir / "dbfq" / f"{bc}.fastq")
        assert len(fq_ids) == len(ids)
        assert set(fq_ids) == set(ids)


def test_f7_dbfq_uses_dorado_trimmed_sequences(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    dorado_lens = {
        r["read_id"]: int(r["sequence_length_template"])
        for r in read_tsv(run_dir / "dorado" / "sequencing_summary.txt")
    }
    for bc in read_id_list(run_dir / "reconcile" / "active_barcodes.txt"):
        dbfq_lens = read_fastq_lengths(run_dir / "dbfq" / f"{bc}.fastq")
        assert dbfq_lens
        for rid, length in dbfq_lens.items():
            assert length == dorado_lens[rid]


def test_f7_bad_fastq_parity_and_raw_lengths(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    raw_lens = read_fastq_lengths(Path(tier1_real_300_run.config["input_fastq"]))
    conflict_ids = read_id_list(run_dir / "reconcile" / "conflict_ids.txt")
    bad_lens = read_fastq_lengths(run_dir / "bad" / "bad_barcode.fastq")
    assert set(bad_lens.keys()) == set(conflict_ids)
    assert len(bad_lens) == len(conflict_ids)
    for rid, length in bad_lens.items():
        assert length == raw_lens[rid]


def test_f7_unclassified_fastq_parity_and_raw_lengths(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    raw_lens = read_fastq_lengths(Path(tier1_real_300_run.config["input_fastq"]))
    unclass_ids = read_id_list(run_dir / "reconcile" / "both_unclassified_ids.txt")
    un_lens = read_fastq_lengths(run_dir / "unclassified" / "both_unclassified.fastq")
    assert set(un_lens.keys()) == set(unclass_ids)
    assert len(un_lens) == len(unclass_ids)
    for rid, length in un_lens.items():
        assert length == raw_lens[rid]


# ===========================================================================
# F8: Residual rapid-flank QC (5 tests)
# ===========================================================================


def test_f8_residual_adapter_check_tsv_exists_and_schema(tier1_real_300_run) -> None:
    qc_path = tier1_real_300_run.run_dir / "qc" / "residual_adapter_check.tsv"
    assert qc_path.is_file()
    headers = read_tsv_headers(qc_path)
    for col in ("barcode", "n_reads", "n_residual_hits", "residual_rate"):
        assert col in headers


def test_f8_residual_adapter_rows_cover_active_barcodes(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    active = set(read_id_list(run_dir / "reconcile" / "active_barcodes.txt"))
    rows = _data_rows_excluding_total(
        read_tsv(run_dir / "qc" / "residual_adapter_check.tsv"), "barcode"
    )
    by_bc = {r["barcode"]: r for r in rows}
    assert set(by_bc.keys()) == active
    for bc, row in by_bc.items():
        assert int(row["n_reads"]) == count_fastq_records(run_dir / "dbfq" / f"{bc}.fastq")


def test_f8_residual_adapter_overall_rate_within_limit(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    rows = _data_rows_excluding_total(
        read_tsv(run_dir / "qc" / "residual_adapter_check.tsv"), "barcode"
    )
    tot_reads = sum(int(r["n_reads"]) for r in rows)
    tot_hits = sum(int(r["n_residual_hits"]) for r in rows)
    assert tot_reads > 0
    max_rate = float(tier1_real_300_run.config["reconcile"]["max_residual_adapter_rate"])
    assert (tot_hits / tot_reads) <= max_rate


def test_f8_residual_adapter_rate_arithmetic_exact(tier1_real_300_run) -> None:
    rows = _data_rows_excluding_total(
        read_tsv(tier1_real_300_run.run_dir / "qc" / "residual_adapter_check.tsv"),
        "barcode",
    )
    assert rows
    for r in rows:
        n_reads = int(r["n_reads"])
        n_hits = int(r["n_residual_hits"])
        expected = n_hits / n_reads if n_reads > 0 else 0.0
        assert abs(float(r["residual_rate"]) - expected) < 1e-6


def test_f8_residual_adapter_hits_bounded_by_n_reads(tier1_real_300_run) -> None:
    rows = _data_rows_excluding_total(
        read_tsv(tier1_real_300_run.run_dir / "qc" / "residual_adapter_check.tsv"),
        "barcode",
    )
    for r in rows:
        assert 0 <= int(r["n_residual_hits"]) <= int(r["n_reads"])


# ===========================================================================
# F9: Per-barcode Deacon indexing & conflict screening (5 tests)
# ===========================================================================


def test_f9_deacon_indexes_built_for_every_active_barcode(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    active = read_id_list(run_dir / "reconcile" / "active_barcodes.txt")
    assert active
    for bc in active:
        idx = run_dir / "deacon" / "indexes" / f"{bc}.idx"
        assert idx.is_file() and idx.stat().st_size > 0


def test_f9_deacon_hit_outputs_exist_for_every_active_barcode(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    for bc in read_id_list(run_dir / "reconcile" / "active_barcodes.txt"):
        assert (run_dir / "deacon" / "hits" / f"{bc}.matched_ids.txt").is_file()
        assert (run_dir / "deacon" / "hits" / f"{bc}.summary.json").is_file()


def test_f9_deacon_summary_json_schema_and_seqs_in(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    bad_count = count_fastq_records(run_dir / "bad" / "bad_barcode.fastq")
    for bc in read_id_list(run_dir / "reconcile" / "active_barcodes.txt"):
        summary = read_json(run_dir / "deacon" / "hits" / f"{bc}.summary.json")
        matched = read_id_list(run_dir / "deacon" / "hits" / f"{bc}.matched_ids.txt")
        assert summary["deplete"] is False
        assert int(summary["seqs_in"]) == bad_count
        assert int(summary["seqs_out"]) == len(matched)


def test_f9_deacon_matched_ids_subset_of_conflict_ids(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    conflict_set = set(read_id_list(run_dir / "reconcile" / "conflict_ids.txt"))
    for bc in read_id_list(run_dir / "reconcile" / "active_barcodes.txt"):
        matched = set(read_id_list(run_dir / "deacon" / "hits" / f"{bc}.matched_ids.txt"))
        assert matched.issubset(conflict_set)


def test_f9_deacon_matched_ids_have_no_duplicates(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    for bc in read_id_list(run_dir / "reconcile" / "active_barcodes.txt"):
        matched = read_id_list(run_dir / "deacon" / "hits" / f"{bc}.matched_ids.txt")
        assert len(matched) == len(set(matched))


# ===========================================================================
# F10: Baseline homology cross-check (5 tests)
# ===========================================================================


def test_f10_baseline_similarity_tsv_schema_and_pairs(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    base_path = run_dir / "deacon" / "baseline_similarity.tsv"
    assert base_path.is_file()
    headers = read_tsv_headers(base_path)
    for col in ("src_barcode", "target_barcode", "n_queried", "n_matched", "match_rate"):
        assert col in headers
    active = read_id_list(run_dir / "reconcile" / "active_barcodes.txt")
    rows = read_tsv(base_path)
    pairs = {(r["src_barcode"], r["target_barcode"]) for r in rows}
    expected_pairs = {(a, b) for a in active for b in active}
    assert pairs == expected_pairs


def test_f10_baseline_diagonal_self_match_high(tier1_real_300_run) -> None:
    sub_cap = int(tier1_real_300_run.config["deacon"]["baseline_subsample_reads"])
    rows = read_tsv(tier1_real_300_run.run_dir / "deacon" / "baseline_similarity.tsv")
    diag = [r for r in rows if r["src_barcode"] == r["target_barcode"]]
    assert diag
    for r in diag:
        assert float(r["match_rate"]) >= 0.90
        assert int(r["n_queried"]) <= sub_cap


def test_f10_baseline_n_queried_matches_subsampled_reads(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    sub_cap = int(tier1_real_300_run.config["deacon"]["baseline_subsample_reads"])
    agreed_counts = {
        bc: len(read_id_list(run_dir / "reconcile" / "agreed_ids" / f"{bc}.txt"))
        for bc in read_id_list(run_dir / "reconcile" / "active_barcodes.txt")
    }
    rows = read_tsv(run_dir / "deacon" / "baseline_similarity.tsv")
    for r in rows:
        expected_q = min(agreed_counts[r["src_barcode"]], sub_cap)
        assert int(r["n_queried"]) == expected_q
        assert 0 <= int(r["n_matched"]) <= expected_q


def test_f10_baseline_rate_arithmetic_exact(tier1_real_300_run) -> None:
    rows = read_tsv(tier1_real_300_run.run_dir / "deacon" / "baseline_similarity.tsv")
    assert rows
    for r in rows:
        q = int(r["n_queried"])
        m = int(r["n_matched"])
        expected = m / q if q > 0 else 0.0
        assert abs(float(r["match_rate"]) - expected) < 1e-6


def test_f10_baseline_off_diagonal_bounded(tier1_real_300_run) -> None:
    rows = read_tsv(tier1_real_300_run.run_dir / "deacon" / "baseline_similarity.tsv")
    off_diag = [r for r in rows if r["src_barcode"] != r["target_barcode"]]
    assert off_diag
    for r in off_diag:
        assert 0.0 <= float(r["match_rate"]) <= 1.0


# ===========================================================================
# F11: Contamination quantification (7 tests)
# ===========================================================================


def test_f11_per_read_contamination_exact_bin2_parity(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    conflict_ids = read_id_list(run_dir / "reconcile" / "conflict_ids.txt")
    prc_path = run_dir / "quantify" / "per_read_contamination.tsv"
    headers = read_tsv_headers(prc_path)
    for col in (
        "read_id",
        "dorado_call",
        "barbell_call",
        "matched_barcodes",
        "n_matched_barcodes",
        "baseline_homologous_pair",
        "verdict",
    ):
        assert col in headers
    rows = read_tsv(prc_path)
    assert len(rows) == len(conflict_ids)
    assert {r["read_id"] for r in rows} == set(conflict_ids)


def test_f11_barcode_contamination_summary_schema_and_totals(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    bcs_path = run_dir / "quantify" / "barcode_contamination_summary.tsv"
    headers = read_tsv_headers(bcs_path)
    for col in (
        "agreed_reads",
        "dorado_total_assigned",
        "dorado_discordant_reads",
        "dorado_confirmed_contaminants",
        "dorado_contamination_rate",
        "barbell_total_assigned",
        "barbell_discordant_reads",
        "barbell_confirmed_contaminants",
        "barbell_contamination_rate",
    ):
        assert col in headers
    rows = _data_rows_excluding_total(read_tsv(bcs_path), headers[0])
    active = read_id_list(run_dir / "reconcile" / "active_barcodes.txt")
    expected_agreed_total = sum(
        len(read_id_list(run_dir / "reconcile" / "agreed_ids" / f"{bc}.txt"))
        for bc in active
    )
    assert sum(int(r["agreed_reads"]) for r in rows) >= expected_agreed_total


def test_f11_contamination_matrices_conserve_bin2_counts(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    read_calls = read_tsv(run_dir / "reconcile" / "read_calls.tsv")
    bin2_rows = [r for r in read_calls if r["bin"] == "bin2_conflict"]

    for tool_name, fname in (
        ("dorado", "contamination_matrix_dorado.tsv"),
        ("barbell", "contamination_matrix_barbell.tsv"),
    ):
        mat_path = run_dir / "quantify" / fname
        assert mat_path.is_file()
        headers = read_tsv_headers(mat_path)
        rows = read_tsv(mat_path)
        assert len(headers) >= 2
        row_key = headers[0]
        val_cols = [c for c in headers[1:] if c.lower() not in {"total", "row_total", "sum"}]
        data_rows = [r for r in rows if r[row_key].lower() not in {"total", "col_total", "sum"}]
        matrix_sum = sum(int(r[c]) for r in data_rows for c in val_cols)
        assigned_bin2 = sum(1 for r in bin2_rows if r[f"{tool_name}_call"] != "unclassified")
        # Matrix either covers all Bin 2 reads (incl. unclassified row) or all assigned Bin 2 reads
        assert matrix_sum in {len(bin2_rows), assigned_bin2}, (
            f"{fname} total {matrix_sum} matches neither total bin2 ({len(bin2_rows)}) nor assigned bin2 ({assigned_bin2})"
        )


def test_f11_run_summary_json_schema_and_3bin_conservation(tier1_real_300_run) -> None:
    summary = read_json(tier1_real_300_run.run_dir / "quantify" / "run_summary.json")
    assert isinstance(summary, dict)
    assert int(summary["total_reads"]) == 300
    b1, b2, b3 = extract_run_summary_bins(summary)
    assert b1 + b2 + b3 == 300

    assert extract_run_summary_qc_passed(summary) is True

    for tool in ("dorado", "barbell"):
        rate = extract_run_summary_tool_rate(summary, tool)
        assert 0.0 <= rate <= 1.0


def test_f11_verdict_matches_n_matched_barcodes(tier1_real_300_run) -> None:
    rows = read_tsv(tier1_real_300_run.run_dir / "quantify" / "per_read_contamination.tsv")
    assert rows
    for r in rows:
        n = int(r["n_matched_barcodes"])
        matched = [x for x in r["matched_barcodes"].split(",") if x and x.lower() != "none"]
        verdict = r["verdict"].lower()
        if n == 0:
            assert len(matched) == 0
            assert "unmatched" in verdict or "unknown" in verdict or "no_hit" in verdict
        elif n > 1:
            assert len(matched) == n
            assert "multi" in verdict or "ambig" in verdict
        else:
            assert len(matched) == 1


def test_f11_active_barcodes_counts_match_agreed_ids(tier1_real_300_run) -> None:
    run_dir = tier1_real_300_run.run_dir
    bcs_path = run_dir / "quantify" / "barcode_contamination_summary.tsv"
    headers = read_tsv_headers(bcs_path)
    key_col = headers[0]
    by_bc = {
        r[key_col]: r for r in _data_rows_excluding_total(read_tsv(bcs_path), key_col)
    }
    for bc in read_id_list(run_dir / "reconcile" / "active_barcodes.txt"):
        expected = len(read_id_list(run_dir / "reconcile" / "agreed_ids" / f"{bc}.txt"))
        assert int(by_bc[bc]["agreed_reads"]) == expected


def test_f11_contamination_rates_bounded(tier1_real_300_run) -> None:
    bcs_path = tier1_real_300_run.run_dir / "quantify" / "barcode_contamination_summary.tsv"
    headers = read_tsv_headers(bcs_path)
    for r in _data_rows_excluding_total(read_tsv(bcs_path), headers[0]):
        assert 0.0 <= _numeric_col(r, "dorado_contamination_rate") <= 1.0
        assert 0.0 <= _numeric_col(r, "barbell_contamination_rate") <= 1.0
