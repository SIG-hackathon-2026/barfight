"""Shared opaque-box fixtures and helpers for barfight E2E tests (Tiers 1-4).

Collection-safe: zero module-level imports of ``workflow/`` or YAML configs so
``pytest --collect-only tests/e2e/`` succeeds before workflow implementation lands.
"""

from __future__ import annotations

import csv
import gzip
import json
import os
import random
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

import pytest

# ---------------------------------------------------------------------------
# Repository & Tooling Constants (no I/O at import time)
# ---------------------------------------------------------------------------

REPO_ROOT = Path(__file__).resolve().parents[2]
SNAKEFILE = REPO_ROOT / "workflow" / "Snakefile"
ENV_YAML = REPO_ROOT / "env.yaml"
GITIGNORE_PATH = REPO_ROOT / ".gitignore"
CONFIG_DEFAULT_YAML = REPO_ROOT / "config" / "config.yaml"
CONFIG_TEST_10K_YAML = REPO_ROOT / "config" / "test_10k.yaml"
FIRST_10K_FASTQ = REPO_ROOT / "first_10000_reads.fastq"
DORADO_DEFAULT = Path.home() / "dorado-2.2.0-linux-x64" / "bin" / "dorado"
CONDA_ENV = "barfight"

# Empirically verified SQK-RBK114-96 construct constants (Dorado 2.2.0 + Barbell 0.4.0)
RAPID_LEADER = "CCTGTACTTCGTTCAGTTACGTATTGCT"
RAPID_LEFT_FLANK = "GCTTGGGTGTTTAACC"
RAPID_RIGHT_FLANK = "GTTTTCGCATTTATCGTGAAACGCTTTCGCGTTTTTCGTGCGCCGCTTCA"

# Verified 24 bp rapid barcode sequences from first_10000_reads.fastq
VERIFIED_BARCODES: dict[str, str] = {
    "BC01": "AAGAAAGTTGTCGGTGTCTTTGTG",
    "BC05": "CTTGTCCAGGGTTTGTGTAACCTT",
    "BC09": "AACTAGGCACAGCGAGTCTTGGTT",
    "BC11": "GTTTCATCTATCGGAGGGAATGGA",
    "BC12": "CAGGTAGAAAGAAGCAGAATCGGA",
    "BC13": "AGAACGACTTCCATACTCGTGTGA",
    "BC14": "AACGAGTCTCTTGGGACCCATAGA",
    "BC15": "AGGTCTACCTCGCTAACACCACTG",
    "BC16": "CGTCAACTGACAGTGGTTCGTACT",
    "BC22": "ACCACTGCCATGTATCAAAGTACG",
    "RBK26": "ACTATGCCTTTCCGTGAAACAGTT",
    "RBK39": "TCTGCCACACACTCGTAAGTCCTT",
    "RBK40": "GTCGATACTGGACCTATCCCTTGG",
    "RBK48": "GAGTCCGTGACAACTTCTGAAAGC",
    "RBK54": "GGGTGCCAACTACATACCAAACCT",
    "RBK60": "GAACCCTACTTTGGACAGACACCT",
}

# Verified 0-based read indices in first_10000_reads.fastq
CURATED_10K_INDICES: dict[str, list[int]] = {
    "agreed_barcode09": [17, 25, 33, 39, 47, 52, 80, 85, 93, 102],
    "agreed_barcode15": [16, 20, 30, 34, 48, 82, 84, 97, 131, 135],
    "agreed_barcode12": [0, 21, 42, 51, 116, 171, 196, 198, 211, 273],
    "agreed_barcode16": [4, 9, 54, 63, 111, 155, 170, 231, 233, 258],
    "agreed_barcode54": [14, 49, 73, 136, 374, 519, 787, 861, 1025, 1157],
    "agreed_barcode26": [98, 192, 298, 344, 642, 681, 685, 714, 722, 1274],
    "agreed_barcode39": [426, 507, 647, 1147, 1170],
    "agreed_barcode40": [2286, 2424, 2636, 2672, 2885],
    "agreed_barcode48": [43, 277, 380, 454, 797],
    "agreed_barcode60": [149, 357, 365, 398, 535],
    "agreed_barcode02": [183, 1123, 1662],
    "disagree": [5850],
    "chimeric_same": [10, 74, 125, 230, 311],
    "dorado_only_bb_unclass": [521, 705, 752, 873, 1787],
    "dorado_only_bb_filtered": [37, 56, 147, 225, 236],
    "barbell_only_clean": [119, 166, 249, 290, 307],
    "dorado_unclass_bb_flank_filtered": [7, 57, 105, 122, 130],
    "both_unclassified": [66, 120, 159, 161, 178, 212, 213, 336],
}


@dataclass
class SnakemakeResult:
    """Result bundle from an isolated Snakemake execution."""

    returncode: int
    stdout: str
    stderr: str
    workdir: Path
    run_dir: Path
    config_path: Path
    config: dict[str, Any]


# ---------------------------------------------------------------------------
# Lazy Imports & Pre-flight Checks
# ---------------------------------------------------------------------------


def _import_yaml():
    try:
        import yaml  # type: ignore
    except ImportError as exc:
        pytest.fail(
            f"PyYAML is required to run E2E tests (run inside conda env '{CONDA_ENV}'): {exc}"
        )
    return yaml


def ensure_workflow_exists() -> None:
    """Fail cleanly at test runtime if the workflow entrypoint is not yet created."""
    if not SNAKEFILE.is_file():
        pytest.fail(f"Workflow entrypoint missing: {SNAKEFILE}")


def _find_conda() -> str | None:
    found = shutil.which("conda")
    if found:
        return found
    candidate = Path("/home/zwagemaf/UserBinaries/bin/conda")
    if candidate.is_file():
        return str(candidate)
    return None


def _in_barfight_env() -> bool:
    return os.environ.get("CONDA_DEFAULT_ENV") == CONDA_ENV


# ---------------------------------------------------------------------------
# Subprocess Runners
# ---------------------------------------------------------------------------


def run_conda(
    cmd: list[str],
    cwd: Path | None = None,
    env_override: dict[str, str] | None = None,
    check: bool = True,
) -> subprocess.CompletedProcess[str]:
    """Execute a command inside the barfight conda environment."""
    run_cwd = str(cwd or REPO_ROOT)
    if env_override is not None:
        full_cmd = list(cmd)
        proc = subprocess.run(
            full_cmd,
            cwd=run_cwd,
            env=env_override,
            capture_output=True,
            text=True,
        )
    elif _in_barfight_env() and shutil.which(cmd[0]) is not None:
        proc = subprocess.run(
            list(cmd),
            cwd=run_cwd,
            capture_output=True,
            text=True,
        )
    else:
        conda_bin = _find_conda()
        if not conda_bin:
            pytest.fail(
                f"Neither active '{CONDA_ENV}' env nor 'conda' binary found for: {cmd}"
            )
        proc = subprocess.run(
            [conda_bin, "run", "-n", CONDA_ENV, *cmd],
            cwd=run_cwd,
            capture_output=True,
            text=True,
        )

    if check and proc.returncode != 0:
        raise AssertionError(
            f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return proc


# ---------------------------------------------------------------------------
# Dynamic Config Loading, Merging & Isolation
# ---------------------------------------------------------------------------


def load_base_config() -> dict[str, Any]:
    """Dynamically load config/test_10k.yaml (or fallback config/config.yaml)."""
    yaml = _import_yaml()
    for candidate in (CONFIG_TEST_10K_YAML, CONFIG_DEFAULT_YAML):
        if candidate.is_file():
            with candidate.open("r", encoding="utf-8") as fh:
                loaded = yaml.safe_load(fh)
            if isinstance(loaded, dict):
                return loaded
    return {
        "run_name": "e2e",
        "input_fastq": str(FIRST_10K_FASTQ),
        "outdir": "results/e2e",
        "kit": "SQK-RBK114-96",
        "dorado": {"bin": str(DORADO_DEFAULT), "threads": 4, "extra_args": ""},
        "barbell": {"threads": 4},
        "reconcile": {"min_agreed_reads": 5, "max_residual_adapter_rate": 0.01},
        "deacon": {
            "k": 31,
            "w": 15,
            "abs_threshold": 2,
            "rel_threshold": 0.01,
            "threads": 4,
            "run_baseline_cross_check": True,
            "baseline_subsample_reads": 500,
            "baseline_seed": 42,
            "baseline_warn_rate": 0.05,
        },
    }


def deep_merge(base: dict[str, Any], overrides: dict[str, Any]) -> dict[str, Any]:
    """Return a deep-merged copy of ``base`` updated with ``overrides``."""
    out = dict(base)
    for key, val in overrides.items():
        if isinstance(val, dict) and isinstance(out.get(key), dict):
            out[key] = deep_merge(out[key], val)
        else:
            out[key] = val
    return out


_KNOWN_SECTION_KEYS: dict[str, str] = {
    "min_agreed_reads": "reconcile",
    "max_residual_adapter_rate": "reconcile",
    "baseline_subsample_reads": "deacon",
    "baseline_seed": "deacon",
    "baseline_warn_rate": "deacon",
    "run_baseline_cross_check": "deacon",
    "abs_threshold": "deacon",
    "rel_threshold": "deacon",
    "dorado_bin": "dorado",
    "kit": "top",
}


def apply_config_overrides(
    cfg: dict[str, Any], overrides: dict[str, Any] | None
) -> dict[str, Any]:
    """Apply nested or flat overrides onto dynamically loaded workflow config."""
    merged = deep_merge(cfg, {})
    if not overrides:
        return merged

    nested_updates: dict[str, Any] = {}
    for key, val in overrides.items():
        if isinstance(val, dict):
            nested_updates[key] = val
        elif key in merged and not isinstance(merged[key], dict):
            nested_updates[key] = val
        else:
            placed = False
            for section in ("reconcile", "deacon", "dorado", "barbell"):
                if isinstance(merged.get(section), dict) and key in merged[section]:
                    nested_updates.setdefault(section, {})
                    if isinstance(nested_updates[section], dict):
                        nested_updates[section][key] = val
                        placed = True
                        break
            if not placed:
                target_sec = _KNOWN_SECTION_KEYS.get(key)
                if target_sec and target_sec != "top":
                    real_key = "bin" if key == "dorado_bin" else key
                    nested_updates.setdefault(target_sec, {})[real_key] = val
                else:
                    nested_updates[key] = val
    return deep_merge(merged, nested_updates)


def resolve_run_dir(workdir: Path, cfg: dict[str, Any]) -> Path:
    """Resolve the active run output directory from config and workdir."""
    run_name = str(cfg.get("run_name", "e2e_run"))
    raw_out = None
    for key in ("outdir", "results_dir", "output_dir"):
        if key in cfg and cfg[key]:
            raw_out = str(cfg[key])
            break
    if raw_out is None:
        return workdir / "results" / run_name
    out_path = Path(raw_out)
    if not out_path.is_absolute():
        out_path = workdir / out_path
    nested = out_path / run_name
    if (
        not (out_path / "dorado").exists()
        and not (out_path / "reconcile").exists()
        and ((nested / "dorado").exists() or (nested / "reconcile").exists())
    ):
        return nested
    return out_path


def prepare_isolated_workdir(
    tmp_path: Path,
    input_fastq: Path,
    run_name: str = "e2e_run",
    overrides: dict[str, Any] | None = None,
    outdir: Path | None = None,
) -> tuple[Path, Path, dict[str, Any]]:
    """Create an isolated Snakemake working directory and temporary config YAML."""
    yaml = _import_yaml()
    workdir = tmp_path / run_name
    workdir.mkdir(parents=True, exist_ok=True)

    for folder_name in ("workflow", "config"):
        src = REPO_ROOT / folder_name
        dst = workdir / folder_name
        if src.exists() and not dst.exists():
            dst.symlink_to(src, target_is_directory=True)

    cfg = apply_config_overrides(load_base_config(), overrides)
    cfg["input_fastq"] = str(input_fastq)
    cfg["run_name"] = run_name

    resolved_outdir = outdir or (workdir / "results" / run_name)
    cfg["outdir"] = str(resolved_outdir)
    for alt_key in ("results_dir", "output_dir"):
        if alt_key in cfg:
            cfg[alt_key] = str(resolved_outdir)

    # Keep small E2E runs lightweight unless explicitly overridden
    if not overrides or (
        "dorado" not in overrides and "threads" not in overrides
    ):
        if isinstance(cfg.get("dorado"), dict):
            cfg["dorado"].setdefault("threads", 4)
            cfg["dorado"]["threads"] = min(int(cfg["dorado"]["threads"]), 4)
    if not overrides or "barbell" not in overrides:
        if isinstance(cfg.get("barbell"), dict):
            cfg["barbell"]["threads"] = min(int(cfg["barbell"].get("threads", 4)), 4)
    if not overrides or "deacon" not in overrides:
        if isinstance(cfg.get("deacon"), dict):
            cfg["deacon"]["threads"] = min(int(cfg["deacon"].get("threads", 4)), 4)

    config_path = tmp_path / f"{run_name}.config.yaml"
    with config_path.open("w", encoding="utf-8") as fh:
        yaml.safe_dump(cfg, fh, sort_keys=False)

    return config_path, workdir, cfg


def run_snakemake(
    tmp_path: Path,
    input_fastq: Path,
    run_name: str = "e2e_run",
    overrides: dict[str, Any] | None = None,
    targets: list[str] | None = None,
    dry_run: bool = False,
    cores: int = 4,
    extra_args: Iterable[str] = (),
    check: bool = True,
    outdir: Path | None = None,
    existing_workdir: Path | None = None,
    existing_config_path: Path | None = None,
) -> SnakemakeResult:
    """Invoke Snakemake inside an isolated tmp_path directory."""
    ensure_workflow_exists()

    if existing_workdir is not None and existing_config_path is not None:
        workdir = existing_workdir
        config_path = existing_config_path
        yaml = _import_yaml()
        with config_path.open("r", encoding="utf-8") as fh:
            cfg = yaml.safe_load(fh)
        if overrides:
            cfg = apply_config_overrides(cfg, overrides)
            with config_path.open("w", encoding="utf-8") as fh:
                yaml.safe_dump(cfg, fh, sort_keys=False)
    else:
        config_path, workdir, cfg = prepare_isolated_workdir(
            tmp_path=tmp_path,
            input_fastq=input_fastq,
            run_name=run_name,
            overrides=overrides,
            outdir=outdir,
        )

    cmd = [
        "snakemake",
        "--snakefile",
        str(SNAKEFILE),
        "--directory",
        str(workdir),
        "--configfile",
        str(config_path),
        "--cores",
        str(cores),
        "--nolock",
    ]
    if dry_run:
        cmd.append("-n")
    cmd.extend(extra_args)
    if targets:
        cmd.extend(targets)

    proc = run_conda(cmd, cwd=workdir, check=False)
    run_dir = resolve_run_dir(workdir, cfg)

    if check and proc.returncode != 0:
        raise AssertionError(
            f"Snakemake failed (rc={proc.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )

    return SnakemakeResult(
        returncode=proc.returncode,
        stdout=proc.stdout,
        stderr=proc.stderr,
        workdir=workdir,
        run_dir=run_dir,
        config_path=config_path,
        config=cfg,
    )


# ---------------------------------------------------------------------------
# FASTQ Slicing, Synthetic SQK-RBK114-96 Builders & File Parsers
# ---------------------------------------------------------------------------


def revcomp(seq: str) -> str:
    """Return DNA reverse complement."""
    table = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
    return seq.translate(table)[::-1]


def deterministic_dna(length: int, seed: int) -> str:
    """Generate a deterministic random DNA sequence of ``length`` bases."""
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def resolve_barcode_seq(barcode_key: str) -> str:
    """Resolve BCxx, RBKxx, or barcodeXX to verified 24 bp rapid sequence."""
    if barcode_key in VERIFIED_BARCODES:
        return VERIFIED_BARCODES[barcode_key]
    m = re.fullmatch(r"(?:barcode|BC|RBK)(\d{1,2})", barcode_key, flags=re.IGNORECASE)
    if m:
        num = f"{int(m.group(1)):02d}"
        for prefix in ("BC", "RBK"):
            candidate = f"{prefix}{num}"
            if candidate in VERIFIED_BARCODES:
                return VERIFIED_BARCODES[candidate]
    raise KeyError(f"Unsupported synthetic barcode key: {barcode_key}")


def make_rapid_read(
    read_id: str,
    barcode_key: str,
    payload_seq: str,
    leader: str = RAPID_LEADER,
    qual_char: str = "I",
    header_extra: str = "",
    mutate_5p_flank: bool = False,
) -> tuple[str, str, str]:
    """Construct a verified SQK-RBK114-96 single-barcode FASTQ record tuple."""
    bc_seq = resolve_barcode_seq(barcode_key)
    left = RAPID_LEFT_FLANK
    if mutate_5p_flank:
        left = "CCCC" + left[4:]
    seq = f"{leader}{left}{bc_seq}{RAPID_RIGHT_FLANK}{payload_seq}"
    header = f"@{read_id}" + (f" {header_extra.strip()}" if header_extra.strip() else "")
    return header, seq, qual_char * len(seq)


def make_chimeric_rapid_read(
    read_id: str,
    first_barcode: str,
    second_barcode: str,
    payload_seq: str,
    spacer_seq: str | None = None,
    leader: str = "AAAA",
    qual_char: str = "I",
    header_extra: str = "",
) -> tuple[str, str, str]:
    """Construct a tandem chimeric SQK-RBK114-96 read with two rapid tags."""
    bc1 = resolve_barcode_seq(first_barcode)
    bc2 = resolve_barcode_seq(second_barcode)
    spacer = spacer_seq if spacer_seq is not None else deterministic_dna(25, seed=777)
    seq = (
        f"{leader}{RAPID_LEFT_FLANK}{bc1}{RAPID_RIGHT_FLANK}"
        f"{spacer}{RAPID_LEFT_FLANK}{bc2}{RAPID_RIGHT_FLANK}{payload_seq}"
    )
    header = f"@{read_id}" + (f" {header_extra.strip()}" if header_extra.strip() else "")
    return header, seq, qual_char * len(seq)


def make_internal_flank_read(
    read_id: str,
    barcode_key: str,
    payload_seq: str,
    spacer_len: int = 80,
    leader: str = "AAAA",
    qual_char: str = "I",
    header_extra: str = "",
) -> tuple[str, str, str]:
    """Construct a SQK-RBK114-96 read carrying an internal rapid flank."""
    bc = resolve_barcode_seq(barcode_key)
    spacer = deterministic_dna(spacer_len, seed=888)
    seq = (
        f"{leader}{RAPID_LEFT_FLANK}{bc}{RAPID_RIGHT_FLANK}"
        f"{spacer}{RAPID_RIGHT_FLANK}{payload_seq}"
    )
    header = f"@{read_id}" + (f" {header_extra.strip()}" if header_extra.strip() else "")
    return header, seq, qual_char * len(seq)


def make_flank_only_read(
    read_id: str,
    payload_seq: str,
    leader: str = "AAAA",
    qual_char: str = "I",
    header_extra: str = "",
) -> tuple[str, str, str]:
    """Construct a rapid-flank read with mutated/unmatched 24 bp barcode region."""
    mutated_bc = "CCCCCCCCGGGGGGGGTTTTTTTT"
    seq = f"{leader}{RAPID_LEFT_FLANK}{mutated_bc}{RAPID_RIGHT_FLANK}{payload_seq}"
    header = f"@{read_id}" + (f" {header_extra.strip()}" if header_extra.strip() else "")
    return header, seq, qual_char * len(seq)


def make_unclassified_read(
    read_id: str,
    length: int = 400,
    seed: int = 1001,
    qual_char: str = "I",
    header_extra: str = "",
) -> tuple[str, str, str]:
    """Construct an unclassified DNA read lacking rapid flanks or barcodes."""
    seq = deterministic_dna(length, seed=seed)
    header = f"@{read_id}" + (f" {header_extra.strip()}" if header_extra.strip() else "")
    return header, seq, qual_char * len(seq)


def write_fastq(
    out_path: Path,
    records: Iterable[tuple[str, str, str]],
    gzipped: bool = False,
) -> Path:
    """Write FASTQ records ``(header, seq, qual)`` to plain or gzipped FASTQ."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if gzipped else open
    with opener(out_path, "wt", encoding="utf-8") as fh:  # type: ignore[call-overload]
        for header, seq, qual in records:
            hdr = header if header.startswith("@") else f"@{header}"
            fh.write(f"{hdr}\n{seq}\n+\n{qual}\n")
    return out_path


def slice_10k_fastq(
    indices: Iterable[int],
    out_path: Path,
    gzipped: bool = False,
    multi_token_header: bool = False,
    src_fastq: Path = FIRST_10K_FASTQ,
) -> Path:
    """Stream ``first_10000_reads.fastq`` and write exact 0-based read indices."""
    if not src_fastq.is_file():
        pytest.fail(f"Reference FASTQ missing: {src_fastq}")
    wanted = set(indices)
    if not wanted:
        return write_fastq(out_path, [], gzipped=gzipped)
    max_idx = max(wanted)

    selected: dict[int, tuple[str, str, str]] = {}
    src_opener = gzip.open if str(src_fastq).endswith(".gz") else open
    with src_opener(src_fastq, "rt", encoding="utf-8") as fh:  # type: ignore[call-overload]
        idx = 0
        while idx <= max_idx:
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().rstrip("\r\n")
            _plus = fh.readline()
            qual = fh.readline().rstrip("\r\n")
            if idx in wanted:
                hdr = h.rstrip("\r\n")
                if multi_token_header:
                    hdr = f"{hdr} runid=e2e_test ch=1 start_time=2026-12-01T00:00:00Z"
                selected[idx] = (hdr, seq, qual)
            idx += 1

    ordered = [selected[i] for i in sorted(selected)]
    return write_fastq(out_path, ordered, gzipped=gzipped)


def read_fastq_records(path: Path) -> list[tuple[str, str, str]]:
    """Read FASTQ or FASTQ.GZ records into ``(header, seq, qual)`` tuples."""
    if not path.is_file() or path.stat().st_size == 0:
        return []
    opener = gzip.open if str(path).endswith(".gz") else open
    records: list[tuple[str, str, str]] = []
    with opener(path, "rt", encoding="utf-8") as fh:  # type: ignore[call-overload]
        while True:
            hdr = fh.readline()
            if not hdr:
                break
            hdr = hdr.rstrip("\r\n")
            if not hdr:
                continue
            seq = fh.readline().rstrip("\r\n")
            _plus = fh.readline()
            qual = fh.readline().rstrip("\r\n")
            records.append((hdr, seq, qual))
    return records


def count_fastq_records(path: Path) -> int:
    """Count records in a plain or gzipped FASTQ file."""
    return len(read_fastq_records(path))


def read_fastq_ids(path: Path) -> list[str]:
    """Return bare read IDs (first whitespace token without '@') from FASTQ."""
    return [hdr.lstrip("@").split()[0] for hdr, _seq, _qual in read_fastq_records(path)]


def read_fastq_lengths(path: Path) -> dict[str, int]:
    """Map bare read ID to sequence length for all records in a FASTQ file."""
    return {
        hdr.lstrip("@").split()[0]: len(seq)
        for hdr, seq, _qual in read_fastq_records(path)
    }


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Parse a TSV file into a list of dicts (returns [] for empty files)."""
    if not path.is_file() or path.stat().st_size == 0:
        return []
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return []
        return list(reader)


def read_tsv_headers(path: Path) -> list[str]:
    """Return header column names from a TSV file."""
    if not path.is_file() or path.stat().st_size == 0:
        return []
    with path.open("r", encoding="utf-8", newline="") as fh:
        first_line = fh.readline().rstrip("\r\n")
    return first_line.split("\t") if first_line else []


def read_json(path: Path) -> dict[str, Any]:
    """Parse a JSON file into a dictionary."""
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def read_id_list(path: Path) -> list[str]:
    """Read newline-delimited IDs from a text file (empty list if 0 bytes)."""
    if not path.is_file() or path.stat().st_size == 0:
        return []
    with path.open("r", encoding="utf-8") as fh:
        return [line.rstrip("\n") for line in fh if line.rstrip("\n") != ""]


def parse_bool(val: Any) -> bool:
    """Parse flexible string/boolean representations from TSVs or JSON."""
    if isinstance(val, bool):
        return val
    return str(val).strip().lower() in {"true", "1", "yes"}


def extract_run_summary_bins(summary: dict[str, Any]) -> tuple[int, int, int]:
    """Extract ``(bin1_agreed, bin2_conflict, bin3_both_unclassified)`` counts."""
    bins = summary.get("bins")
    if isinstance(bins, dict):
        b1_val = bins.get("bin1_agreed")
        b2_val = bins.get("bin2_conflict")
        b3_val = bins.get("bin3_both_unclassified")
        if all(isinstance(v, dict) and "count" in v for v in (b1_val, b2_val, b3_val)):
            return (
                int(b1_val["count"]),
                int(b2_val["count"]),
                int(b3_val["count"]),
            )
    flat = dict(summary)
    for sub in summary.values():
        if isinstance(sub, dict):
            flat.update(sub)
    b1 = flat.get("bin1_agreed", flat.get("agreed_reads"))
    b2 = flat.get("bin2_conflict", flat.get("conflict_reads"))
    b3 = flat.get("bin3_both_unclassified", flat.get("both_unclassified_reads"))
    if any(v is None or isinstance(v, dict) for v in (b1, b2, b3)):
        raise KeyError(f"Could not extract 3-bin counts from run_summary.json: {summary}")
    return int(b1), int(b2), int(b3)


def extract_run_summary_qc_passed(summary: dict[str, Any]) -> bool:
    """Extract ``residual_adapter_qc.passed`` boolean from ``run_summary.json``."""
    qc = summary.get("residual_adapter_qc")
    if isinstance(qc, dict) and "passed" in qc:
        return parse_bool(qc["passed"])
    for k in ("residual_adapter_qc_pass", "residual_adapter_pass", "qc_pass"):
        if k in summary:
            return parse_bool(summary[k])
    raise KeyError(f"Could not extract residual_adapter_qc.passed from run_summary.json: {summary}")


def extract_run_summary_tool_rate(summary: dict[str, Any], tool: str) -> float:
    """Extract ``overall_contamination_rate`` for ``dorado`` or ``barbell``."""
    section = summary.get(tool)
    if isinstance(section, dict) and "overall_contamination_rate" in section:
        return float(section["overall_contamination_rate"])
    flat_key = f"{tool}_contamination_rate"
    if flat_key in summary:
        return float(summary[flat_key])
    raise KeyError(
        f"Could not extract {tool}.overall_contamination_rate from run_summary.json: {summary}"
    )


def extract_run_summary_baseline_max_off_diag(summary: dict[str, Any]) -> float | None:
    """Extract ``baseline_similarity.max_off_diagonal_rate`` from ``run_summary.json``."""
    base = summary.get("baseline_similarity")
    if isinstance(base, dict) and "max_off_diagonal_rate" in base:
        val = base["max_off_diagonal_rate"]
        return None if val is None else float(val)
    if "baseline_max_off_diagonal" in summary:
        val = summary["baseline_max_off_diagonal"]
        return None if val is None else float(val)
    raise KeyError(
        f"Could not extract baseline_similarity.max_off_diagonal_rate from run_summary.json: {summary}"
    )


# ---------------------------------------------------------------------------
# Shared Session-Scoped Snakemake Run Fixtures (Fast Execution Strategy)
# ---------------------------------------------------------------------------


@pytest.fixture(scope="session")
def tier1_real_300_run(tmp_path_factory: pytest.TempPathFactory) -> SnakemakeResult:
    """Shared full pipeline run on first_10000_reads.fastq[:300] (min_agreed=3)."""
    root = tmp_path_factory.mktemp("t1_real300")
    fq = slice_10k_fastq(range(300), root / "real_300.fastq")
    return run_snakemake(
        tmp_path=root,
        input_fastq=fq,
        run_name="t1_real300",
        overrides={
            "reconcile": {"min_agreed_reads": 3},
            "deacon": {"baseline_subsample_reads": 10, "baseline_seed": 42},
        },
        cores=4,
    )


@pytest.fixture(scope="session")
def empty_bin2_run(tmp_path_factory: pytest.TempPathFactory) -> SnakemakeResult:
    """Shared run with 0 Bin-2 conflict reads (agreed + unclassified only)."""
    root = tmp_path_factory.mktemp("t2_empty_bin2")
    genome_a = deterministic_dna(500, seed=101)
    genome_b = deterministic_dna(500, seed=102)
    records = (
        [make_rapid_read(f"eb2_bc01_{i}", "BC01", genome_a) for i in range(6)]
        + [make_rapid_read(f"eb2_bc05_{i}", "BC05", genome_b) for i in range(6)]
        + [make_unclassified_read(f"eb2_un_{i}", length=400, seed=200 + i) for i in range(4)]
    )
    fq = write_fastq(root / "empty_bin2.fastq", records)
    return run_snakemake(
        tmp_path=root,
        input_fastq=fq,
        run_name="empty_bin2",
        overrides={"reconcile": {"min_agreed_reads": 5}, "deacon": {"baseline_subsample_reads": 10}},
        cores=4,
    )


@pytest.fixture(scope="session")
def empty_bin3_run(tmp_path_factory: pytest.TempPathFactory) -> SnakemakeResult:
    """Shared run with 0 Bin-3 both-unclassified reads."""
    root = tmp_path_factory.mktemp("t2_empty_bin3")
    genome_a = deterministic_dna(500, seed=111)
    genome_b = deterministic_dna(500, seed=112)
    records = (
        [make_rapid_read(f"eb3_bc01_{i}", "BC01", genome_a) for i in range(6)]
        + [make_rapid_read(f"eb3_bc05_{i}", "BC05", genome_b) for i in range(6)]
        + [
            make_chimeric_rapid_read(f"eb3_chim_{i}", "BC01", "BC05", genome_b)
            for i in range(4)
        ]
    )
    fq = write_fastq(root / "empty_bin3.fastq", records)
    return run_snakemake(
        tmp_path=root,
        input_fastq=fq,
        run_name="empty_bin3",
        overrides={"reconcile": {"min_agreed_reads": 5}, "deacon": {"baseline_subsample_reads": 10}},
        cores=4,
    )


@pytest.fixture(scope="session")
def gz_multitoken_rbk_run(tmp_path_factory: pytest.TempPathFactory) -> SnakemakeResult:
    """Shared compressed .fastq.gz run with multi-token headers and RBKxx barcodes."""
    root = tmp_path_factory.mktemp("t2_gz_rbk")
    extra = "runid=r1 ch=42 start_time=2026-12-01T00:00:00Z"
    payloads = {
        "RBK26": deterministic_dna(500, seed=210),
        "RBK48": deterministic_dna(500, seed=211),
        "RBK54": deterministic_dna(500, seed=212),
        "RBK60": deterministic_dna(500, seed=213),
        "BC01": deterministic_dna(500, seed=214),
        "BC09": deterministic_dna(500, seed=215),
    }
    records: list[tuple[str, str, str]] = []
    for key, seq in payloads.items():
        for i in range(5):
            records.append(
                make_rapid_read(f"gz_{key}_{i}", key, seq, header_extra=extra)
            )
    records.append(
        make_chimeric_rapid_read(
            "gz_chim_rbk54_bc01_0", "RBK54", "BC01", payloads["BC01"], header_extra=extra
        )
    )
    records.append(
        make_chimeric_rapid_read(
            "gz_chim_rbk26_bc09_1", "RBK26", "BC09", payloads["BC09"], header_extra=extra
        )
    )
    for i in range(3):
        records.append(
            make_unclassified_read(f"gz_un_{i}", length=400, seed=300 + i, header_extra=extra)
        )
    fq = write_fastq(root / "multitoken_rbk.fastq.gz", records, gzipped=True)
    return run_snakemake(
        tmp_path=root,
        input_fastq=fq,
        run_name="gz_multitoken_rbk",
        overrides={"reconcile": {"min_agreed_reads": 3}, "deacon": {"baseline_subsample_reads": 10}},
        cores=4,
    )


@pytest.fixture(scope="session")
def low_abundance_run(tmp_path_factory: pytest.TempPathFactory) -> SnakemakeResult:
    """Shared run with active BC01 (6), sub-threshold BC05 (2), BC09 (3), RBK54 (2), conflicts & high unclassified."""
    root = tmp_path_factory.mktemp("t2_low_abund")
    g_bc01 = deterministic_dna(500, seed=401)
    g_bc05 = deterministic_dna(500, seed=402)
    g_bc09 = deterministic_dna(500, seed=403)
    g_rbk54 = deterministic_dna(500, seed=404)
    records: list[tuple[str, str, str]] = []
    records.extend(make_rapid_read(f"la_bc01_{i}", "BC01", g_bc01) for i in range(6))
    records.extend(make_rapid_read(f"la_bc05_{i}", "BC05", g_bc05) for i in range(2))
    records.extend(make_rapid_read(f"la_bc09_{i}", "BC09", g_bc09) for i in range(3))
    records.extend(make_rapid_read(f"la_rbk54_{i}", "RBK54", g_rbk54) for i in range(2))
    # Conflict called BC05 by Dorado (inactive barcode)
    records.append(make_chimeric_rapid_read("la_chim_bc05_bc01", "BC05", "BC01", g_bc01))
    # Conflict called BC01 by Dorado
    records.append(make_chimeric_rapid_read("la_chim_bc01_bc05", "BC01", "BC05", g_bc01))
    records.extend(make_unclassified_read(f"la_un_{i}", length=400, seed=450 + i) for i in range(16))
    fq = write_fastq(root / "low_abundance.fastq", records)
    return run_snakemake(
        tmp_path=root,
        input_fastq=fq,
        run_name="low_abundance",
        overrides={
            "reconcile": {"min_agreed_reads": 5},
            "deacon": {"baseline_subsample_reads": 1000, "baseline_seed": 42},
        },
        cores=4,
    )


@pytest.fixture(scope="session")
def zero_hit_deacon_run(tmp_path_factory: pytest.TempPathFactory) -> SnakemakeResult:
    """Shared run covering 0-hit, multi-match, same-barcode chimera, internal-flank, and flank-only."""
    root = tmp_path_factory.mktemp("t2_zero_hit")
    g_bc01 = deterministic_dna(500, seed=501)
    g_bc05 = deterministic_dna(500, seed=502)
    unrelated = deterministic_dna(500, seed=503)
    records = (
        [make_rapid_read(f"zh_bc01_{i}", "BC01", g_bc01) for i in range(6)]
        + [make_rapid_read(f"zh_bc05_{i}", "BC05", g_bc05) for i in range(6)]
        + [make_chimeric_rapid_read("zh_chim_unrelated", "BC01", "BC05", unrelated)]
        + [
            make_chimeric_rapid_read(
                "zh_chim_multimatch", "BC01", "BC05", g_bc01 + g_bc05
            )
        ]
        + [make_chimeric_rapid_read("zh_chim_same", "BC01", "BC01", g_bc01)]
        + [make_internal_flank_read("zh_internal_flank", "BC01", g_bc01)]
        + [make_flank_only_read("zh_flank_only", unrelated)]
        + [make_unclassified_read("zh_un_0", length=400, seed=550)]
    )
    fq = write_fastq(root / "zero_hit.fastq", records)
    return run_snakemake(
        tmp_path=root,
        input_fastq=fq,
        run_name="zero_hit",
        overrides={"reconcile": {"min_agreed_reads": 5}, "deacon": {"baseline_subsample_reads": 10}},
        cores=4,
    )


@pytest.fixture(scope="session")
def all_unclassified_run(tmp_path_factory: pytest.TempPathFactory) -> SnakemakeResult:
    """Shared run with 100% unclassified reads (0 active barcodes, 0 Bin 1)."""
    root = tmp_path_factory.mktemp("t2_all_unclass")
    records = [make_unclassified_read(f"au_{i}", length=400, seed=600 + i) for i in range(10)]
    fq = write_fastq(root / "all_unclassified.fastq", records)
    return run_snakemake(
        tmp_path=root,
        input_fastq=fq,
        run_name="all_unclassified",
        overrides={"reconcile": {"min_agreed_reads": 5}},
        cores=4,
    )


@pytest.fixture(scope="session")
def single_read_run(tmp_path_factory: pytest.TempPathFactory) -> SnakemakeResult:
    """Shared 1-read run (1 clean BC01 read with min_agreed_reads=1)."""
    root = tmp_path_factory.mktemp("t2_single_read")
    g_bc01 = deterministic_dna(500, seed=701)
    fq = write_fastq(root / "single.fastq", [make_rapid_read("single_bc01_0", "BC01", g_bc01)])
    return run_snakemake(
        tmp_path=root,
        input_fastq=fq,
        run_name="single_read",
        overrides={
            "reconcile": {"min_agreed_reads": 1},
            "deacon": {"baseline_subsample_reads": 1},
        },
        cores=4,
    )


@pytest.fixture(scope="session")
def homologous_run(tmp_path_factory: pytest.TempPathFactory) -> SnakemakeResult:
    """Shared homologous genome run: BC01 & BC05 share 500bp; BC09 is distinct."""
    root = tmp_path_factory.mktemp("t2_homologous")
    shared = deterministic_dna(500, seed=800)
    g_a = deterministic_dna(300, seed=801)
    g_b = deterministic_dna(300, seed=802)
    g_c = deterministic_dna(600, seed=803)
    records = (
        [make_rapid_read(f"hom_bc01_{i}", "BC01", g_a + shared) for i in range(6)]
        + [make_rapid_read(f"hom_bc05_{i}", "BC05", g_b + shared) for i in range(6)]
        + [make_rapid_read(f"hom_bc09_{i}", "BC09", g_c) for i in range(6)]
        + [make_chimeric_rapid_read("hom_chim_shared", "BC01", "BC05", g_b)]
        + [make_chimeric_rapid_read("hom_chim_true_xtalk", "BC01", "BC09", g_c)]
    )
    fq = write_fastq(root / "homologous.fastq", records)
    return run_snakemake(
        tmp_path=root,
        input_fastq=fq,
        run_name="homologous",
        overrides={
            "reconcile": {"min_agreed_reads": 5},
            "deacon": {"baseline_subsample_reads": 10, "baseline_warn_rate": 0.05},
        },
        cores=4,
    )
