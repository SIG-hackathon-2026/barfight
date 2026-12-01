#!/usr/bin/env python3
"""Quantify barcode contamination and crosstalk from reconciliation and Deacon hits."""

from __future__ import annotations

import argparse
import csv
import glob
import json
import os
from collections import Counter, defaultdict
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

NON_BARCODE_LABELS = {
    "",
    "unclassified",
    "none",
    "na",
    "nan",
    "null",
    "mixed",
    "chimeric",
    "flank",
    "filtered_out",
}

VERDICT_VALUES = (
    "matches_dorado_only",
    "matches_barbell_only",
    "matches_other_barcode",
    "multi_barcode_match",
    "unmatched",
)


def is_classified_barcode(label: Optional[str]) -> bool:
    """Return True if label represents a specific called barcode rather than unclassified/mixed."""
    val = (label or "").strip()
    return val.lower() not in NON_BARCODE_LABELS


def load_active_barcodes(path: Optional[str]) -> Optional[List[str]]:
    """Read sorted unique active barcodes from file, or return None if path is None."""
    if path is None:
        return None
    if not os.path.exists(path):
        return []
    with open(path, "r", encoding="utf-8") as fh:
        return sorted({line.strip() for line in fh if line.strip()})


def load_read_calls(path: str) -> List[Dict[str, str]]:
    """Load reconcile/read_calls.tsv preserving empty strings."""
    with open(path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [dict(row) for row in reader]


def _parse_matched_ids_file(path: str) -> List[str]:
    if not os.path.exists(path):
        return []
    ids: List[str] = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            stripped = line.strip()
            if stripped:
                ids.append(stripped.split()[0])
    return ids


def load_deacon_hits(
    active_barcodes: Optional[Sequence[str]] = None,
    hits_dir: Optional[str] = None,
    hit_files: Optional[Sequence[str]] = None,
) -> Tuple[List[str], Dict[str, List[str]]]:
    """Load Deacon matched_ids files into (sorted_active_barcodes, read_id -> sorted matched barcodes)."""
    read_to_barcodes: Dict[str, set] = defaultdict(set)
    discovered_barcodes: set = set(active_barcodes or [])

    files_to_read: List[Tuple[str, str]] = []
    if hit_files:
        for fp in hit_files:
            base = os.path.basename(fp)
            if base.endswith(".matched_ids.txt"):
                bc = base[: -len(".matched_ids.txt")]
            else:
                bc = os.path.splitext(base)[0]
            if active_barcodes is None or bc in discovered_barcodes:
                discovered_barcodes.add(bc)
                files_to_read.append((bc, fp))
    elif hits_dir:
        if active_barcodes is not None:
            for bc in active_barcodes:
                files_to_read.append((bc, os.path.join(hits_dir, f"{bc}.matched_ids.txt")))
        else:
            for fp in sorted(glob.glob(os.path.join(hits_dir, "*.matched_ids.txt"))):
                base = os.path.basename(fp)
                bc = base[: -len(".matched_ids.txt")]
                discovered_barcodes.add(bc)
                files_to_read.append((bc, fp))

    for bc, fp in files_to_read:
        for read_id in _parse_matched_ids_file(fp):
            read_to_barcodes[read_id].add(bc)

    sorted_active = sorted(discovered_barcodes)
    return sorted_active, {rid: sorted(bcs) for rid, bcs in read_to_barcodes.items()}


def load_baseline_similarity(
    path: Optional[str],
) -> Tuple[Dict[Tuple[str, str], float], List[Dict[str, object]]]:
    """Load baseline_similarity.tsv into a (src, target) -> match_rate lookup and row list."""
    rates: Dict[Tuple[str, str], float] = {}
    rows: List[Dict[str, object]] = []
    if not path or not os.path.exists(path):
        return rates, rows
    with open(path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            src = (row.get("src_barcode") or "").strip()
            tgt = (row.get("target_barcode") or "").strip()
            if not src or not tgt:
                continue
            rate = float(row.get("match_rate", 0.0) or 0.0)
            n_q = int(float(row.get("n_queried", 0) or 0))
            n_m = int(float(row.get("n_matched", 0) or 0))
            rates[(src, tgt)] = rate
            rows.append(
                {
                    "src_barcode": src,
                    "target_barcode": tgt,
                    "n_queried": n_q,
                    "n_matched": n_m,
                    "match_rate": rate,
                }
            )
    return rates, rows


def load_residual_adapter_qc(
    path: Optional[str],
    max_allowed_rate: float,
) -> Dict[str, object]:
    """Parse qc/residual_adapter_check.tsv and summarize QC pass/fail status."""
    if not path or not os.path.exists(path):
        return {
            "checked": False,
            "overall_residual_rate": None,
            "max_allowed_rate": max_allowed_rate,
            "passed": None,
        }

    total_row = None
    sum_reads = 0
    sum_hits = 0
    with open(path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            bc = (row.get("barcode") or "").strip()
            n_reads = int(float(row.get("n_reads", 0) or 0))
            n_hits = int(float(row.get("n_residual_hits", 0) or 0))
            if bc.upper() in {"TOTAL", "ALL", "OVERALL"}:
                total_row = (n_reads, n_hits, row.get("residual_rate"))
            else:
                sum_reads += n_reads
                sum_hits += n_hits

    if total_row is not None:
        n_reads, n_hits, raw_rate = total_row
        if raw_rate not in (None, ""):
            rate = float(raw_rate)
        else:
            rate = (n_hits / n_reads) if n_reads > 0 else 0.0
    else:
        rate = (sum_hits / sum_reads) if sum_reads > 0 else 0.0
        n_reads = sum_reads
        n_hits = sum_hits

    return {
        "checked": True,
        "total_reads_checked": n_reads,
        "total_residual_hits": n_hits,
        "overall_residual_rate": round(rate, 8),
        "max_allowed_rate": max_allowed_rate,
        "passed": rate <= max_allowed_rate,
    }


def assign_verdict(
    dorado_call: str,
    barbell_call: str,
    matched_barcodes: Sequence[str],
) -> str:
    """Determine per-read contamination verdict from tool calls and Deacon hits."""
    n = len(matched_barcodes)
    if n == 0:
        return "unmatched"
    if n >= 2:
        return "multi_barcode_match"

    matched = matched_barcodes[0]
    d_ok = is_classified_barcode(dorado_call)
    b_ok = is_classified_barcode(barbell_call)

    if d_ok and matched == dorado_call and (not b_ok or matched != barbell_call):
        return "matches_dorado_only"
    if b_ok and matched == barbell_call and (not d_ok or matched != dorado_call):
        return "matches_barbell_only"
    if d_ok and b_ok and matched == dorado_call and matched == barbell_call:
        return "matches_dorado_only"
    return "matches_other_barcode"


def is_baseline_homologous(
    dorado_call: str,
    barbell_call: str,
    matched_barcodes: Sequence[str],
    baseline_rates: Dict[Tuple[str, str], float],
    baseline_warn_rate: float,
) -> bool:
    """Return True if any off-diagonal (called, matched) or (matched_i, matched_j) pair exceeds warn rate."""
    if not matched_barcodes or not baseline_rates:
        return False

    called_bcs = [b for b in (dorado_call, barbell_call) if is_classified_barcode(b)]
    for called in called_bcs:
        for matched in matched_barcodes:
            if called == matched:
                continue
            if (
                baseline_rates.get((called, matched), 0.0) > baseline_warn_rate
                or baseline_rates.get((matched, called), 0.0) > baseline_warn_rate
            ):
                return True

    if len(matched_barcodes) >= 2:
        for i in range(len(matched_barcodes)):
            for j in range(i + 1, len(matched_barcodes)):
                m1, m2 = matched_barcodes[i], matched_barcodes[j]
                if m1 == m2:
                    continue
                if (
                    baseline_rates.get((m1, m2), 0.0) > baseline_warn_rate
                    or baseline_rates.get((m2, m1), 0.0) > baseline_warn_rate
                ):
                    return True

    return False


def quantify(
    read_calls: List[Dict[str, str]],
    active_barcodes: List[str],
    read_to_matches: Dict[str, List[str]],
    baseline_rates: Dict[Tuple[str, str], float],
    baseline_rows: List[Dict[str, object]],
    qc_summary: Dict[str, object],
    baseline_warn_rate: float = 0.05,
) -> Tuple[
    List[Dict[str, object]],
    List[Dict[str, object]],
    Tuple[List[str], List[Dict[str, object]]],
    Tuple[List[str], List[Dict[str, object]]],
    Dict[str, object],
]:
    """Compute per-read rows, per-barcode summaries, confusion matrices, and run summary."""
    active_set = set(active_barcodes)

    bin_counts: Counter = Counter()
    conflict_categories: Counter = Counter()
    verdict_counts: Counter = Counter()

    agreed_by_bc: Counter = Counter()
    dorado_assigned_by_bc: Counter = Counter()
    barbell_assigned_by_bc: Counter = Counter()
    dorado_discordant_by_bc: Counter = Counter()
    barbell_discordant_by_bc: Counter = Counter()
    dorado_conf_by_bc: Counter = Counter()
    dorado_conf_nonhom_by_bc: Counter = Counter()
    barbell_conf_by_bc: Counter = Counter()
    barbell_conf_nonhom_by_bc: Counter = Counter()

    all_classified_barcodes: set = set(active_barcodes)
    dorado_extra_calls: set = set()
    barbell_extra_calls: set = set()

    per_read_rows: List[Dict[str, object]] = []
    dorado_matrix_counts: Dict[str, Counter] = defaultdict(Counter)
    barbell_matrix_counts: Dict[str, Counter] = defaultdict(Counter)

    for row in read_calls:
        read_id = (row.get("read_id") or "").strip()
        raw_len = (row.get("read_len") or "0").strip()
        try:
            read_len: object = int(raw_len)
        except ValueError:
            read_len = raw_len
        dorado_call = (row.get("dorado_call") or "unclassified").strip() or "unclassified"
        barbell_call = (row.get("barbell_call") or "unclassified").strip() or "unclassified"
        barbell_status = (row.get("barbell_status") or "unclassified").strip() or "unclassified"
        category = (row.get("category") or "").strip()
        read_bin = (row.get("bin") or "").strip()

        bin_counts[read_bin] += 1

        if is_classified_barcode(dorado_call):
            all_classified_barcodes.add(dorado_call)
            dorado_assigned_by_bc[dorado_call] += 1
        else:
            dorado_extra_calls.add(dorado_call)

        if is_classified_barcode(barbell_call):
            all_classified_barcodes.add(barbell_call)
            barbell_assigned_by_bc[barbell_call] += 1
        else:
            barbell_extra_calls.add(barbell_call)

        if read_bin == "bin1_agreed":
            if is_classified_barcode(dorado_call):
                agreed_by_bc[dorado_call] += 1
        elif read_bin == "bin2_conflict":
            conflict_categories[category] += 1
            matched = [bc for bc in read_to_matches.get(read_id, []) if bc in active_set]
            matched = sorted(set(matched))
            n_matched = len(matched)
            homologous = is_baseline_homologous(
                dorado_call,
                barbell_call,
                matched,
                baseline_rates,
                baseline_warn_rate,
            )
            verdict = assign_verdict(dorado_call, barbell_call, matched)
            verdict_counts[verdict] += 1

            per_read_rows.append(
                {
                    "read_id": read_id,
                    "read_len": read_len,
                    "dorado_call": dorado_call,
                    "barbell_call": barbell_call,
                    "barbell_status": barbell_status,
                    "conflict_category": category,
                    "matched_barcodes": ",".join(matched),
                    "n_matched_barcodes": n_matched,
                    "baseline_homologous_pair": homologous,
                    "verdict": verdict,
                }
            )

            if n_matched == 0:
                origin_col = "unmatched"
            elif n_matched >= 2:
                origin_col = "multi_match"
            else:
                origin_col = matched[0]

            dorado_matrix_counts[dorado_call][origin_col] += 1
            barbell_matrix_counts[barbell_call][origin_col] += 1

            if is_classified_barcode(dorado_call):
                dorado_discordant_by_bc[dorado_call] += 1
                if n_matched == 1 and matched[0] != dorado_call:
                    dorado_conf_by_bc[dorado_call] += 1
                    if not homologous:
                        dorado_conf_nonhom_by_bc[dorado_call] += 1

            if is_classified_barcode(barbell_call):
                barbell_discordant_by_bc[barbell_call] += 1
                if n_matched == 1 and matched[0] != barbell_call:
                    barbell_conf_by_bc[barbell_call] += 1
                    if not homologous:
                        barbell_conf_nonhom_by_bc[barbell_call] += 1

    sorted_barcodes = sorted(all_classified_barcodes)

    summary_rows: List[Dict[str, object]] = []
    for bc in sorted_barcodes:
        d_tot = dorado_assigned_by_bc[bc]
        d_disc = dorado_discordant_by_bc[bc]
        d_conf = dorado_conf_by_bc[bc]
        d_conf_nh = dorado_conf_nonhom_by_bc[bc]
        d_rate = (d_conf / d_tot) if d_tot > 0 else 0.0

        b_tot = barbell_assigned_by_bc[bc]
        b_disc = barbell_discordant_by_bc[bc]
        b_conf = barbell_conf_by_bc[bc]
        b_conf_nh = barbell_conf_nonhom_by_bc[bc]
        b_rate = (b_conf / b_tot) if b_tot > 0 else 0.0

        summary_rows.append(
            {
                "barcode": bc,
                "agreed_reads": agreed_by_bc[bc],
                "dorado_total_assigned": d_tot,
                "dorado_discordant_reads": d_disc,
                "dorado_confirmed_contaminants": d_conf,
                "dorado_confirmed_contaminants_non_homologous": d_conf_nh,
                "dorado_contamination_rate": round(d_rate, 6),
                "barbell_total_assigned": b_tot,
                "barbell_discordant_reads": b_disc,
                "barbell_confirmed_contaminants": b_conf,
                "barbell_confirmed_contaminants_non_homologous": b_conf_nh,
                "barbell_contamination_rate": round(b_rate, 6),
            }
        )

    matrix_cols = list(active_barcodes) + ["multi_match", "unmatched"]

    def _build_matrix(
        counts: Dict[str, Counter], extra_non_barcodes: set
    ) -> Tuple[List[str], List[Dict[str, object]]]:
        non_bc_rows = sorted(
            {c for c in extra_non_barcodes if c in counts} | ({"unclassified"} if "unclassified" in counts or not counts else set())
        )
        # Always include unclassified row so discordant unclassified calls are conserved cleanly
        if "unclassified" not in non_bc_rows:
            non_bc_rows.append("unclassified")
        row_labels = sorted_barcodes + [r for r in non_bc_rows if r not in all_classified_barcodes]
        rows_out: List[Dict[str, object]] = []
        for called in row_labels:
            rdict: Dict[str, object] = {"called_barcode": called}
            c_map = counts.get(called, {})
            for col in matrix_cols:
                rdict[col] = int(c_map.get(col, 0))
            rows_out.append(rdict)
        return ["called_barcode"] + matrix_cols, rows_out

    dorado_matrix = _build_matrix(dorado_matrix_counts, dorado_extra_calls)
    barbell_matrix = _build_matrix(barbell_matrix_counts, barbell_extra_calls)

    total_reads = len(read_calls)
    bin1 = bin_counts.get("bin1_agreed", 0)
    bin2 = bin_counts.get("bin2_conflict", 0)
    bin3 = bin_counts.get("bin3_both_unclassified", 0)

    d_total_all = sum(dorado_assigned_by_bc.values())
    d_disc_all = sum(dorado_discordant_by_bc.values())
    d_conf_all = sum(dorado_conf_by_bc.values())
    d_conf_nh_all = sum(dorado_conf_nonhom_by_bc.values())

    b_total_all = sum(barbell_assigned_by_bc.values())
    b_disc_all = sum(barbell_discordant_by_bc.values())
    b_conf_all = sum(barbell_conf_by_bc.values())
    b_conf_nh_all = sum(barbell_conf_nonhom_by_bc.values())

    diag_rates = [float(r["match_rate"]) for r in baseline_rows if r["src_barcode"] == r["target_barcode"]]
    off_diag_rates = [float(r["match_rate"]) for r in baseline_rows if r["src_barcode"] != r["target_barcode"]]

    baseline_summary = {
        "warn_rate_threshold": baseline_warn_rate,
        "n_pairs": len(baseline_rows),
        "self_match_min_rate": round(min(diag_rates), 6) if diag_rates else None,
        "self_match_mean_rate": round(sum(diag_rates) / len(diag_rates), 6) if diag_rates else None,
        "max_off_diagonal_rate": round(max(off_diag_rates), 6) if off_diag_rates else None,
        "off_diagonal_pairs_above_warn": sum(1 for r in off_diag_rates if r > baseline_warn_rate),
    }

    run_summary: Dict[str, object] = {
        "total_reads": total_reads,
        "bins": {
            "bin1_agreed": {
                "count": bin1,
                "fraction": round(bin1 / total_reads, 6) if total_reads > 0 else 0.0,
            },
            "bin2_conflict": {
                "count": bin2,
                "fraction": round(bin2 / total_reads, 6) if total_reads > 0 else 0.0,
            },
            "bin3_both_unclassified": {
                "count": bin3,
                "fraction": round(bin3 / total_reads, 6) if total_reads > 0 else 0.0,
            },
        },
        "conflict_breakdown": dict(sorted(conflict_categories.items())),
        "verdict_breakdown": {v: int(verdict_counts.get(v, 0)) for v in VERDICT_VALUES},
        "active_barcodes_count": len(active_barcodes),
        "active_barcodes": active_barcodes,
        "dorado": {
            "total_assigned_reads": d_total_all,
            "discordant_reads": d_disc_all,
            "confirmed_contaminants": d_conf_all,
            "confirmed_contaminants_non_homologous": d_conf_nh_all,
            "overall_contamination_rate": round(d_conf_all / d_total_all, 6) if d_total_all > 0 else 0.0,
            "overall_non_homologous_contamination_rate": round(d_conf_nh_all / d_total_all, 6)
            if d_total_all > 0
            else 0.0,
        },
        "barbell": {
            "total_assigned_reads": b_total_all,
            "discordant_reads": b_disc_all,
            "confirmed_contaminants": b_conf_all,
            "confirmed_contaminants_non_homologous": b_conf_nh_all,
            "overall_contamination_rate": round(b_conf_all / b_total_all, 6) if b_total_all > 0 else 0.0,
            "overall_non_homologous_contamination_rate": round(b_conf_nh_all / b_total_all, 6)
            if b_total_all > 0
            else 0.0,
        },
        "baseline_similarity": baseline_summary,
        "residual_adapter_qc": qc_summary,
    }

    return per_read_rows, summary_rows, dorado_matrix, barbell_matrix, run_summary


def write_tsv(path: str, fieldnames: Sequence[str], rows: Iterable[Dict[str, object]]) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def run_cli(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Quantify ONT barcode contamination from Deacon & reconciliation outputs.")
    parser.add_argument("--read-calls", required=True, help="Path to reconcile/read_calls.tsv")
    parser.add_argument("--active-barcodes", default=None, help="Path to reconcile/active_barcodes.txt")
    parser.add_argument("--hits-dir", default=None, help="Directory containing {bc}.matched_ids.txt files")
    parser.add_argument("--hit-files", nargs="*", default=None, help="Explicit list of {bc}.matched_ids.txt files")
    parser.add_argument("--baseline", default=None, help="Path to deacon/baseline_similarity.tsv")
    parser.add_argument("--qc", default=None, help="Optional path to qc/residual_adapter_check.tsv")
    parser.add_argument("--baseline-warn-rate", type=float, default=0.05, help="Off-diagonal rate threshold to flag homology")
    parser.add_argument("--max-residual-adapter-rate", type=float, default=0.01, help="Residual adapter QC pass threshold")
    parser.add_argument("--outdir", required=True, help="Output directory for quantification artifacts")
    args = parser.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)

    active_barcodes_list = load_active_barcodes(args.active_barcodes)
    resolved_active, read_to_matches = load_deacon_hits(
        active_barcodes=active_barcodes_list,
        hits_dir=args.hits_dir,
        hit_files=args.hit_files,
    )
    read_calls = load_read_calls(args.read_calls)
    baseline_rates, baseline_rows = load_baseline_similarity(args.baseline)
    qc_summary = load_residual_adapter_qc(args.qc, args.max_residual_adapter_rate)

    per_read_rows, summary_rows, dorado_matrix, barbell_matrix, run_summary = quantify(
        read_calls=read_calls,
        active_barcodes=resolved_active,
        read_to_matches=read_to_matches,
        baseline_rates=baseline_rates,
        baseline_rows=baseline_rows,
        qc_summary=qc_summary,
        baseline_warn_rate=args.baseline_warn_rate,
    )

    write_tsv(
        os.path.join(args.outdir, "per_read_contamination.tsv"),
        [
            "read_id",
            "read_len",
            "dorado_call",
            "barbell_call",
            "barbell_status",
            "conflict_category",
            "matched_barcodes",
            "n_matched_barcodes",
            "baseline_homologous_pair",
            "verdict",
        ],
        per_read_rows,
    )

    write_tsv(
        os.path.join(args.outdir, "barcode_contamination_summary.tsv"),
        [
            "barcode",
            "agreed_reads",
            "dorado_total_assigned",
            "dorado_discordant_reads",
            "dorado_confirmed_contaminants",
            "dorado_confirmed_contaminants_non_homologous",
            "dorado_contamination_rate",
            "barbell_total_assigned",
            "barbell_discordant_reads",
            "barbell_confirmed_contaminants",
            "barbell_confirmed_contaminants_non_homologous",
            "barbell_contamination_rate",
        ],
        summary_rows,
    )

    write_tsv(
        os.path.join(args.outdir, "contamination_matrix_dorado.tsv"),
        dorado_matrix[0],
        dorado_matrix[1],
    )

    write_tsv(
        os.path.join(args.outdir, "contamination_matrix_barbell.tsv"),
        barbell_matrix[0],
        barbell_matrix[1],
    )

    with open(os.path.join(args.outdir, "run_summary.json"), "w", encoding="utf-8") as jfh:
        json.dump(run_summary, jfh, indent=2)
        jfh.write("\n")

    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli())
