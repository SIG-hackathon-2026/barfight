import concurrent.futures
import json
import os
import shutil
import subprocess

OUTDIR = str(config["outdir"]).rstrip("/")
_DEACON_CFG = config.get("deacon", {})


def _deacon_active_barcodes(wildcards=None):
    if "get_active_barcodes" in globals():
        try:
            return get_active_barcodes(wildcards)
        except TypeError:
            return get_active_barcodes()
    checkpoints.reconcile_calls.get()
    ab_path = os.path.join(OUTDIR, "reconcile", "active_barcodes.txt")
    if not os.path.exists(ab_path):
        return []
    with open(ab_path, "r", encoding="utf-8") as fh:
        return [line.strip() for line in fh if line.strip()]


rule deacon_build_index:
    input:
        dbfq=f"{OUTDIR}/dbfq/{{bc}}.fastq",
    output:
        idx=f"{OUTDIR}/deacon/indexes/{{bc}}.idx",
    params:
        k=_DEACON_CFG.get("k", 31),
        w=_DEACON_CFG.get("w", 15),
    threads: _DEACON_CFG.get("threads", 4)
    log:
        f"{OUTDIR}/logs/deacon_build_index_{{bc}}.log",
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname "{output.idx}")" "$(dirname "{log}")"
        deacon index build \
            -k {params.k} \
            -w {params.w} \
            -t {threads} \
            -o "{output.idx}" \
            "{input.dbfq}" \
            > "{log}" 2>&1
        test -s "{output.idx}"
        """


rule deacon_screen_bad:
    input:
        idx=f"{OUTDIR}/deacon/indexes/{{bc}}.idx",
        badfq=f"{OUTDIR}/bad/bad_barcode.fastq",
    output:
        matched_ids=f"{OUTDIR}/deacon/hits/{{bc}}.matched_ids.txt",
        summary=f"{OUTDIR}/deacon/hits/{{bc}}.summary.json",
    params:
        k=_DEACON_CFG.get("k", 31),
        w=_DEACON_CFG.get("w", 15),
        a=_DEACON_CFG.get("abs_threshold", 2),
        r=_DEACON_CFG.get("rel_threshold", 0.01),
    threads: _DEACON_CFG.get("threads", 4)
    log:
        f"{OUTDIR}/logs/deacon_screen_bad_{{bc}}.log",
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname "{output.matched_ids}")" "$(dirname "{log}")"
        if [ ! -s "{input.badfq}" ]; then
            : > "{output.matched_ids}"
            cat <<EOF > "{output.summary}"
{{
  "version": "deacon 0.20.0",
  "index": "{input.idx}",
  "input": "{input.badfq}",
  "k": {params.k},
  "w": {params.w},
  "abs_threshold": {params.a},
  "rel_threshold": {params.r},
  "deplete": false,
  "seqs_in": 0,
  "seqs_out": 0,
  "seqs_out_proportion": 0.0,
  "seqs_removed": 0,
  "seqs_removed_proportion": 0.0,
  "bp_in": 0,
  "bp_out": 0,
  "bp_out_proportion": 0.0,
  "bp_removed": 0,
  "bp_removed_proportion": 0.0
}}
EOF
            echo "Empty bad_barcode.fastq; wrote empty matched_ids and zero summary." > "{log}"
        else
            deacon filter \
                -q \
                -t {threads} \
                -a {params.a} \
                -r {params.r} \
                -s "{output.summary}" \
                "{input.idx}" "{input.badfq}" 2> "{log}" \
                | awk 'NR%4==1 {{sub(/^@/, "", $1); print $1}}' > "{output.matched_ids}"
        fi
        test -f "{output.matched_ids}"
        test -s "{output.summary}"
        """


rule deacon_subsample_baseline:
    input:
        dbfq=f"{OUTDIR}/dbfq/{{src_bc}}.fastq",
    output:
        subsampled=f"{OUTDIR}/deacon/baseline_subsamples/{{src_bc}}.fastq",
    params:
        n_reads=_DEACON_CFG.get("baseline_subsample_reads", 500),
        seed=_DEACON_CFG.get("baseline_seed", 42),
    log:
        f"{OUTDIR}/logs/deacon_subsample_baseline_{{src_bc}}.log",
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname "{output.subsampled}")" "$(dirname "{log}")"
        if [ ! -s "{input.dbfq}" ]; then
            : > "{output.subsampled}"
            echo "Empty dbfq; wrote empty subsample." > "{log}"
        else
            seqtk sample -s {params.seed} "{input.dbfq}" {params.n_reads} \
                > "{output.subsampled}" 2> "{log}"
        fi
        test -f "{output.subsampled}"
        """


rule deacon_baseline_cross_check:
    input:
        active_barcodes=f"{OUTDIR}/reconcile/active_barcodes.txt",
        subsamples=lambda wildcards: (
            expand(
                f"{OUTDIR}/deacon/baseline_subsamples/{{bc}}.fastq",
                bc=_deacon_active_barcodes(wildcards),
            )
            if config.get("deacon", {}).get("run_baseline_cross_check", True)
            else []
        ),
        indexes=lambda wildcards: (
            expand(
                f"{OUTDIR}/deacon/indexes/{{bc}}.idx",
                bc=_deacon_active_barcodes(wildcards),
            )
            if config.get("deacon", {}).get("run_baseline_cross_check", True)
            else []
        ),
    output:
        tsv=f"{OUTDIR}/deacon/baseline_similarity.tsv",
    params:
        run_check=bool(_DEACON_CFG.get("run_baseline_cross_check", True)),
        a=_DEACON_CFG.get("abs_threshold", 2),
        r=_DEACON_CFG.get("rel_threshold", 0.01),
        subsample_dir=f"{OUTDIR}/deacon/baseline_subsamples",
        index_dir=f"{OUTDIR}/deacon/indexes",
        tmp_dir=f"{OUTDIR}/deacon/.tmp_baseline",
    threads: _DEACON_CFG.get("threads", 4)
    log:
        f"{OUTDIR}/logs/deacon_baseline_cross_check.log",
    run:
        os.makedirs(os.path.dirname(output.tsv), exist_ok=True)
        os.makedirs(os.path.dirname(log[0]), exist_ok=True)

        with open(input.active_barcodes, "r", encoding="utf-8") as fh:
            barcodes = sorted({line.strip() for line in fh if line.strip()})

        header = "src_barcode\ttarget_barcode\tn_queried\tn_matched\tmatch_rate\n"
        if not params.run_check or not barcodes:
            with open(output.tsv, "w", encoding="utf-8") as out_fh:
                out_fh.write(header)
            with open(log[0], "w", encoding="utf-8") as log_fh:
                log_fh.write(
                    f"Skipped baseline cross-check (run_check={params.run_check}, n_barcodes={len(barcodes)}).\n"
                )
        else:
            os.makedirs(params.tmp_dir, exist_ok=True)

            def _run_pair(pair):
                src_bc, target_bc = pair
                src_fq = os.path.join(params.subsample_dir, f"{src_bc}.fastq")
                target_idx = os.path.join(params.index_dir, f"{target_bc}.idx")
                if not os.path.exists(src_fq) or os.path.getsize(src_fq) == 0:
                    return (src_bc, target_bc, 0, 0, 0.0)
                tmp_json = os.path.join(
                    params.tmp_dir, f"{src_bc}_vs_{target_bc}.summary.json"
                )
                cmd = [
                    "deacon",
                    "filter",
                    "-q",
                    "-t",
                    "1",
                    "-a",
                    str(params.a),
                    "-r",
                    str(params.r),
                    "-s",
                    tmp_json,
                    target_idx,
                    src_fq,
                ]
                proc = subprocess.run(
                    cmd,
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.PIPE,
                    text=True,
                )
                if proc.returncode != 0:
                    raise RuntimeError(
                        f"deacon filter failed for {src_bc} vs {target_bc}: {proc.stderr}"
                    )
                with open(tmp_json, "r", encoding="utf-8") as jfh:
                    summary = json.load(jfh)
                n_queried = int(summary.get("seqs_in", 0))
                n_matched = int(summary.get("seqs_out", 0))
                match_rate = (n_matched / n_queried) if n_queried > 0 else 0.0
                return (src_bc, target_bc, n_queried, n_matched, match_rate)

            pairs = [(s, t) for s in barcodes for t in barcodes]
            try:
                max_workers = max(1, min(int(threads), len(pairs)))
                with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
                    rows = list(ex.map(_run_pair, pairs))
            finally:
                shutil.rmtree(params.tmp_dir, ignore_errors=True)

            rows.sort(key=lambda x: (x[0], x[1]))
            with open(output.tsv, "w", encoding="utf-8") as out_fh:
                out_fh.write(header)
                for src_bc, target_bc, n_q, n_m, rate in rows:
                    out_fh.write(f"{src_bc}\t{target_bc}\t{n_q}\t{n_m}\t{rate:.6f}\n")
            with open(log[0], "w", encoding="utf-8") as log_fh:
                log_fh.write(
                    f"Completed baseline cross-check for {len(barcodes)} barcodes ({len(rows)} pairs).\n"
                )


if "ALL_TARGETS" in globals():
    ALL_TARGETS.append(f"{OUTDIR}/deacon/baseline_similarity.tsv")
