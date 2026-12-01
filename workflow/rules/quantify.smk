import os

OUTDIR = str(config["outdir"]).rstrip("/")
_DEACON_CFG = config.get("deacon", {})
_RECONCILE_CFG = config.get("reconcile", {})


def _quantify_active_barcodes(wildcards=None):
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


rule quantify_contamination:
    input:
        read_calls=f"{OUTDIR}/reconcile/read_calls.tsv",
        active_barcodes=f"{OUTDIR}/reconcile/active_barcodes.txt",
        hits=lambda wildcards: expand(
            f"{OUTDIR}/deacon/hits/{{bc}}.matched_ids.txt",
            bc=_quantify_active_barcodes(wildcards),
        ),
        baseline=f"{OUTDIR}/deacon/baseline_similarity.tsv",
        qc=f"{OUTDIR}/qc/residual_adapter_check.tsv",
    output:
        per_read=f"{OUTDIR}/quantify/per_read_contamination.tsv",
        summary=f"{OUTDIR}/quantify/barcode_contamination_summary.tsv",
        matrix_dorado=f"{OUTDIR}/quantify/contamination_matrix_dorado.tsv",
        matrix_barbell=f"{OUTDIR}/quantify/contamination_matrix_barbell.tsv",
        run_summary=f"{OUTDIR}/quantify/run_summary.json",
    params:
        script=os.path.join(workflow.basedir, "scripts", "quantify_contamination.py"),
        outdir=f"{OUTDIR}/quantify",
        hits_dir=f"{OUTDIR}/deacon/hits",
        warn_rate=_DEACON_CFG.get("baseline_warn_rate", 0.05),
        max_adapter_rate=_RECONCILE_CFG.get("max_residual_adapter_rate", 0.01),
    log:
        f"{OUTDIR}/logs/quantify_contamination.log",
    shell:
        """
        set -euo pipefail
        mkdir -p "{params.outdir}" "$(dirname "{log}")"
        python "{params.script}" \
            --read-calls "{input.read_calls}" \
            --active-barcodes "{input.active_barcodes}" \
            --hits-dir "{params.hits_dir}" \
            --baseline "{input.baseline}" \
            --qc "{input.qc}" \
            --baseline-warn-rate {params.warn_rate} \
            --max-residual-adapter-rate {params.max_adapter_rate} \
            --outdir "{params.outdir}" \
            > "{log}" 2>&1
        test -s "{output.run_summary}"
        """


if "ALL_TARGETS" in globals():
    ALL_TARGETS.extend(
        [
            f"{OUTDIR}/quantify/per_read_contamination.tsv",
            f"{OUTDIR}/quantify/barcode_contamination_summary.tsv",
            f"{OUTDIR}/quantify/contamination_matrix_dorado.tsv",
            f"{OUTDIR}/quantify/contamination_matrix_barbell.tsv",
            f"{OUTDIR}/quantify/run_summary.json",
        ]
    )
