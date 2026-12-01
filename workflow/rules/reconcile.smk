ALL_TARGETS.extend([
    f"{OUTDIR}/reconcile/read_calls.tsv",
    f"{OUTDIR}/reconcile/reconcile_summary.tsv",
    f"{OUTDIR}/reconcile/dorado_vs_barbell_matrix.tsv",
    f"{OUTDIR}/reconcile/active_barcodes.txt",
    f"{OUTDIR}/reconcile/conflict_ids.txt",
    f"{OUTDIR}/reconcile/both_unclassified_ids.txt",
])


checkpoint reconcile_calls:
    input:
        fastq=INPUT_FASTQ,
        dorado_summary=f"{OUTDIR}/dorado/sequencing_summary.txt",
        anno_tsv=f"{OUTDIR}/barbell/anno.tsv",
        filtered_tsv=f"{OUTDIR}/barbell/filtered.tsv",
    output:
        read_calls=f"{OUTDIR}/reconcile/read_calls.tsv",
        summary=f"{OUTDIR}/reconcile/reconcile_summary.tsv",
        matrix=f"{OUTDIR}/reconcile/dorado_vs_barbell_matrix.tsv",
        active_barcodes=f"{OUTDIR}/reconcile/active_barcodes.txt",
        conflict_ids=f"{OUTDIR}/reconcile/conflict_ids.txt",
        both_unclassified_ids=f"{OUTDIR}/reconcile/both_unclassified_ids.txt",
    params:
        outdir=f"{OUTDIR}/reconcile",
        min_agreed_reads=config.get("reconcile", {}).get("min_agreed_reads", 5),
        script=os.path.join(workflow.basedir, "scripts", "reconcile_calls.py"),
    log:
        f"{OUTDIR}/logs/reconcile_calls.log",
    shell:
        """
        mkdir -p "{params.outdir}" "$(dirname "{log}")"
        python "{params.script}" \
            --fastq "{input.fastq}" \
            --dorado-summary "{input.dorado_summary}" \
            --anno-tsv "{input.anno_tsv}" \
            --filtered-tsv "{input.filtered_tsv}" \
            --outdir "{params.outdir}" \
            --min-agreed-reads {params.min_agreed_reads} \
            > "{log}" 2>&1
        """


def get_active_barcodes(wildcards=None):
    ckpt = checkpoints.reconcile_calls.get()
    with open(ckpt.output.active_barcodes, encoding="utf-8") as fh:
        return [line.strip() for line in fh if line.strip()]
