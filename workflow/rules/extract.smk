ALL_TARGETS.extend([
    f"{OUTDIR}/qc/residual_adapter_check.tsv",
    f"{OUTDIR}/bad/bad_barcode.fastq",
    f"{OUTDIR}/unclassified/both_unclassified.fastq",
])


rule extract_debarcoded_fastq:
    input:
        dorado_done=f"{OUTDIR}/dorado/.dorado.done",
        active_barcodes=f"{OUTDIR}/reconcile/active_barcodes.txt",
    output:
        dbfq=f"{OUTDIR}/dbfq/{{bc}}.fastq",
    params:
        dorado_dir=f"{OUTDIR}/dorado",
        agreed_ids=f"{OUTDIR}/reconcile/agreed_ids/{{bc}}.txt",
        bc="{bc}",
    log:
        f"{OUTDIR}/logs/extract_debarcoded_{{bc}}.log",
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.dbfq}")" "$(dirname "{log}")"
        : > "{log}"
        mapfile -t fq_files < <(find "{params.dorado_dir}" -type f -path "*/fastq_pass/{params.bc}/*" \( -name "*.fastq" -o -name "*.fastq.gz" -o -name "*.fq" -o -name "*.fq.gz" \) | sort)
        if [ "${{#fq_files[@]}}" -eq 0 ]; then
            mapfile -t fq_files < <(find "{params.dorado_dir}" -type f -path "*/{params.bc}/*" \( -name "*.fastq" -o -name "*.fastq.gz" -o -name "*.fq" -o -name "*.fq.gz" \) | sort)
        fi
        if [ "${{#fq_files[@]}}" -eq 0 ]; then
            echo "ERROR: No Dorado FASTQ files found for {params.bc} under {params.dorado_dir}" >> "{log}"
            exit 1
        fi
        if [ ! -s "{params.agreed_ids}" ]; then
            echo "ERROR: Missing or empty agreed IDs file {params.agreed_ids}" >> "{log}"
            exit 1
        fi
        : > "{output.dbfq}"
        for fq in "${{fq_files[@]}}"; do
            seqtk subseq "$fq" "{params.agreed_ids}" >> "{output.dbfq}" 2>> "{log}"
        done
        n_ids=$(wc -l < "{params.agreed_ids}")
        n_lines=$(wc -l < "{output.dbfq}")
        if [ $((n_lines % 4)) -ne 0 ] || [ $((n_lines / 4)) -ne "$n_ids" ]; then
            echo "ERROR: Parity mismatch for {params.bc}: expected $n_ids records, got $((n_lines / 4)) ($n_lines lines)" >> "{log}"
            exit 1
        fi
        echo "Extracted $n_ids records for {params.bc} from ${{#fq_files[@]}} Dorado FASTQ(s)" >> "{log}"
        """


rule verify_debarcoded_clean:
    input:
        active_barcodes=f"{OUTDIR}/reconcile/active_barcodes.txt",
        dbfqs=lambda wildcards: expand(
            f"{OUTDIR}/dbfq/{{bc}}.fastq", bc=get_active_barcodes(wildcards)
        ),
    output:
        report=f"{OUTDIR}/qc/residual_adapter_check.tsv",
    params:
        max_rate=config.get("reconcile", {}).get("max_residual_adapter_rate", 0.01),
        max_edit_dist=config.get("reconcile", {}).get("max_rapid_flank_edit_dist", 8),
        script=os.path.join(workflow.basedir, "scripts", "verify_debarcoded.py"),
    log:
        f"{OUTDIR}/logs/verify_debarcoded_clean.log",
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname "{output.report}")" "$(dirname "{log}")"
        python "{params.script}" \
            --output "{output.report}" \
            --max-rate {params.max_rate} \
            --max-edit-dist {params.max_edit_dist} \
            --fastqs {input.dbfqs} \
            > "{log}" 2>&1
        """


rule extract_bad_fastq:
    input:
        raw_fastq=INPUT_FASTQ,
        conflict_ids=f"{OUTDIR}/reconcile/conflict_ids.txt",
    output:
        badfq=f"{OUTDIR}/bad/bad_barcode.fastq",
    log:
        f"{OUTDIR}/logs/extract_bad_fastq.log",
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname "{output.badfq}")" "$(dirname "{log}")"
        if [ ! -s "{input.conflict_ids}" ]; then
            : > "{output.badfq}"
            echo "0 conflict IDs; wrote empty {output.badfq}" > "{log}"
        else
            seqtk subseq "{input.raw_fastq}" "{input.conflict_ids}" > "{output.badfq}" 2> "{log}"
        fi
        n_ids=$(wc -l < "{input.conflict_ids}")
        n_lines=$(wc -l < "{output.badfq}")
        if [ $((n_lines % 4)) -ne 0 ] || [ $((n_lines / 4)) -ne "$n_ids" ]; then
            echo "ERROR: Parity mismatch for bad_barcode.fastq: expected $n_ids records, got $((n_lines / 4))" >> "{log}"
            exit 1
        fi
        echo "Extracted $n_ids conflict reads into {output.badfq}" >> "{log}"
        """


rule extract_both_unclassified_fastq:
    input:
        raw_fastq=INPUT_FASTQ,
        both_unclassified_ids=f"{OUTDIR}/reconcile/both_unclassified_ids.txt",
    output:
        uncl_fq=f"{OUTDIR}/unclassified/both_unclassified.fastq",
    log:
        f"{OUTDIR}/logs/extract_both_unclassified_fastq.log",
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname "{output.uncl_fq}")" "$(dirname "{log}")"
        if [ ! -s "{input.both_unclassified_ids}" ]; then
            : > "{output.uncl_fq}"
            echo "0 both_unclassified IDs; wrote empty {output.uncl_fq}" > "{log}"
        else
            seqtk subseq "{input.raw_fastq}" "{input.both_unclassified_ids}" > "{output.uncl_fq}" 2> "{log}"
        fi
        n_ids=$(wc -l < "{input.both_unclassified_ids}")
        n_lines=$(wc -l < "{output.uncl_fq}")
        if [ $((n_lines % 4)) -ne 0 ] || [ $((n_lines / 4)) -ne "$n_ids" ]; then
            echo "ERROR: Parity mismatch for both_unclassified.fastq: expected $n_ids records, got $((n_lines / 4))" >> "{log}"
            exit 1
        fi
        echo "Extracted $n_ids both_unclassified reads into {output.uncl_fq}" >> "{log}"
        """
