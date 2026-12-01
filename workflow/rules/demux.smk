rule dorado_demux:
    input:
        fastq=INPUT_FASTQ,
    output:
        summary=f"{OUTDIR}/dorado/sequencing_summary.txt",
        done=f"{OUTDIR}/dorado/.dorado.done",
    params:
        dorado_bin=DORADO_BIN,
        kit=KIT,
        outdir=f"{OUTDIR}/dorado",
        extra=config.get("dorado", {}).get("extra_args", ""),
    threads: config.get("dorado", {}).get("threads", 8)
    log:
        f"{OUTDIR}/logs/dorado_demux.log",
    shell:
        """
        rm -rf "{params.outdir}"
        mkdir -p "{params.outdir}"
        "{params.dorado_bin}" demux "{input.fastq}" \
            --kit-name "{params.kit}" \
            --emit-fastq \
            --emit-summary \
            --threads {threads} \
            {params.extra} \
            -o "{params.outdir}" \
            > "{log}" 2>&1
        test -s "{output.summary}"
        touch "{output.done}"
        """


rule barbell_annotate:
    input:
        fastq=INPUT_FASTQ,
    output:
        anno=f"{OUTDIR}/barbell/anno.tsv",
    params:
        kit=KIT,
        extra=config.get("barbell", {}).get("annotate_extra_args", ""),
    threads: config.get("barbell", {}).get("threads", 8)
    log:
        f"{OUTDIR}/logs/barbell_annotate.log",
    shell:
        """
        mkdir -p "$(dirname "{output.anno}")" "$(dirname "{log}")"
        barbell annotate \
            --kit "{params.kit}" \
            -i "{input.fastq}" \
            -t {threads} \
            {params.extra} \
            -o "{output.anno}" \
            > "{log}" 2>&1
        test -f "{output.anno}"
        """


rule barbell_filter:
    input:
        anno=f"{OUTDIR}/barbell/anno.tsv",
        filter_file=BARBELL_FILTER_FILE,
    output:
        filtered=f"{OUTDIR}/barbell/filtered.tsv",
        inspect=f"{OUTDIR}/barbell/inspect.txt",
    params:
        dropped=f"{OUTDIR}/barbell/dropped.tsv",
        extra=config.get("barbell", {}).get("filter_extra_args", ""),
    log:
        f"{OUTDIR}/logs/barbell_filter.log",
    shell:
        """
        mkdir -p "$(dirname "{output.filtered}")" "$(dirname "{log}")"
        barbell inspect -i "{input.anno}" -n 50 > "{output.inspect}" 2> "{log}"
        if [ ! -s "{input.anno}" ]; then
            : > "{output.filtered}"
            : > "{params.dropped}"
            echo "Empty anno.tsv (0 annotations); wrote empty filtered.tsv and dropped.tsv." >> "{log}"
        else
            barbell filter \
                -i "{input.anno}" \
                -f "{input.filter_file}" \
                -o "{output.filtered}" \
                --dropped "{params.dropped}" \
                {params.extra} \
                >> "{log}" 2>&1
        fi
        test -s "{output.inspect}"
        test -f "{output.filtered}"
        """


rule barbell_trim:
    input:
        filtered=f"{OUTDIR}/barbell/filtered.tsv",
        fastq=INPUT_FASTQ,
    output:
        done=f"{OUTDIR}/barbell/.trim.done",
    params:
        outdir=f"{OUTDIR}/barbell/trimmed",
        extra=config.get("barbell", {}).get("trim_extra_args", ""),
    log:
        f"{OUTDIR}/logs/barbell_trim.log",
    shell:
        """
        mkdir -p "$(dirname "{output.done}")" "$(dirname "{log}")"
        rm -rf "{params.outdir}"
        mkdir -p "{params.outdir}"
        if [ ! -s "{input.filtered}" ]; then
            echo "Empty filtered.tsv (0 reads to trim); leaving empty trimmed directory." > "{log}"
        else
            barbell trim \
                -i "{input.filtered}" \
                -r "{input.fastq}" \
                -o "{params.outdir}" \
                --no-orientation \
                --no-flanks \
                {params.extra} \
                > "{log}" 2>&1
        fi
        touch "{output.done}"
        """
