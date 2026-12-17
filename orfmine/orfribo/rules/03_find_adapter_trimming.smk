#### === TRIMMING === ####

rule find_adapter:
     input:
        fastq = str(FASTQ_PATH / "{sample}.fastq.gz")
     output:
        adapter = str(DATA_PROCESSING_PATH / "Trimming" / "Adapters" / "{sample}" / "{sample}.txt")
     log:
        rscript = str(LOGS_PATH / "Trimming" / "Adapters" / "{sample}.rscript.log"),
        sed = str(LOGS_PATH / "Trimming" / "Adapters" / "{sample}.sed.log"),
        echo = str(LOGS_PATH / "Trimming" / "Adapters" / "{sample}.echo.log"),
        touch = str(LOGS_PATH / "Trimming" / "Adapters" / "{sample}.touch.log"),
        already_trimmed = str(LOGS_PATH / "Trimming" / "Adapters" / "{sample}.already_trimmed.log")
     params:
        outdir = str(DATA_PROCESSING_PATH / "Trimming" / "Adapters" / "{sample}"),
        trimmed = ARE_ADAPTERS_TRIMMED,
        adapter = SEQUENCE_ADAPTER,
        rscript = find_adapter_sequence
     shell:
        """
        : > {output.adapter} 2> {log.touch}
        if [ "{params.trimmed}" = "1" ]; then
            echo "Reads are already trimmed; skipping adapter detection." > {log.already_trimmed}
        elif [ -n "{params.adapter}" ]; then
            echo "{params.adapter}" > {output.adapter} 2> {log.echo}
        else
            Rscript {params.rscript} {input.fastq} {params.outdir} 2> {log.rscript}
        fi
        """


rule adapt_trimming_and_Select_Reads_Lenght:
    input:
        fastq = str(FASTQ_PATH / "{sample}.fastq.gz"),
        adapt_seq = str(DATA_PROCESSING_PATH / "Trimming" / "Adapters" / "{sample}" / "{sample}.txt")
    output:
        cut_fastq = str(DATA_PROCESSING_PATH / "Trimming" / "Trimmed_fastq" / "{sample}" / ("{sample}.cutadapt" + FRAG_LENGTH_L + ".fastq.gz"))
    resources:
        mem_mb = min(2000, MEM_MB)
    threads:
        THREADS_NB
    params: 
        min = MIN_READ_LENGTH,
        max = MAX_READ_LENGTH, 
        trimmed = ARE_ADAPTERS_TRIMMED,
        #adapt_seq = str(DATA_PROCESSING_PATH / "Trimming" / "Adapters" / "{sample}" / "{sample}.txt")
    log:
        trim_value = str(LOGS_PATH / "Trimming" / "Trimmed_fastq" / "{sample}_trim_value.log"),
        cutadapt = str(LOGS_PATH / "Trimming" / "Trimmed_fastq" / "{sample}_cutadapt.log"),
        cutadapt_out = str(LOGS_PATH / "Trimming" / "Trimmed_fastq" / "{sample}_adapt_trimming.log")
    benchmark: 
        str(BENCHMARKS_PATH / "Trimming" / "Trimmed_fastq" / "{sample}_adapt_trimming.txt")
    shell:
        """
        if [ "{params.trimmed}" = "1" ]; then
            echo "Reads are already trimmed; applying length/N filtering only." > {log.trim_value}
            cutadapt -e 0.125 -j {threads} --max-n=1 -m {params.min} -M {params.max} -o {output.cut_fastq} {input.fastq} 1>> {log.cutadapt_out} 2> {log.cutadapt}
        elif [ "{params.trimmed}" = "0" ]; then
            adapter_sequence=$(tr -d '[:space:]' < {input.adapt_seq})
            if [ -z "$adapter_sequence" ]; then
                echo "ERROR: No adapter sequence provided or detected for {input.fastq}." >&2
                exit 1
            fi
            echo "Trimming with adapter: $adapter_sequence" > {log.trim_value}
            cutadapt -a "$adapter_sequence" --trimmed-only -e 0.125 -j {threads} --max-n=1 -m {params.min} -M {params.max} -o {output.cut_fastq} {input.fastq} 1>> {log.cutadapt_out} 2> {log.cutadapt}
        fi
        """



#### === QUALITY CONTROL === #### 
rule Quality_Control_After_Trimming:
     input:
         str(DATA_PROCESSING_PATH / "Trimming" / "Trimmed_fastq" / "{sample}" / ("{sample}.cutadapt" + FRAG_LENGTH_L + ".fastq.gz"))
     output:
         temp(str(DATA_PROCESSING_PATH / "Quality_control" / "After_Trimming"/ "{sample}" / ("{sample}.cutadapt" + FRAG_LENGTH_L + "_fastqc.zip"))),
         temp(str(DATA_PROCESSING_PATH / "Quality_control" / "After_Trimming" / "{sample}" / ("{sample}.cutadapt" + FRAG_LENGTH_L + "_fastqc.html")))
     log:
         str(LOGS_PATH / "Quality_control" / "QC_after_trimming_{sample}.log")
     benchmark:
         str(BENCHMARKS_PATH / "Quality_control" / "QC_after_trimming_{sample}_benchmark.txt")
     params:
         outdir = str(DATA_PROCESSING_PATH / "Quality_control" / "After_Trimming" / "{sample}")
     shell:
         """
	  fastqc {input} --outdir {params.outdir} 2> {log} 
	 """


rule After_Trimming_multiqc:
    input:
        expand(str(DATA_PROCESSING_PATH / "Quality_control" / "After_Trimming" / "{sample}" / ("{sample}.cutadapt" + FRAG_LENGTH_L + "_fastqc.zip")),sample=SAMPLES)
    output:
        report_dir = directory(str(DATA_PROCESSING_PATH / "Quality_control" / "After_Trimming" / "multiqc_results")),
        report_file = str(DATA_PROCESSING_PATH / "Quality_control" / "After_Trimming" / "multiqc_results" / "multiqc_report.html")
    log:
        str(LOGS_PATH / "Quality_control" / "multiqc_report_After_Trimming.log")
    benchmark:
        str(BENCHMARKS_PATH / "Quality_control" / "multiqc_report_After_Trimming_benchmark.txt")
    params:
        str(DATA_PROCESSING_PATH / "Quality_control" / "After_Trimming" / "multiqc_results" / "multiqc_data")
    shell:
        """
        multiqc -f {input} -o {output.report_dir} > {log} 2>&1
        """

