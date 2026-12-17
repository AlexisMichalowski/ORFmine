rule samtools_filter_Exome:
    input: 
       sam_star= str(DATA_PROCESSING_PATH / "Mapping" / "Exome" / "Star" / "Results" / "{sample}" / "{sample}_Aligned.out.sam"),
       sam_bowtie2 = str(DATA_PROCESSING_PATH / "Mapping" / "Exome" / "Bowtie2" / "Results" / "{sample}" / "{sample}.sam") 
    output: 
       bam = str(RESULTS_PATH / "BAM" / "Exome" / "{sample}" / "{sample}.bam")
    resources:
       mem_mb = min(4000, MEM_MB)
    threads:
       THREADS_NB
    params: 
       sam = str(RESULTS_PATH / "BAM" / "Exome" / "{sample}" / "{sample}.sam")
    benchmark:
       str(BENCHMARKS_PATH / "BAM" / "Exome" / "{sample}_bam_orfeum.benchmark.txt")
    shell:
        """
        rm -f {params.sam} {output.bam}.tmp.*.bam
        awk -F'\\t' '/^@/ {{if (!seen[$0]++) print; next}} {{for (i=12; i<=NF; i++) if ($i=="nM:i:0" || $i=="nM:i:1") {{print; next}}}}' {input.sam_star} > {params.sam}
        awk -F'\\t' '!/^@/ {{for (i=12; i<=NF; i++) if ($i=="XM:i:0" || $i=="XM:i:1") {{print; next}}}}' {input.sam_bowtie2} >> {params.sam}
        samtools view -u -F 3844 -h {params.sam} | samtools sort -@ {threads} -o {output.bam}
        rm -f {params.sam}
        """

rule samtools_index_Exome:
    input: 
       bam = str(RESULTS_PATH / "BAM" / "Exome" / "{sample}" / "{sample}.bam")
    output: 
       bai = str(RESULTS_PATH / "BAM" / "Exome" / "{sample}" / "{sample}.bam.bai")
    shell: 
       "samtools index {input.bam}" 
