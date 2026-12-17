rule select_read_lengths:
    input:
        [str(DATA_PROCESSING_PATH / "Bam2Reads_Exome" / "{sample}" / f"{{sample}}_{length}" / f"Exome_{length}_reads.stats") for length in LENGTHS]
    output:
        table = str(DATA_PROCESSING_PATH / "Selected_length" / "{sample}" / "Selected_length.txt")
    params:
        orfstats_dir = str(DATA_PROCESSING_PATH / "Bam2Reads_Exome" / "{sample}"),
        mean = ORFSTATS_THRESHOLD_MEAN,
        median = ORFSTATS_THRESHOLD_MEDIAN
    threads:
        1
    shell:
        """
        cmd=(selected_length --directory "{params.orfstats_dir}" --output "{output.table}")
        if [ -n "{params.mean}" ]; then
            cmd+=(--mean-threshold "{params.mean}")
        fi
        if [ -n "{params.median}" ]; then
            cmd+=(--median-threshold "{params.median}")
        fi
        "${{cmd[@]}}"
        """

