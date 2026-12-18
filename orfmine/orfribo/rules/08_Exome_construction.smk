rule Gff2Prot:
    input:
        fasta = str(FASTA_PATH),
        gff = str(DATA_PROCESSING_PATH / "Edited_Gff" / ("Named.CDS_" + Path(str(GFF_PATH)).name))
    output:
        fasta = str(DATA_PROCESSING_PATH / "Exome" / f"Exome_elongated.nfasta"),
        gff = str(DATA_PROCESSING_PATH / "Exome" / "Exome_elongated.gff"),
        gff_with_genes = str(DATA_PROCESSING_PATH / "Exome" / "Exome_elongated_with_gene_features.gff")
    params:
        path = str(DATA_PROCESSING_PATH / "Exome"),
        outname = "Exome_elongated",
        features = GFF_ELEMENT_TO_COUNT
    log:
        orf_get = str(LOGS_PATH / "Exome"/ "Exome_ORFget.log")
    benchmark:
        str(BENCHMARKS_PATH / "Exome" / "Exome_ORFget.benchmark.txt")
    shell:
        "gff2prot --fna {input.fasta} --gff {input.gff} --features {params.features} --outdir {params.path} --out-basename {params.outname} --nucleic --elongate 50 --stop-end &> {log.orf_get} ; "
        "mv {output.gff} {output.gff_with_genes};"
        "awk '$3 !~ /gene/' {output.gff_with_genes} > {output.gff};"





rule Exome_construction_gtf:
    input:
        fasta = str(DATA_PROCESSING_PATH / "Exome" / "Exome_elongated.nfasta"),
        gff_with_genes = str(DATA_PROCESSING_PATH / "Exome"/ "Exome_elongated_with_gene_features.gff")
    output:
        fasta = str(DATA_PROCESSING_PATH / "Exome" / ("Exome_elongated.exons_" + Path(str(FASTA_PATH)).name)),
        gtf = str(DATA_PROCESSING_PATH / "Exome" / ("Exome_elongated.exons_" +  Path(str(GFF_PATH)).stem + ".gtf"))
    params:
        tmp_gtf = str(DATA_PROCESSING_PATH / "Exome" / "Exome_elongated.exons_tmp.gtf")
    log:
        samtools_index = str(LOGS_PATH / "Exome"/ "Exome_samtools_index.log"),
        gffread_gtf = str(LOGS_PATH / "Exome" / "Exome_gffread.log"),
        sed = str(LOGS_PATH /"Exome" / "Exome_sed.log"),
        awk = str(LOGS_PATH / "Exome" / "Exome_awk.log")
    benchmark:
        str(BENCHMARKS_PATH / "Benchmark" /  "Exome" / "Exome.benchmark.txt")
    shell:
        "samtools faidx {input.fasta} 2> {log.samtools_index} ;"
        "gffread -F -T -w {output.fasta} -o {params.tmp_gtf} -g {input.fasta} {input.gff_with_genes} 2> {log.gffread_gtf} ;"
        "sed -i 's/description[^\;]*\;//' {params.tmp_gtf} 2>> {log.sed} ;"
        "sed -i 's/\\t[A-Z]*[_]*gene_segment\\t/\\ttranscript\\t/' {params.tmp_gtf} 2>> {log.sed} ;"
        """awk -F '\\t' '{{if(NF<=9) {{print($0);}} else {{for(field=1;field<9;field++) {{printf("%s\\t",$field);}} for(field=9;field<=NF;field++) {{printf("%s ",$field);}} printf("\\n");}}}}' {params.tmp_gtf} > {output.gtf} 2>> {log.awk} ;"""
        "rm -f {params.tmp_gtf};"
        "sed -i 's/\\s$//' {output.gtf} 2>> {log.sed} ;"


rule Build_phasing_cds_allowlist:
    input:
        named_gff = str(DATA_PROCESSING_PATH / "Edited_Gff" / ("Named.CDS_" + Path(str(GFF_PATH)).name)),
        exome_gff = str(DATA_PROCESSING_PATH / "Exome" / "Exome_elongated.gff")
    output:
        allowlist = str(DATA_PROCESSING_PATH / "Exome" / "phasing_cds_allowlist.txt")
    params:
        feature = GFF_ELEMENT_TO_COUNT,
        phasing_attr = PHASING_ATTR,
        chr_exclude = PHASING_CHR_EXCLUDE
    run:
        attr_filter = (params.phasing_attr or "").strip()
        chr_exclude = set(params.chr_exclude or [])

        if not attr_filter and not chr_exclude:
            with open(output.allowlist, "w") as out_fh:
                pass
        else:
            fkey = fvals = None
            if attr_filter:
                if "=" not in attr_filter:
                    raise ValueError(f"Invalid --phasing-attr '{attr_filter}': expected 'key=value'")
                fkey, raw_vals = attr_filter.split("=", 1)
                fkey = fkey.strip()
                fvals = {v.strip() for v in raw_vals.split(",") if v.strip()}

            kept_named_ids = set()
            with open(input.named_gff) as fh:
                for line in fh:
                    if not line or line.startswith("#"):
                        continue
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) < 9 or cols[2] != params.feature:
                        continue
                    if cols[0] in chr_exclude:
                        continue
                    attrs = {}
                    for kv in cols[8].split(";"):
                        kv = kv.strip()
                        if "=" in kv:
                            k, v = kv.split("=", 1)
                            attrs[k.strip()] = v.strip()
                    if fkey is not None and attrs.get(fkey) not in fvals:
                        continue
                    cid = attrs.get("ID")
                    if cid:
                        kept_named_ids.add(cid)

            suffix = f"_{params.feature}"
            exome_kept = set()
            with open(input.exome_gff) as fh:
                for line in fh:
                    if not line or line.startswith("#"):
                        continue
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) < 9 or cols[2] != params.feature:
                        continue
                    attrs = {}
                    for kv in cols[8].split(";"):
                        kv = kv.strip()
                        if "=" in kv:
                            k, v = kv.split("=", 1)
                            attrs[k.strip()] = v.strip()
                    eid = attrs.get("ID", "")
                    base_id = eid[:-len(suffix)] if eid.endswith(suffix) else eid
                    if eid in kept_named_ids or base_id in kept_named_ids:
                        exome_kept.add(base_id)

            if not exome_kept:
                raise ValueError(
                    f"Phasing CDS filter (phasing_attr='{attr_filter}', chr_exclude={sorted(chr_exclude)}) "
                    f"matched 0 CDSs in {input.exome_gff}"
                )

            with open(output.allowlist, "w") as out_fh:
                for cid in sorted(exome_kept):
                    out_fh.write(f"{cid}\n")
