# Bulk-RNA-seq processing steps: link the fastq files, concatenate lanes, trim, align (STAR), sort, merge,
# mark duplicates, index, bigWig (RPKM or ZEN normalisation) and gene counts (featureCounts).
# The steps up to trimming and the bigWig are shared with CATCH-UP/rules/01_upstream.smk.

# True for paired-end data: most rules below switch their input/output files and commands on it.
paired = config["single_paired_end"] == "paired"


def belongs_to(name, prefix):
    # A fastq/BAM belongs to a prefix of 2_fastqfile_concat.txt or 3_merge_bams.txt if its name is the prefix
    # or starts with the prefix followed by "_" (Sample1 matches Sample1_L001, not Sample10_L001).
    return name == prefix or name.startswith(prefix + "_")

# Paired-end: featureCounts counts read pairs (fragments), not single mates (-p --countReadPairs; since
# Subread 2.0.2, -p alone counts each mate).
add_p_featurecounts = " -p --countReadPairs" if paired else ""


rule move_fastq:
    # Link each original fastq into the analysis folder (symbolic link, no copy).
    input:
        r1=os.path.join(config["fastq_home_dir"], "{sample_or}.fastq.gz"),
    output:
        r1=intermediate(os.path.join(config["analysis_name"]+os.sep+config["reads"], "{sample_or}.fastq.gz")),
    log:
        os.path.join(config["analysis_name"], "logs/01_move_fastq/{sample_or}.txt"),
    shell:
        """
            ln -sf "$(realpath {input.r1})" {output.r1}
            echo Link DONE! >> {log}
        """


if config["concatenate_fastq"] == "True":

    def lanes_to_concatenate(wildcards):
        # Original fastq files of the sample prefix (sorted, so lanes are joined in order).
        # Paired-end: f[:-3] drops "_R1"/"_R2" before matching the prefix.
        reads = os.path.join(config["analysis_name"]+os.sep+config["reads"], "{}.fastq.gz")
        if paired:
            files = {r: sorted(reads.format(f) for f in origin_fastq if f.endswith("_"+r.upper()) and belongs_to(f[:-3], wildcards.sample))
                     for r in ["r1", "r2"]}
        else:
            files = {"r": sorted(reads.format(f) for f in origin_fastq if belongs_to(f, wildcards.sample))}
        for read, lanes in files.items():
            if not lanes:
                raise ValueError("No fastq files to concatenate for sample %s (%s)" % (wildcards.sample, read))
        return files

    rule concatenating:
        # Join the lanes/runs of each sample listed in 2_fastqfile_concat.txt.
        input:
            unpack(lanes_to_concatenate),
        output:
            **{read: intermediate(path) for read, path in fastq_files(config["reads_concat"], "{sample}").items()},
        log:
            os.path.join(config["analysis_name"], "logs/01_move_fastq/{sample}_concat.txt"),
        shell:
            ("cat {input.r1} > {output.r1} && cat {input.r2} > {output.r2}" if paired else "cat {input.r} > {output.r}")
            + " && echo Concatenation DONE! >> {log}"


if config["cutadapters_bool"] == "True":

    # Adapter/quality trimming.
    #   trimming_tool "fastp"       -> adapters detected automatically (any kit), poly-G tails removed (default)
    #   trimming_tool "trimmomatic" -> adapters read from adapters/PE.fa or adapters/SE.fa (TruSeq + Nextera)
    # Paired-end output: <sample>_R1/_R2.fastq.gz + _R1/_R2_orphan.fastq.gz (reads whose mate was discarded).
    if config["trimming_tool"] == "fastp" and paired:
        trimming_cmd = """
            fastp --thread {threads} {params.fastp_extra} \
                -i {input.r1} -I {input.r2} -o {output.r1} -O {output.r2} \
                --unpaired1 {output.o1} --unpaired2 {output.o2} \
                --html {params.report}.html --json {params.report}.json 2> {log}
        """
    elif config["trimming_tool"] == "fastp":
        trimming_cmd = """
            fastp --thread {threads} {params.fastp_extra} -i {input.r} -o {output.r} \
                --html {params.report}.html --json {params.report}.json 2> {log}
        """
    elif paired:
        trimming_cmd = """
            trimmomatic PE -threads {threads} {input.r1} {input.r2} {output.r1} {output.o1} {output.r2} {output.o2} \
                {params.trimming_PE_extra} 2> {log}
        """
    else:
        trimming_cmd = """
            trimmomatic SE -threads {threads} {input.r} {output.r} {params.trimming_SE_extra} 2> {log}
        """

    trimming_out = fastq_files(config["trimming"], "{sample}")
    if paired:
        trimming_out["o1"] = os.path.join(config["analysis_name"]+os.sep+config["trimming"], "{sample}_R1_orphan.fastq.gz")
        trimming_out["o2"] = os.path.join(config["analysis_name"]+os.sep+config["trimming"], "{sample}_R2_orphan.fastq.gz")

    rule trimming:
        input:
            **fastq_files(read_folder, "{sample}"),
        output:
            **{read: intermediate(path) for read, path in trimming_out.items()},
        params:
            qc_folder=config["analysis_name"]+os.sep+config["trimming_qc"],
            report=os.path.join(config["analysis_name"]+os.sep+config["trimming_qc"], "{sample}_fastp"),
            fastp_extra=config["fastp_extra"],
            trimming_PE_extra=config["trimming_PE_extra"],
            trimming_SE_extra=config["trimming_SE_extra"],
        threads: 4
        log:
            os.path.join(config["analysis_name"], "logs/02_trimming/{sample}.txt"),
        shell:
            "mkdir -p {params.qc_folder}" + trimming_cmd


rule star:
    # Alignment with STAR, output as unsorted BAM (<sample>Aligned.out.bam); STAR's own logs stay in the same folder.
    input:
        **fastq_files(aligner_folder, "{sample}"),
    output:
        intermediate(os.path.join(config["analysis_name"]+os.sep+config["star"], "{sample}Aligned.out.bam")),
    params:
        prefix=os.path.join(config["analysis_name"]+os.sep+config["star"], "{sample}"),
        idx=config["star_dir"],
    threads: 8
    log:
        os.path.join(config["analysis_name"], "logs/03_star/{sample}_%s.txt"%genomeV),
    shell:
        "STAR --genomeDir {params.idx}/ --readFilesIn " + ("{input.r1} {input.r2}" if paired else "{input.r}") +
        " --readFilesCommand zcat --outSAMtype BAM Unsorted --runThreadN {threads}"
        " --outFileNamePrefix {params.prefix} > {log} 2>&1"


rule samtools_sort:
    # Sort the BAM by coordinate (samtools_sort_extra, e.g. memory per thread).
    input:
        os.path.join(config["analysis_name"]+os.sep+config["star"], "{sample}Aligned.out.bam"),
    output:
        intermediate(os.path.join(config["analysis_name"]+os.sep+config["sorted"], "{sample}_%s.bam"%genomeV)),
    log:
        os.path.join(config["analysis_name"], "logs/04_samtools_sort/{sample}_%s.txt"%genomeV),
    params:
        extra=config["samtools_sort_extra"],
    threads: 8
    wrapper:
        "v1.3.2/bio/samtools/sort"      


def bams_to_merge(wildcards):
    # merge_bams "True": the BAMs of the prefix (see belongs_to); otherwise the BAM of the sample itself.
    bam = config["analysis_name"]+os.sep+os.path.join(config["sorted"], "{}_%s.bam"%genomeV)
    if config["merge_bams"] != "True":
        return [bam.format(wildcards.sample_merged)]
    samples = [s for s in samples_r.index if belongs_to(s, wildcards.sample_merged)]
    if not samples:
        raise ValueError("No BAM to merge for the prefix %s of 3_merge_bams.txt" % wildcards.sample_merged)
    return [bam.format(s) for s in samples]


rule merge_bam:
    # Merge the BAMs of each prefix of 3_merge_bams.txt (merge_bams "True"), otherwise copy the BAM.
    input:
        bam=bams_to_merge,
    output:
        intermediate(os.path.join(config["analysis_name"]+os.sep+config["merge"], "{sample_merged}_%s.bam"%genomeV)),
    params:
        merge_bams=config["merge_bams"],
    log:
        os.path.join(config["analysis_name"], "logs/05_merge/{sample_merged}_%s.txt"%genomeV),
    shell:
        """
            if [ "{params.merge_bams}" == "True"  ]
            then
                samtools merge -f {output} {input.bam} 2> {log}
            else
                cp {input.bam} {output}
            fi
        """         
        
        
rule mark_duplicates:
    # Mark duplicates (Picard); the output is the final BAM, written directly into the indices folder.
    input:
        os.path.join(config["analysis_name"]+os.sep+config["merge"], "{sample_merged}_%s.bam"%genomeV),
    output:
        bam=os.path.join(config["analysis_name"]+os.sep+config["indices"], "{sample_merged}_%s.bam"%genomeV),
        metrics=os.path.join(config["analysis_name"]+os.sep+config["duplicates_qc"], "{sample_merged}_%s.txt"%genomeV),
    log:
        os.path.join(config["analysis_name"], "logs/06_mark_duplicates/{sample_merged}_%s.txt"%genomeV),
    params:
        extra=config["mark_duplicates_extra"],
    resources:
        mem_mb=1024,
    wrapper:
        "v1.3.2/bio/picard/markduplicates" 
        
        
rule samtools_index:
    # Index the final BAM (needed by bamCoverage and featureCounts).
    input:
        os.path.join(config["analysis_name"]+os.sep+config["indices"], "{sample_merged}_%s.bam"%genomeV),
    output:
        os.path.join(config["analysis_name"]+os.sep+config["indices"], "{sample_merged}_%s.bam.bai"%genomeV),        
    log:
        os.path.join(config["analysis_name"], "logs/07_samtools_index/{sample_merged}_%s.txt"%genomeV),
    params:
        extra=config["samtools_index_extra"], 
    threads: 4
    wrapper:
        "v1.3.2/bio/samtools/index"       
        
        
# bigWig of each final BAM (final file: <bam_coverage>/<sample>_<genome>.bw). Reads are not extended
# (--extendReads would fill the introns of spliced reads).
#   normalisation "RPKM" -> bamCoverage --normalizeUsing RPKM (default)
#   normalisation "ZEN"  -> bamCoverage without normalisation (intermediate file), then ZEN (tools/zen_normalise.py)
bigwig_final = os.path.join(config["analysis_name"]+os.sep+config["bam_coverage"], "{sample_merged}_%s.bw"%genomeV)
bigwig_raw = os.path.join(config["analysis_name"]+os.sep+config["bam_coverage"], "raw", "{sample_merged}_%s.bw"%genomeV)

rule bam_coverage:
    # bin_size: bam_coverage_bin_size; extra options: bam_coverage_extra.
    input:
        bam=os.path.join(config["analysis_name"]+os.sep+config["indices"], "{sample_merged}_%s.bam"%genomeV),
        index=os.path.join(config["analysis_name"]+os.sep+config["indices"], "{sample_merged}_%s.bam.bai"%genomeV),
    output:
        intermediate(bigwig_raw) if config["normalisation"] == "ZEN" else bigwig_final,
    params:
        bin_size=config["bam_coverage_bin_size"],
        norm="--normalizeUsing RPKM" if config["normalisation"] == "RPKM" else "",
        extra=config["bam_coverage_extra"],
    threads: 4
    log:
        os.path.join(config["analysis_name"], "logs/08_bam_coverage/{sample_merged}_%s.txt"%genomeV),
    shell:
        "bamCoverage -b {input.bam} -o {output} -p {threads} -bs {params.bin_size} {params.norm} {params.extra} 2> {log}"


if config["normalisation"] == "ZEN":

    rule zen_normalisation:
        # Zone Equalisation Normalisation of the raw bigWig. ZEN's working folder (smoothed signal, zones, stats)
        # is an intermediate output; the normalised bigWig is moved out of it.
        input:
            bigwig_raw,
        output:
            bw=bigwig_final,
            work=intermediate(directory(os.path.join(config["analysis_name"]+os.sep+config["bam_coverage"], "ZEN", "{sample_merged}_%s"%genomeV))),
        params:
            script=os.path.join(workflow.basedir, "../../tools/zen_normalise.py"),
            blacklist=config["zen_blacklist"],
        # About 7 GB for a whole-genome track; more than 4 cores barely speed ZEN up.
        threads: 4
        resources:
            mem_mb=16000,
        log:
            os.path.join(config["analysis_name"], "logs/08_bam_coverage/{sample_merged}_%s_ZEN.txt"%genomeV),
        shell:
            "python {params.script} --bigwig {input} --output {output.bw} --workdir {output.work} "
            "--blacklist '{params.blacklist}' --cores {threads} > {log} 2>&1"


rule feature_counts:
    # Reads per gene (featureCounts, Subread) on the final BAM with the gtf_annotation genes.
    # -O: a read overlapping several genes is counted for each of them; --fracOverlap 0.2: at least
    # 20% of the read must overlap the gene. Unstranded counting (no -s option).
    input:
        sam=os.path.join(config["analysis_name"]+os.sep+config["indices"], "{sample_merged}_%s.bam"%genomeV),
        sambai=os.path.join(config["analysis_name"]+os.sep+config["indices"], "{sample_merged}_%s.bam.bai"%genomeV),
        annotation=config["gtf_annotation"],
    output:
        multiext(os.path.join(config["analysis_name"]+os.sep+config["feature_counts"], "{sample_merged}_%s"%genomeV),
                 ".featureCounts",
                 ".featureCounts.summary",
                 ".featureCounts.jcounts"),
    threads:
        2
    params:
        tmp_dir="",   # implicitly sets the --tmpDir flag
        r_path="",    # implicitly sets the --Rpath flag
        extra="-O --fracOverlap 0.2%s"%add_p_featurecounts
    log:
        os.path.join(config["analysis_name"], "logs/09_feature_counts/{sample_merged}_%s.txt"%genomeV),
    wrapper:
        "0.72.0/bio/subread/featurecounts"



            