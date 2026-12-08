# Rules from the fastq files to the downsampled BAMs, bigWigs and peaks: move_fastq, trimming (optional), bowtie2,
# samtools_sort, mark_duplicates, split_genome, read_counts, downsampling_factor, downsampling, downsampled_index,
# bam_coverage and peak_caller. Names used here (intermediate, fastq_files, tracks, ...) are defined in the Snakefile.

paired = config["single_paired_end"] == "paired"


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
        # Trim the fastq files of each sample (command chosen above); fastp reports go to QCs/02_trimming.
        input:
            **fastq_files(config["reads"], "{sample}"),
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


rule bowtie2:
    # Alignment to the catenated genome (target + spike-in). Multi-mapping reads (XS tag) are removed, then
    # samtools_filtering_extra is applied (default: unmapped reads removed).
    input:
        **fastq_files(aligner_folder, "{sample}"),
    output:
        intermediate(os.path.join(config["analysis_name"]+os.sep+config["bowtie2"], "{sample}.bam")),
    params:
        idx=config["bowtie2_dir"],
        extra=config["bowtie2_extra"],
        samtools_extra=config["samtools_filtering_extra"],
    threads: 8
    log:
        os.path.join(config["analysis_name"], "logs/03_bowtie2/{sample}.txt"),
    shell:
        "(bowtie2 --threads {threads} " + ("-1 {input.r1} -2 {input.r2}" if paired else "-U {input.r}") +
        " -x {params.idx} {params.extra} | grep -v XS: - | samtools view {params.samtools_extra} -o {output} --output-fmt BAM -) 2> {log}"


rule samtools_sort:
    # Sort the BAM by coordinate (Snakemake wrapper).
    input:
        os.path.join(config["analysis_name"]+os.sep+config["bowtie2"], "{sample}.bam"),
    output:
        intermediate(os.path.join(config["analysis_name"]+os.sep+config["sorted"], "{sample}_sorted.bam")),
    log:
        os.path.join(config["analysis_name"], "logs/04_samtools_sort/{sample}.txt"),
    params:
        extra=config["samtools_sort_extra"],
    threads: 8
    wrapper:
        "v1.3.2/bio/samtools/sort"


rule mark_duplicates:
    # Picard MarkDuplicates (Snakemake wrapper): mark_duplicates_extra sets whether duplicates are removed.
    input:
        os.path.join(config["analysis_name"]+os.sep+config["sorted"], "{sample}_sorted.bam"),
    output:
        bam=intermediate(os.path.join(config["analysis_name"]+os.sep+config["duplicates"], "{sample}_sorted_dedup.bam")),
        metrics=os.path.join(config["analysis_name"]+os.sep+config["duplicates_qc"], "{sample}_sorted_metrics.txt"),
    log:
        os.path.join(config["analysis_name"], "logs/05_mark_duplicates/{sample}.txt"),
    params:
        extra=config["mark_duplicates_extra"],
    resources:
        mem_mb=1024,
    wrapper:
        "v1.3.2/bio/picard/markduplicates"      


# BAM of one sample split by genome: <sample>_sorted_dedup_<genome or spikein>.bam
split_bam = os.path.join(config["analysis_name"]+os.sep+config["splitgenome"], "{sample}_sorted_dedup_{g}.bam")

rule split_genome:
    # Split the BAM into target genome and spike-in, removing the "<genome>_" prefix that Build-Calibration-Genome
    # added to the chromosome names (mm39_chr1 -> chr1).
    input:
        os.path.join(config["analysis_name"]+os.sep+config["duplicates"], "{sample}_sorted_dedup.bam"),
    output:
        g=intermediate(split_bam.replace("{g}", genome)),
        s=intermediate(split_bam.replace("{g}", spikein)),
    params:
        g=genome,
        s=spikein,
    threads: 4
    log:
        os.path.join(config["analysis_name"], "logs/06_split_genome/{sample}.log"),
    shell:
        """
            (samtools view -h -@ {threads} {input} | grep -v {params.s} | sed s/{params.g}_//g | samtools view -@ {threads} -b -o {output.g} -) 2> {log}
            (samtools view -h -@ {threads} {input} | grep -v {params.g} | sed s/{params.s}_//g | samtools view -@ {threads} -b -o {output.s} -) 2>> {log}
        """        


rule read_counts:
    # Reads in the BAM, in the target genome and in the spike-in: "<sample> <total> <genome> <spike-in>".
    input:
        total=os.path.join(config["analysis_name"]+os.sep+config["duplicates"], "{sample}_sorted_dedup.bam"),
        g=split_bam.replace("{g}", genome),
        s=split_bam.replace("{g}", spikein),
    output:
        os.path.join(config["analysis_name"]+os.sep+config["readcounts"], "{sample}_readCounts.txt"),
    threads: 4
    log:
        os.path.join(config["analysis_name"], "logs/07_read_counts/{sample}.log"),
    # One count per variable: a failing samtools stops the rule (inside echo it would leave an empty count).
    shell:
        """
            total=$(samtools view -c -@ {threads} {input.total} 2>> {log})
            target=$(samtools view -c -@ {threads} {input.g} 2>> {log})
            spike=$(samtools view -c -@ {threads} {input.s} 2>> {log})
            echo {wildcards.sample} $total $target $spike > {output}
        """


downsampling_table = os.path.join(config["analysis_name"]+os.sep+config["downsampling_factor"], "downsamplingCalculations.txt")

# Table with one row per track (SAMPLE column) and its DOWNSAMPLE_FACTOR.
rule downsampling_factor:
    # Downsampling factor of each track from the spike-in read counts (scripts/downSampling_calc.py, see README).
    input: 
        expand(os.path.join(config["analysis_name"]+os.sep+config["readcounts"], "{sample}_readCounts.txt"), sample=samples_r),
    output:
        downsampling_table,
    params:
        script=os.path.join(workflow.basedir, "scripts/downSampling_calc.py"),
        chips=" ".join("--chip %s" % chip for chip in chip_samples),
        inputs=" ".join("--input %s %s %s" % (chip, inp, input_track[chip]) for chip, inp in chip_input.items()),
    log:
        os.path.join(config["analysis_name"], "logs/08_downsampling_factor/downsampling_factor.txt"),
    shell:
        "python {params.script} --counts {input} {params.chips} {params.inputs} --output {output} 2> {log}"


rule downsampling:
    # Downsample the target-genome or spike-in BAM of one track by its DOWNSAMPLE_FACTOR (sambamba, fixed seed).
    input:
        bam=lambda wildcards: split_bam.format(sample=tracks[wildcards.track][0], g=wildcards.g),
        table=downsampling_table,
    output:
        downsampled_bam,
    threads: 4
    log:
        os.path.join(config["analysis_name"], "logs/09_downsampling/{track}_{g}.txt"),
    run:
        table = pd.read_csv(input.table, sep="\t")
        factor = table.loc[table["SAMPLE"] == wildcards.track, "DOWNSAMPLE_FACTOR"]
        if len(factor) != 1:
            raise ValueError("Expected one DOWNSAMPLE_FACTOR for %s in %s, found %d" % (wildcards.track, input.table, len(factor)))
        shell("sambamba view -h -t {threads} -f bam --subsampling-seed=123 -s %s {input.bam} -o {output} 2> {log}" % factor.iloc[0])
        shell("echo Downsampling factor: %s, reads after downsampling: $(samtools view -c -@ {threads} {output}) >> {log}" % factor.iloc[0])


rule downsampled_index:
    # Index of each downsampled BAM (needed by bamCoverage and kept as a final file).
    input:
        downsampled_bam,
    output:
        downsampled_bam+".bai",
    params:
        extra=config["samtools_index_extra"],
    threads: 4
    log:
        os.path.join(config["analysis_name"], "logs/09_downsampling/{track}_{g}_index.txt"),
    shell:
        "samtools index -@ {threads} {params.extra} {input} 2> {log}"


# bigWig of each downsampled BAM (target genome and spike-in).
#   normalisation "None" -> no normalisation: the spike-in downsampling is the calibration (default)
#   normalisation "RPKM" -> bamCoverage --normalizeUsing RPKM (removes the calibration; needed by LanceOtron)
# Paired-end reads are always extended to the fragment (--extendReads).
rule bam_coverage:
    input:
        bam=downsampled_bam,
        bai=downsampled_bam+".bai",
    output:
        bigwig,
    params:
        bin_size=config["bam_coverage_bin_size"],
        extend_reads="--extendReads" if paired else "",
        norm="--normalizeUsing RPKM" if config["normalisation"] == "RPKM" else "",
        extra=config["bam_coverage_extra"],
    threads: 4
    log:
        os.path.join(config["analysis_name"], "logs/10_bam_coverages/{track}_{g}.txt"),
    shell:
        "bamCoverage -b {input.bam} -o {output} -p {threads} -bs {params.bin_size} {params.extend_reads} {params.norm} {params.extra} 2> {log}"


# Peak calling on the target genome of each ChIP sample (output file name: peak_file, defined in the Snakefile).
if config["peak_caller"] == "macs3":

    def macs3_input(wildcards):
        # Downsampled target-genome BAM of the ChIP sample, and of its input (control) if input_provided.
        files = {"bam": downsampled_bam.format(track=wildcards.sample, g=genome)}
        if wildcards.sample in chip_input:
            files["control"] = downsampled_bam.format(track=input_track[wildcards.sample], g=genome)
        return files

    rule peak_caller:
        # MACS3 on the BAM. Paired-end: -f BAMPE (fragments defined by both mates); single-end: -f BAM.
        input:
            unpack(macs3_input),
        output:
            peak_file,
        params:
            # -c: the downsampled input of the ChIP sample, when there is one
            control=lambda wildcards, input: "-c %s" % input.control if "control" in input.keys() else "",
            format="BAMPE" if paired else "BAM",
            # Effective genome size: MACS3 shortcut "hs" for human (hg*), otherwise "mm" (mouse)
            gsize="hs" if genome.startswith("hg") else "mm",
            extra=config["macs3_extra"],
            folder=config["analysis_name"]+os.sep+config["peaks"],
            name="{sample}_%s"%genome,
        log:
            os.path.join(config["analysis_name"]+os.sep+config["peaks_log"], "{sample}_%s.txt"%genome),
        shell:
            "macs3 callpeak -t {input.bam} {params.control} -f {params.format} -g {params.gsize} {params.extra} "
            "--outdir {params.folder} -n {params.name} 2> {log}"

else:

    rule peak_caller:
        # LanceOtron on the target-genome bigWig (needs 1-bp bins normalised by RPKM, checked in the Snakefile).
        input:
            bigwig.replace("{track}", "{sample}").replace("{g}", genome),
        output:
            peak_file,
        params:
            folder=config["analysis_name"]+os.sep+config["peaks"],
        log:
            os.path.join(config["analysis_name"]+os.sep+config["peaks_log"], "{sample}_%s.txt"%genome),
        shell:
            "lanceotron callPeaks {input} -f {params.folder} > {log} 2>&1"
