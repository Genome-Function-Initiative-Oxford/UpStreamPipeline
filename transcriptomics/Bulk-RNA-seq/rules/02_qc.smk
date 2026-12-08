# Bulk-RNA-seq QC: FastQC of the original and of the trimmed reads; samtools stats and MultiQC of the BAMs
# after STAR, after merging and after duplicate marking. Same rules as CATCH-UP/rules/02_qc.smk, except
# that the alignment QC reads the STAR BAM and duplicates are marked after merging (one per final BAM).

# Same as in the Snakefile (samples to align, genome name).
samples_r = pd.read_csv(config["analysis_name"]+os.sep+config["single_paired_folder"]+os.sep+"samples.csv", index_col="sample", sep="\t")

genomeV = config['genome_built_version']

rule fastq_fastqc:
    # FastQC of one original fastq file.
    input:
        os.path.join(config["analysis_name"]+os.sep+config["reads"], "{sample_or}.fastq.gz"),
    output:
        html=os.path.join(config["analysis_name"]+os.sep+config["reads_qc"], "{sample_or}.html"),
        zip=os.path.join(config["analysis_name"]+os.sep+config["reads_qc"], "{sample_or}_fastqc.zip"),
    params: "--quiet"
    log:
        os.path.join(config["analysis_name"], "logs/01_move_fastq/{sample_or}_fastqc.txt"),
    threads: 1
    wrapper:
        "v1.3.2/bio/fastqc"

rule trimming_fastqc:
    # FastQC of one trimmed fastq (paired-end: also of its orphan reads).
    input:
        [os.path.join(config["analysis_name"]+os.sep+config["trimming"], "{sample_or}.fastq.gz")] +
        ([os.path.join(config["analysis_name"]+os.sep+config["trimming"], "{sample_or}_orphan.fastq.gz")] if config["single_paired_end"] == "paired" else []),
    output:
        os.path.join(config["analysis_name"]+os.sep+config["trimming_qc"], "{sample_or}_fastqc.txt"),
    params:
        folder=os.path.join(config["analysis_name"]+os.sep+config["trimming_qc"]),
    log:
        os.path.join(config["analysis_name"], "logs/02_trimming/{sample_or}_fastqc.txt"),
    shell:
        """
            fastqc --quiet --noextract --threads 1 --outdir {params.folder} {input} 2> {log}
            echo trimming_fastqc Done! >> {output}
        """
        
        
# samtools stats of a BAM, then a MultiQC report of those stats, for each of three steps.
rule star_stats:
    input:
        bam=os.path.join(config["analysis_name"]+os.sep+config["star"], "{sample}Aligned.out.bam"),
    output:
        os.path.join(config["analysis_name"]+os.sep+config["star_qc"], "{sample}_%s_stats.txt"%genomeV),
    params:
        extra="",
    log:
        os.path.join(config["analysis_name"], "logs/03_star/{sample}_%s_stats.txt"%genomeV),
    wrapper:
        "v1.3.2/bio/samtools/stats"

        
rule star_multiqc:
    input:
        os.path.join(config["analysis_name"]+os.sep+config["star_qc"], "{sample}_%s_stats.txt"%genomeV),
    output:
        os.path.join(config["analysis_name"]+os.sep+config["star_qc"], "{sample}_%s_multiqc.html"%genomeV),
    params:
        extra="",
    log:
        os.path.join(config["analysis_name"], "logs/03_star/{sample}_%s_multiqc.txt"%genomeV),
    wrapper:
        "v1.3.2/bio/multiqc"
        
        
# Final BAM (after mark_duplicates, one per final BAM).
rule sorted_dedup_stats:
    input:
        bam=os.path.join(config["analysis_name"]+os.sep+config["indices"], "{sample_merged}_%s.bam"%genomeV),
    output:
        os.path.join(config["analysis_name"]+os.sep+config["duplicates_qc"], "{sample_merged}_%s_stats.txt"%genomeV),
    params:
        extra="",
    log:
        os.path.join(config["analysis_name"], "logs/06_mark_duplicates/{sample_merged}_%s_stats.txt"%genomeV),
    wrapper:
        "v1.3.2/bio/samtools/stats"

        
rule sorted_dedup_multiqc:
    input:
        os.path.join(config["analysis_name"]+os.sep+config["duplicates_qc"], "{sample_merged}_%s_stats.txt"%genomeV),
    output:
        os.path.join(config["analysis_name"]+os.sep+config["duplicates_qc"], "{sample_merged}_%s_multiqc.html"%genomeV),
    params:
        extra="",
    log:
        os.path.join(config["analysis_name"], "logs/06_mark_duplicates/{sample_merged}_%s_multiqc.txt"%genomeV),
    wrapper:
        "v1.3.2/bio/multiqc"


# BAM after merging (or copying).
rule merge_stats:
    input:
        bam=os.path.join(config["analysis_name"]+os.sep+config["merge"], "{sample_merged}_%s.bam"%genomeV),
    output:
        os.path.join(config["analysis_name"]+os.sep+config["merge_qc"], "{sample_merged}_%s_stats.txt"%genomeV),
    params:
        extra="",
    log:
        os.path.join(config["analysis_name"], "logs/07_merge/{sample_merged}_%s_stats.txt"%genomeV),
    wrapper:
        "v1.3.2/bio/samtools/stats"

        
rule merge_multiqc:
    input:
        os.path.join(config["analysis_name"]+os.sep+config["merge_qc"], "{sample_merged}_%s_stats.txt"%genomeV),
    output:
        os.path.join(config["analysis_name"]+os.sep+config["merge_qc"], "{sample_merged}_%s_multiqc.html"%genomeV),
    params:
        extra="",
    log:
        os.path.join(config["analysis_name"], "logs/07_merge/{sample_merged}_%s_multiqc.txt"%genomeV),
    wrapper:
        "v1.3.2/bio/multiqc"