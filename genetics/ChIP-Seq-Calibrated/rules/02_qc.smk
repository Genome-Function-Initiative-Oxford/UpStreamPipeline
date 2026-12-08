# QC rules: FastQC of the original fastq files, samtools stats and MultiQC of each sample after the alignment
# (03_bowtie2) and after marking duplicates (05_duplicates). Reports go to <analysis_name>/QCs/.

rule fastq_fastqc:
    # FastQC of each original fastq file.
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
        
        
rule bowtie2_stats:
    # samtools stats of the aligned BAM (after the multi-mapping and samtools_filtering_extra filters).
    input:
        bam=os.path.join(config["analysis_name"]+os.sep+config["bowtie2"], "{sample}.bam"),
    output:
        os.path.join(config["analysis_name"]+os.sep+config["bowtie2_qc"], "{sample}_stats.txt"),
    params:
        extra="",
    log:
        os.path.join(config["analysis_name"], "logs/03_bowtie2/{sample}_stats.txt"),
    wrapper:
        "v1.3.2/bio/samtools/stats"

        
rule bowtie2_multiqc:
    # MultiQC report of the samtools stats above, one per sample.
    input:
        os.path.join(config["analysis_name"]+os.sep+config["bowtie2_qc"], "{sample}_stats.txt"),
    output:
        os.path.join(config["analysis_name"]+os.sep+config["bowtie2_qc"], "{sample}_multiqc.html")
    params:
        extra="",
    log:
        os.path.join(config["analysis_name"], "logs/03_bowtie2/{sample}_multiqc.txt"),
    wrapper:
        "v1.3.2/bio/multiqc"
        
        
rule sorted_dedup_stats:
    # samtools stats of the BAM after marking duplicates.
    input:
        bam=os.path.join(config["analysis_name"]+os.sep+config["duplicates"], "{sample}_sorted_dedup.bam"),
    output:
        os.path.join(config["analysis_name"]+os.sep+config["duplicates_qc"], "{sample}_sorted_dedup_stats.txt"),
    params:
        extra="",
    log:
        os.path.join(config["analysis_name"], "logs/05_mark_duplicates/{sample}_stats.txt"),
    wrapper:
        "v1.3.2/bio/samtools/stats"

        
rule sorted_dedup_multiqc:
    # MultiQC report of the samtools stats above, one per sample.
    input:
        os.path.join(config["analysis_name"]+os.sep+config["duplicates_qc"], "{sample}_sorted_dedup_stats.txt"),
    output:
        os.path.join(config["analysis_name"]+os.sep+config["duplicates_qc"], "{sample}_sorted_dedup_multiqc.html")
    params:
        extra="",
    log:
        os.path.join(config["analysis_name"], "logs/05_mark_duplicates/{sample}_multiqc.txt"),
    wrapper:
        "v1.3.2/bio/multiqc"