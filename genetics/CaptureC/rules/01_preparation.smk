# From the fastq files to the aligned sub-reads (BAM, sorted by read name) of each sample.

rule genome_digester:
    # Restriction fragments of the genome (in silico digestion at the ligation site).
    input:
        config["genome_fasta"],
    output:
        os.path.join(RESULTS, "00_genome", "%s_%s_coordinates.txt" % (GENOME, ENZYME)),
    params:
        site=SITE,
    log:
        os.path.join(LOGS, "00_genome_digester.log"),
    shell:
        "python script/genome_digester.py {input} {params.site} {output} > {log} 2>&1"


rule oligos:
    # Capture oligos in the CCanalyser format (9 columns).
    input:
        config["oligo_file"],
    output:
        os.path.join(RESULTS, "00_genome", "oligos.txt"),
    params:
        exclusion=config["exclusion_window"],
    log:
        os.path.join(LOGS, "00_oligos.log"),
    shell:
        "python script/prepare_oligos.py {input} {output} {params.exclusion} > {log} 2>&1"


rule link_fastq:
    # Link each original fastq into the analysis folder (no copy).
    input:
        os.path.join(config["fastq_home_dir"], "{fastq}_{read}.fastq.gz"),
    output:
        intermediate(os.path.join(READS, "01_original", "{fastq}_{read}.fastq.gz")),
    wildcard_constraints:
        read="R1|R2",
    shell:
        'ln -sf "$(realpath {input})" {output}'


def belongs_to(name, prefix):
    # A fastq belongs to a prefix of 2_fastqfile_concat.txt if its name is the prefix or starts with the prefix
    # followed by "_" (Sample1 matches Sample1_L001, not Sample10_L001).
    return name == prefix or name.startswith(prefix + "_")


def lanes_to_concatenate(wildcards):
    # Fastq links of the lanes of a prefix (sorted, so lanes are joined in order): {"r1": [...], "r2": [...]}.
    lanes = sorted(f for f in fastq_names if belongs_to(f, wildcards.sample))
    if not lanes:
        raise ValueError("No fastq files to concatenate for sample %s" % wildcards.sample)
    return {r: [os.path.join(READS, "01_original", "%s_%s.fastq.gz" % (f, r.upper())) for f in lanes] for r in ["r1", "r2"]}


rule concatenating:
    # Join the lanes/runs of each prefix of 2_fastqfile_concat.txt (concatenate_fastq "True").
    input:
        unpack(lanes_to_concatenate),
    output:
        r1=intermediate(os.path.join(READS, "02_concatenate", "{sample}_R1.fastq.gz")),
        r2=intermediate(os.path.join(READS, "02_concatenate", "{sample}_R2.fastq.gz")),
    shell:
        "cat {input.r1} > {output.r1} && cat {input.r2} > {output.r2}"


# Input of the trimming: the joined lanes (concatenate_fastq "True") or the links to the original fastq files.
read_folder = os.path.join(READS, "02_concatenate" if config["concatenate_fastq"] == "True" else "01_original")


rule trim_galore:
    # Adapter and quality trimming (Trim Galore, paired-end); the trimming reports stay in the output folder.
    input:
        r1=os.path.join(read_folder, "{sample}_R1.fastq.gz"),
        r2=os.path.join(read_folder, "{sample}_R2.fastq.gz"),
    output:
        r1=intermediate(os.path.join(TRIMMING, "{sample}_R1_val_1.fq.gz")),
        r2=intermediate(os.path.join(TRIMMING, "{sample}_R2_val_2.fq.gz")),
    params:
        folder=TRIMMING,
        extra=config["trim_galore_extra"],
    threads: 4
    log:
        os.path.join(LOGS, "02_trim_galore", "{sample}.log"),
    shell:
        "trim_galore --paired --gzip --cores 1 {params.extra} --output_dir {params.folder} {input.r1} {input.r2} > {log} 2>&1"


rule flash:
    # Reconstruct the fragments by merging overlapping mates (FLASH); the merged and the not merged pairs (interleaved)
    # are written in one file, as expected by the in silico digestion. The FLASH histograms stay in the folder.
    input:
        r1=os.path.join(TRIMMING, "{sample}_R1_val_1.fq.gz"),
        r2=os.path.join(TRIMMING, "{sample}_R2_val_2.fq.gz"),
    output:
        intermediate(os.path.join(FLASH, "{sample}_combined.fastq")),
    params:
        folder=FLASH,
        not_combined=os.path.join(FLASH, "{sample}.notCombined.fastq"),
        extended=os.path.join(FLASH, "{sample}.extendedFrags.fastq"),
    threads: 4
    log:
        os.path.join(LOGS, "03_flash", "{sample}.log"),
    shell:
        """
        flash -t {threads} --interleaved-output -o {wildcards.sample} -d {params.folder} {input.r1} {input.r2} > {log} 2>&1
        cat {params.not_combined} {params.extended} > {output}
        rm -f {params.not_combined} {params.extended}
        """


rule capture_digester:
    # In silico digestion of the reads at the ligation site (sub-reads named <read>:PE<mate>:<n>).
    input:
        os.path.join(FLASH, "{sample}_combined.fastq"),
    output:
        intermediate(os.path.join(DIGEST, "{sample}_REdig.fastq")),
    params:
        site=SITE,
    log:
        os.path.join(LOGS, "04_capture_digester", "{sample}.log"),
    shell:
        "python script/capture_digester.py {input} {params.site} {output} > {log} 2>&1"


rule bowtie:
    # Alignment of the sub-reads (bowtie v1), sorted by read name so that the sub-reads of each read are together,
    # as CCanalyser needs. samtools sort -n replaces bowtie --reorder, which deadlocks with -p in bowtie 1.3.1.
    # The unaligned sub-reads stay in the BAM (CCanalyser counts them as non aligning).
    input:
        os.path.join(DIGEST, "{sample}_REdig.fastq"),
    output:
        os.path.join(BOWTIE, "{sample}.bam"),
    params:
        index=config["bowtie_index"],
        extra=config["bowtie_extra"],
    threads: 8
    log:
        os.path.join(LOGS, "05_bowtie", "{sample}.log"),
    shell:
        "(bowtie -p {threads} {params.extra} --sam {params.index} {input} | samtools sort -n -@ {threads} -o {output} -) > {log} 2>&1"
