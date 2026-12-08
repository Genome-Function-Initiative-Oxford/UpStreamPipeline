# Rules: download_genome, download_annotation, faidx, and one index rule per aligner (bowtie_index, bowtie2_index,
# bwa_index, bwa_mem2_index, star_index); rule all in the Snakefile picks the indexes listed in the config.
#
# Download from UCSC goldenPath (https://hgdownload.soe.ucsc.edu/goldenPath/<genome>/bigZips) and index.
# Each index is written to its own folder in results/, with <genome> as the index prefix.

NOT_FOUND = "not found on UCSC goldenPath; list the genomes with: python scripts/ucsc_genomes.py <species>"


rule download_genome:
    # Chromosome sizes first, so a genome missing on goldenPath stops with a clear message; then the fasta, unzipped.
    output:
        fa    = os.path.join(RESULTS, GENOME + ".fa"),
        sizes = os.path.join(RESULTS, GENOME + ".chrom.sizes"),
    params:
        url = GOLDENPATH,
        genome = GENOME,
        error = NOT_FOUND,
    log:
        os.path.join(LOGS, "download_genome.log"),
    shell:
        """
        if ! curl -fsSL {params.url}/{params.genome}.chrom.sizes -o {output.sizes} 2> {log}; then
            echo "{params.genome} {params.error}" | tee -a {log} >&2
            exit 1
        fi
        curl -fsSL {params.url}/{params.genome}.fa.gz 2>> {log} | gzip -cd > {output.fa}
        """


rule download_annotation:
    # Gene annotation <genome>.<annotation>.gtf from goldenPath/genes (e.g., ncbiRefSeq, knownGene), unzipped.
    output:
        os.path.join(RESULTS, "%s.%s.gtf" % (GENOME, ANNOTATION)),
    params:
        url = "%s/genes/%s.%s.gtf.gz" % (GOLDENPATH, GENOME, ANNOTATION),
        genome = GENOME,
    log:
        os.path.join(LOGS, "download_annotation.log"),
    shell:
        """
        if ! curl -fsSL {params.url} -o {output}.gz 2> {log}; then
            echo "{params.url} not found; list the annotations of this genome with: python scripts/ucsc_genomes.py --files {params.genome}" | tee -a {log} >&2
            exit 1
        fi
        gzip -d {output}.gz
        """


rule faidx:
    # Fasta index (.fai).
    input:
        os.path.join(RESULTS, GENOME + ".fa"),
    output:
        os.path.join(RESULTS, GENOME + ".fa.fai"),
    log:
        os.path.join(LOGS, "faidx.log"),
    shell:
        "samtools faidx {input} 2> {log}"


rule bowtie_index:
    input:
        os.path.join(RESULTS, GENOME + ".fa"),
    output:
        directory(os.path.join(RESULTS, "bowtie")),
    params:
        prefix = os.path.join(RESULTS, "bowtie", GENOME),
    threads: 8
    log:
        os.path.join(LOGS, "bowtie_index.log"),
    shell:
        "mkdir -p {output} && bowtie-build --threads {threads} {input} {params.prefix} > {log} 2>&1"


rule bowtie2_index:
    input:
        os.path.join(RESULTS, GENOME + ".fa"),
    output:
        directory(os.path.join(RESULTS, "bowtie2")),
    params:
        prefix = os.path.join(RESULTS, "bowtie2", GENOME),
    threads: 8
    log:
        os.path.join(LOGS, "bowtie2_index.log"),
    shell:
        "mkdir -p {output} && bowtie2-build --threads {threads} {input} {params.prefix} > {log} 2>&1"


rule bwa_index:
    input:
        os.path.join(RESULTS, GENOME + ".fa"),
    output:
        directory(os.path.join(RESULTS, "bwa")),
    params:
        prefix = os.path.join(RESULTS, "bwa", GENOME),
    log:
        os.path.join(LOGS, "bwa_index.log"),
    shell:
        "mkdir -p {output} && bwa index -p {params.prefix} {input} > {log} 2>&1"


rule bwa_mem2_index:
    input:
        os.path.join(RESULTS, GENOME + ".fa"),
    output:
        directory(os.path.join(RESULTS, "bwa-mem2")),
    params:
        prefix = os.path.join(RESULTS, "bwa-mem2", GENOME),
    log:
        os.path.join(LOGS, "bwa_mem2_index.log"),
    shell:
        "mkdir -p {output} && bwa-mem2 index -p {params.prefix} {input} > {log} 2>&1"


# STAR settings that depend on the genome size (STAR manual, section 2.2.5):
#   --genomeSAindexNbases min(14, log2(genome length)/2 - 1), needed for small genomes (e.g., yeast);
#   --genomeChrBinNbits   min(18, log2(max(genome length/number of sequences, read length))), for genomes with many scaffolds.
rule star_index:
    # STAR index with the splice junctions of the GTF. STAR stops if its temporary folder exists, so star_tmp is removed first.
    input:
        fa    = os.path.join(RESULTS, GENOME + ".fa"),
        sizes = os.path.join(RESULTS, GENOME + ".chrom.sizes"),
        gtf   = os.path.join(RESULTS, "%s.%s.gtf" % (GENOME, ANNOTATION)),
    output:
        directory(os.path.join(RESULTS, "star")),
    params:
        overhang = config["star_sjdb_overhang"],
        extra = config["star_extra"],
        tmp = os.path.join(RESULTS, "star_tmp"),
    threads: 8
    log:
        os.path.join(LOGS, "star_index.log"),
    shell:
        """
        sa=$(awk '{{s+=$2}} END {{x=int(log(s)/log(2)/2-1); print (x<14 ? x : 14)}}' {input.sizes})
        bins=$(awk -v r={params.overhang} '{{s+=$2; n++}} END {{m=s/n; if (m<r+1) m=r+1; x=int(log(m)/log(2)); print (x<18 ? x : 18)}}' {input.sizes})
        mkdir -p {output}
        rm -rf {params.tmp}
        STAR --runMode genomeGenerate --runThreadN {threads} --genomeDir {output} --genomeFastaFiles {input.fa} \
             --sjdbGTFfile {input.gtf} --sjdbOverhang {params.overhang} \
             --genomeSAindexNbases $sa --genomeChrBinNbits $bins --outTmpDir {params.tmp} \
             --outFileNamePrefix {output}/ {params.extra} > {log} 2>&1
        """
