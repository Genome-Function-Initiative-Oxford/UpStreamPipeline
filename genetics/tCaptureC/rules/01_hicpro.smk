# HiC-Pro (script/HiC-Pro_3.1.0): in silico digestion of the genome, then alignment, valid pairs, contact maps
# and ICE normalisation of all samples.

HICPRO_DIR = os.path.abspath("script/HiC-Pro_3.1.0")
fragments  = os.path.join(ANALYSIS, "%s_%s.bed" % (GENOME, config["restriction_enzyme"]))


rule digest_genome:
    # Restriction fragments of the genome (BED: chr, start, end, HIC_<chr>_<n>, 0, +) for the chosen enzyme.
    input:
        config["genome_fasta"],
    output:
        fragments,
    params:
        enzyme=config["restriction_enzyme"],
    log:
        os.path.join(LOGS, "digest_genome.log"),
    shell:
        "python script/digest_genome.py -r {params.enzyme} -o {output} {input} > {log} 2>&1"


rule hicpro:
    # HiC-Pro runs all samples together; it reads the fastq files from <hic_pro>/rawdata/<sample>/.
    # The shell block writes HiC-Pro's system config (tool paths of the active environment) and the analysis
    # config.txt, links each sample folder into rawdata/, then runs HiC-Pro's Makefile from the run folder
    # (all_sub: per-sample alignment and pairing; all_persample: valid pairs, contact maps and ICE).
    # rawdata/ (links) and tmp/ are removed afterwards; keep_intermediate_files: "False" also removes the
    # intermediate alignments.
    input:
        fragments=fragments,
        fastq=expand(os.path.join(config["origin_fastq_folder"], "{sample}", "{sample}_R{read}.fastq.gz"), sample=sample_names, read=[1, 2]),
    output:
        valid_pairs=expand(all_valid_pairs, sample=sample_names),
        matrices=expand(iced_matrix, sample=sample_names, bin=BIN_SIZES),
        beds=expand(bins_bed, sample=sample_names, bin=BIN_SIZES),
        config=os.path.join(HICPRO, "config.txt"),
    params:
        run_dir=os.path.abspath(HICPRO),
        fastq_dir=os.path.abspath(config["origin_fastq_folder"]),
        samples=sample_names,
        index_dir=os.path.dirname(os.path.abspath(config["bowtie2_index"])),
        index_name=os.path.basename(config["bowtie2_index"]),
        chrom_sizes=os.path.abspath(config["chrom_sizes"]),
        capture=os.path.abspath(config["capture_target_bed"]),
        fragments=os.path.abspath(fragments),
        ligation_site=config["ligation_site"],
        bin_size=",".join(BIN_SIZES),
        hicpro_dir=HICPRO_DIR,
        job=ANALYSIS,
        keep=config["keep_intermediate_files"],
    threads: 8
    log:
        os.path.abspath(os.path.join(LOGS, "hicpro.log")),
    shell:
        """
        python script/write_config_system.py {params.hicpro_dir}
        python script/create_config.py {output.config} {params.job} {threads} {params.index_dir} {params.index_name} \
            {params.chrom_sizes} {params.capture} {params.fragments} {params.ligation_site} {params.bin_size}
        mkdir -p {params.run_dir}/rawdata
        for sample in {params.samples}; do
            ln -sfn {params.fastq_dir}/$sample {params.run_dir}/rawdata/$sample
        done
        cd {params.run_dir}
        make --file {params.hicpro_dir}/scripts/Makefile CONFIG_FILE={params.run_dir}/config.txt \
             CONFIG_SYS={params.hicpro_dir}/config-system.txt all_sub all_persample > {log} 2>&1
        rm -rf rawdata tmp
        if [ {params.keep} == "False" ]; then
            # intermediate alignments; the paired BAMs (bwt2/<sample>/*.bwt2pairs.bam) are kept
            rm -rf bowtie_results/bwt2_global bowtie_results/bwt2_local
            rm -f bowtie_results/bwt2/*/*.bwt2merged.bam
        fi
        """
