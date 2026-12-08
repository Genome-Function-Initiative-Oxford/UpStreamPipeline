# Rule custom_genome: catenated fasta and bowtie2 index.

rule custom_genome:
    # Catenated genome for calibrated ChIP-seq: every chromosome name gets the genome name as prefix
    # (target chr1 -> <genome1>_chr1, spike-in chr1 -> <genome2>_chr1), then the bowtie2 index is built.
    # --large-index: the catenated genome is often larger than 4 Gb (e.g., human + mouse); bowtie2 reads .bt2l files.
    input:
        g1=config["genome1"]["fa"],
        g2=config["genome2"]["fa"],
    output:
        fa=custom_fasta,
        index=multiext(custom_index, ".1.bt2l", ".2.bt2l", ".3.bt2l", ".4.bt2l", ".rev.1.bt2l", ".rev.2.bt2l"),
    params:
        n1=genome1,
        n2=genome2,
        prefix=custom_index,
    threads: 8
    log:
        os.path.join(config["analysis_name"], "logs/01_custom_genome/genome.log"),
    shell:
        """
            gzip -cdf {input.g1} | sed 's/^>/>{params.n1}_/' >  {output.fa}
            gzip -cdf {input.g2} | sed 's/^>/>{params.n2}_/' >> {output.fa}
            bowtie2-build --large-index --threads {threads} {output.fa} {params.prefix} > {log} 2>&1
        """
