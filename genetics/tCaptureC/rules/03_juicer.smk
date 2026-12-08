# Juicebox .hic file of each sample (all valid pairs), for Juicebox and UCSC.

rule juicer:
    # HiC-Pro's hicpro2juicebox.sh converts the valid pairs with juicer_tools pre; it writes
    # <sample>.allValidPairs.hic in the output folder, renamed here to <sample>.hic.
    input:
        pairs=all_valid_pairs,
        chrom_sizes=config["chrom_sizes"],
    output:
        os.path.join(JUICER, "{sample}.hic"),
    params:
        hicpro2juicebox="script/HiC-Pro_3.1.0/bin/utils/hicpro2juicebox.sh",
        juicer_tools="script/juicer/juicer_tools_1.22.01.jar",
        out_dir=JUICER,
        tmp=os.path.join(JUICER, "tmp_{sample}"),
        memory=config["juicer_memory_gb"],
    # Java memory plus 4 GB for sorting the pairs; run with --resources mem_mb=<job memory> to limit parallel jobs.
    resources:
        mem_mb=(config["juicer_memory_gb"] + 4) * 1024,
    log:
        os.path.join(LOGS, "{sample}_juicer.log"),
    shell:
        """
        mkdir -p {params.tmp}
        JUICER_MEMORY={params.memory}g bash {params.hicpro2juicebox} -i {input.pairs} -g {input.chrom_sizes} -j {params.juicer_tools} \
            -t {params.tmp} -o {params.out_dir} > {log} 2>&1
        mv {params.out_dir}/{wildcards.sample}.allValidPairs.hic {output}
        rm -rf {params.tmp}
        """
