# Capture-C analysis of each sample (CCanalyser) and plots of each capture point across conditions (CCplot).

rule CCanalyser:
    # Sub-reads classified as capture, proximity exclusion or reporter; reporters counted on the restriction fragments
    # of each capture point. Outputs: <sample>/ (report, statistics, all capture reads) and <capture>/ (per sample:
    # gff and bigWig of the counts per fragment, windowed bigWig, BAM of the reads).
    # Only the report and the gff files are declared as outputs; the other files are written next to them.
    input:
        bam=os.path.join(BOWTIE, "{sample}.bam"),
        fragments=os.path.join(RESULTS, "00_genome", "%s_%s_coordinates.txt" % (GENOME, ENZYME)),
        oligos=os.path.join(RESULTS, "00_genome", "oligos.txt"),
    output:
        report=os.path.join(ANALYSER, "{sample}", "{sample}_report_CC3.txt"),
        gff=expand(os.path.join(ANALYSER, "{capture}", "{{sample}}_CC3_{capture}.gff"), capture=oligo_names),
    params:
        folder=ANALYSER,
    log:
        os.path.join(LOGS, "06_CCanalyser", "{sample}.log"),
    shell:
        "python script/CCanalyser.py -f {input.bam} -r {input.fragments} -o {input.oligos} -s {wildcards.sample} "
        "-outf {params.folder} > {log} 2>&1"


rule CCplot:
    # Plots of one capture point (conditions of prefix_sample.txt, compared with PyDESeq2); the result of each capture
    # point (plotted, or the reason it was not) is written in status/<capture>.txt.
    input:
        gff=expand(os.path.join(ANALYSER, "{{capture}}", "{sample}_CC3_{{capture}}.gff"), sample=samples),
        oligos=os.path.join(RESULTS, "00_genome", "oligos.txt"),
        conditions="prefix_sample.txt",
    output:
        os.path.join(PLOTS, "status", "{capture}.txt"),
    params:
        analyser=ANALYSER,
        folder=PLOTS,
        window=config["plot_window"],
        zoom_out=config["plot_zoom_out"],
        zoom_in=config["plot_zoom_in"],
        min_fragments=config["plot_min_fragments"],
    threads: 2
    log:
        os.path.join(LOGS, "07_CCplot", "{capture}.log"),
    shell:
        "python script/CCplot.py {wildcards.capture} {input.conditions} {input.oligos} {params.analyser} {output} "
        "{params.folder} --window {params.window} --zoom-out {params.zoom_out} --zoom-in {params.zoom_in} "
        "--min-fragments {params.min_fragments} --cpus {threads} > {log} 2>&1"


rule capture_points:
    # One line per capture point: plotted, or why not.
    input:
        expand(os.path.join(PLOTS, "status", "{capture}.txt"), capture=oligo_names),
    output:
        os.path.join(PLOTS, "capture_points.txt"),
    shell:
        "cat {input} > {output}"
