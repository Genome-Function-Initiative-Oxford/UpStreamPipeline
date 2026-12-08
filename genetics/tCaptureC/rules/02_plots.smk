# Heatmap of the region of interest for each sample (HiCPlotter), and virtual Capture-C plot of the viewpoint
# for all samples grouped by condition.

# Name of the virtual Capture-C plot, built from the viewpoint (chr:start-end) and its resolution.
vp = re.split(r":|-", config["view_point"])
virtual_capture_plot = os.path.join(PLOTS, "virtual_capture_%s_%s-%s_%sbp.png" % (vp[0], vp[1], vp[2], config["resolution_vc"]))


rule heatmap:
    # Crop the ICE matrix of the sample to the region of interest (pre_process_for_plotting.py, which also keeps
    # only the values between the lower and upper percentiles), plot it with HiCPlotter as a triangle, rename
    # HiCPlotter's output and remove the cropped files.
    input:
        matrix=iced_matrix.replace("{bin}", str(config["resolution_hp"])),
        bed=bins_bed.replace("{bin}", str(config["resolution_hp"])),
    output:
        png=os.path.join(PLOTS, "{sample}_heatmap.png"),
        params=os.path.join(PLOTS, "{sample}_heatmap_params.txt"),
    params:
        hicpro=HICPRO+os.sep,
        plots=PLOTS,
        prefix=os.path.join(PLOTS, "{sample}_heatmap"),
        region=config["region"],
        chrom=config["region"].split(":")[0],
        resolution=config["resolution_hp"],
        lower=config["lowerPercentile"],
        upper=config["upperPercentile"],
    log:
        os.path.join(LOGS, "{sample}_heatmap.log"),
    shell:
        """
        mkdir -p {params.plots}
        python script/pre_process_for_plotting.py {params.region} {wildcards.sample} {params.hicpro} {params.plots} \
            {params.resolution} {params.lower} {params.upper} > {log} 2>&1
        python script/HiCPlotter-py3.py -f {params.prefix}_roi.matrix -bed {params.prefix}_roi.bed -chr {params.chrom} \
            -o {params.prefix} -r {params.resolution} -tri 1 -n {wildcards.sample} -hmc 1 -ptr 1 >> {log} 2>&1
        mv {params.prefix}-{params.chrom}.ofBins*.png {output.png}
        rm {params.prefix}_roi.matrix {params.prefix}_roi.bed
        """


rule virtual_capture:
    # Interactions of the viewpoint bin with the plotWindow bins around it, for every sample, normalised and
    # smoothed, then plotted as the mean (95% CI) of the samples of each condition.
    input:
        matrices=expand(iced_matrix, sample=sample_names, bin=config["resolution_vc"]),
        beds=expand(bins_bed, sample=sample_names, bin=config["resolution_vc"]),
    output:
        virtual_capture_plot,
    params:
        matrix_dir=os.path.join(HICPRO, "hic_results", "matrix"),
        view_point=config["view_point"],
        resolution=config["resolution_vc"],
        window=config["plotWindow"],
        conditions=config["condition"],
        genome=GENOME,
        samples=sample_names,
    log:
        os.path.join(LOGS, "virtual_capture.log"),
    shell:
        """
        python script/virtual_capture.py {params.view_point} {params.resolution} {params.window} {params.matrix_dir} \
            {output} {params.conditions} {params.genome} {params.samples} > {log} 2>&1
        """
