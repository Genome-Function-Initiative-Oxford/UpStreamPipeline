# Bulk-RNA-seq UCSC tracks: trackDb.txt and, if public_output_dir is set, the public folder with the bigWigs
# and hub.txt. Same as CATCH-UP/rules/03_trackDb.smk without the peak tracks.

# Colours given automatically to the samples in trackDb.txt (Tableau 10 palette, repeated after 10 samples).
track_colours = ["31,119,180", "255,127,14", "44,160,44", "214,39,40", "148,103,189",
                 "140,86,75", "227,119,194", "127,127,127", "188,189,34", "23,190,207"]


rule trackDb:
    # UCSC trackDb.txt: one bigWig track per final BAM, each with its own colour, shown in full.
    # The bigDataUrl of each track is bigDataUrl in the config + the file name.
    input:
        expand(os.path.join(config["analysis_name"]+os.sep+config["bam_coverage"], "{sample_merged}_%s.bw"%genomeV), sample_merged=merge_sample),
    output:
        os.path.join(config["analysis_name"]+os.sep+config["track"], "trackDb.txt"),
    params:
        url=config["bigDataUrl"].rstrip("/"),
        normalisation=config["normalisation"],
    run:
        with open(str(output), "w") as nfile:
            for idx, bw in enumerate(input):
                name = os.path.basename(bw)[:-len(".bw")]
                nfile.write("track %s\n" % name)
                nfile.write("bigDataUrl %s/%s\n" % (params.url, os.path.basename(bw)))
                nfile.write("shortLabel %s\n" % name)
                nfile.write("longLabel %s (%s bigWig)\n" % (name, params.normalisation))
                nfile.write("type bigWig\n")
                nfile.write("color %s\n" % track_colours[idx % len(track_colours)])
                nfile.write("visibility full\n")
                nfile.write("autoScale on\n")
                nfile.write("priority %d\n\n" % (idx + 1))


if public_folder:

    rule public_bigwigs:
        # Copy the bigWigs to the public folder (public_output_dir/tag_public_output_dir), for UCSC.
        input:
            os.path.join(config["analysis_name"]+os.sep+config["bam_coverage"], "{sample_merged}_%s.bw"%genomeV),
        output:
            os.path.join(public_folder, "{sample_merged}_%s.bw"%genomeV),
        shell:
            "cp {input} {output}"


    rule public_hub:
        # UCSC track hub in a single file (useOneFile): hub settings, genome, then the tracks of trackDb.txt.
        # The hub name is tag_public_output_dir with only letters, digits and "_"; UCSC limits shortLabel to 17 characters.
        # Paste the URL in hub_url.txt in UCSC (My Data > Track Hubs > Connected Hubs).
        input:
            os.path.join(config["analysis_name"]+os.sep+config["track"], "trackDb.txt"),
        output:
            hub=os.path.join(public_folder, "hub.txt"),
            url=os.path.join(config["analysis_name"]+os.sep+config["track"], "hub_url.txt"),
        params:
            name=re.sub(r"[^A-Za-z0-9_]", "_", config["tag_public_output_dir"]),
            analysis=config["analysis_name"],
            email=config["hub_email"],
            url=config["bigDataUrl"].rstrip("/"),
        run:
            with open(output.hub, "w") as hub:
                hub.write("hub %s\nshortLabel %s\nlongLabel %s (Bulk-RNA-seq, %s)\nuseOneFile on\nemail %s\n\ngenome %s\n\n"
                          % (params.name, params.name[:17], params.analysis, genomeV, params.email, genomeV))
                hub.write(open(input[0]).read())
            with open(output.url, "w") as url:
                url.write("%s/hub.txt\n" % params.url)
