# CATCH-UP UCSC tracks: peaks to bigBed, trackDb.txt and, if public_output_dir is set, the public folder
# with the bigWigs, the peak bigBeds and hub.txt. Bulk-RNA-seq/rules/03_trackDb.smk is the same without peaks.
#
# UCSC tracks: for each final BAM (in 3_merge_bams.txt / sample order) a bigWig track followed by its peaks track,
# both with the same colour (assigned automatically) and visibility full.

peaks_bigbed = os.path.join(config["analysis_name"]+os.sep+config["peaks"], "{sample_merged}_%s_peaks.bb"%genomeV)

# Colours given automatically to the samples in trackDb.txt (Tableau 10 palette, repeated after 10 samples).
track_colours = ["31,119,180", "255,127,14", "44,160,44", "214,39,40", "148,103,189",
                 "140,86,75", "227,119,194", "127,127,127", "188,189,34", "23,190,207"]


rule peaks_bigbed:
    # Peaks (MACS3 narrowPeak or LanceOtron bed) -> bigBed (chr, start, end) for UCSC.
    # Chromosome sizes are taken from the BAM index. A sample without peaks gets an empty file.
    input:
        peaks=peak_file,
        bam=os.path.join(config["analysis_name"]+os.sep+config["merge"], "{sample_merged}_%s.bam"%genomeV),
        bai=os.path.join(config["analysis_name"]+os.sep+config["merge"], "{sample_merged}_%s.bam.bai"%genomeV),
    output:
        peaks_bigbed,
    log:
        os.path.join(config["analysis_name"]+os.sep+config["peaks_log"], "{sample_merged}_%s_bigbed.txt"%genomeV),
    shell:
        """
            samtools idxstats {input.bam} | cut -f1,2 | sed '/^[*]/d' > {output}.chrom.sizes
            sed '/^#/d; /^chrom[[:space:]]/d' {input.peaks} | cut -f1-3 | LC_ALL=C sort -k1,1 -k2,2n > {output}.bed
            if [ -s {output}.bed ]
            then
                bedToBigBed {output}.bed {output}.chrom.sizes {output} 2> {log}
            else
                # bedToBigBed cannot write an empty bigBed: leave an empty file (no peaks track in trackDb.txt)
                : > {output}
                echo "No peaks for {wildcards.sample_merged}: empty file, peaks track not added to trackDb.txt" > {log}
            fi
            rm {output}.bed {output}.chrom.sizes
        """


rule trackDb:
    # Write trackDb.txt; the bigDataUrl of each track is bigDataUrl in the config + the file name.
    input:
        bigwigs=expand(os.path.join(config["analysis_name"]+os.sep+config["bam_coverage"], "{sample_merged}_%s.bw"%genomeV), sample_merged=merge_sample),
        peaks=expand(peaks_bigbed, sample_merged=merge_sample),
    output:
        os.path.join(config["analysis_name"]+os.sep+config["track"], "trackDb.txt"),
    params:
        url=config["bigDataUrl"].rstrip("/"),
        normalisation=config["normalisation"],
        peak_caller=config["peak_caller"],
    run:
        with open(str(output), "w") as nfile:
            for idx, (bw, bb) in enumerate(zip(input.bigwigs, input.peaks)):
                name = os.path.basename(bw)[:-len(".bw")]
                colour = track_colours[idx % len(track_colours)]
                tracks = [(name, os.path.basename(bw), "bigWig", "%s (%s bigWig)" % (name, params.normalisation), ["autoScale on"])]
                if os.path.getsize(bb) > 0:  # empty file = no peaks
                    tracks.append((name+"_peaks", os.path.basename(bb), "bigBed 3", "%s peaks (%s)" % (name, params.peak_caller), []))
                for priority, (track, file, track_type, long_label, extra) in enumerate(tracks, start=2*idx+1):
                    nfile.write("track %s\n" % track)
                    nfile.write("bigDataUrl %s/%s\n" % (params.url, file))
                    nfile.write("shortLabel %s\n" % track)
                    nfile.write("longLabel %s\n" % long_label)
                    nfile.write("type %s\n" % track_type)
                    nfile.write("color %s\n" % colour)
                    nfile.write("visibility full\n")
                    for line in extra:
                        nfile.write(line+"\n")
                    nfile.write("priority %d\n\n" % priority)


if public_folder:

    rule public_tracks:
        # Copy the bigWig and the peaks bigBed to the public folder (public_output_dir/tag_public_output_dir), for UCSC.
        input:
            bw=os.path.join(config["analysis_name"]+os.sep+config["bam_coverage"], "{sample_merged}_%s.bw"%genomeV),
            bb=peaks_bigbed,
        output:
            bw=os.path.join(public_folder, "{sample_merged}_%s.bw"%genomeV),
            bb=os.path.join(public_folder, "{sample_merged}_%s_peaks.bb"%genomeV),
        shell:
            "cp {input.bw} {output.bw} && cp {input.bb} {output.bb}"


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
                hub.write("hub %s\nshortLabel %s\nlongLabel %s (CATCH-UP, %s)\nuseOneFile on\nemail %s\n\ngenome %s\n\n"
                          % (params.name, params.name[:17], params.analysis, genomeV, params.email, genomeV))
                hub.write(open(input[0]).read())
            with open(output.url, "w") as url:
                url.write("%s/hub.txt\n" % params.url)
