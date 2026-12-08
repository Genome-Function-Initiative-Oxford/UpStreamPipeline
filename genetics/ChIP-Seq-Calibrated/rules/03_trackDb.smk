# UCSC visualisation: peaks_bigbed, trackDb and, if public_output_dir is set, public_bigwigs, public_peaks and public_hub.
#
# UCSC tracks (target genome only: the spike-in bigWigs are on another assembly). For each ChIP sample, in the order of
# fastqfile_home_dir.txt: its bigWig, its peaks (bigBed) and the bigWig of its input, all with the same colour
# (assigned automatically) and visibility full.

peaks_bigbed = os.path.join(config["analysis_name"]+os.sep+config["peaks"], "{sample}_%s_peaks.bb"%genome)

# Tableau 10 palette, cycled over the ChIP samples.
track_colours = ["31,119,180", "255,127,14", "44,160,44", "214,39,40", "148,103,189",
                 "140,86,75", "227,119,194", "127,127,127", "188,189,34", "23,190,207"]

# Target-genome bigWig of a track (ChIP sample or input copy).
def target_bigwig(track):
    return bigwig.format(track=track, g=genome)


rule peaks_bigbed:
    # Peaks (MACS3 narrowPeak or LanceOtron bed) -> bigBed (chr, start, end) for UCSC.
    # Chromosome sizes are taken from the BAM index. A sample without peaks gets an empty file.
    input:
        peaks=peak_file,
        bam=downsampled_bam.replace("{track}", "{sample}").replace("{g}", genome),
        bai=downsampled_bam.replace("{track}", "{sample}").replace("{g}", genome)+".bai",
    output:
        peaks_bigbed,
    log:
        os.path.join(config["analysis_name"]+os.sep+config["peaks_log"], "{sample}_%s_bigbed.txt"%genome),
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
                echo "No peaks for {wildcards.sample}: empty file, peaks track not added to trackDb.txt" > {log}
            fi
            rm {output}.bed {output}.chrom.sizes
        """


rule trackDb:
    # trackDb.txt: one stanza per track, pointing to <bigDataUrl>/<file>. The peaks track is left out when the
    # bigBed is empty (no peaks).
    input:
        bigwigs=[target_bigwig(t) for t in tracks],
        peaks=expand(peaks_bigbed, sample=chip_samples),
    output:
        os.path.join(config["analysis_name"]+os.sep+config["track"], "trackDb.txt"),
    params:
        url=config["bigDataUrl"].rstrip("/"),
        normalisation="spike-in calibrated" if config["normalisation"] == "None" else "spike-in calibrated, RPKM",
        peak_caller=config["peak_caller"],
    run:
        priority = 0
        with open(str(output), "w") as nfile:
            for idx, (chip, bb) in enumerate(zip(chip_samples, input.peaks)):
                colour = track_colours[idx % len(track_colours)]
                bw = os.path.basename(target_bigwig(chip))
                tracks_of_chip = [(chip, bw, "bigWig", "%s ChIP (%s bigWig)" % (chip, params.normalisation), ["autoScale on"])]
                if os.path.getsize(bb) > 0:  # empty file = no peaks
                    tracks_of_chip.append((chip+"_peaks", os.path.basename(bb), "bigBed 3", "%s peaks (%s)" % (chip, params.peak_caller), []))
                if chip in chip_input:
                    inp = input_track[chip]
                    tracks_of_chip.append((inp, os.path.basename(target_bigwig(inp)), "bigWig", "%s input of %s (%s bigWig)" % (inp, chip, params.normalisation), ["autoScale on"]))
                for track, file, track_type, long_label, extra in tracks_of_chip:
                    priority += 1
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

    rule public_bigwigs:
        # Copy the target-genome bigWigs to the public folder (public_output_dir/tag_public_output_dir), for UCSC.
        input:
            bigwig.replace("{g}", genome),
        output:
            os.path.join(public_folder, os.path.basename(bigwig).replace("{g}", genome)),
        shell:
            "cp {input} {output}"

    rule public_peaks:
        # Copy the peaks bigBed of each ChIP sample to the public folder.
        input:
            peaks_bigbed,
        output:
            os.path.join(public_folder, os.path.basename(peaks_bigbed)),
        shell:
            "cp {input} {output}"


    rule public_hub:
        # UCSC track hub in a single file (useOneFile): hub settings, target genome, then the tracks of trackDb.txt.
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
                hub.write("hub %s\nshortLabel %s\nlongLabel %s (ChIP-Seq-Calibrated, %s)\nuseOneFile on\nemail %s\n\ngenome %s\n\n"
                          % (params.name, params.name[:17], params.analysis, genome, params.email, genome))
                hub.write(open(input[0]).read())
            with open(output.url, "w") as url:
                url.write("%s/hub.txt\n" % params.url)
