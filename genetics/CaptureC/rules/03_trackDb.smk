# UCSC tracks: for each capture point, a composite track with the windowed bigWig of each sample. If public_output_dir
# is set, the bigWigs are copied to the public folder together with a UCSC track hub (hub.txt).

# Windowed bigWig of a sample for a capture point (written by CCanalyser, not a declared output of the rule).
def windowed_bigwig(capture, sample):
    return os.path.join(ANALYSER, capture, "%s_CC3_%s_win.bw" % (sample, capture))


rule trackDb:
    # One composite track per capture point (hidden, in the order of the oligo file) with the windowed bigWig of each
    # sample, read from bigDataUrl (the URL of the public folder). Track names keep only letters, digits and "_";
    # short labels are cut to 17 characters (UCSC limit).
    input:
        expand(os.path.join(ANALYSER, "{sample}", "{sample}_report_CC3.txt"), sample=samples),
    output:
        os.path.join(TRACK, "trackDb.txt"),
    params:
        url=config["bigDataUrl"].rstrip("/"),
        genome=GENOME,
    run:
        with open(str(output), "w") as nfile:
            for priority, capture in enumerate(oligo_names, start=1):
                track = re.sub(r"[^A-Za-z0-9_]", "_", capture)
                nfile.write("track %s\ncompositeTrack on\nshortLabel %s\nlongLabel %s capture point (NG Capture-C, %s, "
                            "reporters in 2 kb windows)\ntype bigWig\nautoScale on\nvisibility hide\npriority %d\n\n"
                            % (track, capture[:17], capture, params.genome, priority))
                for sample in samples:
                    nfile.write("    track %s_%s\n    parent %s on\n    bigDataUrl %s/%s\n    shortLabel %s\n"
                                "    longLabel %s, %s capture point\n    type bigWig\n\n"
                                % (track, re.sub(r"[^A-Za-z0-9_]", "_", sample), track, params.url,
                                   os.path.basename(windowed_bigwig(capture, sample)), sample[:17], sample, capture))


if public_folder:

    rule public_bigwig:
        # Copy the windowed bigWigs of a sample to the public folder (public_output_dir/tag_public_output_dir), for
        # UCSC; the output lists the copied files.
        input:
            os.path.join(ANALYSER, "{sample}", "{sample}_report_CC3.txt"),
        output:
            os.path.join(TRACK, "public", "{sample}.txt"),
        params:
            files=lambda wildcards: [windowed_bigwig(capture, wildcards.sample) for capture in oligo_names],
            folder=public_folder,
        shell:
            "mkdir -p {params.folder} && cp {params.files} {params.folder}/ && ls {params.files} > {output}"


    rule public_hub:
        # UCSC track hub in a single file (useOneFile): hub settings, genome, then the tracks of trackDb.txt.
        # Paste the URL in hub_url.txt in UCSC (My Data > Track Hubs > Connected Hubs).
        input:
            trackdb=os.path.join(TRACK, "trackDb.txt"),
            copied=expand(os.path.join(TRACK, "public", "{sample}.txt"), sample=samples),
        output:
            hub=os.path.join(public_folder, "hub.txt"),
            url=os.path.join(TRACK, "hub_url.txt"),
        params:
            name=re.sub(r"[^A-Za-z0-9_]", "_", config["tag_public_output_dir"]),
            analysis=ANALYSIS,
            email=config["hub_email"],
            url=config["bigDataUrl"].rstrip("/"),
        run:
            with open(output.hub, "w") as hub:
                hub.write("hub %s\nshortLabel %s\nlongLabel %s (NG Capture-C, %s)\nuseOneFile on\nemail %s\n\ngenome %s\n\n"
                          % (params.name, params.name[:17], params.analysis, GENOME, params.email, GENOME))
                hub.write(open(input.trackdb).read())
            with open(output.url, "w") as url:
                url.write("%s/hub.txt\n" % params.url)
