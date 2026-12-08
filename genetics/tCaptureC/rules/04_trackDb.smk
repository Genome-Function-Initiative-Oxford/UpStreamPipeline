# UCSC tracks: one Hi-C track (.hic) per sample, in sample order. If public_output_dir is set, the .hic files are
# copied to the public folder together with a UCSC track hub (hub.txt).

rule trackDb:
    # One "type hic" track per sample; bigDataUrl points to the .hic file under the bigDataUrl of the config.
    input:
        expand(os.path.join(JUICER, "{sample}.hic"), sample=sample_names),
    output:
        os.path.join(TRACK, "trackDb.txt"),
    params:
        url=config["bigDataUrl"].rstrip("/"),
        genome=GENOME,
    run:
        with open(str(output), "w") as nfile:
            for priority, hic in enumerate(input, start=1):
                name = os.path.basename(hic)[:-len(".hic")]
                nfile.write("track %s_hic\n" % name)
                nfile.write("bigDataUrl %s/%s\n" % (params.url, os.path.basename(hic)))
                nfile.write("shortLabel %s\n" % name)
                nfile.write("longLabel %s (Tiled-C, %s)\n" % (name, params.genome))
                nfile.write("type hic\n")
                nfile.write("visibility full\n")
                nfile.write("priority %d\n\n" % priority)


if public_folder:

    rule public_hic:
        # Copy the .hic files to the public folder (public_output_dir/tag_public_output_dir), for UCSC.
        input:
            os.path.join(JUICER, "{sample}.hic"),
        output:
            os.path.join(public_folder, "{sample}.hic"),
        shell:
            "cp {input} {output}"


    rule public_hub:
        # UCSC track hub in a single file (useOneFile): hub settings, genome, then the tracks of trackDb.txt.
        # Paste the URL in hub_url.txt in UCSC (My Data > Track Hubs > Connected Hubs).
        input:
            os.path.join(TRACK, "trackDb.txt"),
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
                hub.write("hub %s\nshortLabel %s\nlongLabel %s (tCaptureC, %s)\nuseOneFile on\nemail %s\n\ngenome %s\n\n"
                          % (params.name, params.name[:17], params.analysis, GENOME, params.email, GENOME))
                hub.write(open(input[0]).read())
            with open(output.url, "w") as url:
                url.write("%s/hub.txt\n" % params.url)
