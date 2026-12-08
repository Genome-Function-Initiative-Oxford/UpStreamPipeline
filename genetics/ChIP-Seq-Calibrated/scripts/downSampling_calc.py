#!/usr/bin/env python

#---------------------------------------------------------------------------
# CALIBRATED ChIP-seq ANALYSIS: DownSampling Calculations
# Emily Georgiades, Simone G Riva
#---------------------------------------------------------------------------
# Downsampling factor of each ChIP sample (Fursova et al., Mol Cell 2019; see README):
#   with input:    factor = alpha * 1/N(spike-in in ChIP) * N(spike-in in input)/N(target in input)
#   without input: factor = alpha * 1/N(spike-in in ChIP)
# alpha scales all factors so that the largest one is 0.9999. Each input is downsampled with the factor of
# its ChIP sample (an input shared by several ChIP samples gets one row, i.e. one downsampled copy, per ChIP sample).
#
# Usage:
#   downSampling_calc.py --counts <sample>_readCounts.txt ... --chip <ChIP> ... [--input <ChIP> <input> <track name> ...] --output table.txt
# Each read-count file has one line: "<sample> <total reads> <target-genome reads> <spike-in reads>".
# Called by the rule downsampling_factor (rules/01_upstream.smk). The output table has one row per downsampled
# track: SAMPLE (track name), SOURCE (sample whose BAM is downsampled), TYPEOF (ChIP or input), CHIP, the read
# counts and ratios, DOWNSAMPLE_FACTOR (used by the rule downsampling) and READS_POST_DOWNSAMPLE (target genome).

import argparse

import pandas as pd

parser = argparse.ArgumentParser(description="Spike-in downsampling factors for calibrated ChIP-seq")
parser.add_argument("--counts", nargs="+", required=True, help="read-count files (one per sample)")
parser.add_argument("--chip", action="append", required=True, help="ChIP sample (repeat for each sample)")
parser.add_argument("--input", nargs=3, action="append", default=[], metavar=("CHIP", "INPUT", "TRACK"),
                    help="input of a ChIP sample and the name of its downsampled copy (repeat for each ChIP sample)")
parser.add_argument("--output", required=True, help="output table (tab-separated)")
args = parser.parse_args()

counts = pd.concat([pd.read_csv(f, sep=" ", header=None, names=["SOURCE", "TOTAL_READS", "GENOME_READS", "SPIKEIN_READS"])
                    for f in args.counts]).set_index("SOURCE")
# Fraction of the reads in each genome, and spike-in/target ratio (used for the inputs).
counts["RATIO_GENOME_UNIQ"]    = counts["GENOME_READS"]/counts["TOTAL_READS"]
counts["RATIO_SPIKEIN_UNIQ"]   = counts["SPIKEIN_READS"]/counts["TOTAL_READS"]
counts["RATIO_SPIKEINvGENOME"] = counts["SPIKEIN_READS"]/counts["GENOME_READS"]

# ChIP samples: 1/N(spike-in in ChIP), scaled to the smallest spike-in count.
chip = counts.loc[args.chip].copy()
chip["SPIKEIN_NORM"] = chip["SPIKEIN_READS"].min()/chip["SPIKEIN_READS"]
inputs = {c: (i, track) for c, i, track in args.input}
if inputs:
    # N(spike-in in input)/N(target in input) of the input of each ChIP sample.
    chip["INPUT_RATIO"] = [counts.loc[inputs[c][0], "RATIO_SPIKEINvGENOME"] for c in chip.index]
    chip["DOWNSAMPLE_FRACTION"] = chip["INPUT_RATIO"]*chip["SPIKEIN_NORM"]
    chip["DOWNSAMPLE_FACTOR"] = chip["DOWNSAMPLE_FRACTION"]/chip["DOWNSAMPLE_FRACTION"].max()*0.9999
else:
    chip["DOWNSAMPLE_FACTOR"] = chip["SPIKEIN_NORM"]/chip["SPIKEIN_NORM"].max()*0.9999

# One row per downsampled track: each ChIP sample, then each input copy with the factor of its ChIP sample.
rows = []
for c in chip.index:
    rows.append(dict(SAMPLE=c, SOURCE=c, TYPEOF="ChIP", CHIP=c, **chip.loc[c].to_dict()))
for c in chip.index:
    if c in inputs:
        i, track = inputs[c]
        row = dict(SAMPLE=track, SOURCE=i, TYPEOF="input", CHIP=c, **counts.loc[i].to_dict())
        for col in ["SPIKEIN_NORM", "INPUT_RATIO", "DOWNSAMPLE_FRACTION", "DOWNSAMPLE_FACTOR"]:
            row[col] = chip.loc[c, col]
        rows.append(row)
table = pd.DataFrame(rows)
table[["TOTAL_READS", "GENOME_READS", "SPIKEIN_READS"]] = table[["TOTAL_READS", "GENOME_READS", "SPIKEIN_READS"]].astype(int)
table["READS_POST_DOWNSAMPLE"] = (table["GENOME_READS"]*table["DOWNSAMPLE_FACTOR"]).astype(int)
table.to_csv(args.output, sep="\t", index=False)
