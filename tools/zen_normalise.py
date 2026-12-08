#!/usr/bin/env python
"""ZEN-normalise one bigWig (Zone Equalisation Normalisation).

Usage:
    zen_normalise.py --bigwig raw.bw --output normalised.bw --workdir zen_work/ [--blacklist bl.bed] [--cores N]

The input bigWig should be unnormalised coverage (e.g., bamCoverage -bs 1 without --normalizeUsing).
ZEN detects the zones of signal of the track, scales the track on them and writes <name>_ZEN.bw inside
--workdir (together with its temporary files); that bigWig is then moved to --output.
Settings follow the ZEN runs used in the group (Laplace distribution, median fit, zone probability 0.995).
The ZEN code is in tools/ZEN_norm (from https://github.com/Genome-Function-Initiative-Oxford/Zone-Equalisation-Normalisation).
"""

import argparse
import glob
import os
import shutil
import sys

# tools/ is on the import path, so ZEN_norm is imported from this folder (it is not installed in the environment).
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from ZEN_norm.zone_norm import ZoneNorm


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--bigwig", required=True, help="unnormalised bigWig")
    parser.add_argument("--output", required=True, help="path of the ZEN-normalised bigWig")
    parser.add_argument("--workdir", required=True, help="folder for ZEN results and temporary files")
    parser.add_argument("--blacklist", default="", help="BED file of blacklisted regions (optional)")
    parser.add_argument("--cores", type=int, default=1)
    args = parser.parse_args()

    zen = ZoneNorm(bigwig_paths=[args.bigwig],
                   blacklist=args.blacklist,
                   norm_method="ZEN",
                   zone_distribution="laplace",
                   zone_param_type="median_fit",
                   zone_probability=0.995,
                   n_cores=args.cores,
                   analysis_name=args.workdir,
                   verbose=1)

    # Smooth the signal, fit the distributions and predict the signal zones, one chromosome at a time.
    for chrom in zen.chromosomes:
        zen.convolveSignals(chromosomes=[chrom], replace_existing=False)
    for chrom in zen.chromosomes:
        zen.testDistributions(chromosomes=[chrom], replace_existing=False)
    for chrom in zen.chromosomes:
        zen.predictSignalZones(chromosomes=[chrom], replace_existing=False)

    # Normalise and write the bigWig.
    zen.normaliseSignal(replace_existing=False)
    zen.createNormalisedBigWigs()

    # ZEN writes the bigWig in a subfolder of --workdir: find it and move it to --output.
    normalised = glob.glob(os.path.join(args.workdir, "**", "*_ZEN.bw"), recursive=True)
    if len(normalised) != 1:
        sys.exit("Expected one *_ZEN.bw in %s, found %d" % (args.workdir, len(normalised)))
    shutil.move(normalised[0], args.output)


if __name__ == "__main__":
    main()
