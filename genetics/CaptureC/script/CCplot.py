#!/usr/bin/env python
"""Plot the interactions of one NG Capture-C capture point across conditions, with the PyDESeq2 comparison of the
conditions along the region.

Usage:
    CCplot.py <capture> <conditions> <oligos> <CCanalyser folder> <status file> <plot folder>
              [--window 900] [--zoom-out 1] [--zoom-in 10] [--min-fragments 1000] [--cpus 1]

Inputs:
  <conditions>   prefix_sample.txt: one line per condition, "<sample name pattern>\t<condition>"; the pattern
                 matches the samples of the condition (e.g., "hESC_rep*\thESC").
  <oligos>       capture oligos (9 columns, from prepare_oligos.py).
  <CCanalyser folder>/<capture>/<sample>_CC3_<capture>.gff: reporter counts of each sample (CCanalyser).
Outputs:
  <plot folder>/<capture>_zoomOut.pdf and <capture>_zoomIn.pdf (two zoom levels), and <status file>: one line,
  "<capture>\tplotted" or the reason the capture point was not plotted.

Steps, for each condition:
  1. counts of each restriction fragment (on the capture chromosome) spread over its bases, one column per replicate;
  2. the capture region (bases where a replicate reaches its largest step in counts) and 3 windows each side of it
     are removed, giving the region downstream (left) and upstream (right) of the capture point;
  3. each replicate is scaled so that its largest side (left or right total) equals the largest of all replicates;
  4. mean and standard deviation of the replicates on each base, then averaged in windows of --window bp.
The plot limits are where the windowed signal still varies (variance between consecutive windows above --zoom-out
or --zoom-in). Top: mean +/- standard deviation of each condition (Gaussian smoothing); bottom: 1 - adjusted p-value
of PyDESeq2 for each pair of conditions on each window.
"""

import argparse
import glob
import os
import traceback
import warnings
from itertools import combinations

warnings.filterwarnings("ignore")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats
from scipy.ndimage import gaussian_filter1d

COLORS = ['#D31D16', '#F08C11', '#92D050', '#404040', '#A1A1A1', '#9B30FF', '#0000EE', '#B9D3EE', '#00EEEE']
FIGSIZE = (25, 5)
SIGMA = 5  # Gaussian smoothing of the plotted signal


def read_gff(path, chrom):
    # reporter counts per fragment (columns 3 start, 4 end, 5 count) on the capture chromosome
    try:
        gff = pd.read_csv(path, sep="\t", header=None)
    except pd.errors.EmptyDataError:
        return pd.DataFrame(columns=range(9))
    return gff[gff[0] == chrom]


def per_base(gff):
    # count of each fragment on each of its bases (start to end - 1), indexed by "chr:position"
    gff = gff.sort_values(by=[3, 4]).reset_index(drop=True)
    lengths = (gff[4] - gff[3]).values
    positions = np.concatenate([np.arange(s, s + n) for s, n in zip(gff[3].values, lengths)])
    counts = np.repeat(gff[5].values, lengths)
    return pd.Series(counts, index=gff[0].iloc[0] + ":" + pd.Index(positions).astype(str))


def condition_sides(gffs, window):
    # bases left and right of the capture region of one condition (one column per replicate)
    data = pd.concat([per_base(g) for g in gffs], axis=1)
    data.fillna(0, inplace=True)
    data.columns = ["rep%d" % i for i in range(len(gffs))]
    data["pos"] = data.index.str.split(":").str[-1].astype(int)
    data.sort_values(by=["pos"], inplace=True, ascending=True)
    reps = ["rep%d" % i for i in range(len(gffs))]
    # capture region: bases where a replicate is at least its largest increase between consecutive bases
    capture = np.zeros(len(data), dtype=bool)
    for rep in reps:
        steps = np.array([0] + np.diff(data[rep]).tolist())
        capture |= (data[rep] >= steps.max()).values
    start_exclusion = data["pos"][capture].min()
    end_exclusion = data["pos"][capture].max()
    left = data[data["pos"] < start_exclusion][:-(window * 3)]
    right = data[data["pos"] > end_exclusion][(window * 3):]
    return left[["pos"] + reps].copy(), right[["pos"] + reps].copy()


def windowed(side, window):
    # mean of every column in windows of `window` bp ("pos" becomes the mean position of the window)
    side = side.groupby(side["pos"] // window).mean()
    side.index.name = None
    return side


def margins(left, right, window, threshold):
    # plot limits of one condition. The variation of a window is the variance of its mean and of its step from the
    # previous window. Left: as many windows next to the capture as there are windows above the threshold;
    # right: all but as many far windows as there are windows below the threshold.
    left_w = windowed(left, window)
    variation = np.var([np.array([0] + np.diff(left_w["mean"]).tolist()), left_w["mean"]], axis=0)
    left_w = left_w[len(variation) - len(variation[variation > threshold]):]
    right_w = windowed(right, window)
    variation = np.var([np.array([0] + np.diff(right_w["mean"]).tolist()), right_w["mean"]], axis=0)
    right_w = right_w[:len(variation) - len(variation[variation < threshold])]
    return left_w["pos"].min(), right_w["pos"].max()


def deseq(sides, conditions, cpus):
    # PyDESeq2 of each pair of conditions on each window (rows: replicates, columns: window positions)
    counts = []
    # The windowed (scaled, averaged) values are rounded down to integers for PyDESeq2; windows are matched across
    # conditions by their mean position (missing ones are 0).
    for name in conditions:
        side = sides[name]
        reps = [c for c in side.columns if c.startswith("rep")]
        table = side[["pos"] + reps].set_index("pos", drop=True)
        table.index.name = None
        table.columns = [name] * len(reps)
        counts.append(table)
    counts = pd.concat(counts, axis=1)
    counts.fillna(0.0, inplace=True)
    counts = counts.T
    metadata = pd.DataFrame(counts.index, index=counts.index, columns=["condition"])
    inference = DefaultInference(n_cpus=cpus)
    dds = DeseqDataSet(counts=counts.astype(int), metadata=metadata, design_factors="condition",
                       refit_cooks=True, inference=inference)
    dds.deseq2()
    results = {}
    for first, second in combinations(conditions, 2):
        stats = DeseqStats(dds, inference=inference, contrast=["condition", str(first), str(second)])
        stats.run_wald_test()
        p_values = stats.p_values
        stats._p_value_adjustment()
        table = pd.DataFrame([p_values, stats.padj], index=["p_values", "padj"]).T
        table.fillna(1.0, inplace=True)
        table.index = table.index.astype(float)
        results["%s vs %s" % (first, second)] = table.sort_index(ascending=True)
    return results


def zoom_data(left, right, conditions, window, threshold, cpus):
    # windowed signal of each condition within the zoom limits (the narrowest limits of all conditions), and the
    # PyDESeq2 comparisons
    limits = [margins(left[name], right[name], window, threshold) for name in conditions]
    left_margin = int(max(m[0] for m in limits))
    right_margin = int(min(m[1] for m in limits))
    left_plot, right_plot = {}, {}
    for name in conditions:
        side = windowed(left[name], window)
        side = side[side["pos"] > left_margin]
        side["mean+var"] = side["mean"] + side["var"]
        side["mean-var"] = side["mean"] - side["var"]
        left_plot[name] = side
        side = windowed(right[name], window)
        side = side[side["pos"] < right_margin]
        side["mean+var"] = side["mean"] + side["var"]
        side["mean-var"] = side["mean"] - side["var"]
        right_plot[name] = side
    data = {"left_margin": left_margin, "right_margin": right_margin, "left": left_plot, "right": right_plot,
            "deseq_left": {}, "deseq_right": {}, "deseq_error": None}
    try:
        data["deseq_left"] = deseq(left_plot, conditions, cpus)
        data["deseq_right"] = deseq(right_plot, conditions, cpus)
    except Exception as error:  # e.g., the dispersion trend cannot be fitted: plot the signal without the comparison
        traceback.print_exc()
        data["deseq_left"], data["deseq_right"] = {}, {}
        data["deseq_error"] = "%s: %s" % (type(error).__name__, str(error).split(".")[0])
    return data


def draw(data, conditions, left_exclusion, right_exclusion, output):
    # one PDF: 2 rows (signal, PyDESeq2) x 3 columns (left side, capture region gap, right side), widths in bp
    left_margin, right_margin = data["left_margin"], data["right_margin"]
    left_end = np.min([data["left"][name]["pos"].values[-1] for name in conditions])
    right_start = np.max([data["right"][name]["pos"].values[0] for name in conditions])
    width = right_margin - left_margin
    ratios = [(left_end - left_margin) / width, (right_start - left_end) / width, (right_margin - right_start) / width]
    f, axs = plt.subplots(2, 3, sharey="row", sharex="col", figsize=FIGSIZE, width_ratios=ratios,
                          height_ratios=[0.75, 0.25])

    # top: mean +/- standard deviation of each condition
    for color, name in enumerate(conditions):
        for ax, side, label in ((axs[0, 0], data["left"][name], None), (axs[0, 2], data["right"][name], name)):
            y = gaussian_filter1d(side["mean"].values, sigma=SIGMA)
            sns.lineplot(side, x=side["pos"].values, y=y, ax=ax, sort=False, alpha=0.7, color=COLORS[color], label=label)
            if np.count_nonzero(side["var"].values.astype(np.float64)) != 0:
                ax.fill_between(side["pos"].values,
                                gaussian_filter1d(side["mean-var"].values.astype(np.float64), sigma=SIGMA),
                                gaussian_filter1d(side["mean+var"].values.astype(np.float64), sigma=SIGMA),
                                color=COLORS[color], alpha=.15)
    name = conditions[-1]
    axs[0, 1].axvline(x=np.mean([data["left"][name]["pos"].values[-1], data["right"][name]["pos"].values[0]]),
                      color="black", linewidth=2, alpha=0.9)
    top = max(max(data["left"][n]["mean"].max(), data["right"][n]["mean"].max()) for n in conditions)
    for ax in axs[0]:
        ax.set_ylim(0, top)
    axs[0, 2].legend(loc="upper right")

    # bottom: 1 - adjusted p-value of each comparison
    for color, comparison in enumerate(data["deseq_left"]):
        table = data["deseq_left"][comparison]
        sns.lineplot(table, x=table.index.values, y=1 - table["padj"].values, ax=axs[1, 0], sort=False, alpha=0.7,
                     color=sns.color_palette("Paired")[color])
    for color, comparison in enumerate(data["deseq_right"]):
        table = data["deseq_right"][comparison]
        sns.lineplot(table, x=table.index.values, y=1 - table["padj"].values, ax=axs[1, 2], sort=False, alpha=0.7,
                     color=sns.color_palette("Paired")[color], label=comparison)
    if data["deseq_left"] and data["deseq_right"]:
        axs[1, 1].axvline(x=np.mean([data["deseq_left"][comparison].index.values[-1],
                                     data["deseq_right"][comparison].index.values[0]]),
                          color="black", linewidth=2, alpha=0.9)
        axs[1, 2].legend(loc="upper right")
    axs[1, 0].set_ylabel("pyDESeq2")
    axs[1, 0].tick_params(labelleft=False, left=False)
    for ax in axs[1]:
        ax.set_ylim(0.9, 1)

    # frames, capture region (thick line) and limits
    for row in (0, 1):
        axs[row, 0].spines[["right", "top"]].set_visible(False)
        axs[row, 1].spines[["left", "top", "bottom", "right"]].set_visible(False)
        axs[row, 1].tick_params(left=False, right=False, labelleft=False, labelbottom=False, bottom=False)
        axs[row, 2].spines[["left", "right", "top"]].set_visible(False)
        axs[row, 2].tick_params(left=False)
        axs[row, 0].axvline(x=left_exclusion, color="black", linewidth=8, alpha=0.6)
        axs[row, 2].axvline(x=right_exclusion, color="black", linewidth=8, alpha=0.6)
        axs[row, 0].set_xlim(left_margin, left_exclusion)
        axs[row, 2].set_xlim(right_exclusion, right_margin)
        axs[row, 0].ticklabel_format(useOffset=False, style="plain")
        axs[row, 2].ticklabel_format(useOffset=False, style="plain")
    axs[0, 0].tick_params(bottom=False, labelbottom=False)
    axs[0, 2].tick_params(bottom=False, labelbottom=False)
    f.tight_layout(pad=0.0)
    plt.subplots_adjust(wspace=0)
    f.savefig(output)
    plt.close()


def analyse(args):
    """Returns the reason the capture point is not plotted, or the data of both zoom levels."""
    oligo = pd.read_csv(args.oligos, sep="\t", header=None, dtype={1: str})
    oligo = oligo[oligo[0] == args.capture]
    chrom = "chr%s" % oligo[1].values[0]

    # samples of each condition (pattern of prefix_sample.txt matching <sample>_CC3_<capture>.gff)
    conditions, files = [], {}
    for line in open(args.conditions):
        if not line.strip():
            continue
        pattern, name = line.rstrip("\n").split("\t")[:2]
        if name not in conditions:
            conditions.append(name)
        # a condition may have several lines (patterns): their files are pooled
        files[name] = sorted(set(files.get(name, [])) |
                             set(glob.glob(os.path.join(args.folder, args.capture, "%s_CC3_%s.gff" % (pattern, args.capture)))))
    missing = [name for name in conditions if not files[name]]
    if missing:
        return "not plotted: no sample of %s (check the patterns in %s)" % (", ".join(missing), os.path.basename(args.conditions))
    gffs = {name: [read_gff(f, chrom) for f in files[name]] for name in conditions}
    # fewest reporter fragments (on the capture chromosome) in any sample
    fewest = min(min(len(g) for g in gffs[name]) for name in conditions)
    if fewest < args.min_fragments:
        return "not plotted: not enough fragments (%d in the sample with fewest, minimum %d)" % (fewest, args.min_fragments)
    if len(conditions) < 2:
        return "not plotted: at least two conditions are needed for the comparison"

    left, right = {}, {}
    for name in conditions:
        left[name], right[name] = condition_sides(gffs[name], args.window)
        if len(left[name]) == 0 or len(right[name]) == 0:
            return "not plotted: no signal left or right of the capture region in %s (no clear capture peak)" % name

    # each replicate scaled so that its largest side equals the largest side of all replicates
    totals = {(name, rep): max(left[name][rep].sum(), right[name][rep].sum())
              for name in conditions for rep in left[name].columns if rep.startswith("rep")}
    largest = max(totals.values())
    for (name, rep), total in totals.items():
        left[name][rep] = left[name][rep] / (total / largest)
        right[name][rep] = right[name][rep] / (total / largest)
    for name in conditions:
        for side in (left[name], right[name]):
            reps = [c for c in side.columns if c.startswith("rep")]
            side["mean"] = side[reps].mean(axis=1).tolist()
            # "var" holds the standard deviation (population) of the replicates, plotted as mean +/- var
            side["var"] = side[reps].std(axis=1, ddof=0).tolist()

    left_exclusion = min(left[name]["pos"].max() for name in conditions)
    right_exclusion = max(right[name]["pos"].min() for name in conditions)
    zooms = {suffix: zoom_data(left, right, conditions, args.window, threshold, args.cpus)
             for suffix, threshold in (("zoomOut", args.zoom_out), ("zoomIn", args.zoom_in))}
    return {"conditions": conditions, "left_exclusion": left_exclusion, "right_exclusion": right_exclusion,
            "zooms": zooms}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("capture")
    parser.add_argument("conditions")
    parser.add_argument("oligos")
    parser.add_argument("folder", help="CCanalyser folder")
    parser.add_argument("status")
    parser.add_argument("plots", help="plot folder")
    parser.add_argument("--window", type=int, default=900)
    parser.add_argument("--zoom-out", type=float, default=1)
    parser.add_argument("--zoom-in", type=float, default=10)
    parser.add_argument("--min-fragments", type=int, default=1000)
    parser.add_argument("--cpus", type=int, default=1)
    args = parser.parse_args()

    # The status file is always written (the rule does not fail), so one capture point cannot stop the pipeline.
    try:
        result = analyse(args)
        if isinstance(result, str):
            message = result
        else:
            for suffix, data in result["zooms"].items():
                draw(data, result["conditions"], result["left_exclusion"], result["right_exclusion"],
                     os.path.join(args.plots, "%s_%s.pdf" % (args.capture, suffix)))
            errors = sorted(set(d["deseq_error"] for d in result["zooms"].values() if d["deseq_error"]))
            message = "plotted" if not errors else "plotted without the PyDESeq2 comparison (%s)" % "; ".join(errors)
    except Exception as error:
        traceback.print_exc()
        message = "not plotted: error (%s: %s), see the log" % (type(error).__name__, error)
    with open(args.status, "w") as out:
        out.write("%s\t%s\n" % (args.capture, message))


if __name__ == "__main__":
    main()
