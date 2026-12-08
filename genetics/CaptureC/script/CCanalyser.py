#!/usr/bin/env python
"""Capture-C analysis of a BAM file (Python port of CCanalyser.pl, CC3 version, by J. Davies and J. Telenius,
adjusted by S. G. Riva).

Usage:
    CCanalyser.py -f <sample>.bam -r <fragments.txt> -o <oligos.txt> -s <sample> [-outf <folder>]
                  [-w 2000] [-i 200] [-dump] [-snp] [-limit N] [-stringent]

Inputs:
  -f  BAM (or SAM) file of the in silico digested reads (capture_digester), aligned with bowtie keeping the read order
      (sub-reads named <read>:PE<1/2>:<n>), sorted by read name (sub-reads of each read together).
  -r  restriction fragments of the genome (genome_digester), lines "<chr>:<start>-<end>".
  -o  capture oligos, tab-separated: name, chr, start, end, exclusion chr, exclusion start, exclusion end,
      SNP position, SNP base (chromosomes without "chr").
Outputs (in -outf, default the current folder), with <name> = input file name without .bam/.sam:
  <sample>/: <name>_report_CC3.txt, <name>_coordstring_CC3.txt.gz, <name>_all_capture_reads_CC3.bam,
             <name>_CC3_dump.sam (-dump), <oligos>.bed;
  <cp>/ for each capture point <cp>: <name>_CC3_<cp>.bw (reporter counts on each restriction fragment),
             <name>_CC3_<cp>_win.bw (counts in windows of -w bp every -i bp), <name>_CC3_<cp>.gff (counts per
             fragment, read by CCplot), <name>_CC3_<cp>.bam (reporter and capture reads) and
             <name>_CC3_capture_<cp>.bam (capture reads).
The bigWigs hold the values of the wig files of CCanalyser.pl; the chromosome sizes come from the BAM/SAM header.

Each read (all sub-reads of both mates) is classified: sub-reads within a capture fragment are captures, within the
proximity exclusion are excluded, the others are reporters. Reads seen before (same coordinates) are duplicates.
The reporters of non-duplicated reads with a capture are mapped to the restriction fragments and counted per capture
point. The outputs are those of CCanalyser.pl (including its sorting of positions as text), except that the last read of
the input is analysed, all the sub-reads of a read are reported (CCanalyser.pl skipped both) and, with -snp, a SNP
capture is subtracted from the proximity exclusion count of its capture point (CCanalyser.pl used a misspelt key).
"""

import argparse
import gzip
import os
import re
import subprocess
import sys
import time

import pyBigWig

VERSION = "CC3"


def num(value):
    # Perl numeric value of a string (empty or missing = 0)
    try:
        return float(value) if "." in str(value) else int(value)
    except (TypeError, ValueError):
        return 0


def perl_split_ws(line):
    # Perl split /\s++/: leading empty field kept, empty fields at the end removed
    fields = re.split(r"\s+", line)
    while fields and fields[-1] == "":
        fields.pop()
    return fields


class Counters(dict):
    # Statistics of the report: "<code> <description>" (or "<capture>\t<description>") -> count, sorted by key
    def inc(self, key, by=1):
        self[key] = self.get(key, 0) + by


def binary_search(array, start, end, counters):
    # Fragment (start, end) containing the middle of the read, using the fragments starts (sorted).
    def at(i):  # Perl array element (missing = 0)
        return array[i] if -len(array) <= i < len(array) else 0

    value = (start + end) / 2
    low, high = 0, len(array) - 1
    if value < at(low) or value > at(high):
        counters.inc("00 Binary search error - search outside range of restriction enzyme coords:")
        return None
    for _ in range(99):
        mid = int((low + high) / 2)
        if at(mid) > at(mid + 1):
            counters.inc("00 Binary search error - restriction enzyme array coordinates not in ascending order:")
            return None
        if at(mid) <= value < at(mid + 1):
            if at(mid) <= start + 2 and at(mid + 1) >= end - 2:  # whole read on the fragment (+/-2 for the site)
                return at(mid), at(mid + 1) - 1
            counters.inc("00 Binary search error - fragment overlapping multiple restriction sites:")
            return None
        if at(mid) > value:
            high = mid - 1
        elif at(mid) < value:
            low = mid + 1
        else:
            counters.inc("00 Binary search error - end of loop reached:")
    counters.inc("00 Binary search error - couldn't map read to fragments:")
    return None


class BamWriter:
    # SAM lines written to a BAM file through samtools
    def __init__(self, path):
        self.path = path
        self.proc = subprocess.Popen(["samtools", "view", "-b", "-o", path, "-"], stdin=subprocess.PIPE, text=True)

    def write(self, text):
        self.proc.stdin.write(text)

    def close(self):
        self.proc.stdin.close()
        if self.proc.wait() != 0:
            sys.exit("samtools could not write %s" % self.path)


def write_bigwig(path, chrom_sizes, intervals):
    # intervals[chr] = [(start 0-based, end, value)] sorted; chromosomes in the order of the BAM header
    bw = pyBigWig.open(path, "w")
    bw.addHeader(list(chrom_sizes.items()))
    for chrom, size in chrom_sizes.items():
        rows = [(s, min(e, size), v) for s, e, v in intervals.get(chrom, []) if s < size]
        if rows:
            bw.addEntries([chrom] * len(rows), [r[0] for r in rows], ends=[r[1] for r in rows],
                          values=[float(r[2]) for r in rows])
    bw.close()


def snp_caller(chrom, read_start, sequence, snp_chr, snp_position, snp):
    # "Y" if the sub-read has the SNP base of the oligo, the base it has instead, or "out" if it does not cover it
    if chrom != snp_chr:
        return "out"
    if read_start > snp_position or snp_position > read_start + len(sequence):
        return "out"
    base = sequence[snp_position - read_start:snp_position - read_start + 1]
    return "Y" if base == snp else base


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-f", required=True, help="input BAM (or SAM) file")
    parser.add_argument("-r", default="", help="restriction fragments file")
    parser.add_argument("-o", default="", help="capture oligos file")
    parser.add_argument("-outf", default="", help="output folder (default: current folder)")
    parser.add_argument("-s", default="CaptureC", help="sample name")
    parser.add_argument("-w", type=int, default=2000, help="window size of the windowed wig")
    parser.add_argument("-i", type=int, default=200, help="window increment of the windowed wig")
    parser.add_argument("-dump", action="store_true", help="write the non-aligned reads")
    parser.add_argument("-snp", action="store_true", help="captures must contain the SNP of the oligo file")
    parser.add_argument("-limit", type=int, default=0, help="analyse only the first N aligned reads")
    parser.add_argument("-stringent", action="store_true", help="each reporter sub-fragment counted once")
    args = parser.parse_args()

    start_time = time.localtime()
    # Files of the sample in <outf>/<sample>/, files of each capture point in <outf>/<capture point>/
    sample_folder = os.path.join(args.outf, args.s)
    os.makedirs(sample_folder, exist_ok=True)
    out = lambda name: os.path.join(sample_folder, name)

    def capture_out(capture, name):
        os.makedirs(os.path.join(args.outf, capture), exist_ok=True)
        return os.path.join(args.outf, capture, name)

    input_path, input_filename = os.path.split(args.f)
    match = re.search(r"(.*)\.(bam|sam)$", input_filename)
    if not match:
        raise SystemExit("filename does not match .bam or .sam")
    base = match.group(1)
    outputfilename = base + "_" + VERSION

    counters = Counters()
    report = open(out(base + "_report_%s.txt" % VERSION), "w")
    report.write("\n\nStatistics\n")
    dump = open(out(outputfilename + "_dump.sam"), "w") if args.dump else None
    all_sam = BamWriter(out(base + "_all_capture_reads_%s.bam" % VERSION))
    coord_out = gzip.open(out(base + "_coordstring_%s.txt.gz" % VERSION), "wt")

    # Capture oligos: 0 name, 1-3 capture chr/start/end, 4-6 exclusion chr/start/end, 7 SNP position, 8 SNP base
    oligo_file = os.path.basename(args.o)
    match = re.search(r"(.*)\.(.*)", oligo_file)
    if not match:
        raise SystemExit("Cant regex oligo filename")
    oligo_data = []
    with open(args.o) as fh, open(out(match.group(1) + ".bed"), "w") as bed:
        bed.write("track name=CaptureC_oligos description=CaptureC_oligos visibility=1 itemRgb=On\n")
        for line in fh:
            counters.inc("01a number of capture sites loaded")
            f = perl_split_ws(line.rstrip("\n"))
            oligo_data.append(f)
            g = lambda i: f[i] if i < len(f) else ""
            bed.write("chr%s\t%s\t%s\t%s\t1\t+\t%s\t%s\t133,0,122\n" % (g(1), num(g(2)) - 1, g(3), g(0), g(2), g(3)))
            bed.write("chr%s\t%s\t%s\t%s\t1\t+\t%s\t%s\t133,0,0\n" % (g(4), num(g(5)) - 1, g(6), g(0), g(5), g(6)))
    oligos = [{"name": f[0] if f else "",
               "chr": f[1] if len(f) > 1 else "", "start": num(f[2] if len(f) > 2 else ""),
               "end": num(f[3] if len(f) > 3 else ""),
               "ex_chr": f[4] if len(f) > 4 else "", "ex_start": num(f[5] if len(f) > 5 else ""),
               "ex_end": num(f[6] if len(f) > 6 else ""),
               "snp_pos": num(f[7] if len(f) > 7 else ""), "snp": f[8] if len(f) > 8 else ""}
              for f in oligo_data]

    # Restriction fragments: starts of each chromosome, sorted
    fragments = {}
    frag_re = re.compile(r"(.*):(\d+)-(\d+)")
    with open(args.r) as fh:
        for line in fh:
            match = frag_re.search(line)
            if match:
                fragments.setdefault(match.group(1), []).append(int(match.group(2)))
                counters.inc("01b Restriction enzyme fragments loaded:")
            else:
                counters.inc("01c lines from Restriction enzyme data failing to load:")
    for starts in fragments.values():
        starts.sort()

    # data[read] = {"subs": {(mate, sub-read number): sub-read}, "coords": [...], "captures": names of the capture
    # points hit, "reporters": number of reporter sub-reads}
    data = {}           # reads being analysed: data[read]
    coords_hash = {}    # coordinates of all the sub-reads of each read, to find duplicated reads
    duplicates = {}
    fraghash = {}       # fraghash[capture][chr][fragment start] = [count, fragment end]
    samhash = {}        # SAM lines of the reporter and capture sub-reads of each capture point
    cap_samhash = {}    # SAM lines of the capture sub-reads of each capture point
    sam_header = []
    chrom_sizes = {}  # from the @SQ lines of the header

    # One read (all its sub-reads): duplicate check on the sorted coordinates of its sub-reads, then, for a read with a
    # capture and at least one reporter, each reporter is mapped to its restriction fragment and counted once per read
    # for the capture point. A read with two capture points is counted under the joined names (e.g., "AB").
    def analyse(read):
        counters.inc("06a Total number of reads:")
        d = data[read]
        reporter_frags = {}
        coord_string = "_".join(sorted(d["coords"]))
        if coord_string in coords_hash:
            coords_hash[coord_string] += 1
            counters.inc("06c Duplicate reads:")
            return
        coords_hash[coord_string] = 1
        counters.inc("06b Total number of non-duplicated reads:")
        if "captures" not in d:
            return
        captures = d["captures"]
        counters.inc("07a Reported capture fragments:")
        counters.inc(captures + "\tReads containing a capture:")
        if "reporters" not in d:
            counters.inc(captures + "\tCaptures with no reporter:")
            return
        for pe, readno in sorted(d["subs"], key=lambda key: (int(key[0]), int(key[1]))):  # all sub-reads, in order
            sub = d["subs"][(pe, readno)]
            all_sam.write(sub["line"] + "\n")
            counters.inc("07b Fragments with a capture read:")
            counters.inc(captures + "\tCounted typed fragments (rep/cap/proxex):")
            if sub["type"] == "reporter":
                if sub["start"] < sub["end"]:
                    dup = "%s%s:%s-%s" % (captures, sub["chr"], sub["start"], sub["end"])
                else:
                    dup = "%s%s:%s-%s" % (captures, sub["chr"], sub["end"], sub["start"])
                if args.stringent and dup in duplicates:
                    duplicates[dup] += 1
                    counters.inc("08a Reporter duplicates")
                    counters.inc(captures + "\tReporter duplicates")
                else:
                    duplicates[dup] = duplicates.get(dup, 0) + 1
                    frag = binary_search(fragments.get(sub["chr"], []), sub["start"], sub["end"], counters)
                    if frag is None:
                        pass
                    elif "%s:%s-%s" % (sub["chr"], frag[0], frag[1]) in reporter_frags:
                        counters.inc("09 Split reporter frags excluded")
                    else:
                        reporter_frags["%s:%s-%s" % (sub["chr"], frag[0], frag[1])] = 1
                        entry = fraghash.setdefault(captures, {}).setdefault(sub["chr"], {}).setdefault(
                            str(frag[0]), [0, 0])
                        entry[0] += 1
                        entry[1] = frag[1]
                        samhash.setdefault(captures, []).append(sub["line"])
                        counters.inc("08 Reported reporter fragments:")
                        counters.inc(captures + "\tActual reported fragments:")
            if sub["type"] == captures:
                cap_samhash.setdefault(captures, []).append(sub["line"])
                counters.inc(captures + "\tCapture fragments:")
                if d["reporters"] > 0:
                    samhash.setdefault(captures, []).append(sub["line"])
                    counters.inc("Counters with reporters")

    # Read the alignments in order (sorted by read name). A line counts as aligned if it has a "chr" chromosome, a
    # CIGAR and a digested sub-read name; the others are non aligning (written to the dump file with -dump).
    name_check = re.compile(r"(.*):PE(\d+):(\d+)(.*)$")
    name_parse = re.compile(r"(.*):PE(\d+):(\d+)$")
    last_read = None
    aligning = 0
    if args.f.endswith(".bam"):
        samtools = subprocess.Popen(["samtools", "view", "-h", args.f], stdout=subprocess.PIPE, text=True)
        reads = samtools.stdout
    else:
        samtools = None
        reads = open(args.f)
    with reads as fh:
        for line in fh:
            line = line.rstrip("\n")
            counters.inc("01d Total lines in sam file:")
            if line.startswith("@"):
                sam_header.append(line)
                if line.startswith("@SQ"):
                    tags = dict(field.split(":", 1) for field in line.split("\t")[1:] if ":" in field)
                    chrom_sizes[tags["SN"]] = int(tags["LN"])
                all_sam.write(line + "\n")
                counters.inc("01a Lines in sam file headder:")
                continue
            fields = line.split("\t") + [""] * 11
            name, chrom, read_start, cigar, sequence = fields[0], fields[2], fields[3], fields[5], fields[9]
            chr_match = re.search(r"chr(.*)", chrom)
            if not (chr_match and re.search(r"(\d+)(.*)", cigar) and name_check.search(name)):
                if args.dump and len(line.split("\t")) >= 12:
                    dump.write(line + "\n")
                counters.inc("03 Non aligning sequences:")
                continue
            counters.inc("02 Aligning sequences:")
            aligning += 1
            parsed = name_parse.search(name) or name_check.search(name)
            readname, pe, readno = parsed.group(1), parsed.group(2), parsed.group(3)
            d = data.setdefault(readname, {"subs": {}, "coords": []})
            start = num(read_start)
            sub = {"line": line, "chr": chr_match.group(1), "start": start, "end": start + len(sequence) - 1,
                   "start_text": read_start, "sequence": sequence}
            d["subs"][(pe, readno)] = sub
            d["coords"].append("%s:%s-%s" % (sub["chr"], read_start, sub["end"]))

            # Capture, proximity exclusion or reporter (a later oligo overrides an earlier one, as in CCanalyser.pl)
            flag = 0
            for oligo in oligos:
                if sub["chr"] == oligo["ex_chr"] and start >= oligo["ex_start"] and sub["end"] <= oligo["ex_end"]:
                    sub["type"] = "Proximity exclusion"
                    counters.inc("05a Defined Proximity exclusion fragments (Pre duplicate removal):")
                    counters.inc("%s \tDefined Proximity exclusion fragments (Pre duplicate removal):" % oligo["name"])
                    flag += 1
                if sub["chr"] == oligo["chr"] and start >= oligo["start"] and sub["end"] <= oligo["end"]:
                    if args.snp:
                        if snp_caller(sub["chr"], start, sequence, oligo["chr"], oligo["snp_pos"], oligo["snp"]) == "Y":
                            d["captures"] = d.get("captures", "") + oligo["name"]
                            sub["type"] = oligo["name"]
                            counters.inc("%s \tCapture fragments (Pre duplicate removal):" % oligo["name"])
                            counters.inc("%s \tDefined Proximity exclusion fragments (Pre duplicate removal):" % oligo["name"], -1)
                            counters.inc("05b SNP Capture fragments (Pre duplicate removal):")
                            counters.inc("05a Defined Proximity exclusion fragments (Pre duplicate removal):", -1)
                            flag += 1
                    else:
                        sub["type"] = oligo["name"]
                        if "captures" in d:
                            if d["captures"] != oligo["name"]:  # a second capture point in the same read
                                d["captures"] += oligo["name"]
                                counters.inc("05a Defined Proximity exclusion fragments (Pre duplicate removal):", -1)
                        else:
                            d["captures"] = oligo["name"]
                            counters.inc("%s \tCapture fragments (Pre duplicate removal):" % oligo["name"])
                            counters.inc("05b Reads with a capture:")
                            counters.inc("05a Defined Proximity exclusion fragments (Pre duplicate removal):", -1)
                        flag += 1
            if flag == 0:
                sub["type"] = "reporter"
                d["reporters"] = d.get("reporters", 0) + 1
                counters.inc("05d Designated Reporter fragments (Pre duplicate removal):")

            # A new read name: analyse the previous read
            if last_read is None:
                last_read = readname
            elif readname != last_read:
                analyse(last_read)
                del data[last_read]
                last_read = readname
            if args.limit and aligning > args.limit:
                break
    if samtools and samtools.wait() != 0:
        sys.exit("samtools could not read %s" % args.f)
    if last_read is not None:  # the last read of the file
        analyse(last_read)

    report.write("Input path/file: %s/%s\nRestriction enzyme coords file: %s\nOligo coordinate input file: %s\n"
                 "Sample name: %s \nScript version:%s\n" % (input_path, input_filename, args.r, args.o, args.s, VERSION))
    # Start time as CCanalyser.pl wrote it (Perl localtime: month from 0, year minus 1900)
    report.write("Script started at: %d/%d/%d %d:%d:" % (start_time.tm_mday, start_time.tm_mon - 1,
                                                         start_time.tm_year - 1900, start_time.tm_hour, start_time.tm_min))
    report.write("\n\nStatistics\n")
    for key in sorted(counters):
        report.write("%s\t%s\n" % (key, counters[key]))
    for key in sorted(coords_hash):
        coord_out.write("%s\t%s\n" % (key, coords_hash[key]))
    for handle in (report, dump, all_sam, coord_out):
        if handle:
            handle.close()

    # Outputs of each capture point (fragment positions sorted as text, as in CCanalyser.pl)
    for f in oligo_data:
        capture = f[0] if f else ""
        prefix = capture_out(capture, outputfilename + "_" + capture)
        frags = fraghash.get(capture, {})
        # count of each fragment over the whole fragment (the wig of CCanalyser.pl had one line per base)
        write_bigwig(prefix + ".bw", chrom_sizes,
                     {"chr" + chrom: [(int(pos) - 1, frags[chrom][pos][1], frags[chrom][pos][0])
                                      for pos in sorted(frags[chrom], key=int)] for chrom in frags})
        # Windows of -w bp every -i bp: each fragment count is added to every window containing the middle of the
        # fragment (window starts > 0; chromosomes with "M" or "m" in the name, i.e. chrM, are skipped)
        bins = {}
        for chrom in sorted(frags):
            for pos in sorted(frags[chrom]):
                value, end = frags[chrom][pos]
                middle = int(pos) + (end - int(pos)) / 2
                start_bin = int(middle / args.w) * args.w
                start_bin -= int((args.w - (middle - start_bin)) / args.i) * args.i
                for b in range(start_bin, start_bin + args.w, args.i):
                    if not re.search(r"M|m", chrom) and b > 0:
                        bins.setdefault(chrom, {})
                        bins[chrom][str(b)] = bins[chrom].get(str(b), 0) + value
        # windowed counts: each window value over args.i bp (span of the windowed wig of CCanalyser.pl)
        write_bigwig(prefix + "_win.bw", chrom_sizes,
                     {"chr" + chrom: [(int(b) - 1, int(b) - 1 + args.i, bins[chrom][b])
                                      for b in sorted(bins[chrom], key=int)] for chrom in bins})
        with open(prefix + ".gff", "w") as gff:
            for chrom in sorted(frags):
                for pos in sorted(frags[chrom]):
                    value, end = frags[chrom][pos]
                    gff.write("chr%s\t%s\t%s\t%s\t%s\t%s\t+\t0\t.\n" % (chrom, VERSION, capture, pos, end, value))
        for hashref, name in ((samhash, prefix), (cap_samhash, capture_out(capture, outputfilename + "_capture_" + capture))):
            sam = BamWriter(name + ".bam")
            for line in sam_header:
                sam.write(line + "\n")
            for line in hashref.get(capture, []):
                sam.write(line + "\n")
            sam.close()


if __name__ == "__main__":
    main()
