#!/usr/bin/env python
"""In silico digestion of Capture-C reads at the ligation site (Python port of capture_digester.pl, J. Davies).

Usage:
    capture_digester.py <reads.fastq> <ligation_site> <output.fastq>

Each read containing the ligation site is split into sub-reads, each keeping the site at its ends; sub-reads of
20 bp or more are written as <read name>:PE<read number>:<sub-read number> (reads without the site as :0), as
capture_digester.pl does, so that CCanalyser can group the sub-reads of each read.
"""

import re
import sys

MIN_LENGTH = 19
MAX_UNPARSED_NAMES = 1000


def perl_split(site, text):
    # Perl split: the empty fields at the end are removed
    fields = text.split(site)
    while fields and fields[-1] == "":
        fields.pop()
    return fields


def main():
    fastq, site, output = sys.argv[1:4]
    if not re.search(r"(.*)\.(fastq|fq)", fastq):
        sys.exit("filename does not match fq")
    # Illumina read names "<name> <read number>:<filtered>:<control>:<index>"; names that do not parse are printed
    # to the log and skipped (the script stops after MAX_UNPARSED_NAMES of them).
    name_re = re.compile(r"(.*) (\d):(.*:.*:.*)")
    unparsed = 0
    with open(fastq) as fh, open(output, "w") as out:
        while True:
            record = [fh.readline() for _ in range(4)]
            if not record[3]:
                break
            name, seq, _, qual = (line.rstrip("\n") for line in record)
            match = name_re.search(name)
            if not match:
                print(name)
                unparsed += 1
                if unparsed > MAX_UNPARSED_NAMES:
                    sys.exit("name doesn't parse")
                continue
            prefix = "%s:PE%s:" % (match.group(1), match.group(2))
            suffix = " %s:%s" % (match.group(2), match.group(3))
            if site not in seq:
                out.write("%s0%s\n%s\n+\n%s\n" % (prefix, suffix, seq, qual))
                continue
            splits = perl_split(site, seq)
            last = len(splits) - 1
            offset = 0  # start of the current sub-read in the read (consecutive sub-reads share the site)
            # Each sub-read keeps the site at its ends (first: at the end, middle: both, last: at the start)
            for i, part in enumerate(splits):
                if i == 0:
                    sub = part + site
                    sub_qual = qual[:len(sub)]
                elif i != last:
                    sub = site + part + site
                    sub_qual = qual[offset:offset + len(sub)]
                else:
                    sub = site + part
                    sub_qual = qual[-len(sub):]
                offset += len(sub) - 4  # as capture_digester.pl (4 bp ligation sites: GATC, CATG)
                if len(sub) > MIN_LENGTH:
                    out.write("%s%d%s\n%s\n+\n%s\n" % (prefix, i, suffix, sub, sub_qual))


if __name__ == "__main__":
    main()
