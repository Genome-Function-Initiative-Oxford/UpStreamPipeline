#!/usr/bin/env python
"""Write the capture oligos in the 9-column format of CCanalyser.

Usage:
    prepare_oligos.py <oligo_file> <output> [exclusion]

The oligo file (tab or space separated, no header) has one capture point per line, with either:
  9 columns: name, chr, start, end (capture fragment), exclusion chr, exclusion start, exclusion end (proximity
             exclusion), SNP position, SNP base (used only with the CCanalyser -snp option);
  4 columns: name, chr, start, end; the proximity exclusion is then the capture fragment +/- <exclusion> bp
             (default 1000) and the SNP columns are 1 and A (not used).
Chromosomes may be written with or without "chr" (CCanalyser uses them without). Names must be unique.
"""

import re
import sys


def main():
    oligo_file, output = sys.argv[1:3]
    exclusion = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
    names = set()
    rows = []
    with open(oligo_file) as fh:
        for number, line in enumerate(fh, 1):
            fields = line.split()
            if not fields:
                continue
            if len(fields) == 4:
                name, chrom, start, end = fields
                fields = [name, chrom, start, end, chrom, str(max(1, int(start) - exclusion)),
                          str(int(end) + exclusion), "1", "A"]
            elif len(fields) != 9:
                sys.exit("%s line %d: %d columns, expected 9 (or 4)" % (oligo_file, number, len(fields)))
            for i in (2, 3, 5, 6, 7):
                if not fields[i].isdigit():
                    sys.exit("%s line %d: column %d (%s) is not a position" % (oligo_file, number, i + 1, fields[i]))
            if fields[0] in names:
                sys.exit("%s line %d: capture point %s is listed twice" % (oligo_file, number, fields[0]))
            names.add(fields[0])
            fields[1] = re.sub("^chr", "", fields[1])
            fields[4] = re.sub("^chr", "", fields[4])
            rows.append(fields)
    if not rows:
        sys.exit("%s has no capture points" % oligo_file)
    with open(output, "w") as out:
        for fields in rows:
            out.write("\t".join(fields) + "\n")
    print("%d capture points written to %s" % (len(rows), output))


if __name__ == "__main__":
    main()
