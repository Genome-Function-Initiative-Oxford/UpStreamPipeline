#!/usr/bin/env python
"""List the restriction fragments of a genome (Python port of genome_digester.pl, J. Davies).

Usage:
    genome_digester.py <genome.fa> <ligation_site> <output>

Output: one line per fragment, "<chr>:<start>-<end>" (1-based, chromosome without "chr"), chromosomes sorted by
name, as genome_digester.pl: the ligation site is split so that its first two bases stay at the end of a fragment
and its last two start the next one. Chromosome names must start with "chr" (UCSC genomes).
"""

import re
import sys


def perl_split(pattern, text):
    # Perl split: the empty fields at the end are removed
    fields = pattern.split(text)
    while fields and fields[-1] == "":
        fields.pop()
    return fields


def fragments(chrom, sequence, site):
    # Fragment lines of one chromosome. The split removes the 4 bp site: the first fragment gets its first 2 bases,
    # the middle ones 2 bases at each end (+4), the last one its last 2 bases.
    frags = perl_split(site, sequence)
    lines = []
    first = frags[0] if frags else ""
    start = 1
    end = start + len(first) + 1
    lines.append("%s:%d-%d\n" % (chrom, start, end))
    for frag in frags[1:-1]:
        start = end + 1
        end = start + len(frag) + 3
        lines.append("%s:%d-%d\n" % (chrom, start, end))
    last = frags[-1] if frags else ""
    start = end + 1
    end = start + len(last) + 1
    lines.append("%s:%d-%d\n" % (chrom, start, end))
    return lines


def main():
    fasta, ligation_site, output = sys.argv[1:4]
    if not re.search(r"(.*)\.(fasta|fa)", fasta):
        sys.exit("filename does not match fasta/fa format")
    site = re.compile(re.escape(ligation_site), re.IGNORECASE)

    # One chromosome at a time. Chromosome names must start with "chr" (UCSC genomes), as CCanalyser expects;
    # genome_digester.pl read a header without "chr" as sequence of the previous chromosome.
    results = {}
    chrom, sequence = "undefined", []

    def finish():
        if sequence:
            if chrom in results:
                sys.exit("chromosome %s appears twice in %s" % (chrom, fasta))
            results[chrom] = fragments(chrom, "".join(sequence), site)

    with open(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                match = re.match(r">chr(\S+)", line)
                if not match:
                    sys.exit("%s: chromosome name without \"chr\" (%s); use a UCSC genome (e.g., from Reference_Genomes)"
                             % (fasta, line.strip()))
                finish()
                chrom, sequence = match.group(1), []
            else:
                sequence.append(line.rstrip("\n"))
    finish()

    with open(output, "w") as out:
        for chrom in sorted(results):
            out.writelines(results[chrom])


if __name__ == "__main__":
    main()
