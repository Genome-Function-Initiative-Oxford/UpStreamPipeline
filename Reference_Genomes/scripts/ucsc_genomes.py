#!/usr/bin/env python
"""List the genome assemblies available on UCSC, to choose the 'genome' of config/analysis.yaml.

Usage:
    python scripts/ucsc_genomes.py                 # all assemblies
    python scripts/ucsc_genomes.py mouse           # search by species, scientific name, assembly or description
    python scripts/ucsc_genomes.py --latest human  # only the latest assembly of each species
    python scripts/ucsc_genomes.py --files mm39    # files of one assembly on goldenPath (genome, chrom sizes, gene annotations)

The list of assemblies comes from the UCSC REST API (https://api.genome.ucsc.edu/list/ucscGenomes);
the files are those in https://hgdownload.soe.ucsc.edu/goldenPath/<genome>/bigZips, from which the pipeline downloads.
Assemblies of the UCSC GenArk hubs (e.g., GCF_* accessions) are not on goldenPath and are not listed.
"""

import argparse
import json
import re
import sys
import urllib.error
import urllib.request

API = "https://api.genome.ucsc.edu/list/ucscGenomes"
GOLDENPATH = "https://hgdownload.soe.ucsc.edu/goldenPath/%s/bigZips/"
ANNOTATIONS = ["ncbiRefSeq", "refGene", "knownGene", "ensGene"]


# Text of a URL. HTTP errors (e.g., 404) go to the caller, which knows what is missing; no connection stops the script.
def fetch(url):
    try:
        with urllib.request.urlopen(url, timeout=60) as response:
            return response.read().decode()
    except urllib.error.HTTPError:
        raise
    except urllib.error.URLError as error:
        sys.exit("Cannot reach %s (%s); try again later" % (url, error.reason))


# Print the UCSC assemblies whose name, species or description contain every search term.
def list_genomes(terms, latest):
    genomes = json.loads(fetch(API))["ucscGenomes"]
    rows = []
    for db, info in genomes.items():
        if info["nibPath"].startswith("hub:"):  # GenArk hub, not on goldenPath
            continue
        text = " ".join([db, info["organism"], info["scientificName"], info["description"]]).lower()
        if all(term.lower() in text for term in terms):
            rows.append((info["organism"], info["orderKey"], db, info["scientificName"], info["description"]))
    rows.sort()
    if latest:  # UCSC orders the assemblies of a species from the newest (lowest orderKey)
        seen = set()
        rows = [r for r in rows if not (r[0] in seen or seen.add(r[0]))]
    if not rows:
        sys.exit("No UCSC genome matches: %s" % " ".join(terms))
    print("%-14s %-22s %-32s %s" % ("genome", "species", "scientific name", "description"))
    for organism, _, db, name, description in rows:
        print("%-14s %-22s %-32s %s" % (db, organism, name, description))


# Print whether the fasta, chromosome sizes and each gene annotation GTF of one assembly are on goldenPath
# (file names read from the links of the directory listing).
def list_files(genome):
    url = GOLDENPATH % genome
    try:
        listing = fetch(url)
    except urllib.error.HTTPError:
        sys.exit("%s is not on UCSC goldenPath (%s)" % (genome, url))
    files = set(re.findall(r'href="([^"?/]+)"', listing))
    print("goldenPath: %s" % url)
    for name in ["%s.fa.gz" % genome, "%s.chrom.sizes" % genome]:
        print("  %-28s %s" % (name, "available" if name in files else "MISSING"))
    try:
        genes = set(re.findall(r'href="([^"?/]+)"', fetch(url + "genes/")))
    except urllib.error.HTTPError:
        genes = set()
    available = [a for a in ANNOTATIONS if "%s.%s.gtf.gz" % (genome, a) in genes]
    print("annotation (gene GTF): %s" % (", ".join(available) if available else "none"))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("terms", nargs="*", help="search words (all must match)")
    parser.add_argument("--latest", action="store_true", help="only the latest assembly of each species")
    parser.add_argument("--files", metavar="GENOME", help="show the goldenPath files of this assembly")
    args = parser.parse_args()
    if args.files:
        list_files(args.files)
    else:
        list_genomes(args.terms, args.latest)


if __name__ == "__main__":
    main()
