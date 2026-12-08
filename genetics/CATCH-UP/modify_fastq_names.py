# Rename the fastq files of a folder to the names the pipeline expects: <name>_001.fastq.gz,
# <name>_001.fq.gz and <name>.fq.gz become <name>.fastq.gz (Illumina adds _001 to its file names).
# The files are renamed in place; .fq.gz files are only looked at if there is no .fastq.gz file.
# Usage: python modify_fastq_names.py <fastq folder>

import os, glob, sys

path = sys.argv[1]

print("Modifying fastq names in %s folder..."%path)
fastqs = glob.glob(path+os.sep+"*.fastq.gz")
if len(fastqs) == 0:
	fastqs = glob.glob(path+os.sep+"*.fq.gz")
if len(fastqs) == 0:
	print("Something wrong with the fastq files!")
	sys.exit(0)
for fastq in fastqs:
	old = fastq
	new = fastq.replace("_001.fastq.gz", ".fastq.gz")
	new = new.replace("_001.fq.gz", ".fastq.gz")
	new = new.replace(".fq.gz", ".fastq.gz")
	os.rename(old, new)
print("Done.")
