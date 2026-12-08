# Rename the fastq files of a folder to the names the pipeline expects (<name>_R1/_R2.fastq.gz), in place:
# "_001.fastq.gz", "_001.fq.gz" and ".fq.gz" become ".fastq.gz".
# Usage: python modify_fastq_names.py <folder>
import os, glob, sys

path = sys.argv[1]

print("Modifying fastq names in %s folder..."%path)
fastqs = glob.glob(path+os.sep+"*.fastq.gz")
# The .fq.gz files are renamed only if the folder has no .fastq.gz files.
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
