# Adapter sequences

These files are only used when trimming is done with Trimmomatic (`trimming_tool: "trimmomatic"` in `config/analysis.yaml`).
With the default `trimming_tool: "fastp"`, adapters are detected automatically and these files are not needed.

The files combine the adapters of the two most common Illumina library types:
- **TruSeq-type** (e.g., TruSeq, NEBNext, KAPA): most ChIP-seq and RNA-seq libraries.
- **Nextera / Tn5** (e.g., ATAC-seq, CUT&Tag, Nextera XT/Flex).

In this folder we provide two files:
- **SE.fa** provides adapter sequences for single-end fastq files.
- **PE.fa** provides adapter sequences for paired-end fastq files (the `Prefix*/1` and `Prefix*/2` pairs are used by Trimmomatic's palindrome mode).

If your libraries use other adapters (e.g., custom or MGI/BGI adapters), add their sequences to these files, or use fastp.

For more information, browse the following links:
- [Example of adapter sequences](https://github.com/timflutre/trimmomatic/tree/master/adapters)
- [Trimmomatic documentation](http://www.usadellab.org/cms/uploads/supplementary/Trimmomatic/TrimmomaticManual_V0.32.pdf)
