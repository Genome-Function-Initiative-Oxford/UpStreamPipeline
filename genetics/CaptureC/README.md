# NG Capture-C

### Overview

A [Snakemake](https://snakemake.readthedocs.io/en/stable/) pipeline to analyse and plot [Next Generation (NG) Capture-C](https://www.nature.com/articles/s41596-021-00651-w) data. It is based on the `CCanalyser` scripts by James O. J. Davies and Jelena Telenius (here ported to Python) and on the ideas of [CaptureCompare](https://github.com/Hughes-Genome-Group/CaptureCompare) by Damien J. Downes, and compares the interactions of each capture point between conditions with [PyDESeq2](https://github.com/owkin/PyDESeq2).

For each sample:
1. the reads are trimmed ([Trim Galore](https://github.com/FelixKrueger/TrimGalore)) and the overlapping mates merged into fragments ([FLASH](https://ccb.jhu.edu/software/FLASH/));
2. each read is digested _in silico_ at the ligation site of the restriction enzyme (DpnII or NlaIII);
3. the sub-reads are aligned with [bowtie](https://bowtie-bio.sourceforge.net/index.shtml) (v1);
4. `CCanalyser` classifies the sub-reads of each read as capture (on a capture fragment), proximity exclusion (around it) or reporter, removes duplicated reads and counts the reporters of each capture point on the restriction fragments of the genome.

Then, for each capture point, `CCplot` plots the interactions of each condition (mean and standard deviation of the replicates) and the PyDESeq2 comparison of each pair of conditions, at two zoom levels.

### Input

- **Fastq files** (paired-end) in the folder *fastq_home_dir* of `config/analysis.yaml`, named `<name>_R1.fastq.gz` and `<name>_R2.fastq.gz`. List the names (without `_R1`/`_R2` and `.fastq.gz`) in `1_fastqfile_home_dir.txt`, one per line:
    ```
    Sample1_conditionA_L001
    Sample1_conditionA_L002
    Sample1_conditionB_L001
    ```
    To join the lanes of each sample, set *concatenate_fastq* to "True" and list the sample names in `2_fastqfile_concat.txt`: each name joins the fastq files named `<name>_*` (e.g., `Sample1_conditionA` joins `Sample1_conditionA_L001` and `Sample1_conditionA_L002`, not `Sample10_conditionA_L001`).
    `modify_fastq_names.py <folder>` renames fastq files ending in `_001.fastq.gz` or `.fq.gz` to `.fastq.gz` (it renames the files in place).
- **Capture oligos** (*oligo_file*), one capture point per line, tab separated, no header, with 9 columns (name, chr, start, end of the capture fragment; chr, start, end of the proximity exclusion; SNP position and base) or 4 columns (name, chr, start, end: the proximity exclusion is then the capture fragment +/- *exclusion_window* bp). For example:
    ```
    Hbb-b1	chr11	5247977	5248607
    Runx3	chr1	25255774	25257489
    ```
- **Conditions** for the plots in `prefix_sample.txt`: one line per condition, with a pattern matching the names of its samples and the name of the condition, tab separated:
    ```
    Sample*_conditionA	conditionA
    Sample*_conditionB	conditionB
    ```
- **Genome**: the genome fasta and its bowtie (v1) index, e.g., built with [Reference_Genomes](../../Reference_Genomes) with `bowtie` in its indexes (UCSC genome, chromosome names starting with `chr`).

### Configuration

Edit `config/analysis.yaml` (the comments describe each parameter).

### Run

- Dry run: `snakemake --configfile=config/analysis.yaml all --cores 8 -n`
- Run: `snakemake --configfile=config/analysis.yaml all --cores 8`, or edit and submit `submit.sh` to SLURM (`sbatch submit.sh`).

### Output

In the folder *analysis_name*:
- `results/00_genome/`: restriction fragments of the genome and the capture oligos (9 columns) used by CCanalyser.
- `results/02_trim_galore/`: Trim Galore reports; `results/03_flash/`: FLASH histograms of the merged fragment lengths.
- `results/05_bowtie/<sample>.bam`: aligned sub-reads, sorted by read name.
- `results/06_CCanalyser/<sample>/`: statistics of the sample (`<sample>_report_CC3.txt`), all the reads with a capture (`_all_capture_reads_CC3.bam`), the coordinates used to find duplicated reads (`_coordstring_CC3.txt.gz`) and the capture oligos as a bed file.
- `results/06_CCanalyser/<capture>/`, for each sample: reporter counts on each restriction fragment (`<sample>_CC3_<capture>.bw` and `.gff`), counts in 2 kb windows every 200 bp (`_win.bw`), and the reporter and capture reads (`.bam`, `_capture_<capture>.bam`).
- `results/07_CCplot/`: `<capture>_zoomOut.pdf` and `<capture>_zoomIn.pdf`, and `capture_points.txt` (for each capture point: plotted, or why not, e.g., fewer reporter fragments than *plot_min_fragments*).
- `track/trackDb.txt`: UCSC tracks, one composite track per capture point (hidden by default) with the windowed bigWig of each sample. If *public_output_dir* is set, the windowed bigWigs are copied to `<public_output_dir>/<tag_public_output_dir>/` with a UCSC track hub (`hub.txt`); paste the URL in `track/hub_url.txt` in UCSC (My Data > Track Hubs > Connected Hubs).
- `logs/`: log of each step.

The intermediate fastq files (links, joined lanes, trimmed, merged and digested reads) are deleted when no step needs them anymore, unless *keep_intermediate_files* is "True".
