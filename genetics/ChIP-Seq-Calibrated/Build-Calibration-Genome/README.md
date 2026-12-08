# Build-Calibration-Genome

This pipeline is designed to build the genome that is required for the [Calibrated ChIP-seq](../) pipeline (this folder is inside it).  It can be used for all combinations of species, provided there is a reference genome available.

### Overview
In brief, this pipeline proceeds as follows:
1. Two specified input genome fasta files (one for the cell type of interest and one for the spike-in) are specified by the user in the [analysis.yaml](./config/analysis.yaml) file.
2. The chromosomes in these fasta files are renamed to include the genome name set in the config (*name*), e.g., chr1 --> mm39_chr1 (target) and chr2L --> dm6_chr2L (spike-in). The names must match *genome* and *spikein* in the ChIP-Seq-Calibrated config.
3. The two fasta files (.fa or .fa.gz) are catenated, the renamed chromosomes distinguish the origin species.
4. The catenated genome is indexed using Bowtie2 (large index, .bt2l files). Output: ```<analysis_name>/results/01_custom_genome/<genome1>.<genome2>.fa``` and its index; set *bowtie2_dir* in the ChIP-Seq-Calibrated config to ```<analysis_name>/results/01_custom_genome/<genome1>.<genome2>``` (full path).

***

### Set-up
1. Ensure that the upstream conda environment is installed correctly (see instructions [here](https://github.com/Genome-Function-Initiative-Oxford/UpStreamPipeline)).
2. Identify the paths to the fasta files of genomes you want to combine, or download from [UCSC](https://hgdownload.soe.ucsc.edu/downloads.html).
3. Edit the [analysis.yaml](./config/analysis.yaml) file to detail which genomes you are using, instructions are provided within the yaml file. 

### Running the pipeline
Locally: select the number of cores (for parallelisation purpose)
```
snakemake --configfile=config/analysis.yaml all --cores 1
```
Cluster system (slurm):
1. Modify parameters of [submit.sh](./submit.sh)
2. Submit job:
```
sbatch submit.sh
```
