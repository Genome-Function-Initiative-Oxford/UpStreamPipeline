# RNA-Seq

### Overview
This user-friendly pipeline is built using [Snakemake](https://snakemake.readthedocs.io/en/stable/).   

It takes raw RNA-seq data in fastq format and uses the Spliced Transcripts Alignment to a Reference([STAR](https://github.com/alexdobin/STAR)) RNA-seq read mapper to align reads to a reference genome, and outputs analysed bigwigs for visualisation in the [UCSC genome browser](https://genome.ucsc.edu/index.html). 

### Preliminary requirements 

#### 1. UpStreamPipeline set-up :hammer_and_wrench:

Follow the instructions on [UpStreamPipeline](https://github.com/Genome-Function-Initiative-Oxford/UpStreamPipeline) to set up the correct environment. 

#### 2. Modify the config.yaml file :computer:

Detailed instructions are provided in the [config.yaml](./config/analysis.yaml) file for editing the necessary parameters.   

Key points:   
- Specify whether your fastq files are single- or paired-end
- Provide the genome build you want to align to
- Provide the STAR genome index directory (*star_dir*) and the GTF annotation (*gtf_annotation*) used by featureCounts

***

### Additional info:
This pipeline will run all the analyses in the RNA-Seq snakemake folder. Intermediate files (fastq copies, trimmed fastq and the BAMs before deduplication) are deleted automatically as soon as they are no longer needed; set ```keep_intermediate_files: "True"``` in [analysis.yaml](./config/analysis.yaml) to keep them. If ```public_output_dir``` is set, the bigWigs are also copied to that public folder, together with a UCSC track hub (```hub.txt```, set ```hub_email```): paste the URL in ```results/10_track/hub_url.txt``` (```<bigDataUrl>/hub.txt```) in UCSC (My Data > Track Hubs > Connected Hubs). ```results/10_track/trackDb.txt``` lists one bigWig track per sample, each with its own colour, shown in full.

bigWigs are normalised with RPKM (default) or with ZEN, Zone Equalisation Normalisation (```normalisation: "ZEN"```; code in ```tools/ZEN_norm```, recommended with a blacklist BED file in ```zen_blacklist```). Reads are not extended, so introns of spliced reads get no signal.

#### Output folders:
When running the pipeline, results, QCs, and logs folders will be automatically generated with all related outputs inside the output folder specified in the config.yaml file.


***
### How to run the RNA-seq pipeline
Option #1: run locally.   
Run snakemake selecting number of cores (for parallelisation purpose) 
```
snakemake --configfile=config/analysis.yaml all --cores 4
```
Option #2: SLURM.   
Modify parameters of submit.sh, then submit the job as follows 
```
sbatch submit.sh
```
