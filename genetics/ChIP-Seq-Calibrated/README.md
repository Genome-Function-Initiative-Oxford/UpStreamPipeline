# Calibrated ChIP-seq

### Overview
This user-friendly pipeline is built using [Snakemake](https://snakemake.readthedocs.io/en/stable/).

This pipeline is built for the comparative analysis of ChIP-seq data across biological conditions through the utilisation of spike-in normalisation. The downsampling calculation utilised in this pipeline is based on the method published in [Fursova _et al._ Mol Cell (2019)](https://doi.org/10.1016/j.molcel.2019.03.024)   

```
                                                       1                   N(spike-in in Input)
                Downsampling factor = α x --------------------------  x  -----------------------
                                              N(spike-in in ChIP)           N(target in Input)


              Where:
 N(spike-in in ChIP)    Σ reads aligning to spike-in genome for each ChIP-seq sample.
N(spike-in in Input)    Σ reads aligning to spike-in genome in the corresponding input sample.
  N(target in Input)    Σ reads aligning to mouse genome in the corresponding input sample.
                  α     coefficient applied to all files normalised together so that the value of the largest downsampling factor equals 1.
```
***
:star:  For gold-standard calibrated ChIP-seq analysis, input control samples should be provided for each ChIP sample. :star:     

***

### Preliminary requirements 

#### 1. UpStreamPipeline set-up :hammer_and_wrench:

Follow the instructions on [UpStreamPipeline](https://github.com/Genome-Function-Initiative-Oxford/UpStreamPipeline) to set up the correct environment. 

#### 2. Catenated genome :dna: + :dna:

In order to align to the genome + spike-in genome simultaneously, the reads are aligned to a catenated genome, in which the chromosomes of each genome are renamed to include the genome (e.g., ```mm39_chr1``` and ```dm6_chr1```).
Build it (bowtie2 index) with the [Build-Calibration-Genome](./Build-Calibration-Genome) pipeline in this folder.


#### 3. fastqfile_home_dir.txt

Edit ```fastqfile_home_dir.txt``` in this folder. It must be tab-separated, without headers, with one ChIP sample per line:   
COLUMN_1: ChIP sample _fastq name without suffix (i.e., without *_R1.fastq.gz*/*_R2.fastq.gz* for paired-end, or *.fastq.gz* for single-end)_   

If input samples are provided (*input_provided: "True"* in ```config/analysis.yaml```), also include a second column:   
COLUMN_2: input sample _the input control fastq name that corresponds to the ChIP sample, without suffix_

All fastq files must be stored in the folder defined in the *fastq_home_dir* key in ```config/analysis.yaml```.

For example, if you have 2 paired-end ChIP samples with corresponding inputs:  
```
Sample 1: H3K4me3_ChIP_HeLa_sample1_R1.fastq.gz, H3K4me3_ChIP_HeLa_sample1_R2.fastq.gz, H3K4me3_input_HeLa_sample1_R1.fastq.gz, H3K4me3_input_HeLa_sample1_R2.fastq.gz
Sample 2: H3K4me3_ChIP_HeLa_sample2_R1.fastq.gz, H3K4me3_ChIP_HeLa_sample2_R2.fastq.gz, H3K4me3_input_HeLa_sample2_R1.fastq.gz, H3K4me3_input_HeLa_sample2_R2.fastq.gz
```
```fastqfile_home_dir.txt``` should be as follows (this will be the same for both single- and paired-end reads):
```
H3K4me3_ChIP_HeLa_sample1	H3K4me3_input_HeLa_sample1
H3K4me3_ChIP_HeLa_sample2	H3K4me3_input_HeLa_sample2
```
Each input is downsampled with the factor of its ChIP sample. The same input can be used for several ChIP samples: it is then downsampled once per ChIP sample, as ```<input>_for_<ChIP sample>```.

#### 4. Modify the config.yaml file

Detailed instructions are provided in the config.yaml file for editing the necessary parameters.   

A few key points:   
- Include the full path to the catenated genome bowtie2 build.
- Correctly assign the target and spike-in genome.
- Specify whether your fastq files are single- or paired-end

***

### Additional info:
This pipeline will run all the analyses in the ChIP-Seq snakemake folder. Intermediate files (fastq copies, trimmed fastq and the BAMs before downsampling) are deleted automatically as soon as they are no longer needed; set ```keep_intermediate_files: "True"``` in ```config/analysis.yaml``` to keep them. If ```public_output_dir``` is set, the target-genome bigWigs and peaks are also copied to that public folder, together with a UCSC track hub (```hub.txt```, set ```hub_email```): paste the URL in ```results/12_track/hub_url.txt``` (```<bigDataUrl>/hub.txt```) in UCSC (My Data > Track Hubs > Connected Hubs). ```results/12_track/trackDb.txt``` lists, for each ChIP sample, its bigWig, its peaks (bigBed) and the bigWig of its input, with the same colour (target genome only).

bigWigs are built from the downsampled BAMs without normalisation (```normalisation: "None"```, default): the spike-in downsampling is the calibration. ```normalisation: "RPKM"``` rescales each sample by its own read count, which removes the calibration; it is only needed by LanceOtron.

Peaks are called on the downsampled target-genome BAM of each ChIP sample with MACS3 (default), using the matching input as control when ```input_provided: "True"```, or with LanceOtron (```peak_caller: "lanceotron"```, needs ```normalisation: "RPKM"```).

#### Output folders:
When running the pipeline, results, QCs, and logs folders will be automatically generated with all related outputs inside the output folder specified in the config.yaml file.

***
### How to run the Calibrated ChIP pipeline
Option #1: run locally
Run snakemake selecting number of cores (for parallelisation purpose) 
```
snakemake --configfile=config/analysis.yaml all --cores 4
```
OPT2: SLURM   
Modify parameters of submit.sh, then submit the job as follows 
```
sbatch submit.sh
```
