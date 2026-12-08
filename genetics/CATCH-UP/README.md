# Bulk ChIP and ATAC sequencing upstream analysis


<p align="center">
  <img
    src="images/catchup_workflow.png"
    alt="workflow"
    width="500"
</p>


### Note:
- This pipeline works with both single and paired-end fastq data.
- This pipeline will run all the analyses in this folder. Intermediate files (fastq copies, trimmed fastq and the BAMs before deduplication/merging) are deleted automatically as soon as they are no longer needed; set ```keep_intermediate_files: "True"``` in ```config/analysis.yaml``` to keep them. If ```public_output_dir``` is set, the bigWigs and peaks are also copied to that public folder, together with a UCSC track hub (```hub.txt```, set ```hub_email```): paste the URL in ```results/10_track/hub_url.txt``` (```<bigDataUrl>/hub.txt```) in UCSC (My Data > Track Hubs > Connected Hubs). ```results/10_track/trackDb.txt``` lists, for each sample, its bigWig and its peaks (bigBed) with the same colour.
- Peaks are called with MACS3 on the final BAM files (default) or with LanceOtron on the bigWigs (```peak_caller```).
- bigWigs are normalised with ZEN, Zone Equalisation Normalisation (default; code in ```tools/ZEN_norm```, recommended with a blacklist BED file in ```zen_blacklist```), or with RPKM (```normalisation```). LanceOtron needs RPKM.
- If you need to download and index the reference genome for your analysis, please go to the [Reference_Genomes](https://github.com/Genome-Function-Initiative-Oxford/UpStreamPipeline/tree/main/Reference_Genomes) folder.

### Before starting:
Fastq names have to be in the following format: 
```<Sample-name>_<condition>_<lane>_<read>.fastq.gz```

If not in this format, run ```modify_fastq_names.py``` to correct their names. In order to run the script, run as follows:

    python modify_fastq_names.py <path-to-fastq-directory>

### Configuration:
- The ```config/analysis.yaml``` indicates the *key*-*value* configuration with the respective documentation (open and follow carefully).

<figure>
  <img
    src="images/formatting.png"
    alt="formatting">
</figure>

- In ```1_fastqfile_home_dir.txt``` must be specified sample names without including read numbers and extension (i.e., *_R1/_R2* and *.fastq.gz*), for example for the following fastq files (single-end sample's names must end with *.fastq.gz*, whilst paired-end with *_R+.fastq.gz*, and they must be stored in the same directory):
    ```
        Sample1_conditionA_L001_R1.fastq.gz
        Sample1_conditionA_L001_R2.fastq.gz
        Sample1_conditionA_L002_R1.fastq.gz
        Sample1_conditionA_L002_R2.fastq.gz
        Sample1_conditionB_L001_R1.fastq.gz
        Sample1_conditionB_L001_R2.fastq.gz
        Sample1_conditionB_L002_R1.fastq.gz
        Sample1_conditionB_L002_R2.fastq.gz
        Sample2_conditionA_L001_R1.fastq.gz
        Sample2_conditionA_L001_R2.fastq.gz
        Sample2_conditionA_L002_R1.fastq.gz
        Sample2_conditionA_L002_R2.fastq.gz
        Sample2_conditionB_L001_R1.fastq.gz
        Sample2_conditionB_L001_R2.fastq.gz
        Sample2_conditionB_L002_R1.fastq.gz
        Sample2_conditionB_L002_R2.fastq.gz
    ```
    In addition, the listed samples must be contained in the folder defined in the *fastq_home_dir* key in ```config/analysis.yaml```). Every line should contain one sample as follows:
    ```
        Sample1_conditionA_L001
        Sample1_conditionA_L002
        Sample1_conditionB_L001
        Sample1_conditionB_L002
        Sample2_conditionA_L001
        Sample2_conditionA_L002
        Sample2_conditionB_L001
        Sample2_conditionB_L002
    ```
    Generalisation of ```1_fastqfile_home_dir.txt``` 
- **If concatenating lanes is required** (edit config file *concatenate_fastq* value equal to "True"), in ```2_fastqfile_concat.txt``` define the fastq files' prefixes to be concatenated. If the sequencing is composed of multiple lanes, the user can specify to concatenate them. If the user chooses to concatenate fastqs a common prefix must be specified for the concatenated fastqs. Every line should contain one sample prefix as follows (i.e., a list of all fastq files to be concatenated):
    ```
        Sample1_conditionA
        Sample1_conditionB
        Sample2_conditionA
        Sample2_conditionB
    ```
    (Generalisation of ```2_fastqfile_concat.txt```)
- **If merging of samples is required** (edit config file *merge_bams* value equal to "True"), in ```3_merge_bams.txt``` define the bam files' prefixes to be merged. If the sequencing data is composed of replicates or samples, the user can specify to merge them or carry on the analysis keeping them separate. If the user chooses to merge bams a common prefix must be specified for the merged bams. Every line should contain one sample prefix as follows (i.e., a list of all bams to be merged):
    ```
        Sample1
        Sample2
    ```
    (Generalisation of ```3_merge_bams.txt```)
- A prefix matches the files whose name is the prefix followed by `_` (e.g., `Sample1` matches `Sample1_conditionA` and `Sample1_L001`, but not `Sample10_conditionA`).
- There is an option for adapter trimming, which can be specified in the configuration file. The user must provide the correct adapter sequences.

### Output folders:
- When running the pipeline, ```results```, ```QCs```, and ```logs``` folders will be automatically generated with all related outputs inside the folder (*analysis_name*) specified in the configuration file.

### Example run on a single fastq file:
```
mkdir DNase_fastq_example
cd DNase_fastq_example
wget https://www.encodeproject.org/files/ENCFF001BOB/@@download/ENCFF001BOB.fastq.gz # download DNase fastq example from ENCODE
cd ..
echo ENCFF001BOB > 1_fastqfile_home_dir.txt # create file listing samples 
conda activate upstream
snakemake --configfile=config/DNase_example.yaml all --cores 2 # config already created for this example
```
The outputs are written in ```DNase_example/``` (*analysis_name* of ```config/DNase_example.yaml```).

### Generating rule plots:
- ```snakemake --configfile=config/analysis.yaml --forceall --dag | dot -Tpdf > dagALL.pdf```
- ```snakemake --configfile=config/analysis.yaml --forceall --rulegraph | dot -Tpdf > dag.pdf```

### Run snakemake:
- Run snakemake selecting number of cores (for parallelisation purpose) ```snakemake --configfile=config/analysis.yaml all --cores 4```

### Run snakemake (slurm):
- Modify parameters of ```submit.sh```
- Submit job ```sbatch submit.sh```

### Warning:
!!!) Run or submit the job through the terminal system and not inside e.g. jupyter-lab terminal.
