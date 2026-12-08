# Reference Genomes

This pipeline downloads a reference genome from [UCSC goldenPath](https://hgdownload.soe.ucsc.edu/goldenPath/) and indexes it for the other upstream pipelines.
Any genome assembly on goldenPath can be used (human, mouse, fly, yeast, zebrafish, ...), and one run can build several indexes: Bowtie, Bowtie2, BWA, BWA-MEM2 and STAR.

***

### Choose the genome
List the genome assemblies available on goldenPath (search by species, scientific name or assembly name):
```
python scripts/ucsc_genomes.py mouse            # all mouse assemblies, newest first
python scripts/ucsc_genomes.py --latest         # latest assembly of every species
python scripts/ucsc_genomes.py --files mm39     # files of one assembly, with its gene annotations
```

### Set-up
1. Ensure that the upstream conda environment is installed correctly (see instructions [here](https://github.com/Genome-Function-Initiative-Oxford/UpStreamPipeline)).
2. Edit the [analysis.yaml](https://github.com/Genome-Function-Initiative-Oxford/UpStreamPipeline/blob/main/Reference_Genomes/config/analysis.yaml) configuration file:
   - *genome*: UCSC name of the assembly (e.g., hg38, mm39, dm6, sacCer3).
   - *indexes*: indexes to build, only the ones you need (default `["bowtie2", "star"]`): `["bowtie2"]` for CATCH-UP and ChIP-Seq-Calibrated, `["star"]` for Bulk-RNA-seq; also `"bowtie"`, `"bwa"`, `"bwa-mem2"`.
   - *annotation*: gene annotation (GTF) to download; it is needed by STAR (`""` for none).

### Running the pipeline
Locally, select the number of cores (the indexes are built in parallel; Bowtie, Bowtie2 and STAR use up to 8 cores each):
```
snakemake --configfile=config/analysis.yaml all --cores 8
```
Cluster system (SLURM):
1. Modify parameters of [submit.sh](https://github.com/Genome-Function-Initiative-Oxford/UpStreamPipeline/blob/main/Reference_Genomes/submit.sh). The STAR index of a mammalian genome needs about 32 GB of memory.
2. Submit job:
```
sbatch submit.sh
```

### Output
In `<analysis_name>/results/`:
| File or folder | Content | Use it in |
|---|---|---|
| `<genome>.fa`, `<genome>.fa.fai` | genome sequence and its index | Build-Calibration-Genome (*fa*) |
| `<genome>.chrom.sizes` | chromosome sizes | UCSC tools |
| `<genome>.<annotation>.gtf` | gene annotation | Bulk-RNA-seq (*gtf_annotation*) |
| `bowtie2/<genome>` | Bowtie2 index (prefix) | CATCH-UP (*aligner_dir*) |
| `bwa-mem2/<genome>` | BWA-MEM2 index (prefix) | CATCH-UP (*aligner_dir*) |
| `bowtie/<genome>`, `bwa/<genome>` | Bowtie and BWA indexes (prefix) | other tools |
| `star/` | STAR index (with the annotation) | Bulk-RNA-seq (*star_dir*) |

The logs are in `<analysis_name>/logs/`.
