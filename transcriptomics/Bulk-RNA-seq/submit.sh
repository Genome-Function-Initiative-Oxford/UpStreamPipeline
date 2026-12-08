#!/bin/bash
#SBATCH --partition=<partition-name>
#SBATCH --job-name=<job-name>
#SBATCH --ntasks=2
#SBATCH --mem=64G
#SBATCH --mail-user=<your-email>
#SBATCH --time=03-12:00:00
#SBATCH --output=%j_%x.out
#SBATCH --error=%j_%x.err

# SLURM template for Bulk-RNA-seq: fill in the <...> fields and the path of the conda installation, then
# submit from this folder with: sbatch submit.sh

source /path/to/baseenv/bin/activate upstream

# Edit config/analysis.yaml (or pass another config file) before submitting.
# The first command removes a stale lock left by a killed run; the second runs the pipeline and
# re-runs the jobs that did not finish.
snakemake --configfile=config/analysis.yaml all --cores 2 --unlock
snakemake --configfile=config/analysis.yaml all --cores 2 --resources mem_mb=64000 --rerun-incomplete