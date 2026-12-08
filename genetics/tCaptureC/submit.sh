#!/bin/bash
# SLURM job script: runs the whole pipeline from this folder (edit the #SBATCH lines and the environment path).
# --resources mem_mb should match --mem, so the juicer jobs running in parallel fit in the job memory.
#SBATCH --partition=<partition-name>
#SBATCH --job-name=<job-name>
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --mail-user=<your-email>
#SBATCH --time=03-12:00:00
#SBATCH --output=%j_%x.out
#SBATCH --error=%j_%x.err

source /path/to/baseenv/bin/activate upstream

# select and edit the config file accordingly
# unlock the working directory in case a previous run was killed, then run (resuming incomplete jobs)
snakemake --configfile=config/analysis.yaml all --cores 8 --unlock
snakemake --configfile=config/analysis.yaml all --cores 8 --resources mem_mb=64000 --rerun-incomplete