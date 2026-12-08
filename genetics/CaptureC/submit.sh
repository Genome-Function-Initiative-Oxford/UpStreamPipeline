#!/bin/bash
#SBATCH --partition=<partition-name>
#SBATCH --job-name=<job-name>
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --mail-user=<your-email>
#SBATCH --time=06-23:59:59
#SBATCH --output=%j_%x.out
#SBATCH --error=%j_%x.err

# SLURM template for the NG Capture-C pipeline: fill in the <...> fields and the conda path, then run
# "sbatch submit.sh" from this folder. --cores should match --cpus-per-task.

# Activate the shared conda environment (envs/upstream.yml).
source /path/to/baseenv/bin/activate upstream

# Unlock the folder (after an interrupted run), then run the pipeline, redoing any incomplete step.
snakemake --configfile=config/analysis.yaml all --cores 8 --unlock
snakemake --configfile=config/analysis.yaml all --cores 8 --rerun-incomplete
