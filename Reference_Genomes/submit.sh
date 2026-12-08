#!/bin/bash
# SLURM job that runs the Reference_Genomes pipeline: fill in the <...> fields, then submit from this folder with sbatch submit.sh.
#SBATCH --partition=<partition-name>
#SBATCH --job-name=<job-name>
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --mail-user=<your-email>
#SBATCH --time=01-00:00:00
#SBATCH --output=%j_%x.out
#SBATCH --error=%j_%x.err

source /path/to/baseenv/bin/activate upstream

# Select and edit the config file. --unlock clears a lock left by an interrupted run;
# --rerun-incomplete redoes the files of jobs that did not finish.
snakemake --configfile=config/analysis.yaml all --cores 8 --unlock
snakemake --configfile=config/analysis.yaml all --cores 8 --rerun-incomplete
