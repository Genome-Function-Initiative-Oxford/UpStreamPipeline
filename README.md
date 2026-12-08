# Upstream pipelines repository

"Upstream" analysis covers the steps from the raw sequencing output (fastq files) to files that a researcher can look at and interpret: aligned reads (BAM), coverage tracks (bigWig), peaks, gene counts, contact maps and UCSC genome browser tracks. The pipelines in this repository let wet-lab scientists analyse their own data reproducibly, **without writing any code**: every analysis is set up by editing one configuration file, which explains each option in plain language, and is run with one command.

The pipelines are built with [Snakemake](https://snakemake.readthedocs.io/en/stable/) and share one conda environment with fixed program versions, so the same data always give the same results.

***

## Which pipeline do I need?

| Your data | Pipeline | What you get |
|---|---|---|
| ChIP-seq, ATAC-seq, DNase-seq (bulk) | [CATCH-UP](genetics/CATCH-UP) | BAMs, bigWigs (ZEN or RPKM normalised), peaks (MACS3 or LanceOtron), QC reports, UCSC tracks |
| ChIP-seq with a spike-in genome, to compare conditions | [ChIP-Seq-Calibrated](genetics/ChIP-Seq-Calibrated) | BAMs downsampled by the spike-in (calibrated), bigWigs, peaks, QC reports, UCSC tracks |
| NG Capture-C | [CaptureC](genetics/CaptureC) | reporter counts of each capture point, bigWigs, plots comparing the conditions (PyDESeq2), UCSC tracks |
| Tiled Capture-C (Tiled-C) | [tCaptureC](genetics/tCaptureC) | contact maps (raw and ICE-normalised), heatmaps, virtual Capture-C plots, Juicebox (.hic) files, UCSC tracks |
| Bulk RNA-seq | [Bulk-RNA-seq](transcriptomics/Bulk-RNA-seq) | BAMs (STAR), bigWigs, read counts per gene (featureCounts), QC reports, UCSC tracks |

Two helper pipelines prepare the genome files that the pipelines above need:

| Helper | What it does |
|---|---|
| [Reference_Genomes](Reference_Genomes) | Downloads any genome from [UCSC goldenPath](https://hgdownload.soe.ucsc.edu/goldenPath) (fasta, chromosome sizes and, optionally, a gene annotation) and builds the indexes you choose: bowtie, bowtie2, bwa, bwa-mem2, STAR. |
| [Build-Calibration-Genome](genetics/ChIP-Seq-Calibrated/Build-Calibration-Genome) | Joins your genome and the spike-in genome into one genome and indexes it, for ChIP-Seq-Calibrated. |

Each pipeline has its own README with the full explanation: inputs, options, steps and outputs.

### How the pipelines fit together

```
 Reference_Genomes  ─────────────►  CATCH-UP              (bowtie2 or bwa-mem2 index)
 (run once per genome)  ─────────►  Bulk-RNA-seq          (STAR index + gene annotation)
                        ─────────►  CaptureC              (fasta, bowtie index)
                        ─────────►  tCaptureC             (fasta, chromosome sizes, bowtie2 index)

 Build-Calibration-Genome  ──────►  ChIP-Seq-Calibrated   (target + spike-in bowtie2 index)
 (run once per genome pair)
```

- **Genome files:** build them once, then write their full paths in the config of each pipeline. The configs say which file goes where.
- **UCSC visualisation:** every main pipeline writes a UCSC `trackDb.txt`. If you have a public web folder and set it in the config, the pipeline also copies the tracks there together with a track hub (`hub.txt`), which you load in UCSC (My Data > Track Hubs > Connected Hubs).
- **Shared tools:** `tools/` holds code used by several pipelines, e.g., ZEN (Zone Equalisation Normalisation) for bigWig normalisation in CATCH-UP and Bulk-RNA-seq.

***

## Getting started

Everything below is done once. Then follow the README of the pipeline you need.

### 1. Clone the repository
```
git clone git@github.com:Genome-Function-Initiative-Oxford/UpStreamPipeline.git
cd UpStreamPipeline
```

### 2. Install conda (if you do not have it)
Check whether conda is installed:
```
which conda
```
If this prints a path (e.g., `~/miniforge3/condabin/conda`), go to step 3. Otherwise install [Miniforge](https://github.com/conda-forge/miniforge), which includes mamba (a faster conda):
```
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh
```
and follow the instructions on screen. Close and reopen the terminal at the end.

### 3. Create the `upstream` environment
From the `UpStreamPipeline` folder:
```
conda activate base
mamba env create --file=envs/upstream.yml      # or: conda env create --file=envs/upstream.yml (slower)
```
This takes a while (it installs all the programs used by the pipelines). The versions are fixed in [envs/upstream.yml](envs/upstream.yml).

### 4. Activate it
```
conda activate upstream
```
Activate it every time you open a new terminal to run a pipeline.

***

## Running a pipeline

Every pipeline is run in the same way. The details are written at the top of its `config/analysis.yaml` ("HOW TO RUN").

1. **Go into the pipeline folder:** every command is run from there, e.g. `cd genetics/CATCH-UP`.
2. **Prepare the inputs:** put your fastq files in one folder and, where the pipeline asks for it, list your samples in its text files (e.g., `1_fastqfile_home_dir.txt`). The config shows the format with examples.
3. **Edit `config/analysis.yaml`:** replace every value written as `<...>` and check the others. Rules that apply to every config:
   - keep the double quotes around text values, e.g. `"mm39"`;
   - yes/no options are written `"True"` or `"False"`, with the quotes and the capital letter;
   - write full paths (starting with `/`) and no `/` at the end of a folder;
   - do not change the names on the left of `:` or the "Folders (DO NOT touch)" section.
4. **Dry run (nothing is run):** it lists the steps that would run, or says what is wrong in the config:
   ```
   snakemake --configfile=config/analysis.yaml all --cores 2 -n
   ```
5. **Run on the cluster:** edit `submit.sh` (fill in the `<...>` fields: partition, email, path of your conda installation) and submit it:
   ```
   sbatch submit.sh
   ```
   To run without a cluster, use the same command as the dry run without `-n`.
6. **Results:** everything is written in a folder named as `analysis_name` (set in the config), inside the pipeline folder. In CATCH-UP, ChIP-Seq-Calibrated and Bulk-RNA-seq it contains:
   - `results/`: the outputs of each step, in numbered folders (BAMs, bigWigs, peaks, counts, UCSC tracks);
   - `QCs/`: quality reports; open the `*_multiqc.html` files in a browser;
   - `logs/`: one log per step; look here first if a step fails.

   The README of each pipeline describes its own output folders.

### Good to know
- **Resubmitting continues the run:** if a run stops (e.g., time limit), submit `submit.sh` again: finished steps are not repeated.
- **Intermediate files** are deleted as soon as no step needs them, to save space; set `keep_intermediate_files: "True"` in the config to keep them.
- **Sample lists are read only the first time** (CATCH-UP, ChIP-Seq-Calibrated, Bulk-RNA-seq): after changing them for an existing `analysis_name`, delete `<analysis_name>/results/00_fastq_home_dir/` (or use a new `analysis_name`).
- **A new analysis = a new `analysis_name`:** keep one folder per analysis, so results are never mixed.

***

## Troubleshooting

- **Clusters with environment modules:** do not load any module (`module load ...`) in the terminal where you run the pipelines: modules can clash with the conda environment and make programs crash. If you loaded some, run `module purge` before `conda activate upstream`.
- **"Directory cannot be locked" error:** a previous run was killed while running. `submit.sh` already removes the lock; when running by hand, run the same command with `--unlock` first, then run it again without it.
- **Python packages installed in your home folder** (`~/.local`) can be picked up instead of the environment's ones; if a Python step fails with an import or version error, run `export PYTHONNOUSERSITE=1` before running the pipeline.
- **Installation:** the pipelines are developed and tested on Linux (Slurm cluster). For any installation error, please open an [issue](https://github.com/Genome-Function-Initiative-Oxford/UpStreamPipeline/issues).

***

## Reproducibility :repeat:
The program versions are fixed in [envs/upstream.yml](envs/upstream.yml). For a publication, you can also save the exact versions of your installed environment:
```
conda env export -n upstream > upstream_environment_versions.yml
```
Each analysis also keeps its own `config/analysis.yaml` settings and logs, which record how it was run.

## Updating the pipelines :construction:
To get the latest version, from the `UpStreamPipeline` folder:
```
git pull
```
If `envs/upstream.yml` changed, update the environment too:
```
mamba env update --file=envs/upstream.yml --prune
```

***

## Licence
This repository is released under the [MIT licence](LICENSE). Third-party code included in it (HiC-Pro, juicer_tools and ZEN) keeps its own licence, and HiCPlotter and the CCanalyser scripts (CaptureC) are credited to their authors, as listed in [LICENSE](LICENSE).

## Contact us
If you have any suggestions, spot any errors, or have any questions regarding the pipelines, please contact us at any time.

:email: &emsp; [simone.riva@imm.ox.ac.uk](mailto:simone.riva@imm.ox.ac.uk)
