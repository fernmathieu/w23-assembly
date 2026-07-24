#!/usr/bin/env bash
#SBATCH --account=bcmeyersgrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=25
#SBATCH --mem=50G
#SBATCH --nodes=1
#SBATCH --time=1-24:00:00
#SBATCH --export=ALL
#SBATCH --output=logs/slurm-%j.out
#SBATCH --error=logs/slurm-%j.err
#set -euo pipefail

echo "loading mamba"
module load conda
echo "mamba loaded"

#echo "loading environment"
#mamba activate sm
#echo "environment loaded"

echo "Jobs alloted: "
echo $SLURM_CPUS_PER_TASK
echo "Memory allotted: "
echo $SLURM_MEM_PER_NODE

# need this for the gdocker rules
wd=$(pwd)
export APPTAINER_CACHEDIR=${wd}/apptainer/cache
export APPTAINER_TMPDIR=${wd}/apptainer/tmp
export SINGULARITY_CACHEDIR=$APPTAINER_CACHEDIR
export SINGULARITY_TMPDIR=$APPTAINER_TMPDIR

mkdir -p "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR"

echo "running snakemake"
mamba run -n sm snakemake --snakefile assembly.smk \
	-j $SLURM_CPUS_PER_TASK \
	-p \
	--resources mem_mb=$SLURM_MEM_PER_NODE   \
	--config total_threads=$SLURM_CPUS_PER_TASK \
	--rerun-incomplete \
	--use-conda \
	--sdm apptainer \
	--apptainer-args="--nv" \
	--default-resources \
      slurm_account=$SLURM_JOB_ACCOUNT \
      slurm_partition=$SLURM_JOB_PARTITION \
      mem_mb=16000 \
      cpus_per_task=4 \
      runtime=1440 \
	--rerun-triggers mtime --unlock #--dry-run # #unlock