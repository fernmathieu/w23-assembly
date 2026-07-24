#!/usr/bin/env bash

echo "loading mamba"
module load conda
echo "mamba loaded"

# need this for the gdocker rules
#wd=$(pwd)

#export APPTAINER_CACHEDIR=${wd}/apptainer/cache
#export APPTAINER_TMPDIR=${wd}/apptainer/tmp
#export SINGULARITY_CACHEDIR=$APPTAINER_CACHEDIR
#export SINGULARITY_TMPDIR=$APPTAINER_TMPDIR

#mkdir -p "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR"


#echo "PWD: $(pwd)"
#echo "PWD realpath: $(realpath .)"
#cho "HOME: $HOME"
#echo "APPTAINER_CACHEDIR: $APPTAINER_CACHEDIR"
#echo "APPTAINER_TMPDIR: $APPTAINER_TMPDIR"
#df -h "$APPTAINER_CACHEDIR"


echo "running snakemake"
mamba run -n sm snakemake --snakefile assembly.smk \
	-j 8 \
	-p \
	--rerun-incomplete \
	--use-conda \
	--sdm apptainer \
	--apptainer-args="--nv" \
	--executor slurm \
	--default-resources \
      slurm_account=bcmeyersgrp \
      slurm_partition=high \
      mem_mb=16000 \
      cpus_per_task=4 \
      runtime=1440 \
      phasis_lock=1 \
	--rerun-triggers mtime #--unlock #--dry-run # #unlock #--config total_threads=4 \
