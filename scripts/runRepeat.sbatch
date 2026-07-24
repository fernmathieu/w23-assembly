#!/usr/bin/env bash
#SBATCH --account=bcmeyersgrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=50
#SBATCH --mem=400G
#SBATCH --nodes=1
#SBATCH --time=1-24:00:00
#SBATCH --export=ALL
#SBATCH --output=logs/slurm-%j.out
#SBATCH --error=logs/slurm-%j.err
#set -euo pipefail

module load conda

mamba run -n rm1 \
	RepeatMasker -species maize -pa 12 -dir newrepeat \
	-xsmall contamination-w23-hifi/cleaned_w23-hifi.fasta 
