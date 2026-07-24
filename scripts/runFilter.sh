#!/bin/bash
#SBATCH -J deltafilter_test
#SBATCH -A bcmeyersgrp
#SBATCH -p high
#SBATCH -c 1
#SBATCH --mem=64G
#SBATCH -t 8-12:00:00
#SBATCH -o logs/deltafilter_test_%j.out
#SBATCH -e logs/deltafilter_test_%j.err

set -euo pipefail

module load conda

mamba run -n mummer4 which delta-filter

mamba run -n mummer4 delta-filter -1 \
  /quobyte/bcmeyersgrp/tell/w23/nucmer/b73vw23.w23-hifi.delta \
  > /quobyte/bcmeyersgrp/tell/w23/nucmer/b73vw23.w23-hifi.1delta \
  2> /quobyte/bcmeyersgrp/tell/w23/nucmer/b73vw23.w23-hifi.log
