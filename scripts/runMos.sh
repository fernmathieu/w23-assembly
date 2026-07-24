#!/bin/bash

mamba activate .snakemake/conda/c07e193a989acab52a6629ada01eb238_

mosdepth -t 8 -b 10000 /quobyte/bcmeyersgrp/tell/w23/map/w23-hifi.mosdepth /quobyte/bcmeyersgrp/tell/w23/map/w23-hifi.hifi_vs_contigs.bam