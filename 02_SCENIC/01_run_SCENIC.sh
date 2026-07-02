#!/bin/bash
# =============================================================================
# SGE job script — R-SCENIC pipeline (333HL + 811NH epithelial cells)
# Submit with:  qsub 01_run_SCENIC.sh
# =============================================================================
#$ -N SCENIC_333_811
#$ -cwd
#$ -pe threads 8
#$ -l m_mem_free=4G
#$ -o logs/scenic.out
#$ -e logs/scenic.err

module load EBModules
module load SingleCell-Conda/1.0-foss-2021b
module load R/4.2.0-foss-2021b

mkdir -p logs

Rscript 01_run_SCENIC.R
