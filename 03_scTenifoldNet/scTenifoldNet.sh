#!/bin/bash
# =============================================================================
# SGE job script — scTenifoldNet GRN comparison (333HL KO vs 811NH WT)
# Submit with:  qsub scTenifoldNet.sh
# Runtime is long (~hours) — both HA and H0 runs are in one job
# =============================================================================
#$ -N scTenifoldNet_333_811
#$ -cwd
#$ -pe threads 4
#$ -l m_mem_free=8G
#$ -o logs/scTenifoldNet.out
#$ -e logs/scTenifoldNet.err

module load EBModules
module load SingleCell-Conda/1.0-foss-2021b
module load R/4.2.0-foss-2021b

mkdir -p logs

Rscript scTenifoldNet.R
