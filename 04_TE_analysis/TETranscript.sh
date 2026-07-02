#!/bin/bash
# =============================================================================
# TEtranscripts — Transposable Element (TE) expression analysis
# Comparison: 333HL (BPTF KO, 3 replicates) vs 811NH (WT, 2 replicates)
# Cell type: ML (Mixed-Lineage / BL)
#
# Flags:
#   --sortByPos   input BAMs are coordinate-sorted (not name-sorted)
#   --format BAM  BAM input (vs SAM)
#   --mode multi  allow multi-mapping reads to contribute to TE counts
#                 CRITICAL for TEs — most TE copies are nearly identical,
#                 so unique-mapping reads drastically undercount TE expression
#   -f 0.05       FDR threshold for DE output
#
# Genome annotation files (mm10):
#   --GTF: protein-coding gene annotation (for gene-level counting)
#   --TE:  RepeatMasker-based TE annotation (mm10_rmsk_TE.gtf)
#
# Output prefix (--project): TEtranscripts writes <project>_DESeq2_TE_analysis.txt
# =============================================================================

module load TEtranscripts/2.2.3-foss-2021b-Python-3.9.6

TEtranscripts \
    --sortByPos \
    --format BAM \
    --mode multi \
    -c KO1/ML.bam KO2/ML.bam KO3/ML.bam \
    -t WT1/ML.bam WT2/ML.bam \
    --project TETrans_ML_KOvWT \
    --GTF /grid/dossantos/home/chatter/genome/cds07genes.gtf \
    --TE  /grid/dossantos/home/chatter/genome/mm10_rmsk_TE.gtf \
    -f 0.05
