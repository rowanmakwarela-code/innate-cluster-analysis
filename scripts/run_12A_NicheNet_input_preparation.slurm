#!/bin/bash
#SBATCH --job-name=NicheNet_12A
#SBATCH --account=medicine
#SBATCH --partition=ada
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --output=/scratch/mskmoe003/Sc-rnaseq/projects/nhp_work/logs/nichenet_12A_%j.out
#SBATCH --error=/scratch/mskmoe003/Sc-rnaseq/projects/nhp_work/logs/nichenet_12A_%j.err
set -euo pipefail
module purge
module load R/R-4.5.2
export R_LIBS_USER=/scratch/mskmoe003/Sc-rnaseq/Rlibs/4.5
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NHP_PROJECT_DIR=/scratch/mskmoe003/Sc-rnaseq/projects/nhp_work
cd "$NHP_PROJECT_DIR"
echo "Stage 12A job $SLURM_JOB_ID on $(hostname) at $(date)"
Rscript -e 'for (p in c("Seurat","SeuratObject","Matrix")) if (!requireNamespace(p,quietly=TRUE)) stop("Missing R package: ",p)'
Rscript scripts/12A_NicheNet_input_preparation.R
echo "Stage 12A finished at $(date)"
