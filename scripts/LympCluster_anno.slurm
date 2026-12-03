#!/bin/bash
#SBATCH --job-name=Annotate_Lymph
#SBATCH --output=/scratch/mskmoe003/Sc-rnaseq/projects/nhp_work/logs/annotate_lymph_%j.out
#SBATCH --error=/scratch/mskmoe003/Sc-rnaseq/projects/nhp_work/logs/annotate_lymph_%j.err
#SBATCH --account=medicine
#SBATCH --partition=ada
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --mail-user=mskmoe003@myuct.ac.za
#SBATCH --mail-type=ALL

set -euo pipefail

module purge
module load R/R-4.5.2

export R_LIBS_USER=/scratch/mskmoe003/Sc-rnaseq/Rlibs/4.5

which Rscript
Rscript --version

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

cd /scratch/mskmoe003/Sc-rnaseq/projects/nhp_work

mkdir -p logs
mkdir -p output/annotation/figure4A

Rscript scripts/Review_CD8b_candidate.R
