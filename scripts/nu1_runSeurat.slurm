#!/bin/bash
#SBATCH --job-name=Seurat_NHP
#SBATCH --output=/scratch/mskmoe003/Sc-rnaseq/projects/nhp_work/logs/seurat_%j.out
#SBATCH --error=/scratch/mskmoe003/Sc-rnaseq/projects/nhp_work/logs/seurat_%j.err
#SBATCH --account=medicine
#SBATCH --partition=ada
#SBATCH --time=48:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --mail-user=mskmoe003@myuct.ac.za
#SBATCH --mail-type=ALL

set -euo pipefail

PROJECT_DIR="/scratch/mskmoe003/Sc-rnaseq/projects/nhp_work"
R_SCRIPT="${PROJECT_DIR}/scripts/LymphocytePipeline.R"

module purge
module load R/R-4.5.2

export R_LIBS_USER=/scratch/mskmoe003/Sc-rnaseq/Rlibs/4.5

Rscript -e 'library(Seurat); library(glmGamPoi); library(edgeR); cat("Required packages loaded successfully\n")'

echo "Job ID: ${SLURM_JOB_ID}"
echo "Host: $(hostname)"
echo "Submission directory: ${SLURM_SUBMIT_DIR}"
echo "Project directory: ${PROJECT_DIR}"
echo "R script: ${R_SCRIPT}"

which R
which Rscript
R --version

if [[ ! -d "${PROJECT_DIR}" ]]; then
    echo "ERROR: Project directory does not exist: ${PROJECT_DIR}" >&2
    exit 1
fi

if [[ ! -f "${R_SCRIPT}" ]]; then
    echo "ERROR: R script does not exist: ${R_SCRIPT}" >&2
    exit 1
fi

mkdir -p "${PROJECT_DIR}/logs"
mkdir -p "${PROJECT_DIR}/checkpoints"
mkdir -p "${PROJECT_DIR}/output/plots"
mkdir -p "${PROJECT_DIR}/output/pseudobulk"

cd "${PROJECT_DIR}"

echo "Current working directory: $(pwd)"
echo "R script details:"
ls -lh "${R_SCRIPT}"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

Rscript "${R_SCRIPT}"
