#!/bin/bash
#SBATCH --partition=amilan
#SBATCH --job-name=depth_ML
#SBATCH --time=24:00:00
#SBATCH --account=amc-general
#SBATCH --nodes=1
#SBATCH --cpus-per-task=64
#SBATCH --qos=normal

cd /scratch/alpine/.xsede.org/ebrenner1/CyanoTest
mkdir -p logs

module purge
module load R

# Avoid thread oversubscription inside each future worker
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

# Non-permuted run
export DEPTH_WORKERS=4
export DEPTH_PERMUTE=false
export DEPTH_PERMUTE_MODE=none

echo "Running depth (non-permuted)..."
Rscript scripts/10_depth_supervised_learning.R 2>&1 | tee logs/depth_nonperm.log

# Single-shuffle run
export DEPTH_WORKERS=4
export DEPTH_PERMUTE=true
export DEPTH_PERMUTE_MODE=global

echo "Running depth (single global shuffle)..."
Rscript scripts/10_depth_supervised_learning.R 2>&1 | tee logs/depth_perm_global.log

# Per-repeat permutation run
export DEPTH_WORKERS=4
export DEPTH_PERMUTE=true
export DEPTH_PERMUTE_MODE=per_repeat

echo "Running depth (per-repeat shuffle)..."
Rscript scripts/10_depth_supervised_learning.R 2>&1 | tee logs/depth_perm_perrepeat.log