#!/bin/bash
#SBATCH --partition=amilan
#SBATCH --job-name=ecotype_ML
#SBATCH --output=logs/ecotype_ML.out
#SBATCH --error=logs/ecotype_ML.err
#SBATCH --time=08:00:00
#SBATCH --account=amc-general
#SBATCH --nodes=1
#SBATCH --cpus-per-task=48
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

# Non-shuffled run
#echo "Running ecotype models"
#ECO_WORKERS=6 ECO_PERMUTE=FALSE Rscript scripts/09_ecotype_supervised_learning.R \
#  > logs/ecotype_ML_real.out 2> logs/ecotype_ML_real.err

# Single shuffled baseline
#echo "Running single shuffle ecotype models"
#ECO_WORKERS=6 ECO_PERMUTE=TRUE ECO_PERMUTE_MODE=global Rscript scripts/09_ecotype_supervised_learning.R \
#  > logs/ecotype_ML_global.out 2> logs/ecotype_ML_global.err

# Shuffle per-repeat run
echo "Running shuffled ecotype models"
ECO_WORKERS=6 ECO_PERMUTE=TRUE ECO_PERMUTE_MODE=per_repeat Rscript scripts/09_ecotype_supervised_learning.R \
  > logs/ecotype_ML_perrepeat.out 2> logs/ecotype_ML_perrepeat.err
