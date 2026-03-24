#!/bin/bash
#SBATCH --partition=amilan
#SBATCH --job-name=bakta_array
#SBATCH --output=bakta_array.%A_%a.out
#SBATCH --time=12:00:00
#SBATCH --account=amc-general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --qos=normal
#SBATCH --array=1-503%50

# Submit from the repository root!
cd "${SLURM_SUBMIT_DIR}" || exit 1

# Local directories for this job
mkdir -p containers apptainer_cache apptainer_tmp bin

# Per-task temp directory
export TMPDIR=$PWD/tmp_slurm_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
mkdir -p "$TMPDIR"

# Apptainer cache/tmp
export APPTAINER_CACHEDIR=$PWD/apptainer_cache
export APPTAINER_TMPDIR=$PWD/apptainer_tmp
mkdir -p "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR"

# Set TMP + locale inside container (helps Bakta + dependencies)
export APPTAINERENV_TMPDIR=/tmp
export APPTAINERENV_TMP=/tmp
export APPTAINERENV_TEMP=/tmp
export APPTAINERENV_TEMPDIR=/tmp
export APPTAINERENV_LC_ALL=C
export APPTAINERENV_LANG=C

# Load modules (update as needed for your HPC cluster)
module load singularity
module load R

# Pull and cache the container as a SIF once while other workers wait
SIF=$PWD/containers/bakta_v1.11.4.sif

# Defining in case somebody tries on an HPC cluster where naming differs
APPT_BIN=$(command -v apptainer || command -v singularity)
if [[ -z "$APPT_BIN" ]]; then
  echo "ERROR: apptainer/singularity not found on PATH" >&2
  exit 1
fi

# One worker is given the job of converting the Docker container
if [[ "${SLURM_ARRAY_TASK_ID}" -eq 1 ]]; then
  if [[ ! -s "$SIF" ]]; then
    "$APPT_BIN" pull "$SIF" docker://oschwengers/bakta:v1.11.4
  fi
fi

# The other workers wait for the SIF image to appear
while [[ ! -s "$SIF" ]]; do
  sleep 10
done

# Export for the unified R script to prefer the local SIF
export BAKTA_SIF="$SIF"

# Run Bakta (array mode is automatic when SLURM_ARRAY_TASK_ID is set)
Rscript scripts/04_run_bakta.R