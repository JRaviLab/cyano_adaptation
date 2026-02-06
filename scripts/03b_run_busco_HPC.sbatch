#!/bin/bash
#SBATCH --partition=amilan
#SBATCH --job-name=busco_array
#SBATCH --output=busco_array.%A_%a.out
#SBATCH --time=06:00:00
#SBATCH --account=amc-general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --qos=normal
#SBATCH --array=1-503%50

cd "${SLURM_SUBMIT_DIR}" || exit 1

mkdir -p containers apptainer_cache apptainer_tmp

export TMPDIR=$PWD/busco_jobs/tmp_slurm_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
mkdir -p "$TMPDIR"
mkdir -p busco_jobs

export BUSCO_WAIT_LINEAGE_SEC=3600
export BUSCO_WAIT_MANIFEST_SEC=600
export APPTAINER_CACHEDIR=$PWD/apptainer_cache
export APPTAINER_TMPDIR=$PWD/apptainer_tmp
mkdir -p "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR"

module load singularity
module load R

APPT_BIN=$(command -v apptainer || command -v singularity)
if [[ -z "$APPT_BIN" ]]; then
  echo "ERROR: apptainer/singularity not found on PATH" >&2
  exit 1
fi

SIF=$PWD/containers/busco_v6.0.0_cv1.sif

if [[ "${SLURM_ARRAY_TASK_ID}" -eq 1 ]]; then
  if [[ ! -s "$SIF" ]]; then
    "$APPT_BIN" pull "$SIF" docker://ezlabgva/busco:v6.0.0_cv1
  fi
fi

while [[ ! -s "$SIF" ]]; do
  sleep 10
done

export BUSCO_SIF="$SIF"

Rscript scripts/03_run_busco.R
