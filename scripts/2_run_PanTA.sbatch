#!/bin/bash

#SBATCH --partition=amilan
#SBATCH --job-name=panta_full_cyano_noAln
#SBATCH --output=panta_full_cyano_noAln.%j.out
#SBATCH --time=00:30:00
#SBATCH --account=amc-general
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --qos=normal

$USERNAME="ebrenner1"
export PIP_CACHE_DIR=/scratch/alpine/.xsede.org/$USERNAME/Temporary
export TMP=/scratch/alpine/.xsede.org/$USERNAME/Temporary
export TEMP=/scratch/alpine/.xsede.org/$USERNAME/Temporary
export TMPDIR=/scratch/alpine/.xsede.org/$USERNAME/Temporary
export TEMPDIR=/scratch/alpine/.xsede.org/$USERNAME/Temporary

# Load miniforge for prepare for conda environment
module load miniforge

# Load up preinstalled PanTA conda environment
# Built using conda instructions on their GitHub
# https://github.com/amromics/panta
mamba activate /pl/active/jravilab/CondaEnvironments/panta

# Change active directory to manuscript scripts directory
cd /pl/active/jravilab/cyano/manuscript/scripts

# Call PanTA, feed in gffs, cat each line from the file, use 16 threads,
# -s to avoid splitting paralogs, otherwise explictly using defaults
panta main -g $(cat ../data/combined_gff_paths.txt) -o ../data/PanTA_All_NoAlignments -b diamond -i 0.7 --LD 0.7 --AL 0.0 --AS 0.0 -e 1e-06 -t 16 --table 11 -s
