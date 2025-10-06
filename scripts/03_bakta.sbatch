#!/bin/bash
#SBATCH --job-name=bakta_annotation
#SBATCH --output=bakta_annotation.%A_%a.out
#SBATCH --error=bakta_annotation.%A_%a.err
#SBATCH --time=05:00:00
#SBATCH --cpus-per-task=4
#SBATCH --array=0-971
#SBATCH --partition=amilan
#SBATCH --qos=normal

# Load environment
module load miniforge
mamba activate bakta

# Bakta accepts bacterial genomes and plasmids (complete / draft assemblies) in (zipped) fasta format
# Bakta accepts pre-annotated (a priori), user-provided feature regions via --regions in either GFF3 or GenBank format
# Currently, only CDS are supported
# Bakta accepts user-provided trusted protein sequences via --proteins in either GenBank (CDS features) or Fasta format
# Bakta accepts user-provided trusted HMMs via --hmms in HMMER's text format. 

# Define directories
INPUT_DIR="/path/to/cyano/ncbi_dataset/data"
BAKTA_DB="/path/to/cyano/Bakta_DB/db/db_v6/db"
OUTPUT_DIR="/path/to/cyano/bakta_output"
TEMP_DIR="/path/to/cyano/Temporary"

# === Get list of assembly directories ===
ASSEMBLY_DIRS=($(find "$INPUT_DIR" -mindepth 1 -maxdepth 1 -type d | sort))
ASSEMBLY_DIR="${ASSEMBLY_DIRS[$SLURM_ARRAY_TASK_ID]}"

# === Extract sample name and .fna file ===
SAMPLE_NAME=$(basename "$ASSEMBLY_DIR")
FNA_FILE=$(find "$ASSEMBLY_DIR" -name '*_genomic.fna' | head -n 1)

# === Run Bakta if the file exists ===
if [ -f "$FNA_FILE" ]; then
    echo "Running Bakta for $SAMPLE_NAME..."

    bakta --db "$BAKTA_DB" \
          --genus Prochlorococcus \
          --species marinus \
          --compliant \
          --threads "$SLURM_CPUS_PER_TASK" \
          --tmp-dir "$TEMP_DIR" \
          --output "$OUTPUT_DIR/$SAMPLE_NAME" \
          --prefix "$SAMPLE_NAME" \
          --verbose \
          --force \
          "$FNA_FILE"
else
    echo "No .fna file found in $ASSEMBLY_DIR"
fi
