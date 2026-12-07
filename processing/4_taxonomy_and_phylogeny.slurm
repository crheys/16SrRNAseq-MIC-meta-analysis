#!/bin/bash
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=64G
#SBATCH --output=%j-%x.out
#SBATCH --error=%j-%x.err

set -euo pipefail

# ============================================================
# STUDY TO PROCESS
# Must exactly match one unique value in the metadata "study"
# column and the directory name used by the previous scripts.
# ============================================================

STUDY="PRJNA438384_central_red_sea_zinc_B"
DATASET="$STUDY"

# Pre-trained QIIME 2 classifier compatible with your QIIME release.
CLASSIFIER="/iridisfs/scratch/ch5g20/MIC/16S_comparison/reference_databases/silva-138.2_region_specific/classifiers/341F-806R-NW_SILVA138.2.qza"

# ============================================================
# PATHS
# ============================================================

METADATA_CSV="/iridisfs/scratch/ch5g20/MIC/16S_comparison/metadata/16S_metadata.csv"
BASE="/iridisfs/scratch/ch5g20/MIC/16S_comparison/qiime2_artifacts/${DATASET}"
DADA2_DIR="${BASE}/dada2"
OUT_DIR="${BASE}/taxonomy_phylogeny"
QIIME2_CONTAINER="${HOME}/software/qiime2-2026.4.sif"
BIND_PATH="/iridisfs/scratch/ch5g20:/iridisfs/scratch/ch5g20"
LOG_FILE="${OUT_DIR}/taxonomy_phylogeny_log.txt"

TABLE="${DADA2_DIR}/table.qza"
REP_SEQS="${DADA2_DIR}/rep-seqs.qza"
METADATA="${DADA2_DIR}/${DATASET}_qiime_metadata.tsv"

TAXONOMY="${OUT_DIR}/taxonomy.qza"
TAXONOMY_QZV="${OUT_DIR}/taxonomy.qzv"
TAXA_BARPLOT="${OUT_DIR}/taxa-barplot-unfiltered.qzv"
ALIGNED="${OUT_DIR}/aligned-rep-seqs.qza"
MASKED="${OUT_DIR}/masked-aligned-rep-seqs.qza"
UNROOTED="${OUT_DIR}/unrooted-tree.qza"
ROOTED="${OUT_DIR}/rooted-tree.qza"
VISUALISATION="${OUT_DIR}/taxa-bar-plots.qzv"

mkdir -p "$OUT_DIR"

log() {
    echo "[$(date '+%F %T')] $*" | tee -a "$LOG_FILE"
}

on_error() {
    local exit_code=$?
    local line_number=$1
    log "ERROR: Script failed at line ${line_number} (exit ${exit_code})."
    exit "$exit_code"
}
trap 'on_error $LINENO' ERR

# ============================================================
# CHECK BASE INPUTS
# ============================================================

[[ -f "$METADATA_CSV" ]] || { echo "ERROR: Metadata file missing: $METADATA_CSV"; exit 1; }
[[ -f "$QIIME2_CONTAINER" ]] || { echo "ERROR: QIIME 2 container missing: $QIIME2_CONTAINER"; exit 1; }

# ============================================================
# VALIDATE STUDY AGAINST MASTER METADATA
# ============================================================

METADATA_ASSIGNMENTS="$(
python - "$METADATA_CSV" "$STUDY" <<'PYTHON'
import csv
import os
import shlex
import sys

metadata_file = sys.argv[1]
study = sys.argv[2]
required_columns = {"study", "bioproject", "classifier_name"}

with open(metadata_file, newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle)
    missing_columns = required_columns.difference(reader.fieldnames or [])
    if missing_columns:
        raise SystemExit(
            "ERROR: Metadata is missing required column(s): "
            + ", ".join(sorted(missing_columns))
        )
    rows = [
        row for row in reader
        if (row.get("study") or "").strip() == study
    ]

if not rows:
    raise SystemExit(f"ERROR: No metadata rows found for study {study}")

bioprojects = {
    (row.get("bioproject") or "").strip()
    for row in rows
    if (row.get("bioproject") or "").strip()
}
if len(bioprojects) != 1:
    raise SystemExit(
        f"ERROR: Expected one BioProject for study {study}; found: "
        + (", ".join(sorted(bioprojects)) or "none")
    )

classifier_names = {
    os.path.basename((row.get("classifier_name") or "").strip())
    for row in rows
    if (row.get("classifier_name") or "").strip()
}
if len(classifier_names) != 1:
    raise SystemExit(
        f"ERROR: Expected one classifier_name for study {study}; found: "
        + (", ".join(sorted(classifier_names)) or "none")
    )

print(f"BIOPROJECT={shlex.quote(next(iter(bioprojects)))}")
print(f"METADATA_CLASSIFIER_NAME={shlex.quote(next(iter(classifier_names)))}")
print(f"N_METADATA_SAMPLES={len(rows)}")
PYTHON
)" || {
    echo
    echo "ERROR: Could not validate metadata for study:"
    echo "  $STUDY"
    echo "Metadata file used:"
    echo "  $METADATA_CSV"
    exit 1
}

eval "$METADATA_ASSIGNMENTS"

: > "$LOG_FILE"
log "Study: $STUDY"
log "BioProject: $BIOPROJECT"
log "Metadata samples: $N_METADATA_SAMPLES"
log "Dataset directory: $DATASET"
log "Classifier: $CLASSIFIER"

if [[ "$(basename "$CLASSIFIER")" != "$METADATA_CLASSIFIER_NAME" ]]; then
    log "ERROR: Selected classifier does not match metadata."
    log "Classifier in script:   $(basename "$CLASSIFIER")"
    log "Classifier in metadata: $METADATA_CLASSIFIER_NAME"
    exit 1
fi

for f in "$TABLE" "$REP_SEQS" "$METADATA" "$CLASSIFIER" "$QIIME2_CONTAINER"; do
    [[ -f "$f" ]] || { log "ERROR: Required file missing: $f"; exit 1; }
done

for f in "$TAXONOMY" "$TAXONOMY_QZV" "$TAXA_BARPLOT" "$ALIGNED" "$MASKED" "$UNROOTED" "$ROOTED" "$VISUALISATION"; do
    [[ ! -e "$f" ]] || { log "ERROR: Output already exists: $f"; exit 1; }
done

module load apptainer

log "Classifying ASVs with: $CLASSIFIER"
apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
    qiime feature-classifier classify-sklearn \
        --i-classifier "$CLASSIFIER" \
        --i-reads "$REP_SEQS" \
        --p-n-jobs "$SLURM_CPUS_PER_TASK" \
        --o-classification "$TAXONOMY" \
        --verbose

log "Creating taxonomy table and initial taxa bar plot."
apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
    qiime metadata tabulate \
        --m-input-file "$TAXONOMY" \
        --o-visualization "$TAXONOMY_QZV"

apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
    qiime taxa barplot \
        --i-table "$TABLE" \
        --i-taxonomy "$TAXONOMY" \
        --m-metadata-file "$METADATA" \
        --o-visualization "$TAXA_BARPLOT"

log "Building MAFFT/FastTree phylogeny."
apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
    qiime phylogeny align-to-tree-mafft-fasttree \
        --i-sequences "$REP_SEQS" \
        --p-n-threads "$SLURM_CPUS_PER_TASK" \
        --o-alignment "$ALIGNED" \
        --o-masked-alignment "$MASKED" \
        --o-tree "$UNROOTED" \
        --o-rooted-tree "$ROOTED" \
        --verbose

log "Creating visualisation of classified sequences."
apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
    qiime taxa barplot \
        --i-table "$TABLE" \
        --i-taxonomy "$TAXONOMY" \
        --m-metadata-file "$METADATA" \
        --o-visualization "$VISUALISATION"

log "Completed successfully."
