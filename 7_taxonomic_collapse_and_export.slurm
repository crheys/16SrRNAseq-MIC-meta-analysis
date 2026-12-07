#!/bin/bash
#SBATCH --time=03:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --output=%j-%x.out
#SBATCH --error=%j-%x.err

set -euo pipefail

# ============================================================
# EDIT FOR EACH DATASET
# ============================================================
DATASET="PRJNA1463029_china_shenyang_steel_MA"

# SILVA-style ranks: 2 phylum, 3 class, 4 order, 5 family, 6 genus,
# 7 species. Genus or family is usually safer for cross-region comparison.
COLLAPSE_LEVELS=(2 3 4 5 6)

# ============================================================
# PATHS
# ============================================================
BASE="/iridisfs/scratch/ch5g20/MIC/16S_comparison/qiime2_artifacts/${DATASET}"
DADA2_DIR="${BASE}/dada2"
FILTER_DIR="${BASE}/filtered"
TP_DIR="${BASE}/taxonomy_phylogeny"
OUT_DIR="${BASE}/exports"
QIIME2_CONTAINER="${HOME}/software/qiime2-2026.4.sif"
BIND_PATH="/iridisfs/scratch/ch5g20:/iridisfs/scratch/ch5g20"
LOG_FILE="${OUT_DIR}/export_log.txt"

TABLE="${FILTER_DIR}/table-filtered.qza"
SEQS="${FILTER_DIR}/rep-seqs-filtered.qza"
TAXONOMY="${TP_DIR}/taxonomy.qza"
TREE="${TP_DIR}/rooted-tree.qza"
METADATA="${DADA2_DIR}/${DATASET}_qiime_metadata.tsv"

mkdir -p "$OUT_DIR"
: > "$LOG_FILE"
log(){ echo "[$(date '+%F %T')] $*" | tee -a "$LOG_FILE"; }
trap 'log "ERROR at line $LINENO"' ERR

for f in "$TABLE" "$SEQS" "$TAXONOMY" "$TREE" "$METADATA" "$QIIME2_CONTAINER"; do
    [[ -f "$f" ]] || { log "ERROR: Required file missing: $f"; exit 1; }
done

module load apptainer

for level in "${COLLAPSE_LEVELS[@]}"; do
    COLLAPSED="${OUT_DIR}/table-level-${level}.qza"
    RELATIVE="${OUT_DIR}/relative-table-level-${level}.qza"
    EXPORT_LEVEL="${OUT_DIR}/level-${level}"

    log "Collapsing table at taxonomy level ${level}."
    apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
        qiime taxa collapse \
            --i-table "$TABLE" \
            --i-taxonomy "$TAXONOMY" \
            --p-level "$level" \
            --o-collapsed-table "$COLLAPSED"

    apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
        qiime feature-table relative-frequency \
            --i-table "$COLLAPSED" \
            --o-relative-frequency-table "$RELATIVE"

    mkdir -p "$EXPORT_LEVEL/counts" "$EXPORT_LEVEL/relative"
    apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
        qiime tools export --input-path "$COLLAPSED" --output-path "$EXPORT_LEVEL/counts"
    apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
        qiime tools export --input-path "$RELATIVE" --output-path "$EXPORT_LEVEL/relative"
done

log "Exporting ASV table, sequences, taxonomy, tree and metadata."
mkdir -p "$OUT_DIR/asv-table" "$OUT_DIR/sequences" "$OUT_DIR/taxonomy" "$OUT_DIR/tree"
apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" qiime tools export --input-path "$TABLE" --output-path "$OUT_DIR/asv-table"
apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" qiime tools export --input-path "$SEQS" --output-path "$OUT_DIR/sequences"
apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" qiime tools export --input-path "$TAXONOMY" --output-path "$OUT_DIR/taxonomy"
apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" qiime tools export --input-path "$TREE" --output-path "$OUT_DIR/tree"
cp "$METADATA" "$OUT_DIR/sample-metadata.tsv"

log "Completed successfully. BIOM files can be converted to TSV using: biom convert -i feature-table.biom -o table.tsv --to-tsv"
