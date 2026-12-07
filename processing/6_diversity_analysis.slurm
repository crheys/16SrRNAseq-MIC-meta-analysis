#!/bin/bash
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=%j-%x.out
#SBATCH --error=%j-%x.err

set -euo pipefail

# ============================================================
# EDIT FOR EACH DATASET
# ============================================================
DATASET="PRJNA1462358_germany_monopile_S355MS_3months_21m"

# Select after inspecting filtered/table-filtered-summary.qzv.
# Samples below this depth are excluded from core metrics.
SAMPLING_DEPTH=1000

# A larger value controls the upper x-axis of alpha rarefaction.
# Usually set near the upper useful range of sample depths.
# choose a value around the third quartile of the sample depths in table-filtered-summary.qzv.
MAX_RAREFACTION_DEPTH=9000
RAREFACTION_STEPS=20
RAREFACTION_ITERATIONS=10

# ============================================================
# PATHS
# ============================================================
BASE="/iridisfs/scratch/ch5g20/MIC/16S_comparison/qiime2_artifacts/${DATASET}"
DADA2_DIR="${BASE}/dada2"
FILTER_DIR="${BASE}/filtered"
TP_DIR="${BASE}/taxonomy_phylogeny"
OUT_DIR="${BASE}/diversity"
QIIME2_CONTAINER="${HOME}/software/qiime2-2026.4.sif"
BIND_PATH="/iridisfs/scratch/ch5g20:/iridisfs/scratch/ch5g20"
LOG_FILE="${OUT_DIR}/diversity_log.txt"

TABLE="${FILTER_DIR}/table-filtered.qza"
TREE="${TP_DIR}/rooted-tree.qza"
METADATA="${DADA2_DIR}/${DATASET}_qiime_metadata.tsv"
ALPHA_RAREFACTION="${OUT_DIR}/alpha-rarefaction.qzv"
CORE_DIR="${OUT_DIR}/core-metrics-phylogenetic"
EXPORT_DIR="${OUT_DIR}/alpha-diversity-tsv"

mkdir -p "$OUT_DIR"
: > "$LOG_FILE"
log(){ echo "[$(date '+%F %T')] $*" | tee -a "$LOG_FILE"; }
trap 'log "ERROR at line $LINENO"' ERR

for f in "$TABLE" "$TREE" "$METADATA" "$QIIME2_CONTAINER"; do
    [[ -f "$f" ]] || { log "ERROR: Required file missing: $f"; exit 1; }
done

if (( SAMPLING_DEPTH < 1 || MAX_RAREFACTION_DEPTH < 1 )); then
    log "ERROR: Set SAMPLING_DEPTH and MAX_RAREFACTION_DEPTH after inspecting table-filtered-summary.qzv."
    exit 1
fi

[[ ! -d "$CORE_DIR" ]] || { log "ERROR: Output directory already exists: $CORE_DIR"; exit 1; }
[[ ! -e "$ALPHA_RAREFACTION" ]] || { log "ERROR: Output already exists: $ALPHA_RAREFACTION"; exit 1; }

module load apptainer

log "Generating alpha-rarefaction curves to maximum depth ${MAX_RAREFACTION_DEPTH}."
apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
    qiime diversity alpha-rarefaction \
        --i-table "$TABLE" \
        --i-phylogeny "$TREE" \
        --p-max-depth "$MAX_RAREFACTION_DEPTH" \
        --p-steps "$RAREFACTION_STEPS" \
        --p-iterations "$RAREFACTION_ITERATIONS" \
        --m-metadata-file "$METADATA" \
        --o-visualization "$ALPHA_RAREFACTION"

log "Running core phylogenetic diversity metrics at depth ${SAMPLING_DEPTH}."
apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
    qiime diversity core-metrics-phylogenetic \
        --i-phylogeny "$TREE" \
        --i-table "$TABLE" \
        --p-sampling-depth "$SAMPLING_DEPTH" \
        --m-metadata-file "$METADATA" \
        --p-n-jobs-or-threads "$SLURM_CPUS_PER_TASK" \
        --output-dir "$CORE_DIR"

# ============================================================
# EXPORT ALPHA DIVERSITY METRICS
# ============================================================
mkdir -p "$EXPORT_DIR"

for metric in shannon observed_features faith_pd evenness; do
    log "Exporting ${metric} alpha diversity values."
    apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
        qiime tools export \
            --input-path "${CORE_DIR}/${metric}_vector.qza" \
            --output-path "${EXPORT_DIR}/${metric}"
    mv "${EXPORT_DIR}/${metric}/alpha-diversity.tsv" \
        "${EXPORT_DIR}/${metric}.tsv"
    rmdir "${EXPORT_DIR}/${metric}"
done

log "Completed successfully. Core metrics include Shannon, observed features, Faith PD, evenness, Bray-Curtis, Jaccard, weighted UniFrac and unweighted UniFrac."
