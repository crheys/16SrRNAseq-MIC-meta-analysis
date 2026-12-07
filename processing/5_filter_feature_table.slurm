#!/bin/bash
#SBATCH --time=00:30:00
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
DATASET="PRJNA438384_central_red_sea_zinc_C"

# Conservative defaults. Mitochondria and chloroplast sequences are removed.
# Leave abundance/prevalence thresholds at 0 initially; apply them only with
# a documented rationale after inspecting the unfiltered table.
MIN_FEATURE_FREQUENCY=0
MIN_FEATURE_SAMPLES=0
MIN_SAMPLE_FREQUENCY=0

# ============================================================
# PATHS
# ============================================================
BASE="/iridisfs/scratch/ch5g20/MIC/16S_comparison/qiime2_artifacts/${DATASET}"
DADA2_DIR="${BASE}/dada2"
TP_DIR="${BASE}/taxonomy_phylogeny"
OUT_DIR="${BASE}/filtered"
QIIME2_CONTAINER="${HOME}/software/qiime2-2026.4.sif"
BIND_PATH="/iridisfs/scratch/ch5g20:/iridisfs/scratch/ch5g20"
LOG_FILE="${OUT_DIR}/filtering_log.txt"

TABLE="${DADA2_DIR}/table.qza"
REP_SEQS="${DADA2_DIR}/rep-seqs.qza"
METADATA="${DADA2_DIR}/${DATASET}_qiime_metadata.tsv"
TAXONOMY="${TP_DIR}/taxonomy.qza"

TAX_FILTERED_TABLE="${OUT_DIR}/table-no-organelle.qza"
TAX_FILTERED_SEQS="${OUT_DIR}/rep-seqs-no-organelle.qza"
FINAL_TABLE="${OUT_DIR}/table-filtered.qza"
FINAL_SEQS="${OUT_DIR}/rep-seqs-filtered.qza"
TABLE_QZV="${OUT_DIR}/table-filtered-summary.qzv"
SEQS_QZV="${OUT_DIR}/rep-seqs-filtered-summary.qzv"
TAXA_QZV="${OUT_DIR}/taxa-barplot-filtered.qzv"
FEATURE_FREQS="${OUT_DIR}/feature-frequencies.qza"
SAMPLE_FREQS="${OUT_DIR}/sample-frequencies.qza"

mkdir -p "$OUT_DIR"
: > "$LOG_FILE"
log(){ echo "[$(date '+%F %T')] $*" | tee -a "$LOG_FILE"; }
trap 'log "ERROR at line $LINENO"' ERR

for f in "$TABLE" "$REP_SEQS" "$METADATA" "$TAXONOMY" "$QIIME2_CONTAINER"; do
    [[ -f "$f" ]] || { log "ERROR: Required file missing: $f"; exit 1; }
done

module load apptainer

log "Removing mitochondrial and chloroplast features."
apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
    qiime taxa filter-table \
        --i-table "$TABLE" \
        --i-taxonomy "$TAXONOMY" \
        --p-exclude "mitochondria,chloroplast" \
        --p-mode contains \
        --o-filtered-table "$TAX_FILTERED_TABLE"

apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
    qiime taxa filter-seqs \
        --i-sequences "$REP_SEQS" \
        --i-taxonomy "$TAXONOMY" \
        --p-exclude "mitochondria,chloroplast" \
        --p-mode contains \
        --o-filtered-sequences "$TAX_FILTERED_SEQS"

CURRENT_TABLE="$TAX_FILTERED_TABLE"
CURRENT_SEQS="$TAX_FILTERED_SEQS"

if (( MIN_SAMPLE_FREQUENCY > 0 )); then
    log "Removing samples below ${MIN_SAMPLE_FREQUENCY} total reads."
    SAMPLE_FILTERED="${OUT_DIR}/table-sample-filtered.qza"
    apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
        qiime feature-table filter-samples \
            --i-table "$CURRENT_TABLE" \
            --p-min-frequency "$MIN_SAMPLE_FREQUENCY" \
            --o-filtered-table "$SAMPLE_FILTERED"
    CURRENT_TABLE="$SAMPLE_FILTERED"
fi

if (( MIN_FEATURE_FREQUENCY > 0 || MIN_FEATURE_SAMPLES > 0 )); then
    log "Applying feature frequency/prevalence thresholds."
    FEATURE_FILTERED="${OUT_DIR}/table-abundance-filtered.qza"
    CMD=(qiime feature-table filter-features --i-table "$CURRENT_TABLE" --o-filtered-table "$FEATURE_FILTERED")
    (( MIN_FEATURE_FREQUENCY > 0 )) && CMD+=(--p-min-frequency "$MIN_FEATURE_FREQUENCY")
    (( MIN_FEATURE_SAMPLES > 0 )) && CMD+=(--p-min-samples "$MIN_FEATURE_SAMPLES")
    apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" "${CMD[@]}"
    CURRENT_TABLE="$FEATURE_FILTERED"
fi

log "Removing sequences absent from the final table."
apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
    qiime feature-table filter-seqs \
        --i-data "$CURRENT_SEQS" \
        --i-table "$CURRENT_TABLE" \
        --o-filtered-data "$FINAL_SEQS"

cp "$CURRENT_TABLE" "$FINAL_TABLE"

apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
    qiime feature-table summarize \
        --i-table "$FINAL_TABLE" \
        --m-metadata-file "$METADATA" \
        --o-feature-frequencies "$FEATURE_FREQS" \
        --o-sample-frequencies "$SAMPLE_FREQS" \
        --o-summary "$TABLE_QZV"

apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
    qiime feature-table tabulate-seqs \
        --i-data "$FINAL_SEQS" \
        --o-visualization "$SEQS_QZV"

apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
    qiime taxa barplot \
        --i-table "$FINAL_TABLE" \
        --i-taxonomy "$TAXONOMY" \
        --m-metadata-file "$METADATA" \
        --o-visualization "$TAXA_QZV"

log "Completed successfully. Inspect table-filtered-summary.qzv before diversity analysis."
