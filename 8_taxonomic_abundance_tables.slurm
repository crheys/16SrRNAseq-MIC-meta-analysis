#!/bin/bash

#SBATCH --job-name=7_taxonomic_abundance_tables
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=%j-%x.out
#SBATCH --error=%j-%x.err

set -euo pipefail

# ============================================================
# USER-DEFINED PARAMETERS
# ============================================================

DATASET="PRJNA382210_florida_invitro_oil_6weeks_1020CS"

# Taxonomic levels to export
# 2 = Phylum
# 3 = Class
# 4 = Order
# 5 = Family
# 6 = Genus

TAXONOMIC_LEVELS=(2 3 4 5 6)

# Reuse existing exported count BIOM files where available
# Set to "no" to regenerate from the filtered feature table

REUSE_EXISTING_EXPORTS="no"

# ============================================================
# DIRECTORY AND FILE PATHS
# ============================================================

PROJECT_BASE="/iridisfs/scratch/ch5g20/MIC/16S_comparison"

QIIME2_ARTIFACTS_BASE="${PROJECT_BASE}/qiime2_artifacts"

STATISTICAL_ANALYSIS_BASE="${PROJECT_BASE}/statistical_analysis"

DATASET_DIR="${QIIME2_ARTIFACTS_BASE}/${DATASET}"

FILTERED_DIR="${DATASET_DIR}/filtered"

TAXONOMY_DIR="${DATASET_DIR}/taxonomy_phylogeny"

EXPORT_DIR="${DATASET_DIR}/exports"

OUTPUT_DIR="${DATASET_DIR}/taxonomic_abundance"

CENTRAL_OUTPUT_DIR="${STATISTICAL_ANALYSIS_BASE}/taxonomic_abundance"

FILTERED_TABLE="${FILTERED_DIR}/table-filtered.qza"

TAXONOMY="${TAXONOMY_DIR}/taxonomy.qza"

LOG_FILE="${OUTPUT_DIR}/taxonomic_abundance_log.txt"

# ============================================================
# QIIME2 CONTAINER SETUP
# ============================================================

module load apptainer

QIIME2_CONTAINER="${HOME}/software/qiime2-2026.4.sif"

BIND_PATH="/iridisfs/scratch/ch5g20"

run_in_container() {
    apptainer exec \
        --unsquash \
        --bind "${BIND_PATH}:${BIND_PATH}" \
        "${QIIME2_CONTAINER}" "$@"
}

# ============================================================
# CREATE OUTPUT DIRECTORIES
# ============================================================

mkdir -p "${OUTPUT_DIR}"
mkdir -p "${CENTRAL_OUTPUT_DIR}"

# ============================================================
# LOGGING
# ============================================================

exec > >(tee -a "${LOG_FILE}") 2>&1

echo "============================================================"
echo "TAXONOMIC ABUNDANCE TABLE GENERATION"
echo "============================================================"

echo "Dataset: ${DATASET}"
echo "Start time: $(date)"
echo "Filtered feature table: ${FILTERED_TABLE}"
echo "Taxonomy: ${TAXONOMY}"
echo "Reuse existing exports: ${REUSE_EXISTING_EXPORTS}"
echo "Taxonomic levels: ${TAXONOMIC_LEVELS[*]}"

# ============================================================
# CHECK INPUT FILES
# ============================================================

if [[ ! -f "${QIIME2_CONTAINER}" ]]; then
    echo "ERROR: QIIME2 container not found."
    exit 1
fi

if [[ ! -f "${FILTERED_TABLE}" ]]; then
    echo "ERROR: Filtered feature table not found."
    exit 1
fi

if [[ ! -f "${TAXONOMY}" ]]; then
    echo "ERROR: Taxonomy artifact not found."
    exit 1
fi

if [[ "${REUSE_EXISTING_EXPORTS}" != "yes" && \
      "${REUSE_EXISTING_EXPORTS}" != "no" ]]; then
    echo "ERROR: REUSE_EXISTING_EXPORTS must be yes or no."
    exit 1
fi

# ============================================================
# DEFINE TAXONOMIC RANK NAMES
# ============================================================

declare -A TAXONOMIC_RANKS=(
    [2]="phylum"
    [3]="class"
    [4]="order"
    [5]="family"
    [6]="genus"
)

# ============================================================
# GENERATE TAXONOMIC ABUNDANCE TABLES
# ============================================================

for LEVEL in "${TAXONOMIC_LEVELS[@]}"; do

    RANK="${TAXONOMIC_RANKS[$LEVEL]}"

    echo ""
    echo "========================================================"
    echo "Processing level ${LEVEL}: ${RANK}"
    echo "========================================================"

    # --------------------------------------------------------
    # Define paths
    # --------------------------------------------------------

    RANK_OUTPUT_DIR="${OUTPUT_DIR}/${RANK}"

    RANK_CENTRAL_DIR="${CENTRAL_OUTPUT_DIR}/${RANK}"

    EXISTING_BIOM="${EXPORT_DIR}/level-${LEVEL}/counts/feature-table.biom"

    COLLAPSED_TABLE="${RANK_OUTPUT_DIR}/table-${RANK}.qza"

    BIOM_EXPORT_DIR="${RANK_OUTPUT_DIR}/counts"

    GENERATED_BIOM="${BIOM_EXPORT_DIR}/feature-table.biom"

    TSV_OUTPUT="${RANK_OUTPUT_DIR}/${DATASET}_${RANK}_counts.tsv"

    mkdir -p "${RANK_OUTPUT_DIR}"
    mkdir -p "${RANK_CENTRAL_DIR}"

    # --------------------------------------------------------
    # Reuse existing BIOM file if available
    # --------------------------------------------------------

    if [[ "${REUSE_EXISTING_EXPORTS}" == "yes" && \
          -s "${EXISTING_BIOM}" ]]; then

        echo "Existing count BIOM file found."
        echo "Using: ${EXISTING_BIOM}"

        BIOM_INPUT="${EXISTING_BIOM}"

    else

        # ----------------------------------------------------
        # Collapse filtered feature table
        # ----------------------------------------------------

        echo "Generating ${RANK}-level feature table..."

        run_in_container qiime taxa collapse \
            --i-table "${FILTERED_TABLE}" \
            --i-taxonomy "${TAXONOMY}" \
            --p-level "${LEVEL}" \
            --o-collapsed-table "${COLLAPSED_TABLE}"

        # ----------------------------------------------------
        # Export collapsed feature table to BIOM
        # ----------------------------------------------------

        echo "Exporting collapsed feature table..."

        run_in_container qiime tools export \
            --input-path "${COLLAPSED_TABLE}" \
            --output-path "${BIOM_EXPORT_DIR}"

        BIOM_INPUT="${GENERATED_BIOM}"

    fi

    # --------------------------------------------------------
    # Check BIOM input
    # --------------------------------------------------------

    if [[ ! -s "${BIOM_INPUT}" ]]; then
        echo "ERROR: BIOM file missing or empty."
        echo "${BIOM_INPUT}"
        exit 1
    fi

    # --------------------------------------------------------
    # Convert BIOM to TSV
    # --------------------------------------------------------

    echo "Converting BIOM file to TSV..."

    run_in_container biom convert \
        -i "${BIOM_INPUT}" \
        -o "${TSV_OUTPUT}" \
        --to-tsv

    # --------------------------------------------------------
    # Validate output
    # --------------------------------------------------------

    if [[ ! -s "${TSV_OUTPUT}" ]]; then
        echo "ERROR: TSV output missing or empty."
        exit 1
    fi

    # --------------------------------------------------------
    # Report number of samples and taxonomic features
    # --------------------------------------------------------

    N_SAMPLES=$(awk -F '\t' 'NR==2 {print NF-1}' "${TSV_OUTPUT}")

    N_TAXA=$(awk 'END {print NR-2}' "${TSV_OUTPUT}")

    echo "Number of samples: ${N_SAMPLES}"
    echo "Number of taxonomic features: ${N_TAXA}"

    if [[ "${N_SAMPLES}" -lt 1 || "${N_TAXA}" -lt 1 ]]; then
        echo "ERROR: No samples or taxonomic features found."
        exit 1
    fi

    # --------------------------------------------------------
    # Copy TSV to central statistical analysis directory
    # --------------------------------------------------------

    cp "${TSV_OUTPUT}" "${RANK_CENTRAL_DIR}/"

    echo "Dataset-specific output:"
    echo "${TSV_OUTPUT}"

    echo "Central output:"
    echo "${RANK_CENTRAL_DIR}/${DATASET}_${RANK}_counts.tsv"

    echo "${RANK}-level abundance table completed."

done

# ============================================================
# COMPLETION
# ============================================================

echo ""
echo "============================================================"
echo "TAXONOMIC ABUNDANCE TABLE GENERATION COMPLETE"
echo "============================================================"

echo "Dataset: ${DATASET}"
echo "End time: $(date)"
echo "Dataset output directory: ${OUTPUT_DIR}"
echo "Central output directory: ${CENTRAL_OUTPUT_DIR}"
