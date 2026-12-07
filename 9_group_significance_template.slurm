#!/bin/bash
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --output=%j-%x.out
#SBATCH --error=%j-%x.err

set -euo pipefail

# ============================================================
# EDIT FOR EACH ANALYSIS QUESTION
# ============================================================
DATASET="PRJNA902766_gulf_of_mexico_shipwreck_alco_puritan_25_1020CS"

# Must exactly match a column header in the QIIME metadata file.
# Examples might include metal, exposure_time, design, site or treatment,
# but only use a variable that has replication and is meaningful within
# this dataset.
GROUP_COLUMN="metal"

BASE="/iridisfs/scratch/ch5g20/MIC/16S_comparison/qiime2_artifacts/${DATASET}"
DADA2_DIR="${BASE}/dada2"
DIV_DIR="${BASE}/diversity/core-metrics-phylogenetic"
OUT_DIR="${BASE}/diversity/group-tests/${GROUP_COLUMN}"
QIIME2_CONTAINER="${HOME}/software/qiime2-2026.4.sif"
BIND_PATH="/iridisfs/scratch/ch5g20:/iridisfs/scratch/ch5g20"
METADATA="${DADA2_DIR}/${DATASET}_qiime_metadata.tsv"

mkdir -p "$OUT_DIR"
module load apptainer

# Alpha-diversity group tests. Kruskal-Wallis is used for categorical metadata.
for metric in shannon_vector observed_features_vector faith_pd_vector evenness_vector; do
    INPUT="${DIV_DIR}/${metric}.qza"
    [[ -f "$INPUT" ]] || { echo "Missing: $INPUT" >&2; exit 1; }
    apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
        qiime diversity alpha-group-significance \
            --i-alpha-diversity "$INPUT" \
            --m-metadata-file "$METADATA" \
            --o-visualization "${OUT_DIR}/${metric}-${GROUP_COLUMN}.qzv"
done

# Beta-diversity PERMANOVA. Pairwise tests are useful only when groups have
# sufficient replication; set --p-pairwise false for a global-only test.
for metric in bray_curtis jaccard weighted_unifrac unweighted_unifrac; do
    INPUT="${DIV_DIR}/${metric}_distance_matrix.qza"
    [[ -f "$INPUT" ]] || { echo "Missing: $INPUT" >&2; exit 1; }
    apptainer exec --unsquash --bind "$BIND_PATH" "$QIIME2_CONTAINER" \
        qiime diversity beta-group-significance \
            --i-distance-matrix "$INPUT" \
            --m-metadata-file "$METADATA" \
            --m-metadata-column "$GROUP_COLUMN" \
            --p-method permanova \
            --p-pairwise \
            --p-permutations 999 \
            --o-visualization "${OUT_DIR}/${metric}-${GROUP_COLUMN}-permanova.qzv"
done
