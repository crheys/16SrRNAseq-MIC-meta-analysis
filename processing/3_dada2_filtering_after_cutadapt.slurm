#!/bin/bash
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=64G
#SBATCH --output=%j-%x.out
#SBATCH --error=%j-%x.err

set -euo pipefail


# ============================================================
# DATASET TO PROCESS
# ============================================================

# Must exactly match one unique value in the metadata "study" column.
STUDY="PRJNA1177486_usa_pipeline_pw_X52CS_PLE"

# Use the study name consistently for all output directories.
DATASET="$STUDY"


# ============================================================
# DADA2 FILTERING PARAMETERS
#
# Set these after examining:
#   demux-paired-end-summary.qzv
# or:
#   demux-single-end-summary.qzv
#
# Values below are examples only.
# ============================================================

# Paired-end parameters

#remove bases from the beginning of each read (forward and reverse)
TRIM_LEFT_F=0
TRIM_LEFT_R=0

#remove bases from the end of each read (forward and reverse)
TRUNC_LEN_F=210
TRUNC_LEN_R=210

#maximum expected errors allowed in forward and reverse reads 
MAX_EE_F=2
MAX_EE_R=2

# Single-end parameters
TRIM_LEFT_SINGLE=0
TRUNC_LEN_SINGLE=270
MAX_EE_SINGLE=2

# Shared parameters
TRUNC_Q=2
CHIMERA_METHOD="consensus"


# ============================================================
# INPUT SEQUENCE STAGE
#
# Use "demux" if primers are absent or have already been
# removed before the data were deposited.
#
# Use "primer-trimmed" after running a Cutadapt trimming step.
# ============================================================

#for after primers have been trimmed with 2_primer_trimming.slurm
INPUT_STAGE="primer-trimmed"

#for if primers are unknown and 2_primer_trimming.slurm has been skipped
#INPUT_STAGE="demux"

# ============================================================
# BASE PATHS
# ============================================================

METADATA_CSV="/iridisfs/scratch/ch5g20/MIC/16S_comparison/metadata/16S_metadata.csv"

QIIME2_ARTIFACTS_BASE="/iridisfs/scratch/ch5g20/MIC/16S_comparison/qiime2_artifacts"

QIIME2_ARTIFACTS_DIR="${QIIME2_ARTIFACTS_BASE}/${DATASET}"
DADA2_DIR="${QIIME2_ARTIFACTS_DIR}/dada2"

QIIME2_METADATA="${DADA2_DIR}/${DATASET}_qiime_metadata.tsv"
BASE_TRANSITION_STATS="${DADA2_DIR}/base-transition-stats.qza"
FEATURE_FREQUENCIES="${DADA2_DIR}/feature-frequencies.qza"
SAMPLE_FREQUENCIES="${DADA2_DIR}/sample-frequencies.qza"

QIIME2_CONTAINER="${HOME}/software/qiime2-2026.4.sif"

LOG_FILE="${DADA2_DIR}/dada2_processing_log.txt"


# ============================================================
# CREATE OUTPUT DIRECTORY
# ============================================================

mkdir -p "$DADA2_DIR"


# ============================================================
# LOGGING
# ============================================================

log() {
    echo "[$(date '+%F %T')] $*" | tee -a "$LOG_FILE"
}

on_error() {
    local exit_code=$?
    local line_number=$1

    log "ERROR: Script failed at line ${line_number}."
    log "Exit code: ${exit_code}"
    log "DADA2 processing did not complete."

    exit "$exit_code"
}

trap 'on_error $LINENO' ERR


# ============================================================
# CHECK REQUIRED FILES
# ============================================================

if [[ ! -f "$METADATA_CSV" ]]; then
    log "ERROR: Master metadata file not found:"
    log "$METADATA_CSV"
    exit 1
fi

if [[ ! -f "$QIIME2_CONTAINER" ]]; then
    log "ERROR: QIIME 2 container not found:"
    log "$QIIME2_CONTAINER"
    exit 1
fi


# ============================================================
# READ LAYOUT FROM MASTER METADATA
#
# Python's CSV parser is used because some metadata values
# contain commas, for example "V6,V7,V8".
# ============================================================

METADATA_ASSIGNMENTS="$(
python - "$METADATA_CSV" "$STUDY" <<'PYTHON'
import csv
import shlex
import sys

metadata_file = sys.argv[1]
study = sys.argv[2]

with open(metadata_file, newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle)

    required_columns = {"study", "bioproject", "layout", "sample_id"}
    missing_columns = required_columns.difference(reader.fieldnames or [])
    if missing_columns:
        raise SystemExit(
            "ERROR: Metadata is missing required column(s): "
            + ", ".join(sorted(missing_columns))
        )

    rows = [
        row for row in reader
        if row["study"].strip() == study
    ]

if not rows:
    raise SystemExit(
        f"ERROR: No metadata rows found for study {study}"
    )

bioprojects = {
    row["bioproject"].strip()
    for row in rows
    if row["bioproject"].strip()
}

if len(bioprojects) != 1:
    raise SystemExit(
        f"ERROR: Expected one BioProject for study {study}; found: "
        + (", ".join(sorted(bioprojects)) or "none")
    )

bioproject = next(iter(bioprojects))

layouts = {
    row["layout"].strip().lower()
    for row in rows
    if row["layout"].strip()
}

if len(layouts) != 1:
    raise SystemExit(
        f"ERROR: Expected one layout for study {study}; found: "
        + ", ".join(sorted(layouts))
    )

layout = next(iter(layouts))

if layout not in {"paired", "single"}:
    raise SystemExit(
        f"ERROR: Layout must be paired or single, not {layout!r}"
    )

print(f"BIOPROJECT={shlex.quote(bioproject)}")
print(f"LAYOUT={shlex.quote(layout)}")
print(f"N_METADATA_SAMPLES={len(rows)}")
PYTHON
)" || {
    echo
    echo "ERROR: Could not read metadata for study:"
    echo "  $STUDY"
    echo
    echo "Metadata file used:"
    echo "  $METADATA_CSV"
    exit 1
}

eval "$METADATA_ASSIGNMENTS"

cat > "$LOG_FILE" <<EOF
==========================================
16S QIIME 2 DADA2 Processing Log
==========================================

Study:              $STUDY
Dataset:            $DATASET
BioProject:         $BIOPROJECT
Job ID:             ${SLURM_JOB_ID:-not_available}
Started:            $(date)

EOF

log "Study: $STUDY"
log "BioProject: $BIOPROJECT"
log "Layout: $LAYOUT"
log "Metadata samples: $N_METADATA_SAMPLES"
log "Input stage: $INPUT_STAGE"


# ============================================================
# SET LAYOUT-SPECIFIC INPUT ARTIFACT
# ============================================================

if [[ "$LAYOUT" == "paired" ]]; then

    if [[ "$INPUT_STAGE" == "demux" ]]; then
        DEMUX="${QIIME2_ARTIFACTS_DIR}/demux-paired-end.qza"

    elif [[ "$INPUT_STAGE" == "primer-trimmed" ]]; then
        DEMUX="${QIIME2_ARTIFACTS_DIR}/primer_trimming/demux-primer-trimmed.qza"

    else
        log "ERROR: INPUT_STAGE must be demux or primer-trimmed."
        exit 1
    fi

else

    if [[ "$INPUT_STAGE" == "demux" ]]; then
        DEMUX="${QIIME2_ARTIFACTS_DIR}/demux-single-end.qza"

    elif [[ "$INPUT_STAGE" == "primer-trimmed" ]]; then
        DEMUX="${QIIME2_ARTIFACTS_DIR}/primer_trimming/demux-primer-trimmed.qza"

    else
        log "ERROR: INPUT_STAGE must be demux or primer-trimmed."
        exit 1
    fi

fi


if [[ ! -f "$DEMUX" ]]; then
    log "ERROR: Input sequence artifact was not found:"
    log "$DEMUX"
    log "Check INPUT_STAGE and confirm the previous workflow step completed."
    exit 1
fi

log "Input artifact: $DEMUX"


# ============================================================
# DADA2 OUTPUT PATHS
# ============================================================

TABLE="${DADA2_DIR}/table.qza"
REP_SEQS="${DADA2_DIR}/rep-seqs.qza"
DENOISING_STATS="${DADA2_DIR}/denoising-stats.qza"

TABLE_SUMMARY="${DADA2_DIR}/table-summary.qzv"
REP_SEQS_SUMMARY="${DADA2_DIR}/rep-seqs-summary.qzv"
DENOISING_STATS_SUMMARY="${DADA2_DIR}/denoising-stats-summary.qzv"


# ============================================================
# PREVENT ACCIDENTAL OVERWRITING
# ============================================================

OUTPUTS=(
    "$TABLE"
    "$REP_SEQS"
    "$DENOISING_STATS"
    "$BASE_TRANSITION_STATS"
    "$TABLE_SUMMARY"
    "$REP_SEQS_SUMMARY"
    "$DENOISING_STATS_SUMMARY"
    "$FEATURE_FREQUENCIES"
    "$SAMPLE_FREQUENCIES"
)

for OUTPUT in "${OUTPUTS[@]}"; do
    if [[ -e "$OUTPUT" ]]; then
        log "ERROR: Output already exists:"
        log "$OUTPUT"
        log "Move or delete existing DADA2 outputs before rerunning."
        exit 1
    fi
done


# ============================================================
# CREATE QIIME-COMPATIBLE SAMPLE METADATA
#
# This extracts only the selected study from the master CSV
# and writes a tab-separated file. The sample_id column is
# renamed sample-id so it matches the QIIME 2 manifest IDs.
# ============================================================

python - \
    "$METADATA_CSV" \
    "$STUDY" \
    "$QIIME2_METADATA" <<'PYTHON'

import csv
import sys

input_file = sys.argv[1]
study = sys.argv[2]
output_file = sys.argv[3]

with open(input_file, newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle)

    rows = [
        row for row in reader
        if row["study"].strip() == study
    ]

    original_fields = reader.fieldnames

if not rows:
    raise SystemExit(
        f"ERROR: No metadata rows found for study {study}"
    )

if "sample_id" not in original_fields:
    raise SystemExit(
        "ERROR: Metadata does not contain a sample_id column"
    )

output_fields = [
    "sample-id",
    *[
        field for field in original_fields
        if field != "sample_id"
    ],
]

seen = set()

with open(output_file, "w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=output_fields,
        delimiter="\t",
        lineterminator="\n",
        extrasaction="ignore",
    )

    writer.writeheader()

    for row in rows:
        sample_id = row["sample_id"].strip()

        if not sample_id:
            raise SystemExit(
                "ERROR: Empty sample_id found in metadata"
            )

        if sample_id in seen:
            raise SystemExit(
                f"ERROR: Duplicate sample_id: {sample_id}"
            )

        seen.add(sample_id)

        output_row = {
            "sample-id": sample_id
        }

        for field in original_fields:
            if field != "sample_id":
                output_row[field] = row[field]

        writer.writerow(output_row)

print(
    f"Created QIIME metadata for {len(rows)} samples: "
    f"{output_file}"
)
PYTHON


QIIME_METADATA_COUNT=$(tail -n +2 "$QIIME2_METADATA" | wc -l)

if [[ "$QIIME_METADATA_COUNT" -ne "$N_METADATA_SAMPLES" ]]; then
    log "ERROR: QIIME metadata sample count does not match master metadata."
    exit 1
fi

log "QIIME metadata created: $QIIME2_METADATA"
log "QIIME metadata rows: $QIIME_METADATA_COUNT"


# ============================================================
# LOAD APPTAINER
# ============================================================

module load apptainer

BIND_PATH="/iridisfs/scratch/ch5g20:/iridisfs/scratch/ch5g20"


# ============================================================
# RECORD PARAMETERS
# ============================================================

{
    echo
    echo "DADA2 parameters"
    echo "----------------"
    echo "Layout:                         $LAYOUT"
    echo "Chimera method:                 $CHIMERA_METHOD"
    echo "Truncate at quality score:      $TRUNC_Q"
    echo "Threads:                        $SLURM_CPUS_PER_TASK"

    if [[ "$LAYOUT" == "paired" ]]; then
        echo "Forward trim-left:              $TRIM_LEFT_F"
        echo "Reverse trim-left:              $TRIM_LEFT_R"
        echo "Forward truncation length:      $TRUNC_LEN_F"
        echo "Reverse truncation length:      $TRUNC_LEN_R"
        echo "Forward maximum expected error: $MAX_EE_F"
        echo "Reverse maximum expected error: $MAX_EE_R"
    else
        echo "Trim-left:                      $TRIM_LEFT_SINGLE"
        echo "Truncation length:              $TRUNC_LEN_SINGLE"
        echo "Maximum expected error:         $MAX_EE_SINGLE"
    fi

    echo
} >> "$LOG_FILE"


# ============================================================
# RUN DADA2
# ============================================================

if [[ "$LAYOUT" == "paired" ]]; then

    log "Starting paired-end DADA2 denoising."

    apptainer exec \
        --unsquash \
        --bind "$BIND_PATH" \
        "$QIIME2_CONTAINER" \
        qiime dada2 denoise-paired \
    --i-demultiplexed-seqs "$DEMUX" \
    --p-trim-left-f "$TRIM_LEFT_F" \
    --p-trim-left-r "$TRIM_LEFT_R" \
    --p-trunc-len-f "$TRUNC_LEN_F" \
    --p-trunc-len-r "$TRUNC_LEN_R" \
    --p-max-ee-f "$MAX_EE_F" \
    --p-max-ee-r "$MAX_EE_R" \
    --p-trunc-q "$TRUNC_Q" \
    --p-chimera-method "$CHIMERA_METHOD" \
    --p-n-threads "$SLURM_CPUS_PER_TASK" \
    --o-table "$TABLE" \
    --o-representative-sequences "$REP_SEQS" \
    --o-denoising-stats "$DENOISING_STATS" \
    --o-base-transition-stats "$BASE_TRANSITION_STATS" \
    --verbose

else

    log "Starting single-end DADA2 denoising."

    apptainer exec \
        --unsquash \
        --bind "$BIND_PATH" \
        "$QIIME2_CONTAINER" \
        qiime dada2 denoise-single \
            --i-demultiplexed-seqs "$DEMUX" \
            --p-trim-left "$TRIM_LEFT_SINGLE" \
            --p-trunc-len "$TRUNC_LEN_SINGLE" \
            --p-max-ee "$MAX_EE_SINGLE" \
            --p-trunc-q "$TRUNC_Q" \
            --p-chimera-method "$CHIMERA_METHOD" \
            --p-n-threads "$SLURM_CPUS_PER_TASK" \
            --o-table "$TABLE" \
            --o-representative-sequences "$REP_SEQS" \
            --o-denoising-stats "$DENOISING_STATS" \
            --o-base-transition-stats "$BASE_TRANSITION_STATS" \
            --verbose

fi

log "DADA2 denoising completed."


# ============================================================
# SUMMARIZE FEATURE TABLE
# ============================================================

log "Creating feature-table summary."

apptainer exec \
    --unsquash \
    --bind "$BIND_PATH" \
    "$QIIME2_CONTAINER" \
    qiime feature-table summarize \
        --i-table "$TABLE" \
        --m-metadata-file "$QIIME2_METADATA" \
        --o-feature-frequencies "$FEATURE_FREQUENCIES" \
        --o-sample-frequencies "$SAMPLE_FREQUENCIES" \
        --o-summary "$TABLE_SUMMARY"

log "Feature-table summary completed."


# ============================================================
# TABULATE REPRESENTATIVE SEQUENCES
# ============================================================

log "Creating representative-sequence report."

apptainer exec \
    --unsquash \
    --bind "$BIND_PATH" \
    "$QIIME2_CONTAINER" \
    qiime feature-table tabulate-seqs \
        --i-data "$REP_SEQS" \
        --o-visualization "$REP_SEQS_SUMMARY"

log "Representative-sequence report completed."


# ============================================================
# TABULATE DENOISING STATISTICS
# ============================================================

log "Creating DADA2 statistics report."

apptainer exec \
    --unsquash \
    --bind "$BIND_PATH" \
    "$QIIME2_CONTAINER" \
    qiime metadata tabulate \
        --m-input-file "$DENOISING_STATS" \
        --o-visualization "$DENOISING_STATS_SUMMARY"

log "DADA2 statistics report completed."


apptainer exec \
    --unsquash \
    --bind "$BIND_PATH" \
    "$QIIME2_CONTAINER" \
    qiime tools export \
    --input-path "$DENOISING_STATS" \
    --output-path "${DADA2_DIR}/denoising_stats_export"

# ============================================================
# FINAL OUTPUT SUMMARY
# ============================================================

{
    echo
    echo "Outputs"
    echo "-------"
    echo
    echo "ASV feature table:"
    echo "$TABLE"
    echo
    echo "Representative ASV sequences:"
    echo "$REP_SEQS"
    echo
    echo "DADA2 denoising statistics:"
    echo "$DENOISING_STATS"
    echo
    echo "Feature-table visualization:"
    echo "$TABLE_SUMMARY"
    echo
    echo "Representative-sequence visualization:"
    echo "$REP_SEQS_SUMMARY"
    echo
    echo "Denoising-statistics visualization:"
    echo "$DENOISING_STATS_SUMMARY"
    echo
    echo "Per-feature frequency metadata:"
    echo "$FEATURE_FREQUENCIES"
    echo
    echo "Per-sample frequency metadata:"
    echo "$SAMPLE_FREQUENCIES"
    echo
    echo
    echo "Completed successfully: $(date)"
    echo
    echo "=========================================="
} >> "$LOG_FILE"

log "DADA2 workflow completed successfully."
