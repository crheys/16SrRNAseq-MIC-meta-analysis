#!/bin/bash
#SBATCH --time=01:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=%j-%x.out
#SBATCH --error=%j-%x.err

set -euo pipefail

# ============================================================
# STUDY TO PROCESS
# Must match the study value used in the import/QC script
# and the downstream DADA2 script.
# ============================================================

STUDY="PRJNA644413_nigeria_X52CS_pipeline_C"
DATASET="$STUDY"

DISCARD_UNTRIMMED="no"
ANCHOR_5_PRIME="yes"
ERROR_RATE="0.10"
MINIMUM_OVERLAP="12"

# ============================================================
# PATHS
# ============================================================

METADATA_CSV="/iridisfs/scratch/ch5g20/MIC/16S_comparison/metadata/16S_metadata.csv"
QIIME2_ARTIFACTS_BASE="/iridisfs/scratch/ch5g20/MIC/16S_comparison/qiime2_artifacts"
QIIME2_ARTIFACTS_DIR="${QIIME2_ARTIFACTS_BASE}/${DATASET}"
TRIM_DIR="${QIIME2_ARTIFACTS_DIR}/primer_trimming"
QIIME2_CONTAINER="${HOME}/software/qiime2-2026.4.sif"
LOG_FILE="${TRIM_DIR}/primer_trimming_log.txt"

mkdir -p "$TRIM_DIR"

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

[[ -f "$METADATA_CSV" ]] || {
    echo "ERROR: Metadata not found: $METADATA_CSV"
    exit 1
}

[[ -f "$QIIME2_CONTAINER" ]] || {
    echo "ERROR: QIIME 2 container not found: $QIIME2_CONTAINER"
    exit 1
}

# ============================================================
# READ AND VALIDATE STUDY INFORMATION AND PRIMERS
# ============================================================

METADATA_ASSIGNMENTS="$(
python - "$METADATA_CSV" "$STUDY" <<'PYTHON'
import csv
import re
import shlex
import sys

metadata_file, study = sys.argv[1:3]
required = {"study", "bioproject", "layout", "primer_forward", "primer_reverse"}
valid_iupac = set("ACGTRYSWKMBDHVN")
missing_values = {"", "na", "n/a", "none", "unknown", "not reported", "not_reported"}


def clean_primer(value: str) -> str:
    value = (value or "").strip().upper()
    if value.lower() in missing_values:
        return ""
    value = value.replace("5′", "").replace("3′", "")
    value = value.replace("5'", "").replace("3'", "")
    value = re.sub(r"[\s\-]", "", value)
    return value


with open(metadata_file, newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle)
    fields = set(reader.fieldnames or [])
    missing_columns = required - fields
    if missing_columns:
        raise SystemExit(
            "ERROR: Metadata is missing column(s): "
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
bioproject = next(iter(bioprojects))

layouts = {
    (row.get("layout") or "").strip().lower()
    for row in rows
    if (row.get("layout") or "").strip()
}
if len(layouts) != 1:
    raise SystemExit(
        f"ERROR: Expected one layout for study {study}; found: "
        + (", ".join(sorted(layouts)) or "none")
    )
layout = next(iter(layouts))
if layout not in {"paired", "single"}:
    raise SystemExit(f"ERROR: Unsupported layout: {layout!r}")

forward_primers = {clean_primer(row.get("primer_forward", "")) for row in rows}
forward_primers.discard("")
reverse_primers = {clean_primer(row.get("primer_reverse", "")) for row in rows}
reverse_primers.discard("")

if len(forward_primers) != 1:
    raise SystemExit(
        "ERROR: Expected exactly one non-empty forward primer "
        f"for study {study}; found: "
        + (", ".join(sorted(forward_primers)) or "none")
    )
forward = next(iter(forward_primers))

if layout == "paired":
    if len(reverse_primers) != 1:
        raise SystemExit(
            "ERROR: Expected exactly one non-empty reverse primer "
            f"for paired-end study {study}; found: "
            + (", ".join(sorted(reverse_primers)) or "none")
        )
    reverse = next(iter(reverse_primers))
else:
    reverse = next(iter(reverse_primers)) if len(reverse_primers) == 1 else ""

for label, primer in (("forward", forward), ("reverse", reverse)):
    if not primer:
        continue
    invalid = sorted(set(primer) - valid_iupac)
    if invalid:
        raise SystemExit(
            f"ERROR: {label} primer contains invalid character(s): "
            + ", ".join(invalid)
        )

print(f"BIOPROJECT={shlex.quote(bioproject)}")
print(f"LAYOUT={shlex.quote(layout)}")
print(f"FORWARD_PRIMER={shlex.quote(forward)}")
print(f"REVERSE_PRIMER={shlex.quote(reverse)}")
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

cat > "$LOG_FILE" <<EOF_LOG
==========================================
16S primer trimming log
==========================================
Study:         $STUDY
Dataset:       $DATASET
BioProject:    $BIOPROJECT
Job ID:        ${SLURM_JOB_ID:-not_available}
Started:       $(date)
EOF_LOG

log "Study: $STUDY"
log "BioProject: $BIOPROJECT"
log "Layout: $LAYOUT"
log "Metadata samples: $N_METADATA_SAMPLES"
log "Forward primer: $FORWARD_PRIMER"
if [[ "$LAYOUT" == "paired" ]]; then
    log "Reverse primer: $REVERSE_PRIMER"
fi

if [[ "$ANCHOR_5_PRIME" == "yes" ]]; then
    FRONT_F="^${FORWARD_PRIMER}"
    FRONT_R="^${REVERSE_PRIMER}"
elif [[ "$ANCHOR_5_PRIME" == "no" ]]; then
    FRONT_F="$FORWARD_PRIMER"
    FRONT_R="$REVERSE_PRIMER"
else
    log "ERROR: ANCHOR_5_PRIME must be yes or no."
    exit 1
fi

# ============================================================
# INPUT / OUTPUT ARTIFACTS
# ============================================================

if [[ "$LAYOUT" == "paired" ]]; then
    DEMUX_IN="${QIIME2_ARTIFACTS_DIR}/demux-paired-end.qza"
else
    DEMUX_IN="${QIIME2_ARTIFACTS_DIR}/demux-single-end.qza"
fi

TRIMMED="${TRIM_DIR}/demux-primer-trimmed.qza"

# Quality summaries before and after primer trimming
PRETRIM_SUMMARY="${TRIM_DIR}/demux-before-primer-trimming-summary.qzv"
TRIMMED_SUMMARY="${TRIM_DIR}/demux-primer-trimmed-summary.qzv"


[[ -f "$DEMUX_IN" ]] || {
    log "ERROR: Imported sequence artifact not found:"
    log "$DEMUX_IN"
    exit 1
}


# ============================================================
# PREVENT ACCIDENTAL OVERWRITING
# ============================================================

OUTPUTS=(
    "$TRIMMED"
    "$PRETRIM_SUMMARY"
    "$TRIMMED_SUMMARY"
)

for output in "${OUTPUTS[@]}"; do
    if [[ -e "$output" ]]; then
        log "ERROR: Output already exists:"
        log "$output"
        log "Move or delete existing primer-trimming outputs before rerunning."
        exit 1
    fi
done


# ============================================================
# LOAD APPTAINER
# ============================================================

module load apptainer

BIND_PATH="/iridisfs/scratch/ch5g20:/iridisfs/scratch/ch5g20"


# ============================================================
# CREATE PRE-TRIMMING QUALITY SUMMARY
#
# This provides the original read quality/length distribution
# for comparison with the post-Cutadapt sequences.
# ============================================================

log "Creating pre-trimming quality summary."

apptainer exec \
    --unsquash \
    --bind "$BIND_PATH" \
    "$QIIME2_CONTAINER" \
    qiime demux summarize \
        --i-data "$DEMUX_IN" \
        --o-visualization "$PRETRIM_SUMMARY"

log "Pre-trimming quality summary completed."


# ============================================================
# SET CUTADAPT DISCARD OPTION
# ============================================================

DISCARD_FLAG="--p-no-discard-untrimmed"

if [[ "$DISCARD_UNTRIMMED" == "yes" ]]; then
    DISCARD_FLAG="--p-discard-untrimmed"

elif [[ "$DISCARD_UNTRIMMED" != "no" ]]; then
    log "ERROR: DISCARD_UNTRIMMED must be yes or no."
    exit 1
fi


# ============================================================
# RUN CUTADAPT
# ============================================================

log "Starting Cutadapt primer trimming."
log "Anchored at read start: $ANCHOR_5_PRIME"
log "Discard untrimmed: $DISCARD_UNTRIMMED"
log "Maximum error rate: $ERROR_RATE"
log "Minimum overlap: $MINIMUM_OVERLAP"


if [[ "$LAYOUT" == "paired" ]]; then

    apptainer exec \
        --unsquash \
        --bind "$BIND_PATH" \
        "$QIIME2_CONTAINER" \
        qiime cutadapt trim-paired \
            --i-demultiplexed-sequences "$DEMUX_IN" \
            --p-front-f "$FRONT_F" \
            --p-front-r "$FRONT_R" \
            --p-error-rate "$ERROR_RATE" \
            --p-overlap "$MINIMUM_OVERLAP" \
            --p-cores "$SLURM_CPUS_PER_TASK" \
            "$DISCARD_FLAG" \
            --o-trimmed-sequences "$TRIMMED" \
            --verbose 2>&1 | tee -a "$LOG_FILE"

else

    apptainer exec \
        --unsquash \
        --bind "$BIND_PATH" \
        "$QIIME2_CONTAINER" \
        qiime cutadapt trim-single \
            --i-demultiplexed-sequences "$DEMUX_IN" \
            --p-front "$FRONT_F" \
            --p-error-rate "$ERROR_RATE" \
            --p-overlap "$MINIMUM_OVERLAP" \
            --p-cores "$SLURM_CPUS_PER_TASK" \
            "$DISCARD_FLAG" \
            --o-trimmed-sequences "$TRIMMED" \
            --verbose 2>&1 | tee -a "$LOG_FILE"

fi

log "Cutadapt primer trimming completed."


# ============================================================
# POST-TRIMMING QUALITY CHECK
#
# IMPORTANT:
# Use THIS quality summary when selecting DADA2
# trim/truncation parameters.
#
# Primer removal changes read lengths, so DADA2 truncation
# lengths should not be chosen solely from the original
# pre-Cutadapt quality summary.
# ============================================================

log "Creating post-trimming quality summary."

apptainer exec \
    --unsquash \
    --bind "$BIND_PATH" \
    "$QIIME2_CONTAINER" \
    qiime demux summarize \
        --i-data "$TRIMMED" \
        --o-visualization "$TRIMMED_SUMMARY"

log "Post-trimming quality summary completed."


# ============================================================
# FINAL SUMMARY
# ============================================================

{
    echo
    echo "Primer trimming outputs"
    echo "-----------------------"
    echo
    echo "Input sequence artifact:"
    echo "$DEMUX_IN"
    echo
    echo "Pre-trimming quality summary:"
    echo "$PRETRIM_SUMMARY"
    echo
    echo "Primer-trimmed sequence artifact:"
    echo "$TRIMMED"
    echo
    echo "Post-trimming quality summary:"
    echo "$TRIMMED_SUMMARY"
    echo
    echo "IMPORTANT:"
    echo "Choose DADA2 truncation lengths using the post-trimming"
    echo "quality summary rather than the original read summary."
    echo
    echo "Completed successfully: $(date)"
    echo

} >> "$LOG_FILE"

log "Primer trimming workflow completed successfully."
log "Pre-trimming QC:  $PRETRIM_SUMMARY"
log "Trimmed artifact: $TRIMMED"
log "Post-trimming QC: $TRIMMED_SUMMARY"
