#!/bin/bash
#SBATCH --time=01:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --output=%j-%x.out
#SBATCH --error=%j-%x.err

set -euo pipefail


# ============================================================
# DATASET TO PROCESS
# ============================================================


# Process one unique sample group from the metadata "study" column.
STUDY="PRJNA438021_china_qingdao_port_Carbon_steel_Q235_5"

# Use the study name consistently for output directories and filenames.
DATASET="$STUDY"


# ============================================================
# BASE PATHS
# ============================================================

METADATA="/iridisfs/scratch/ch5g20/MIC/16S_comparison/metadata/16S_metadata.csv"

QIIME2_ARTIFACTS_BASE="/iridisfs/scratch/ch5g20/MIC/16S_comparison/qiime2_artifacts"
MANIFEST_BASE="/iridisfs/scratch/ch5g20/MIC/16S_comparison/manifests"

QIIME2_ARTIFACTS_DIR="${QIIME2_ARTIFACTS_BASE}/${DATASET}"
MANIFEST="${MANIFEST_BASE}/${DATASET}_manifest.tsv"

QIIME2_CONTAINER="${HOME}/software/qiime2-2026.4.sif"

QUALITY_BASE="/iridisfs/scratch/ch5g20/MIC/16S_comparison/quality_reports"

QUALITY_DIR="${QUALITY_BASE}/${DATASET}"

FASTQC_DIR="${QUALITY_DIR}/fastqc"
MULTIQC_DIR="${QUALITY_DIR}/multiqc"

FASTQC_ENV="myenv"

LOG_FILE="${QIIME2_ARTIFACTS_DIR}/processing_log.txt"

# ============================================================
# CREATE DIRECTORIES
# ============================================================

mkdir -p "$QIIME2_ARTIFACTS_DIR"
mkdir -p "$MANIFEST_BASE"

mkdir -p "$FASTQC_DIR"
mkdir -p "$MULTIQC_DIR"


# ============================================================
# CHECK REQUIRED INPUTS
# ============================================================

if [[ ! -f "$METADATA" ]]; then
    echo "ERROR: Metadata file not found:"
    echo "$METADATA"
    exit 1
fi

if [[ ! -f "$QIIME2_CONTAINER" ]]; then
    echo "ERROR: QIIME 2 container not found:"
    echo "$QIIME2_CONTAINER"
    exit 1
fi


# ============================================================
# READ DATASET INFORMATION FROM METADATA FILE
#
# Python is used because the CSV contains quoted fields with
# commas, such as "V6,V7,V8".
# ============================================================

eval "$(
python - "$METADATA" "$STUDY" <<'PYTHON'
import csv
import shlex
import sys

metadata_file = sys.argv[1]
study = sys.argv[2]

with open(metadata_file, newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle)

    required_columns = {
        "study", "bioproject", "layout", "path", "sample_id", "run_id"
    }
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
        f"ERROR: Expected one BioProject for study {study}, found: "
        + ", ".join(sorted(bioprojects))
    )

bioproject = next(iter(bioprojects))

layouts = {
    row["layout"].strip().lower()
    for row in rows
    if row["layout"].strip()
}

if len(layouts) != 1:
    raise SystemExit(
        f"ERROR: Expected one layout for study {study}, found: "
        + ", ".join(sorted(layouts))
    )

layout = next(iter(layouts))

if layout not in {"paired", "single"}:
    raise SystemExit(
        f"ERROR: Layout must be 'paired' or 'single', not {layout!r}"
    )

paths = {
    row["path"].strip().rstrip("/")
    for row in rows
    if row["path"].strip()
}

if len(paths) != 1:
    raise SystemExit(
        f"ERROR: Expected one raw-data path for study {study}, found: "
        + ", ".join(sorted(paths))
    )

raw_dir = next(iter(paths))

print(f"BIOPROJECT={shlex.quote(bioproject)}")
print(f"LAYOUT={shlex.quote(layout)}")
print(f"RAW_DIR={shlex.quote(raw_dir)}")
print(f"N_METADATA_SAMPLES={len(rows)}")
PYTHON
)"


# ============================================================
# ADD TO PROCESSING LOG FILE
#
# BIOPROJECT is populated by the metadata-reading block above,
# so it is now safe to reference it with `set -u` enabled.
# ============================================================

cat > "$LOG_FILE" <<EOF
==========================================
16S QIIME2 Import and QC Log
==========================================

Study/sample group: $STUDY
Dataset:            $DATASET
BioProject:         $BIOPROJECT
Date:               $(date)

EOF


echo "Study/sample group:      $STUDY"
echo "BioProject:              $BIOPROJECT"
echo "Dataset output name:     $DATASET"
echo "Layout:                  $LAYOUT"
echo "Raw-data directory:      $RAW_DIR"
echo "Metadata sample count:   $N_METADATA_SAMPLES"
echo


if [[ ! -d "$RAW_DIR" ]]; then
    echo "ERROR: Raw-data directory does not exist:"
    echo "$RAW_DIR"
    echo
    echo "Check the path column in:"
    echo "$METADATA"
    exit 1
fi

#add info to log file
{
echo "Study:                $STUDY"
echo "BioProject:           $BIOPROJECT"
echo "Layout:               $LAYOUT"
echo "Raw directory:        $RAW_DIR"
echo "Metadata samples:     $N_METADATA_SAMPLES"
} >> "$LOG_FILE"

# ============================================================
# GENERATE MANIFEST
#
# Uses:
#   sample_id as the QIIME 2 sample ID
#   run_id to locate the corresponding FASTQ files
#
# Supported naming:
#
# Paired:
#   RUN_1.fastq.gz and RUN_2.fastq.gz
#
# Single:
#   RUN.fastq.gz
#   or RUN_1.fastq.gz
# ============================================================

python - "$METADATA" "$STUDY" "$LAYOUT" "$RAW_DIR" "$MANIFEST" <<'PYTHON'
import csv
import os
import sys

metadata_file = sys.argv[1]
study = sys.argv[2]
layout = sys.argv[3]
raw_dir = sys.argv[4]
manifest_file = sys.argv[5]

with open(metadata_file, newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle)
    rows = [
        row for row in reader
        if row["study"].strip() == study
    ]

if not rows:
    raise SystemExit(
        f"ERROR: No metadata rows found for study {study}"
    )

seen_samples = set()
seen_runs = set()
manifest_rows = []

for row in rows:
    sample_id = row["sample_id"].strip()
    run_id = row["run_id"].strip()

    if not sample_id:
        raise SystemExit("ERROR: A metadata row has an empty sample_id")

    if not run_id:
        raise SystemExit(
            f"ERROR: Sample {sample_id} has an empty run_id"
        )

    if sample_id in seen_samples:
        raise SystemExit(
            f"ERROR: Duplicate sample_id in metadata: {sample_id}"
        )

    if run_id in seen_runs:
        raise SystemExit(
            f"ERROR: Duplicate run_id in metadata: {run_id}"
        )

    seen_samples.add(sample_id)
    seen_runs.add(run_id)

    if layout == "paired":
        forward = os.path.join(raw_dir, f"{run_id}_1.fastq.gz")
        reverse = os.path.join(raw_dir, f"{run_id}_2.fastq.gz")

        missing = [
            path for path in (forward, reverse)
            if not os.path.isfile(path)
        ]

        if missing:
            raise SystemExit(
                "ERROR: Missing paired FASTQ file(s) for "
                f"{sample_id}:\n  " + "\n  ".join(missing)
            )

        manifest_rows.append((sample_id, forward, reverse))

    else:
        possible_files = [
            os.path.join(raw_dir, f"{run_id}.fastq.gz"),
            os.path.join(raw_dir, f"{run_id}_1.fastq.gz"),
        ]

        fastq = next(
            (path for path in possible_files if os.path.isfile(path)),
            None,
        )

        if fastq is None:
            raise SystemExit(
                f"ERROR: No single-end FASTQ found for {sample_id}.\n"
                "Checked:\n  " + "\n  ".join(possible_files)
            )

        manifest_rows.append((sample_id, fastq))

with open(manifest_file, "w", newline="") as handle:
    if layout == "paired":
        handle.write(
            "sample-id\t"
            "forward-absolute-filepath\t"
            "reverse-absolute-filepath\n"
        )
    else:
        handle.write("sample-id\tabsolute-filepath\n")

    for values in manifest_rows:
        handle.write("\t".join(values) + "\n")

print(
    f"Created {layout}-end manifest with "
    f"{len(manifest_rows)} samples:"
)
print(manifest_file)
PYTHON


# ============================================================
# MANIFEST VALIDATION
# ============================================================

MANIFEST_SAMPLE_COUNT=$(tail -n +2 "$MANIFEST" | wc -l)

echo
echo "Manifest sample count: $MANIFEST_SAMPLE_COUNT"
echo "First five lines:"
head -n 5 "$MANIFEST"
echo

if [[ "$MANIFEST_SAMPLE_COUNT" -ne "$N_METADATA_SAMPLES" ]]; then
    echo "ERROR: Manifest and metadata sample counts differ."
    exit 1
fi

if [[ "$LAYOUT" == "paired" ]]; then
    EXPECTED_FIELDS=3
else
    EXPECTED_FIELDS=2
fi

if ! awk -F $'\t' -v expected="$EXPECTED_FIELDS" \
    'NF != expected {exit 1}' "$MANIFEST"
then
    echo "ERROR: Manifest contains malformed rows."
    exit 1
fi

###########################################################
# FASTQC + MULTIQC
###########################################################

echo
echo "Running FastQC..."
echo

# Temporarily disable nounset while sourcing bashrc
set +u
source ~/.bashrc
conda activate "$FASTQC_ENV"
set -u


#run FASTQC and MULTIQC with:
if [[ "$LAYOUT" == "paired" ]]; then

    fastqc \
        "$RAW_DIR"/*_1.fastq.gz \
        "$RAW_DIR"/*_2.fastq.gz \
        --threads "$SLURM_CPUS_PER_TASK" \
        --outdir "$FASTQC_DIR"

else

    fastqc \
        "$RAW_DIR"/*.fastq.gz \
        --threads "$SLURM_CPUS_PER_TASK" \
        --outdir "$FASTQC_DIR"

fi

echo
echo "Running MultiQC..."
echo

multiqc \
    "$FASTQC_DIR" \
    --outdir "$MULTIQC_DIR"


conda deactivate

#add info to log file
echo "FastQC: completed ($(date))" >> "$LOG_FILE"
echo "MultiQC: completed ($(date))" >> "$LOG_FILE"

echo "Manifest: $MANIFEST" >> "$LOG_FILE"
echo "Manifest samples: $MANIFEST_SAMPLE_COUNT" >> "$LOG_FILE"

# ============================================================
# LOAD APPTAINER
# ============================================================

module load apptainer

BIND_PATH="/iridisfs/scratch/ch5g20:/iridisfs/scratch/ch5g20"


# ============================================================
# SET LAYOUT-SPECIFIC QIIME 2 VALUES
# ============================================================

if [[ "$LAYOUT" == "paired" ]]; then

    SEMANTIC_TYPE="SampleData[PairedEndSequencesWithQuality]"
    INPUT_FORMAT="PairedEndFastqManifestPhred33V2"

    DEMUX="${QIIME2_ARTIFACTS_DIR}/demux-paired-end.qza"
    DEMUX_SUMMARY="${QIIME2_ARTIFACTS_DIR}/demux-paired-end-summary.qzv"

else

    SEMANTIC_TYPE="SampleData[SequencesWithQuality]"
    INPUT_FORMAT="SingleEndFastqManifestPhred33V2"

    DEMUX="${QIIME2_ARTIFACTS_DIR}/demux-single-end.qza"
    DEMUX_SUMMARY="${QIIME2_ARTIFACTS_DIR}/demux-single-end-summary.qzv"

fi


# ============================================================
# IMPORT SEQUENCES
# ============================================================

apptainer exec \
    --unsquash \
    --bind "$BIND_PATH" \
    "$QIIME2_CONTAINER" \
    qiime tools import \
        --type "$SEMANTIC_TYPE" \
        --input-path "$MANIFEST" \
        --output-path "$DEMUX" \
        --input-format "$INPUT_FORMAT"


echo "QIIME2 import: completed" >> "$LOG_FILE"
# ============================================================
# CREATE QUALITY VISUALIZATION
# ============================================================

apptainer exec \
    --unsquash \
    --bind "$BIND_PATH" \
    "$QIIME2_CONTAINER" \
    qiime demux summarize \
        --i-data "$DEMUX" \
        --o-visualization "$DEMUX_SUMMARY"


echo "QIIME2 quality report: completed" >> "$LOG_FILE"


echo
echo "Import and quality-summary step completed successfully."
echo
echo "Layout:"
echo "  $LAYOUT"
echo
echo "Imported artifact:"
echo "  $DEMUX"
echo
echo "Quality report:"
echo "  $DEMUX_SUMMARY"





echo "Samples processed: $MANIFEST_SAMPLE_COUNT" >> "$LOG_FILE"

echo "FASTQ files:" >> "$LOG_FILE"
find "$RAW_DIR" -name "*.fastq.gz" | wc -l >> "$LOG_FILE"
