#!/bin/bash
#SBATCH --job-name=train_16S_classifiers
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=96G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/train_classifiers_%j.out
#SBATCH --error=logs/train_classifiers_%j.err

set -euo pipefail

###############################################################################
# USER SETTINGS
###############################################################################

# Metadata CSV containing one row per sample.
METADATA="/iridisfs/scratch/ch5g20/MIC/16S_comparison/metadata/16S_metadata_corrected.csv"

# QIIME 2 reference artifacts. Both must come from the same SILVA release.
REFERENCE_SEQS="/iridisfs/scratch/ch5g20/MIC/16S_comparison/reference_databases/silva-138.2-ssu-ref-nr99-seqs.qza"
REFERENCE_TAXONOMY="/iridisfs/scratch/ch5g20/MIC/16S_comparison/reference_databases/silva-138.2-ssu-ref-nr99-tax.qza"

# Directory in which extracted reference reads and trained classifiers are saved.
OUTPUT_ROOT="/iridisfs/scratch/ch5g20/MIC/16S_comparison/reference_databases/silva-138.2_region_specific"

BIND_PATH="/iridisfs/scratch/ch5g20"
QIIME2_CONTAINER="${HOME}/software/qiime2-2026.4.sif"

# Metadata columns.
FORWARD_COLUMN="primer_forward"
REVERSE_COLUMN="primer_reverse"
CLASSIFIER_NAME_COLUMN="classifier_name"
CLASSIFIER_TYPE_COLUMN="classifier_type"
PRIMER_STATUS_COLUMN="primer_information_status"
REGION_COLUMN="standardized_region"

# Values in classifier_type that should trigger region-specific training.
# Matching is case-insensitive.
REGION_SPECIFIC_VALUE="region_specific"

# Reference-read extraction settings.
# These broad defaults accommodate heterogeneous amplicon lengths. Adjust only
# if extraction diagnostics show a clear need.
MIN_LENGTH=50
MAX_LENGTH=2000
READ_ORIENTATION="both"

# Parallelism for classifier fitting.
N_JOBS="${SLURM_CPUS_PER_TASK:-1}"

# Set to "true" to replace classifiers that already exist.
OVERWRITE="false"

###############################################################################
# PREPARATION
###############################################################################

module load apptainer

mkdir -p logs
mkdir -p "${OUTPUT_ROOT}"/{classifiers,extracted_reads,logs,metadata}

for required_file in "${METADATA}" "${REFERENCE_SEQS}" "${REFERENCE_TAXONOMY}"; do
    if [[ ! -f "${required_file}" ]]; then
        echo "ERROR: Required file not found: ${required_file}" >&2
        exit 1
    fi
done

COMMANDS_TSV="${OUTPUT_ROOT}/metadata/classifier_build_plan.tsv"
SUMMARY_TSV="${OUTPUT_ROOT}/metadata/classifier_build_summary.tsv"
FALLBACK_TSV="${OUTPUT_ROOT}/metadata/full_length_fallback_rows.tsv"

###############################################################################
# BUILD A DEDUPLICATED CLASSIFIER PLAN FROM THE SAMPLE METADATA
###############################################################################

python - "${METADATA}" "${COMMANDS_TSV}" "${FALLBACK_TSV}" \
    "${FORWARD_COLUMN}" "${REVERSE_COLUMN}" "${CLASSIFIER_NAME_COLUMN}" \
    "${CLASSIFIER_TYPE_COLUMN}" "${PRIMER_STATUS_COLUMN}" "${REGION_COLUMN}" \
    "${REGION_SPECIFIC_VALUE}" <<'PYTHON'
import csv
import hashlib
import re
import sys
from pathlib import Path

(
    metadata_path,
    plan_path,
    fallback_path,
    forward_col,
    reverse_col,
    name_col,
    type_col,
    status_col,
    region_col,
    region_specific_value,
) = sys.argv[1:]

VALID_IUPAC = set("ACGTRYSWKMBDHVN")
MISSING = {"", "na", "n/a", "nan", "none", "null", "unknown", "not reported", "not_reported"}

def clean(value):
    return "" if value is None else str(value).strip()

def clean_sequence(value):
    return re.sub(r"[\s\-5'′3'″]", "", clean(value).upper())

def safe_name(value):
    value = clean(value)
    value = re.sub(r"\.qza$", "", value, flags=re.IGNORECASE)
    value = re.sub(r"[^A-Za-z0-9._-]+", "_", value)
    return value.strip("._-")

def is_missing(value):
    return clean(value).lower() in MISSING

with open(metadata_path, newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle)
    fieldnames = reader.fieldnames or []
    rows = list(reader)

required = [forward_col, reverse_col]
missing_columns = [column for column in required if column not in fieldnames]
if missing_columns:
    raise SystemExit(
        "ERROR: Metadata is missing required column(s): "
        + ", ".join(missing_columns)
        + "\nAvailable columns: "
        + ", ".join(fieldnames)
    )

optional_present = {
    "classifier_name": name_col in fieldnames,
    "classifier_type": type_col in fieldnames,
    "primer_status": status_col in fieldnames,
    "region": region_col in fieldnames,
}

unique_pairs = {}
fallback_rows = []

for row_number, row in enumerate(rows, start=2):
    forward_raw = clean(row.get(forward_col, ""))
    reverse_raw = clean(row.get(reverse_col, ""))
    classifier_type = clean(row.get(type_col, "")) if optional_present["classifier_type"] else ""
    primer_status = clean(row.get(status_col, "")) if optional_present["primer_status"] else ""
    region = clean(row.get(region_col, "")) if optional_present["region"] else ""
    requested_name = clean(row.get(name_col, "")) if optional_present["classifier_name"] else ""

    forward = clean_sequence(forward_raw)
    reverse = clean_sequence(reverse_raw)

    reasons = []

    if classifier_type and classifier_type.lower() != region_specific_value.lower():
        reasons.append(f"classifier_type={classifier_type}")

    if is_missing(forward_raw) or is_missing(reverse_raw):
        reasons.append("missing primer sequence")

    invalid_forward = sorted(set(forward) - VALID_IUPAC)
    invalid_reverse = sorted(set(reverse) - VALID_IUPAC)

    if invalid_forward:
        reasons.append("invalid forward-primer character(s): " + "".join(invalid_forward))
    if invalid_reverse:
        reasons.append("invalid reverse-primer character(s): " + "".join(invalid_reverse))

    if not forward or not reverse:
        reasons.append("empty cleaned primer sequence")

    if reasons:
        fallback_rows.append({
            "metadata_row": row_number,
            "primer_forward": forward_raw,
            "primer_reverse": reverse_raw,
            "classifier_type": classifier_type,
            "primer_information_status": primer_status,
            "standardized_region": region,
            "reason": "; ".join(dict.fromkeys(reasons)),
        })
        continue

    pair_key = (forward, reverse)

    generated_hash = hashlib.sha256(f"{forward}|{reverse}".encode()).hexdigest()[:10]
    default_name = f"{region or 'region'}_{generated_hash}"
    classifier_name = safe_name(requested_name) or safe_name(default_name)

    if pair_key in unique_pairs:
        existing = unique_pairs[pair_key]
        if classifier_name != existing["classifier_name"] and requested_name:
            raise SystemExit(
                f"ERROR: The same primer pair has conflicting classifier names: "
                f"{existing['classifier_name']} and {classifier_name}."
            )
        existing["metadata_rows"].append(str(row_number))
        existing["primer_statuses"].add(primer_status)
        existing["regions"].add(region)
    else:
        unique_pairs[pair_key] = {
            "classifier_name": classifier_name,
            "primer_forward": forward,
            "primer_reverse": reverse,
            "metadata_rows": [str(row_number)],
            "primer_statuses": {primer_status},
            "regions": {region},
        }

# A classifier filename must identify only one primer pair.
names_to_pairs = {}
for pair, record in unique_pairs.items():
    name = record["classifier_name"]
    if name in names_to_pairs and names_to_pairs[name] != pair:
        raise SystemExit(
            f"ERROR: classifier_name '{name}' is assigned to more than one primer pair."
        )
    names_to_pairs[name] = pair

plan_fields = [
    "classifier_name",
    "primer_forward",
    "primer_reverse",
    "standardized_region",
    "primer_information_status",
    "metadata_rows",
]

with open(plan_path, "w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=plan_fields, delimiter="\t")
    writer.writeheader()
    for record in sorted(unique_pairs.values(), key=lambda x: x["classifier_name"]):
        writer.writerow({
            "classifier_name": record["classifier_name"],
            "primer_forward": record["primer_forward"],
            "primer_reverse": record["primer_reverse"],
            "standardized_region": "|".join(sorted(x for x in record["regions"] if x)),
            "primer_information_status": "|".join(
                sorted(x for x in record["primer_statuses"] if x)
            ),
            "metadata_rows": ",".join(record["metadata_rows"]),
        })

fallback_fields = [
    "metadata_row",
    "primer_forward",
    "primer_reverse",
    "classifier_type",
    "primer_information_status",
    "standardized_region",
    "reason",
]

with open(fallback_path, "w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=fallback_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(fallback_rows)

print(f"Unique region-specific primer pairs: {len(unique_pairs)}")
print(f"Rows assigned to fallback/not trained: {len(fallback_rows)}")
print(f"Build plan: {plan_path}")
print(f"Fallback report: {fallback_path}")
PYTHON

###############################################################################
# TRAIN ONE CLASSIFIER PER UNIQUE PRIMER PAIR
###############################################################################

printf "classifier_name\tprimer_forward\tprimer_reverse\tstatus\textracted_reads\tclassifier\n" \
    > "${SUMMARY_TSV}"

tail -n +2 "${COMMANDS_TSV}" |
while IFS=$'\t' read -r CLASSIFIER_NAME FORWARD_PRIMER REVERSE_PRIMER REGION PRIMER_STATUS METADATA_ROWS; do

    [[ -z "${CLASSIFIER_NAME}" ]] && continue

    EXTRACTED_READS="${OUTPUT_ROOT}/extracted_reads/${CLASSIFIER_NAME}_reference_reads.qza"
    CLASSIFIER="${OUTPUT_ROOT}/classifiers/${CLASSIFIER_NAME}.qza"
    CLASSIFIER_LOG="${OUTPUT_ROOT}/logs/${CLASSIFIER_NAME}.log"

    {
        echo "============================================================"
        echo "Classifier: ${CLASSIFIER_NAME}"
        echo "Forward primer: ${FORWARD_PRIMER}"
        echo "Reverse primer: ${REVERSE_PRIMER}"
        echo "Region: ${REGION:-not supplied}"
        echo "Primer status: ${PRIMER_STATUS:-not supplied}"
        echo "Metadata rows: ${METADATA_ROWS}"
        echo "Started: $(date)"
        echo "============================================================"
    } | tee "${CLASSIFIER_LOG}"

    if [[ -f "${CLASSIFIER}" && "${OVERWRITE}" != "true" ]]; then
        echo "Classifier already exists; skipping: ${CLASSIFIER}" | tee -a "${CLASSIFIER_LOG}"
        printf "%s\t%s\t%s\tskipped_existing\t%s\t%s\n" \
            "${CLASSIFIER_NAME}" "${FORWARD_PRIMER}" "${REVERSE_PRIMER}" \
            "${EXTRACTED_READS}" "${CLASSIFIER}" >> "${SUMMARY_TSV}"
        continue
    fi

    if [[ -f "${EXTRACTED_READS}" && "${OVERWRITE}" != "true" ]]; then
        echo "Reusing existing extracted references: ${EXTRACTED_READS}" \
            | tee -a "${CLASSIFIER_LOG}"
    else
        rm -f "${EXTRACTED_READS}"

        echo "Extracting primer-specific reference reads..." | tee -a "${CLASSIFIER_LOG}"


    apptainer exec \
        --unsquash \
        --bind "$BIND_PATH" \
        "$QIIME2_CONTAINER" \
        qiime feature-classifier extract-reads \
            --i-sequences "${REFERENCE_SEQS}" \
            --p-f-primer "${FORWARD_PRIMER}" \
            --p-r-primer "${REVERSE_PRIMER}" \
            --p-min-length "${MIN_LENGTH}" \
            --p-max-length "${MAX_LENGTH}" \
            --p-read-orientation "${READ_ORIENTATION}" \
            --o-reads "${EXTRACTED_READS}" \
            2>&1 | tee -a "${CLASSIFIER_LOG}"
    fi

    echo "Training Naive Bayes classifier..." | tee -a "${CLASSIFIER_LOG}"

    rm -f "${CLASSIFIER}"

    apptainer exec \
        --unsquash \
        --bind "$BIND_PATH" \
        "$QIIME2_CONTAINER" \
    qiime feature-classifier fit-classifier-naive-bayes \
        --i-reference-reads "${EXTRACTED_READS}" \
        --i-reference-taxonomy "${REFERENCE_TAXONOMY}" \
        --o-classifier "${CLASSIFIER}" \
        2>&1 | tee -a "${CLASSIFIER_LOG}"

    apptainer exec \
        --unsquash \
        --bind "$BIND_PATH" \
        "$QIIME2_CONTAINER" \
    qiime tools peek "${CLASSIFIER}" | tee -a "${CLASSIFIER_LOG}"

    printf "%s\t%s\t%s\tbuilt\t%s\t%s\n" \
        "${CLASSIFIER_NAME}" "${FORWARD_PRIMER}" "${REVERSE_PRIMER}" \
        "${EXTRACTED_READS}" "${CLASSIFIER}" >> "${SUMMARY_TSV}"

    echo "Completed: $(date)" | tee -a "${CLASSIFIER_LOG}"
done

echo
echo "Classifier workflow complete."
echo "Build summary: ${SUMMARY_TSV}"
echo "Classifiers: ${OUTPUT_ROOT}/classifiers"
echo "Rows requiring a full-length fallback or review: ${FALLBACK_TSV}"
