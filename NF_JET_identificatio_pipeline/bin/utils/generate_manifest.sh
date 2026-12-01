#!/usr/bin/env bash

set -euo pipefail

# ============================================================
# NeonDisco-TEAL
# Utility: Generate Nextflow manifest.tsv
#
# Required arguments:
#   rnaseqDir   Directory containing paired FASTQ files
#   HLAfiles    TSV containing sampleName and hlaAllotypes
#   outputDir   Output manifest path
#
# Output:
#   sampleName, rnaFastq1, rnaFastq2, hlaAlleles
#
# Features:
#   - Natural numerical and alphabetical sample sorting
#   - Case-insensitive R1/R2 filename matching
#   - Named command-line arguments
#   - FASTQ and HLA matching validation
# ============================================================

usage() {
    cat <<EOF
Usage:
  ./generate_manifest.sh \\
    rnaseqDir <FASTQ_DIR> \\
    HLAfiles <HLA_TSV> \\
    outputDir <OUTPUT_MANIFEST>

Example:
  ./NF_JET_identificatio_pipeline/bin/utils/generate_manifest.sh \\
    rnaseqDir /GB/sufyazi/raw-data/fastqs/MyBrCa-TNBC-rnaseq \\
    HLAfiles /home/faramir/repos/neondisco-jet/inputData/Cohortwide_HLA_types.tsv \\
    outputDir /home/faramir/repos/neondisco-jet/infoDir/batch1-TNBC.tsv
EOF
    exit 1
}

# ------------------------------------------------------------
# 1. Parse named arguments
# ------------------------------------------------------------

FASTQ_DIR=""
HLA_TSV=""
OUTPUT=""

while (($#)); do

    if (($# < 2)); then
        echo "ERROR: Missing value for argument: $1"
        usage
    fi

    argument="$1"
    value="$2"

    case "$argument" in

        rnaseqDir)
            [[ -z "$FASTQ_DIR" ]] || {
                echo "ERROR: Duplicate argument: rnaseqDir"
                exit 1
            }
            FASTQ_DIR="$value"
            ;;

        HLAfiles)
            [[ -z "$HLA_TSV" ]] || {
                echo "ERROR: Duplicate argument: HLAfiles"
                exit 1
            }
            HLA_TSV="$value"
            ;;

        outputDir)
            [[ -z "$OUTPUT" ]] || {
                echo "ERROR: Duplicate argument: outputDir"
                exit 1
            }
            OUTPUT="$value"
            ;;

        *)
            echo "ERROR: Unknown argument: $argument"
            usage
            ;;
    esac

    shift 2

done

if [[ -z "$FASTQ_DIR" || -z "$HLA_TSV" || -z "$OUTPUT" ]]; then
    echo "ERROR: All three arguments are required."
    usage
fi

FASTQ_DIR=$(realpath "$FASTQ_DIR")
HLA_TSV=$(realpath "$HLA_TSV")
OUTPUT=$(realpath -m "$OUTPUT")

if [[ ! -d "$FASTQ_DIR" ]]; then
    echo "ERROR: FASTQ directory does not exist: $FASTQ_DIR"
    exit 1
fi

if [[ ! -f "$HLA_TSV" ]]; then
    echo "ERROR: HLA TSV does not exist: $HLA_TSV"
    exit 1
fi

mkdir -p "$(dirname "$OUTPUT")"

TEMP_OUTPUT=$(mktemp "${OUTPUT}.tmp.XXXXXX")
trap 'rm -f "$TEMP_OUTPUT"' EXIT

declare -A R1_FILES
declare -A R2_FILES
declare -A HLA_DATA
declare -A PROCESSED

# ------------------------------------------------------------
# 2. Read HLA TSV
# ------------------------------------------------------------

echo "Reading HLA information..."

while IFS=$'\t' read -r sample hla || [[ -n "${sample:-}" ]]; do

    sample=${sample%$'\r'}
    hla=${hla%$'\r'}

    # Skip header and empty lines
    [[ "$sample" == "sampleName" ]] && continue
    [[ -z "$sample" ]] && continue

    if [[ -z "$hla" ]]; then
        echo "ERROR: Missing HLA alleles for sample: $sample"
        exit 1
    fi

    if [[ -n "${HLA_DATA[$sample]+exists}" ]]; then
        echo "ERROR: Duplicate HLA entry: $sample"
        exit 1
    fi

    HLA_DATA["$sample"]="$hla"

done < "$HLA_TSV"

# ------------------------------------------------------------
# 3. Identify FASTQ pairs
# ------------------------------------------------------------

echo "Scanning FASTQ directory..."

shopt -s nullglob

for file in "$FASTQ_DIR"/*; do

    [[ -f "$file" ]] || continue

    filename=$(basename "$file")

    # Match R1/r1 and R2/r2 FASTQ filenames
    if [[ "$filename" =~ ^(.+)_([Rr])([12])\.(fastq|fq)(\.gz)?$ ]]; then

        sample="${BASH_REMATCH[1]}"
        read_number="${BASH_REMATCH[3]}"

        filepath=$(realpath "$file")

        if [[ "$read_number" == "1" ]]; then

            if [[ -n "${R1_FILES[$sample]+exists}" ]]; then
                echo "ERROR: Duplicate R1 FASTQ for $sample"
                exit 1
            fi

            R1_FILES["$sample"]="$filepath"

        else

            if [[ -n "${R2_FILES[$sample]+exists}" ]]; then
                echo "ERROR: Duplicate R2 FASTQ for $sample"
                exit 1
            fi

            R2_FILES["$sample"]="$filepath"

        fi
    fi

done

# ------------------------------------------------------------
# 4. Collect unique sample IDs and sort naturally
# ------------------------------------------------------------

for sample in "${!R1_FILES[@]}" "${!R2_FILES[@]}"; do

    [[ -n "$sample" ]] || continue
    PROCESSED["$sample"]=1

done

# Natural sorting:
# 2T before 10T
# A2T before A10T

mapfile -t SORTED_SAMPLES < <(
    printf '%s\n' "${!PROCESSED[@]}" | LC_ALL=C sort -V
)

# ------------------------------------------------------------
# 5. Generate manifest
# ------------------------------------------------------------

printf "sampleName\trnaFastq1\trnaFastq2\thlaAlleles\n" > "$TEMP_OUTPUT"

matched=0
missing_hla=0
incomplete=0

for sample in "${SORTED_SAMPLES[@]}"; do

    if [[ -z "${R1_FILES[$sample]+exists}" ||
          -z "${R2_FILES[$sample]+exists}" ]]; then

        echo "WARNING: Incomplete FASTQ pair: $sample"
        incomplete=$((incomplete + 1))
        continue
    fi

    if [[ -z "${HLA_DATA[$sample]+exists}" ]]; then

        echo "WARNING: No HLA information for: $sample"
        missing_hla=$((missing_hla + 1))
        continue
    fi

    printf "%s\t%s\t%s\t%s\n" \
        "$sample" \
        "${R1_FILES[$sample]}" \
        "${R2_FILES[$sample]}" \
        "${HLA_DATA[$sample]}" >> "$TEMP_OUTPUT"

    matched=$((matched + 1))

done

# ------------------------------------------------------------
# 6. Check for HLA samples without FASTQ files
# ------------------------------------------------------------

mapfile -t SORTED_HLA_SAMPLES < <(
    printf '%s\n' "${!HLA_DATA[@]}" | LC_ALL=C sort -V
)

for sample in "${SORTED_HLA_SAMPLES[@]}"; do

    if [[ -z "${PROCESSED[$sample]+exists}" ]]; then
        echo "WARNING: HLA sample has no FASTQ files: $sample"
    fi

done

# ------------------------------------------------------------
# 7. Finalise
# ------------------------------------------------------------

if (( matched == 0 )); then
    echo "ERROR: No samples were successfully matched."
    exit 1
fi

mv "$TEMP_OUTPUT" "$OUTPUT"
trap - EXIT

echo
echo "============================================"
echo "Manifest generation completed."
echo "============================================"
echo "Matched samples        : $matched"
echo "Missing HLA samples    : $missing_hla"
echo "Incomplete FASTQ pairs: $incomplete"
echo "Output                 : $OUTPUT"
echo "============================================"
