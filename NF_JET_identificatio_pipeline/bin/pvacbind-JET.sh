#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 6 ]]; then
    echo "Usage: $0 SAMPLE FASTA HLA_ALLELES SIZE THREADS OUTDIR" >&2
    exit 1
fi

sample=$1
fasta=$2
alleles=$3
size=$4
threads=$5
outdir=$6

status_file="${sample}_size${size}_netMHCstab_status.txt"

[[ -f "$fasta" && -r "$fasta" ]] || { echo "Cannot read $fasta" >&2; exit 1; }
[[ "$alleles" =~ HLA-[ABC] ]] || { echo "Invalid HLA list: $alleles" >&2; exit 1; }
alleles=$(sed -E 's/HLA-([ABC])([0-9])/HLA-\1*\2/g' <<< "$alleles")

mkdir -p "$outdir"
if [[ ! -s "$fasta" ]]; then
    echo "SKIPPED: no peptides for ${sample} size ${size}" | tee "$status_file" >&2
    exit 0
fi

extra=()
if [[ ${KEEP_TMP:-false} == true ]]; then
    extra+=(-k)
fi

# Attempts with --netmhc-stab before giving up on stability prediction.
stab_attempts="${STAB_ATTEMPTS:-3}"

run_pvacbind() {
    pvacbind run "$fasta" "$sample" "$alleles" \
        NetMHCpan NetMHCpanEL MHCflurryEL BigMHC_IM PRIME DeepImmuno \
        "$outdir" \
        --iedb-install-directory /opt/iedb \
        --allele-specific-binding-thresholds \
        "$@" \
        -e1 "$size" -t "$threads" "${extra[@]}"
}

if run_pvacbind; then
    echo "OK: ${sample} size ${size} completed" | tee "$status_file" >&2
    echo "Start netmhc-stab run for ${sample} size ${size}" >&2
    if pvacbind netmhc_stab "pvacbind_size${size}/MHC_Class_I/${sample}.MHC_I.all_epitopes.tsv" "pvacbind_size${size}/MHC_Class_I/${sample}_netMHCstab.MHC_I.all_epitopes.tsv"
    then
        echo "OK: ${sample} size ${size} netmhc-stab completed" | tee "$status_file" >&2
        exit 0
    else
        echo "WARNING: ${sample} size ${size} netmhc-stab failed" >&2
        exit 0
    fi
    exit 0
else
    echo "WARNING:pVACbind run ${sample} size ${size} failed" >&2
    exit 0
fi

### netmhc-stab is currently disabled because it is not working properly with the current version of pVACbind. The following code is commented out until this issue is resolved.
# #for attempt in $(seq 1 "$stab_attempts"); do
# #    sleep 5
# #    echo "pVACbind attempt ${attempt}/${stab_attempts} with --netmhc-stab for ${sample} size ${size}" >&2
# #    if run_pvacbind --netmhc-stab; then
# #        echo "OK: ${sample} size ${size} completed on attempt ${attempt}" | tee "$status_file" >&2
# #        exit 0
#     fi
#     echo "WARNING: attempt ${attempt} failed for ${sample} size ${size}" >&2
#     rm -rf "$outdir"
#     mkdir -p "$outdir"
# done
