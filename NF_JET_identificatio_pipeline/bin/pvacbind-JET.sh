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

if ! run_pvacbind; then
    echo "FAILED: ${sample} size ${size} pVACbind run failed" | tee "$status_file" >&2
    exit 0
fi

filtered="${outdir}/MHC_Class_I/${sample}.MHC_I.filtered.tsv"
stab_out="${outdir}/MHC_Class_I/${sample}.MHC_I.filtered.netMHCstab.tsv"

if [[ ! -s "$filtered" ]]; then
    echo "OK: ${sample} size ${size} pVACbind completed; no filtered epitopes, netMHCstab not run" | tee "$status_file" >&2
    exit 0
fi

for attempt in $(seq 1 "$stab_attempts"); do
    echo "netMHCstab attempt ${attempt}/${stab_attempts} for ${sample} size ${size}" >&2
    if pvacbind netmhc_stab "$filtered" "$stab_out" && [[ -s "$stab_out" ]]; then
        echo "OK: ${sample} size ${size} netMHCstab completed on attempt ${attempt}" | tee "$status_file" >&2
        exit 0
    fi
    rm -f "$stab_out"
    echo "WARNING: netMHCstab attempt ${attempt} failed for ${sample} size ${size}" >&2
    if [[ $attempt -lt $stab_attempts ]]; then
        backoff=$(( 120 * attempt ))
        echo "Waiting ${backoff}s before netMHCstab retry for ${sample} size ${size}" >&2
        sleep "$backoff"
    fi
done

echo "PARTIAL: ${sample} size ${size} pVACbind completed; netMHCstab gave up after ${stab_attempts} attempts" | tee "$status_file" >&2
exit 0
