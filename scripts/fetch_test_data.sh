#!/usr/bin/env bash
#
# Fetch a small paired-end test set: the first N read pairs of one public
# Candida auris Illumina run (default SRR30838323, NextSeq 2000) from ENA.
# Only the start of each file is streamed, so this downloads a few MB,
# not the whole run.
#
# Usage: bash scripts/fetch_test_data.sh [RUN_ACCESSION] [N_PAIRS]

set -euo pipefail

RUN="${1:-SRR30838323}"
N_PAIRS="${2:-25000}"
OUTDIR="$(cd "$(dirname "$0")/.." && pwd)/tests/data"
mkdir -p "$OUTDIR"

echo "Looking up FASTQ files for ${RUN} on ENA..."
report=$(curl -fsSL "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${RUN}&result=read_run&fields=fastq_ftp&format=tsv")
ftp_field=$(printf '%s\n' "$report" | awk -F'\t' 'NR==1 { for (i=1; i<=NF; i++) if ($i=="fastq_ftp") c=i } NR==2 { print $c }')

r1_url=$(printf '%s\n' "$ftp_field" | tr ';' '\n' | grep '_1\.fastq\.gz$' || true)
r2_url=$(printf '%s\n' "$ftp_field" | tr ';' '\n' | grep '_2\.fastq\.gz$' || true)
if [[ -z "$r1_url" || -z "$r2_url" ]]; then
    echo "ERROR: ${RUN} does not have paired FASTQ files on ENA (got: ${ftp_field:-nothing})" >&2
    exit 1
fi

n_lines=$(( N_PAIRS * 4 ))
for pair in "1 $r1_url" "2 $r2_url"; do
    read -r mate url <<< "$pair"
    out="${OUTDIR}/${RUN}_${mate}.fastq.gz"
    echo "Streaming the first ${N_PAIRS} reads of mate ${mate} -> ${out}"
    # head closes the pipe early on purpose, so ignore curl/gzip SIGPIPE here
    # ENA serves run files over plain HTTP and FTP, not HTTPS. gzip checks
    # each file's integrity, so a broken download still fails below.
    set +o pipefail
    for proto in http ftp; do
        curl -fsL --retry 3 "${proto}://${url}" | gzip -dc 2>/dev/null | head -n "$n_lines" | gzip > "$out"
        if (( $(gzip -dc "$out" | wc -l) == n_lines )); then break; fi
        echo "  ${proto} download failed, trying the next way..." >&2
    done
    set -o pipefail
    got=$(gzip -dc "$out" | wc -l)
    if (( got != n_lines )); then
        echo "ERROR: expected ${n_lines} lines in ${out}, got ${got}" >&2
        exit 1
    fi
done

# Mates must stay in step: compare the first read name of each file.
# head stops reading early on purpose, so ignore gzip's broken pipe here.
set +o pipefail
id1=$(gzip -dc "${OUTDIR}/${RUN}_1.fastq.gz" 2>/dev/null | head -n 1 | awk '{print $1}' | sed 's#/1$##')
id2=$(gzip -dc "${OUTDIR}/${RUN}_2.fastq.gz" 2>/dev/null | head -n 1 | awk '{print $1}' | sed 's#/2$##')
set -o pipefail
if [[ "$id1" != "$id2" ]]; then
    echo "ERROR: read names differ between mates (${id1} vs ${id2})" >&2
    exit 1
fi

echo "Done. Test reads are in ${OUTDIR}"
