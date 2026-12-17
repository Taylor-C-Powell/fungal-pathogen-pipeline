#!/usr/bin/env bash
#
# Fetch the Candida auris B8441 (clade I) reference genome from NCBI:
# assembly GCA_002759435.3, the completed seven-chromosome B8441 genome.
# Saves the genome FASTA, plus the GFF annotation when NCBI has one,
# to tests/data/reference/.
#
# Usage: bash scripts/fetch_reference.sh [ASSEMBLY_ACCESSION]

set -euo pipefail

ACC="${1:-GCA_002759435.3}"
OUTDIR="$(cd "$(dirname "$0")/.." && pwd)/tests/data/reference"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
mkdir -p "$OUTDIR"

for tool in curl unzip; do
    command -v "$tool" >/dev/null || { echo "ERROR: ${tool} is required" >&2; exit 1; }
done

url="https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/${ACC}/download?include_annotation_type=GENOME_FASTA&include_annotation_type=GENOME_GFF"
echo "Downloading ${ACC} from NCBI Datasets..."
curl -fsSL --retry 3 -o "${TMP}/genome.zip" "$url"
unzip -q -o "${TMP}/genome.zip" -d "$TMP"

fna=$(find "${TMP}/ncbi_dataset/data/${ACC}" -name '*_genomic.fna' | head -n 1)
if [[ -z "$fna" ]]; then
    echo "ERROR: NCBI returned no genome FASTA for ${ACC}" >&2
    exit 1
fi
cp "$fna" "${OUTDIR}/${ACC}.fna"
n_seqs=$(grep -c '^>' "${OUTDIR}/${ACC}.fna")
echo "Reference: ${OUTDIR}/${ACC}.fna (${n_seqs} sequences)"

gff=$(find "${TMP}/ncbi_dataset/data/${ACC}" -name '*.gff' | head -n 1)
if [[ -n "$gff" ]]; then
    cp "$gff" "${OUTDIR}/${ACC}.gff"
    echo "Annotation: ${OUTDIR}/${ACC}.gff (load it in IGV to search genes such as ERG11)"
else
    echo "NCBI has no GFF annotation for ${ACC}; only the FASTA was saved."
fi
