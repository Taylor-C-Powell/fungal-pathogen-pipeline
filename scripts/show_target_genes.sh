#!/usr/bin/env bash
#
# Print where the antifungal target genes sit in a reference annotation, so the
# locus tags in --resistance_targets can be checked against the GFF in hand.
# The NCBI annotation of C. auris B8441 does not use the names ERG11 and FKS1,
# which is why the pipeline looks them up by locus tag.
#
# Usage: bash scripts/show_target_genes.sh [GFF] [LOCUS_TAG ...]
#   defaults: tests/data/reference/GCA_002759435.3.gff B9J08_001448 B9J08_000964

set -euo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
GFF="${1:-${REPO}/tests/data/reference/GCA_002759435.3.gff}"
shift || true
TAGS=("${@:-B9J08_001448 B9J08_000964}")
read -r -a TAGS <<< "${TAGS[*]}"

[[ -f "$GFF" ]] || { echo "ERROR: no GFF at ${GFF}. Run scripts/fetch_reference.sh first." >&2; exit 1; }

for tag in "${TAGS[@]}"; do
    echo "== ${tag}"
    if ! grep -q "locus_tag=${tag}" "$GFF"; then
        echo "  not in this annotation"
        continue
    fi
    awk -F'\t' -v tag="$tag" '
        $0 !~ /^#/ && $9 ~ ("locus_tag=" tag "(;|$)") && ($3 == "gene" || $3 == "CDS") {
            product = ""; table = ""
            if (match($9, /product=[^;]*/))       product = substr($9, RSTART + 8, RLENGTH - 8)
            if (match($9, /transl_table=[^;]*/))  table   = substr($9, RSTART + 13, RLENGTH - 13)
            printf "  %-4s %s:%s-%s (%s strand)", $3, $1, $4, $5, $7
            if (product) printf "  product: %s", product
            if (table)   printf "  transl_table: %s", table
            printf "\n"
        }' "$GFF"
done

echo
echo "Pass what you see here to --resistance_targets as NAME=LOCUS_TAG, comma separated."
