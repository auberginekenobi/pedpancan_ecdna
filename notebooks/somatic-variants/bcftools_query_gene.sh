#!/bin/bash
set -euo pipefail

# Usage:
#   ./bcftools_query_gene.sh -g GENE[,GENE2,...] [-o out.tsv] [-j jobs] [-f] [-s] [dir ...]
#
# Tabulates the locations of variants annotated by VEP to the given gene symbol(s) across
# every *.vcf.gz in the given directories (default: the CBTN and SJ somatic VCF directories).
#
# Output columns: gene CHROM POS ID REF ALT [file]
# One row per occurrence: a variant found in k VCFs appears k times (once per VCF and gene).
# By default no sample information is kept; -s adds the VCF file name. Rows are sorted by
# gene, CHROM and POS (then file).
# All records are considered; FILTER and QUAL are not checked.
#
# Options:
#   -g  gene symbol(s), comma-separated, as they appear in VEP's SYMBOL field (required)
#   -o  output TSV (default: <genes>_variants.tsv)
#   -j  number of files to read in parallel (default: 8)
#   -f  also count flanking annotations (upstream/downstream_gene_variant, up to 5 kb
#       outside the gene); dropped by default
#   -s  add a last column, file: the VCF file name without .vcf.gz (map to biosample IDs
#       with read_manifest() in somatic_snv_functions.py)
#
# Files that cannot be read are skipped with a warning.
# Requires bcftools with the split-vep plugin (e.g. conda env py-variants).

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
DEFAULT_DIRS=("$SCRIPT_DIR/../../data/variants/cbtn_somatic" "$SCRIPT_DIR/../../data/variants/sj_somatic")

# This is where the plugin will be in a conda environment.
export BCFTOOLS_PLUGINS="${BCFTOOLS_PLUGINS:-${CONDA_PREFIX:-}/libexec/bcftools}"

usage() { echo "Usage: $0 -g GENE[,GENE2,...] [-o out.tsv] [-j jobs] [-f] [-s] [dir ...]"; }

GENES=""
OUT=""
JOBS=8
FLANKING=0
WITH_FILE=0
while getopts "g:o:j:fsh" opt; do
    case $opt in
        g) GENES="$OPTARG" ;;
        o) OUT="$OPTARG" ;;
        j) JOBS="$OPTARG" ;;
        f) FLANKING=1 ;;
        s) WITH_FILE=1 ;;
        h) usage; exit 0 ;;
        *) usage; exit 1 ;;
    esac
done
shift $((OPTIND - 1))

if [[ -z "$GENES" ]]; then
    echo "Error: must specify -g GENE"
    usage
    exit 1
fi
OUT="${OUT:-${GENES//,/_}_variants.tsv}"
if [[ $# -gt 0 ]]; then DIRS=("$@"); else DIRS=("${DEFAULT_DIRS[@]}"); fi

# split-vep filter: any of the gene symbols, optionally excluding flanking annotations
IFS=',' read -r -a GENE_LIST <<< "$GENES"
EXPR=""
for g in "${GENE_LIST[@]}"; do
    EXPR+="${EXPR:+ || }SYMBOL=\"$g\""
done
EXPR="($EXPR)"
if [[ $FLANKING -eq 0 ]]; then
    EXPR+=' && Consequence!~"stream_gene_variant"'
fi
FMT='%SYMBOL\t%CHROM\t%POS\t%ID\t%REF\t%ALT\n'

N_FILES=$(find "${DIRS[@]}" -name '*.vcf.gz' | wc -l | tr -d ' ')
if [[ "$N_FILES" -eq 0 ]]; then
    echo "Error: no .vcf.gz files found in: ${DIRS[*]}"
    exit 1
fi

TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

query_one() {
    # Write one file's matching (gene, variant) pairs to a temp file, or mark it failed.
    # split-vep -d prints one line per matching transcript; sort -u keeps one per gene and variant.
    # With -s, the file name (without .vcf.gz) is appended as a last column.
    set -o pipefail
    local f=$1 tmp
    tmp=$(mktemp "$TMP/q.XXXXXX")
    if ! bcftools +split-vep "$f" -d -i "$EXPR" -f "$FMT" 2> "$tmp.err" | sort -u |
        awk -v file="$(basename "$f" .vcf.gz)" -v with_file="$WITH_FILE" \
            'BEGIN { OFS = "\t" } { print with_file ? $0 OFS file : $0 }' > "$tmp.tsv"; then
        echo "WARNING: could not read $f: $(head -n 1 "$tmp.err")" >&2
        rm -f "$tmp.tsv"
        touch "$tmp.failed"
    fi
    rm -f "$tmp" "$tmp.err"
}
export -f query_one
export EXPR FMT TMP WITH_FILE

echo "Querying $N_FILES VCFs for $GENES ..."
echo "Filter: $EXPR"

find "${DIRS[@]}" -name '*.vcf.gz' -print0 | xargs -0 -P "$JOBS" -n 1 bash -c 'query_one "$1"' _

N_FAILED=$(find "$TMP" -name '*.failed' | wc -l | tr -d ' ')
{
    printf 'gene\tCHROM\tPOS\tID\tREF\tALT'
    [[ $WITH_FILE -eq 1 ]] && printf '\tfile'
    printf '\n'
    find "$TMP" -name '*.tsv' -print0 | xargs -0 cat |
        sort -t "$(printf '\t')" -k1,1 -k2,2 -k3,3n -k4,4 -k5,5 -k6,6 -k7,7
} > "$OUT"

N_ROWS=$(($(wc -l < "$OUT") - 1))
N_UNIQUE=$(tail -n +2 "$OUT" | cut -f1-6 | sort -u | wc -l | tr -d ' ')
echo "Done. $N_ROWS rows ($N_UNIQUE distinct gene-variant pairs) written to: $OUT"
if [[ "$N_FAILED" -gt 0 ]]; then
    echo "WARNING: $N_FAILED of $N_FILES files could not be read (see warnings above)."
fi
