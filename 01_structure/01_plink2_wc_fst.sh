#!/usr/bin/env bash
# ============================================================
# Pairwise FST matrix calculation using PLINK2
#
# Usage:
#   bash fst_matrix.sh <input.vcf[.gz]> <POP.group> <wc|wc84|hudson> [output_prefix]
#
# Examples:
#   bash fst_matrix.sh chicken.vcf.gz POP.group wc
#   bash fst_matrix.sh chicken.vcf.gz POP.group wc Chicken_WC84
#   THREADS=32 bash fst_matrix.sh chicken.vcf.gz POP.group wc results/Chicken_WC84
#
# POP.group format:
#   SampleID POP       (2 columns)
#   FID IID POP        (3 columns)
#
# VCF SampleID must match SampleID/IID in POP.group.
#
# Output:
#   <prefix>.fst.summary
#   <prefix>.fst.matrix.tsv
#   <prefix>.log
#
# Dependencies:
#   plink2, awk, sort
# ============================================================

set -euo pipefail

# ------------------------------------------------------------
# 1. Check arguments
# ------------------------------------------------------------
if (( $# < 3 || $# > 4 )); then
    echo "Usage: bash $0 <input.vcf[.gz]> <POP.group> <wc|wc84|hudson> [output_prefix]" >&2
    exit 1
fi

VCF=$1
GROUP=$2
METHOD=${3,,}

case "$METHOD" in
    wc|wc84)
        METHOD=wc
        COL=WC_FST
        ;;
    hudson)
        METHOD=hudson
        COL=HUDSON_FST
        ;;
    *)
        echo "Error: method must be wc (or wc84) or hudson" >&2
        exit 1
        ;;
esac

# ------------------------------------------------------------
# 2. Check input files and dependencies
# ------------------------------------------------------------
[[ -s "$VCF" ]] || {
    echo "Error: VCF not found or empty: $VCF" >&2
    exit 1
}

[[ -s "$GROUP" ]] || {
    echo "Error: group not found or empty: $GROUP" >&2
    exit 1
}

command -v plink2 >/dev/null || {
    echo "Error: plink2 not found in PATH" >&2
    exit 1
}

# ------------------------------------------------------------
# 3. Threads and output prefix
# ------------------------------------------------------------
THREADS=${THREADS:-16}

# Priority:
#   $4 > OUT_PREFIX > automatic filename
if (( $# == 4 )); then

    [[ -n "$4" ]] || {
        echo "Error: output_prefix cannot be empty" >&2
        exit 1
    }

    PREFIX=$4

elif [[ -n "${OUT_PREFIX:-}" ]]; then

    PREFIX=$OUT_PREFIX

else

    PREFIX=$(basename -- "$VCF")
    PREFIX=${PREFIX%.gz}
    PREFIX=${PREFIX%.vcf}
    PREFIX=${PREFIX%.bcf}
    PREFIX="${PREFIX}.${METHOD}"

fi

# Create output directory
mkdir -p -- "$(dirname -- "$PREFIX")"

echo "========================================"
echo " Pairwise FST Calculation"
echo "========================================"
echo "VCF       : $VCF"
echo "POP.group : $GROUP"
echo "Method    : $METHOD"
echo "Threads   : $THREADS"
echo "Prefix    : $PREFIX"
echo "========================================"

# ------------------------------------------------------------
# 4. Prepare population assignment file
# ------------------------------------------------------------
TMP=$(mktemp)
POPS=$(mktemp)

trap 'rm -f "$TMP" "$POPS"' EXIT

# All VCF sample IDs are imported as FID=0, IID=SampleID.
# If GROUP is FID IID POP, the original FID is discarded.

awk '
BEGIN {
    OFS="\t"
}

/^[[:space:]]*($|#)/ {
    next
}

tolower($1)=="sample" ||
tolower($1)=="sampleid" ||
tolower($1)=="iid" ||
tolower($1)=="fid" {
    next
}

NF==2 {
    iid=$1
    pop=$2
}

NF==3 {
    iid=$2
    pop=$3
}

NF!=2 && NF!=3 {
    print "Invalid POP.group line " NR > "/dev/stderr"
    exit 1
}

{
    if (seen[iid]++) {
        print "Duplicate sample ID: " iid > "/dev/stderr"
        exit 1
    }

    if (pop=="NA" || pop==".") {
        print "Missing POP: " iid > "/dev/stderr"
        exit 1
    }

    print 0, iid, pop
    n++
}

END {
    if (n==0) {
        print "POP.group has no valid samples" > "/dev/stderr"
        exit 1
    }
}
' "$GROUP" > "$TMP"

# ------------------------------------------------------------
# 5. Calculate pairwise FST using PLINK2
# ------------------------------------------------------------
echo "[INFO] Running PLINK2 FST calculation..."

plink2 \
    --vcf "$VCF" \
    --const-fid 0 \
    --chr-set 39 \
    --allow-extra-chr \
    --snps-only just-acgt \
    --max-alleles 2 \
    --within "$TMP" BREED \
    --fst BREED "method=$METHOD" \
    --threads "$THREADS" \
    --out "$PREFIX"

# ------------------------------------------------------------
# 6. Check output
# ------------------------------------------------------------
SUMMARY="${PREFIX}.fst.summary"
MATRIX="${PREFIX}.fst.matrix.tsv"

[[ -s "$SUMMARY" ]] || {
    echo "Error: no FST summary was generated" >&2
    exit 1
}

# Collect population names
awk '
NR>1 {
    print $1
    print $2
}
' "$SUMMARY" | LC_ALL=C sort -u > "$POPS"

[[ -s "$POPS" ]] || {
    echo "Error: no population pairs in summary" >&2
    exit 1
}

# ------------------------------------------------------------
# 7. Convert pairwise summary to symmetric matrix
# ------------------------------------------------------------
echo "[INFO] Generating symmetric FST matrix..."

awk -v target="$COL" '
BEGIN {
    FS="[ \t]+"
    OFS="\t"
}

NR==FNR {
    pop[++n]=$1
    next
}

FNR==1 {
    for (i=1; i<=NF; i++) {

        k=$i
        sub(/^#/, "", k)

        if (k=="POP1") c1=i
        if (k=="POP2") c2=i
        if (k==target) cf=i
    }

    if (!c1 || !c2 || !cf) {
        print "Missing FST columns in summary" > "/dev/stderr"
        exit 2
    }

    next
}

{
    fst[$c1 SUBSEP $c2]=$cf
    fst[$c2 SUBSEP $c1]=$cf
}

END {
    if (!c1 || !c2 || !cf) exit 2

    printf "POP"

    for (i=1; i<=n; i++) {
        printf OFS "%s", pop[i]
    }

    printf "\n"

    for (i=1; i<=n; i++) {

        printf "%s", pop[i]

        for (j=1; j<=n; j++) {

            if (i==j) {
                val="0"
            }
            else if ((pop[i] SUBSEP pop[j]) in fst) {
                val=fst[pop[i] SUBSEP pop[j]]
            }
            else {
                val="NA"
            }

            printf OFS "%s", val
        }

        printf "\n"
    }
}
' "$POPS" "$SUMMARY" > "$MATRIX"

# ------------------------------------------------------------
# 8. Summary
# ------------------------------------------------------------
NPOP=$(wc -l < "$POPS")
NPAIR=$(awk 'END {print NR-1}' "$SUMMARY")

echo ""
echo "========================================"
echo " Finished"
echo "========================================"
echo "Method          : $METHOD"
echo "Populations     : $NPOP"
echo "Population pairs: $NPAIR"
echo ""
echo "Pairwise summary: $SUMMARY"
echo "Symmetric matrix: $MATRIX"
echo "PLINK log       : ${PREFIX}.log"
echo "========================================"
