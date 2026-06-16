#!/usr/bin/env bash
# =============================================================================
# 05_count.sh — Gene-level read quantification with featureCounts (Subread)
#
# Counts the number of paired-end read fragments overlapping each gene's
# exons in the Ensembl annotation. Produces a single count matrix across
# all samples — the input for pyDESeq2.
#
# Key flags:
#   -p              : paired-end mode (count fragments, not reads)
#   --countReadPairs: count fragment pairs (equivalent to -p in newer Subread)
#   -B              : require both reads to be mapped
#   -C              : do not count chimeric/discordant fragments
#   -s 0            : unstranded (adjust to 1 or 2 if stranded library)
# =============================================================================

set -euo pipefail

THREADS="${THREADS:-8}"
ANNOTATION_DIR="reference/annotation"
ALIGNED_DIR="data/aligned"
COUNTS_DIR="data/counts"
ENSEMBL_RELEASE=109
GTF="${ANNOTATION_DIR}/Homo_sapiens.GRCh38.${ENSEMBL_RELEASE}.gtf"

mkdir -p "$COUNTS_DIR"

# ── Collect BAM files ──────────────────────────────────────────────────────────
BAM_FILES=$(ls "${ALIGNED_DIR}"/*/Aligned.sortedByCoord.out.bam 2>/dev/null | tr '\n' ' ')
N_BAMS=$(echo "$BAM_FILES" | wc -w)

if [[ "$N_BAMS" -eq 0 ]]; then
    echo "ERROR: No BAM files found in ${ALIGNED_DIR}/*/Aligned.sortedByCoord.out.bam"
    echo "       Run 04_align.sh first."
    exit 1
fi

echo "Found $N_BAMS BAM files. Running featureCounts..."

# ── featureCounts ──────────────────────────────────────────────────────────────
featureCounts \
    -T "$THREADS" \
    -p \
    --countReadPairs \
    -B \
    -C \
    -s 0 \
    -a "$GTF" \
    -o "${COUNTS_DIR}/raw_counts.txt" \
    $BAM_FILES

echo ""
echo "Count matrix written to: ${COUNTS_DIR}/raw_counts.txt"
echo "Summary statistics:      ${COUNTS_DIR}/raw_counts.txt.summary"
echo ""
echo "Assignment summary:"
cat "${COUNTS_DIR}/raw_counts.txt.summary"

# =============================================================================
# Python post-processing: clean and save count matrix as CSV
# =============================================================================
echo ""
echo "Cleaning count matrix..."
python3 - <<'PYEOF'
import pandas as pd
import re

counts_raw = pd.read_csv(
    "data/counts/raw_counts.txt",
    sep="\t", comment="#", index_col=0
)

# Columns 1–5 are Chr, Start, End, Strand, Length — drop them
count_matrix = counts_raw.iloc[:, 5:].copy()

# Clean column names: extract sample name from BAM path
# e.g. "data/aligned/tumor_1/Aligned.sortedByCoord.out.bam" → "tumor_1"
count_matrix.columns = [
    re.search(r"aligned/(.+?)/Aligned", col).group(1)
    if re.search(r"aligned/(.+?)/Aligned", col)
    else col
    for col in count_matrix.columns
]

# Remove genes with zero counts across all samples
before = len(count_matrix)
count_matrix = count_matrix[count_matrix.sum(axis=1) > 0]
after = len(count_matrix)

count_matrix.to_csv("data/counts/count_matrix.csv")

print(f"Genes removed (all-zero): {before - after:,}")
print(f"Genes retained:           {after:,}")
print(f"Samples:                  {count_matrix.shape[1]}")
print(f"Saved: data/counts/count_matrix.csv")
print(f"\nFirst few rows:")
print(count_matrix.head())
PYEOF

echo ""
echo "Done! Proceed to notebooks/analysis.ipynb for DEG analysis."
