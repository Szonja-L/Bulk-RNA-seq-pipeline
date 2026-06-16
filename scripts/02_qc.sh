#!/usr/bin/env bash
# =============================================================================
# 02_qc.sh — Quality control with FastQC and MultiQC
#
# Runs FastQC on all FASTQ files (raw or trimmed) and aggregates results
# into a single MultiQC report.
#
# Usage:
#   bash scripts/02_qc.sh               # QC on raw reads (default)
#   FASTQ_DIR=data/trimmed bash scripts/02_qc.sh   # QC on trimmed reads
# =============================================================================

set -euo pipefail

FASTQ_DIR="${FASTQ_DIR:-data/raw}"
QC_OUTDIR="qc/fastqc"
MULTIQC_OUTDIR="qc"
THREADS="${THREADS:-8}"

mkdir -p "$QC_OUTDIR"

# ── Count input files ──────────────────────────────────────────────────────────
N_FILES=$(find "$FASTQ_DIR" -name "*.fastq.gz" | wc -l)
echo "Found $N_FILES FASTQ files in $FASTQ_DIR"

if [[ "$N_FILES" -eq 0 ]]; then
    echo "ERROR: No *.fastq.gz files found in $FASTQ_DIR"
    echo "       Run 01_download.sh first, or check FASTQ_DIR."
    exit 1
fi

# ── FastQC ─────────────────────────────────────────────────────────────────────
echo "Running FastQC on $N_FILES files (threads: $THREADS)..."
fastqc \
    "$FASTQ_DIR"/*.fastq.gz \
    --outdir "$QC_OUTDIR" \
    --threads "$THREADS" \
    --quiet

echo "FastQC complete. Reports in: $QC_OUTDIR"

# ── MultiQC ───────────────────────────────────────────────────────────────────
echo "Aggregating reports with MultiQC..."
multiqc \
    "$QC_OUTDIR" \
    --outdir "$MULTIQC_OUTDIR" \
    --filename multiqc_report \
    --quiet

echo ""
echo "MultiQC report: $MULTIQC_OUTDIR/multiqc_report.html"
echo ""
echo "Key things to check in the report:"
echo "  ✓ Per-base sequence quality  → should be green / >Q30 across all positions"
echo "  ✓ Adapter content            → flag any samples >5% adapter for trimming"
echo "  ✓ GC content distribution    → should peak ~50% for human"
echo "  ✓ Sequence duplication       → >40% warrants a methods note"
echo "  ✓ Read length consistency    → all samples should match"
