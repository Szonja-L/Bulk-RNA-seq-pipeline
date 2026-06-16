#!/usr/bin/env bash
# =============================================================================
# 03_trim.sh — Adapter trimming and quality filtering with fastp
#
# Trims paired-end reads, removes adapters, filters low-quality bases,
# and produces per-sample QC reports (JSON + HTML).
#
# After trimming, re-run 02_qc.sh with FASTQ_DIR=data/trimmed to confirm
# the before/after improvement.
# =============================================================================

set -euo pipefail

INDIR="data/raw"
OUTDIR="data/trimmed"
QC_OUTDIR="qc/fastqc"
THREADS="${THREADS:-8}"

mkdir -p "$OUTDIR"

# ── Sample list (must match filenames from 01_download.sh) ────────────────────
SAMPLES=(
    tumor_1  tumor_2  tumor_3
    tumor_4  tumor_5  tumor_6
    normal_1 normal_2 normal_3
    normal_4 normal_5 normal_6
)

# ── fastp parameters ───────────────────────────────────────────────────────────
# --detect_adapter_for_pe   : auto-detect paired-end adapters
# --qualified_quality_phred 20 : discard bases with Q < 20
# --length_required 50      : discard reads shorter than 50 bp post-trimming
# --correction              : overlap-based error correction (paired-end only)

for SAMPLE in "${SAMPLES[@]}"; do
    R1_IN="${INDIR}/${SAMPLE}_R1.fastq.gz"
    R2_IN="${INDIR}/${SAMPLE}_R2.fastq.gz"
    R1_OUT="${OUTDIR}/${SAMPLE}_R1.fastq.gz"
    R2_OUT="${OUTDIR}/${SAMPLE}_R2.fastq.gz"

    if [[ ! -f "$R1_IN" || ! -f "$R2_IN" ]]; then
        echo "  [skip] Missing raw files for $SAMPLE — skipping."
        continue
    fi

    if [[ -f "$R1_OUT" && -f "$R2_OUT" ]]; then
        echo "  [skip] $SAMPLE already trimmed."
        continue
    fi

    echo "  Trimming $SAMPLE ..."
    fastp \
        --in1  "$R1_IN"  \
        --in2  "$R2_IN"  \
        --out1 "$R1_OUT" \
        --out2 "$R2_OUT" \
        --json "${QC_OUTDIR}/${SAMPLE}_fastp.json" \
        --html "${QC_OUTDIR}/${SAMPLE}_fastp.html" \
        --thread "$THREADS" \
        --detect_adapter_for_pe \
        --qualified_quality_phred 20 \
        --length_required 50 \
        --correction \
        --disable_length_filtering_after_correction \
        2>&1 | grep -E "(reads passed|total reads|error correction)" || true

    echo "  Done: $R1_OUT, $R2_OUT"
done

echo ""
echo "Trimming complete. Trimmed FASTQs in: $OUTDIR"
echo "Re-run QC on trimmed reads:"
echo "  FASTQ_DIR=data/trimmed bash scripts/02_qc.sh"
