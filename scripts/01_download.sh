#!/usr/bin/env bash
# =============================================================================
# 01_download.sh — Download FASTQ files from NCBI SRA for GSE183947
#
# Dataset: GSE183947 — Breast cancer tumour vs adjacent normal tissue
# Platform: Illumina HiSeq (paired-end, 150 bp)
#
# SRA accessions below correspond to a balanced subset:
#   Tumour:  SRR15439006, SRR15439007, SRR15439008,
#            SRR15439009, SRR15439010, SRR15439011
#   Normal:  SRR15439000, SRR15439001, SRR15439002,
#            SRR15439003, SRR15439004, SRR15439005
#
# NOTE: Verify these accession numbers against the GEO page before running:
#   https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183947
# =============================================================================

set -euo pipefail

OUTDIR="data/raw"
THREADS="${THREADS:-8}"

mkdir -p "$OUTDIR"

# ── Sample accessions ──────────────────────────────────────────────────────────
declare -A SAMPLES=(
    # Tumour samples
    [SRR15439006]="tumor_1"
    [SRR15439007]="tumor_2"
    [SRR15439008]="tumor_3"
    [SRR15439009]="tumor_4"
    [SRR15439010]="tumor_5"
    [SRR15439011]="tumor_6"
    # Adjacent normal samples
    [SRR15439000]="normal_1"
    [SRR15439001]="normal_2"
    [SRR15439002]="normal_3"
    [SRR15439003]="normal_4"
    [SRR15439004]="normal_5"
    [SRR15439005]="normal_6"
)

# ── Download and rename ────────────────────────────────────────────────────────
for ACC in "${!SAMPLES[@]}"; do
    LABEL="${SAMPLES[$ACC]}"
    OUT_R1="${OUTDIR}/${LABEL}_R1.fastq.gz"
    OUT_R2="${OUTDIR}/${LABEL}_R2.fastq.gz"

    if [[ -f "$OUT_R1" && -f "$OUT_R2" ]]; then
        echo "  [skip] $LABEL already downloaded."
        continue
    fi

    echo "  Downloading $ACC → $LABEL ..."
    fasterq-dump "$ACC" \
        --outdir "$OUTDIR" \
        --threads "$THREADS" \
        --split-files \
        --progress

    # fasterq-dump produces ACC_1.fastq / ACC_2.fastq — rename to sample names
    gzip -f "${OUTDIR}/${ACC}_1.fastq"
    gzip -f "${OUTDIR}/${ACC}_2.fastq"
    mv "${OUTDIR}/${ACC}_1.fastq.gz" "$OUT_R1"
    mv "${OUTDIR}/${ACC}_2.fastq.gz" "$OUT_R2"

    echo "  Done: $OUT_R1, $OUT_R2"
done

echo ""
echo "All downloads complete. Files in: $OUTDIR"
ls -lh "$OUTDIR"
