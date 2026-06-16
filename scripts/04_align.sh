#!/usr/bin/env bash
# =============================================================================
# 04_align.sh — Two-pass STAR alignment to GRCh38
#
# Downloads the reference genome + Ensembl GTF (if not already present),
# builds a STAR genome index, then performs two-pass alignment for all samples.
#
# Two-pass rationale: the first pass discovers novel splice junctions;
# the second pass uses all junctions (across all samples) to improve
# alignment accuracy — particularly important in disease transcriptomics
# where splicing is often dysregulated.
#
# Memory requirement: ~30 GB RAM for index generation.
# If your machine lacks RAM, use a cloud instance (Google Cloud, AWS, or HPC).
# =============================================================================

set -euo pipefail

THREADS="${THREADS:-8}"
GENOME_DIR="reference/genome"
ANNOTATION_DIR="reference/annotation"
INDEX_DIR="reference/star_index"
TRIMMED_DIR="data/trimmed"
ALIGNED_DIR="data/aligned"
ENSEMBL_RELEASE=109
READ_LENGTH=150           # Adjust to match your data; overhang = READ_LENGTH - 1
OVERHANG=$((READ_LENGTH - 1))

mkdir -p "$GENOME_DIR" "$ANNOTATION_DIR" "$INDEX_DIR" "$ALIGNED_DIR"

# ── Sample list ────────────────────────────────────────────────────────────────
SAMPLES=(
    tumor_1  tumor_2  tumor_3
    tumor_4  tumor_5  tumor_6
    normal_1 normal_2 normal_3
    normal_4 normal_5 normal_6
)

# =============================================================================
# A) Download reference genome and annotation
# =============================================================================
GENOME_FA="${GENOME_DIR}/Homo_sapiens.GRCh38.dna.primary_assembly.fa"
GTF="${ANNOTATION_DIR}/Homo_sapiens.GRCh38.${ENSEMBL_RELEASE}.gtf"

if [[ ! -f "$GENOME_FA" ]]; then
    echo "Downloading GRCh38 primary assembly (Ensembl release ${ENSEMBL_RELEASE})..."
    wget -qP "$GENOME_DIR" \
        "https://ftp.ensembl.org/pub/release-${ENSEMBL_RELEASE}/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
    gunzip "${GENOME_DIR}/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
    echo "  Genome downloaded: $GENOME_FA"
else
    echo "  [skip] Genome already present: $GENOME_FA"
fi

if [[ ! -f "$GTF" ]]; then
    echo "Downloading GTF annotation (Ensembl release ${ENSEMBL_RELEASE})..."
    wget -qP "$ANNOTATION_DIR" \
        "https://ftp.ensembl.org/pub/release-${ENSEMBL_RELEASE}/gtf/homo_sapiens/Homo_sapiens.GRCh38.${ENSEMBL_RELEASE}.gtf.gz"
    gunzip "${ANNOTATION_DIR}/Homo_sapiens.GRCh38.${ENSEMBL_RELEASE}.gtf.gz"
    echo "  GTF downloaded: $GTF"
else
    echo "  [skip] GTF already present: $GTF"
fi

# =============================================================================
# B) Build STAR genome index (skip if already built)
# =============================================================================
if [[ ! -f "${INDEX_DIR}/SA" ]]; then
    echo "Building STAR genome index (this takes ~30 min and ~30 GB RAM)..."
    STAR \
        --runMode genomeGenerate \
        --genomeDir "$INDEX_DIR" \
        --genomeFastaFiles "$GENOME_FA" \
        --sjdbGTFfile "$GTF" \
        --sjdbOverhang "$OVERHANG" \
        --runThreadN "$THREADS"
    echo "  Index built: $INDEX_DIR"
else
    echo "  [skip] STAR index already present: $INDEX_DIR"
fi

# =============================================================================
# C) STAR 2-pass alignment
# =============================================================================

# --- Pass 1: discover splice junctions ---
echo ""
echo "Pass 1 — Discovering splice junctions..."
for SAMPLE in "${SAMPLES[@]}"; do
    PASS1_DIR="${ALIGNED_DIR}/${SAMPLE}_pass1"
    if [[ -f "${PASS1_DIR}/SJ.out.tab" ]]; then
        echo "  [skip] $SAMPLE pass1 already done."
        continue
    fi
    mkdir -p "$PASS1_DIR"
    echo "  Aligning $SAMPLE (pass 1)..."
    STAR \
        --runThreadN "$THREADS" \
        --genomeDir "$INDEX_DIR" \
        --readFilesIn \
            "${TRIMMED_DIR}/${SAMPLE}_R1.fastq.gz" \
            "${TRIMMED_DIR}/${SAMPLE}_R2.fastq.gz" \
        --readFilesCommand zcat \
        --outSAMtype BAM SortedByCoordinate \
        --outSAMattributes NH HI AS NM \
        --outFileNamePrefix "${PASS1_DIR}/" \
        --outSJtype Standard \
        --runMode alignReads
done

# Collect all junction files from pass 1
SJ_FILES=$(ls "${ALIGNED_DIR}"/*_pass1/SJ.out.tab 2>/dev/null | tr '\n' ' ')
echo "  Collected $(echo $SJ_FILES | wc -w) junction files."

# --- Pass 2: re-align with all junctions ---
echo ""
echo "Pass 2 — Aligning with all discovered junctions..."
for SAMPLE in "${SAMPLES[@]}"; do
    PASS2_DIR="${ALIGNED_DIR}/${SAMPLE}"
    BAM="${PASS2_DIR}/Aligned.sortedByCoord.out.bam"

    if [[ -f "${BAM}.bai" ]]; then
        echo "  [skip] $SAMPLE pass2 already done."
        continue
    fi
    mkdir -p "$PASS2_DIR"
    echo "  Aligning $SAMPLE (pass 2)..."
    STAR \
        --runThreadN "$THREADS" \
        --genomeDir "$INDEX_DIR" \
        --readFilesIn \
            "${TRIMMED_DIR}/${SAMPLE}_R1.fastq.gz" \
            "${TRIMMED_DIR}/${SAMPLE}_R2.fastq.gz" \
        --readFilesCommand zcat \
        --sjdbFileChrStartEnd $SJ_FILES \
        --outSAMtype BAM SortedByCoordinate \
        --outSAMattributes NH HI AS NM MD \
        --outFileNamePrefix "${PASS2_DIR}/" \
        --quantMode GeneCounts \
        --outSAMstrandField intronMotif

    # Index the BAM
    samtools index -@ "$THREADS" "$BAM"
    echo "  Done: $BAM"
done

echo ""
echo "Alignment complete. Summary logs in: ${ALIGNED_DIR}/*/Log.final.out"
echo ""
echo "Key metrics to check (per sample):"
echo "  ✓ Uniquely mapped reads  → should be ≥75%"
echo "  ✓ Multi-mapping reads    → typically 5–15%"
echo "  ✓ Unmapped reads         → should be <20%"
echo ""
echo "Quick check:"
grep "Uniquely mapped reads %" "${ALIGNED_DIR}"/*/Log.final.out 2>/dev/null || true
