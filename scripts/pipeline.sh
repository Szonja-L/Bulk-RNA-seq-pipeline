#!/usr/bin/env bash
# =============================================================================
# pipeline.sh — Master script: runs the full RNA-seq pipeline end-to-end
#
# Usage:
#   bash scripts/pipeline.sh [OPTIONS]
#
# Options:
#   --skip-download    Skip SRA download (if FASTQs already present)
#   --skip-align       Skip alignment (if BAMs already present)
#   --threads N        Number of CPU threads (default: 8)
#
# Run from the repository root:
#   bash scripts/pipeline.sh
# =============================================================================

set -euo pipefail   # exit on error, undefined variables, pipe failures

# ── Defaults ──────────────────────────────────────────────────────────────────
THREADS=8
SKIP_DOWNLOAD=false
SKIP_ALIGN=false

# ── Parse CLI flags ────────────────────────────────────────────────────────────
while [[ $# -gt 0 ]]; do
    case "$1" in
        --skip-download) SKIP_DOWNLOAD=true; shift ;;
        --skip-align)    SKIP_ALIGN=true;    shift ;;
        --threads)       THREADS="$2";       shift 2 ;;
        *) echo "Unknown option: $1"; exit 1 ;;
    esac
done

export THREADS

# ── Colour logging ─────────────────────────────────────────────────────────────
log()  { echo -e "\033[1;34m[$(date '+%H:%M:%S')] $*\033[0m"; }
warn() { echo -e "\033[1;33m[WARN] $*\033[0m"; }
err()  { echo -e "\033[1;31m[ERR]  $*\033[0m"; exit 1; }

log "======================================================"
log " Bulk RNA-seq Pipeline — GSE183947 (Breast Cancer)"
log " Threads: $THREADS"
log "======================================================"

# ── Step 1: Download ───────────────────────────────────────────────────────────
if [[ "$SKIP_DOWNLOAD" == false ]]; then
    log "Step 1/5 — Downloading FASTQ files from SRA..."
    bash scripts/01_download.sh
else
    warn "Skipping download (--skip-download set)"
fi

# ── Step 2: QC (raw reads) ─────────────────────────────────────────────────────
log "Step 2/5 — Quality control (raw reads)..."
bash scripts/02_qc.sh

# ── Step 3: Adapter trimming ───────────────────────────────────────────────────
log "Step 3/5 — Adapter trimming with fastp..."
bash scripts/03_trim.sh

# ── Step 4: Alignment ─────────────────────────────────────────────────────────
if [[ "$SKIP_ALIGN" == false ]]; then
    log "Step 4/5 — Aligning to GRCh38 with STAR (2-pass)..."
    bash scripts/04_align.sh
else
    warn "Skipping alignment (--skip-align set)"
fi

# ── Step 5: Quantification ────────────────────────────────────────────────────
log "Step 5/5 — Counting reads per gene with featureCounts..."
bash scripts/05_count.sh

log "======================================================"
log " Pipeline complete! Open notebooks/analysis.ipynb"
log " for downstream DEG, pathway, and network analysis."
log "======================================================"
