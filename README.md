# Bulk RNA-seq Pipeline: Breast Cancer Transcriptome Analysis

A fully reproducible bulk RNA-seq pipeline analysing differential gene expression between breast cancer tumour tissue and adjacent normal tissue (GSE183947). This project complements a parallel [Affymetrix microarray DGE analysis](../breast_cancer_dge) on the same biological comparison, enabling cross-platform validation.

---

## Overview

| Item | Detail |
|------|--------|
| **Dataset** | [GSE183947](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183947) |
| **Organism** | *Homo sapiens* |
| **Platform** | Illumina HiSeq 2000 (paired-end 150 bp) |
| **Comparison** | Breast cancer tumour vs adjacent normal tissue |
| **Groups** | 6 tumour samples, 6 adjacent normal samples |
| **Reference genome** | GRCh38 (Ensembl release 109) |

---

## Biological Question

Which genes and pathways are consistently dysregulated in breast cancer tumour tissue relative to matched adjacent normal tissue? And how do RNA-seq findings compare to results from a parallel Affymetrix microarray study on the same biology?

**Hypothesis:** Tumour tissue upregulates proliferation (*MKI67*, *TOP2A*), oncogenic RTK signalling (*ERBB2*), and EMT (*TWIST1*, *VIM*); downregulates tumour suppressors (*BRCA1*, *TP53*) and epithelial markers (*CDH1*, *ESR1*).

---

## Pipeline

```
FASTQ (SRA)
    │
    ▼
FastQC / MultiQC           Quality control (raw reads)
    │
    ▼
fastp                      Adapter trimming, quality filtering
    │
    ▼
FastQC / MultiQC           Quality control (trimmed reads)
    │
    ▼
STAR (2-pass)              Alignment to GRCh38
    │
    ▼
featureCounts              Gene-level read quantification
    │
    ▼
pyDESeq2                   Normalisation & differential expression
    │
    ├── GSEA (gseapy)      Pathway enrichment (Hallmark + KEGG)
    │
    └── STRING API         Protein–protein interaction network (NetworkX)
```

---

## Repository Structure

```
bulk_rnaseq_pipeline/
├── data/
│   ├── raw/              # FASTQ files [gitignored — large]
│   ├── trimmed/          # fastp output [gitignored]
│   ├── aligned/          # BAM files [gitignored]
│   └── counts/           # count_matrix.csv [committed]
├── reference/
│   ├── genome/           # GRCh38 FASTA [gitignored]
│   ├── annotation/       # Ensembl 109 GTF [committed if < 100 MB]
│   └── star_index/       # STAR index [gitignored]
├── qc/
│   ├── fastqc/           # per-sample FastQC reports
│   └── multiqc_report.html
├── results/
│   ├── deseq2/           # DEG results CSVs
│   ├── gsea/             # GSEA enrichment output
│   └── network/          # STRING edge lists
├── figures/              # all publication-quality PNG + SVG
├── notebooks/
│   └── analysis.ipynb    # full narrative analysis
├── scripts/
│   ├── 01_download.sh    # SRA download
│   ├── 02_qc.sh          # FastQC + MultiQC
│   ├── 03_trim.sh        # fastp trimming
│   ├── 04_align.sh       # STAR 2-pass alignment
│   ├── 05_count.sh       # featureCounts quantification
│   └── pipeline.sh       # master script (runs all steps)
├── environment.yml
└── README.md
```

---

## Requirements and Installation

**Conda (recommended):**
```bash
conda env create -f environment.yml
conda activate rnaseq_pipeline
```

**Manual install (pip only):**
```bash
pip install pydeseq2 gseapy networkx matplotlib seaborn pandas numpy scipy adjusttext requests
```

> **Note:** The upstream tools (STAR, fastp, FastQC, samtools, featureCounts) require Bioconda and cannot be installed via pip. Use the conda environment or install them separately.

**System requirements:**
- RAM: ≥32 GB recommended (STAR index generation requires ~30 GB)
- Storage: ~50 GB for raw data + reference genome + aligned files
- If RAM-limited, use Google Colab, AWS, or your institution's HPC for the alignment step

---

## How to Run

### Option 1 — Full pipeline (from raw FASTQ)

```bash
# 1. Clone and set up environment
git clone https://github.com/<your-username>/bulk_rnaseq_pipeline.git
cd bulk_rnaseq_pipeline
conda env create -f environment.yml
conda activate rnaseq_pipeline

# 2. Run the complete pipeline
bash scripts/pipeline.sh

# 3. Open the analysis notebook
jupyter notebook notebooks/analysis.ipynb
```

### Option 2 — Start from the count matrix (skip alignment)

If you have the count matrix already (e.g., downloaded from the repo):

```bash
jupyter notebook notebooks/analysis.ipynb
# Run from Section 3 onward
```

### Option 3 — Individual steps

```bash
bash scripts/01_download.sh     # Download FASTQs from SRA
bash scripts/02_qc.sh           # Quality control
bash scripts/03_trim.sh         # Adapter trimming
FASTQ_DIR=data/trimmed bash scripts/02_qc.sh  # QC on trimmed reads
bash scripts/04_align.sh        # STAR alignment (downloads genome if needed)
bash scripts/05_count.sh        # featureCounts quantification
```

---

## Key Findings

> *Results populated after running the pipeline. Expected findings based on breast cancer literature:*

- **N genes differentially expressed** (padj < 0.05, |log₂FC| > 1)
- **Top upregulated in tumour:** MKI67, TOP2A, ERBB2, TWIST1, MYC
- **Top downregulated in tumour:** CDH1, ESR1, BRCA1
- **Key enriched pathways (GSEA):** E2F Targets, G2M Checkpoint, Myc Targets V1, Epithelial Mesenchymal Transition
- **Hub gene (STRING network):** ERBB2 (target of trastuzumab / pertuzumab)
- **Cross-platform concordance** with Affymetrix microarray project (GSE7904): see Section 8 of the notebook

---

## Output Files

| File | Description |
|------|-------------|
| `data/counts/count_matrix.csv` | Raw count matrix (genes × samples) |
| `results/deseq2/deg_results.csv` | Full DEG table with log₂FC, p-value, padj |
| `results/deseq2/analysis_summary.csv` | Pipeline summary statistics |
| `results/gsea/significant_pathways.csv` | GSEA results (FDR < 0.25) |
| `results/network/ppi_network.edgelist` | STRING PPI edge list (Cytoscape-compatible) |
| `figures/fig1_pca.png` | PCA of normalised expression |
| `figures/fig2_correlation_heatmap.png` | Sample-sample correlation |
| `figures/fig3_volcano.png` | Volcano plot |
| `figures/fig4_deg_heatmap.png` | Top 50 DEG heatmap |
| `figures/fig5_gsea_dotplot.png` | GSEA pathway dot plot |
| `figures/fig6_ppi_network.png` | STRING PPI network |
| `figures/fig7_gene_boxplots.png` | Key gene expression boxplots |
| `figures/fig8_venn_overlap.png` | Cross-platform DEG Venn diagram |

---

## Figures

| PCA | Volcano | Heatmap |
|-----|---------|---------|
| ![PCA](figures/fig1_pca.png) | ![Volcano](figures/fig3_volcano.png) | ![Heatmap](figures/fig4_deg_heatmap.png) |

| GSEA | PPI Network | Boxplots |
|------|-------------|---------|
| ![GSEA](figures/fig5_gsea_dotplot.png) | ![Network](figures/fig6_ppi_network.png) | ![Boxplots](figures/fig7_gene_boxplots.png) |

---

## Methods

**Alignment:** Paired-end reads were aligned to the human reference genome (GRCh38, Ensembl release 109) using STAR (v2.7.10, two-pass mode). Two-pass alignment was used to improve detection of novel splice junctions, which are particularly relevant in disease transcriptomics. BAMs were sorted and indexed with samtools (v1.17).

**Quantification:** Gene-level read counts were generated using featureCounts (Subread v2.0). Paired-end fragment counting was used (`-p -B -C`), requiring both reads to be mapped and excluding chimeric fragments.

**Differential expression:** Raw counts were analysed using pyDESeq2 (v0.4+), which implements the same negative binomial model and size-factor normalisation as the R DESeq2 package (Love et al., *Genome Biology*, 2014). Genes with adjusted p-value < 0.05 and |log₂ fold change| > 1 were considered differentially expressed.

**Pathway analysis:** Gene set enrichment analysis was performed using GSEApy (v1.1) in preranked mode, with genes ranked by signed −log₁₀(p-value). Hallmark (MSigDB) and KEGG 2021 gene sets were tested. Pathways with FDR q-value < 0.25 (GSEA consortium convention) were considered significant.

**Network analysis:** Protein–protein interactions for the top 50 DEGs (by adjusted p-value) were retrieved from the STRING database (v12, species 9606) via the REST API. Edges with STRING combined score > 0.4 (medium confidence) were retained. Network visualisation and hub gene identification (by degree centrality) were performed using NetworkX (v3.1).

---

## Cross-Platform Comparison

This project was designed in parallel with a microarray DGE analysis of the same biological comparison (GSE7904, Affymetrix HG-U133A). The RNA-seq vs microarray comparison is documented in **Section 8** of the analysis notebook. Genes detected as significant on both platforms constitute the high-confidence finding set.

---

## References

1. Dobin A et al. (2013). STAR: ultrafast universal RNA-seq aligner. *Bioinformatics*, 29(1):15–21.
2. Liao Y et al. (2014). featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. *Bioinformatics*, 30(7):923–930.
3. Love MI et al. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15:550.
4. Subramanian A et al. (2005). Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *PNAS*, 102(43):15545–15550.
5. Szklarczyk D et al. (2023). The STRING database in 2023: protein–protein association networks and functional enrichment analyses for any of 12,000+ organisms. *Nucleic Acids Research*, 51(D1):D638–D646.
6. Chen Z et al. (2021). GSE183947: Transcriptome profiling of breast cancer. NCBI GEO.

---

## Author

**Szonja** | Bioinformatics portfolio project  
*Part of a broader portfolio demonstrating transcriptomics and computational biology competency.*
