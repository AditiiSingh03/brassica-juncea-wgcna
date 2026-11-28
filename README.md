# Unsupervised Learning of Gene Co-expression Modules from Seed Development RNA-Seq Data of *Brassica juncea*

Code for the paper:

> A. Singh, A. Sagar, S. Gangwar, S. Rai and A. Garg, "Unsupervised Learning of Gene Co-expression Modules from Seed Development RNA-Seq Data of *Brassica juncea*," KIET Group of Institutions, Ghaziabad, India.

The pipeline re-analyses a public RNA-seq time course of developing seeds of a
small-seeded (Early Heera2, **E**) and a bold-seeded (Pusajaikisan, **P**) variety of
Indian mustard at 15, 30 and 45 days after pollination (NCBI BioProject
[PRJNA824648](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA824648), 17 libraries).
Gene co-expression modules are learned without supervision (WGCNA), related to stage
and variety, annotated through *Arabidopsis thaliana* orthologs, and summarised by
their hub genes.

## Pipeline

| Step | Script | What it does | Main output |
|---|---|---|---|
| 1 | `01_salmon_quantification.py` | Downloads each SRA run (NCBI AWS mirror), extracts the first 5 M read pairs, quantifies them with Salmon v1.10.0 against the Ensembl Plants *B. juncea* transcriptome (ASM1870372v1) and builds a gene-level count matrix | `06_Count_Matrix/batch2_salmon_gene_counts.csv` |
| 2 | `02_wgcna_network.py` | Filtering (CPM ≥ 1 in ≥ 3 libraries), median-of-ratios normalisation, log2 transform, sample PCA, soft-threshold selection, signed adjacency → TOM → average-linkage tree, module detection and merging, eigengenes, module–trait correlation, kME / connectivity | `07_WGCNA_Batch2_salmon/` (figures, `WGCNA_Batch2_modules.xlsx`) |
| 3 | `03_pathway_mapping.py` | *B. juncea* → *A. thaliana* orthologs (Ensembl Plants BioMart) and GO/KEGG enrichment per module with g:Profiler (g:SCS, p < 0.05) | `08_Pathway_Mapping/` |
| 4 | `04_hub_genes_tables.py` | Top hub genes per module with *Arabidopsis* gene names, compact enrichment and module tables | `08_Pathway_Mapping/Paper_tables.xlsx` |
| 5 | `05_enrichment_figure.py` | Re-draws the enrichment figure used in the paper | `fig_enrichment.png` |

## How to run

The scripts were written for **Google Colab** with Google Drive mounted; outputs are
written to `MyDrive/B_juncea_Final_Project/`. Run them in order, each in its own cell.

```python
from google.colab import drive
drive.mount('/content/drive')
```

Step 1 is the slowest (about 20–30 min per sample on a free Colab instance). It is
resumable, and the 17 samples can be split across several Colab accounts by setting
`MY_SAMPLES` (e.g. `[1, 2, 3, 4, 5]`); copy the resulting `05_Salmon_Batch2/SRR…`
folders into one Drive folder and run step 1 once more to build the count matrix.

The scripts also run on any Linux Jupyter server (outputs then go to
`~/B_juncea_Final_Project/`).

## Requirements

Python ≥ 3.9 and the packages in `requirements.txt`. Step 1 downloads Salmon v1.10.0
and SRA Toolkit v3.1.1 automatically. Steps 1 and 3–4 need internet access.

## Data

Raw reads: NCBI SRA, BioProject PRJNA824648 (SRR18713370–SRR18713386).
Reference: Ensembl Plants, *Brassica juncea* ASM1870372v1 (GCA_018703725.1).
No data files are stored in this repository.

## Main software

Salmon (Patro et al., 2017), WGCNA framework (Zhang & Horvath, 2005; Langfelder &
Horvath, 2008), Ensembl Plants BioMart, g:Profiler (Raudvere et al., 2019).
