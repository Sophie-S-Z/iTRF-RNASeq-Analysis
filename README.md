# iTRF RNASeq Exploratory Analysis

**STAT W4249 — Statistical Consulting Practicum, Spring 2025**
Columbia University, Department of Statistics

## Project Background

This project examines RNA-seq data from *Drosophila melanogaster* (fruit flies) subjected to different dietary regimens to study the effects of intermittent time-restricted feeding (iTRF) on gene expression and circadian rhythms.

### Dietary Conditions
- **rAL** — *Real ad libitum*: unrestricted food access at all times
- **sAL** — *Starved ad libitum*: unrestricted access until 20-hour starvation before sample collection
- **iTRF** — *Intermittent time-restricted feeding*: cycles of 20 hours fasting / 28 hours refeeding

### Timepoints
Samples were collected at **10 days** and **30 days** post-diet initiation, with multiple circadian (Zeitgeber time) collection points within each condition.

### Data Provided
- Raw count matrices (genes × samples) with annotated gene identifiers
- Experimental design CSV files with sample metadata (diet, age, timepoint)
- Batch-corrected TPM (Transcripts Per Million) data processed through LIMBR for four subsets:
  - 10-day AL, 10-day RF, 30-day AL, 30-day RF

## Analysis Pipeline

The script `iTRF_RNASeq_Exploratory_Analysis.R` performs:

1. **Data loading & quality checks** — Library sizes, gene detection rates, sparsity
2. **Normalization** — CPM, log2 transformation, TMM normalization (manual implementation)
3. **Low-expression filtering** — CPM ≥ 1 in ≥ 2 samples
4. **PCA** — Principal component analysis colored by diet and circadian timepoint
5. **Hierarchical clustering** — Ward's method dendrogram + sample correlation heatmap
6. **Differential expression screening** — Welch t-tests (iTRF vs. rAL), BH-corrected p-values, volcano & MA plots
7. **Circadian expression profiles** — Time-course plots for top DE genes by diet
8. **Expression distributions** — Per-sample density plots of log2 CPM

## How to Run

### Prerequisites

```r
install.packages(c("ggplot2", "pheatmap", "RColorBrewer"))
```

### Running the analysis

1. Set `DATA_DIR` at the top of `iTRF_RNASeq_Exploratory_Analysis.R` to your data folder path
2. Run in R or RStudio:

```r
source("iTRF_RNASeq_Exploratory_Analysis.R")
```

All figures are saved to a `figures/` subdirectory within the data folder.

> **Note:** If no data files are found, the script generates synthetic demo data to verify the pipeline runs correctly.

## Output

| File | Description |
|------|-------------|
| `01_library_sizes.png` | Total reads per sample, colored by diet |
| `02_pca_by_diet.png` | PCA scatter plot colored by dietary condition |
| `03_pca_by_timepoint.png` | PCA scatter plot colored by circadian timepoint |
| `04_scree_plot.png` | Variance explained by each principal component |
| `05_sample_dendrogram.png` | Hierarchical clustering of samples |
| `06_correlation_heatmap.png` | Sample-sample Spearman correlation |
| `07_volcano_plot.png` | Volcano plot of iTRF vs. rAL DE results |
| `08_ma_plot.png` | MA plot (fold-change vs. average expression) |
| `09_circadian_profiles.png` | Time-course expression for top DE genes |
| `10_expression_density.png` | Per-sample expression distributions |
| `DE_results_iTRF_vs_rAL.csv` | Full DE results table |
