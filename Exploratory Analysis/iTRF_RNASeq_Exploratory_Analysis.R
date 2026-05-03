# ============================================================
# iTRF RNASeq Exploratory Analysis
# STAT UN 2109 — Statistical Consulting Practicum
# Columbia University, Spring 2026
#
# Project: Circadian rhythms in RNA levels
# Data: iTRF (intermittent time-restricted feeding) RNASeq from Drosophila melanogaster
#
# This script performs exploratory analysis of RNA-seq data from flies under different dietary regimens (rAL, sAL, iTRF) at two age timepoints (10-day, 30-day).
#
# Required packages:
#   install.packages(c("ggplot2", "pheatmap", "RColorBrewer"))
#
# Usage:
#   1. Set DATA_DIR below to the path containing the data folders
#   2. Source this script or run in RStudio
# ============================================================

library(ggplot2)

# ── Configuration ────────────────────────────────────────────
# Set this to the root folder containing "10 day" and "30 day" subfolders
DATA_DIR <- "."  # Change to your data directory path

# Output directory for figures
FIG_DIR <- file.path(DATA_DIR, "figures")
if (!dir.exists(FIG_DIR)) dir.create(FIG_DIR, recursive = TRUE)

cat("=== iTRF RNASeq Exploratory Analysis ===\n\n")

# ============================================================
# 1. DATA LOADING AND INSPECTION
# ============================================================
cat("--- Step 1: Loading data ---\n")

# Helper: find files matching a pattern in subdirectories
find_data_file <- function(base_dir, pattern) {
  files <- list.files(base_dir, pattern = pattern,
                      recursive = TRUE, full.names = TRUE)
  if (length(files) == 0) return(NULL)
  files[1]
}

# Attempt to locate the data files
# Adjust these patterns to match your actual filenames
count_file_10d <- find_data_file(DATA_DIR, "(?i)(10.*day|10d).*count.*\\.(txt|csv|tsv)")
count_file_30d <- find_data_file(DATA_DIR, "(?i)(30.*day|30d).*count.*\\.(txt|csv|tsv)")
design_file_10d <- find_data_file(DATA_DIR, "(?i)(10.*day|10d).*design.*\\.csv")
design_file_30d <- find_data_file(DATA_DIR, "(?i)(30.*day|30d).*design.*\\.csv")

# TPM files
tpm_10d_al <- find_data_file(DATA_DIR, "(?i)(10.*day|10d).*AL.*tpm.*\\.csv")
tpm_10d_rf <- find_data_file(DATA_DIR, "(?i)(10.*day|10d).*RF.*tpm.*\\.csv")
tpm_30d_al <- find_data_file(DATA_DIR, "(?i)(30.*day|30d).*AL.*tpm.*\\.csv")
tpm_30d_rf <- find_data_file(DATA_DIR, "(?i)(30.*day|30d).*RF.*tpm.*\\.csv")

cat("Found files:\n")
cat("  10-day counts:", ifelse(is.null(count_file_10d), "NOT FOUND", count_file_10d), "\n")
cat("  30-day counts:", ifelse(is.null(count_file_30d), "NOT FOUND", count_file_30d), "\n")
cat("  10-day design:", ifelse(is.null(design_file_10d), "NOT FOUND", design_file_10d), "\n")
cat("  30-day design:", ifelse(is.null(design_file_30d), "NOT FOUND", design_file_30d), "\n")

# ── Load function for count matrices ─────────────────────────
load_counts <- function(filepath) {
  if (is.null(filepath)) return(NULL)
  ext <- tolower(tools::file_ext(filepath))
  if (ext == "csv") {
    df <- read.csv(filepath, row.names = 1, check.names = FALSE)
  } else {
    df <- read.delim(filepath, row.names = 1, check.names = FALSE)
  }
  # Ensure numeric
  df[] <- lapply(df, as.numeric)
  as.matrix(df)
}

load_design <- function(filepath) {
  if (is.null(filepath)) return(NULL)
  read.csv(filepath, stringsAsFactors = FALSE)
}

# Load 10-day data (primary analysis dataset)
counts_10d <- load_counts(count_file_10d)
design_10d <- load_design(design_file_10d)

# Load 30-day data
counts_30d <- load_counts(count_file_30d)
design_30d <- load_design(design_file_30d)

# ── Use whichever dataset is available for the main pipeline ──
# Prioritize 10-day since it has all 3 diets
if (!is.null(counts_10d)) {
  counts <- counts_10d
  design <- design_10d
  dataset_label <- "10-day"
  cat("\nUsing 10-day dataset for primary analysis.\n")
} else if (!is.null(counts_30d)) {
  counts <- counts_30d
  design <- design_30d
  dataset_label <- "30-day"
  cat("\nUsing 30-day dataset for primary analysis.\n")
} else {
  # Generate synthetic demo data if no real files found
  cat("\n** No data files found. Generating synthetic demo data for pipeline testing. **\n")
  cat("** Set DATA_DIR to your actual data folder to analyze real data. **\n\n")
  
  set.seed(42)
  n_genes <- 5000
  n_samples <- 18  # 3 diets x 6 timepoints
  
  gene_names <- paste0("FBgn", sprintf("%07d", seq_len(n_genes)))
  
  diets <- rep(c("rAL", "rAL", "iTRF", "iTRF", "sAL", "sAL"), 3)
  timepoints <- rep(c("ZT0", "ZT4", "ZT8", "ZT12", "ZT16", "ZT20"), each = 3)
  # Simplify for demo
  diets <- c(rep("rAL", 6), rep("iTRF", 6), rep("sAL", 6))
  timepoints <- rep(c("ZT0", "ZT4", "ZT8", "ZT12", "ZT16", "ZT20"), 3)
  sample_names <- paste0(diets, "_", timepoints)
  
  # Simulate count data with diet effects for some genes
  base_means <- exp(rnorm(n_genes, mean = 4, sd = 2))
  counts <- matrix(0, nrow = n_genes, ncol = n_samples)
  for (j in seq_len(n_samples)) {
    lib_factor <- runif(1, 0.8, 1.2)
    diet_effect <- ifelse(diets[j] == "iTRF", 1.3, 1.0)
    # First 200 genes are diet-responsive
    gene_effects <- rep(1, n_genes)
    gene_effects[1:200] <- ifelse(diets[j] == "iTRF",
                                   exp(rnorm(200, 0.5, 0.3)),
                                   exp(rnorm(200, -0.2, 0.3)))
    counts[, j] <- rpois(n_genes, base_means * lib_factor * gene_effects)
  }
  rownames(counts) <- gene_names
  colnames(counts) <- sample_names
  
  design <- data.frame(
    sample = sample_names,
    diet = diets,
    timepoint = timepoints,
    stringsAsFactors = FALSE
  )
  dataset_label <- "Synthetic demo"
}

cat(sprintf("\nDataset: %s\n", dataset_label))
cat(sprintf("  Genes: %d\n", nrow(counts)))
cat(sprintf("  Samples: %d\n", ncol(counts)))

# ============================================================
# 2. QUALITY CHECKS
# ============================================================
cat("\n--- Step 2: Quality checks ---\n")

# Library sizes (total reads per sample)
lib_sizes <- colSums(counts)
cat("\nLibrary sizes (total reads per sample):\n")
print(summary(lib_sizes))

# Genes detected per sample (count > 0)
genes_detected <- colSums(counts > 0)
cat("\nGenes detected per sample (count > 0):\n")
print(summary(genes_detected))

# Sparsity: fraction of zero entries
sparsity <- mean(counts == 0)
cat(sprintf("\nOverall sparsity (fraction of zeros): %.1f%%\n", sparsity * 100))

# ── Library size barplot ─────────────────────────────────────
lib_df <- data.frame(
  sample = colnames(counts),
  lib_size = lib_sizes / 1e6,
  stringsAsFactors = FALSE
)
# Try to extract diet from design or column names
if (!is.null(design) && "diet" %in% tolower(names(design))) {
  diet_col <- names(design)[tolower(names(design)) == "diet"]
  lib_df$diet <- design[[diet_col]][seq_len(nrow(lib_df))]
} else {
  lib_df$diet <- sub("_.*", "", lib_df$sample)
}

p_lib <- ggplot(lib_df, aes(x = reorder(sample, lib_size), y = lib_size, fill = diet)) +
  geom_col(width = 0.7) +
  coord_flip() +
  scale_fill_manual(values = c("rAL" = "#2563eb", "iTRF" = "#dc2626",
                                "sAL" = "#f59e0b", "AL" = "#2563eb",
                                "RF" = "#dc2626")) +
  labs(x = NULL, y = "Library size (millions of reads)",
       title = paste0("Library Sizes — ", dataset_label, " Samples"),
       fill = "Diet") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank())

ggsave(file.path(FIG_DIR, "01_library_sizes.png"), p_lib,
       width = 8, height = 5, dpi = 150)
cat("Saved: 01_library_sizes.png\n")

# ============================================================
# 3. NORMALIZATION
# ============================================================
cat("\n--- Step 3: Normalization ---\n")

# CPM (Counts Per Million)
cpm <- t(t(counts) / lib_sizes * 1e6)

# Log2 CPM with pseudocount
log_cpm <- log2(cpm + 1)

# Filter lowly expressed genes: keep genes with CPM >= 1 in at least 2 samples
keep <- rowSums(cpm >= 1) >= 2
counts_filt <- counts[keep, ]
cpm_filt    <- cpm[keep, ]
log_cpm_filt <- log_cpm[keep, ]

cat(sprintf("Genes before filtering: %d\n", nrow(counts)))
cat(sprintf("Genes after filtering (CPM >= 1 in >= 2 samples): %d\n", nrow(counts_filt)))
cat(sprintf("Genes removed: %d (%.1f%%)\n",
            nrow(counts) - nrow(counts_filt),
            (nrow(counts) - nrow(counts_filt)) / nrow(counts) * 100))

# ── TMM normalization (manual implementation) ────────────────
# Reference sample: the one with library size closest to the mean
ref_idx <- which.min(abs(lib_sizes - mean(lib_sizes)))
cat(sprintf("TMM reference sample: %s\n", colnames(counts)[ref_idx]))

compute_tmm_factor <- function(obs, ref, trim_m = 0.3, trim_a = 0.05) {
  # M = log2 fold-change, A = average log intensity
  pos <- obs > 0 & ref > 0
  if (sum(pos) < 10) return(1)
  m <- log2(obs[pos] / sum(obs)) - log2(ref[pos] / sum(ref))
  a <- 0.5 * (log2(obs[pos] / sum(obs)) + log2(ref[pos] / sum(ref)))
  # Trim
  m_q <- quantile(m, c(trim_m, 1 - trim_m))
  a_q <- quantile(a, c(trim_a, 1 - trim_a))
  keep <- m >= m_q[1] & m <= m_q[2] & a >= a_q[1] & a <= a_q[2]
  if (sum(keep) < 5) return(1)
  # Weighted mean of M values
  w <- 1 / ((obs[pos][keep] - obs[pos][keep]^2 / sum(obs)) +
             (ref[pos][keep] - ref[pos][keep]^2 / sum(ref)))
  w[!is.finite(w)] <- 0
  2^(sum(w * m[keep]) / sum(w))
}

tmm_factors <- sapply(seq_len(ncol(counts_filt)), function(j) {
  compute_tmm_factor(counts_filt[, j], counts_filt[, ref_idx])
})
names(tmm_factors) <- colnames(counts_filt)

eff_lib <- lib_sizes[keep[1:length(lib_sizes)]] * tmm_factors
# Normalized CPM using TMM factors
norm_cpm <- t(t(counts_filt) / (colSums(counts_filt) * tmm_factors) * 1e6)
log_norm <- log2(norm_cpm + 1)

cat("TMM normalization factors:\n")
print(round(tmm_factors, 3))

# ============================================================
# 4. PRINCIPAL COMPONENT ANALYSIS (PCA)
# ============================================================
cat("\n--- Step 4: PCA ---\n")

pca_res <- prcomp(t(log_norm), center = TRUE, scale. = TRUE)
var_explained <- summary(pca_res)$importance[2, ] * 100

pca_df <- data.frame(
  PC1 = pca_res$x[, 1],
  PC2 = pca_res$x[, 2],
  PC3 = if (ncol(pca_res$x) >= 3) pca_res$x[, 3] else 0,
  sample = colnames(log_norm),
  stringsAsFactors = FALSE
)

# Add diet and timepoint
if (!is.null(design)) {
  if ("diet" %in% tolower(names(design))) {
    diet_col <- names(design)[tolower(names(design)) == "diet"]
    pca_df$diet <- design[[diet_col]][seq_len(nrow(pca_df))]
  }
  tp_candidates <- c("timepoint", "time", "zt", "circadian_time", "collection_time")
  tp_col <- names(design)[tolower(names(design)) %in% tp_candidates]
  if (length(tp_col) > 0) {
    pca_df$timepoint <- design[[tp_col[1]]][seq_len(nrow(pca_df))]
  }
}
if (is.null(pca_df$diet)) pca_df$diet <- sub("_.*", "", pca_df$sample)
if (is.null(pca_df$timepoint)) pca_df$timepoint <- sub(".*_", "", pca_df$sample)

cat(sprintf("PC1 explains %.1f%% of variance\n", var_explained[1]))
cat(sprintf("PC2 explains %.1f%% of variance\n", var_explained[2]))

# ── PCA scatter plot: colored by diet ────────────────────────
p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = diet, shape = diet)) +
  geom_point(size = 3.5, alpha = 0.85) +
  scale_color_manual(values = c("rAL" = "#2563eb", "iTRF" = "#dc2626",
                                 "sAL" = "#f59e0b", "AL" = "#2563eb",
                                 "RF" = "#dc2626")) +
  labs(
    x = sprintf("PC1 (%.1f%% variance)", var_explained[1]),
    y = sprintf("PC2 (%.1f%% variance)", var_explained[2]),
    title = paste0("PCA of Normalized Expression — ", dataset_label),
    color = "Diet", shape = "Diet"
  ) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "right")

ggsave(file.path(FIG_DIR, "02_pca_by_diet.png"), p_pca,
       width = 7, height = 5, dpi = 150)
cat("Saved: 02_pca_by_diet.png\n")

# ── PCA colored by timepoint ─────────────────────────────────
p_pca_tp <- ggplot(pca_df, aes(x = PC1, y = PC2, color = timepoint)) +
  geom_point(size = 3.5, alpha = 0.85) +
  labs(
    x = sprintf("PC1 (%.1f%% variance)", var_explained[1]),
    y = sprintf("PC2 (%.1f%% variance)", var_explained[2]),
    title = paste0("PCA Colored by Circadian Timepoint — ", dataset_label),
    color = "Timepoint"
  ) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "right")

ggsave(file.path(FIG_DIR, "03_pca_by_timepoint.png"), p_pca_tp,
       width = 7, height = 5, dpi = 150)
cat("Saved: 03_pca_by_timepoint.png\n")

# ── Scree plot ────────────────────────────────────────────────
n_pcs <- min(10, length(var_explained))
scree_df <- data.frame(
  PC = factor(paste0("PC", seq_len(n_pcs)), levels = paste0("PC", seq_len(n_pcs))),
  variance = var_explained[seq_len(n_pcs)]
)

p_scree <- ggplot(scree_df, aes(x = PC, y = variance)) +
  geom_col(fill = "#2563eb", width = 0.6) +
  geom_text(aes(label = sprintf("%.1f%%", variance)),
            vjust = -0.4, size = 3, color = "#64748b") +
  labs(x = NULL, y = "% Variance Explained",
       title = "PCA Scree Plot") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank())

ggsave(file.path(FIG_DIR, "04_scree_plot.png"), p_scree,
       width = 7, height = 4, dpi = 150)
cat("Saved: 04_scree_plot.png\n")

# ============================================================
# 5. HIERARCHICAL CLUSTERING
# ============================================================
cat("\n--- Step 5: Hierarchical clustering ---\n")

dist_mat <- dist(t(log_norm), method = "euclidean")
hc <- hclust(dist_mat, method = "ward.D2")

# Save dendrogram
png(file.path(FIG_DIR, "05_sample_dendrogram.png"), width = 900, height = 400)
par(mar = c(6, 4, 3, 1))
plot(hc, main = paste0("Sample Clustering (Ward's Method) — ", dataset_label),
     xlab = "", sub = "", cex = 0.8, hang = -1)
dev.off()
cat("Saved: 05_sample_dendrogram.png\n")

# ── Heatmap of sample correlations ──────────────────────────
cor_mat <- cor(log_norm, method = "spearman")

# Simple heatmap without pheatmap (base R)
png(file.path(FIG_DIR, "06_correlation_heatmap.png"), width = 700, height = 650)
heatmap(cor_mat,
        col = colorRampPalette(c("#2563eb", "white", "#dc2626"))(50),
        main = paste0("Sample-Sample Spearman Correlation — ", dataset_label),
        margins = c(8, 8), cexRow = 0.7, cexCol = 0.7)
dev.off()
cat("Saved: 06_correlation_heatmap.png\n")

# Try pheatmap if available
if (requireNamespace("pheatmap", quietly = TRUE)) {
  # Annotation for heatmap
  annot_df <- data.frame(Diet = pca_df$diet, row.names = pca_df$sample)
  annot_colors <- list(Diet = c("rAL" = "#2563eb", "iTRF" = "#dc2626", "sAL" = "#f59e0b"))
  
  pheatmap::pheatmap(
    cor_mat,
    annotation_col = annot_df,
    annotation_colors = annot_colors,
    color = colorRampPalette(c("#2563eb", "white", "#dc2626"))(100),
    main = paste0("Sample Correlation Heatmap — ", dataset_label),
    filename = file.path(FIG_DIR, "06b_correlation_heatmap_annotated.png"),
    width = 8, height = 7
  )
  cat("Saved: 06b_correlation_heatmap_annotated.png\n")
}

# ============================================================
# 6. DIFFERENTIAL EXPRESSION SCREENING
# ============================================================
cat("\n--- Step 6: Differential expression (rAL vs iTRF) ---\n")

# Identify diet groups
diet_vec <- pca_df$diet
idx_al  <- which(diet_vec %in% c("rAL", "AL"))
idx_trf <- which(diet_vec %in% c("iTRF", "RF"))

if (length(idx_al) >= 2 && length(idx_trf) >= 2) {
  
  # Gene-by-gene Welch t-test
  n_genes_filt <- nrow(log_norm)
  pvals   <- numeric(n_genes_filt)
  log2fc  <- numeric(n_genes_filt)
  mean_al <- numeric(n_genes_filt)
  mean_trf <- numeric(n_genes_filt)
  
  for (i in seq_len(n_genes_filt)) {
    al_vals  <- log_norm[i, idx_al]
    trf_vals <- log_norm[i, idx_trf]
    mean_al[i]  <- mean(al_vals)
    mean_trf[i] <- mean(trf_vals)
    log2fc[i]   <- mean_trf[i] - mean_al[i]  # already on log2 scale
    
    if (sd(al_vals) + sd(trf_vals) > 0) {
      tt <- tryCatch(t.test(trf_vals, al_vals), error = function(e) NULL)
      pvals[i] <- if (!is.null(tt)) tt$p.value else 1
    } else {
      pvals[i] <- 1
    }
  }
  
  # Multiple testing correction (BH / FDR)
  padj <- p.adjust(pvals, method = "BH")
  
  de_results <- data.frame(
    gene    = rownames(log_norm),
    log2FC  = log2fc,
    pvalue  = pvals,
    padj    = padj,
    mean_AL = mean_al,
    mean_iTRF = mean_trf,
    stringsAsFactors = FALSE
  )
  de_results <- de_results[order(de_results$pvalue), ]
  
  n_sig_005  <- sum(padj < 0.05, na.rm = TRUE)
  n_sig_010  <- sum(padj < 0.10, na.rm = TRUE)
  n_nom_005  <- sum(pvals < 0.05, na.rm = TRUE)
  
  cat(sprintf("Genes tested: %d\n", n_genes_filt))
  cat(sprintf("Nominally significant (p < 0.05): %d\n", n_nom_005))
  cat(sprintf("FDR < 0.10: %d\n", n_sig_010))
  cat(sprintf("FDR < 0.05: %d\n", n_sig_005))
  
  # ── Volcano plot ────────────────────────────────────────────
  vol_df <- data.frame(
    log2FC = de_results$log2FC,
    neglog10p = -log10(de_results$pvalue),
    sig = ifelse(de_results$padj < 0.05 & abs(de_results$log2FC) > 0.5,
                 "Significant", "Not significant")
  )
  vol_df$neglog10p[!is.finite(vol_df$neglog10p)] <- max(vol_df$neglog10p[is.finite(vol_df$neglog10p)]) + 1
  
  p_volcano <- ggplot(vol_df, aes(x = log2FC, y = neglog10p, color = sig)) +
    geom_point(alpha = 0.5, size = 1.2) +
    scale_color_manual(values = c("Significant" = "#dc2626",
                                   "Not significant" = "#94a3b8")) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed",
               color = "#64748b", alpha = 0.6) +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed",
               color = "#64748b", alpha = 0.6) +
    labs(x = "log2 Fold Change (iTRF / rAL)",
         y = "-log10(p-value)",
         title = paste0("Volcano Plot — iTRF vs rAL (", dataset_label, ")"),
         color = NULL) +
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          legend.position = "bottom")
  
  ggsave(file.path(FIG_DIR, "07_volcano_plot.png"), p_volcano,
         width = 7, height = 5, dpi = 150)
  cat("Saved: 07_volcano_plot.png\n")
  
  # ── MA plot ─────────────────────────────────────────────────
  ma_df <- data.frame(
    A = (de_results$mean_AL + de_results$mean_iTRF) / 2,
    M = de_results$log2FC,
    sig = vol_df$sig
  )
  
  p_ma <- ggplot(ma_df, aes(x = A, y = M, color = sig)) +
    geom_point(alpha = 0.4, size = 1) +
    scale_color_manual(values = c("Significant" = "#dc2626",
                                   "Not significant" = "#cbd5e1")) +
    geom_hline(yintercept = 0, color = "#1e40af", linewidth = 0.5) +
    labs(x = "Average Expression (log2 CPM)",
         y = "log2 Fold Change (iTRF / rAL)",
         title = paste0("MA Plot — ", dataset_label),
         color = NULL) +
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          legend.position = "bottom")
  
  ggsave(file.path(FIG_DIR, "08_ma_plot.png"), p_ma,
         width = 7, height = 5, dpi = 150)
  cat("Saved: 08_ma_plot.png\n")
  
  # Save DE results table
  write.csv(de_results, file.path(FIG_DIR, "DE_results_iTRF_vs_rAL.csv"),
            row.names = FALSE)
  cat("Saved: DE_results_iTRF_vs_rAL.csv\n")
  
  # Print top 20 genes
  cat("\nTop 20 differentially expressed genes (by p-value):\n")
  top20 <- head(de_results, 20)
  print(data.frame(
    gene   = top20$gene,
    log2FC = round(top20$log2FC, 3),
    pvalue = signif(top20$pvalue, 3),
    FDR    = signif(top20$padj, 3)
  ), row.names = FALSE)
  
} else {
  cat("Insufficient samples in one or both diet groups for DE analysis.\n")
  de_results <- NULL
}

# ============================================================
# 7. CIRCADIAN EXPRESSION PROFILES (TOP GENES)
# ============================================================
cat("\n--- Step 7: Circadian expression profiles ---\n")

if (!is.null(de_results) && n_sig_005 > 0) {
  top_genes <- head(de_results$gene[de_results$padj < 0.05], 6)
} else if (!is.null(de_results)) {
  top_genes <- head(de_results$gene, 6)
} else {
  top_genes <- rownames(log_norm)[1:min(6, nrow(log_norm))]
}

# Extract timepoint as numeric (ZT0 -> 0, ZT4 -> 4, etc.)
tp_labels <- pca_df$timepoint
tp_numeric <- as.numeric(gsub("[^0-9]", "", tp_labels))
if (all(is.na(tp_numeric))) tp_numeric <- seq_along(tp_labels)

# Build long-format data for plotting
profile_list <- list()
for (gene in top_genes) {
  if (gene %in% rownames(log_norm)) {
    profile_list[[length(profile_list) + 1]] <- data.frame(
      gene = gene,
      timepoint = tp_numeric,
      expression = log_norm[gene, ],
      diet = pca_df$diet,
      stringsAsFactors = FALSE
    )
  }
}

if (length(profile_list) > 0) {
  profile_df <- do.call(rbind, profile_list)
  
  p_circ <- ggplot(profile_df, aes(x = timepoint, y = expression,
                                    color = diet, group = diet)) +
    stat_summary(fun = mean, geom = "line", linewidth = 0.9) +
    stat_summary(fun = mean, geom = "point", size = 2) +
    facet_wrap(~ gene, scales = "free_y", ncol = 3) +
    scale_color_manual(values = c("rAL" = "#2563eb", "iTRF" = "#dc2626",
                                   "sAL" = "#f59e0b", "AL" = "#2563eb",
                                   "RF" = "#dc2626")) +
    labs(x = "Zeitgeber Time (ZT)",
         y = "Expression (log2 CPM)",
         title = paste0("Circadian Expression Profiles — Top DE Genes (", dataset_label, ")"),
         color = "Diet") +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          legend.position = "bottom",
          strip.text = element_text(face = "bold", size = 9))
  
  ggsave(file.path(FIG_DIR, "09_circadian_profiles.png"), p_circ,
         width = 10, height = 6, dpi = 150)
  cat("Saved: 09_circadian_profiles.png\n")
}

# ============================================================
# 8. EXPRESSION DENSITY PLOTS
# ============================================================
cat("\n--- Step 8: Expression distributions ---\n")

# Density of log2 CPM by sample
density_df <- data.frame(
  expression = as.vector(log_cpm_filt),
  sample = rep(colnames(log_cpm_filt), each = nrow(log_cpm_filt)),
  diet = rep(pca_df$diet, each = nrow(log_cpm_filt)),
  stringsAsFactors = FALSE
)

p_density <- ggplot(density_df, aes(x = expression, color = sample)) +
  geom_density(alpha = 0.3, linewidth = 0.5) +
  labs(x = "log2(CPM + 1)", y = "Density",
       title = paste0("Expression Distribution by Sample — ", dataset_label)) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "none")

ggsave(file.path(FIG_DIR, "10_expression_density.png"), p_density,
       width = 7, height = 4, dpi = 150)
cat("Saved: 10_expression_density.png\n")

# ============================================================
# 9. SUMMARY
# ============================================================
cat("\n")
cat("============================================================\n")
cat("  ANALYSIS COMPLETE\n")
cat("============================================================\n")
cat(sprintf("  Dataset:              %s\n", dataset_label))
cat(sprintf("  Total genes:          %d\n", nrow(counts)))
cat(sprintf("  Genes after filter:   %d\n", nrow(counts_filt)))
cat(sprintf("  Samples:              %d\n", ncol(counts)))
if (!is.null(de_results)) {
  cat(sprintf("  DE genes (FDR<0.05):  %d\n", n_sig_005))
  cat(sprintf("  DE genes (FDR<0.10):  %d\n", n_sig_010))
}
cat(sprintf("  Figures saved to:     %s\n", normalizePath(FIG_DIR, mustWork = FALSE)))
cat("============================================================\n")
