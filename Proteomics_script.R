#Set working directory
setwd("E:/Vojtech")

#Install directories
if (!require("BiocManager", quietly = TRUE))
install.packages("BiocManager")

BiocManager::install("DEqMS")
BiocManager::install("ExperimentHub")

#Load Libraries
library(DEqMS)
library(ggrepel)
library(matrixStats)
library(ExperimentHub)
library(LSD)
library(readxl)
library(limma)
library(pheatmap)
library(calibrate)

###############################################
### 1. Import data
###############################################

# Load the normalized protein abundance table exported from Proteome Discoverer
df <- read_excel("BICD2+KIF5C_CTRL+Stim_RPE_rep2-4_normalized mit Annotation.xlsx")

# Assign a stable protein identifier as rownames (Accession is ideal)
# Note: tibbles warn about rownames, but this is harmless for analysis
rownames(df) <- df$Accession

gene_list <- data.frame(
  UNIPROT = rownames(df),
  SYMBOL  = df$`Gene Symbol`,     # or df$Protein, depending on your column name
  stringsAsFactors = FALSE
)

above_background <- read.table("above-background.txt", stringsAsFactors = FALSE)[,1]
above_background <- read.table("above-background (new list DEqMS).txt", stringsAsFactors = FALSE)[,1]
df_filtered <- df[df$`Gene Symbol` %in% above_background, ]
rownames(df_filtered) <- df_filtered$Accession

###############################################
### 2. Extract and log-taransform intensity matrix and QC
###############################################

# Identify only normalized abundance columns for F5–F16
# Literally grabs the columns from the dataframe that contain "Abundances (Normalized)" 
intensity_cols <- grep(
  "Abundances \\(Normalized\\): F(5|6|7|8|9|1[0-6])\\b",
  colnames(df)
)

# Above Background Filtered genes
intensity_cols <- grep(
  "Abundances \\(Normalized\\): F(5|6|7|8|9|1[0-6])\\b",
  colnames(df_filtered)
)

abundance_cols <- grep("^Abundance Ratio:", colnames(df))

# Build the expression matrix and log2-transform it
expr <- log2(df[, intensity_cols])
# Above Background Filtered Genes 
expr <- log2(df_filtered[, intensity_cols])


# Raw log2 fold change calculation
# Same grep command for making the 2 groups
stim_cols <- grep("BICD2_Stim|KIF5C_Stim", colnames(expr), value = TRUE) 
expr_stim <- expr[, stim_cols]
BICD2_cols <- grep("BICD2_Stim",colnames(expr), value = TRUE)
KIF5C_cols <- grep("KIF5C_Stim",colnames(expr), value = TRUE)


# Log 2 intensities
BICD2_log2_val <- as.data.frame(rowMeans(expr[, BICD2_cols]))
KIF5C_log2_val <- as.data.frame(rowMeans(expr[, KIF5C_cols]))
rownames(BICD2_log2_val) <- rownames(df)
rownames(KIF5C_log2_val) <- rownames(df)

# Raw intensities
BICD2_raw_val <- as.data.frame(rowMeans(df[, BICD2_cols]))
KIF5C_raw_val <- as.data.frame(rowMeans(df[, KIF5C_cols]))
rownames(BICD2_raw_val) <- rownames(df)
rownames(KIF5C_raw_val) <- rownames(df)
raw_cols <- as.data.frame(df[, stim_cols])
rownames(raw_cols) <- rownames(df)

# Log 2FC generation
fc_manual <- as.data.frame(rowMeans(expr[, BICD2_cols])
                          - rowMeans(expr[, KIF5C_cols]))
rownames(fc_manual) <- rownames(df)
rownames(NoTr) <- rownames(df)
rownames(expr) <- rownames(df)

# Concatenated data
Combined_math <- combined <- cbind(
  BICD2_log2_val,
  KIF5C_log2_val,
  BICD2_raw_val,
  KIF5C_raw_val,
  fc_manual,
  expr_stim,
  raw_cols
)


colnames(Combined_math) <- c(
  "BICD2_log2",
  "KIF5C_log2",
  "BICD2_raw",
  "KIF5C_raw",
  "log2FC"
)

# Add Gene Symbols
combined <- cbind(Combined_math, 
                  SYMBOL = gene_list$SYMBOL[match(rownames(combined), 
                                                  gene_list$UNIPROT)])
write.csv(combined, "Manual_log2_calc.csv", row.names = TRUE)




# Boxplot of log2-normalized intensities
pdf("QC_boxplot_log2_intensities_2.pdf", width = 10, height = 8)
# Expand margins: c(bottom, left, top, right) 
par(mar = c(20, 5, 4, 2)) # increase bottom margin for long x‑labels
boxplot(expr,
        las = 2,
        col = "lightgray",
        main = "Boxplot of log2 Normalized Intensities",
        ylab = "log2(Intensity)",
        cex.axis = 0.7,   # axis tick labels
        cex.lab  = 0.8,   # axis titles
        cex.main = 1.0    # plot title
)
dev.off()

# Density plots shift data to numerical
str(expr[,1])
expr <- as.data.frame(expr)   # ensure it's a plain data frame

expr <- data.frame(
  lapply(expr, function(x) as.numeric(as.character(x))),
  row.names = rownames(expr)
)

pdf("QC_density_log2_intensities_1.pdf", width = 10, height = 6)
plot(density(expr[,1], na.rm = TRUE),
     main = "Density of log2 Normalized Intensities",
     xlab = "log2(Intensity)",
     col = 1, lwd = 2,
     cex.axis = 0.7,
     cex.lab  = 0.9,
     cex.main = 1.0
)

for(i in 2:ncol(expr)){
  lines(density(expr[,i], na.rm = TRUE), col = i, lwd = 2)
}

legend("topright",
       legend = colnames(expr),
       col = 1:ncol(expr),
       lwd = 2,
       cex = 0.6)   # legend text size
dev.off()

# Correlation heatmap
cor_mat <- cor(expr, use = "pairwise.complete.obs")

pdf("QC_correlation_heatmap_above.pdf", width = 8, height = 8)
#pdf("QC_correlation_heatmap_1.pdf", width = 8, height = 8)
pheatmap(cor_mat,
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean",
         main = "Sample–Sample Correlation (log2 Intensities)")
dev.off()

#QC PCA
expr_complete_raw <- expr[complete.cases(expr), ]
pca_raw <- prcomp(t(expr_complete_raw), scale. = TRUE)
raw_names <- colnames(expr_complete_raw)

# get the last '..'-separated block: "KIF5C_Stim_RPE"
last_block <- sapply(strsplit(raw_names, "\\.\\."), tail, 1)

# split that into gene / condition / rest
parts <- strsplit(last_block, "_")

gene      <- sapply(parts, `[`, 1)
condition <- sapply(parts, `[`, 2)

clean_labels <- paste(gene, condition, sep = "_")

x <- pca_raw$x[,1]
y <- pca_raw$x[,2]

# --- hierarchical clustering on PC1 + PC2 ---
coords <- cbind(x, y)
hc <- hclust(dist(coords), method = "ward.D2")

# choose number of clusters (e.g., 3)
group <- factor(cutree(hc, k = 3))


# --- radial label offsets (your original logic) ---
angles <- seq(0, 2*pi, length.out = length(x) + 1)[-1]
r <- 0.03 * max(diff(range(x)), diff(range(y)))
lx <- x + r * cos(angles)
ly <- y + r * sin(angles)

pdf("QC_PCA_above_log2_1_2.pdf", width = 8, height = 6)
#pdf("QC_PCA_raw_log2_1_2.pdf", width = 8, height = 6)

par(mar = c(5,5,4,5), xpd = NA)

plot(x, y,
     pch = 19,
     col = "darkgray",
     xlab = "PC1",
     ylab = "PC2",
     #main = "PCA — Raw log2 Intensities (Unfiltered)")
     main = "PCA — above threshold log2 Intensities (Unfiltered)")
# --- radial non-overlapping labels ---
text(lx, ly,
     labels = clean_labels,
     cex = 0.7)

dev.off()


# --- export PC1 + PC2 coordinates ---
pc_df <- data.frame(
  Sample = clean_labels,
  PC1 = x,
  PC2 = y,
  Cluster = group
)

write.csv(pc_df, "PCA_PC1_PC2_coordinates_1.csv", row.names = FALSE)



###############################################
### 3. Define experimental groups
###############################################

#2 condition
# All work below can be done with either the df_filtered expr or the raw expr
# Changes like names when applicable are commented in
# Condition Stim X Stim
group1 <- factor(c(
  rep("BICD2_STIM", 3),
  rep("KIF5C_STIM", 3)
))

# Condition Bicd2 Stim x Ctrl
group2 <- factor(c(
  rep("BICD2_STIM", 3),
  rep("BICD2_CTRL", 3)
))

# Condition KIF5C Stim x Ctrl
group3 <- factor(c(
  rep("KIF5C_STIM", 3),
  rep("KIF5C_CTRL", 3)
))

# Condition 4 2 x 2 structure
# This should reduce overall background effects
group_global <- factor(c(
  rep("KIF5C_STIM", 3),
  rep("KIF5C_CTRL", 3),
  rep("BICD2_STIM", 3),
  rep("BICD2_CTRL", 3)
))

###############################################
### 4. Filter proteins based on missing values
###    DEqMS requires ≥2 valid values per group
###############################################
# Condition Stim X Stim
stim_cols <- grep("BICD2_Stim|KIF5C_Stim", colnames(expr), value = TRUE) 
expr_stim <- expr[, stim_cols]


keep1 <- lapply(levels(group1), function(g) {
  idx <- which(group1 == g)
  rowSums(!is.na(expr[, idx, drop = FALSE])) >= 2
})

keep1_rows <- Reduce("&", keep1)

expr_filt1 <- expr_stim[keep1_rows, ] 
df_filt1 <- df[keep1_rows, ]
#df_filt1 <- df_filtered[keep1_rows, ]
rownames(expr_filt1) <- df_filt1$Accession
rownames(df_filt1) <- df_filt1$Accession

# Condition Bicd2 Stim x Ctrl
bicd2_cols <- grep("BICD2_Stim|BICD2_CTRL", colnames(expr), value = TRUE) 
expr_bicd2 <- expr[, bicd2_cols]


keep2 <- lapply(levels(group2), function(g) {
  idx <- which(group2 == g)
  rowSums(!is.na(expr[, idx, drop = FALSE])) >= 2
})

keep2_rows <- Reduce("&", keep2)

expr_filt2 <- expr_bicd2[keep2_rows, ] 
#df_filt2 <- df[keep2_rows, ]
df_filt2 <- df_filtered[keep2_rows, ]
rownames(expr_filt2) <- df_filt2$Accession
rownames(df_filt2) <- df_filt2$Accession

# Condition KIF5C Stim x Ctrl

kif5c_cols <- grep("KIF5C_Stim|KIF5C_CTRL", colnames(expr), value = TRUE) 
expr_kif5c <- expr[, kif5c_cols]


keep3 <- lapply(levels(group3), function(g) {
  idx <- which(group3 == g)
  rowSums(!is.na(expr[, idx, drop = FALSE])) >= 2
})

keep3_rows <- Reduce("&", keep3)

expr_filt3 <- expr_kif5c[keep3_rows, ] 
#df_filt3 <- df[keep3_rows, ]
df_filt3 <- df_filtered[keep3_rows, ]
rownames(expr_filt3) <- df_filt3$Accession
rownames(df_filt3) <- df_filt3$Accession

# Condition 4: 2 x 2 structure
# Condition: 2x2 (BICD2_STIM, BICD2_CTRL, KIF5C_STIM, KIF5C_CTRL)
twobytwo_cols <- grep("BICD2_Stim|BICD2_CTRL|KIF5C_Stim|KIF5C_CTRL",
                      colnames(expr), value = TRUE)
expr_twobytwo <- expr[, twobytwo_cols]

keep_twobytwo <- lapply(levels(group_global), function(g) {
  idx <- which(group_global == g)
  rowSums(!is.na(expr[, idx, drop = FALSE])) >= 2
})

keep_twobytwo_rows <- Reduce("&", keep_twobytwo)

expr_filt_twobytwo <- expr_twobytwo[keep_twobytwo_rows, ]
df_filt_twobytwo   <- df[keep_twobytwo_rows, ]

rownames(expr_filt_twobytwo) <- df_filt_twobytwo$Accession
rownames(df_filt_twobytwo)   <- df_filt_twobytwo$Accession

###############################################
### 5. Build design matrix for limma
###############################################

# Model without intercept (each group gets its own coefficient)
# Condition Stim X Stim
design1 <- model.matrix(~0 + group1)
colnames(design1) <- levels(group1)

# Condition Bicd2 Stim x Ctrl
design2 <- model.matrix(~0 + group2)
colnames(design2) <- levels(group2)

# Condition KIF5C Stim x Ctrl
design3 <- model.matrix(~0 + group3)
colnames(design3) <- levels(group3)

# Condition 2 x 2
design4 <- model.matrix(~0 + group_global)
colnames(design4) <- levels(group_global)

###############################################
### 6. Define contrast of interest
###    Example: BICD2 Stimulated vs BICD2 Control
###############################################
# Condition Stim X Stim

contrast1 <- makeContrasts(
  KIF5C_vs_BICD2 = KIF5C_STIM - BICD2_STIM,
  levels = design1
)

# Condition Bicd2 Stim x Ctrl
contrast2 <- makeContrasts(
  CTRL_vs_STIM = BICD2_CTRL - BICD2_STIM,
  levels = design2
)


# Condition KIF5C Stim x Ctrl
contrast3 <- makeContrasts(
  CTRL_vs_STIM = KIF5C_CTRL - KIF5C_STIM,
  levels = design3
)

# Condition 2 x 2: all 4 contrasts to do the analysis
contrast_BICD2 <- makeContrasts(
  BICD2_STIM - BICD2_CTRL,
  levels = design4
)

contrast_KIF5C <- makeContrasts(
  KIF5C_STIM - KIF5C_CTRL,
  levels = design4
)

contrast_stim_stim <- makeContrasts(
  KIF5C_STIM - BICD2_STIM,
  levels = design4
)

contrast_interaction <- makeContrasts(
  (KIF5C_STIM - KIF5C_CTRL) - (BICD2_STIM - BICD2_CTRL),
  levels = design4
)



###############################################
### 7. Fit limma linear model
###############################################
# Condition Stim X Stim

fit1_stim <- lmFit(expr_filt1, design1)      # Fit group means
fit2_stim <- contrasts.fit(fit1_stim, contrast1) # Apply contrast
fit3_stim <- eBayes(fit2_stim)                  # Empirical Bayes shrinkage

# Condition Bicd2 Stim x Ctr
fit1_bicd2 <- lmFit(expr_filt2, design2)      # Fit group means
fit2_bicd2 <- contrasts.fit(fit1_bicd2, contrast2) # Apply contrast
fit3_bicd2 <- eBayes(fit2_bicd2)                  # Empirical Bayes shrinkage

# Condition KIF5C Stim x Ctrl
fit1_kif5c <- lmFit(expr_filt3, design3)      # Fit group means
fit2_kif5c <- contrasts.fit(fit1_kif5c, contrast3) # Apply contrast
fit3_kif5c <- eBayes(fit2_kif5c)                  # Empirical Bayes shrinkage

# Condition GLobal
fit1_global <- lmFit(expr_filt_twobytwo, design4)      # Fit group means
fit2_global <- contrasts.fit(fit1_global, contrast_interaction) # Apply contrast
fit3_global <- eBayes(fit2_global)                  # Empirical Bayes shrinkage

###############################################
### 8. Add PSM counts for DEqMS variance modeling
###############################################

# Proteome Discoverer provides global PSM counts per protein 
# These do not change regardless of setup
fit3_stim$count <- df_filt1$`# PSMs`
fit3_bicd2$count <- df_filt2$`# PSMs`
fit3_kif5c$count <- df_filt3$`# PSMs`
fit3_global$count <- df_filt_twobytwo$`# PSMs`

###############################################
### 9. Run DEqMS variance modeling
###############################################

fit4_stim <- spectraCounteBayes(fit3_stim)
fit4_bicd2 <- spectraCounteBayes(fit3_bicd2)
fit4_kif5c <- spectraCounteBayes(fit3_kif5c)
fit4_global <- spectraCounteBayes(fit3_global)

# fit4 now contains DEqMS-adjusted statistics

###############################################
### 10. Plot Variance dependence
###############################################

# Condition Stim X Stim
#pdf("deqms_stim_variance_plot_1.pdf")
pdf("deqms_stim_variance_plot_above_1.pdf")
VarianceScatterplot(fit4_stim, main="Variance model", xlab="peptide count + 1")
dev.off()

# Condition Bicd2 Stim x Ctr
#pdf("deqms_BICD2_variance_plot_1.pdf")
pdf("deqms_BICD2_variance_plot_above_1.pdf")
VarianceScatterplot(fit4_bicd2, main="Variance model", xlab="peptide count + 1")
dev.off()

# Condition KIF5C Stim x Ctrl
#pdf("deqms_KIF5C_variance_plot_1.pdf")
pdf("deqms_KIF5C_variance_plot_above_1.pdf")
VarianceScatterplot(fit4_kif5c, main="Variance model", xlab="peptide count + 1")
dev.off()

# Condition KIF5C Stim x Ctrl
#pdf("deqms_KIF5C_variance_plot_1.pdf")
pdf("deqms_two_factorial_variance_plot.pdf")
VarianceScatterplot(fit4_global, main="Variance model", xlab="peptide count + 1")
dev.off()

###############################################
### 11. Build Universe and rank
###############################################

# Extract DEqMS results
res_stim  <- outputResult(fit4_stim,  coef = 1)
res_bicd2 <- outputResult(fit4_bicd2, coef = 1)
res_kif5c <- outputResult(fit4_kif5c, coef = 1)
res_global <- outputResult(fit4_global, coef = 1)


id_map_global <- bitr(
  rownames(res_global),        # use rownames, not names()
  fromType = "UNIPROT",
  toType   = "SYMBOL",
  OrgDb    = org.Hs.eg.db
)

res_global$symbol <- id_map_global$SYMBOL[
  match(rownames(res_global), id_map_global$UNIPROT)
]



write.csv(res_stim,  "Stim_vs_stim_totalDeqMS_output_2.csv")
write.csv(res_bicd2, "Bicd2_stim_vs_CTRl_totalDeqMS_output.csv")
write.csv(res_kif5c, "KIF5C_stim_vs_CTRl_totalDeqMS_output.csv")
write.csv(res_global, "two_factorial_totalDeqMS_output_with_symbol.csv")


# Sort by DEqMS adjusted p-value
res_stim  <- res_stim[order(res_stim$sca.adj.pval), ]
res_bicd2 <- res_bicd2[order(res_bicd2$sca.adj.pval), ]
res_kif5c <- res_kif5c[order(res_kif5c$adj.P.Val), ]
res_global <- res_global[order(res_global$sca.adj.pval), ]

# -------------------------------
# Helper: build a clean ranking vector
# -------------------------------
build_rank <- function(res) {
  x <- res$sca.t
  #x <- res$t
  names(x) <- rownames(res)
  
  # Remove non-finite values
  x <- x[is.finite(x)]
  
  # Remove duplicate names (keep first occurrence)
  x <- x[!duplicated(names(x))]
  
  # Sort decreasing (GSEA requirement)
  x <- sort(x, decreasing = TRUE)
  
  return(x)
}

# Build ranking vectors
geneList_stim  <- build_rank(res_stim)
geneList_bicd2 <- build_rank(res_bicd2)
geneList_kif5c <- build_rank(res_kif5c)
geneList_global <- build_rank(res_global)

###############################################
### 12. Build Universe and rank based on RAW
###############################################

# Contrast 1: Stim vs Stim
ratio_col_stim  <- "Abundance Ratio: (KIF5C_Stim_RPE) / (BICD2_Stim_RPE)"
padj_col_stim   <- "Abundance Ratio Adj. P-Value: (KIF5C_Stim_RPE) / (BICD2_Stim_RPE)"

# Contrast 2: BICD2  stim vs ctrl
ratio_col_bicd2 <- "Abundance Ratio: (BICD2_Stim_RPE) / (BICD2_CTRL_RPE)"
padj_col_bicd2  <- "Abundance Ratio Adj. P-Value: (BICD2_Stim_RPE) / (BICD2_CTRL_RPE)"

# Contrast 3: KIF5C stim vs ctrl
ratio_col_kif5c <- "Abundance Ratio: (KIF5C_Stim_RPE) / (KIF5C_CTRL_RPE)"
padj_col_kif5c  <- "Abundance Ratio Adj. P-Value: (KIF5C_Stim_RPE) / (KIF5C_CTRL_RPE)"


# Condition Stim X Stim
ratio_stim <- df[[ratio_col_stim]]
padj_stim  <- df[[padj_col_stim]]

rank_df_stim_raw <- data.frame(
  id     = df$Accession,
  stat   = -log10(padj_stim),
  log2FC = log2(ratio_stim)
)

rank_df_stim_raw <- rank_df_stim_raw[is.finite(rank_df_stim_raw$stat), ]

geneList_stim_raw <- rank_df_stim_raw$stat
names(geneList_stim_raw) <- rank_df_stim_raw$id   # UniProt accessions

res_stim_raw <- data.frame(
  logFC = rank_df_stim_raw$log2FC,
  stat  = rank_df_stim_raw$stat,
  pval  = 10^(-rank_df_stim_raw$stat),
  padj  = 10^(-rank_df_stim_raw$stat),
  row.names = rank_df_stim_raw$id,
  stringsAsFactors = FALSE
)


# Condition Bicd2 stim x ctrl
ratio_bicd2 <- df[[ratio_col_bicd2]]
padj_bicd2  <- df[[padj_col_bicd2]]

rank_df_bicd2_raw <- data.frame(
  id     = df$Accession,
  stat   = -log10(padj_bicd2),
  log2FC = log2(ratio_bicd2)
)

rank_df_bicd2_raw <- rank_df_bicd2_raw[is.finite(rank_df_bicd2_raw$stat), ]

geneList_bicd2_raw <- rank_df_bicd2_raw$stat
names(geneList_bicd2_raw) <- rank_df_bicd2_raw$id   # UniProt accessions

res_bicd2_raw <- data.frame(
  logFC = rank_df_bicd2_raw$log2FC,
  stat  = rank_df_bicd2_raw$stat,
  pval  = 10^(-rank_df_bicd2_raw$stat),
  padj  = 10^(-rank_df_bicd2_raw$stat),
  row.names = rank_df_bicd2_raw$id,
  stringsAsFactors = FALSE
)


# Condition KIF5C stim x ctrl
ratio_kif5c <- df[[ratio_col_kif5c]]
padj_kif5c  <- df[[padj_col_kif5c]]

rank_df_kif5c_raw <- data.frame(
  id     = df$Accession,
  stat   = -log10(padj_kif5c),
  log2FC = log2(ratio_kif5c)
)

rank_df_kif5c_raw <- rank_df_kif5c_raw[is.finite(rank_df_kif5c_raw$stat), ]

geneList_kif5c_raw <- rank_df_kif5c_raw$stat
names(geneList_kif5c_raw) <- rank_df_kif5c_raw$id   # UniProt accessions

res_kif5c_raw <- data.frame(
  logFC = rank_df_kif5c_raw$log2FC,
  stat  = rank_df_kif5c_raw$stat,
  pval  = 10^(-rank_df_kif5c_raw$stat),
  padj  = 10^(-rank_df_kif5c_raw$stat),
  row.names = rank_df_kif5c_raw$id,
  stringsAsFactors = FALSE
)

###############################################
### 12B. Build Universe and rank based on RAW filtered
###############################################

# Contrast 1: Stim vs Stim
ratio_col_stim  <- "Abundance Ratio: (KIF5C_Stim_RPE) / (BICD2_Stim_RPE)"
padj_col_stim   <- "Abundance Ratio Adj. P-Value: (KIF5C_Stim_RPE) / (BICD2_Stim_RPE)"

# Contrast 2: BICD2  stim vs ctrl
ratio_col_bicd2 <- "Abundance Ratio: (BICD2_Stim_RPE) / (BICD2_CTRL_RPE)"
padj_col_bicd2  <- "Abundance Ratio Adj. P-Value: (BICD2_Stim_RPE) / (BICD2_CTRL_RPE)"

# Contrast 3: KIF5C stim vs ctrl
ratio_col_kif5c <- "Abundance Ratio: (KIF5C_Stim_RPE) / (KIF5C_CTRL_RPE)"
padj_col_kif5c  <- "Abundance Ratio Adj. P-Value: (KIF5C_Stim_RPE) / (KIF5C_CTRL_RPE)"


# Condition Stim X Stim
ratio_stim <- df_filtered[[ratio_col_stim]]
padj_stim  <- df_filtered[[padj_col_stim]]

rank_df_stim_raw <- data.frame(
  id     = df_filtered$Accession,
  stat   = -log10(padj_stim),
  log2FC = log2(ratio_stim)
)

rank_df_stim_raw <- rank_df_stim_raw[is.finite(rank_df_stim_raw$stat), ]

geneList_stim_raw <- rank_df_stim_raw$stat
names(geneList_stim_raw) <- rank_df_stim_raw$id   # UniProt accessions

res_stim_raw <- data.frame(
  logFC = rank_df_stim_raw$log2FC,
  stat  = rank_df_stim_raw$stat,
  pval  = 10^(-rank_df_stim_raw$stat),
  padj  = 10^(-rank_df_stim_raw$stat),
  row.names = rank_df_stim_raw$id,
  stringsAsFactors = FALSE
)


# Condition Bicd2 stim x ctrl
ratio_bicd2 <- df_filtered[[ratio_col_bicd2]]
padj_bicd2  <- df_filtered[[padj_col_bicd2]]

rank_df_bicd2_raw <- data.frame(
  id     = df_filtered$Accession,
  stat   = -log10(padj_bicd2),
  log2FC = log2(ratio_bicd2)
)

rank_df_bicd2_raw <- rank_df_bicd2_raw[is.finite(rank_df_bicd2_raw$stat), ]

geneList_bicd2_raw <- rank_df_bicd2_raw$stat
names(geneList_bicd2_raw) <- rank_df_bicd2_raw$id   # UniProt accessions

res_bicd2_raw <- data.frame(
  logFC = rank_df_bicd2_raw$log2FC,
  stat  = rank_df_bicd2_raw$stat,
  pval  = 10^(-rank_df_bicd2_raw$stat),
  padj  = 10^(-rank_df_bicd2_raw$stat),
  row.names = rank_df_bicd2_raw$id,
  stringsAsFactors = FALSE
)


# Condition KIF5C stim x ctrl
ratio_kif5c <- df_filtered[[ratio_col_kif5c]]
padj_kif5c  <- df_filtered[[padj_col_kif5c]]

rank_df_kif5c_raw <- data.frame(
  id     = df_filtered$Accession,
  stat   = -log10(padj_kif5c),
  log2FC = log2(ratio_kif5c)
)

rank_df_kif5c_raw <- rank_df_kif5c_raw[is.finite(rank_df_kif5c_raw$stat), ]

geneList_kif5c_raw <- rank_df_kif5c_raw$stat
names(geneList_kif5c_raw) <- rank_df_kif5c_raw$id   # UniProt accessions

res_kif5c_raw <- data.frame(
  logFC = rank_df_kif5c_raw$log2FC,
  stat  = rank_df_kif5c_raw$stat,
  pval  = 10^(-rank_df_kif5c_raw$stat),
  padj  = 10^(-rank_df_kif5c_raw$stat),
  row.names = rank_df_kif5c_raw$id,
  stringsAsFactors = FALSE
)

###############################################
### 13. Sanity Check
###############################################
# Distribution of ranked data
pdf("deqms_distribution_scatter.pdf")
ord <- order(res$sca.t)
plot(
  res$sca.t[ord],
  pch = 16, cex = 0.6,
  main = "Distribution of DEqMS-scaled t-statistics",
  xlab = "Rank",
  ylab = "sca.t"
)
dev.off()

###############################################
### 14. GSEA gene_set
###############################################
library(msigdbr)
library(dplyr)

# Choose MSigDB category
# Options:
#   "H"   – Hallmark
#   "C1"  – Positional
#   "C2"  – Curated (KEGG, Reactome, BioCarta, etc.)
#   "C3"  – Regulatory (motifs, miRNA, TF targets)
#   "C4"  – Computational
#   "C5"  – GO (BP, MF, CC)
#   "C6"  – Oncogenic signatures
#   "C7"  – Immunologic signatures
#   "C8"  – Cell type signatures
#   "C9"  – COVID‑19 signatures

msig_category <- "C2"        # GO collections
msig_subcat   <- "CP:REACTOME"     # choose BP, MF, or CC

gene_sets_df <- msigdbr(
  species  = "Homo sapiens",
  category = msig_category,
  subcategory = msig_subcat
)

gene_sets <- split(gene_sets_df$gene_symbol, gene_sets_df$gs_name)


###############################################
### 15. Convert Assension names to proteins
###############################################
library(clusterProfiler)
library(org.Hs.eg.db)

# Condition Stim X Stim

# 1. Map UniProt → SYMBOL
id_map_stim <- bitr(
  names(geneList_stim),
  fromType = "UNIPROT",
  toType   = "SYMBOL",
  OrgDb    = org.Hs.eg.db
)

id_map_stim_raw <- bitr(
  names(geneList_stim_raw),
  fromType = "UNIPROT",
  toType   = "SYMBOL",
  OrgDb    = org.Hs.eg.db
)

# 2. Build UniProt-indexed dataframe
rank_df_uniprot_stim <- data.frame(
  UNIPROT = names(geneList_stim),
  stat    = geneList_stim,
  
  stringsAsFactors = FALSE
)

rank_df_uniprot_stim_raw <- data.frame(
  UNIPROT = names(geneList_stim_raw),
  stat    = geneList_stim_raw,
  stringsAsFactors = FALSE
)

# 3. Merge mapping
rank_df2_stim <- merge(rank_df_uniprot_stim, id_map_stim, by = "UNIPROT")
rank_df2_stim_raw <- merge(rank_df_uniprot_stim_raw, id_map_stim_raw, by = "UNIPROT")

# 4. Build SYMBOL-indexed ranking vector
geneList_stim_symbol <- rank_df2_stim$stat
names(geneList_stim_symbol) <- rank_df2_stim$SYMBOL
geneList_stim_symbol <- sort(geneList_stim_symbol, decreasing = TRUE)

# ---- REQUIRED FIX: remove duplicate SYMBOLs ----
geneList_stim_symbol <- tapply(
  geneList_stim_symbol,
  names(geneList_stim_symbol),
  max
)
geneList_stim_symbol <- sort(unlist(geneList_stim_symbol), decreasing = TRUE)
# ------------------------------------------------

geneList_stim_raw_symbol <- rank_df2_stim_raw$stat
names(geneList_stim_raw_symbol) <- rank_df2_stim_raw$SYMBOL
geneList_stim_raw_symbol <- sort(geneList_stim_raw_symbol, decreasing = TRUE)

# ---- REQUIRED FIX: remove duplicate SYMBOLs ----
geneList_stim_raw_symbol <- tapply(
  geneList_stim_raw_symbol,
  names(geneList_stim_raw_symbol),
  max
)
geneList_stim_raw_symbol <- sort(unlist(geneList_stim_raw_symbol), decreasing = TRUE)
# ------------------------------------------------



# Contrast 2: BICD2 stim vs ctrl

# 1. Map UniProt → SYMBOL
id_map_bicd2 <- bitr(
  names(geneList_bicd2),
  fromType = "UNIPROT",
  toType   = "SYMBOL",
  OrgDb    = org.Hs.eg.db
)

id_map_bicd2_raw <- bitr(
  names(geneList_bicd2_raw),
  fromType = "UNIPROT",
  toType   = "SYMBOL",
  OrgDb    = org.Hs.eg.db
)

# 2. Build UniProt-indexed dataframe
rank_df_uniprot_bicd2 <- data.frame(
  UNIPROT = names(geneList_bicd2),
  stat    = geneList_bicd2,
  stringsAsFactors = FALSE
)

rank_df_uniprot_bicd2_raw <- data.frame(
  UNIPROT = names(geneList_bicd2_raw),
  stat    = geneList_bicd2_raw,
  stringsAsFactors = FALSE
)

# 3. Merge mapping
rank_df2_bicd2 <- merge(rank_df_uniprot_bicd2, id_map_bicd2, by = "UNIPROT")
rank_df2_bicd2_raw <- merge(rank_df_uniprot_bicd2_raw, id_map_bicd2_raw, by = "UNIPROT")

# 4. Build SYMBOL-indexed ranking vector
geneList_bicd2_symbol <- rank_df2_bicd2$stat
names(geneList_bicd2_symbol) <- rank_df2_bicd2$SYMBOL
geneList_bicd2_symbol <- sort(geneList_bicd2_symbol, decreasing = TRUE)

# ---- REQUIRED FIX ----
geneList_bicd2_symbol <- tapply(
  geneList_bicd2_symbol,
  names(geneList_bicd2_symbol),
  max
)
geneList_bicd2_symbol <- sort(unlist(geneList_bicd2_symbol), decreasing = TRUE)
# -----------------------

geneList_bicd2_raw_symbol <- rank_df2_bicd2_raw$stat
names(geneList_bicd2_raw_symbol) <- rank_df2_bicd2_raw$SYMBOL
geneList_bicd2_raw_symbol <- sort(geneList_bicd2_raw_symbol, decreasing = TRUE)

# ---- REQUIRED FIX ----
geneList_bicd2_raw_symbol <- tapply(
  geneList_bicd2_raw_symbol,
  names(geneList_bicd2_raw_symbol),
  max
)
geneList_bicd2_raw_symbol <- sort(unlist(geneList_bicd2_raw_symbol), decreasing = TRUE)
# -----------------------



# Contrast 3: KIF5C stim vs ctrl

# 1. Map UniProt → SYMBOL
id_map_kif5c <- bitr(
  names(geneList_kif5c),
  fromType = "UNIPROT",
  toType   = "SYMBOL",
  OrgDb    = org.Hs.eg.db
)

id_map_kif5c_raw <- bitr(
  names(geneList_kif5c_raw),
  fromType = "UNIPROT",
  toType   = "SYMBOL",
  OrgDb    = org.Hs.eg.db
)

# 2. Build UniProt-indexed dataframe
rank_df_uniprot_kif5c <- data.frame(
  UNIPROT = names(geneList_kif5c),
  stat    = geneList_kif5c,
  stringsAsFactors = FALSE
)

rank_df_uniprot_kif5c_raw <- data.frame(
  UNIPROT = names(geneList_kif5c_raw),
  stat    = geneList_kif5c_raw,
  stringsAsFactors = FALSE
)

# 3. Merge mapping
rank_df2_kif5c <- merge(rank_df_uniprot_kif5c, id_map_kif5c, by = "UNIPROT")
rank_df2_kif5c_raw <- merge(rank_df_uniprot_kif5c_raw, id_map_kif5c_raw, by = "UNIPROT")

# 4. Build SYMBOL-indexed ranking vector
geneList_kif5c_symbol <- rank_df2_kif5c$stat
names(geneList_kif5c_symbol) <- rank_df2_kif5c$SYMBOL
geneList_kif5c_symbol <- sort(geneList_kif5c_symbol, decreasing = TRUE)

# ---- REQUIRED FIX ----
geneList_kif5c_symbol <- tapply(
  geneList_kif5c_symbol,
  names(geneList_kif5c_symbol),
  max
)
geneList_kif5c_symbol <- sort(unlist(geneList_kif5c_symbol), decreasing = TRUE)
# -----------------------

geneList_kif5c_raw_symbol <- rank_df2_kif5c_raw$stat
names(geneList_kif5c_raw_symbol) <- rank_df2_kif5c_raw$SYMBOL
geneList_kif5c_raw_symbol <- sort(geneList_kif5c_raw_symbol, decreasing = TRUE)

# ---- REQUIRED FIX ----
geneList_kif5c_raw_symbol <- tapply(
  geneList_kif5c_raw_symbol,
  names(geneList_kif5c_raw_symbol),
  max
)
geneList_kif5c_raw_symbol <- sort(unlist(geneList_kif5c_raw_symbol), decreasing = TRUE)


# 2 X 2 comparison
# 1. Map UniProt → SYMBOL
id_map_global <- bitr(
  names(geneList_global),
  fromType = "UNIPROT",
  toType   = "SYMBOL",
  OrgDb    = org.Hs.eg.db
)

# 2. Build UniProt-indexed dataframe
rank_df_uniprot_global <- data.frame(
  UNIPROT = names(geneList_global),
  stat    = geneList_global,
  stringsAsFactors = FALSE
)

# 3. Merge mapping
rank_df2_global <- merge(rank_df_uniprot_global, id_map_global, by = "UNIPROT")

# 4. Build SYMBOL-indexed ranking vector
geneList_global_symbol <- rank_df2_global$stat
names(geneList_global_symbol) <- rank_df2_global$SYMBOL
geneList_global_symbol <- sort(geneList_global_symbol, decreasing = TRUE)

geneList_global_symbol <- tapply(
  geneList_global_symbol,
  names(geneList_global_symbol),
  max
)
geneList_global_symbol <- sort(unlist(geneList_global_symbol), decreasing = TRUE)


###############################################
### 16. Run GSEA
###############################################
library(fgsea)

fgsea_res_stim <- fgsea(
  pathways = gene_sets,
  stats    = geneList_stim_symbol,
  minSize  = 10,
  maxSize  = 500
)

# ---- Raw version ----
 fgsea_res_stim_raw <- fgsea(
   pathways = gene_sets,
   stats    = geneList_stim_raw_symbol,  # <-- RAW SYMBOL-indexed vector
   minSize  = 10,
   maxSize  = 500
 )

# BICD2 stim vs ctrl

fgsea_res_bicd2 <- fgsea(
  pathways = gene_sets,
  stats    = geneList_bicd2_symbol,
  minSize  = 10,
  maxSize  = 500
)

# ---- Raw version ----
 fgsea_res_bicd2_raw <- fgsea(
   pathways = gene_sets,
   stats    = geneList_bicd2_raw_symbol,
   minSize  = 10,
   maxSize  = 500
 )

# KIF5C stim vs ctrl

fgsea_res_kif5c <- fgsea(
  pathways = gene_sets,
  stats    = geneList_kif5c_symbol,
  minSize  = 10,
  maxSize  = 500
)

# ---- Raw version ----
 fgsea_res_kif5c_raw <- fgsea(
   pathways = gene_sets,
   stats    = geneList_kif5c_raw_symbol,
   minSize  = 10,
   maxSize  = 500
 )

# 2 x 2

fgsea_res_global <- fgsea(
  pathways = gene_sets,
  stats    = geneList_global_symbol,
  minSize  = 10,
  maxSize  = 500
)

###############################################
### 17. Identify enriched pathways
###############################################

fgsea_res_stim <- fgsea_res_stim[order(fgsea_res_stim$padj), ]

up_stim   <- fgsea_res_stim[fgsea_res_stim$NES > 0 & fgsea_res_stim$padj < 0.05, ]
down_stim <- fgsea_res_stim[fgsea_res_stim$NES < 0 & fgsea_res_stim$padj < 0.05, ]

# ---- Raw ----
 fgsea_res_stim_raw <- fgsea_res_stim_raw[order(fgsea_res_stim_raw$padj), ]

 up_stim_raw   <- fgsea_res_stim_raw[fgsea_res_stim_raw$NES > 0 & fgsea_res_stim_raw$padj < 0.05, ]
 down_stim_raw <- fgsea_res_stim_raw[fgsea_res_stim_raw$NES < 0 & fgsea_res_stim_raw$padj < 0.05, ]


# BICD2 stim v ctrl


fgsea_res_bicd2 <- fgsea_res_bicd2[order(fgsea_res_bicd2$padj), ]

up_bicd2   <- fgsea_res_bicd2[fgsea_res_bicd2$NES > 0 & fgsea_res_bicd2$padj < 0.05, ]
down_bicd2 <- fgsea_res_bicd2[fgsea_res_bicd2$NES < 0 & fgsea_res_bicd2$padj < 0.05, ]

# ---- Raw ----
 fgsea_res_bicd2_raw <- fgsea_res_bicd2_raw[order(fgsea_res_bicd2_raw$padj), ]

 up_bicd2_raw   <- fgsea_res_bicd2_raw[fgsea_res_bicd2_raw$NES > 0 & fgsea_res_bicd2_raw$padj < 0.05, ]
 down_bicd2_raw <- fgsea_res_bicd2_raw[fgsea_res_bicd2_raw$NES < 0 & fgsea_res_bicd2_raw$padj < 0.05, ]

# KIF5C stim v ctrl


fgsea_res_kif5c <- fgsea_res_kif5c[order(fgsea_res_kif5c$padj), ]

up_kif5c   <- fgsea_res_kif5c[fgsea_res_kif5c$NES > 0 & fgsea_res_kif5c$padj < 0.05, ]
down_kif5c <- fgsea_res_kif5c[fgsea_res_kif5c$NES < 0 & fgsea_res_kif5c$padj < 0.05, ]

# ---- Raw ----
 fgsea_res_kif5c_raw <- fgsea_res_kif5c_raw[order(fgsea_res_kif5c_raw$padj), ]

 up_kif5c_raw   <- fgsea_res_kif5c_raw[fgsea_res_kif5c_raw$NES > 0 & fgsea_res_kif5c_raw$padj < 0.05, ]
 down_kif5c_raw <- fgsea_res_kif5c_raw[fgsea_res_kif5c_raw$NES < 0 & fgsea_res_kif5c_raw$padj < 0.05, ]

# 2 x 2
 fgsea_res_global <- fgsea_res_global[order(fgsea_res_global$padj), ]
 
 up_global   <- fgsea_res_global[fgsea_res_global$NES > 0 & fgsea_res_global$padj < 0.05, ]
 down_global <- fgsea_res_global[fgsea_res_global$NES < 0 & fgsea_res_global$padj < 0.05, ]
 

###############################################
### 18A. Export CSVs
###############################################

# Contrast 1: Stim vs Stim

up_stim$direction   <- "Up"
down_stim$direction <- "Down"

combined_pathways_stim <- rbind(up_stim, down_stim)
combined_pathways_stim <- combined_pathways_stim[order(combined_pathways_stim$padj), ]

combined_pathways_stim$leadingEdge <- sapply(
  combined_pathways_stim$leadingEdge,
  function(x) paste(x, collapse = ",")
)

write.csv(
  combined_pathways_stim,
  file = "fgsea_significantly_regulated_stim_pathways_pid.csv",
  row.names = FALSE
)

# Contrast 2: BICD2  stim vs ctrl

up_bicd2$direction   <- "Up"
down_bicd2$direction <- "Down"

combined_pathways_bicd2 <- rbind(up_bicd2, down_bicd2)
combined_pathways_bicd2 <- combined_pathways_bicd2[order(combined_pathways_bicd2$padj), ]

combined_pathways_bicd2$leadingEdge <- sapply(
  combined_pathways_bicd2$leadingEdge,
  function(x) paste(x, collapse = ",")
)

write.csv(
  combined_pathways_bicd2,
  file = "fgsea_significantly_regulated_bicd2_pathways.csv",
  row.names = FALSE
)


# Contrast 3: KIF5C stim vs ctrl

up_kif5c$direction   <- "Up"
down_kif5c$direction <- "Down"

combined_pathways_kif5c <- rbind(up_kif5c, down_kif5c)
combined_pathways_kif5c <- combined_pathways_kif5c[order(combined_pathways_kif5c$padj), ]

combined_pathways_kif5c$leadingEdge <- sapply(
  combined_pathways_kif5c$leadingEdge,
  function(x) paste(x, collapse = ",")
)

write.csv(
  combined_pathways_kif5c,
  file = "fgsea_significantly_regulated_kif5c_pathways.csv",
  row.names = FALSE
)

# Contrast 4: 2 x 2
up_global$direction   <- "Up"
down_global$direction <- "Down"

combined_pathways_global <- rbind(up_global, down_global)
combined_pathways_global <- combined_pathways_global[order(combined_pathways_global$padj), ]

combined_pathways_global$leadingEdge <- sapply(
  combined_pathways_global$leadingEdge,
  function(x) paste(x, collapse = ",")
)

write.csv(
  combined_pathways_global,
  file = "fgsea_significantly_regulated_global_pathways_pid.csv",
  row.names = FALSE
)



###############################################
### 19. Post-analysis Volcanos 1 by 1 by 1
###############################################
# Canonical volcano plot function

plot_volcano <- function(res_df, map_df, title, outfile) {
  
  # Merge DEqMS results with SYMBOL mapping
  volc <- merge(
    res_df,
    map_df[, c("UNIPROT", "SYMBOL")],
    by.x = "row.names",
    by.y = "UNIPROT",
    all.x = TRUE
  )
  colnames(volc)[1] <- "UNIPROT"
  
  # Compute -log10(p)
  volc$neglog10p <- -log10(volc$sca.P.Value)
  
  # Apply cutoffs
  logfc_cutoff <- 2
  p_cutoff <- 0.05
  
  volc$significant <- with(
    volc,
    abs(logFC) >= logfc_cutoff & sca.adj.pval < p_cutoff
  )
  
  # Label only significant points
  volc$label <- ifelse(volc$significant, volc$SYMBOL, NA)
  
  # Plot
  pdf(outfile)
  print(
    ggplot(volc, aes(x = logFC, y = neglog10p)) +
      geom_point(aes(color = significant), alpha = 0.6) +
      scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "firebrick")) +
      geom_text_repel(
        aes(label = label),
        size = 3,
        na.rm = TRUE
      ) +
      geom_hline(yintercept = -log10(p_cutoff), linetype = "dashed") +
      geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff), linetype = "dashed") +
      theme_classic() +
      labs(
        title = title,
        x = "log2 Fold Change",
        y = "-log10(DEqMS p-value)"
      )
  )
  dev.off()
}

# Contrast 1: Stim vs Stim

# Processed
plot_volcano(
  res_df = res_stim,
  map_df = rank_df2_stim,
  title  = "Volcano Plot — STIM vs STIM",
  outfile = "volcano_stim_processed.pdf"
)

# Raw version
plot_volcano(
  res_df = res_stim,
  map_df = rank_df2_stim,
  title  = "Volcano Plot — STIM vs STIM",
  outfile = "volcano_stim_universe.pdf"
)

# Contrast 2: BICD2  stim vs ctrl

# Processed
plot_volcano(
  res_df = res_bicd2,
  map_df = rank_df2_bicd2,
  title  = "Volcano Plot — BICD2 Stim vs Ctrl",
  outfile = "volcano_bicd2_processed.pdf"
)

# Full universe
plot_volcano(
  res_df = res_bicd2,
  map_df = rank_df2_bicd2,
  title  = "Volcano Plot — BICD2 Stim vs Ctrl",
  outfile = "volcano_bicd2_universe.pdf"
)

# Contrast 3: KIF5C stim vs ctrl

# Processed
plot_volcano(
  res_df = res_kif5c,
  map_df = rank_df2_kif5c,
  title  = "Volcano Plot — KIF5C Stim vs Ctrl",
  outfile = "volcano_kif5c_processed.pdf"
)

# Full universe
plot_volcano(
  res_df = res_kif5c,
  map_df = rank_df2_kif5c,
  title  = "Volcano Plot — KIF5C Stim vs Ctrl",
  outfile = "volcano_kif5c_full.pdf"
)

# Contrast 4: 2 v 2

plot_volcano(
  res_df = res_global,
  map_df = rank_df2_global,
  title  = "Volcano Plot — Kif5C(Stim - CTRL) - BICD2(Stim - Ctrl)",
  outfile = "volcano_global_full.pdf"
)


 plot_volcano_raw <- function(res_df, map_df, title, outfile) {
   
   # Merge raw results with SYMBOL mapping
   volc <- merge(
     res_df,
     map_df[, c("UNIPROT", "SYMBOL")],
     by.x = "row.names",
     by.y = "UNIPROT",
     all.x = TRUE
   )
   colnames(volc)[1] <- "UNIPROT"
   
   # Raw p-values are already in res_df$pval
   volc$neglog10p <- -log10(volc$pval)
   
   # Cutoffs
   logfc_cutoff <- 2
   p_cutoff     <- 0.05
   neglog10_cut <- -log10(p_cutoff)
   
   volc$significant <- with(
     volc,
     abs(logFC) >= logfc_cutoff & neglog10p >= neglog10_cut
   )
   
   volc$label <- ifelse(volc$significant, volc$SYMBOL, NA)
   
   pdf(outfile)
   print(
     ggplot(volc, aes(x = logFC, y = neglog10p)) +
       geom_point(aes(color = significant), alpha = 0.6) +
       scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "firebrick")) +
       geom_text_repel(
         aes(label = label),
         size = 3,
         na.rm = TRUE
       ) +
       geom_hline(yintercept = neglog10_cut, linetype = "dashed") +
       geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff), linetype = "dashed") +
       theme_classic() +
       labs(
         title = title,
         x = "log2 Fold Change (RAW ratios)",
         y = "-log10(PD adj. p-value)"
       )
   )
   dev.off()
 }

# Contrast 1: Stim vs Stim 
 plot_volcano_raw(
   res_df  = res_stim_raw,
   map_df  = rank_df2_stim_raw,
   title   = "Volcano Plot — STIM vs STIM (RAW)",
   outfile = "volcano_stim_raw.pdf"
 )
#filtered
 plot_volcano_raw(
   res_df  = res_stim_raw,
   map_df  = rank_df2_stim_raw,
   title   = "Volcano Plot — STIM vs STIM (RAW)",
   outfile = "volcano_stim_raw_filtered.pdf"
 )
 
 # Contrast 2: BICD2  stim vs ctrl
 plot_volcano_raw(
   res_df  = res_bicd2_raw,
   map_df  = rank_df2_bicd2_raw,
   title   = "Volcano Plot — BICD2 Stim vs Ctrl (RAW)",
   outfile = "volcano_bicd2_raw.pdf"
 )
 
#filtered 
 plot_volcano_raw(
   res_df  = res_bicd2_raw,
   map_df  = rank_df2_bicd2_raw,
   title   = "Volcano Plot — BICD2 Stim vs Ctrl (RAW)",
   outfile = "volcano_bicd2_raw_filtered.pdf"
 )
 
 # Contrast 3: KIF5C stim vs ctrl
 plot_volcano_raw(
   res_df  = res_kif5c_raw,
   map_df  = rank_df2_kif5c_raw,
   title   = "Volcano Plot — KIF5C Stim vs Ctrl (RAW)",
   outfile = "volcano_kif5c_raw.pdf"
 )
 
 # filtered
 plot_volcano_raw(
   res_df  = res_kif5c_raw,
   map_df  = rank_df2_kif5c_raw,
   title   = "Volcano Plot — KIF5C Stim vs Ctrl (RAW)",
   outfile = "volcano_kif5c_raw_filtred.pdf"
 )
 
###############################################
### 20. Build objects of specific pathways
###############################################

 library(msigdbr)
 library(dplyr)
 library(tibble)
 # Choose MSigDB category
 # Options:
 #   "H"   – Hallmark
 #   "C1"  – Positional
 #   "C2"  – Curated (KEGG, Reactome, BioCarta, etc.)
 #   "C3"  – Regulatory (motifs, miRNA, TF targets)
 #   "C4"  – Computational
 #   "C5"  – GO (BP, MF, CC)
 #   "C6"  – Oncogenic signatures
 #   "C7"  – Immunologic signatures
 #   "C8"  – Cell type signatures
 #   "C9"  – COVID‑19 signatures
 
 msig_category <- "C2"        # GO collections
 msig_subcat   <- "CP:KEGG_LEGACY"     # choose BP, MF, or CC
 
 gene_sets_df <- msigdbr(
   species  = "Homo sapiens",
   category = msig_category,
   subcategory = msig_subcat
 )
# Choose your favorite
 
 pathway_of_interest <- "GOCC_PROTON_TRANSPORTING_V_TYPE_ATPASE_COMPLEX"
 pathway_of_interest <-"GOBP_TORC1_SIGNALING"
 pathway_of_interest <-"GOBP_REGULATION_OF_VESICLE_SIZE"
 pathway_of_interest <-"GOCC_GOLGI_MEMBRANE"
 pathway_of_interest <-"GOBP_ENDOSOMAL_VESICLE_FUSION"
 pathway_of_interest <-"KEGG_GLYCOSAMINOGLYCAN_DEGRADATION"
 
 
 gene_sets <- gene_sets_df %>%
   group_by(gs_name) %>%
   summarise(genes = list(unique(gene_symbol))) %>%
   deframe()
 
 #GOCC_PROTON_TRANSPORTING_V_TYPE_ATPASE_COMPLEX
 pathway_of_interest <- "GOCC_PROTON_TRANSPORTING_V_TYPE_ATPASE_COMPLEX"
 members <- gene_sets[[pathway_of_interest]]
 write.csv(members,  "GOCC_PROTON_TRANSPORTING_V_TYPE_ATPASE_COMPLEX.csv")

 #GOCC_PROTON_TRANSPORTING_V_TYPE_ATPASE_COMPLEX
 pathway_of_interest <- "GOCC_GOLGI_MEMBRANE"
 members <- gene_sets[[pathway_of_interest]]
 write.csv(members,  "GOCC_GOLGI_MEMBRANE.csv")

 #GOBP_TORC1_SIGNALING
 pathway_of_interest <- "GOBP_TORC1_SIGNALING"
 members <- gene_sets[[pathway_of_interest]]
 write.csv(members,  "GOBP_TORC1_SIGNALING.csv")

 #GOBP_REGULATION_OF_VESICLE_SIZE
 pathway_of_interest <- "GOBP_REGULATION_OF_VESICLE_SIZE"
 members <- gene_sets[[pathway_of_interest]]
 write.csv(members,  "GOBP_REGULATION_OF_VESICLE_SIZE.csv")
 
 #GOBP_REGULATION_OF_VESICLE_SIZE
 pathway_of_interest <- "GOBP_ENDOSOMAL_VESICLE_FUSION"
 members <- gene_sets[[pathway_of_interest]]
 write.csv(members,  "GOBP_ENDOSOMAL_VESICLE_FUSION.csv")
 
 #GOBP_REGULATION_OF_VESICLE_SIZE
 pathway_of_interest <- "KEGG_GLYCOSAMINOGLYCAN_DEGRADATION"
 members <- gene_sets[[pathway_of_interest]]
 write.csv(members,  "KEGG_GLYCOSAMINOGLYCAN_DEGRADATION.csv")
 