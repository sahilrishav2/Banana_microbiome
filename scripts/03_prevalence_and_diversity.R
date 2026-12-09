suppressPackageStartupMessages({
  library(phyloseq)
  library(microbiome)
  library(ade4)
  library(dplyr)
})

# Load merged abundance matrix (rows = taxa/features, cols = Sample IDs) and metadata
rel  <- read.csv("data/modified_merged_rel_abundance.csv", row.names = 1, check.names = FALSE)
meta <- read.csv("data/metadata.csv", stringsAsFactors = FALSE)
stopifnot(identical(colnames(rel), meta$Sample))

# --- 1. Condition-specific prevalence filtering (>= 75% of samples in condition) ---
filter_by_prevalence <- function(mat, meta_df, cond_label, threshold = 0.75) {
  cols <- which(colnames(mat) %in% meta_df$Sample[meta_df$Condition == cond_label])
  prev <- rowSums(mat[, cols, drop = FALSE] > 0) / length(cols)
  mat[prev >= threshold, , drop = FALSE]
}

marker_normal  <- filter_by_prevalence(rel, meta, "Normal",  threshold = 0.75)
marker_disease <- filter_by_prevalence(rel, meta, "Disease", threshold = 0.75)

cat("Normal marker taxa (>=75%):", nrow(marker_normal), "\n")
cat("Disease marker taxa (>=75%):", nrow(marker_disease), "\n")

write.csv(marker_normal,  "results/marker_taxa_normal_75pct.csv")
write.csv(marker_disease, "results/marker_taxa_disease_75pct.csv")

# --- 2. Alpha diversity (Shannon & Simpson) via phyloseq ---
meta_ps <- meta
rownames(meta_ps) <- meta_ps$Sample
ps <- phyloseq(otu_table(as.matrix(rel), taxa_are_rows = TRUE), sample_data(meta_ps))

alpha_df <- estimate_richness(ps, measures = c("Shannon", "Simpson"))
alpha_df$Sample    <- rownames(alpha_df)
alpha_df$Condition <- meta$Condition
alpha_df$Study     <- meta$Study

kw_shannon_cond  <- kruskal.test(Shannon ~ Condition, data = alpha_df)
kw_simpson_cond  <- kruskal.test(Simpson ~ Condition, data = alpha_df)
kw_shannon_study <- kruskal.test(Shannon ~ Study,     data = alpha_df)
kw_simpson_study <- kruskal.test(Simpson ~ Study,     data = alpha_df)

print(kw_shannon_cond)
print(kw_simpson_cond)
print(kw_shannon_study)
print(kw_simpson_study)

# Within-study Wilcoxon tests & cross-study linear models (for studies with both conditions)
paired_studies <- c("Shen_2022", "Wang_2024")
sub_alpha <- subset(alpha_df, Study %in% paired_studies)
if (nrow(sub_alpha) > 0) {
  for (st in unique(sub_alpha$Study)) {
    d_st <- subset(sub_alpha, Study == st)
    cat("\nStudy:", st, "\n")
    print(wilcox.test(Shannon ~ Condition, data = d_st))
    print(wilcox.test(Simpson ~ Condition, data = d_st))
  }
  print(summary(lm(Shannon ~ Condition + Study, data = sub_alpha)))
  print(summary(lm(Simpson ~ Condition + Study, data = sub_alpha)))
}

# --- 3. Between-class PCA (ade4) with 999 Monte Carlo permutations ---
run_bca_test <- function(rel_mat, factor_vec, n_perm = 999, out_png = NULL, cols = NULL) {
  pca_res <- dudi.pca(t(as.matrix(rel_mat)), scannf = FALSE, nf = 5)
  grp     <- as.factor(factor_vec)
  bca_res <- bca(pca_res, grp, scan = FALSE)
  mc_test <- randtest(bca_res, nrepet = n_perm)

  if (!is.null(out_png)) {
    png(out_png, width = 6400, height = 4800, res = 600)
    s.class(pca_res$li, fac = grp, col = cols, clabel = 0, cpoint = 1.5)
    dev.off()
  }
  mc_test
}

cat("\n--- BCA: Region ---\n")
print(run_bca_test(rel, meta$Region, 999, "results/PCA_region_wise.png", c("brown4", "red1", "green1")))

cat("\n--- BCA: Banana Species / Variety ---\n")
print(run_bca_test(rel, meta$Variety, 999, "results/PCA_species_wise.png", c("lawngreen", "cyan2", "darkgoldenrod1", "brown1")))

cat("\n--- BCA: Condition (Normal vs Disease) ---\n")
print(run_bca_test(rel, meta$Condition, 999, "results/PCA_condition_wise.png", c("violetred1", "yellow2")))

# --- Optional: Genus aggregation & compositional transform helper ---
# df_genus <- read.table("data/ps1_ASVs_counts.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
# merged_genus <- aggregate(. ~ Genus, data = df_genus, FUN = mean)
# rownames(merged_genus) <- merged_genus$Genus
# merged_genus$Genus <- NULL
# rel_genus <- microbiome::transform(merged_genus, "compositional")
