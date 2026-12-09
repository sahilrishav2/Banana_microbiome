suppressPackageStartupMessages({
  library(vegan)
  library(limma)
  library(ANCOMBC)
})

rel  <- read.csv("data/modified_merged_rel_abundance.csv", row.names = 1, check.names = FALSE)
meta <- read.csv("data/metadata.csv", stringsAsFactors = FALSE)
stopifnot(identical(colnames(rel), meta$Sample))

# Samples x Taxa matrix for vegan
comm_rel <- t(as.matrix(rel))

# CLR transformation (pseudocount = half of smallest non-zero abundance)
nonzero_vals <- rel[rel > 0]
pseudo <- 0.5 * min(nonzero_vals)
clr_taxa_x_samp <- apply(rel + pseudo, 2, function(x) log(x) - mean(log(x)))
comm_clr <- t(clr_taxa_x_samp)

bray_dist <- vegdist(comm_rel, method = "bray")
aitc_dist <- dist(comm_clr, method = "euclidean")

# 1. PERMANOVA: Study & Condition (permutations restricted within Study)
set.seed(42)
perm_study <- how(blocks = meta$Study, nperm = 9999)
print(adonis2(bray_dist ~ Study + Condition, data = meta, permutations = perm_study))
print(adonis2(aitc_dist ~ Study + Condition, data = meta, permutations = perm_study))

# Dispersion check (betadisper)
print(permutest(betadisper(bray_dist, meta$Condition), permutations = 999))
print(permutest(betadisper(bray_dist, meta$Study),     permutations = 999))

# 2. Subset PERMANOVA: Studies containing both Normal and Disease samples
paired_studies <- c("Shen_2022", "Wang_2024")
idx_paired <- which(meta$Study %in% paired_studies)
if (length(idx_paired) > 0) {
  meta_p <- meta[idx_paired, , drop = FALSE]
  bray_p <- vegdist(comm_rel[idx_paired, , drop = FALSE], method = "bray")
  aitc_p <- dist(comm_clr[idx_paired, , drop = FALSE], method = "euclidean")
  perm_p <- how(blocks = meta_p$Study, nperm = 9999)
  print(adonis2(bray_p ~ Study + Condition, data = meta_p, permutations = perm_p))
  print(adonis2(aitc_p ~ Study + Condition, data = meta_p, permutations = perm_p))
}

# 3. Country comparison among normal M. acuminata samples (e.g., China vs USA)
idx_ma_norm <- which(meta$Condition == "Normal" & grepl("acuminata", meta$Variety, ignore.case = TRUE) & meta$Region %in% c("China", "USA"))
if (length(idx_ma_norm) > 2 && length(unique(meta$Region[idx_ma_norm])) > 1) {
  meta_m <- meta[idx_ma_norm, , drop = FALSE]
  bray_m <- vegdist(comm_rel[idx_ma_norm, , drop = FALSE], method = "bray")
  aitc_m <- dist(comm_clr[idx_ma_norm, , drop = FALSE], method = "euclidean")
  print(adonis2(bray_m ~ Region, data = meta_m, permutations = 9999))
  print(adonis2(aitc_m ~ Region, data = meta_m, permutations = 9999))
}

# 4. Differential abundance on CLR values via limma + BH FDR
design <- model.matrix(~ 0 + Condition + Study, data = meta)
colnames(design) <- make.names(colnames(design))
fit <- lmFit(clr_taxa_x_samp, design)
contr <- makeContrasts(ConditionDisease - ConditionNormal, levels = design)
fit2 <- eBayes(contrasts.fit(fit, contr))
limma_res <- topTable(fit2, number = Inf, adjust.method = "BH", sort.by = "P")
write.csv(limma_res, "results/diff_limma_clr_disease_vs_normal.csv")

# 5. ANCOM-BC2 with study covariate + leave-one-study-out sensitivity check
meta_ab <- meta
rownames(meta_ab) <- meta_ab$Sample
tse_like <- phyloseq(otu_table(as.matrix(rel), taxa_are_rows = TRUE), sample_data(meta_ab))

ancom_out <- ancombc2(
  data = tse_like,
  fix_formula = "Condition + Study",
  p_adj_method = "BH",
  prv_cut = 0,
  lib_cut = 0,
  s0_perc = 0.05,
  group = "Condition",
  struc_zero = TRUE,
  neg_lb = FALSE,
  alpha = 0.05
)
write.csv(ancom_out$res, "results/ancombc2_disease_vs_normal.csv", row.names = FALSE)

# Leave-one-study-out check
for (st in unique(meta$Study)) {
  keep_idx <- which(meta$Study != st)
  if (length(unique(meta$Condition[keep_idx])) == 2) {
    ps_sub <- phyloseq(otu_table(as.matrix(rel[, keep_idx, drop = FALSE]), taxa_are_rows = TRUE),
                       sample_data(meta_ab[keep_idx, , drop = FALSE]))
    res_loso <- ancombc2(data = ps_sub, fix_formula = "Condition", p_adj_method = "BH",
                         prv_cut = 0, lib_cut = 0, s0_perc = 0.05)
    write.csv(res_loso$res, sprintf("results/ancombc2_LOSO_drop_%s.csv", st), row.names = FALSE)
  }
}

# 6. Presence/absence Fisher's exact test for condition-exclusive taxa
fisher_p <- apply(rel, 1, function(row_vals) {
  pres <- row_vals > 0
  tbl <- table(Condition = meta$Condition, Present = factor(pres, levels = c(FALSE, TRUE)))
  fisher.test(tbl)$p.value
})
fisher_df <- data.frame(
  Taxon = rownames(rel),
  p_value = fisher_p,
  padj_BH = p.adjust(fisher_p, method = "BH"),
  row.names = NULL
)
write.csv(fisher_df, "results/fisher_presence_absence.csv", row.names = FALSE)
