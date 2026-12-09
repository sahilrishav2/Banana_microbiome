suppressPackageStartupMessages({
  library(ggplot2)
  library(reshape2)
  library(ComplexHeatmap)
  library(circlize)
  library(cowplot)
  library(ggplotify)
})

# --- 1. Phylum-level stacked bar plot ---
if (file.exists("data/phylum_merged_relative_abundance.csv")) {
  df_phy <- read.csv("data/phylum_merged_relative_abundance.csv", check.names = FALSE)
  melted_phy <- melt(df_phy, id.vars = "Phylum")
  melted_phy$Phylum <- factor(melted_phy$Phylum, levels = df_phy$Phylum)

  custom_colors <- c(
    "#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e",
    "#e6ab02", "#a6761d", "#666666", "#1f78b4", "#b2df8a",
    "#fb9a99", "#fdbf6f", "#cab2d6", "#ffff99", "#a6cee3"
  )

  p_phy <- ggplot(melted_phy, aes(x = variable, y = value, fill = Phylum)) +
    geom_bar(stat = "identity", position = "stack", width = 0.6) +
    labs(x = "Study", y = "Mean Relative Abundance", title = "Phylum Abundance in Different Studies") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 65, hjust = 1, size = 18, face = "bold"),
      axis.title.x = element_text(size = 20, face = "bold"),
      axis.title.y = element_text(size = 20, face = "bold"),
      plot.title = element_text(size = 24, face = "bold"),
      legend.title = element_text(size = 18, face = "bold"),
      legend.text = element_text(size = 16, face = "bold"),
      axis.text.y = element_text(size = 16, face = "bold")
    ) +
    scale_fill_manual(values = custom_colors)

  ggsave("results/phylum_abundance.png", plot = p_phy, height = 11, width = 12, dpi = 1000)
}

# --- 2. Row-scaled z-score heatmaps (Normal vs Disease) ---
meta <- read.csv("data/metadata.csv", stringsAsFactors = FALSE)
myBreaks <- c(-2, 0, 2)
myCol <- c("#2b83ba", "#ffffbf", "#d7191c")
ht_opt$ROW_ANNO_PADDING <- unit(0.5, "mm")

make_cond_heatmap <- function(csv_path, cond_label, col_title, show_leg = TRUE) {
  r_mat <- read.csv(csv_path, row.names = 1, check.names = FALSE)
  s_ids <- meta$Sample[meta$Condition == cond_label]
  sub_m <- as.matrix(r_mat[, colnames(r_mat) %in% s_ids, drop = FALSE])
  z_mat <- t(scale(t(sub_m)))

  Heatmap(
    z_mat,
    col = colorRamp2(myBreaks, myCol),
    name = "Abundance Z Score",
    show_heatmap_legend = show_leg,
    heatmap_legend_param = list(
      color_bar = "continuous",
      legend_direction = "vertical",
      legend_width = unit(5, "cm"),
      title_position = "leftcenter-rot",
      title_gp = gpar(fontsize = 15, fontface = "bold")
    ),
    cluster_rows = TRUE,
    show_row_dend = FALSE,
    row_title = NA,
    show_row_names = TRUE,
    row_names_gp = gpar(fontsize = 16, fontface = "italic"),
    row_names_side = "left",
    cluster_columns = TRUE,
    show_column_dend = FALSE,
    column_title = col_title,
    column_title_side = "top",
    column_title_gp = gpar(fontsize = 22, fontface = "bold"),
    column_title_rot = 0,
    show_column_names = FALSE,
    width = unit(9, "cm")
  )
}

if (file.exists("results/marker_taxa_normal_75pct.csv")) {
  h1 <- make_cond_heatmap("results/marker_taxa_normal_75pct.csv", "Normal", "Normal Condition", show_leg = FALSE)
  png("results/heatmap_abundance_normal.png", height = 5400, width = 6800, res = 600)
  draw(h1)
  dev.off()
}

if (file.exists("results/marker_taxa_disease_75pct.csv")) {
  h3 <- make_cond_heatmap("results/marker_taxa_disease_75pct.csv", "Disease", "Disease Condition", show_leg = TRUE)
  png("results/heatmap_abundance_disease.png", height = 6400, width = 8500, res = 600)
  draw(h3)
  dev.off()
}

# --- 3. Enriched pathways scatter/bubble plot ---
if (file.exists("data/Enriched_pathways.csv")) {
  df_pw <- read.csv("data/Enriched_pathways.csv", stringsAsFactors = FALSE)
  df_pw$logp <- -log10(df_pw$Pval)
  df_pw$x    <- ifelse(df_pw$Condition == "Disease", df_pw$logp, -df_pw$logp)

  p_pw <- ggplot(df_pw, aes(x = x, y = Genes, color = Pathway, shape = Bacteria)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey70") +
    geom_point(size = 4, stroke = 1.2) +
    scale_x_continuous(
      limits = c(-max(df_pw$logp) * 1.05, max(df_pw$logp) * 1.05),
      breaks = pretty(c(-max(df_pw$logp), max(df_pw$logp))),
      labels = abs(pretty(c(-max(df_pw$logp), max(df_pw$logp))))
    ) +
    scale_color_brewer(type = "qual", palette = "Dark2") +
    scale_shape_manual(
      values = c(15, 17, 19),
      labels = c(
        expression(italic("Agrobacterium tumefaciens")),
        expression(italic("Bradyrhizobium arachidis")),
        expression(italic("Lysobacter soli"))
      )
    ) +
    labs(
      x = expression(-log[10](italic(p) * "-value")),
      y = "Number of bacterial genes involved",
      color = "Enriched Pathways",
      shape = "Bacteria"
    ) +
    theme_bw(base_size = 14) +
    theme(
      legend.position = "bottom",
      legend.direction = "vertical",
      legend.box = "horizontal",
      legend.title.align = 0.5,
      axis.text.x = element_text(size = 16),
      axis.text.y = element_text(size = 16),
      axis.title.x = element_text(size = 18),
      axis.title.y = element_text(size = 18),
      legend.title = element_text(size = 18, family = "Arial"),
      legend.text = element_text(size = 18, family = "Arial")
    )

  ggsave("results/Enriched_pathways.png", plot = p_pw, height = 11, width = 12, dpi = 1000)
}
