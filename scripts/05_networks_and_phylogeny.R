suppressPackageStartupMessages({
  library(vegan)
  library(igraph)
  library(WGCNA)
  library(microbiome)
})

meta <- read.csv("data/metadata.csv", stringsAsFactors = FALSE)

# --- 1. Jaccard co-occurrence networks for marker bacteria (export to Cytoscape/cytoHubba) ---
build_jaccard_network <- function(marker_csv, cond_label, out_graphml, sparsity_percentile = 10) {
  mat <- read.csv(marker_csv, row.names = 1, check.names = FALSE)
  comp <- microbiome::transform(mat, "compositional")
  samples_cond <- meta$Sample[meta$Condition == cond_label]
  sub_mat <- as.matrix(comp[, colnames(comp) %in% samples_cond, drop = FALSE])

  diss <- as.matrix(vegdist(sub_mat, method = "jaccard"))
  diss[is.na(diss)] <- 0
  sim <- 1 - diss

  sim_vec <- sim[lower.tri(sim)]
  threshold <- quantile(sort(sim_vec, decreasing = TRUE), 1 - sparsity_percentile / 100)
  adj <- (sim >= threshold) * 1
  diag(adj) <- 0

  g <- graph_from_adjacency_matrix(adj, mode = "undirected", diag = FALSE)
  write_graph(g, file = out_graphml, format = "graphml")
  invisible(g)
}

build_jaccard_network("results/marker_taxa_normal_75pct.csv",  "Normal",  "results/normal_bacteria_network.graphml",  10)
build_jaccard_network("results/marker_taxa_disease_75pct.csv", "Disease", "results/fusarium_bacteria_network.graphml", 10)

# --- 2. WGCNA co-expression networks for focal species genes ---
cordist <- function(df_mat) {
  cor_mat  <- cor(t(as.matrix(df_mat)))
  dist_mat <- as.matrix(dist(df_mat, diag = TRUE, upper = TRUE))
  dist_mat <- log1p(dist_mat)
  dist_mat <- 1 - (dist_mat / max(dist_mat))
  sign(cor_mat) * ((abs(cor_mat) + dist_mat) / 2)
}

export_network_to_graphml <- function(adj_mat, filename = "network.graphml", weighted = TRUE,
                                      threshold = 0.4, max_edge_ratio = 3) {
  max_edges <- max_edge_ratio * nrow(adj_mat)
  edge_to_total_ratio <- max_edges / length(adj_mat)
  edge_limit_cutoff <- as.numeric(quantile(abs(adj_mat), 1 - edge_to_total_ratio))
  min_threshold <- as.numeric(quantile(abs(adj_mat), 0.9999))
  cutoff <- min(min_threshold, max(threshold, edge_limit_cutoff))

  adj_mat[abs(adj_mat) < cutoff] <- 0
  orphaned <- colSums(abs(adj_mat)) == 0
  adj_mat <- adj_mat[!orphaned, !orphaned, drop = FALSE]

  if (nrow(adj_mat) > 1) {
    is_zero <- adj_mat == 0
    is_neg  <- adj_mat < 0
    denom   <- max(abs(adj_mat)) - cutoff
    if (denom > 0) {
      adj_mat <- (abs(adj_mat) - cutoff) / denom
      adj_mat[is_zero] <- 0
      adj_mat[is_neg]  <- -adj_mat[is_neg]
    }
    g <- if (weighted) {
      graph_from_adjacency_matrix(adj_mat, mode = "undirected", weighted = TRUE, diag = FALSE)
    } else {
      adj_mat[adj_mat != 0] <- 1
      graph_from_adjacency_matrix(adj_mat, mode = "undirected", diag = FALSE)
    }
    write_graph(g, file = filename, format = "graphml")
    return(invisible(g))
  }
}

run_wgcna_species_genes <- function(gene_csv, out_graphml, power = 12, threshold = 0.4) {
  if (!file.exists(gene_csv)) return(invisible(NULL))
  g_data <- read.csv(gene_csv, row.names = 1, check.names = FALSE)
  if (nrow(g_data) < 2) return(invisible(NULL))
  sim_mat <- cordist(g_data)
  adj_mat <- adjacency.fromSimilarity(sim_mat, power = power, type = "signed")
  rownames(adj_mat) <- colnames(adj_mat) <- rownames(g_data)
  export_network_to_graphml(as.matrix(adj_mat), filename = out_graphml, weighted = TRUE, threshold = threshold)
}

run_wgcna_species_genes("results/B.arachidis_disease_abundant_genes.csv", "results/co-expressed-genes-network_B.arachidis_disease.graphml")
run_wgcna_species_genes("results/L.soli_disease_abundant_genes.csv",      "results/co-expressed-genes-network_L.soli_disease.graphml")

# --- 3. 16S rRNA multiple sequence alignment & Neighbor-Joining tree (for iTOL) ---
# Run via shell after retrieving 16S FASTA sequences from NCBI GenBank:
# clustalo -i data/marker_16S_sequences.fasta -o results/marker_16S_aligned.fasta --outfmt=fasta --force
# clustalo -i results/marker_16S_aligned.fasta --guidetree-out=results/marker_16S_nj_tree.dnd --force
