# =============================================================================
# EISA shared pipeline functions
#
# Used by BOTH driver scripts (eisa_pipeline_bystage.R and
# eisa_pipeline_percluster.R). Every function takes `cluster_col` as an
# explicit argument -- never a loose global variable -- specifically to
# prevent the bug found earlier in this analysis, where one analysis's
# `cluster_col` ("blinding") silently leaked into a summary table built for
# the OTHER analysis (grouped by "stage_clusters"), producing clusters
# ("muscles+", "neurons+", a duplicated-word cluster name) that didn't
# belong to either intended clustering.
# =============================================================================

library(tidyverse)
library(eisaR)
library(Matrix)

# =============================================================================
# STEP 0 -- Build the SHARED, filtered cell population used by BOTH
# analyses.
#
# Both the "by stage" and "per cluster" analyses must compare cercariae vs
# somules using the exact same 18 clusters' cells -- they should only
# differ in whether cluster identity is kept separate (per-cluster) or
# collapsed away (by-stage, pooling all 18 clusters into one group per
# condition). Building meta_subset in ONE place, called by both drivers,
# guarantees that -- there is no longer any way for the two analyses to
# silently end up looking at different cells.
#
# Adds a constant `pooled_col_name` column ("all") alongside the real
# `stage_clusters` column: the per-cluster analysis groups by
# `stage_clusters` (18 groups), the by-stage analysis groups by this new
# constant column (1 group, i.e. every one of the 18 clusters' cells
# pooled together per sample/condition).
# =============================================================================
build_meta_subset <- function(meta, clusters_to_keep,
                               cluster_col_percluster = "eisaR_clusters",
                               pooled_col_name = "all_clusters_pooled") {
  meta_subset <- meta %>% filter(.data[[cluster_col_percluster]] %in% clusters_to_keep)

  stopifnot(
    "Some clusters_to_keep are missing from meta_subset" =
      length(setdiff(clusters_to_keep, unique(meta_subset[[cluster_col_percluster]]))) == 0,
    "meta_subset contains clusters outside clusters_to_keep" =
      length(setdiff(unique(meta_subset[[cluster_col_percluster]]), clusters_to_keep)) == 0,
    "meta_subset does not have the expected number of clusters" =
      length(unique(meta_subset[[cluster_col_percluster]])) == length(clusters_to_keep)
  )
  message("Cluster filter check passed: exactly the intended ",
          length(clusters_to_keep), " clusters are present.")

  meta_subset[[pooled_col_name]] <- "all"   # every row gets the same value -> one pooled group

  meta_subset
}

# =============================================================================
# STEP 1 -- Build pseudobulk spliced/unspliced matrices
#
# One matrix per cluster, genes x samples, summing raw counts across all
# cells in that (cluster, sample) combination.
# =============================================================================
build_pseudobulk <- function(meta_subset, spliced, unspliced,
                              cluster_col, sample_col) {
  cluster_ids <- unique(meta_subset[[cluster_col]])
  sample_ids  <- unique(meta_subset[[sample_col]])

  pseudobulk_spliced   <- list()
  pseudobulk_unspliced <- list()

  for (cl in cluster_ids) {
    spl_mat  <- matrix(0, nrow = nrow(spliced), ncol = length(sample_ids),
                        dimnames = list(rownames(spliced), sample_ids))
    uspl_mat <- spl_mat

    for (s in sample_ids) {
      cells <- rownames(meta_subset)[meta_subset[[cluster_col]] == cl & meta_subset[[sample_col]] == s]
      shared_spl  <- intersect(cells, colnames(spliced))
      shared_uspl <- intersect(cells, colnames(unspliced))

      if (length(shared_spl) > 0)  spl_mat[, s]  <- rowSums(spliced[, shared_spl, drop = FALSE])
      if (length(shared_uspl) > 0) uspl_mat[, s] <- rowSums(unspliced[, shared_uspl, drop = FALSE])
    }

    pseudobulk_spliced[[as.character(cl)]]   <- spl_mat
    pseudobulk_unspliced[[as.character(cl)]] <- uspl_mat
  }

  list(spliced = pseudobulk_spliced, unspliced = pseudobulk_unspliced,
       cluster_ids = cluster_ids, sample_ids = sample_ids)
}

# Sanity-check helper -- cell counts per (cluster, sample), and a quick look
# at one pseudobulk matrix to confirm the sums look reasonable.
check_pseudobulk <- function(meta_subset, cluster_col, sample_col, pseudobulk_spliced) {
  cell_counts <- table(meta_subset[[cluster_col]], meta_subset[[sample_col]])
  print(cell_counts)

  cat("\nFirst pseudobulk matrix (spliced), head + column sums:\n")
  print(head(pseudobulk_spliced[[1]]))
  print(colSums(pseudobulk_spliced[[1]]))   # should be non-zero for most samples

  invisible(cell_counts)
}

# =============================================================================
# STEP 2 -- Build the condition lookup (one condition per sample), and run
# EISA per cluster
# =============================================================================
build_conditions <- function(meta_subset, sample_col, condition_col, sample_ids,
                              reference_level, other_level) {
  condition_lookup <- setNames(meta_subset[[condition_col]], meta_subset[[sample_col]])
  condition_lookup <- condition_lookup[!duplicated(names(condition_lookup))]
  conditions <- condition_lookup[sample_ids]
  factor(conditions, levels = c(reference_level, other_level))
}

run_eisa_per_cluster <- function(pseudobulk_spliced, pseudobulk_unspliced,
                                  cluster_ids, conditions) {
  results_list <- list()

  for (cl in cluster_ids) {
    spl  <- pseudobulk_spliced[[as.character(cl)]]
    uspl <- pseudobulk_unspliced[[as.character(cl)]]

    if (any(colSums(spl) == 0) || any(colSums(uspl) == 0)) {
      message("Skipping cluster ", cl, " -- zero counts in one or more samples")
      next
    }

    res <- runEISA(cntEx = spl, cntIn = uspl, cond = conditions, modelSamples = TRUE)
    results_list[[as.character(cl)]] <- res
  }

  results_list
}

# =============================================================================
# STEP 3 -- Build the long results table (one row per gene x cluster),
# joined to gene descriptions
# =============================================================================
build_results_table <- function(results_list, v10_genelist) {
  results_table <- lapply(names(results_list), function(cl) {
    res <- results_list[[cl]]
    tab <- res$tab.ExIn
    contrasts <- res$contrasts

    data.frame(
      gene         = rownames(tab),
      cluster      = cl,
      logFC_exon   = contrasts[rownames(tab), "Dex"],
      logFC_intron = contrasts[rownames(tab), "Din"],
      logFC_ExIn   = contrasts[rownames(tab), "Dex.Din"],
      pvalue       = tab$PValue,
      FDR          = tab$FDR,
      stringsAsFactors = FALSE
    )
  }) |> bind_rows() |> arrange(cluster, FDR)

  results_table$gene <- gsub("\\.", "_", results_table$gene)
  results_table |> left_join(v10_genelist, by = c("gene" = "Gene.stable.ID"))
}

# "Strict" filter: significant AND the ExIn shift outweighs each individual
# exon/intron change on its own (the post-transcriptional-regulation signature)
build_strict_filtered <- function(results_table) {
  results_table |>
    filter(
      FDR < 0.05,
      abs(logFC_ExIn) > 0.5,
      abs(logFC_exon)   < abs(logFC_ExIn),
      abs(logFC_intron) < abs(logFC_ExIn)
    ) |>
    arrange(desc(abs(logFC_ExIn)))
}

# Simple significance filter (FDR < 0.05 only), with up/down direction --
# used by the lollipop/volcano plots and the up/down count summary
build_highlighted <- function(results_list, v10_genelist) {
  
  eisa_highlighted <- lapply(names(results_list), function(cl) {
    
    res <- results_list[[cl]]
    tab <- res$tab.ExIn
    contrasts <- res$contrasts
    
    data.frame(
      gene      = gsub("\\.", "_", rownames(tab)),
      cluster   = cl,
      logFC     = contrasts[rownames(tab), "Dex.Din"],
      FDR       = tab$FDR,
      direction = ifelse(tab$logFC > 0, "up", "down"),
      stringsAsFactors = FALSE
    ) |>
      filter(FDR < 0.05) |>
      arrange(FDR)
    
  }) |>
    bind_rows()
  
  eisa_highlighted |>
    left_join(v10_genelist,
              by = c("gene" = "Gene.stable.ID"))
}

# =============================================================================
# STEP 4 -- Publication-ready up/down summary table, with cluster size
# =============================================================================
build_summary_table <- function(results_table, eisa_highlighted, meta_subset, cluster_col) {
  n_tested <- results_table |>
    group_by(cluster) |>
    summarise(n_genes_tested = n_distinct(gene), .groups = "drop")

  updown_counts <- eisa_highlighted |>
    count(cluster, direction) |>
    pivot_wider(names_from = direction, values_from = n, values_fill = 0)

  cluster_sizes <- meta_subset |>
    count(.data[[cluster_col]], name = "n_cells") |>
    rename(cluster = !!cluster_col)

  n_tested |>
    left_join(updown_counts, by = "cluster") |>
    mutate(across(any_of(c("up", "down")), ~replace_na(.x, 0))) |>
    left_join(cluster_sizes, by = "cluster") |>
    mutate(
      up    = coalesce(up, 0),
      down  = coalesce(down, 0),
      pct_up    = round(100 * up   / n_genes_tested, 1),
      pct_down  = round(100 * down / n_genes_tested, 1),
      total_sig = up + down,
      pct_sig   = round(100 * total_sig / n_genes_tested, 1)
    ) |>
    select(cluster, n_cells, n_genes_tested, up, pct_up, down, pct_down, total_sig, pct_sig) |>
    arrange(desc(n_cells))
}

# Sanity check: confirm every cluster in results_table exists in
# meta_subset[[cluster_col]], and vice versa. Run this after EVERY pipeline
# run, for EACH analysis separately -- both should return character(0).
check_cluster_consistency <- function(results_table, meta_subset, cluster_col) {
  only_in_results <- setdiff(unique(results_table$cluster),
                              unique(as.character(meta_subset[[cluster_col]])))
  only_in_meta    <- setdiff(unique(as.character(meta_subset[[cluster_col]])),
                              unique(results_table$cluster))

  if (length(only_in_results) > 0) {
    warning("Cluster(s) in results_table but not in meta_subset[[cluster_col]]: ",
            paste(only_in_results, collapse = ", "))
  }
  if (length(only_in_meta) > 0) {
    message("Cluster(s) in meta_subset[[cluster_col]] but not in results_table ",
            "(likely skipped for zero counts): ", paste(only_in_meta, collapse = ", "))
  }
  if (length(only_in_results) == 0) message("check_cluster_consistency: OK -- no orphan clusters.")

  invisible(list(only_in_results = only_in_results, only_in_meta = only_in_meta))
}

# =============================================================================
# STEP 5 -- Plots
# =============================================================================
library(ggplot2)
library(ggrepel)

# Din-vs-Dex quadrant scatter, standard (FDR only) + strict (all 4 filters)
plot_eisa_quadrants <- function(results_list, cl, v10_genelist, n_labels = 20) {
  res <- results_list[[cl]]
  tab <- res$tab.ExIn
  contrasts <- res$contrasts

  plot_df <- data.frame(
    gene  = rownames(contrasts),
    Din   = contrasts[, "Din"],
    Dex   = contrasts[, "Dex"],
    FDR   = tab[rownames(contrasts), "FDR"],
    logFC = tab[rownames(contrasts), "logFC"]
  ) |>
    mutate(
      gene = gsub("\\.", "_", gene), gene = gsub("\\-", "_", gene),
      significant = FDR <= 0.05,
      strict = FDR <= 0.05 & abs(logFC) > 0.5 &
               abs(Dex) < abs(logFC) & abs(Din) < abs(logFC),
      direction_standard = case_when(FDR <= 0.05 & logFC > 0 ~ "up",
                                      FDR <= 0.05 & logFC < 0 ~ "down", TRUE ~ "ns"),
      direction_strict = case_when(strict & logFC > 0 ~ "up",
                                    strict & logFC < 0 ~ "down", TRUE ~ "ns")
    ) |>
    left_join(v10_genelist, by = c("gene" = "Gene.stable.ID")) |>
    mutate(label = ifelse(is.na(descriptions), gene, descriptions))

  make_plot <- function(direction_col, filter_col) {
    to_label <- plot_df |> filter(.data[[filter_col]]) |> slice_min(FDR, n = n_labels)
    ggplot(plot_df, aes(x = Din, y = Dex, colour = .data[[direction_col]])) +
      geom_point(size = 0.5, alpha = 0.6) +
      geom_point(data = filter(plot_df, .data[[filter_col]]), size = 1.5) +
      geom_text_repel(data = to_label, aes(label = label), size = 2.5, max.overlaps = 20) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "black") +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "black") +
      scale_colour_manual(values = c("up" = "#E41A1C", "down" = "#497AB3", "ns" = "#222222")) +
      labs(x = expression(Delta~"unspliced RNA (log"[2]*" FC)"), y = expression(Delta~"spliced RNA (log"[2]*" FC)"), title = cl) +
      coord_equal() + theme_bw() + theme(legend.title = element_blank())
  }

  list(standard = make_plot("direction_standard", "significant"),
       strict   = make_plot("direction_strict", "strict"))
}

# Lollipop: top N up/down genes by |logFC| (Dex.Din)
plot_eisa_lollipop <- function(eisa_highlighted, cl, n_per_direction = 15) {
  plot_data <- eisa_highlighted |>
    filter(cluster == cl, FDR < 0.05) |>
    group_by(direction) |>
    slice_max(abs(logFC), n = n_per_direction) |>
    ungroup() |>
    mutate(gene_label = ifelse(is.na(descriptions) | descriptions == "", gene, descriptions)) |>
    arrange(logFC) |>
    mutate(gene_label = factor(gene_label, levels = unique(gene_label)))

  ggplot(plot_data, aes(x = logFC, y = gene_label, colour = direction)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_segment(aes(x = 0, xend = logFC, y = gene_label, yend = gene_label),
                 linewidth = 0.6, colour = "grey75") +
    geom_point(size = 3) +
    scale_colour_manual(values = c("up" = "#D55E00", "down" = "#0072B2")) +
    labs(x = "logFC (Dex \u2212 Din)", y = NULL, colour = NULL,
         title = paste("EISA: genes up/down \u2014", cl),
         subtitle = "FDR < 0.05") +
    theme_classic(base_size = 12) +
    theme(legend.position = "top", axis.text.y = element_text(size = 9))
}

# Volcano: logFC vs -log10(FDR), all significant genes labelled by top FDR
plot_eisa_volcano <- function(eisa_highlighted, cl, n_labels = 15) {
  volcano_data <- eisa_highlighted |> filter(cluster == cl) |>
    mutate(neg_log10_FDR = -log10(FDR))
  label_data <- volcano_data |> arrange(FDR) |> slice_head(n = n_labels) |>
    mutate(gene_label = ifelse(is.na(descriptions) | descriptions == "", gene, descriptions))

  ggplot(volcano_data, aes(x = logFC, y = neg_log10_FDR, colour = direction)) +
    geom_point(alpha = 0.65, size = 1.8) +
    geom_text_repel(data = label_data, aes(label = gene_label), size = 2.5, max.overlaps = 20) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey60") +
    scale_colour_manual(values = c("up" = "#D55E00", "down" = "#0072B2")) +
    labs(x = "logFC (Dex \u2212 Din)", y = expression(-log[10]("FDR")),
         colour = NULL, title = paste("EISA volcano \u2014", cl)) +
    theme_classic(base_size = 12) + theme(legend.position = "top")
}

# Genome-wide intronic fraction per cluster/condition -- the direct test of
# "are cercariae intronic-poor overall" (the transcriptional-silence dogma)
build_intronic_fraction_summary <- function(pseudobulk_spliced, pseudobulk_unspliced,
                                             cluster_ids, conditions) {
  lapply(cluster_ids, function(cl) {
    spl  <- pseudobulk_spliced[[as.character(cl)]]
    uspl <- pseudobulk_unspliced[[as.character(cl)]]
    total_spliced   <- colSums(spl)
    total_unspliced <- colSums(uspl)

    data.frame(
      cluster = cl, sample = colnames(spl),
      condition = as.character(conditions[colnames(spl)]),
      total_spliced = total_spliced, total_unspliced = total_unspliced,
      intronic_fraction = total_unspliced / (total_spliced + total_unspliced)
    )
  }) |> bind_rows() |>
    group_by(cluster, condition) |>
    summarise(mean_intronic_fraction = mean(intronic_fraction, na.rm = TRUE),
              n_samples = n(), .groups = "drop")
}
# Din-vs-Dex quadrant scatter for pooled analysis ("all")
plot_eisa_quadrants_pooled <- function(results_list,
                                       cl = "all",
                                       n_labels = 50,
                                       output_file = NULL) {
  
  library(ggplot2)
  library(ggrepel)
  
  res <- results_list[[cl]]
  tab <- res$tab.ExIn
  contrasts <- res$contrasts
  
  plot_df <- data.frame(
    gene = rownames(contrasts),
    Din = contrasts[, "Din"],
    Dex = contrasts[, "Dex"],
    FDR = tab[rownames(contrasts), "FDR"],
    logFC = tab[rownames(contrasts), "logFC"]
  ) |>
    mutate(
      gene = gsub("\\.", "_", gene),
      significant = FDR <= 0.05,
      direction = case_when(
        FDR <= 0.05 & logFC > 0 ~ "up",
        FDR <= 0.05 & logFC < 0 ~ "down",
        TRUE ~ "ns"
      )
    )
  
  to_label <- plot_df |>
    filter(significant) |>
    slice_min(FDR, n = n_labels)
  
  lim <- max(abs(c(plot_df$Din, plot_df$Dex)), na.rm = TRUE)
  
  p <- ggplot(plot_df, aes(x = Din, y = Dex, colour = direction)) +
    geom_point(size = 0.5) +
    geom_point(data = filter(plot_df, significant), size = 1.5) +
    geom_text_repel(
      data = to_label,
      aes(label = gene),
      size = 2.5,
      max.overlaps = 20
    ) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "black") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "black") +
    scale_colour_manual(
      values = c(
        "up" = "#E41A1C",
        "down" = "#497AB3",
        "ns" = "#222222"
      )
    ) +
    labs(
      x = expression(Delta~"unspliced RNA (log"[2]*" FC)"),
      y = expression(Delta~"spliced RNA (log"[2]*" FC)"),
      title = cl
    ) +
    coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    theme_bw() +
    theme(legend.title = element_blank())
  
  if (!is.null(output_file)) {
    ggsave(
      output_file,
      plot = p,
      width = 30,
      height = 20,
      units = "cm"
    )
  }
  
  p
}

#Din-vs-Dex quadrant scatter with a specific gene list highlighted on top
# (no labels -- just a distinct marker, plus a reported count of how many
# of the requested genes were actually found in this cluster's results)
plot_eisa_quadrants_highlighted <- function(results_list, cl, v10_genelist, highlight_genes,
                                            save_csv = NULL) {
  res <- results_list[[cl]]
  tab <- res$tab.ExIn
  contrasts <- res$contrasts
  
  plot_df <- data.frame(
    gene  = rownames(contrasts),
    Din   = contrasts[, "Din"],
    Dex   = contrasts[, "Dex"],
    FDR   = tab[rownames(contrasts), "FDR"],
    logFC = tab[rownames(contrasts), "logFC"]
  ) |>
    mutate(
      gene = gsub("\\.", "_", gene), gene = gsub("\\-", "_", gene),
      significant = FDR <= 0.05,
      direction = case_when(FDR <= 0.05 & logFC > 0 ~ "up",
                            FDR <= 0.05 & logFC < 0 ~ "down", TRUE ~ "ns"),
      is_highlighted = gene %in% highlight_genes
    )
  
  n_requested <- length(unique(highlight_genes))
  n_found     <- sum(plot_df$is_highlighted)
  missing     <- setdiff(highlight_genes, plot_df$gene)
  
  highlighted_rows <- plot_df |> filter(is_highlighted)
  n_up      <- sum(highlighted_rows$direction == "up")
  n_down    <- sum(highlighted_rows$direction == "down")
  n_ns      <- sum(highlighted_rows$direction == "ns")
  
  message(sprintf(
    "%s: %d of %d requested genes found and highlighted (up: %d, down: %d, not significant: %d).",
    cl, n_found, n_requested, n_up, n_down, n_ns
  ))
  if (length(missing) > 0) {
    warning(sprintf("%s: %d gene(s) not found in this cluster's results: %s",
                    cl, length(missing), paste(missing, collapse = ", ")))
  }
  
  # Optional: save the requested gene list's results (found genes with their
  # direction/stats, plus any requested-but-missing genes flagged as such)
  if (!is.null(save_csv)) {
    found_out <- highlighted_rows |>
      select(gene, direction, logFC, Din, Dex, FDR) |>
      mutate(status = "found")
    
    missing_out <- if (length(missing) > 0) {
      data.frame(gene = missing, direction = NA, logFC = NA, Din = NA, Dex = NA,
                 FDR = NA, status = "not_found_in_cluster")
    } else {
      found_out[0, ]
    }
    
    csv_out <- bind_rows(found_out, missing_out) |>
      mutate(cluster = cl) |>
      arrange(status, desc(abs(logFC)))
    
    write.csv(csv_out, save_csv, row.names = FALSE)
    message("Saved highlighted gene list to: ", save_csv)
  }
  
  p <- ggplot(plot_df, aes(x = Din, y = Dex)) +
    geom_point(aes(colour = direction), size = 0.5, alpha = 0.5) +
    geom_point(data = filter(plot_df, significant), aes(colour = direction), size = 1.2) +
    geom_point(data = filter(plot_df, is_highlighted),
               shape = 21, size = 3, stroke = 1, colour = "black", fill = "yellow") +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "black") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "black") +
    scale_colour_manual(values = c("up" = "#E41A1C", "down" = "#497AB3", "ns" = "#222222")) +
    labs(x = expression(Delta~"unspliced RNA (log"[2]*" FC)"), y = expression(Delta~"spliced RNA (log"[2]*" FC)"),
         title = cl,
         subtitle = sprintf("%d of %d Roquis genes highlighted (up: %d, down: %d, ns: %d)",
                            n_found, n_requested, n_up, n_down, n_ns)) +
    coord_equal() + theme_bw() + theme(legend.title = element_blank())
  
  list(plot = p, n_requested = n_requested, n_found = n_found,
       n_up = n_up, n_down = n_down, n_ns = n_ns, missing = missing)
}