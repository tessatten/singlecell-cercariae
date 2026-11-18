# =============================================================================
# EISA pipeline -- ANALYSIS 2: per cluster (18 clusters of interest)
#
# Compares cercariae vs somules within each of the 18 paired clusters
# separately, using the fine-grained "stage_clusters" grouping. See
# eisa_pipeline_bystage.R for the coarse by-stage version -- keep these two
# run separately; do not let objects from one leak into the other (that's
# what caused the earlier "muscles+" / "neurons+" mismatch).
# =============================================================================

source("eisa_shared_functions.R")

outdir <- "eisaR/percluster"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# --- Config specific to THIS analysis -- do not reuse these names elsewhere ---
cluster_col_percluster <- "eisaR_clusters"
sample_col             <- "sex_stage"
condition_col          <- "stage"



clusters_to_keep <- c(
  "Flame cells",
  "Parenchyma", 
  "Stem",
  "Tegument",
  "Oesophageal",
  "Intestinal",
  "STK+ neurons",
  "SmKK7+ neurons",
  "Excretory tubes",
  "Junction-positional muscles"
)

# =============================================================================
# STEP 0 -- Load data
# =============================================================================
v10_genelist <- read.csv(
  "/Users/teresa.attenborough/r_projects/final_somules/v10_genes_with_descriptions_WBPS19_2024-11-19.csv",
  stringsAsFactors = FALSE, header = TRUE
)
v10_genelist$X <- NULL

spliced   <- t(read.csv(
  "/Users/teresa.attenborough/Library/CloudStorage/OneDrive-UniversityofGlasgow/offloading from laptop/spliced_raw_filtered_cerc_and_som_velo_June26.csv",
  row.names = 1))
unspliced <- t(read.csv(
  "/Users/teresa.attenborough/Library/CloudStorage/OneDrive-UniversityofGlasgow/offloading from laptop/unspliced_raw_filtered_cerc_and_som_velo_June26.csv",
  row.names = 1))
meta <- read.csv("meta_filtered_cerc_and_som_velo_June26_eisaR.csv", row.names = 1)

meta$eisaR_clusters[meta$stage_clusters == "somules Muscle 3"] <- "Junction-positional muscles"
meta$eisaR_clusters[meta$stage_clusters == "cercariae Body-tail junction muscles "] <- "Junction-positional muscles"

meta <- meta |>
  mutate(sex_stage = paste(sex, stage, sep = "_"))
table(meta$sex_stage)
table(meta$eisaR_clusters)
table(meta$stage_clusters)

# build_meta_subset() does the filtering AND the consistency checks in one
# place -- the SAME function and SAME clusters_to_keep used by
# eisa_pipeline_bystage.R, guaranteeing both analyses see identical cells.
meta_subset_percluster <- build_meta_subset(
  meta, clusters_to_keep,
  cluster_col_percluster = "eisaR_clusters",
  pooled_col_name = "all_clusters_pooled"   # unused here, but keeps output identical to the bystage call
)

# =============================================================================
# STEP 1 -- Pseudobulk
# =============================================================================
pb <- build_pseudobulk(meta_subset_percluster, spliced, unspliced,
                        cluster_col = cluster_col_percluster, sample_col = sample_col)

check_pseudobulk(meta_subset_percluster, cluster_col_percluster, sample_col, pb$spliced)

# =============================================================================
# STEP 2 -- Conditions and EISA
# =============================================================================
conditions_percluster <- build_conditions(
  meta_subset_percluster, sample_col, condition_col, pb$sample_ids,
  reference_level = "cercariae", other_level = "somules"
)
print(conditions_percluster)   # confirm: contrast will be somules - cercariae

results_list_percluster <- run_eisa_per_cluster(pb$spliced, pb$unspliced, pb$cluster_ids, conditions_percluster)

# =============================================================================
# STEP 3 -- Results tables
# =============================================================================
results_table_percluster <- build_results_table(results_list_percluster, v10_genelist)
write.csv(results_table_percluster, file.path(outdir, "eisaR_results_percluster.csv"), row.names = FALSE)

results_filtered_percluster <- build_strict_filtered(results_table_percluster)
write.csv(results_filtered_percluster, file.path(outdir, "eisaR_results_percluster_strict.csv"), row.names = FALSE)

eisa_highlighted_percluster <- build_highlighted(results_list_percluster, v10_genelist)
write.csv(eisa_highlighted_percluster, file.path(outdir, "eisaR_highlighted_percluster.csv"), row.names = FALSE)

# =============================================================================
# STEP 4 -- Sanity check + summary table
# =============================================================================
check_cluster_consistency(results_table_percluster, meta_subset_percluster, cluster_col_percluster)

summary_table_percluster <- build_summary_table(
  results_table_percluster, eisa_highlighted_percluster, meta_subset_percluster, cluster_col_percluster
)
write.csv(summary_table_percluster, file.path(outdir, "eisaR_updown_summary_percluster.csv"), row.names = FALSE)
print(summary_table_percluster)

# =============================================================================
# STEP 5 -- Plots, one set per cluster (18 sets)
# =============================================================================
for (cl in names(results_list_percluster)) {
  quad <- plot_eisa_quadrants(results_list_percluster, cl, v10_genelist)
  ggsave(file.path(outdir, paste0("eisaplot_", gsub(" ", "_", cl), "_standard.pdf")),
         quad$standard, width = 8, height = 8)
  ggsave(file.path(outdir, paste0("eisaplot_", gsub(" ", "_", cl), "_strict.pdf")),
         quad$strict, width = 8, height = 8)

  ggsave(file.path(outdir, paste0("eisaplot_", gsub(" ", "_", cl), "_lollipop.pdf")),
         plot_eisa_lollipop(eisa_highlighted_percluster, cl), width = 8, height = 9)

  ggsave(file.path(outdir, paste0("eisaplot_", gsub(" ", "_", cl), "_volcano.pdf")),
         plot_eisa_volcano(eisa_highlighted_percluster, cl), width = 8, height = 7)
}

# =============================================================================
# STEP 6 -- Genome-wide intronic fraction per cluster (transcriptional-
# silence dogma test) -- this is where per-cluster resolution adds
# something the by-stage analysis can't: is silence uniform across tissues,
# or restricted to specific cell types?
# =============================================================================
intronic_fraction_percluster <- build_intronic_fraction_summary(
  pb$spliced, pb$unspliced, pb$cluster_ids, conditions_percluster
)
write.csv(intronic_fraction_percluster, file.path(outdir, "intronic_fraction_percluster.csv"), row.names = FALSE)
print(intronic_fraction_percluster)

table(meta_subset_percluster$eisaR_clusters)


p <- plot_eisa_quadrants_pooled(
  results_list_percluster,
  cl = "Stem",
  n_labels = 50,
  output_file = "eisaR/percluster/eisaplot_Stem_fancy_50labelled.pdf"
)

p

p <- plot_eisa_quadrants_pooled(
  results_list_percluster,
  cl = "Excretory tubes",
  n_labels = 50,
  output_file = "eisaR/percluster/eisaplot_Excretorytubes_fancy_50labelled.pdf"
)

p

p <- plot_eisa_quadrants_pooled(
  results_list_percluster,
  cl = "Flame cells",
  n_labels = 50,
  output_file = "eisaR/percluster/eisaplot_Flamecells_fancy_50labelled.pdf"
)

p

p <- plot_eisa_quadrants_pooled(
  results_list_percluster,
  cl = "Intestinal",
  n_labels = 50,
  output_file = "eisaR/percluster/eisaplot_Intestinal_fancy_50labelled.pdf"
)

p

p <- plot_eisa_quadrants_pooled(
  results_list_percluster,
  cl = "Oesophageal",
  n_labels = 50,
  output_file = "eisaR/percluster/eisaplot_Oesophageal_fancy_50labelled.pdf"
)

p

p <- plot_eisa_quadrants_pooled(
  results_list_percluster,
  cl = "Parenchyma",
  n_labels = 100,
  output_file = "eisaR/percluster/eisaplot_Parenchyma_fancy_50labelled.pdf"
)

p

p <- plot_eisa_quadrants_pooled(
  results_list_percluster,
  cl = "SmKK7+ neurons",
  n_labels = 50,
  output_file = "eisaR/percluster/eisaplot_SmKK7+neurons_fancy_50labelled.pdf"
)

p

p <- plot_eisa_quadrants_pooled(
  results_list_percluster,
  cl = "STK+ neurons",
  n_labels = 50,
  output_file = "eisaR/percluster/eisaplot_STK+neurons_fancy_50labelled.pdf"
)

p

p <- plot_eisa_quadrants_pooled(
  results_list_percluster,
  cl = "Tegument",
  n_labels = 50,
  output_file = "eisaR/percluster/eisaplot_Tegument_fancy_50labelled.pdf"
)

p

spl <- pb$spliced[["Parenchyma"]]
write.csv(spl, "eisaR/percluster/spliced_pseudobulk_Parenchyma.csv")
unspl <- pb$unspliced[["Parenchyma"]]
write.csv(unspl, "eisaR/percluster/unspliced_pseudobulk_Parenchyma.csv")

spl <- pb$spliced[["Tegument"]]
write.csv(spl, "eisaR/percluster/spliced_pseudobulk_Tegument.csv")
unspl <- pb$unspliced[["Tegument"]]
write.csv(unspl, "eisaR/percluster/unspliced_pseudobulk_Tegument.csv")

spl <- pb$spliced[["Stem"]]
write.csv(spl, "eisaR/percluster/spliced_pseudobulk_Stem.csv")
unspl <- pb$unspliced[["Stem"]]
write.csv(unspl, "eisaR/percluster/unspliced_pseudobulk_Stem.csv")


library(dplyr)
library(purrr)


outdir <- "eisaR/percluster/gene_lists"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

eisa_highlighted_percluster %>%
  group_by(cluster, direction) %>%
  group_walk(~ {
    write.table(
      .x$gene,
      file = file.path(
        outdir,
        paste0(gsub(" ", "_", .y$cluster), "_", .y$direction, ".csv")
      ),
      sep = ",",
      row.names = FALSE,
      col.names = FALSE,
      quote = FALSE
    )
  })

