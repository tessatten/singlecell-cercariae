# =============================================================================
# EISA pipeline -- ANALYSIS 1: by stage, POOLED across all 18 clusters
#
# Compares cercariae vs somules using every cell from the same 18 clusters
# as eisa_pipeline_percluster.R, but with cluster identity collapsed away
# (all 18 clusters' cells pooled into one group per condition). See
# eisa_pipeline_percluster.R for the version that keeps clusters separate.
#
# Both drivers call build_meta_subset() with the SAME clusters_to_keep, so
# the two analyses are guaranteed to use identical cells -- they differ
# only in cluster_col (this script uses the pooled constant column;
# eisa_pipeline_percluster.R uses "stage_clusters").
# =============================================================================

source("eisa_shared_functions.R")

outdir <- "eisaR/bystage"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# --- Config specific to THIS analysis -- do not reuse these names elsewhere ---
cluster_col_bystage <- "all_clusters_pooled"   # constant column -> 1 pooled group
sample_col          <- "sex_stage"
condition_col       <- "stage"

clusters_to_keep <- c(
  "Flame cells",
  "Parenchyma", 
  "Stem",
  "Tegument",
  "Oesophageal",
  "Intestinal",
  "STK+ neurons",
  "SmKK7+ neurons",
  "Excretory tubes")


#"Junction-positional muscles"

# =============================================================================
# STEP 0 -- Load data, build the SHARED filtered population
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

#meta$eisaR_clusters[meta$stage_clusters == "somules Muscle 3"] <- "Junction-positional muscles"
#meta$eisaR_clusters[meta$stage_clusters == "cercariae Body-tail junction muscles "] <- "Junction-positional muscles"


meta <- meta |>
  mutate(sex_stage = paste(sex, stage, sep = "_"))
table(meta$sex_stage)


table(meta$eisaR_clusters)

meta_subset_bystage <- build_meta_subset(
  meta, clusters_to_keep,
  cluster_col_percluster = "eisaR_clusters",
  pooled_col_name = cluster_col_bystage
)

# Confirm pooling worked as intended: 1 group, containing all the cells
# from all 18 clusters (same total cell count as the per-cluster version
# would show summed across its 18 groups)
stopifnot(length(unique(meta_subset_bystage[[cluster_col_bystage]])) == 1)
message("Pooled group size: ", nrow(meta_subset_bystage), " cells across all 18 clusters.")

# =============================================================================
# STEP 1 -- Pseudobulk (1 pooled matrix instead of 18 per-cluster ones)
# =============================================================================
pb <- build_pseudobulk(meta_subset_bystage, spliced, unspliced,
                        cluster_col = cluster_col_bystage, sample_col = sample_col)

check_pseudobulk(meta_subset_bystage, cluster_col_bystage, sample_col, pb$spliced)

# =============================================================================
# STEP 2 -- Conditions and EISA
# =============================================================================
conditions_bystage <- build_conditions(
  meta_subset_bystage, sample_col, condition_col, pb$sample_ids,
  reference_level = "cercariae", other_level = "somules"
)
print(conditions_bystage)   # confirm: contrast will be somules - cercariae

results_list_bystage <- run_eisa_per_cluster(pb$spliced, pb$unspliced, pb$cluster_ids, conditions_bystage)

# =============================================================================
# STEP 3 -- Results tables
# =============================================================================
results_table_bystage <- build_results_table(results_list_bystage, v10_genelist)
write.csv(results_table_bystage, file.path(outdir, "eisaR_results_bystage.csv"), row.names = FALSE)

results_filtered_bystage <- build_strict_filtered(results_table_bystage)
write.csv(results_filtered_bystage, file.path(outdir, "eisaR_results_bystage_strict.csv"), row.names = FALSE)

eisa_highlighted_bystage <- build_highlighted(results_list_bystage, v10_genelist)
write.csv(eisa_highlighted_bystage, file.path(outdir, "eisaR_highlighted_bystage.csv"), row.names = FALSE)

# =============================================================================
# STEP 4 -- Sanity check + summary table
# =============================================================================
check_cluster_consistency(results_table_bystage, meta_subset_bystage, cluster_col_bystage)

summary_table_bystage <- build_summary_table(
  results_table_bystage, eisa_highlighted_bystage, meta_subset_bystage, cluster_col_bystage
)
write.csv(summary_table_bystage, file.path(outdir, "eisaR_updown_summary_bystage.csv"), row.names = FALSE)
print(summary_table_bystage)

# =============================================================================
# STEP 5 -- Plots (one set -- there's only one pooled group now)
# =============================================================================
for (cl in names(results_list_bystage)) {
  quad <- plot_eisa_quadrants(results_list_bystage, cl, v10_genelist)
  ggsave(file.path(outdir, paste0("eisaplot_", cl, "_standard.pdf")), quad$standard, width = 8, height = 8)
  ggsave(file.path(outdir, paste0("eisaplot_", cl, "_strict.pdf")),   quad$strict,   width = 8, height = 8)

  ggsave(file.path(outdir, paste0("eisaplot_", cl, "_lollipop.pdf")),
         plot_eisa_lollipop(eisa_highlighted_bystage, cl), width = 8, height = 9)

  ggsave(file.path(outdir, paste0("eisaplot_", cl, "_volcano.pdf")),
         plot_eisa_volcano(eisa_highlighted_bystage, cl), width = 8, height = 7)
}

# =============================================================================
# STEP 6 -- Genome-wide intronic fraction (transcriptional-silence dogma test)
# =============================================================================
intronic_fraction_bystage <- build_intronic_fraction_summary(
  pb$spliced, pb$unspliced, pb$cluster_ids, conditions_bystage
)
write.csv(intronic_fraction_bystage, file.path(outdir, "intronic_fraction_bystage.csv"), row.names = FALSE)
print(intronic_fraction_bystage)

p <- plot_eisa_quadrants_pooled(
  results_list_bystage,
  cl = "all",
  n_labels = 100,
  output_file = "eisaR/bystage//eisaplot_all_clusters_pooled_fancy_50labelled.pdf"
)

p

table(meta_subset_bystage$eisaR_clusters)
table(eisa_highlighted_bystage$direction)

spl <- pb$spliced[["all"]]
write.csv(spl, "eisaR/bystage/spliced_pseudobulk_all.csv")
unspl <- pb$unspliced[["all"]]
write.csv(unspl, "eisaR/bystage/unspliced_pseudobulk_all.csv")


outdir <- "eisaR/bystage/gene_lists"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

eisa_highlighted_bystage %>%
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

my_genes <- c("Smp_078560", "Smp_043030", "Smp_032280", "Smp_059790", "Smp_152300", "Smp_196600", "Smp_060270", "Smp_049160", "Smp_033950", "Smp_194530", "Smp_147400", "Smp_158910", "Smp_130270", "Smp_129500", "Smp_197420", "Smp_054800", "Smp_063110", "Smp_162540", "Smp_169360", "Smp_030250", "Smp_003990", "Smp_091460", "Smp_082780", "Smp_152310", "Smp_036590", "Smp_055420", "Smp_060160", "Smp_049250", "Smp_017990", "Smp_040390", "Smp_008260", "Smp_065110", "Smp_001560", "Smp_071520", "Smp_003700", "Smp_035360", "Smp_054440", "Smp_200670", "Smp_045530", "Smp_212340", "Smp_092320", "Smp_211090", "Smp_053640", "Smp_127690", "Smp_058150", "Smp_027000", "Smp_125220", "Smp_042160", "Smp_137170", "Smp_072370", "Smp_115290", "Smp_169970", "Smp_134560", "Smp_053040", "Smp_006060", "Smp_021160", "Smp_179660", "Smp_053550", "Smp_202560", "Smp_089870", "Smp_068950", "Smp_005790", "Smp_082280", "Smp_092180", "Smp_078700", "Smp_078780", "Smp_202000", "Smp_182880", "Smp_021340", "Smp_105860", "Smp_194950", "Smp_165470", "Smp_145370", "Smp_083730", "Smp_201950", "Smp_147910", "Smp_073470", "Smp_129900", "Smp_017900", "Smp_008770", "Smp_123165")   # your gene list

result <- plot_eisa_quadrants_highlighted(
  results_list_bystage, cl = "all",
  v10_genelist, highlight_genes = my_genes,
  save_csv = "eisaR/bystage//highlighted_roquisgeness_all.csv"
)

result$n_up      # how many of your highlighted genes are significant & up
result$n_down    # how many are significant & down
result$n_ns      # how many weren't significant at all (ns)

ggsave("eisaR/bystage/highlighted_roquisgenes_plot.pdf", result$plot, width = 8, height = 8)

v10_genelist <- read.csv(
  "/Users/teresa.attenborough/r_projects/final_somules/v10_genes_with_descriptions_WBPS19_2024-11-19.csv",
  stringsAsFactors = FALSE, header = TRUE
)
v10_genelist$X <- NULL

tai_genes <- read.csv("/Users/teresa.attenborough/r_projects/final_cercariae/v10_GO_genelists/cercbias_top100_justgenes.csv", header = FALSE)
my_genes <- c(tai_genes$V1)   # your gene list

result <- plot_eisa_quadrants_highlighted(
  results_list_bystage, cl = "all",
  v10_genelist, highlight_genes = my_genes,
  save_csv = "eisaR/bystage//highlighted_taigeness_all.csv"
)

result$n_up      # how many of your highlighted genes are significant & up
result$n_down    # how many are significant & down
result$n_ns      # how many weren't significant at all (ns)

ggsave("eisaR/bystage/highlighted_taigenes100_plot.pdf", result$plot, width = 8, height = 8)

tai_genes <- read.csv("/Users/teresa.attenborough/r_projects/final_cercariae/v10_GO_genelists/cercbias_top200_justgenes.csv", header = FALSE)
my_genes <- c(tai_genes$V1)   # your gene list

result <- plot_eisa_quadrants_highlighted(
  results_list_bystage, cl = "all",
  v10_genelist, highlight_genes = my_genes,
  save_csv = "eisaR/bystage//highlighted_taigeness_all.csv"
)

result$n_up      # how many of your highlighted genes are significant & up
result$n_down    # how many are significant & down
result$n_ns      # how many weren't significant at all (ns)

ggsave("eisaR/bystage/highlighted_taigenes200_plot.pdf", result$plot, width = 8, height = 8)

crosnier_genes <- read.csv("/Users/teresa.attenborough/r_projects/cerc_and_som_MBL/crosnier_proteins.csv", header = FALSE)
my_genes <- c(crosnier_genes$V1)   # your gene list

result <- plot_eisa_quadrants_highlighted(
  results_list_bystage, cl = "all",
  v10_genelist, highlight_genes = my_genes,
  save_csv = "eisaR/bystage//highlighted_crosniergeness_all.csv"
)

result$n_up      # how many of your highlighted genes are significant & up
result$n_down    # how many are significant & down
result$n_ns      # how many weren't significant at all (ns)

ggsave("eisaR/bystage/highlighted_crosnier_plot.pdf", result$plot, width = 8, height = 8)



#Do some more sanity-checking
#Look at spliced/unspliced ratios directly

pb$spliced[["all"]]
pb$unspliced[["all"]]

spl <- pb$spliced[["all"]]
uspl <- pb$unspliced[["all"]]

ratio <- (uspl + 1) / (spl + 1)
#ave
cerc_cols <- grep("cerc", colnames(ratio))
som_cols <- grep("som", colnames(ratio))

ratio_cerc <- rowMeans(ratio[, cerc_cols])
ratio_som <- rowMeans(ratio[, som_cols])
delta_ratio <- log2(ratio_som / ratio_cerc)

resratio <- data.frame(
  gene = rownames(spl),
  ratio_cerc = ratio_cerc,
  ratio_som = ratio_som,
  delta_ratio = delta_ratio
)

ggplot(resratio, aes(delta_ratio)) +
  geom_histogram(bins = 100) +
  theme_bw()

wilcox.test(resratio$delta_ratio, mu = 0)