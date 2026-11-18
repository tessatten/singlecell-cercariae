source("eisa_shared_functions.R")

# =============================================================================
# LOAD DATA
# =============================================================================

spliced <- t(read.csv(
  "/Users/teresa.attenborough/r_projects/final_cerc_som_velocity/mature_raw_filtered_cerc_and_som_velo_Nov26.csv",
  row.names = 1
))

unspliced <- t(read.csv(
  "/Users/teresa.attenborough/r_projects/final_cerc_som_velocity/nascent_raw_filtered_cerc_and_som_velo_Nov26.csv",
  row.names = 1
))

meta <- read.csv(
  "/Users/teresa.attenborough/r_projects/final_cerc_som_velocity/meta_filtered_cerc_and_som_velo_Nov26.csv",
  row.names = 1
)

meta <- meta |>
  dplyr::mutate(
    sex_stage = paste(sex, stage, sep = "_")
  )

rename_map <- c(
  "cercariae Anterior cell mass" = "cercariae Anterior oesophagus",
  "cercariae Body circ. muscles" = "cercariae Body circular muscles",
  "cercariae Body protonephridial tubules" = "cercariae Body excretory tubes",
  "cercariae Body long. muscles" = "cercariae Body longitudinal muscles",
  "cercariae Ant. body tegument" = "cercariae Anterior body tegument",
  "cercariae Pseudostriated muscles" = "cercariae Tail pseudo-striated muscles ",
  "cercariae Tail circ. & long. muscles" = "cercariae Tail circular & longitudinal muscles",
  "cercariae Tail protonephridial tubules" = "cercariae Tail excretory tubes"
)

meta$stage_JUNE_ID <- ifelse(
  meta$stage_JUNE_ID %in% names(rename_map),
  rename_map[meta$stage_JUNE_ID],
  meta$stage_JUNE_ID
)

# =============================================================================
# USE ALL CLUSTERS
# =============================================================================

meta_subset <- meta

# =============================================================================
# PSEUDOBULK ALL CLUSTERS
# =============================================================================

pb <- build_pseudobulk(
  meta,
  spliced,
  unspliced,
  cluster_col = "stage_JUNE_ID",
  sample_col = "sex_stage"
)

# =============================================================================
# INTRONIC FRACTION FOR ALL CLUSTERS
# =============================================================================

intronic_fraction <- purrr::imap_dfr(
  pb$spliced,
  function(spliced_mat, cl) {
    
    unspliced_mat <- pb$unspliced[[cl]]
    
    data.frame(
      cluster = cl,
      sample = colnames(spliced_mat),
      spliced = colSums(spliced_mat),
      unspliced = colSums(unspliced_mat)
    ) |>
      dplyr::mutate(
        total = spliced + unspliced,
        intronic_fraction = unspliced / total
      )
  }
)

write.csv(
  intronic_fraction,
  "intronic_fraction_all_clusters_using_nac.csv",
  row.names = FALSE
)

intronic_fraction

library(dplyr)
library(purrr)

intronic_fraction_cluster_stage <-
  meta |>
  mutate(cell = rownames(meta)) |>
  split(list(meta$stage_JUNE_ID, meta$stage), drop = TRUE) |>
  imap_dfr(function(df, group_name) {
    
    cells <- df$cell
    
    spliced_total <- sum(spliced[, cells, drop = FALSE])
    unspliced_total <- sum(unspliced[, cells, drop = FALSE])
    
    parts <- strsplit(group_name, "\\.")[[1]]
    
    data.frame(
      cluster = parts[1],
      stage = parts[2],
      n_cells = length(cells),
      spliced = spliced_total,
      unspliced = unspliced_total,
      intronic_fraction =
        unspliced_total / (spliced_total + unspliced_total)
    )
  })

write.csv(
  intronic_fraction_cluster_stage,
  "intronic_fraction_all_clusters_stages_using_nac.csv",
  row.names = FALSE
)


##################################################
library(dplyr)
library(purrr)

meta2 <- meta |>
  mutate(cell = rownames(meta))

groups <- split(
  meta2,
  interaction(
    meta2$stage_JUNE_ID,
    meta2$stage,
    drop = TRUE
  )
)

intronic_comparison <- imap_dfr(groups, function(df, grp) {
  
  cells <- df$cell
  
  # pooled statistic
  pooled_spliced <- sum(spliced[, cells, drop = FALSE])
  pooled_unspliced <- sum(unspliced[, cells, drop = FALSE])
  
  pooled_fraction <-
    pooled_unspliced /
    (pooled_spliced + pooled_unspliced)
  
  # EISA-style statistic
  by_sample <- split(
    df$cell,
    df$sex_stage
  )
  
  sample_fracs <- sapply(by_sample, function(sample_cells) {
    
    s <- sum(spliced[, sample_cells, drop = FALSE])
    u <- sum(unspliced[, sample_cells, drop = FALSE])
    
    u / (s + u)
  })
  
  mean_sample_fraction <- mean(sample_fracs)
  
  data.frame(
    cluster = df$stage_JUNE_ID[1],
    stage = df$stage[1],
    n_cells = length(cells),
    
    pooled_fraction = pooled_fraction,
    mean_sample_fraction = mean_sample_fraction,
    
    difference =
      mean_sample_fraction - pooled_fraction,
    
    abs_difference =
      abs(mean_sample_fraction - pooled_fraction),
    
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}) |>
  arrange(desc(abs_difference))

write.csv(
  intronic_comparison,
  "intronic_fraction_comparison_using_nac.csv",
  row.names = FALSE
)
intronic_comparison

stage_intronic_fraction <- lapply(
  unique(meta$stage),
  function(st) {
    
    cells <- rownames(meta)[meta$stage == st]
    
    spliced_total <- sum(
      spliced[, cells, drop = FALSE]
    )
    
    unspliced_total <- sum(
      unspliced[, cells, drop = FALSE]
    )
    
    data.frame(
      stage = st,
      n_cells = length(cells),
      spliced = spliced_total,
      unspliced = unspliced_total,
      intronic_fraction =
        unspliced_total /
        (spliced_total + unspliced_total)
    )
  }
) |>
  bind_rows()

stage_intronic_fraction

stage_intronic_comparison <- lapply(
  unique(meta$stage),
  function(st) {
    
    stage_meta <- meta[meta$stage == st, ]
    
    # pooled
    cells <- rownames(stage_meta)
    
    pooled_spliced <- sum(spliced[, cells, drop = FALSE])
    pooled_unspliced <- sum(unspliced[, cells, drop = FALSE])
    
    pooled_fraction <-
      pooled_unspliced /
      (pooled_spliced + pooled_unspliced)
    
    # mean across sex-stage pseudobulks
    sample_fracs <- sapply(
      split(rownames(stage_meta), stage_meta$sex_stage),
      function(sample_cells) {
        
        s <- sum(spliced[, sample_cells, drop = FALSE])
        u <- sum(unspliced[, sample_cells, drop = FALSE])
        
        u / (s + u)
      }
    )
    
    data.frame(
      stage = st,
      pooled_fraction = pooled_fraction,
      mean_sample_fraction = mean(sample_fracs),
      difference = mean(sample_fracs) - pooled_fraction
    )
  }
) |>
  bind_rows()

stage_intronic_comparison

head(intronic_comparison$cluster)

