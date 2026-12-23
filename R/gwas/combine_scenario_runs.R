# =============================================================================
# combine_scenarios.R — collect the populations of several scenarios into one table set
# =============================================================================
library(igraph)
# population_dirs: population folders of the scenario drivers (one per scenario); the GWAS
# of the resolution n_<n_points> and replicate handling of every scenario is used.
# Returns a list of tables, each with the columns H2 and Mc of its scenario:
#   hits         GWAS results with P_Value < p_threshold (SNP, LogP, P_Value, Score, Type)
#   truth        causal SNPs (Shape, Parameter, SNP, Effect)
#   tested       every PPI x shape a GWAS was run for (Score, Type)
#   populations  the folder of every scenario
combine_scenario_runs <- function(population_dirs, n_points = 6, p_threshold = 1e-3,
                                  replicate_handling = "mean_before", full_snp_matrix = NULL) {
  parts <- lapply(population_dirs, function(dir) {
    set_dir <- ppi_set_path(resolution_path(dir, n_points), replicate_handling)
    gwas_file <- file.path(set_dir, "gwas", "gwas_results.csv")
    if (!file.exists(gwas_file)) stop("no gwas/gwas_results.csv in ", set_dir, " (run the scenario first)")
    cfg <- readRDS(file.path(dir, "data", "config.rds"))
    gw <- read.csv(gwas_file, stringsAsFactors = FALSE)
    gw_hits <- gw[gw$P_Value < p_threshold, , drop = FALSE]
    # pre-filter ensemble creation deactivated, not useful
    # gw_hits <- add_ensemble(gw_hits)
    tr <- read.csv(file.path(dir, "data", "truth.csv"), stringsAsFactors = FALSE)
    names(tr)[names(tr) == "Trait"] <- "Shape"
    if ( is.null(full_snp_matrix) ) {
      gw_hits$cluster = rep(0, nrow(gw_hits))
    } else {
      gw_hits = identify_all_clusters(full_snp_matrix, gw_hits)
    }
    tag <- function(d) cbind(data.frame(H2 = rep(cfg$h2, nrow(d)), Mc = rep(cfg$Mc, nrow(d)), seed = rep(cfg$seed, nrow(d))), d)
    list(
      hits = tag(gw_hits),
      truth = tag(tr),
      tested = tag(unique(gw[, c("Score", "Type")])),
      populations = data.frame(H2 = cfg$h2, Mc = cfg$Mc, seed = cfg$seed, Population = dir, N_points = n_points, 
                               stringsAsFactors = FALSE)
    )
  })
  out <- lapply(c(hits = "hits", truth = "truth", tested = "tested", populations = "populations"),
                function(k) do.call(rbind, lapply(parts, `[[`, k)))
  lapply(out, function(d) { rownames(d) <- NULL; d })
}

# Found causal SNPs per scenario, shape, parameter and PPI, from combine_scenario_runs().
# Each shape is evaluated against its own causal SNPs only (compute_power): a hit on a
# causal SNP of another shape is a false positive. Parameter "False_Positives" holds
# the number of such hits; PPIs without any hit appear with Found = 0.
detection_counts <- function(combined) {
  keys <- unique(combined$tested[, c("H2", "Mc", "seed", "Type")])
  rows <- lapply(seq_len(nrow(keys)), function(i) {
    k <- keys[i, ]
    in_key <- function(d){ d$H2 == k$H2 & d$Mc == k$Mc & d$seed == k$seed }
    hits <- combined$hits[in_key(combined$hits) & combined$hits$Type == k$Type, ]
    truth <- combined$truth[in_key(combined$truth) & combined$truth$Shape == k$Type, ]
    scores <- combined$tested$Score[in_key(combined$tested) & combined$tested$Type == k$Type]
    res <- compute_power(hits, truth, scores)
    cbind(data.frame(H2 = k$H2, Mc = k$Mc, seed = k$seed, Shape = k$Type), res)
  })
  out <- do.call(rbind, rows)
  out$Found <- as.integer(out$Found)
  rownames(out) <- NULL
  out
}

# combine the SNPs from all PPIs to one ensemble score - before
# any further analysis or filtering is done. Does not yield good results
# "post" ensemble after clustering and filtering SNPs yields better results
# left here for completeness
add_ensemble <- function(gw_hits) {
  keep <- !is.na(gw_hits$Score) & !startsWith(gw_hits$Score, "true_")
  dup  <- gw_hits[keep, ]
  dup$Score <- "ensemble"
  all_rows <- rbind(gw_hits, dup)
  
  is_ens <- !is.na(all_rows$Score) & all_rows$Score == "ensemble"
  ens    <- all_rows[is_ens, ]
  if (nrow(ens) == 0) return(all_rows)
  
  safe <- function(x, f) if (all(is.na(x))) NA_real_ else f(x, na.rm = TRUE)
  key  <- paste(ens$SNP, ens$Type, sep = "|")
  first <- !duplicated(key)
  
  united <- ens[first, ]
  united$P_Value <- as.numeric(tapply(ens$P_Value, key, safe, f = min)[key[first]])
  united$LogP    <- as.numeric(tapply(ens$LogP,    key, safe, f = max)[key[first]])
  
  out <- rbind(all_rows[!is_ens, ], united)
  rownames(out) <- NULL
  out
}

identify_all_clusters <- function(snp_matrix, gw_hits, ld_threshold = 0.1) {
  
  # Split gw_hits by Score and Type
  hit_groups <- split(
    gw_hits,
    list(gw_hits$Score, gw_hits$Type),
    drop = TRUE
  )
  
  # Process each group independently
  clustered_hits <- lapply(hit_groups, function(group) {
    
    # Identify LD clusters
    subset_matrix <- snp_matrix[, unique(group$SNP), drop = FALSE]
    
    r_matrix <- cor(subset_matrix, use = "pairwise.complete.obs")
    r2_matrix <- r_matrix^2
    diag(r2_matrix) <- 0
    
    adjacency_matrix <- r2_matrix > ld_threshold
    
    graph <- igraph::graph_from_adjacency_matrix(
      adjacency_matrix,
      mode = "undirected",
      diag = FALSE
    )
    
    clusters <- igraph::components(graph)$membership
    
    # Assign cluster IDs to original rows
    group$cluster <- as.integer(
      clusters[match(group$SNP, names(clusters))]
    )
    
    return(group)
  })
  
  # Combine groups
  gw_hits <- do.call(rbind, clustered_hits)
  
  # Reset row names
  rownames(gw_hits) <- NULL
  
  return(gw_hits)
}


