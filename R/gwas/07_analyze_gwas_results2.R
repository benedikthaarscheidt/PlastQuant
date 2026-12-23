# =============================================================================
# 06_analyze_gwas_results.R — summarise the GWAS results of all scenarios
# =============================================================================
# WHAT IT DOES: Summarises, per plasticity index, how many causal SNPs are found in
#   every heritability scenario (h2 x causal SNPs per parameter). A parameter is
#   always the parameter of one shape ("shape: parameter"); its causal SNPs are
#   searched only in the GWAS of that shape, and a hit on a SNP that is not causal
#   for that shape is a false positive of that shape. Draws count/fraction heatmaps,
#   precision and recall per PPI, true/false positives, and PPI coverage summaries.
# REQUIRES:     The tables of R/gwas/scenarios/combine_scenarios.R (run the scenarios first).
# PRODUCES:     TODO Under COMBINED_DIR: plots/gwas_scenario_summary.pdf,
#               precision_recall_per_ppi.csv, recall_per_shape_parameter.csv.
# HOW TO RUN:   Rscript --vanilla R/gwas/07_analyze_gwas_results2.R   (from the repo root)
# -----------------------------------------------------------------------------
# PARAMETERS — set these before sourcing (guarded defaults)
#   COMBINED_DIR  path, default output/combined_scenarios   tables of combine_scenarios.R [COMMON]
# =============================================================================
options(warn = -1)  # silence warnings even if the project .Rprofile was not loaded
library(pheatmap)
library(ggplot2)

if (!exists("COMBINED_DIR")) COMBINED_DIR <- here::here("output", "combined_scenarios")

## Group clustered SNPs per patch and flag clusters containing causal SNPs

truth_file   <- file.path(COMBINED_DIR, "causal_snps_truth.csv")
cluster_file <- file.path(COMBINED_DIR, "gwas_hits.csv")      # <-- adjust to your second file name

run_cols   <- c("H2", "Mc", "seed", "Shape")          # defines a run (truth file)
patch_cols <- c("H2", "Mc", "seed", "Score", "Type")  # defines a patch (cluster file)

## ---- Read data -------------------------------------------------------------
read_input <- function(file, required, char_cols) {
  df <- read.csv(file, sep = ",", stringsAsFactors = FALSE, strip.white = TRUE,
                 colClasses = setNames(rep("character", length(char_cols)), char_cols))
  missing <- setdiff(required, names(df))
  if (length(missing) > 0)
    stop(file, " lacks column(s): ", paste(missing, collapse = ", "))
  df
}

truth <- read_input(truth_file,
                    c(run_cols, "Parameter", "SNP", "Effect"),
                    c("Shape", "SNP"))
snps  <- read_input(cluster_file,
                    c("H2", "Mc", "seed", "SNP", "LogP", "P_Value",
                      "Score", "Type", "cluster"),
                    c("Score", "Type", "SNP"))

make_key <- function(df, cols) do.call(paste, c(unname(df[cols]), sep = "|"))

if (anyNA(snps$cluster)) {
  warning(sum(is.na(snps$cluster)), " rows without a cluster value were dropped")
  snps <- snps[!is.na(snps$cluster), ]
}

## ---- Causal status of every SNP row ----------------------------------------
# Type in the cluster file corresponds to Shape in the truth file
run_key   <- make_key(snps, c("H2", "Mc", "seed", "Type"))
truth_key <- paste(make_key(truth, run_cols), truth$SNP)

unmatched <- setdiff(unique(run_key), unique(make_key(truth, run_cols)))
if (length(unmatched) > 0)
  warning(length(unmatched), " run(s) not found in ", truth_file, ", e.g. ",
          unmatched[1])

hit         <- match(paste(run_key, snps$SNP), truth_key)   # NA = not causal
is_causal   <- !is.na(hit)
snps$Parameter <- truth$Parameter[hit]                       # NA if not causal

## ---- One row per cluster ---------------------------------------------------
patch_key <- make_key(snps, patch_cols)
grp       <- match(paste(patch_key, snps$cluster),
                   unique(paste(patch_key, snps$cluster)))   # cluster id, file order

snps$numSNPs <- ave(seq_len(nrow(snps)), grp,
                    FUN = function(i) length(unique(snps$SNP[i])))
snps$hasCausalSNP <- ave(as.integer(is_causal), grp, FUN = max) > 0

# per cluster: first causal SNP if there is one, otherwise the first SNP
ord <- order(grp, !is_causal)               # stable: keeps file order within ties
sel <- ord[!duplicated(grp[ord])]

first_snp_df <- snps[sel, c("H2", "Mc", "seed", "SNP", "LogP", "P_Value",
                            "Score", "Type", "Parameter",
                            "cluster", "numSNPs", "hasCausalSNP")]
rownames(first_snp_df) <- NULL
first_snp_df$H2perSNP <- first_snp_df$H2 / first_snp_df$Mc

single_snp_df = first_snp_df[first_snp_df$numSNPs==1,]

# heuristically_bad_scores = c('ensemble','APC','D_slope','ESPI','ESPIID','EVS','FW','NRW','PPF','PQ','PR','PSI','RN','RNN','RTR','SI')
heuristically_bad_scores = c("ensemble","post", "APC","EVS","FW","PPF","PSI","RN","RTR","SI","D_slope", "CEV")
# CEV removed, as it has identical results to CV_t, the others are Scores with precision < 0.85

create_post = function(snp_df, exclude, name) {
  sc <- snp_df$Score
  df <- snp_df[!(startsWith(sc, "true_") | sc %in% exclude), ]
  
  # per H2, Mc, seed, Type and SNP keep only the row with the highest LogP
  df <- df[order(-df$LogP), ]
  df <- df[!duplicated(df[c("H2", "Mc", "seed", "Type", "SNP")]), ]
  df <- df[order(as.integer(rownames(df))), ]
  df$Score <- name
  df2 <- rbind(snp_df, df)
}
single_snp_df <- create_post(single_snp_df, "ensemble", "post")
single_snp_df <- create_post(single_snp_df, heuristically_bad_scores, "heur")

## ---- Analytical summaries of single_snp_df ---------------------------------
# Number of clusters per Parameter > Type > Score > H2 > Mc
count_clusters <- function(df) {
  group_cols <- c("Parameter", "Type", "Score", "H2", "Mc")
  g <- df[, group_cols]
  if (nrow(g) == 0) return(cbind(g, numClusters = integer(0)))
  
  # NA is kept as its own group (Parameter is NA when there is no causal SNP)
  key <- do.call(paste, c(lapply(g, function(x) ifelse(is.na(x), "<NA>", as.character(x))),
                          sep = "|"))
  first <- !duplicated(key)
  out   <- g[first, ]
  out$numClusters <- as.integer(table(factor(key, levels = key[first])))
  out <- out[do.call(order, unname(out[group_cols])), ]
  rownames(out) <- NULL
  out
}

# 1) clusters containing a causal SNP
found_causal_snps    <- count_clusters(single_snp_df[single_snp_df$hasCausalSNP, ])
found_causal_snps$recall=found_causal_snps$numClusters/(found_causal_snps$Mc*10)
# 2) clusters without a causal SNP (Parameter is NA for all of them)
found_noncausal_snps <- count_clusters(single_snp_df[!single_snp_df$hasCausalSNP, ])
found_noncausal_snps$Parameter <- "any"

## ---- Precision per Type, Score, H2, Mc -------------------------------------
key_cols_1 <- c("Type", "Score", "H2", "Mc")
key_cols_2 <- c("Type", "Parameter", "Score", "H2", "Mc")

# sum numClusters over Parameter for each key
sum_by_key <- function(df, name, key_cols) {
  if (nrow(df) == 0) {
    out <- df[0, key_cols]
    out[[name]] <- integer(0)
    return(out)
  }
  out <- aggregate(df$numClusters, df[key_cols], sum)
  names(out)[names(out) == "x"] <- name
  out
}

create_precision_df <- function(key_cols) {
  out <- merge(sum_by_key(found_causal_snps,    "true_positives", key_cols),
                        sum_by_key(found_noncausal_snps, "false_positives", key_cols),
                        by = key_cols, all = TRUE)
  out$true_positives[is.na(out$true_positives)]   <- 0   # default 0
  out$false_positives[is.na(out$false_positives)] <- 0
  
  total <- out$true_positives + out$false_positives
  out$precision <- ifelse(total == 0, NA,
                                   out$true_positives / total)
  key <- key_cols
  
  # all combinations of the values that occur in each field
  grid <- expand.grid(lapply(out[key], unique), stringsAsFactors = FALSE)
  
  # remember which combinations already exist, then merge in the missing ones
  existing <- do.call(paste, c(grid[key], sep = "|")) %in%
    do.call(paste, c(out[key], sep = "|"))
  out <- merge(grid, out, by = key, all.x = TRUE)
  added <- !existing[match(do.call(paste, c(out[key], sep = "|")),
                           do.call(paste, c(grid[key], sep = "|")))]
  
  # added rows get 0 for the counts and the precision
  out[added, c("true_positives", "false_positives", "precision")] <- 0
  
  out$H2perSNP <- out$H2 / out$Mc
  out
}

precision_df <- create_precision_df(key_cols_1)
recall_df <- create_precision_df(key_cols_2)
recall_df$recall <- recall_df$true_positives / (recall_df$Mc * 10)
recall_df$Parameter[is.na(recall_df$Parameter)] <- "any"

## ---- Order of the Scores ---------------------------------------------------
# 1) starting with "true_", 2) "ensemble", 3) "post", 4) "heur"
# 5) the rest; within each group alphabetically, ignoring case
score_group <- function(s) {
  ifelse(startsWith(s, "true_"), 1L,
         ifelse(s == "ensemble",        2L,
                ifelse(s == "post",        3L,
                       ifelse(s == "heur",  4L, 5L))))
}

score_levels <- function(s) {
  u <- unique(as.character(s))
  u[order(score_group(u), tolower(u))]   # group first, then alphabetical ignoring case
}


plots_dir <- file.path(COMBINED_DIR, "plots")
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
pdf(file.path(plots_dir, "gwas_scenario_summary.pdf"), width = 16, height = 12)


# plot_score_heatmap_causal(single_snp_df, combo_axis = "x")   # combinations on the x-axis
# ggsave("heatmap_single_snp_causal.png", p, width = 8, height = 11, dpi = 150)

## Heatmap of single_snp_df: number of entries per H2, Mc and Score,
## optionally split by hasCausalSNP.
##
## The H2/Mc combinations form one axis, ordered by H2perSNP (= H2 / Mc), ties
## broken by the lower Mc first. Labels read "H2perSNP | H2/Mc", e.g. "0.04 | 0.2/5".
##   split_causal = FALSE (default): one row per H2/Mc combination
##   split_causal = TRUE : every combination appears twice (TRUE first, then FALSE),
##                         labels read "H2perSNP | H2/Mc | hasCausalSNP"
## Dark lines separate groups of equal H2perSNP; with the split, light lines
## also separate the other H2/Mc combinations.
## combo_axis = "y" puts the combinations on the y-axis (default), "x" on the x-axis.

library(ggplot2)

plot_score_heatmap_flex <- function(df, split_causal = FALSE, combo_axis = c("y", "x")) {
  combo_axis <- match.arg(combo_axis)
  stopifnot(all(c("H2", "Mc", "Score") %in% names(df)))
  df$Score <- factor(df$Score, levels = score_levels(df$Score))
  
  key_cols <- c("H2", "Mc")
  if (split_causal) {
    stopifnot("hasCausalSNP" %in% names(df))
    df$hasCausalSNP <- as.logical(df$hasCausalSNP)
    if (anyNA(df$hasCausalSNP)) {
      warning(sum(is.na(df$hasCausalSNP)), " rows with missing hasCausalSNP were dropped")
      df <- df[!is.na(df$hasCausalSNP), ]
    }
    key_cols <- c(key_cols, "hasCausalSNP")
  }
  
  # H2 / Mc combinations, sorted by H2perSNP, then by Mc
  combos <- unique(df[c("H2", "Mc")])
  combos$H2perSNP <- round(combos$H2 / combos$Mc, 8)   # rounding makes equal values compare equal
  combos <- combos[order(combos$H2perSNP, combos$Mc), ]
  n_combo <- nrow(combos)
  
  # one row definition per combination (and hasCausalSNP value, TRUE first)
  fmt <- function(x) trimws(formatC(x, format = "g", digits = 6))
  if (split_causal) {
    k    <- 2L
    rows <- merge(combos, data.frame(hasCausalSNP = c(TRUE, FALSE)), by = NULL)
    rows <- rows[order(rows$H2perSNP, rows$Mc, !rows$hasCausalSNP), ]
  } else {
    k    <- 1L
    rows <- combos
  }
  rows$label <- paste0(fmt(rows$H2perSNP), " | ", fmt(rows$H2), "/", fmt(rows$Mc),
                       if (split_causal) paste0(" | ", rows$hasCausalSNP) else "")
  n_rows <- nrow(rows)
  
  # number of entries per key and Score (0 where there is no entry)
  counts <- aggregate(list(n = rep(1L, nrow(df))), df[c(key_cols, "Score")], sum)
  grid   <- merge(rows[c(key_cols, "label")],
                  data.frame(Score = sort(unique(df$Score))), by = NULL)
  counts <- merge(grid, counts, by = c("Score", key_cols ), all.x = TRUE)
  counts$n[is.na(counts$n)] <- 0L
  
  # boundaries after row i (between row i and i + 1)
  combo_end <- k * seq_len(n_combo - 1)                       # between H2/Mc combinations
  group_end <- k * which(diff(combos$H2perSNP) != 0)          # between H2perSNP groups
  
  # on the y-axis the first row is shown at the top
  lev <- if (combo_axis == "y") rev(rows$label) else rows$label
  counts$combo <- factor(counts$label, levels = lev)
  
  # white label on dark tiles, black on light ones
  rel <- (counts$n - min(counts$n)) / max(1, max(counts$n) - min(counts$n))
  counts$label_colour <- ifelse(rel > 0.6, "white", "black")
  
  combo_lab <- if (split_causal) "H2perSNP | H2/Mc | hasCausalSNP" else "H2perSNP | H2/Mc"
  title <- if (split_causal) "Number of entries per H2, Mc, hasCausalSNP and Score"
  else "Number of entries per H2, Mc and Score"
  
  if (combo_axis == "y") {
    p <- ggplot(counts, aes(x = Score, y = combo, fill = n)) + labs(x = "Score", y = combo_lab)
    sep <- list(if (split_causal) geom_hline(yintercept = n_rows - combo_end + 0.5,
                                             colour = "grey70", linewidth = 0.3),
                geom_hline(yintercept = n_rows - group_end + 0.5, colour = "grey30", linewidth = 0.5))
    x_text <- element_text()
  } else {
    p <- ggplot(counts, aes(x = combo, y = Score, fill = n)) + labs(x = combo_lab, y = "Score")
    sep <- list(if (split_causal) geom_vline(xintercept = combo_end + 0.5,
                                             colour = "grey70", linewidth = 0.3),
                geom_vline(xintercept = group_end + 0.5, colour = "grey30", linewidth = 0.5))
    x_text <- element_text(angle = 45, hjust = 1)
  }
  
  p +
    geom_tile(colour = "white") +
    geom_text(aes(label = n, colour = label_colour), size = 3) +
    sep +
    scale_colour_identity() +
    scale_fill_gradient(name = "Entries", low = "#f7fbff", high = "#08519c") +
    ggtitle(title) +
    theme_minimal() +
    theme(panel.grid = element_blank(), axis.text.x = x_text)
}

p <- plot_score_heatmap_flex(single_snp_df, split_causal = FALSE)   # or TRUE
print(p)
p2 <- plot_score_heatmap_flex(single_snp_df, split_causal = TRUE)   # or TRUE
print(p2)
# plot_score_heatmap_flex(single_snp_df, split_causal = TRUE, combo_axis = "x")
# ggsave("heatmap_single_snp.png", p, width = 8, height = 8, dpi = 150)

## recall_precision_per_score from precision_df

library(ggplot2)

## ---- Table per Score -------------------------------------------------------
sums <- aggregate(precision_df[c("true_positives", "false_positives", "Mc")],
                  by = list(Score = precision_df$Score), FUN = sum)

recall_precision_per_score <- data.frame(
  Score           = sums$Score,
  true_positives  = sums$true_positives,
  false_positives = sums$false_positives,
  total_causals   = 10*sums$Mc,
  stringsAsFactors = FALSE
)

# TODO total_causals should be multiplied with the number of parameters which depend on Type

tp_fp <- recall_precision_per_score$true_positives + recall_precision_per_score$false_positives
recall_precision_per_score$recall    <- recall_precision_per_score$true_positives /
  recall_precision_per_score$total_causals
recall_precision_per_score$precision <- ifelse(tp_fp == 0, 0,
                                               recall_precision_per_score$true_positives / tp_fp)
#correct recall for true_c, _k, _psi, _w, as these Scores are only present when their parameter is present
recall_precision_per_score$recall[recall_precision_per_score$Score == "true_c"] =
  recall_precision_per_score$recall[recall_precision_per_score$Score == "true_c"]*2
recall_precision_per_score$recall[recall_precision_per_score$Score == "true_w"] =
  recall_precision_per_score$recall[recall_precision_per_score$Score == "true_w"]*2
recall_precision_per_score$recall[recall_precision_per_score$Score == "true_k"] =
  recall_precision_per_score$recall[recall_precision_per_score$Score == "true_k"]*2
recall_precision_per_score$recall[recall_precision_per_score$Score == "true_psi"] =
  recall_precision_per_score$recall[recall_precision_per_score$Score == "true_psi"]*4

sc <- recall_precision_per_score$Score
recall_precision_per_score <- recall_precision_per_score[order(score_group(sc), tolower(sc)), ]
rownames(recall_precision_per_score) <- NULL

## recall_precision_per_score_and_param from recall_df, in two steps.



## ---- Step 1: like recall_precision_per_score, grouped by Score and Parameter
## (the rows with Parameter "any" are included as a group of their own) -------
recall_per_param <- function(input_recall_df) {
  sums <- aggregate(input_recall_df[c("true_positives", "false_positives", "Mc")],
                    by = list(Score = input_recall_df$Score, Parameter = input_recall_df$Parameter),
                    FUN = sum)
  
  r <- data.frame(Score           = sums$Score,
                  Parameter       = sums$Parameter,
                  true_positives  = sums$true_positives,
                  false_positives = sums$false_positives,
                  total_causals   = 10*sums$Mc,
                  stringsAsFactors = FALSE)
  
  tp_fp       <- r$true_positives + r$false_positives
  r$recall    <- r$true_positives / r$total_causals
  r$precision <- ifelse(tp_fp == 0, 0, r$true_positives / tp_fp)
  
  ## ---- Step 2: rows with Parameter != "any" take false_positives from the
  ## "any" row with the same Score (0 if there is none); precision is recalculated
  is_any <- as.character(r$Parameter) %in% "any"
  fp_any <- r$false_positives[is_any][match(r$Score, r$Score[is_any])]
  fp_any[is.na(fp_any)] <- 0
  r$false_positives[!is_any] <- fp_any[!is_any]
  
  tp_fp       <- r$true_positives + r$false_positives
  r$precision <- ifelse(tp_fp == 0, 0, r$true_positives / tp_fp)
  
  ## ---- Order: Score as above, within a Score by Parameter ---------------------
  param_num <- suppressWarnings(as.numeric(as.character(r$Parameter)))
  r <- r[order(score_group(r$Score), tolower(r$Score), param_num, as.character(r$Parameter)), ]
  
  ## ---- Finally: remove the rows with Parameter "any" --------------------------
  r <- r[!(as.character(r$Parameter) %in% "any"), ]
  rownames(r) <- NULL
  r
}
recall_precision_per_score_and_param <- recall_per_param(recall_df)


## ---- Paired bar plot with two y-axes ---------------------------------------
# Recall (left bar) uses the left axis, precision (right bar) the right axis.
# Precision is drawn scaled by k so that both highest bars have the same height;
# the right axis undoes the scaling, so its labels show the real precision.
plot_precision_recall <- function(recall_precision_per_score, additional_title = "") {
  max_recall    <- max(recall_precision_per_score$recall, na.rm = TRUE)
  max_precision <- max(recall_precision_per_score$precision, na.rm = TRUE)
  k <- if (max_recall > 0 && max_precision > 0) max_recall / max_precision else 1
  
  plot_df <- rbind(
    data.frame(Score = recall_precision_per_score$Score, metric = "Recall",
               value = recall_precision_per_score$recall),
    data.frame(Score = recall_precision_per_score$Score, metric = "Precision",
               value = recall_precision_per_score$precision))
  plot_df$Score  <- factor(plot_df$Score, levels = recall_precision_per_score$Score)
  plot_df$metric <- factor(plot_df$metric, levels = c("Recall", "Precision"))  # recall left
  plot_df$height <- ifelse(plot_df$metric == "Precision", plot_df$value * k, plot_df$value)
  
  col_recall    <- "#2171b5"
  col_precision <- "#fd8d3c"
  
  p <- ggplot(plot_df, aes(x = Score, y = height, fill = metric)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    geom_text(aes(label = sprintf("%.2f", value)),          # real values, not scaled
              position = position_dodge(width = 0.8), vjust = -0.3, size = 3) +
    scale_fill_manual(values = c(Recall = col_recall, Precision = col_precision), name = NULL) +
    scale_y_continuous(name = "Recall",
                       limits = c(0, NA), expand = expansion(mult = c(0, 0.08)),
                       sec.axis = sec_axis(~ . / k, name = "Precision")) +
    labs(x = "Score", title = paste0("Recall and precision per Score", additional_title)) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid.major.x = element_blank(),
          axis.title.y.left  = element_text(colour = col_recall),
          axis.text.y.left   = element_text(colour = col_recall),
          axis.title.y.right = element_text(colour = col_precision),
          axis.text.y.right  = element_text(colour = col_precision))
  
  print(p)
  # ggsave("recall_precision_per_score.png", p, width = 9, height = 5, dpi = 150)
}

plot_precision_recall(recall_precision_per_score = recall_precision_per_score)
for(single_par in unique(recall_precision_per_score_and_param$Parameter)) {
  plot_precision_recall(recall_precision_per_score = 
                          recall_precision_per_score_and_param[recall_precision_per_score_and_param$Parameter==single_par &
                                                                 (!startsWith(recall_precision_per_score_and_param$Score,"true")
                                                                  | recall_precision_per_score_and_param$Score == paste0("true_", single_par))
                                                               & recall_precision_per_score_and_param$Score != "ensemble", ],
                        additional_title = paste(" for parameter",single_par))
}

d2 <- data.frame()
for (single_type in unique(recall_df$Type)) {
  recall_precision_per_score_and_param_x <- recall_per_param(recall_df[recall_df$Type==single_type,])
  plot_precision_recall(recall_precision_per_score = 
                        recall_precision_per_score_and_param_x[recall_precision_per_score_and_param_x$Parameter=="a" &
                                                                  (!startsWith(recall_precision_per_score_and_param_x$Score,"true")
                                                                   | recall_precision_per_score_and_param_x$Score == "true_a")
                                                                & recall_precision_per_score_and_param_x$Score != "ensemble", ],
                        additional_title = paste(" for parameter a of", single_type, "reaction norms"))
  d2addon <- recall_precision_per_score_and_param_x
  d2addon$Type <- single_type
  d2 <- rbind(d2, d2addon)
}

d2 <- d2[d2$Score == "post" & d2$Parameter == "a",c("Type","true_positives")]

d <- recall_precision_per_score_and_param[recall_precision_per_score_and_param$Score=="post" & 
                                            recall_precision_per_score_and_param$Parameter %in% 
                                            c("a", "c", "k", "psi", "w"),c("Parameter","true_positives")]

barplot(d[[2]], names.arg = d[[1]], horiz = TRUE, las = 1, col = "#2171b5",
        xlab = names(d)[2], ylab = names(d)[1])


barplot(d2[[2]], names.arg = d2[[1]], horiz = TRUE, las = 1, col = "#2171b5",
        xlab = names(d2)[2], ylab = names(d2)[1])


plot_precision_recall(recall_precision_per_score = recall_precision_per_score[startsWith(recall_precision_per_score$Score,"true"),])

dev.off()



