# 99_check_auc.R - verify AUC direction after score flipping
source("scripts/00_config.R")
suppressPackageStartupMessages({library(survival); library(timeROC)})

m <- readRDS(file.path(dirs$processed, "model_object.rds"))
cat("score_flip:", m$score_flip, "\n")

# TCGA: recompute AUC with flipped direction
t <- readRDS(file.path(dirs$raw, "tcga_skcm_parsed.rds"))
tr <- read.csv(file.path(dirs$tables, "tcga_risk_scores.csv"))
roc_raw <- timeROC(T = tr$time, delta = tr$event, marker = tr$risk,
                   cause = 1, times = c(365, 1095, 1825))
cat("TCGA AUC (saved score):", round(roc_raw$AUC, 3), "\n")
roc_flip <- timeROC(T = tr$time, delta = tr$event, marker = -tr$risk,
                    cause = 1, times = c(365, 1095, 1825))
cat("TCGA AUC (flipped score):", round(roc_flip$AUC, 3), "\n")

# GEO: recompute with both directions
g <- read.csv(file.path(dirs$tables, "gse65904_dss_risk.csv"))
for (dir in c(1, -1)) {
  r <- timeROC(T = g$time, delta = g$event, marker = dir * g$risk,
               cause = 1, times = c(365, 1095, 1825))
  cat(sprintf("GEO DSS AUC (marker x %d): %s\n", dir, paste(round(r$AUC, 3), collapse = "/")))
}
