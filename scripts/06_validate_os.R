# 06_validate_os.R - Strict OS external validation in GSE19234 (GPL570, Affymetrix)
# Uses the frozen TCGA-derived coefficients; no refitting in the validation cohort.
# Run from project root: Rscript scripts/06_validate_os.R

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else "scripts/06_validate_os.R"
script_dir <- dirname(normalizePath(script_path, winslash = "/", mustWork = FALSE))
setwd(normalizePath(file.path(script_dir, ".."), winslash = "/", mustWork = TRUE))

source("scripts/00_config.R")
set.seed(seed)
msg <- function(...) cat(sprintf(...), "\n")

suppressPackageStartupMessages({
  library(survival); library(timeROC); library(GEOquery); library(Biobase)
  library(data.table)
})

# ------------------------------------------------------------------
# 1. Parse GSE19234 series matrix
# ------------------------------------------------------------------
geo_file <- file.path(dirs$raw, "GSE19234_series_matrix.txt.gz")
gset <- GEOquery::getGEO(filename = geo_file, GSEMatrix = TRUE,
                         getGPL = FALSE, returnType = "ExpressionSet")
expr <- Biobase::exprs(gset)              # probes x samples
pdata <- Biobase::pData(gset)
msg("GSE19234 raw: %d probes x %d samples", nrow(expr), ncol(expr))

# GEOquery splits !Sample_characteristics_ch1 into dedicated pData columns,
# e.g. "days lived since metastasis:ch1" and "staus dead or alive:ch1" (sic).
get_field <- function(key) {
  hit <- grep(paste0("^", gsub(" ", "\\\\s*", key), ":ch1$"),
              colnames(pdata), ignore.case = TRUE, value = TRUE)
  if (!length(hit)) return(rep(NA_character_, nrow(pdata)))
  as.character(pdata[[hit[1]]])
}
os_time <- suppressWarnings(as.numeric(get_field("days lived since metastasis")))
os_event <- suppressWarnings(as.numeric(get_field("staus dead or alive")))
age <- suppressWarnings(as.numeric(get_field("age")))
diag_days <- suppressWarnings(as.numeric(get_field("days since initial diagnosis")))
sample_id <- rownames(pdata)

clin <- data.frame(sample = sample_id, time = os_time, event = os_event,
                   age = age, diag_days = diag_days,
                   stringsAsFactors = FALSE)
msg("OS annotated: n=%d, events=%d, time range=%g-%g",
    sum(!is.na(clin$time)), sum(clin$event, na.rm = TRUE),
    min(clin$time, na.rm = TRUE), max(clin$time, na.rm = TRUE))

# ------------------------------------------------------------------
# 2. Map GPL570 probes -> gene symbols
# ------------------------------------------------------------------
annot_file <- file.path(dirs$raw, "GPL570.annot.gz")
con <- gzcon(file(annot_file, open = "rb"))
lines <- readLines(con, warn = FALSE)
close(con)
start <- grep("platform_table_begin", lines, ignore.case = TRUE)[1]
end <- grep("platform_table_end", lines, ignore.case = TRUE)[1]
tab_lines <- lines[(start + 1):(end - 1)]
ann <- fread(text = paste(tab_lines, collapse = "\n"), sep = "\t",
             data.table = FALSE, na.strings = c("", "NA", "---"))
msg("GPL570 annotation: %d rows, columns: %s", nrow(ann),
    paste(head(colnames(ann), 12), collapse = ", "))
sym_col <- grep("^Gene.?symbol$", colnames(ann), ignore.case = TRUE, value = TRUE)[1]
id_col <- grep("^ID$", colnames(ann), value = TRUE)[1]
if (is.na(sym_col) || is.na(id_col)) stop("Cannot find ID / Gene symbol columns")
map <- ann[, c(id_col, sym_col)]
colnames(map) <- c("probe", "symbol")
map <- map[!is.na(map$symbol) & map$symbol != "", ]
map <- map[!grepl("///", map$symbol), ]      # drop multi-gene probes
map <- map[!duplicated(map$probe), ]
msg("Probe->symbol map: %d probes, %d unique symbols", nrow(map), length(unique(map$symbol)))

idx <- match(rownames(expr), map$probe)
sym <- map$symbol[idx]
keep <- !is.na(sym)
expr_sym <- expr[keep, , drop = FALSE]
rownames(expr_sym) <- sym[keep]
# Collapse duplicate symbols: keep probe with highest mean expression
ord <- order(rowMeans(expr_sym, na.rm = TRUE), decreasing = TRUE)
expr_sym <- expr_sym[ord, , drop = FALSE]
expr_sym <- expr_sym[!duplicated(rownames(expr_sym)), , drop = FALSE]
msg("GSE19234 symbol matrix: %d genes x %d samples", nrow(expr_sym), ncol(expr_sym))

# ------------------------------------------------------------------
# 3. Apply frozen TCGA model (no refitting)
# ------------------------------------------------------------------
model <- readRDS(file.path(dirs$processed, "model_object.rds"))
coefs <- model$coef
flip <- model$score_flip
genes <- coefs$gene
msg("Frozen model: %d genes, score_flip=%d", length(genes), flip)

missing <- setdiff(genes, rownames(expr_sym))
msg("Model genes missing in GSE19234: %s", if (length(missing)) paste(missing, collapse = ",") else "none")
if (length(missing) > 0) {
  msg("WARNING: evaluating with %d of %d genes", length(genes) - length(missing), length(genes))
}
use_genes <- intersect(genes, rownames(expr_sym))
use_coefs <- coefs$coef[match(use_genes, coefs$gene)]

calc_risk <- function(mat, g, cf, do_log2 = FALSE) {
  m <- t(mat[g, , drop = FALSE])
  if (do_log2) m <- log2(pmax(m, 0) + 1)
  m <- scale(m)
  m[is.na(m)] <- 0
  as.numeric(m %*% cf)
}

# Align samples
common <- intersect(colnames(expr_sym), clin$sample[!is.na(clin$time) & !is.na(clin$event)])
clin_v <- clin[match(common, clin$sample), , drop = FALSE]
expr_v <- expr_sym[, common, drop = FALSE]

# GSE19234 is MAS5 linear intensity; TCGA model was trained on log2 scale.
# Test both normalizations: 'raw' matches the previous GSE65904 validation,
# 'log2' matches the discovery-cohort processing.
d_raw <- clin_v
d_raw$risk <- calc_risk(expr_v, use_genes, use_coefs, do_log2 = FALSE) * flip
d_raw$group <- ifelse(d_raw$risk > median(d_raw$risk), "High", "Low")
d_raw$patient <- paste(d_raw$age, d_raw$diag_days, sep = "_")

d <- clin_v
d$risk <- calc_risk(expr_v, use_genes, use_coefs, do_log2 = TRUE) * flip
d$group <- ifelse(d$risk > median(d$risk), "High", "Low")
d$patient <- paste(d$age, d$diag_days, sep = "_")

evaluate <- function(dd, label) {
  km <- survfit(Surv(time, event) ~ group, data = dd)
  sd <- survdiff(Surv(time, event) ~ group, data = dd)
  pv <- 1 - pchisq(sd$chisq, df = 1)
  cx <- summary(coxph(Surv(time, event) ~ group, data = dd))
  hr <- cx$conf.int[1, 1]
  lo <- cx$conf.int[1, 3]
  hi <- cx$conf.int[1, 4]
  ro <- timeROC(T = dd$time, delta = dd$event, marker = -dd$risk, cause = 1,
                times = c(365, 1095, 1825), ROC = TRUE)
  msg("%s: n=%d events=%d HR=%.3f (%.3f-%.3f) log-rank P=%.3g AUC1/3/5=%.3f/%.3f/%.3f",
      label, nrow(dd), sum(dd$event), hr, lo, hi, pv,
      ro$AUC[1], ro$AUC[2], ro$AUC[3])
  list(data = dd, km = km, hr = hr, lo = lo, hi = hi, p = pv, roc = ro, label = label)
}

res_raw <- evaluate(d_raw, "GSE19234 OS raw-scale (all samples)")
res <- evaluate(d, "GSE19234 OS log2-scale (all samples)")

# Duplicated-patient sensitivity: keep the longest follow-up per patient
d_dedup <- d[order(d$time, decreasing = TRUE), ]
d_dedup <- d_dedup[!duplicated(d_dedup$patient), ]
res_dedup <- evaluate(d_dedup, "GSE19234 OS log2-scale (dedup)")

write.csv(d, file.path(dirs$tables, "gse19234_os_risk.csv"), row.names = FALSE)
write.csv(d_raw, file.path(dirs$tables, "gse19234_os_risk_raw.csv"), row.names = FALSE)
write.csv(d_dedup, file.path(dirs$tables, "gse19234_os_risk_dedup.csv"), row.names = FALSE)

png(file.path(dirs$figures, "figure6_external_os.png"), width = 1800, height = 1200, res = 150)
par(mfrow = c(2, 2))
plot(res$km, col = c("blue", "red"), lwd = 2,
     main = sprintf("GSE19234 OS (HR=%.2f, P=%.2g)", res$hr, res$p),
     xlab = "Days since metastasis", ylab = "Overall survival")
legend("bottomleft", c("Low", "High"), col = c("blue", "red"), lwd = 2)
plot(res$roc, time = 365, col = "red", lwd = 2, main = "OS time-dependent ROC (GSE19234)")
for (i in 2:3) plot(res$roc, time = c(365, 1095, 1825)[i],
                    col = c("red", "green", "blue")[i], lwd = 2, add = TRUE)
legend("bottomright", c(sprintf("1yr=%.2f", res$roc$AUC[1]),
                        sprintf("3yr=%.2f", res$roc$AUC[2]),
                        sprintf("5yr=%.2f", res$roc$AUC[3])),
       col = c("red", "green", "blue"), lwd = 2, bty = "n")
plot(res_dedup$km, col = c("blue", "red"), lwd = 2,
     main = sprintf("Dedup sensitivity (HR=%.2f, P=%.2g)", res_dedup$hr, res_dedup$p),
     xlab = "Days", ylab = "Overall survival")
legend("bottomleft", c("Low", "High"), col = c("blue", "red"), lwd = 2)
plot(d$risk, d$time, pch = 16, col = ifelse(d$event == 1, "red", "blue"),
     xlab = "Risk score", ylab = "OS days", main = "Risk score vs survival")
dev.off()

prior <- read.csv(file.path(dirs$tables, "validation_summary.csv"))
out <- data.frame(
  cohort = c("TCGA-SKCM (discovery, OS)", "GSE19234 OS raw-scale",
             "GSE19234 OS log2-scale", "GSE19234 OS log2 dedup",
             "GSE65904 DSS", "GSE65904 DMFS"),
  n = c(nrow(read.csv(file.path(dirs$tables, "tcga_risk_scores.csv"))),
        nrow(d_raw), nrow(d), nrow(d_dedup), prior$n[2], prior$n[3]),
  HR = c(prior$HR[1], res_raw$hr, res$hr, res_dedup$hr, prior$HR[2], prior$HR[3]),
  lower = c(NA, res_raw$lo, res$lo, res_dedup$lo, NA, NA),
  upper = c(NA, res_raw$hi, res$hi, res_dedup$hi, NA, NA),
  P = c(prior$logrank_P[1], res_raw$p, res$p, res_dedup$p, prior$logrank_P[2], prior$logrank_P[3]),
  AUC1 = c(prior$AUC1[1], res_raw$roc$AUC[1], res$roc$AUC[1], res_dedup$roc$AUC[1], prior$AUC1[2], prior$AUC1[3]),
  AUC3 = c(prior$AUC3[1], res_raw$roc$AUC[2], res$roc$AUC[2], res_dedup$roc$AUC[2], prior$AUC3[2], prior$AUC3[3]),
  AUC5 = c(prior$AUC5[1], res_raw$roc$AUC[3], res$roc$AUC[3], res_dedup$roc$AUC[3], prior$AUC5[2], prior$AUC5[3])
)
write.csv(out, file.path(dirs$tables, "os_validation_summary.csv"), row.names = FALSE)
saveRDS(list(raw = res_raw, log2 = res, dedup = res_dedup),
        file.path(dirs$processed, "os_validation.rds"))
cat("\nOS_VALIDATION_DONE\n")
