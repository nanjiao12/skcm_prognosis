# 99_diagnose_validation.R - diagnose why external validation failed

source("scripts/00_config.R")
suppressPackageStartupMessages(library(survival))

m <- readRDS(file.path(dirs$processed, "model_object.rds"))
coefs <- m$coef
tcga <- readRDS(file.path(dirs$raw, "tcga_skcm_parsed.rds"))
geo <- readRDS(file.path(dirs$processed, "gse65904_symbol.rds"))
gclin <- geo$clinical

# Univariate Cox direction of each model gene in TCGA (OS) vs GEO (DSS)
dir_in <- function(expr, clin, genes, time_col, event_col) {
  out <- data.frame(gene = genes, HR = NA, p = NA)
  for (i in seq_along(genes)) {
    g <- genes[i]
    d <- data.frame(time = clin[[time_col]], event = clin[[event_col]],
                    x = as.numeric(expr[g, ]))
    d <- d[!is.na(d$time) & !is.na(d$event) & !is.na(d$x), ]
    if (nrow(d) < 20 || length(unique(d$event)) < 2) next
    f <- try(coxph(Surv(time, event) ~ x, data = d), silent = TRUE)
    if (inherits(f, "try-error")) next
    s <- summary(f)
    out$HR[i] <- s$coefficients[1, 2]
    out$p[i] <- s$coefficients[1, 5]
  }
  out
}

# align TCGA expression to survival samples
ct <- intersect(colnames(tcga$expr), tcga$survival$sample)
tcga_expr_al <- tcga$expr[, ct, drop = FALSE]
tcga_surv_al <- tcga$survival[match(ct, tcga$survival$sample), , drop = FALSE]

d_tcga <- dir_in(tcga_expr_al, tcga_surv_al, coefs$gene, "OS.time", "OS")
d_geo  <- dir_in(geo$expr, gclin, coefs$gene, "dss_time", "dss_event")

cmp <- data.frame(
  gene = coefs$gene,
  model_coef = round(coefs$coef, 3),
  TCGA_HR = round(d_tcga$HR, 3),
  GEO_HR = round(d_geo$HR, 3),
  TCGA_p = signif(d_tcga$p, 2),
  GEO_p = signif(d_geo$p, 2)
)
cmp$direction_consistent <- sign(cmp$model_coef) == sign(log(cmp$GEO_HR))
cat("=== Per-gene direction consistency (model coef vs GEO HR) ===\n")
print(cmp)
cat(sprintf("\nConsistent genes: %d/%d\n",
            sum(cmp$direction_consistent, na.rm = TRUE), nrow(cmp)))

# Expression rank correlation of the 10 genes between platforms
common <- intersect(colnames(tcga$expr), colnames(geo$expr))
# samples don't match across cohorts, so compare gene-level mean expression ranks
gene_means_t <- rowMeans(tcga$expr[coefs$gene, , drop = FALSE])
gene_means_g <- rowMeans(geo$expr[coefs$gene, , drop = FALSE])
both <- intersect(names(gene_means_t), names(gene_means_g))
cat("\n=== Gene-level mean expression rank correlation ===\n")
cat("Spearman:", round(cor(rank(gene_means_t[both]), rank(gene_means_g[both]), method = "spearman"), 3), "\n")

write.csv(cmp, file.path(dirs$tables, "diagnosis_gene_direction.csv"), row.names = FALSE)
