# 05_model.R - SUMOylation prognostic signature: discovery (TCGA) + validation (GSE65904)
# Run from project root: Rscript scripts/05_model.R
# Endpoint note: TCGA provides OS only; GSE65904 provides DSS/DMFS.
#   Discovery model uses OS; external validation uses DSS (primary) and DMFS (sensitivity).

# Self-locate: allow running from any working directory
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else "scripts/05_model.R"
script_dir <- dirname(normalizePath(script_path, winslash = "/", mustWork = FALSE))
setwd(normalizePath(file.path(script_dir, ".."), winslash = "/", mustWork = TRUE))

source("scripts/00_config.R")
set.seed(seed)
msg <- function(...) cat(sprintf(...), "\n")

suppressPackageStartupMessages({
  library(survival); library(glmnet); library(survminer)
  library(timeROC); library(rms)
})

# ------------------------------------------------------------------
# 0. Load data
# ------------------------------------------------------------------
tcga <- readRDS(file.path(dirs$raw, "tcga_skcm_parsed.rds"))
geo  <- readRDS(file.path(dirs$processed, "gse65904_symbol.rds"))
gs   <- read.csv(file.path(dirs$processed, "sumoylation_genes.csv"))$gene

tcga_expr <- tcga$expr                       # log2 scale, genes x samples
tcga_surv <- tcga$survival
geo_expr  <- geo$expr
geo_clin  <- geo$clinical

# Align TCGA survival to expression columns
common_t <- intersect(colnames(tcga_expr), tcga_surv$sample)
tcga_expr <- tcga_expr[, common_t, drop = FALSE]
tcga_surv <- tcga_surv[match(common_t, tcga_surv$sample), , drop = FALSE]
msg("TCGA discovery cohort: %d samples, %d genes", ncol(tcga_expr), nrow(tcga_expr))

# Candidate SUMO genes present in both cohorts
cand <- intersect(gs, intersect(rownames(tcga_expr), rownames(geo_expr)))
msg("SUMO candidate genes shared by both cohorts: %d", length(cand))
if (length(cand) < 5) stop("Too few candidate genes")

# ------------------------------------------------------------------
# 1. Univariate Cox on TCGA (OS)
# ------------------------------------------------------------------
univar <- function(gene, expr, surv, time_col, event_col) {
  x <- as.numeric(expr[gene, ])
  d <- data.frame(time = surv[[time_col]], event = surv[[event_col]], expr = x)
  d <- d[!is.na(d$time) & !is.na(d$event), ]
  if (nrow(d) < 20 || length(unique(d$event)) < 2) return(NULL)
  fit <- try(coxph(Surv(time, event) ~ expr, data = d), silent = TRUE)
  if (inherits(fit, "try-error")) return(NULL)
  s <- summary(fit)
  data.frame(gene = gene,
             HR = s$coefficients[1, 2],
             lower = s$coefficients[1, 3],
             upper = s$coefficients[1, 4],
             p = s$coefficients[1, 5])
}

uv_list <- lapply(cand, univar, expr = tcga_expr, surv = tcga_surv,
                  time_col = "OS.time", event_col = "OS")
uv <- do.call(rbind, Filter(Negate(is.null), uv_list))
uv <- uv[order(uv$p), , drop = FALSE]
uv$FDR <- p.adjust(uv$p, method = "BH")
write.csv(uv, file.path(dirs$tables, "table_univariate_cox.csv"), row.names = FALSE)
msg("Univariate Cox: %d tested, %d with P<0.05, %d with FDR<0.05",
    nrow(uv), sum(uv$p < 0.05), sum(uv$FDR < 0.05))

sig_genes <- uv$gene[uv$p < 0.05]
if (length(sig_genes) < 2) sig_genes <- uv$gene[1:min(10, nrow(uv))]
msg("Genes entering LASSO: %d", length(sig_genes))

# ------------------------------------------------------------------
# 2. LASSO Cox (10-fold CV)
# ------------------------------------------------------------------
x_t <- t(tcga_expr[sig_genes, , drop = FALSE])
y_t <- Surv(tcga_surv$OS.time, tcga_surv$OS)
cvfit <- cv.glmnet(x_t, y_t, family = "cox", nfolds = 10,
                   alpha = 1, standardized = TRUE)
lambda_min <- cvfit$lambda.min
lambda_1se <- cvfit$lambda.1se

# Preferred: lambda.min (more genes retained); 1se is more conservative
coef_mat <- as.matrix(coef(cvfit, s = lambda_min))
lasso_genes <- rownames(coef_mat)[coef_mat[, 1] != 0 & rownames(coef_mat) != "(Intercept)"]
msg("LASSO lambda.min=%.4f, lambda.1se=%.4f, selected %d genes",
    lambda_min, lambda_1se, length(lasso_genes))

# LASSO coefficient path + CV curve (Figure 3)
png(file.path(dirs$figures, "figure3_lasso.png"), width = 1600, height = 700, res = 150)
par(mfrow = c(1, 2))
plot(cvfit, main = "LASSO Cox cross-validation")
plot(cvfit$glmnet.fit, xvar = "lambda", label = TRUE, main = "Coefficient paths")
abline(v = log(lambda_min), col = "red", lty = 2)
dev.off()

# ------------------------------------------------------------------
# 3. Multivariable Cox on LASSO-selected genes
# ------------------------------------------------------------------
if (length(lasso_genes) == 0) stop("LASSO selected no genes")
x_sel <- t(tcga_expr[lasso_genes, , drop = FALSE])
mv_df <- as.data.frame(x_sel)
mv_df$time <- tcga_surv$OS.time
mv_df$event <- tcga_surv$OS
mv_fit <- coxph(Surv(time, event) ~ ., data = mv_df)
mv_s <- summary(mv_fit)
ci <- mv_s$conf.int   # columns: exp(coef), exp(-coef), lower .95, upper .95

coef_tab <- data.frame(
  gene = lasso_genes,
  coef = mv_s$coefficients[, 1],
  HR = ci[, 1],
  lower = ci[, 3],
  upper = ci[, 4],
  p = mv_s$coefficients[, 5],
  row.names = NULL
)
coef_tab$FDR <- p.adjust(coef_tab$p, method = "BH")
write.csv(coef_tab, file.path(dirs$tables, "table3_model_coefficients.csv"), row.names = FALSE)
msg("Multivariable Cox fitted with %d genes; %d significant at P<0.05",
    nrow(coef_tab), sum(coef_tab$p < 0.05))

# ------------------------------------------------------------------
# 4. Risk score (z-score standardize each gene within cohort)
# ------------------------------------------------------------------
calc_risk <- function(expr, genes, coefs) {
  # z-score each gene across samples so the two platforms are comparable
  mat <- t(expr[genes, , drop = FALSE])
  mat <- scale(mat)               # center & scale by SD within cohort
  mat[is.na(mat)] <- 0            # guard against zero-variance genes
  as.numeric(mat %*% coefs)
}

risk_t <- calc_risk(tcga_expr, coef_tab$gene, coef_tab$coef)
# Orient so HIGH score/group = POOR prognosis (HR > 1) for both cohorts.
# Determine direction from the grouped comparison, then flip the score itself
# (this keeps score, group label, and validation all consistent).
tmp <- data.frame(time = tcga_surv$OS.time, event = tcga_surv$OS, risk = risk_t,
                  group = ifelse(risk_t > median(risk_t), "High", "Low"))
grp_hr_raw <- summary(coxph(Surv(time, event) ~ group, data = tmp))$conf.int[1, 1]
score_flip <- ifelse(grp_hr_raw < 1, -1, 1)
if (score_flip < 0) risk_t <- -risk_t
msg("Risk score orientation: flip=%d (raw grouped HR=%.3f)", score_flip, grp_hr_raw)

tcga_risk <- data.frame(sample = common_t, time = tcga_surv$OS.time,
                        event = tcga_surv$OS, risk = risk_t)
tcga_risk$group <- ifelse(tcga_risk$risk > median(tcga_risk$risk), "High", "Low")
write.csv(tcga_risk, file.path(dirs$tables, "tcga_risk_scores.csv"), row.names = FALSE)

fit_km_t <- survfit(Surv(time, event) ~ group, data = tcga_risk)
lr_t <- survdiff(Surv(time, event) ~ group, data = tcga_risk)
p_t <- 1 - pchisq(lr_t$chisq, df = 1)
hr_t <- summary(coxph(Surv(time, event) ~ group, data = tcga_risk))$conf.int[1, 1]
msg("TCGA KM: HR(High vs Low)=%.3f, log-rank P=%.3g", hr_t, p_t)

# --- Self-contained DCA at a fixed horizon ---
# Net benefit = TP/n - FP/n * w, where w = pt/(1-pt)
dca_curve <- function(time, event, marker, horizon, threshold_seq = seq(0.01, 0.99, 0.01)) {
  d <- data.frame(time = time, event = event, marker = marker)
  d <- d[!is.na(d$time) & !is.na(d$event) & !is.na(d$marker), ]
  d$event_binary <- as.integer(d$event == 1 & d$time <= horizon)
  n <- nrow(d)
  prev <- mean(d$event_binary)
  nb_model <- nb_all <- nb_none <- numeric(length(threshold_seq))
  for (i in seq_along(threshold_seq)) {
    pt <- threshold_seq[i]; w <- pt / (1 - pt)
    pred <- d$marker >= quantile(d$marker, 1 - pt, names = FALSE, type = 7)
    tp <- sum(pred & d$event_binary == 1); fp <- sum(pred & d$event_binary == 0)
    nb_model[i] <- tp / n - (fp / n) * w
    nb_all[i]   <- prev - (1 - prev) * w
    nb_none[i]  <- 0
  }
  data.frame(threshold = threshold_seq, model = nb_model,
             all = nb_all, none = nb_none)
}
dca_t <- dca_curve(tcga_risk$time, tcga_risk$event, tcga_risk$risk, horizon = 1095)

# time-dependent ROC (1/3/5 years)
roc_t <- timeROC(T = tcga_risk$time, delta = tcga_risk$event,
                 marker = -tcga_risk$risk, cause = 1,
                 times = c(365, 1095, 1825), ROC = TRUE)

png(file.path(dirs$figures, "figure4_discovery.png"), width = 1800, height = 1400, res = 150)
par(mfrow = c(2, 2))
plot(density(tcga_risk$risk), main = "TCGA risk score distribution", xlab = "Risk score")
plot(fit_km_t, col = c("blue", "red"), lwd = 2,
     main = sprintf("TCGA OS KM (HR=%.2f, P=%.2g)", hr_t, p_t),
     xlab = "Days", ylab = "Overall survival")
legend("bottomleft", c("Low", "High"), col = c("blue", "red"), lwd = 2)
plot(roc_t, time = 365, col = "red", lwd = 2, main = "Time-dependent ROC (TCGA)")
for (i in 2:3) plot(roc_t, time = c(365, 1095, 1825)[i],
                    col = c("red", "green", "blue")[i], lwd = 2, add = TRUE)
legend("bottomright", c(sprintf("1yr AUC=%.3f", roc_t$AUC[1]),
                        sprintf("3yr AUC=%.3f", roc_t$AUC[2]),
                        sprintf("5yr AUC=%.3f", roc_t$AUC[3])),
       col = c("red", "green", "blue"), lwd = 2, bty = "n")
plot(dca_t$threshold, dca_t$model, type = "l", col = "red", lwd = 2,
     xlim = c(0, 0.6), ylim = c(-0.05, max(dca_t$all, na.rm = TRUE) * 0.8),
     xlab = "Threshold probability", ylab = "Net benefit",
     main = "DCA at 3 years (TCGA)")
lines(dca_t$threshold, dca_t$all, col = "gray40", lty = 2, lwd = 2)
lines(dca_t$threshold, dca_t$none, col = "blue", lty = 3, lwd = 2)
legend("topright", c("Model", "All", "None"), col = c("red", "gray40", "blue"),
       lty = c(1, 2, 3), lwd = 2, bty = "n")
dev.off()

# ------------------------------------------------------------------
# 5. External validation in GSE65904 (DSS primary, DMFS sensitivity)
# ------------------------------------------------------------------
geo_common <- intersect(colnames(geo_expr), geo_clin$sample)
geo_expr_v <- geo_expr[, geo_common, drop = FALSE]
geo_clin_v <- geo_clin[match(geo_common, geo_clin$sample), , drop = FALSE]

validate <- function(time_col, event_col, label) {
  d <- data.frame(sample = geo_common, time = geo_clin_v[[time_col]],
                  event = geo_clin_v[[event_col]])
  d <- d[!is.na(d$time) & !is.na(d$event), ]
  d$risk <- calc_risk(geo_expr_v[, d$sample, drop = FALSE], coef_tab$gene, coef_tab$coef) * score_flip
  d$group <- ifelse(d$risk > median(d$risk), "High", "Low")
  km <- survfit(Surv(time, event) ~ group, data = d)
  sd <- survdiff(Surv(time, event) ~ group, data = d)
  pv <- 1 - pchisq(sd$chisq, df = 1)
  hr <- summary(coxph(Surv(time, event) ~ group, data = d))$coefficients[1, 2]
  ro <- timeROC(T = d$time, delta = d$event, marker = -d$risk, cause = 1,
                times = c(365, 1095, 1825), ROC = TRUE)
  msg("GSE65904 %s: n=%d, events=%d, HR=%.3f, P=%.3g, AUC1/3/5=%.3f/%.3f/%.3f",
      label, nrow(d), sum(d$event), hr, pv, ro$AUC[1], ro$AUC[2], ro$AUC[3])
  list(data = d, km = km, hr = hr, p = pv, roc = ro, label = label)
}

vdss  <- validate("dss_time",  "dss_event",  "DSS")
vdmfs <- validate("dmfs_time", "dmfs_event", "DMFS")
write.csv(vdss$data, file.path(dirs$tables, "gse65904_dss_risk.csv"), row.names = FALSE)

val_summary <- data.frame(
  endpoint = c("TCGA-OS", "GSE65904-DSS", "GSE65904-DMFS"),
  n = c(nrow(tcga_risk), nrow(vdss$data), nrow(vdmfs$data)),
  events = c(sum(tcga_risk$event), sum(vdss$data$event), sum(vdmfs$data$event)),
  HR = c(hr_t, vdss$hr, vdmfs$hr),
  logrank_P = c(p_t, vdss$p, vdmfs$p),
  AUC1 = c(roc_t$AUC[1], vdss$roc$AUC[1], vdmfs$roc$AUC[1]),
  AUC3 = c(roc_t$AUC[2], vdss$roc$AUC[2], vdmfs$roc$AUC[2]),
  AUC5 = c(roc_t$AUC[3], vdss$roc$AUC[3], vdmfs$roc$AUC[3])
)
write.csv(val_summary, file.path(dirs$tables, "validation_summary.csv"), row.names = FALSE)

png(file.path(dirs$figures, "figure5_validation.png"), width = 1800, height = 1200, res = 150)
par(mfrow = c(2, 2))
plot(vdss$km, col = c("blue", "red"), lwd = 2,
     main = sprintf("GSE65904 DSS (HR=%.2f, P=%.2g)", vdss$hr, vdss$p),
     xlab = "Days", ylab = "Disease-specific survival")
legend("bottomleft", c("Low", "High"), col = c("blue", "red"), lwd = 2)
plot(vdss$roc, time = 365, col = "red", lwd = 2, main = "DSS time-dependent ROC")
for (i in 2:3) plot(vdss$roc, time = c(365, 1095, 1825)[i],
                    col = c("red", "green", "blue")[i], lwd = 2, add = TRUE)
legend("bottomright", c(sprintf("1yr=%.2f", vdss$roc$AUC[1]),
                        sprintf("3yr=%.2f", vdss$roc$AUC[2]),
                        sprintf("5yr=%.2f", vdss$roc$AUC[3])),
       col = c("red", "green", "blue"), lwd = 2, bty = "n")
plot(vdmfs$km, col = c("blue", "red"), lwd = 2,
     main = sprintf("GSE65904 DMFS sensitivity (HR=%.2f, P=%.2g)", vdmfs$hr, vdmfs$p),
     xlab = "Days", ylab = "DMFS")
legend("bottomleft", c("Low", "High"), col = c("blue", "red"), lwd = 2)
plot(vdmfs$roc, time = 1095, col = "green", lwd = 2, main = "DMFS ROC at 3 years")
dev.off()

# ------------------------------------------------------------------
# 6. Save model object for downstream use
# ------------------------------------------------------------------
saveRDS(list(coef = coef_tab, lambda_min = lambda_min, lambda_1se = lambda_1se,
             cvfit = cvfit, univariate = uv, val_summary = val_summary,
             score_flip = score_flip),
        file.path(dirs$processed, "model_object.rds"))

cat("\n===== FINAL SUMMARY =====\n")
print(val_summary)
cat("\nModel genes:\n")
print(coef_tab[, c("gene", "coef", "HR", "p")])
cat("MODEL_DONE\n")
