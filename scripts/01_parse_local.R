# 01_parse_local.R - parse locally downloaded raw files into RDS
# Run from project root: Rscript scripts/01_parse_local.R
#
# Provenance: raw files downloaded 2026-11-30 from UCSC Xena GDC hub
# (TCGA-SKCM) and NCBI GEO FTP (GSE65904). See README.md for MD5.

# Self-locate: allow running from any working directory
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else "scripts/01_parse_local.R"
script_dir <- dirname(normalizePath(script_path, winslash = "/", mustWork = FALSE))
proj_root <- normalizePath(file.path(script_dir, ".."), winslash = "/", mustWork = TRUE)
setwd(proj_root)

source("scripts/00_config.R")
set.seed(seed)

msg <- function(...) cat(sprintf(...), "\n")

# ------------------------------------------------------------------
# 1) GSE65904 series matrix -> expression + phenotype
# ------------------------------------------------------------------
geo_file <- file.path(dirs$raw, "GSE65904_series_matrix.txt.gz")
if (!file.exists(geo_file)) stop("Missing GEO matrix: ", geo_file)

gset <- GEOquery::getGEO(filename = geo_file, GSEMatrix = TRUE,
                         getGPL = FALSE, returnType = "ExpressionSet")
expr_geo <- Biobase::exprs(gset)
pdata <- Biobase::pData(gset)
msg("GEO expression dims: %d x %d", nrow(expr_geo), ncol(expr_geo))

# Extract the two survival endpoints from characteristics
get_char <- function(key) {
  hits <- grep(key, colnames(pdata), value = TRUE, ignore.case = TRUE)
  if (!length(hits)) return(NULL)
  v <- as.character(pdata[[hits[1]]])
  v <- sub("^.*?:\\s*", "", v)
  as.numeric(v)
}

char_cols <- colnames(pdata)
msg("GEO pdata columns: %s", paste(char_cols, collapse = ", "))

dss_status <- get_char("disease specific survival \\(1")
dss_days   <- get_char("disease specific survival in days")
dmfs_status <- get_char("distant metastasis free survival \\(1")
dmfs_days   <- get_char("distant metastasis free survival in days")

geo_clin <- data.frame(
  sample = rownames(pdata),
  dss_time = dss_days,
  dss_event = dss_status,
  dmfs_time = dmfs_days,
  dmfs_event = dmfs_status,
  stringsAsFactors = FALSE
)
# Attach any single-value characteristics (age, gender, stage, tissue)
for (key in c("age", "gender", "tumor stage", "tissue")) {
  hits <- grep(paste0("^", key, "$"), char_cols, value = TRUE, ignore.case = TRUE)
  if (length(hits)) {
    v <- sub("^.*?:\\s*", "", as.character(pdata[[hits[1]]]))
    geo_clin[[key]] <- v
  }
}
msg("GEO survival complete cases: DSS=%d, DMFS=%d",
    sum(!is.na(geo_clin$dss_time) & !is.na(geo_clin$dss_event)),
    sum(!is.na(geo_clin$dmfs_time) & !is.na(geo_clin$dmfs_event)))

saveRDS(list(expr = expr_geo, clinical = geo_clin),
        file.path(dirs$raw, "gse65904_parsed.rds"))

# ------------------------------------------------------------------
# 2) TCGA-SKCM counts / clinical / survival
# ------------------------------------------------------------------
tcga_counts_file <- file.path(dirs$raw, "TCGA-SKCM.star_counts.tsv.gz")
tcga_clin_file   <- file.path(dirs$raw, "TCGA-SKCM.clinical.tsv.gz")
tcga_surv_file   <- file.path(dirs$raw, "TCGA-SKCM.survival.tsv.gz")

cnt <- read.delim(gzfile(tcga_counts_file), check.names = FALSE, row.names = 1)
msg("TCGA counts dims: %d x %d", nrow(cnt), ncol(cnt))
msg("TCGA counts value range: %.2f - %.2f (log2 scale)",
    min(as.matrix(cnt)), max(as.matrix(cnt)))

tcga_surv <- read.delim(gzfile(tcga_surv_file), check.names = FALSE)
tcga_clin <- read.delim(gzfile(tcga_clin_file), check.names = FALSE)
msg("TCGA survival rows: %d; clinical rows: %d", nrow(tcga_surv), nrow(tcga_clin))

# Ensembl IDs carry version suffixes; strip them for annotation
ens <- sub("\\..*$", "", rownames(cnt))

if (requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  map <- AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db,
                               keys = unique(ens), columns = "SYMBOL", keytype = "ENSEMBL")
  map <- map[!is.na(map$SYMBOL) & map$SYMBOL != "", ]
  map <- map[!duplicated(map$ENSEMBL), ]
  sym <- map$SYMBOL[match(ens, map$ENSEMBL)]
  keep <- !is.na(sym)
  cnt_mat <- as.matrix(cnt)
  cnt_sym <- cnt_mat[keep, , drop = FALSE]
  rownames(cnt_sym) <- sym[keep]
  # Collapse duplicate symbols by keeping the row with highest mean expression
  ord <- order(rowMeans(cnt_sym), decreasing = TRUE)
  cnt_sym <- cnt_sym[ord, , drop = FALSE]
  cnt_sym <- cnt_sym[!duplicated(rownames(cnt_sym)), , drop = FALSE]
  msg("TCGA symbol-mapped dims: %d x %d", nrow(cnt_sym), ncol(cnt_sym))
} else {
  warning("org.Hs.eg.db not available; keeping Ensembl IDs")
  cnt_sym <- cnt
}

saveRDS(list(expr = cnt_sym, clinical = tcga_clin, survival = tcga_surv),
        file.path(dirs$raw, "tcga_skcm_parsed.rds"))

msg("DONE. Parsed objects written to data/raw/")
