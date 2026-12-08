# 01_fetch_data.R - download TCGA-SKCM and GSE65904
# Run after installing R 4.3+ and Bioconductor packages:
#   BiocManager::install(c("TCGAbiolinks", "GEOquery", "Biobase"))

source("scripts/00_config.R")
set.seed(seed)

if (!requireNamespace("TCGAbiolinks", quietly = TRUE)) {
  stop("Install TCGAbiolinks first.")
}
if (!requireNamespace("GEOquery", quietly = TRUE)) {
  stop("Install GEOquery first.")
}

# ---- TCGA-SKCM: expression + clinical ----
query <- TCGAbiolinks::GDCquery(
  project = tcga_project,
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)
# Small chunks avoid truncated tar archives on slow connections
TCGAbiolinks::GDCdownload(query, files.per.chunk = 1)
tcga <- TCGAbiolinks::GDCprepare(query)
saveRDS(tcga, file.path(dirs$raw, "tcga_skcm_raw.rds"))

# ---- GEO: GSE65904 series matrix (already normalized) ----
gset <- GEOquery::getGEO(geo_accession, GSEMatrix = TRUE, getGPL = FALSE)
expr <- GEOquery::exprs(gset[[1]])
pdata <- Biobase::pData(gset[[1]])
saveRDS(list(expr = expr, pdata = pdata), file.path(dirs$raw, "gse65904_raw.rds"))

# TODO after download: record date, file size, MD5, package versions in README.md
