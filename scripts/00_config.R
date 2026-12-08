# 00_config.R - project paths and key parameters

# Run scripts from the project root (e.g. Rscript scripts/01_fetch_data.R)
proj_dir <- normalizePath(".", winslash = "/", mustWork = TRUE)

dirs <- list(
  raw = file.path(proj_dir, "data/raw"),
  processed = file.path(proj_dir, "data/processed"),
  figures = file.path(proj_dir, "results/figures"),
  tables = file.path(proj_dir, "results/tables")
)
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))

seed <- 20261127
cancer <- "SKCM"
tcga_project <- "TCGA-SKCM"
geo_accession <- "GSE65904"
geo_platform <- "GPL10558"
