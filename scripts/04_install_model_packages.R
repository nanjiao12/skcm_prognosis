# 04_install_model_packages.R - install packages needed for modeling
options(timeout = 1200)

cran_pkgs <- c("msigdbr", "glmnet", "survminer", "timeROC", "rms")
bioc_pkgs <- c("limma", "clusterProfiler")

for (p in cran_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    cat("Installing CRAN:", p, "\n")
    try(install.packages(p, repos = "https://cloud.r-project.org", quiet = TRUE))
  }
  cat(p, ":", requireNamespace(p, quietly = TRUE), "\n")
}
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org", quiet = TRUE)
}
for (p in bioc_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    cat("Installing Bioconductor:", p, "\n")
    try(BiocManager::install(p, ask = FALSE, update = FALSE, type = "source"))
  }
  cat(p, ":", requireNamespace(p, quietly = TRUE), "\n")
}
cat("INSTALL_DONE\n")
