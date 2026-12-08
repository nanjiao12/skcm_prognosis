# 00_install_deps.R - iteratively install missing dependencies
# Needed because the interrupted first Bioconductor install left broken packages.
options(timeout = 600)

targets <- c("TCGAbiolinks", "GEOquery", "Biobase")

for (iter in seq_len(60)) {
  missing <- character(0)
  for (p in targets) {
    res <- tryCatch(
      { loadNamespace(p); NULL },
      error = function(e) {
        msg <- conditionMessage(e)
        m <- regmatches(msg, regexpr("there is no package called '[^']+'", msg))
        if (length(m)) {
          gsub("'", "", sub("there is no package called ", "", m))
        } else {
          cat("OTHER ERROR for", p, ":", msg, "\n")
          NA_character_
        }
      }
    )
    if (!is.null(res) && !is.na(res)) missing <- c(missing, res)
  }
  missing <- unique(missing)
  if (length(missing) == 0) {
    cat("ALL TARGET PACKAGES LOAD CORRECTLY\n")
    break
  }
  cat("Iteration", iter, "installing:", paste(missing, collapse = ", "), "\n")
  for (p in missing) {
    try(BiocManager::install(p, ask = FALSE, update = FALSE, type = "binary"))
  }
}
