# 03_gene_set.R - build SUMOylation-related gene set
# Core strategy: literature-curated SUMO pathway genes (robust, reproducible).
# Optional enhancement: MSigDB REACTOME/GO SUMOYLATION gene sets if msigdbr cache
#   is available; skipped gracefully if the Zenodo download fails.

# Self-locate: allow running from any working directory
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else "scripts/03_gene_set.R"
script_dir <- dirname(normalizePath(script_path, winslash = "/", mustWork = FALSE))
setwd(normalizePath(file.path(script_dir, ".."), winslash = "/", mustWork = TRUE))

source("scripts/00_config.R")

# Literature-curated core SUMOylation machinery + regulators
# Uses current HGNC symbols (UBE2I = UBC9; SENP/PIAS families)
core <- c(
  # SUMO paralogs and conjugating enzyme
  "SUMO1", "SUMO2", "SUMO3", "SUMO4", "UBE2I", "SAE1", "SAE2",
  # Sentrin/SUMO-specific proteases
  "SENP1", "SENP2", "SENP3", "SENP5", "SENP6", "SENP7", "SENP8",
  # PIAS family E3 ligases
  "PIAS1", "PIAS2", "PIAS3", "PIAS4",
  # Other SUMO E3 ligases / regulators
  "RNF4", "NFATC2", "MDM2", "PML", "SP100", "TOPORS", "TRIM28",
  "RNF2", "CBX4", "HIPK2", "HDAC4", "HDAC7", "HDAC9",
  "ATRX", "DAXX", "BCL6", "HIC1", "TEX10", "ZNF305"
)

msig_genes <- character(0)
# Set USE_MSIGDB=1 to attempt the (slow, sometimes failing) Zenodo download.
if (requireNamespace("msigdbr", quietly = TRUE) && Sys.getenv("USE_MSIGDB") == "1") {
  cat("Attempting MSigDB SUMOYLATION gene sets (may fail if cache unavailable)...\n")
  m <- try(msigdbr::msigdbr(species = "Homo sapiens"), silent = TRUE)
  if (!inherits(m, "try-error")) {
    sumo <- m[grep("SUMOYLATION", m$gs_name, ignore.case = TRUE), ]
    msig_genes <- unique(sumo$gene_symbol)
    cat("MSigDB contributed", length(msig_genes), "genes.\n")
  } else {
    cat("MSigDB unavailable; using literature-curated gene set only.\n")
  }
} else {
  cat("msigdbr not installed; using literature-curated gene set only.\n")
}

sumo_genes <- sort(unique(c(core, msig_genes)))
write.csv(
  data.frame(gene = sumo_genes,
             source = ifelse(sumo_genes %in% core,
                             ifelse(sumo_genes %in% msig_genes, "core+MSigDB", "literature"),
                             "MSigDB")),
  file.path(dirs$processed, "sumoylation_genes.csv"),
  row.names = FALSE
)
cat(length(sumo_genes), "SUMOylation-related genes saved.\n")
