# 99_check_expr.R - expression distribution sanity check

source("scripts/00_config.R")

t <- readRDS(file.path(dirs$raw, "tcga_skcm_parsed.rds"))
g <- readRDS(file.path(dirs$processed, "gse65904_symbol.rds"))

cat("=== TCGA expr distribution (log2 scale) ===\n")
print(summary(as.numeric(t$expr[1:1000, ])))
cat("=== GEO expr distribution (array, already normalized) ===\n")
print(summary(as.numeric(g$expr[1:1000, ])))
cat("=== SUMO core genes expression ranges ===\n")
sg <- intersect(c("SUMO1", "SUMO2", "SUMO3", "UBE2I", "SENP1", "SENP2", "PIAS1", "RNF4"),
                rownames(t$expr))
for (gene in sg) {
  cat(sprintf("%-8s TCGA[%.2f, %.2f]  GEO[%.2f, %.2f]\n", gene,
              min(t$expr[gene, ]), max(t$expr[gene, ]),
              min(g$expr[gene, ]), max(g$expr[gene, ])))
}
