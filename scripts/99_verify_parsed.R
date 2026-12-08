# 99_verify_parsed.R - sanity check parsed objects

source("scripts/00_config.R")

g <- readRDS(file.path(dirs$raw, "gse65904_parsed.rds"))
t <- readRDS(file.path(dirs$raw, "tcga_skcm_parsed.rds"))

cat("=== GEO expr dims/genes ===\n")
print(dim(g$expr))
cat(paste(head(rownames(g$expr)), collapse = ", "), "\n")
cat("=== GEO clinical head ===\n")
print(head(g$clinical, 3))
cat("=== GEO DSS time summary ===\n")
print(summary(g$clinical$dss_time))
cat("=== GEO DSS event table ===\n")
print(table(g$clinical$dss_event, useNA = "ifany"))

cat("=== TCGA expr dims/genes ===\n")
print(dim(t$expr))
cat(paste(head(rownames(t$expr)), collapse = ", "), "\n")
cat("=== TCGA survival head ===\n")
print(head(t$survival, 3))
cat("=== TCGA OS summary ===\n")
print(summary(t$survival$OS.time))
print(table(t$survival$OS, useNA = "ifany"))

cat("=== overlap genes ===\n")
cat(length(intersect(rownames(g$expr), rownames(t$expr))), "\n")

cat("=== SUMO core genes in TCGA ===\n")
sg <- c("SUMO1", "SUMO2", "SUMO3", "UBC9", "SENP1", "SENP2", "PIAS1", "RNF4")
print(data.frame(gene = sg, present = sg %in% rownames(t$expr)))
