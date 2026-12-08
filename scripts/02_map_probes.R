# 02_map_probes.R - collapse GEO probe-level expression to gene symbols
# Run after 01_parse_local.R. Requires GPL10558.annot.gz in data/raw/.

source("scripts/00_config.R")

msg <- function(...) cat(sprintf(...), "\n")

g <- readRDS(file.path(dirs$raw, "gse65904_parsed.rds"))
expr <- g$expr
clinical <- g$clinical

annot_file <- file.path(dirs$raw, "GPL10558.annot.gz")
if (!file.exists(annot_file)) stop("Missing GPL10558.annot.gz annotation file")

# Read the platform table (skip metadata lines up to !platform_table_begin)
con <- gzfile(annot_file, open = "rt")
lines <- readLines(con)
close(con)
begin <- grep("^!platform_table_begin", lines)
end <- grep("^!platform_table_end", lines)
tbl <- read.delim(text = lines[(begin + 1):(end - 1)],
                  stringsAsFactors = FALSE, check.names = FALSE,
                  quote = "", comment.char = "")
msg("Annotation table: %d probes, columns: %s",
    nrow(tbl), paste(head(colnames(tbl), 6), collapse = ", "))

sym_col <- grep("^Gene symbol$", colnames(tbl), value = TRUE)
if (!length(sym_col)) stop("'Gene symbol' column not found in annotation")
map <- data.frame(probe = tbl$ID, symbol = tbl[[sym_col]], stringsAsFactors = FALSE)
map <- map[!is.na(map$symbol) & map$symbol != "" & map$symbol != "---", ]
# Some entries contain multiple symbols separated by /// ; take the first
map$symbol <- sapply(strsplit(map$symbol, "///"), function(x) trimws(x[1]))
map <- map[!duplicated(map$probe), ]

idx <- match(rownames(expr), map$probe)
keep <- !is.na(idx) & !is.na(map$symbol[idx])
expr_sym <- expr[keep, , drop = FALSE]
rownames(expr_sym) <- map$symbol[idx[keep]]

# Collapse multiple probes per gene by keeping the probe with highest mean expression
ord <- order(rowMeans(expr_sym, na.rm = TRUE), decreasing = TRUE)
expr_sym <- expr_sym[ord, , drop = FALSE]
expr_sym <- expr_sym[!duplicated(rownames(expr_sym)), , drop = FALSE]

msg("GEO symbol-mapped dims: %d x %d", nrow(expr_sym), ncol(expr_sym))

# Rebuild clinical with matching sample order
common <- intersect(colnames(expr_sym), clinical$sample)
expr_sym <- expr_sym[, common, drop = FALSE]
clinical <- clinical[match(common, clinical$sample), , drop = FALSE]
rownames(clinical) <- clinical$sample
msg("Matched samples: %d", ncol(expr_sym))

saveRDS(list(expr = expr_sym, clinical = clinical),
        file.path(dirs$processed, "gse65904_symbol.rds"))

# Report overlap with TCGA
t <- readRDS(file.path(dirs$raw, "tcga_skcm_parsed.rds"))
ov <- intersect(rownames(expr_sym), rownames(t$expr))
msg("Shared symbols with TCGA: %d", length(ov))
sg <- c("SUMO1", "SUMO2", "SUMO3", "UBE2I", "SENP1", "SENP2", "PIAS1", "RNF4")
print(data.frame(gene = sg, geo = sg %in% rownames(expr_sym),
                 tcga = sg %in% rownames(t$expr)))
