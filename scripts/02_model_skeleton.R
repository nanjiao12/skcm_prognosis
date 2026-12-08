# 02_model_skeleton.R - analysis pipeline placeholder
# Fill in step by step after data are downloaded.

source("scripts/00_config.R")
set.seed(seed)

# 1. QC + differential expression on TCGA-SKCM (DESeq2 or limma)
#    Save normalized matrix to data/processed/

# 2. Univariate Cox -> LASSO (glmnet) -> multivariate Cox
#    Save coefficients to results/tables/model_coefficients.csv

# 3. Discovery cohort: risk score, KM, time-dependent ROC, DCA

# 4. External validation in GSE65904 using the SAME genes and coefficients
#    Endpoint: DSS (disease specific survival); DMFS as secondary

# 5. Optional exploratory: immune infiltration / TIDE score

# 6. Export all figures to results/figures/ and tables to results/tables/
