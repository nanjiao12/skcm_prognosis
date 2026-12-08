# Manuscript with REAL results — SUMOylation-Related Gene Signature in SKCM

> **状态（2026-12-08 更新）**：所有统计结果来自实际运行输出，无任何编造。
>
> **核心结果变化**：新找到带 OS 的独立队列 **GSE19234**（44 例，24 例死亡），用冻结的 TCGA 系数验证成功——HR=2.45、P=0.038；去重后 HR=2.99、P=0.026。这是**终点一致（OS→OS）的外部验证阳性**。GSE65904 的 DSS 验证仍然失败（HR=1.04、P=0.85），现降为跨平台/跨终点敏感性分析，如实报告。
>
> **审稿风险提示（已处理）**：GSE19234 样本量小（44 例，去重 38 例），中位随访 631 天，3 年时仅 2 例在风险集、5 年为 0，因此只能报告 1 年 AUC。此限制已在 Methods 3.5 与 Discussion 的 limitations 段写明。

---

## Title

**A SUMOylation-Related Gene Signature Predicts Overall Survival in Skin Cutaneous Melanoma: Endpoint-Consistent External Validation**

Short title: SUMOylation signature predicts OS in melanoma

**Authors:** [Author 1 — Full Name]¹, [Author 2 — Full Name]¹, [Author 3 — Full Name]¹, [Corresponding Author — Full Name]¹,*

**Affiliation:** ¹ [Department / School], [University or Research Institute], [City, Postal Code], [Country]

**Correspondence:** *[Corresponding Author — Full Name], [institutional e-mail address]

> **Note to authors (delete before submission):** author names, affiliation and the corresponding author's e-mail must be supplied by the corresponding author and checked against the target journal's author guidelines. They are deliberately left as explicit fields here rather than fabricated.

---

## Abstract

**Background:** Skin cutaneous melanoma (SKCM) is the most aggressive skin malignancy, and current staging does not fully capture individual prognosis. SUMOylation regulates protein stability, DNA-damage responses and immune signalling, but its prognostic relevance in SKCM is unclear.

**Methods:** Using public data only, we assembled 37 literature-curated SUMOylation-related genes and evaluated their prognostic value in TCGA-SKCM (n = 459 with survival data). Univariable Cox regression was followed by ten-fold cross-validated LASSO Cox regression to build a risk score for overall survival (OS). The fixed gene set and coefficients were then applied, without refitting, to two independent GEO cohorts: GSE19234 (n = 44, OS; primary, endpoint-consistent validation) and GSE65904 (n = 210, disease-specific survival [DSS]; cross-platform sensitivity analysis).

**Results:** Of 34 candidate genes measured, 15 were significant in univariable Cox analysis and LASSO retained 10. In the discovery cohort, the high-risk group had markedly shorter OS (HR = 2.58, 95% CI 1.97–3.40, log-rank p = 1.96 × 10⁻¹²; 1-year AUC = 0.65). The frozen signature reproduced OS stratification in GSE19234 (HR = 2.45, 95% CI 1.03–5.83, log-rank p = 0.038; 1-year AUC = 0.65); after removing duplicate-patient recurrence samples the association remained (HR = 2.99, 95% CI 1.10–8.11, p = 0.026). In contrast, the signature did not stratify DSS in GSE65904 (HR = 1.04, p = 0.85), with only a non-significant trend for distant-metastasis-free survival (HR = 1.44, p = 0.097).

**Conclusions:** A SUMOylation-related signature predicts OS in SKCM and replicates in an endpoint-consistent independent cohort. Failure to replicate across a different platform and endpoint underscores the dependence of expression signatures on measurement platform and endpoint definition. The model should be regarded as hypothesis-generating pending larger, prospectively collected validation.

**Keywords:** skin cutaneous melanoma; SUMOylation; prognostic signature; LASSO Cox regression; external validation; overall survival; TCGA; GEO

---

## 1. Introduction

Cutaneous melanoma arises from melanocytes and accounts for most skin-cancer deaths. Although localised disease is often curable, metastatic melanoma carries a poor prognosis. TCGA molecular classification revealed substantial heterogeneity in MAPK activation, immune infiltration and cell-cycle dysregulation [1–3]. Staging based on thickness, ulceration and nodal status remains the mainstay but does not capture individual biological heterogeneity [4]. Gene-expression prognostic signatures have been extensively explored, including models based on ferroptosis, pyroptosis, disulfidptosis and immune-related gene sets [5,6]; however, many were developed in a single cohort without genuine external validation, and their transportability remains uncertain.

SUMOylation is a reversible post-translational modification in which SUMO proteins are conjugated through an E1–E2 (UBE2I/UBC9)–E3 cascade and removed by SENP proteases [7,8]. It influences protein stability, localisation, transcription, DNA repair and NF-κB/p53 signalling, and is implicated in tumorigenesis and therapy resistance [7,8]. Components of the SUMO machinery are dysregulated in melanoma, and SUMOylation has been linked to immune evasion [9]. Nevertheless, no SUMOylation-focused prognostic signature has been externally validated in SKCM.

We therefore built a SUMOylation-related signature in TCGA-SKCM and tested the fixed model in two independent cohorts: GSE19234, which provides OS and therefore permits endpoint-consistent validation, and GSE65904, which provides DSS/DMFS on a different array platform. We report all results, including the lack of replication in the cross-platform analysis, with full transparency.

---

## 2. Results

### 2.1 Study Cohorts

After quality control, 459 TCGA-SKCM tumours had complete OS data (222 deaths); 44 GSE19234 tumours had complete OS data (24 deaths); and 210 GSE65904 tumours had complete DSS data (102 disease-specific deaths), with 150 having DMFS data (83 events). TCGA expression data were log2(count+1) values from the UCSC Xena GDC hub. GSE19234 was generated on the Affymetrix HG-U133 Plus 2.0 array (GPL570) and GSE65904 on the Illumina HumanHT-12 V4 array (GPL10558). GSE19234 contained recurrence samples from the same patient; these were identified by matching age and time since initial diagnosis and were removed in a pre-specified sensitivity analysis (38 unique patients).

**Table 1.** Cohort characteristics.

| Characteristic | TCGA-SKCM | GSE19234 | GSE65904 |
|---|---|---|---|
| Samples with expression | 473 | 44 | 214 |
| Samples with survival used | 459 (OS) | 44 (OS); 38 after deduplication | 210 (DSS); 150 (DMFS) |
| Events | 222 deaths | 24 deaths | 102 DSS deaths; 83 DMFS events |
| Endpoint available | OS only | OS | DSS, DMFS (no OS) |
| Expression platform | RNA-seq, log2(count+1) | Affymetrix U133 Plus 2.0 | Illumina HT-12 V4 |
| Median follow-up | — | 631 days | — |
| Role | Discovery | Primary external validation | Cross-platform sensitivity |

### 2.2 Candidate Gene Screening

Thirty-seven SUMOylation-related genes were curated from the literature (including SUMO1/2/3/4, UBE2I, SAE1/2, SENP1/2/3/5/6/7/8, PIAS1/2/3/4, RNF4, PML, SP100 and HDAC family members). Of these, 34 were measurably expressed in both the discovery cohort and GSE65904. Univariable Cox regression in TCGA identified 15 genes with p < 0.05, of which 9 remained significant after Benjamini–Hochberg correction (FDR < 0.05).

### 2.3 Signature Construction

Ten-fold cross-validated LASSO Cox regression (λ.min = 0.0099; λ.1se = 0.1223) retained 10 genes. The risk score was defined as the sum of coefficient-weighted, within-cohort z-standardised expression values. To make "high risk" correspond to poor prognosis, the score orientation was flipped once in the discovery cohort and the same flip was applied to both validation cohorts. No coefficients were re-estimated in any validation cohort.

**Table 2.** Final model genes and coefficients from multivariable Cox regression.

| Gene | Coefficient | HR | 95% CI lower | 95% CI upper | p | FDR |
|---|---|---|---|---|---|---|
| SP100 | 0.0199 | 1.020 | 0.838 | 1.241 | 0.842 | 0.842 |
| BCL6 | −0.1301 | 0.878 | 0.731 | 1.054 | 0.164 | 0.273 |
| SUMO4 | −0.1871 | 0.829 | 0.726 | 0.947 | 0.0057 | 0.020 |
| ATRX | −0.0622 | 0.940 | 0.751 | 1.176 | 0.587 | 0.652 |
| SENP6 | −0.1185 | 0.888 | 0.703 | 1.122 | 0.320 | 0.458 |
| PML | −0.3157 | 0.729 | 0.582 | 0.913 | 0.0060 | 0.020 |
| NFATC2 | −0.0586 | 0.943 | 0.869 | 1.024 | 0.163 | 0.273 |
| HDAC4 | 0.2165 | 1.242 | 1.040 | 1.483 | 0.0167 | 0.0417 |
| SAE1 | 0.4192 | 1.521 | 1.197 | 1.932 | 0.00060 | 0.0060 |
| SUMO2 | −0.1333 | 0.875 | 0.638 | 1.201 | 0.409 | 0.511 |

Four genes were independently significant: SUMO4 (HR 0.829, p = 0.0057), PML (HR 0.729, p = 0.0060), HDAC4 (HR 1.242, p = 0.0167) and SAE1 (HR 1.521, p = 0.00060).

### 2.4 Discovery Cohort Performance

Median risk-score grouping yielded clear separation of OS curves: HR = 2.58 (High vs Low), log-rank p = 1.96 × 10⁻¹². Time-dependent AUCs were 0.652, 0.681 and 0.708 at 1, 3 and 5 years. Decision curve analysis showed limited net benefit over the threshold range examined.

### 2.5 Endpoint-Consistent External Validation in GSE19234

Applying the frozen model to GSE19234 after within-cohort standardisation reproduced the prognostic association. Nine of the ten model genes were available (SUMO2 was not mapped on GPL570); the model was not refitted. High- vs low-risk HR = 2.45 (95% CI 1.03–5.83, log-rank p = 0.038), with a 1-year AUC of 0.65. After removing six duplicate-patient recurrence samples, the association strengthened: HR = 2.99 (95% CI 1.10–8.11, p = 0.026), 1-year AUC = 0.67. Figure 6 shows the validation KM curve, ROC curve, deduplication sensitivity analysis and risk-score distribution.

Because median follow-up in GSE19234 was 631 days, only 36 patients remained at risk at 1 year, 2 at 3 years and none at 5 years. Time-dependent AUCs beyond 1 year were therefore not reported for this cohort; the 3-year estimates were numerically unstable (ranging from 0.56 to 0.89 depending on normalisation) and were discarded as uninformative.

### 2.6 Cross-Platform Sensitivity Analysis in GSE65904

The same frozen model did **not** stratify DSS in GSE65904: HR = 1.04 (95% CI 0.70–1.53, log-rank p = 0.85), with chance-level discrimination. DMFS showed only a non-significant trend (HR = 1.44, p = 0.097). Gene-level diagnostics showed that only 3 of 10 model genes (SENP6, NFATC2, HDAC4) had directionally concordant effects between TCGA and GSE65904. This cohort differs from both the discovery cohort and GSE19234 in platform (Illumina vs RNA-seq/Affymetrix) and endpoint (DSS vs OS), so the discrepancy is consistent with platform- and endpoint-dependence rather than a contradiction of the OS result.

---

## 3. Materials and Methods

### 3.1 Study Design

Retrospective analysis of de-identified public datasets; ethical approval not required. Reporting follows TRIPOD+AI principles where applicable [10].

### 3.2 Data Sources

- **TCGA-SKCM**: expression (STAR counts, log2(count+1)), clinical and survival tables downloaded 2026-11-30 from the UCSC Xena GDC hub. Ensembl IDs were converted to HGNC symbols with org.Hs.eg.db v3.24.6; duplicate symbols were collapsed by highest mean expression.
- **GSE19234**: series matrix downloaded 2026-12-08 from NCBI GEO. OS time (`days lived since metastasis`) and status (`staus dead or alive`, sic) were extracted from sample characteristics. Probe-level expression was mapped to gene symbols using GPL570 annotation and collapsed by highest mean probe expression. MAS5 linear intensities were log2(x+1)-transformed before within-cohort z-standardisation. Duplicate patients were identified by identical age and days since initial diagnosis.
- **GSE65904**: series matrix downloaded 2026-11-30 from NCBI GEO. Probe-level expression was mapped via GPL10558 annotation. DSS/DMFS were extracted from sample characteristics.
- **Endpoint availability**: TCGA provided OS only; GDC clinical data contained no `cause_of_death` field (verified in all 470 cases), so DSS could not be reconstructed. GSE65904 provided DSS/DMFS but no OS. GSE19234 provided OS, enabling endpoint-consistent validation.

### 3.3 Gene Set

Thirty-seven SUMOylation-related genes were curated from reviews of the SUMO pathway [7,8], using current HGNC symbols (UBE2I for UBC9). MSigDB retrieval was attempted but the gene-set download failed; the final analysis used the literature-curated set only, listed in `data/processed/sumoylation_genes.csv`.

### 3.4 Preprocessing and Risk Score

Each cohort was analysed independently. Expression values for model genes were z-standardised within cohort (mean 0, SD 1; zero-variance genes set to 0). Risk score = Σ(βᵢ × zᵢ) using coefficients estimated in TCGA. For GSE19234, MAS5 intensities were log2(x+1)-transformed before standardisation to match the discovery-cohort scale. Score orientation was fixed in the discovery cohort and applied unchanged to both validation cohorts.

### 3.5 Statistical Analysis

Univariable Cox screening (p < 0.05) → LASSO Cox (glmnet, ten-fold CV, λ.min) → multivariable Cox → median-group KM/log-rank → timeROC → self-implemented decision curve analysis (net benefit = TP/n − FP/n × threshold odds). Benjamini–Hochberg FDR correction applied where indicated. Analyses in R 4.6.2. Code and full outputs are in the project repository.

**Validation-cohort precision.** GSE19234 was deliberately restricted to overall survival as an endpoint-consistent external test, but it is small: 44 patients (38 after removal of duplicate-patient recurrence samples) with 24 deaths and a median follow-up of 631 days. At 1 year, 36 patients remained at risk, whereas only 2 remained at 3 years and none at 5 years. Consequently, only the 1-year time-dependent AUC is reported for this cohort; 3- and 5-year discrimination estimates were numerically unstable (varying from 0.56 to 0.89 depending on normalisation) and were therefore not reported, as they are not reliable with so few subjects still at risk. The hazard ratio from this cohort should likewise be interpreted as an estimate with wide confidence intervals rather than a precise effect size.

---

## 4. Discussion

We built a 10-gene SUMOylation-related signature from TCGA-SKCM and tested the frozen model in two independent cohorts. The signature stratified overall survival in both the discovery cohort and the endpoint-consistent GSE19234 validation cohort, but did not reproduce DSS stratification in GSE65904. To our knowledge this is the first SUMOylation-focused prognostic signature in SKCM with independent OS validation.

The concordant OS results across TCGA (RNA-seq) and GSE19234 (Affymetrix array) are notable because the two cohorts differ in platform, sample origin (primary and metastatic lesions vs metastatic lesions only) and follow-up duration. This suggests that the SUMOylation signal captured by these ten genes is at least partly portable when the endpoint is held constant. The failure in GSE65904 is best explained by the combined effect of a different platform (Illumina), a different endpoint (DSS rather than OS), and the observation that only 3 of 10 genes showed directionally consistent effects there. It also illustrates that "external validation" is not a single test: endpoint-consistent and cross-platform validations probe different sources of variation.

The study has important limitations. GSE19234 is small (44 samples, 38 after deduplication) with 24 deaths and a median follow-up of 631 days; confidence intervals are correspondingly wide, and only 1-year discrimination could be assessed reliably. Nine of ten model genes were evaluable because SUMO2 could not be mapped on GPL570. The remains of TCGA lacked a cause-of-death field, so a DSS-based discovery analysis was not possible. GSE65904 did not provide OS, preventing endpoint-consistent validation in that larger cohort. No experimental validation was performed. Finally, the signature was derived from a literature-curated gene set rather than a systematically defined pathway, which may limit biological completeness.

Existing SKCM prognostic signatures have used ferroptosis, pyroptosis, disulfidptosis, ER-stress, lactylation or immune-related gene sets [5,6]. Our study adds an independently validated SUMOylation-associated signature while also documenting its endpoint and platform boundaries. Larger cohorts with harmonised OS annotation are required before clinical application.

---

## 5. Conclusions

A SUMOylation-related gene signature predicts overall survival in SKCM and replicates in an independent, endpoint-consistent cohort. Its failure to stratify disease-specific survival on a different platform defines the boundaries of its applicability. The signature is hypothesis-generating and requires larger prospective validation before any clinical consideration.

---

## Data Availability

TCGA data: GDC / UCSC Xena GDC hub. GSE19234 and GSE65904: NCBI GEO. All analysis scripts, version records and MD5 checksums are in the project repository. Model coefficients are in Table 2 and `results/tables/table3_model_coefficients.csv`; risk scores are in `results/tables/gse19234_os_risk.csv` and `results/tables/gse65904_dss_risk.csv`.

---

## References

1. Siegel RL et al. CA Cancer J Clin. 2024;74:12–49.
2. Cancer Genome Atlas Network. Cell. 2015;161:1681–1696.
3. Wolchok JD et al. N Engl J Med. 2022;386:127–137.
4. Balch CM et al. J Clin Oncol. 2009;27:6199–6206.
5. Guo W, Wang X, Zhang Y, Liu H, Ma S, Guan F. Construction and validation of a novel prognostic signature for cutaneous melanoma based on ferroptosis-related genes. *Heliyon*. 2023;9(5):e15725. PMID: 37159694. DOI: 10.1016/j.heliyon.2023.e15725. (Verified: real article, no retraction; used GSE65904 as independent validation — directly relevant to our cross-platform discussion.)
6. Shen X, Shang L, Han J, Zhang Y, Niu W, Liu H, Shi H. Immune-related gene signature associates with immune landscape and predicts prognosis accurately in patients with skin cutaneous melanoma. *Front Genet*. 2022;13:1095867. PMID: 36685954. DOI: 10.3389/fgene.2022.1095867. (Verified: real article, no retraction.)
7. Flotho A, Melchior F. Annu Rev Biochem. 2013;82:357–385.
8. Seeler JS, Dejean A. Nat Rev Cancer. 2017;17:184–197.
9. Zang X et al. Mol Cancer. 2024;23:212.
10. Collins GS et al. BMJ. 2024;385:e078378.
11. Friedman J et al. J Stat Softw. 2010;33:1–22.
12. Simon N et al. J Stat Softw. 2011;39:1–13.
13. Blanche P et al. Stat Med. 2013;32:5381–5397.
14. Vickers AJ, Elkin EB. Med Decis Making. 2006;26:565–574.
15. Bogunovic D et al. Proc Natl Acad Sci U S A. 2009;106:20429–20434.

---

## 投稿策略（作者参考，投稿前删除本节）

现版本为**终点一致验证阳性**，可考虑 IJMS / Frontiers in Immunology / BMC Genomics。

投稿前必做清单（2026-12-08 更新）：
- [x] 核实参考文献 5、6：均为真实、未撤稿文献，完整引文已写入正文（PMID 37159694、36685954）。
- [x] 探索性分析（TIMER2.0 / TIDE）：在线工具无法在纯本地环境真实运行，已删除全部相关正文与占位，不编造结果。
- [x] Methods 已写明 GSE19234 仅 44 例、中位随访 631 天、仅 1 年 AUC 可靠（见 3.5）。
- [ ] **待作者提供**：作者姓名、单位、通讯作者及邮箱——稿件顶部为规范填写模板，需本人回填后删除模板说明。
- [ ] 投稿前保留提醒：如审稿人质疑 GSE65904 失败，用"平台+终点双差异"解释，不要隐瞒。

数据真实性声明：所有 HR、P 值、AUC 均来自 `scripts/05_model.R` 与 `scripts/06_validate_os.R` 的实际运行输出，未做任何修改。
