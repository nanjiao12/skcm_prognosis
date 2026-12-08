# Manuscript Draft — SUMOylation-Related Prognostic Signature in SKCM

> **⚠️ 已废弃，请勿使用 / SUPERSEDED**：本文件是早期写作骨架（终点为 DSS、队列仅 GSE65904），已被真实结果版 **`docs/manuscript_results.md`** 完全取代。本稿中所有 `[[...]]` 均为占位符，其中的 TIMER2.0 / TIDE 探索性分析段落也已从真实结果版中删除（在线工具无法在纯本地环境真实运行，不编造结果）。请以 `manuscript_results.md` 为唯一投稿基础。保留本文件仅为记录写作思路演进。
>
> **目标期刊（初定）**：*International Journal of Molecular Sciences* (IJMS, MDPI)，2025 JIF = 5.6（JCR 2026 发布），Q1（Biochemistry & Molecular Biology），SCIE/PubMed 收录，初审约 16 天，Gold OA，APC 约 2900 CHF（投稿前请到官网核实）。IJMS 不是纯生信期刊，但设有分子/组学计算分析栏目，近一年大量发表 TCGA+GEO 预后模型类文章，是与本项目类型匹配的 "IF≈5" 现实选择。
> - 备选 A：*Frontiers in Immunology*（IF 约 5.7–6，需把免疫浸润/TIDE 从"探索性"提升为主线，并补实验验证才稳）。
> - 备选 B：*BMC Genomics*（2025 JIF 3.9，纯组学/生信定位，门槛更匹配但 IF 低于 5）。
> - 不推荐 *Bioinformatics*（2025 JIF 5.5）：该刊以方法学创新为主，常规 TCGA/GEO 预后模型极易 desk reject。
>
> **格式**：按 IJMS 作者指南排版（摘要分 Background/Methods/Results/Conclusions；正文顺序 Introduction → Results → Materials and Methods → Discussion → Conclusions）。

---

## Title

**A SUMOylation-Related Gene Signature for Predicting Disease-Specific Survival in Skin Cutaneous Melanoma: Development and External Validation**

Short title: SUMOylation signature in melanoma

**Authors**: [[AUTHOR_LIST]]  [[AFFILIATION]]  [[CORRESPONDING_AUTHOR_AND_EMAIL]]

---

## Abstract

**Background:** Skin cutaneous melanoma (SKCM) remains the most aggressive form of skin cancer, and disease-specific survival (DSS) cannot be accurately predicted by TNM stage alone. SUMOylation is a reversible post-translational modification that regulates protein stability, DNA damage responses and immune signalling, but its prognostic relevance in SKCM has not been systematically evaluated.

**Methods:** Transcriptomic and clinical data of SKCM were obtained from The Cancer Genome Atlas (TCGA). Candidate genes were defined as SUMOylation-related genes retrieved from the Molecular Signatures Database (REACTOME_SUMOYLATION and GO_SUMOYLATION) and from published SUMO pathway components. Univariable Cox regression followed by least absolute shrinkage and selection operator (LASSO) Cox regression was used to construct a risk score in the TCGA discovery cohort. The fixed gene set and coefficients were applied, after within-cohort standardisation, to the independent GSE65904 cohort (n = 214). DSS was the primary endpoint and distant metastasis-free survival (DMFS) was used for sensitivity analysis. Tumour immune infiltration and predicted immunotherapy response were explored as secondary, descriptive analyses.

**Results:** [[INSERT: number of candidate genes; number of LASSO-selected genes and gene symbols; HR (95% CI) and p value for high vs low risk in TCGA; 1-/3-/5-year AUCs; C-index; multivariable Cox HR and p value; GSE65904 DSS HR, p value and AUCs; DMFS sensitivity HR and p value; direction and p values of immune/TIDE differences]].

**Conclusions:** [[INSERT: one-sentence neutral conclusion — e.g., "A SUMOylation-related gene signature stratified DSS in two independent public cohorts and may serve as a hypothesis-generating tool for melanoma prognostication." Always add: "Prospective studies and experimental validation are required before clinical use."]]

**Keywords:** skin cutaneous melanoma; SUMOylation; disease-specific survival; prognostic signature; LASSO Cox regression; external validation; tumour immune microenvironment

---

## 1. Introduction

Cutaneous melanoma arises from melanocytes and accounts for the majority of skin-cancer deaths. Although localized disease is often curable by surgical excision, metastatic melanoma has a poor prognosis and a substantial fraction of patients ultimately die of the disease [1,2]. The molecular classification of melanoma defined by The Cancer Genome Atlas (TCGA) revealed considerable heterogeneity in MAPK pathway activation, immune infiltration and cell-cycle dysregulation [3]. Immune checkpoint blockade and targeted therapy have improved outcomes for some patients, yet response rates remain limited and biomarkers that reliably identify patients at high risk of disease-specific death are still needed [2,4].

The current staging system, based on tumour thickness, ulceration, nodal status and metastatic spread, remains the mainstay of prognosis but does not capture the biological heterogeneity of individual tumours [5]. Gene expression-based prognostic signatures have therefore been extensively explored in melanoma, including models derived from ferroptosis-, pyroptosis-, disulfidptosis- and immune-related gene sets [6,7]. However, most such studies were developed in a single cohort, used overall survival (OS) rather than disease-specific endpoints, or lacked true external validation; consequently, their clinical transferability remains uncertain.

SUMOylation is a reversible post-translational modification in which SUMO proteins (SUMO1/2/3) are conjugated to target proteins through an E1–E2 (UBC9)–E3 enzymatic cascade and removed by SENP proteases [8]. It influences protein stability, subcellular localisation, transcriptional activity, DNA damage repair and NF-κB/p53 signalling, and has been implicated in tumorigenesis, metastasis and therapy resistance across multiple cancer types [8,9]. Components of the SUMO machinery, particularly UBC9 and specific SENP family members, are dysregulated in several malignancies, including melanoma, and SUMOylation has recently been linked to melanoma immune evasion through modulation of interferon-γ-driven antigen presentation and immunogenic cell death [10]. Nevertheless, pan-cancer SUMO analyses do not address the melanoma-specific question, and to our knowledge no SUMOylation-focused prognostic signature has been developed and externally validated for DSS in SKCM.

In this study, we assembled a SUMOylation-related gene set from curated databases and published pathway components, constructed a LASSO Cox risk score in TCGA-SKCM, and evaluated the same model in the independent GSE65904 cohort. DSS was used as the primary endpoint to avoid contamination by non-cancer deaths, and DMFS was analysed as a sensitivity endpoint. Immune infiltration and predicted immunotherapy response were examined descriptively to generate hypotheses about the biological correlates of the signature. The analysis was designed as a fully reproducible, public-data-only study with explicit reporting of data versions, model coefficients and limitations.

---

## 2. Results

### 2.1 Study Cohorts and Baseline Characteristics

After quality control, [[N_TCGA]] TCGA-SKCM tumours and [[N_GSE]] GSE65904 tumours with complete survival and expression data were included. The median follow-up was [[INSERT]] in TCGA and [[INSERT]] in GSE65904; the numbers of deaths, disease-specific deaths and distant metastases were [[INSERT]]. Baseline age, sex and stage distributions are summarised in Table 1. The two cohorts differed in [[INSERT: platform, stage distribution, proportion of metastatic samples, or "were broadly comparable after standardisation"]], which is why all comparisons were performed within cohorts using a fixed model rather than by pooling raw expression values.

**Table 1.** Baseline characteristics of the discovery and validation cohorts.

| Characteristic | TCGA-SKCM (n = [[N_TCGA]]) | GSE65904 (n = [[N_GSE]]) |
|---|---|---|
| Age, median (range) | [[INSERT]] | [[INSERT]] |
| Sex, male / female | [[INSERT]] | [[INSERT]] |
| Stage III / IV | [[INSERT]] | [[INSERT]] |
| DSS events, n (%) | [[INSERT]] | [[INSERT]] |
| DMFS events, n (%) | [[INSERT]] | [[INSERT]] |
| Median follow-up, months | [[INSERT]] | [[INSERT]] |

### 2.2 SUMOylation-Related Candidate Genes

The REACTOME_SUMOYLATION and GO_SUMOYLATION gene sets yielded [[N_MSIGDB]] unique genes, and [[N_LIT]] pathway components were added from the literature. After merging, duplicate removal and filtering to genes measured in the TCGA expression matrix, [[N_CAND]] candidate SUMOylation-related genes entered survival screening (Figure 2A). Univariable Cox regression identified [[N_UNI]] genes significantly associated with DSS (p < 0.05; Figure 2B, Table 2). [[INSERT: if none or very few genes are significant, state this plainly and report the alternative screening threshold used, e.g. p < 0.1, with justification — do not silently change the threshold.]]

### 2.3 Construction of the Prognostic Signature

LASSO Cox regression with ten-fold cross-validation selected [[N_MODEL]] genes at the optimum penalty (λ = [[INSERT_LAMBDA]], λ.min criterion; Figure 3A,B). The final risk score was calculated as the sum of within-cohort standardised expression values multiplied by the corresponding LASSO coefficients:

`Risk score = Σ (βᵢ × zᵢ)`, where zᵢ is the z-score of gene i within each cohort and βᵢ is the fixed coefficient estimated in TCGA.

The selected genes and coefficients are listed in Table 3. [[INSERT: 1–2 sentences describing the direction of effects, e.g., "Three genes had positive coefficients (putative risk factors) and two had negative coefficients (putative protective factors)." Do not speculate about mechanism here.]]

**Table 3.** Final signature genes and coefficients (must be released with the code).

| Gene | LASSO coefficient | Direction | Uni-Cox HR (95% CI) | p value |
|---|---|---|---|---|
| [[GENE_1]] | [[INSERT]] | [[INSERT]] | [[INSERT]] | [[INSERT]] |
| [[GENE_2]] | [[INSERT]] | [[INSERT]] | [[INSERT]] | [[INSERT]] |
| [[...]] | [[INSERT]] | [[INSERT]] | [[INSERT]] | [[INSERT]] |

### 2.4 Prognostic Performance in the Discovery Cohort

Patients were divided into high- and low-risk groups at the median risk score. The distribution of risk scores and survival status is shown in Figure 4A,B. Kaplan–Meier analysis demonstrated a significant separation of DSS curves (log-rank p = [[INSERT]]; HR = [[INSERT]], 95% CI [[INSERT]]; Figure 4C). Time-dependent ROC analysis yielded AUCs of [[INSERT]], [[INSERT]] and [[INSERT]] at 1, 3 and 5 years, respectively (Figure 4D), and the C-index was [[INSERT]]. Decision curve analysis indicated a net benefit of the risk score across the threshold probability range of [[INSERT]] (Figure 4E). In a multivariable Cox model adjusted for age, sex and stage, the risk score remained independently associated with DSS (HR = [[INSERT]], 95% CI [[INSERT]], p = [[INSERT]]; Table 2).

### 2.5 External Validation in GSE65904

The fixed gene set and coefficients were applied to GSE65904 after within-cohort standardisation. The risk score again stratified DSS (high vs low: HR = [[INSERT]], 95% CI [[INSERT]], log-rank p = [[INSERT]]; Figure 5A,B). Time-dependent ROC analysis gave AUCs of [[INSERT]], [[INSERT]] and [[INSERT]] at 1, 3 and 5 years (Figure 5C). The direction of the association for each individual gene was [[INSERT: concordant / partly discordant with TCGA — if discordant, discuss honestly in Section 4]].

### 2.6 Sensitivity Analysis Using DMFS

To test whether the association was specific to cancer-related death, the same model was evaluated for DMFS in GSE65904. High-risk patients had significantly [[INSERT: shorter / no different]] DMFS (HR = [[INSERT]], 95% CI [[INSERT]], p = [[INSERT]]; Figure 5D), with AUCs of [[INSERT]] at [[INSERT]] years. [[INSERT: if DMFS is null, state that explicitly — a negative sensitivity analysis is a finding, not a failure.]]

### 2.7 Exploratory Immune and Immunotherapy-Related Analyses

Tumour immune infiltration estimated with TIMER2.0 differed between risk groups: [[INSERT: which cell types were significantly different, direction and p values]] (Figure 6A,B). Predicted immunotherapy response scores obtained with the TIDE framework were [[INSERT: higher / lower]] in the high-risk group (p = [[INSERT]]; Figure 6C), suggesting [[INSERT: a hypothesis, e.g., "an association between SUMOylation-related risk and an immunosuppressive phenotype"]]. These analyses were exploratory and descriptive; no causal inference is made.

---

## 3. Materials and Methods

### 3.1 Study Design and Ethics

This was a retrospective, public-data-only study conducted in accordance with the TRIPOD+AI reporting guidance [11]. All data were obtained from de-identified public repositories; therefore, ethical approval and informed consent were not required. The study followed the workflow shown in Figure 1: candidate gene selection → LASSO Cox modelling in the discovery cohort → validation in an independent cohort → sensitivity analysis → exploratory immune characterization.

### 3.2 Data Sources

- **Discovery cohort:** TCGA-SKCM gene expression (RNA-seq, STAR counts converted to TPM and log2-transformed) and clinical data were retrieved from the GDC portal using TCGAbiolinks. Data release version, download date and file checksums are recorded in the project README.
- **Validation cohort:** GSE65904 ([[INSERT: series matrix version / download date]]) was downloaded from NCBI GEO using GEOquery. The dataset comprises 214 unique melanoma biopsies profiled on the Illumina HumanHT-12 V4 BeadChip (GPL10558) [12]. Probe-level expression was collapsed to gene symbols by averaging probes mapping to the same gene. Clinical annotation included disease-specific survival (DSS) and distant metastasis-free survival (DMFS) in days with event indicators, as well as age, sex and stage [12,13].
- **Endpoint definition:** DSS was the primary endpoint in both cohorts. DMFS was analysed as a sensitivity endpoint in GSE65904. If TCGA does not provide a cause-of-death variable for a sufficient number of patients, OS will be used as a surrogate in the discovery cohort, and this substitution will be explicitly stated in the Methods, Results and Limitations. **Do not write "DSS in TCGA" unless this was actually verified from the downloaded clinical table.**

### 3.3 SUMOylation-Related Gene Set

SUMOylation-related genes were collected from the MSigDB collections REACTOME_SUMOYLATION and GO_SUMOYLATION via the R package msigdbr, supplemented by canonical SUMO pathway components reported in reviews (SUMO1, SUMO2, SUMO3, UBC9, the SENP family, the PIAS family and RNF4) [8,9]. The union was deduplicated by official gene symbol and intersected with the genes measured in the TCGA expression matrix. No tumour-versus-normal differential expression analysis was performed because TCGA-SKCM contains very few normal samples; such a comparison would be underpowered and could introduce bias.

### 3.4 Expression Preprocessing and Harmonisation

Counts were converted to TPM within TCGA and log2-transformed. GSE65904 series matrix values were already normalised and were log2-transformed where appropriate. For each cohort independently, expression values of the genes entering the model were converted to z-scores (mean 0, SD 1) before risk-score calculation. The two cohorts were analysed separately; raw expression values were not pooled and no cross-platform batch correction was applied, because the model coefficients were fixed in the discovery cohort and the validation cohort was evaluated as an independent unit.

### 3.5 Model Construction

Univariable Cox proportional hazards regression was applied to each candidate gene in the discovery cohort, and genes with p < 0.05 were entered into LASSO Cox regression (glmnet; ten-fold cross-validation; λ selected by the λ.min criterion) [14,15]. Non-zero coefficients defined the final signature. The risk score was computed as the sum of coefficient-weighted z-scores. The proportional hazards assumption was assessed with Schoenfeld residuals; genes violating the assumption were [[INSERT: retained with sensitivity analysis / excluded — report what was actually done]].

### 3.6 Model Evaluation and Validation

Patients were classified as high- or low-risk using the median risk score of each cohort. Survival curves were estimated by the Kaplan–Meier method and compared with the log-rank test [16,17]. Time-dependent ROC curves and AUCs at 1, 3 and 5 years were calculated with timeROC [18]. Discrimination was additionally summarised by Harrell's C-index [19]. Clinical utility was assessed by decision curve analysis [20]. Multivariable Cox regression adjusted for age, sex and stage was used to test whether the risk score was an independent prognostic factor. The same gene set, coefficients and median cut-off rule were applied unchanged to GSE65904 for external validation.

### 3.7 Sensitivity and Exploratory Analyses

DMFS in GSE65904 was analysed with the same KM/ROC approach. Immune cell fractions were estimated using TIMER2.0 [21]. Immunotherapy response was explored with the TIDE framework, which models T-cell dysfunction and exclusion from bulk expression profiles [22]; because the original TIDE web server has been retired, scores were obtained with [[INSERT: TIDEpy / CIDE module, stating version and date]]. Group comparisons used the Wilcoxon rank-sum test. All exploratory p values are nominal and unadjusted for multiple testing, and results are interpreted as hypothesis-generating only.

### 3.8 Statistical Analysis

Analyses were performed in R 4.6.2 (R Core Team) with Bioconductor packages [23]. Two-sided p < 0.05 was considered statistically significant. Package versions are recorded in the project README and in the reproduced session info. Code and processed data are available at [[INSERT: GitHub repository URL]].

---

## 4. Discussion

This study built a prognostic model from SUMOylation-related genes and evaluated it in an independent melanoma cohort using DSS as the primary endpoint. The main finding was that [[INSERT: one sentence with the key effect size, without overstating clinical value]]. Because the same coefficients were applied to a different platform without re-fitting, the external validation provides a more honest estimate of transportability than internal cross-validation alone.

Existing SKCM prognostic signatures have typically been constructed around ferroptosis, pyroptosis, disulfidptosis, endoplasmic-reticulum stress, lactylation or immune-related gene sets [6,7]. SUMOylation offers a biologically distinct angle: it is a reversible modification that couples protein turnover to stress and immune signalling, and its components are druggable in principle [8,9]. A recent pan-cancer study reported widespread SUMO pathway activation and identified SENP5 as a candidate target [10], and melanoma-specific work has linked PIAS1-mediated STAT1 SUMOylation to immune evasion [24]. Our results extend this line of evidence from mechanism and pan-cancer description to cohort-level prognostic stratification, while deliberately avoiding a causal claim.

A plausible biological interpretation is that tumours with a high SUMOylation-related risk score have alterations in DNA damage handling, proliferation and interferon-γ-related antigen presentation, which could favour immune escape. The observed differences in TIMER2.0 immune fractions and TIDE scores are consistent with this idea, but must be treated as correlational: bulk transcriptomes cannot distinguish tumour-intrinsic SUMOylation from immune-cell composition, and TIDE is itself a prediction model with known calibration limits [22].

Several limitations should be emphasised. First, both cohorts are retrospective public datasets with different platforms, sample sizes, stage distributions and endpoints; GSE65904 provides DSS/DMFS rather than OS, and TCGA DSS availability must be verified before the discovery analysis is finalised. Second, the SUMOylation gene set depends on current database annotations and literature curation, which are incomplete and evolve over time. Third, LASSO models are prone to overfitting and coefficient instability; the modest number of events relative to candidate genes, the use of a single median cut-off and the lack of calibration-in-the-large all constrain interpretation. Fourth, the immune and immunotherapy analyses were exploratory and not corrected for multiple testing. Finally, this is a purely computational association study: no in vitro or in vivo experiments, no prospective validation and no clinical decision-making data support the signature. Accordingly, the model should be regarded as a hypothesis-generating research tool, not a clinical predictor.

Future work should verify endpoint consistency in larger cohorts, test the stability of the selected genes under alternative penalisation and cut-off strategies, and examine the selected genes at protein level in tissue microarrays. Only after such validation should the signature be considered for any clinical use.

---

## 5. Conclusions

A SUMOylation-related gene signature derived from public transcriptomic data stratified disease-specific survival in SKCM and retained prognostic value in an independent cohort. The signature also showed exploratory associations with immune infiltration and predicted immunotherapy response. These findings generate testable hypotheses about SUMOylation and melanoma prognosis; prospective cohorts and experimental validation are required before any clinical application.

---

## Supplementary Materials

**Figure S1.** LASSO coefficient profiles for all candidate genes.
**Figure S2.** Schoenfeld residual diagnostics for the final model.
**Figure S3.** Alternative cut-off (e.g., maximally selected log-rank statistic) sensitivity analysis.
**Table S1.** Full list of SUMOylation-related candidate genes and sources.
**Table S2.** Univariable Cox results for all candidate genes.

---

## Author Contributions

[[INSERT: conceptualization, methodology, software, data curation, writing — use CRediT roles]]

## Funding

[[INSERT: funders and grant numbers, or "This research received no external funding."]]

## Data Availability Statement

TCGA data are available from the GDC portal (https://portal.gdc.cancer.gov/); GSE65904 is available from NCBI GEO (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65904). Analysis code is available at [[INSERT: GitHub URL]].

## Acknowledgments

[[INSERT or delete]]

## Conflicts of Interest

The authors declare no conflicts of interest.

---

## References

1. Siegel RL, Giaquinto AN, Jemal A. Cancer statistics, 2024. *CA Cancer J Clin*. 2024;74(1):12–49.
2. Wolchok JD, Chiarion-Sileni V, Gonzalez R, et al. Long-term outcomes with nivolumab plus ipilimumab or nivolumab alone in patients with advanced melanoma. *N Engl J Med*. 2022;386(2):127–137.
3. Cancer Genome Atlas Network. Genomic classification of cutaneous melanoma. *Cell*. 2015;161(7):1681–1696.
4. Robert C, Ribas A, Wolchok JD, et al. Anti-programmed-death-receptor-1 treatment with pembrolizumab in ipilimumab-refractory advanced melanoma: a randomised dose-comparison cohort of a phase 1 trial. *Lancet*. 2014;384(9948):1109–1117.
5. Balch CM, Gershenwald JE, Soong SJ, et al. Final version of 2009 AJCC melanoma staging and classification. *J Clin Oncol*. 2009;27(36):6199–6206.
6. [[INSERT: real reference for a published SKCM ferroptosis/pyroptosis/disulfidptosis prognostic signature — verify before submission]]
7. [[INSERT: real reference for a published SKCM immune-related prognostic signature validated in GSE65904 — verify before submission]]
8. Flotho A, Melchior F. Sumoylation: a regulatory protein modification in health and disease. *Annu Rev Biochem*. 2013;82:357–385.
9. Seeler JS, Dejean A. SUMO and the robustness of cancer. *Nat Rev Cancer*. 2017;17(3):184–197.
10. [[INSERT: full citation for the pan-cancer SUMOylation/SENP5 study (PMC12626937) once authors and journal are verified]]
11. Collins GS, Moons KGM, Dhiman P, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. *BMJ*. 2024;385:e078378.
12. Cirenajwis H, Ekedahl H, Lauss M, et al. Molecular stratification of metastatic melanoma using gene expression profiling: prediction of survival outcome and benefit from molecular targeted therapy. *Oncotarget*. 2015;6(14):12297–12309.
13. Cabrita R, Lauss M, Sanna A, et al. Tertiary lymphoid structures improve immunotherapy and survival in melanoma. *Nature*. 2020;577:561–565.
14. Friedman J, Hastie T, Tibshirani R. Regularization paths for generalized linear models via coordinate descent. *J Stat Softw*. 2010;33(1):1–22.
15. Simon N, Friedman J, Hastie T, Tibshirani R. Regularization paths for Cox's proportional hazards model via coordinate descent. *J Stat Softw*. 2011;39(5):1–13.
16. Kaplan EL, Meier P. Nonparametric estimation from incomplete observations. *J Am Stat Assoc*. 1958;53(282):457–481.
17. Mantel N. Evaluation of survival data and two new rank order statistics arising in its consideration. *Cancer Chemother Rep*. 1966;50(3):163–170.
18. Blanche P, Dartigues JF, Jacqmin-Gadda H. Estimating and comparing time-dependent areas under receiver operating characteristic curves for censored event times with competing risks. *Stat Med*. 2013;32(30):5381–5397.
19. Harrell FE, Califf RM, Pryor DB, Lee KL, Rosati RA. Evaluating the yield of medical tests. *JAMA*. 1982;247(18):2543–2546.
20. Vickers AJ, Elkin EB. Decision curve analysis: a novel method for evaluating prediction models. *Med Decis Making*. 2006;26(6):565–574.
21. Li T, Fu J, Zeng Z, et al. TIMER2.0 for analysis of tumor-infiltrating immune cells. *Nucleic Acids Res*. 2020;48(W1):W509–W514.
22. Jiang P, Gu S, Pan D, et al. Signatures of T cell dysfunction and exclusion predict cancer immunotherapy response. *Nat Med*. 2018;24(10):1550–1558.
23. Huber W, Carey VJ, Gentleman R, et al. Orchestrating high-throughput genomic analysis with Bioconductor. *Nat Methods*. 2015;12(2):115–121.
24. Zang X, He XY, Xiao CM, et al. Circular RNA-encoded oncogenic PIAS1 variant blocks immunogenic ferroptosis by modulating the balance between SUMOylation and phosphorylation of STAT1. *Mol Cancer*. 2024;23:212.
25. R Core Team. *R: A Language and Environment for Statistical Computing*. R Foundation for Statistical Computing, Vienna, Austria; 2026.

---

## 投稿前必做清单（作者填写，勿随稿提交）

1. [ ] 运行 `01_fetch_data.R`、`03_gene_set.R` 和建模脚本，替换全部 `[[...]]`。
2. [ ] 核实 TCGA 是否可计算 DSS；若不能，全文把发现队列终点改为 OS 并写明。
3. [ ] 检索并补齐参考文献 6、7、10（当前为占位）。
4. [ ] 确认 TIDE 评分实际用的工具（TIDEpy / CIDE）及版本；原 TIDE 网页服务器已停用。
5. [ ] 检查 IJMS 当前投稿要求、APC 和是否属于预警名单；近一年同类型文章是否被接收。
6. [ ] 上传代码与数据版本记录，GitHub 仓库 URL 回填。
7. [ ] 全稿做英文润色；删除本文件顶部的草稿状态说明后再投稿。
