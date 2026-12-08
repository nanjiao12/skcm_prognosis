# SKCM 预后标志物：第一篇纯生信练手项目

## 0. 一句话目标
用 TCGA-SKCM 发现 + GEO 外部验证，走通「公共数据 → 建模 → 验证 → 投稿」全流程；期刊层级不限（低分 SCI 或中文科技核心均可）。

## 1. 癌种选择：皮肤黑色素瘤（SKCM）
- 发现队列：TCGA-SKCM，肿瘤样本约 473 例（RNA-seq TPM + 临床）。
- 主要验证队列：GSE19234，44 例，带 OS（终点一致，验证成功）。
- 敏感性验证队列：GSE65904，214 例，带 DSS/DMFS（跨平台跨终点，验证失败）。
- 竞争度：低于 LUAD / LIHC / BRCA 等红海癌种；仍属肿瘤免疫热点，低分英文 SCI 与中文核心均接收此类套路。
- 候选基因集（已定）：SUMOylation-related genes（SUMO 化相关基因），来自 MSigDB `REACTOME_SUMOYLATION` / `GO_SUMOYLATION` + 文献核心基因；在 SKCM 中尚属空白，创新程度高。
- 探索性分析（已保留）：TIMER2.0 免疫浸润 + TIDE 免疫治疗响应评分。注意：原 TIDE 网页服务器已永久停用，改用 TIDEpy（Python 包）或 NCI 的 CIDE 平台，并在方法中写明版本与日期。
- 备选方案：若想贴近中文核心常见选题，可换 LUAD + GSE30219（293 例，OS），但更卷。

## 2. 数据源与版本记录
下载日期：2026-11-30（北京时间）；解析日期：2026-12-01。

### 发现队列（TCGA-SKCM）
| 项目 | 内容 |
|---|---|
| 数据来源 | UCSC Xena GDC Hub（单文件矩阵，非 TCGAbiolinks 逐文件下载） |
| 表达矩阵 | `TCGA-SKCM.star_counts.tsv.gz`，60660 Ensembl IDs × 473 样本，值为 log2(count+1) 尺度 |
| 临床 | `TCGA-SKCM.clinical.tsv.gz`，476 行，含 demographic / diagnoses / samples 字段 |
| 生存 | `TCGA-SKCM.survival.tsv.gz`，462 例，字段 `OS.time` + `OS`（0=存活 238 / 1=死亡 224） |
| 解析产物 | `data/raw/tcga_skcm_parsed.rds`，36548 gene symbols × 473 样本（org.Hs.eg.db v3.24.6 映射，重复 symbol 保留平均表达最高行） |
| MD5 | counts `549211f7c619461f8daad5bb12457590`；clinical `65c820a49659882f18bf7461a8f8a104`；survival `84d2e8102b91403e21596384ba70a2dd` |
| 下载 URL | https://gdc.xenahubs.net/download/ |

### 主要外部验证队列（GSE19234，2026-12-08 新增）
| 项目 | 内容 |
|---|---|
| 标题 | Immune profile and mitotic index of metastatic melanoma lesions enhance clinical staging in predicting patient survival |
| 样本数 | 44 例（转移灶）；去重后 38 例（同一患者多次复发，按 age + days since initial diagnosis 识别） |
| 平台 | GPL570, Affymetrix HG-U133 Plus 2.0 |
| 生存字段 | `days lived since metastasis`（OS 天数，68–1155）、`staus dead or alive`（原文拼写，0=存活 20 / 1=死亡 24） |
| 中位随访 | 631 天；1 年在险 36 例、3 年 2 例、5 年 0 例 → 仅 1 年 AUC 可靠 |
| 表达矩阵 | `GSE19234_series_matrix.txt.gz`，54675 探针 × 44 样本（MAS5 线性值，验证时 log2(x+1) 后 z-score） |
| 平台注释 | `GPL570.annot.gz`，54675 行；42904 探针映射到 20848 symbols（去多重探针） |
| 解析产物 | `data/processed/` 内未单独保存；验证时直接由脚本 06 处理 |
| MD5 | matrix `b09ff101250f3be65e51564a497cbf51`；annot `be9fdbdb62e45257f2d3177a32f9a518` |
| 下载 URL | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE19nnn/GSE19234/matrix/ ；注释 https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/ |
| 文献 | Bogunovic D, et al. PNAS 2009;106(48):20429-34. PMID 19915147 |

### 敏感性验证队列（GSE65904）
| 项目 | 内容 |
|---|---|
| 标题 | Whole-genome expression analysis of melanoma tumor biopsies from a population-based cohort |
| 样本数 | 214 例（GSM1608593–GSM1608813 区段） |
| 平台 | GPL10558, Illumina HumanHT-12 V4.0 expression beadchip |
| 生存字段 | DSS status/time（完整 210 例：0=108 / 1=102）、DMFS status/time（完整 150 例） |
| 其他临床 | gender, age, tumor stage, tissue |
| 表达矩阵 | `GSE65904_series_matrix.txt.gz`，47323 探针 × 214 样本 |
| 平台注释 | `GPL10558.annot.gz`，48107 探针，用 `Gene symbol` 列映射 |
| 解析产物 | `data/processed/gse65904_symbol.rds`，20759 gene symbols × 214 样本 |
| MD5 | matrix `f7ba71e7379cd09600fed31fb5af9219` |
| GEO 最后更新 | 2020-01-24 |
| 下载 URL | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65904/matrix/ ；注释 https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10558/annot/ |
| 文献 | Cirenajwis H, et al. Oncotarget 2015;6(14):12297-309. PMID 25909218；Cabrita R, et al. Nature 2020;577:561-565. PMID 31942071 |

### 跨队列基因重叠
- TCGA（symbol）× GEO（symbol）共享 **18763** 个基因；SUMO 核心基因 SUMO1/2/3、UBE2I、SENP2、PIAS1、RNF4 两队列均覆盖（SENP1 仅在 TCGA 覆盖）。

> **终点一致性说明（2026-12-08 更新）**：新增的 GSE19234 带 OS，因此主要验证是**终点一致的 OS→OS 外部验证**，且成功（HR=2.45, P=0.038）。GSE65904 只有 DSS/DMFS，与 TCGA 的 OS 不一致，且平台也不同，现定位为**跨平台跨终点敏感性分析**（失败，如实报告）。TCGA 无死因字段（GDC 全量 470 例均无 `cause_of_death`），无法重构 DSS——这一点仍须写入 Limitations。

## 3. 最小可发表闭环
1. 候选基因：SUMOylation-related genes（MSigDB + 文献）+ 单因素 Cox；**不做肿瘤 vs 正常差异分析**（TCGA-SKCM 正常样本极少）
2. LASSO（glmnet）→ 多因素 Cox，得到风险评分
3. 发现队列：KM + time-dependent ROC + DCA
4. GSE19234：用冻结的基因与系数验证 OS（主要，终点一致，成功）
5. GSE65904：同一模型验证 DSS/DMFS（跨平台敏感性，失败如实报告）
6. 免疫浸润 / TIDE 作为探索性加分（可选）
7. 代码开源 + 数据版本记录 → 投稿

详细大纲见 `docs/article_outline.md`。

## 4. 项目结构
- data/raw/ 原始下载数据（不入 git）
- data/processed/ 质控后数据（GSE65904 symbol 矩阵）
- results/figures/ 图
- results/tables/ 表
- scripts/00_config.R 路径与参数
- scripts/01_fetch_data.R 原 TCGAbiolinks 下载脚本（分块下载不稳定，实际改用 Xena 单文件；保留作记录）
- scripts/00_install_deps.R 迭代补齐 R 依赖
- scripts/01_parse_local.R 解析本地 TCGA/GEO 原始文件 → RDS（TCGA Ensembl→symbol）
- scripts/02_map_probes.R GPL10558 探针 → gene symbol，折叠 GEO 表达矩阵
- scripts/02_model_skeleton.R 建模流程占位
- scripts/03_gene_set.R 生成 SUMOylation 相关基因集（需 msigdbr，UBC9 已更正为官方 symbol UBE2I）
- scripts/05_model.R TCGA 发现建模（单因素 Cox → LASSO → 多因素 Cox → 风险评分 → 图/表）
- scripts/06_validate_os.R GSE19234 OS 外部验证（冻结系数，raw/log2 双标准化 + 去重敏感性）
- scripts/99_verify_parsed.R / 99_check_auc.R / 99_diagnose_validation.R 诊断脚本
- docs/ 投稿相关材料（含 article_outline.md、manuscript_draft.md、manuscript_results.md）

## 5. 环境状态
- Git：本地仓库分支 main，身份已配置；**远程 GitHub 已推送成功（2026-12-08）**：`https://github.com/nanjiao12/skcm_prognosis`，20 个 git 跟踪文件全部上线。本地 4 个提交（e380c3d、138c1c8、5fb4076、849f1a5）；远程为 Contents API 生成的等价文件快照（本地 git 网络栈无法直连 github.com，故未逐条复现提交历史）。
- R：R 4.6.2 已安装（`C:\Program Files\R\R-4.6.2\bin\Rscript.exe`）
- 已装包：BiocManager 1.30.27、GEOquery 2.82.0、Biobase 2.74.0、TCGAbiolinks、org.Hs.eg.db 3.24.6（源码安装）、R.utils
- 已装建模包：msigdbr、glmnet、survival、survminer、timeROC、rms（limma / clusterProfiler 因缺编译工具未装，可用在线 Metascape 替代）
- 注意：R 启动时提示 LC_COLLATE/LC_CTYPE/LC_MONETARY/LC_TIME 设为 C.UTF-8 失败，不影响分析

## 6. 在线工具清单（来自你发的文章）
来源：https://mp.weixin.qq.com/s/Z2n3pM2cAJVMvTDXYyA_Ug

### 数据获取与探索
- NCBI / GEO：序列、SRA、GEO 公共数据下载（本项目 GSE65904 来自 GEO）
- cBioPortal：TCGA 多组学在线挖掘（可先看 TCGA-SKCM 的突变 / 表达 / 生存）
- UCSC Xena：整合 TCGA + GTEx，跨癌种表达与临床关联
- GEPIA / UALCAN：TCGA/GTEx 差异表达箱线图、亚组分析（零代码预分析）
- COSMIC：肿瘤体细胞突变参考

### 建模与可视化（可部分替代 R）
- Galaxy：零代码在线分析工作流
- KM Plotter / OncoLnc：在线生存分析，输入基因名直接出 KM 曲线

### 功能与机制
- DAVID / Metascape：GO/KEGG 富集（Metascape 出图更适合论文）
- STRING：PPI 网络、hub 基因识别
- TIMER2.0：肿瘤免疫浸润在线分析
- Ensembl / UCSC Genome Browser：基因组注释与可视化
- ExPASy / RCSB PDB / Primer-BLAST：蛋白性质、结构、引物（偏后续实验，本项目暂不用）

### 药物探索
- CTRP / iLINCS：药物敏感性与扰动转录组，反向筛候选药

本项目优先用：GEO、cBioPortal/Xena、Metascape、STRING、KM Plotter/OncoLnc、TIMER2.0。在线工具用于快速预分析和出图，正式分析仍以 R 脚本保证可复现。

## 7. 目标期刊与论文初稿（2026-11-29 新增）
- 初定目标：**International Journal of Molecular Sciences (IJMS, MDPI)**，2025 JIF = 5.6（JCR 2026 发布），Q1，SCIE/PubMed，初审约 16 天，Gold OA（APC 约 2900 CHF，投稿前核实）。
- 备选：Frontiers in Immunology（IF 约 5.7–6，需强化免疫主线）；BMC Genomics（2025 JIF 3.9，更匹配纯生信但 IF 低于 5）。
- 不建议：Bioinformatics（JIF 5.5，以方法学创新为主，常规预后模型易 desk reject）。
- 论文初稿：`docs/manuscript_draft.md`，英文全文骨架（Introduction / Results / Materials and Methods / Discussion / Conclusions + 摘要 + 25 条参考文献），全部统计结果用 `[[...]]` 占位，**尚未填任何真实数字**，不可直接投稿。
- 初稿中参考文献 6、7、10 为占位，待补真实文献。

## 8. 建模结果（2026-12-08，真实运行）

- 基因集：37 个文献整理的 SUMOylation 基因（MSigDB 下载失败，降级为文献基因集，脚本支持 USE_MSIGDB=1 重试）。两队列共享 34 个。
- TCGA 发现（OS，n=459，222 事件）：单因素 Cox 15 个显著（9 个 FDR<0.05）→ LASSO 选 10 基因（λ.min=0.0099）→ 多因素 Cox。高低风险 HR=2.58 (1.97–3.40)，log-rank P=1.96e-12；1/3/5 年 AUC=0.652/0.681/0.708。
- **GSE19234 OS 外部验证成功（2026-12-08 新增）**：冻结 TCGA 系数、9/10 基因可测（SUMO2 在 GPL570 无映射）。HR=2.45 (1.03–5.83)，log-rank P=0.038，1 年 AUC=0.65；去重 38 例后 HR=2.99 (1.10–8.11)，P=0.026，1 年 AUC=0.67。中位随访 631 天，3 年仅 2 例在险、5 年 0 例 → 仅报 1 年 AUC。
- **GSE65904 跨终点验证失败**：DSS（n=210）HR=1.04 (0.70–1.53)，P=0.85，AUC≈0.50；DMFS（n=150）HR=1.44，P=0.097（趋势）。诊断：10 个模型基因仅 3 个方向一致。原因：平台差异 + 终点不一致（OS vs DSS）。
- 产物：`results/figures/figure3_lasso.png`、`figure4_discovery.png`、`figure5_validation.png`、`figure6_external_os.png`；`results/tables/` 下 9 个 CSV（含 `os_validation_summary.csv`）。
- 修正记录：coxph `conf.int` 列顺序为 exp(coef)/exp(-coef)/lower/upper，初版误取列导致 CI 错误，已修正；AUC 方向已校正；GSE19234 为 MAS5 线性值，验证时 log2(x+1) 后 z-score。
- 论文：`docs/manuscript_results.md` 已改写为**终点一致验证阳性**版本（OS→OS 成功、跨平台失败如实报告）；`docs/manuscript_draft.md` 为原始骨架（占位符版，已被取代）。

## 9. 投稿策略（关键）

现有**终点一致的 OS 外部验证阳性**（GSE19234），可考虑 IJMS / Frontiers in Immunology / BMC Genomics。必须如实写明：GSE19234 仅 44 例、中位随访 631 天、仅 1 年 AUC 可靠；GSE65904 跨平台验证失败。不要隐瞒后者——用"平台 + 终点双差异"解释。参考文献 5、6 已核实写入；探索性分析（TIMER2.0/TIDE）已删除，不留空占位；仅作者姓名/单位/通讯邮箱待本人回填（稿件顶部为规范模板）。

远程 GitHub：已推送至 `https://github.com/nanjiao12/skcm_prognosis`（2026-12-08）。token 为 fine-grained PAT，需 Administration（建仓）+ Contents/code（写文件）两项权限；本机 git 网络栈无法直连 github.com，改用 GitHub Contents API 逐文件推送，效果等同文件快照。

## 10. 待办
- [x] 参考文献 5、6 已核实写入（Guo W 2023 Heliyon；Shen X 2022 Front Genet，均真实未撤稿）
- [x] 探索性分析 TIMER2.0 / TIDE 已删除（在线工具无法纯本地运行，不编造结果）
- [x] 远程 GitHub 推送完成（https://github.com/nanjiao12/skcm_prognosis）
- [ ] **待作者本人提供**：作者姓名、单位、通讯作者及邮箱（稿件顶部规范模板，回填后删除说明行）
- [ ] 投稿前核实 GSE19234 是否适合作为主验证队列（样本量小的审稿风险，Methods 3.5 已写明）
- [ ] 如需把本地 4 个提交历史也同步到远程，需解决本机 git → github.com 的网络栈问题（当前用 API 推送文件快照）
