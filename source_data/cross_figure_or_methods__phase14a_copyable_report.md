【PHASE 14A 可复制汇报】

1. 是否成功重建新思路：
Completed. 已把当前 HS NIRG 项目从“多组学候选基因文章”重构为 **NIRG-CTB: Neurogenic Inflammation Context Transferability Benchmark**。本阶段没有新增正式分析，没有重画最终图，没有写投稿稿，也没有新增生物结论。

2. 新文章身份：
新身份是 computational benchmark/resource paper，而不是临床诊断 biomarker paper，也不是因果机制 paper。核心价值从“找几个候选基因”改为“评估一个预定义 NIRG axis 在疾病、细胞、空间、扰动和遗传转录层面的可迁移性、特异性和失败模式”。

3. 推荐题目：
NIRG-CTB: a context-transferability benchmark for neurogenic inflammation programs in hidradenitis suppurativa

4. central hypothesis：
预定义 NIRG axis 在 HS 中可能呈现部分但可量化的跨 context transfer，从 bulk tissue signal 转移到候选 single-cell cell populations 和 spatial niches；同时，AD/psoriasis disease controls、random/expression-matched/inflammation-matched controls 和 failure-mode atlas 能暴露哪些信号只是泛炎症、平台依赖或低检测伪象。这个假设是 benchmark hypothesis，不是因果机制假设。

5. NIRG-CTB 七个核心指标：
metric | full name | purpose
--- | --- | ---
DSS | Disease Specificity Score | 比较 HS vs AD vs psoriasis，判断 NIRG signal 是否具有 HS-enriched disease specificity。
ASS | Axis Specificity Score | 比较 NIRG axis 与 random / size-matched / expression-matched / inflammation-matched controls。
CTS | Cell-context Transfer Score | 判断 bulk-level NIRG signal 是否转移到 scRNA candidate cell populations。
STS | Spatial Transfer Score | 判断 candidate cell/gene/module 是否转移到 spatial region/AOI/spot。
PCS | Perturbation Concordance Score | 判断 virtual KO DRGs 是否与 bulk/spatial/pathway modules 收敛。
GASS | Genetic Association Support Score | 汇总 TWAS/scPagwas/GWAS 的 association-level support。
FMS | Failure Mode Score | 记录低检测、泛炎症、平台依赖、阈值不稳、组织来源不一致等失败模式。

6. 旧 Figure 1-9 如何映射到新 Figure 1-9：
| old | new | reuse | recompute |
| --- | --- | --- | --- |
| F1 scRNA atlas | F4 bulk-to-cell CTS plus F1 resource map | scRNA annotation/activity source data | CTS and patient/sample-aware confidence |
| F2 bulk candidates | F2 ASS and F3 DSS | candidate pool and frozen NIRG set | negative controls and disease controls |
| F3 ML | F5 stability/calibration-risk benchmark | Phase7Q source data | mostly reinterpretation; optional recalibration |
| F4 ANN/axis audit | F2 axis specificity benchmark | axis-ablation concepts | ASS with control families |
| F5 TWAS/immune/pathway | F6 GASS/gene-context benchmark | association tables and pathway context | GASS scoring and causality boundary |
| F6 drug/database | F6 gene-context importance | database/source support only | regulatory/neighborhood scoring |
| F7 CellChat/Reactome | F7 niche transfer benchmark | interaction/pathway outputs | pathway/niche transfer score |
| F8 scTenifoldKnk | F8 PCS | virtual perturbation outputs | PCS with random DRG controls |
| F9 spatial | F9 STS | formal spatial deconvolution outputs | STS and permutation/region controls |

7. 哪些结果可以复用：
可复用 frozen NIRG core/extended gene sets、bulk candidate feature pool、scRNA annotation/NIRG activity、Phase7Q ML ablation and negative-control source data、TWAS/GWAS association layer、CellChat/Reactome niche outputs、scTenifoldKnk virtual perturbation outputs、formal spatial deconvolution outputs、finalHD Figure1-9 assets、CBC finalHD legends、Phase13B HS/AD/psoriasis data-candidate inventory。

8. 哪些必须重算：
必须重算或新增评分：DSS、ASS、CTS、STS、PCS、GASS rescoring 和 FMS failure-mode atlas。最先做 DSS + ASS，因为它们决定文章是否真的从普通 HS 候选基因文章升级为 context-transferability benchmark。

9. 是否具备 Q2 stretch potential：
CONDITIONAL YES. 如果 Phase14B 能把 HS vs AD vs psoriasis disease-specificity benchmark 和 NIRG axis negative-control benchmark 做扎实，并且所有 source data / formulas / failure modes 可复现，这篇可以作为 Q2 stretch 尝试。但如果 DSS/ASS 失败或数据矩阵不够，仍应退回 Q3 computational route。

10. 最大风险 Top 5：
risk | severity | mitigation
--- | --- | ---
NIRG-CTB 被审稿人认为只是 HS 数据库文章换名 | HIGH | 冻结 DSS/ASS/CTS/STS/PCS/GASS/FMS 公式，提供 source data 和代码，使其成为可执行 benchmark。
没有湿实验验证 | HIGH | 全文只写 computational benchmark/resource，不写 validated biomarker、causal gene、therapeutic target。
HS/AD/psoriasis 数据异质性 | HIGH | Phase14B 做 dataset triage、platform-aware 分析、patient/sample-aware 汇总和 FMS 失败标记。
NIRG signal 可能不优于泛炎症 controls | MEDIUM_HIGH | 如实报告；若 inflammation-matched controls 同样强，结论降级为 general inflammatory transfer。
spatial/virtual perturbation 容易被过度解读 | MEDIUM_HIGH | STS/PCS 只写 transfer/concordance；禁止 protein localization、真实 KO/OE、因果机制措辞。

11. 下一步 Phase14B 要做什么：
执行 **Phase14B — Disease specificity benchmark + NIRG axis ablation**。具体是先锁定 Phase13B 中可分析的 HS、AD、psoriasis processed matrices；计算 DSS；构建 random / size-matched / expression-matched / inflammation-matched controls；计算 ASS；同步生成 FMS failure flags；输出 Figure2_CTB 和 Figure3_CTB source data。不要先做新图精修，也不要继续加药物预测。

12. 结论边界：
当前没有产生新的生物学发现。不能声称关键基因、因果基因、临床诊断标志物、真实 KO/OE、药物靶点、药物疗效、蛋白空间定位或真实机制已经成立。当前只能声称：项目已被重构为 NIRG-CTB benchmark/resource 框架；旧结果可作为可复用输入；下一步需要用 DSS/ASS 等指标正式检验 disease specificity 和 axis specificity。

关键输出目录：
<LOCAL_WORKSPACE_ROOT>\HS_neurogenic_inflammation_multiomics_project\52_phase14a_NIRG_CTB_rebuild

关键输出文件：
- 01_input_audit/phase14a_input_audit.md
- 02_concept_rebuild/NIRG_CTB_concept_note.md
- 03_metric_definition/NIRG_CTB_metric_definitions.tsv
- 03_metric_definition/NIRG_CTB_scoring_formula.md
- 04_existing_result_mapping/old_results_to_NIRG_CTB_mapping.tsv
- 05_new_figure_system/Figure1_to_9_NIRG_CTB_blueprint.md
- 05_new_figure_system/figure_rebuild_matrix.tsv
- 06_required_new_analysis/required_new_analysis_plan.tsv
- 06_required_new_analysis/priority_execution_order.md
- 07_manuscript_identity/new_title_options.md
- 07_manuscript_identity/new_abstract_skeleton.md
- 07_manuscript_identity/Q2_positioning_rationale.md
- 07_manuscript_identity/Q2_risk_register.md
- 08_next_phase_instruction/phase14b_execution_instruction.md

本阶段结束。
