# Microglia C2 程序的染色质 priming 分析方案

版本：v3，2026-11-04（v3 修订第 3.1 节 G 的定义，取消降采样，删去敏感性分析、MIRA 阶段、Healthy 年龄梯度与 motif 分析）
工作目录：仓库根目录下的 `tasks/20261031_micro_primed_cells/`。本项目的全部产出，包括脚本、中间对象、结果表、图和日志，都放在该文件夹内，不写入仓库的其他目录。本项目不适用 `AGENTS.md` 中 Repository Layout 一节的约束，其余约束照常适用。下文所有相对路径都相对于该文件夹。
目标：检验疾病样本中尚未进入 C2_Lipid_GPNMB 状态的 microglia，是否已在 C2 程序的调控元件上出现染色质开放而转录未启动的 primed 状态，且程度高于同研究的 Healthy 样本。

产出四部分结果：

1. 结果 A：C2 程序的基因集与调控 peak 集。
2. 结果 B：每个细胞的 primed 指数，以及每个样本的 primed 细胞比例。
3. 结果 C：疾病与 Healthy 的研究内比较及跨研究合并。
4. 结果 D：pTDP-43 梯度检验。

---

## 0. 已确定的前提

以下前提由研究者确定，执行时不再讨论或修改。

1. 图谱整合结果可靠，所有样本按完整的双组学数据处理，包括只测 ATAC 的样本。
2. 输入为 Seurat v5 对象。RNA assay 为 counts，ATAC assay 为二值化矩阵。临床信息在 metadata 中。
3. `batch` 即样本来源 ID，每个 batch 视为独立来源，模型中不设置供体随机效应。
4. 状态注释使用 `mg_level3`。执行时修订（研究者确认）：去掉 T/NK 细胞（C5_T_NK_CD8），其余 12 个状态保留，包括 C8_BAM_LYVE1。
5. 供体数较少的比较照常分析，结果出来后再判断。
6. metadata 按原样使用。ALS_Multi_PNAS_1 的 pTDP-43 分组从样本名中的 TDPneg、TDPmed、TDPhigh 解析，与此前组成分析的做法一致。

## 1. 输入

| 项目 | 内容 |
|---|---|
| Seurat 对象 | `MICROGLIA_OBJ` = `data/processed/Atlas_20260721/output/wnn/pure_imm/candidate_pure_imm_wnn_seurat.rds`，相对于仓库根目录，只读。文件不存在时停下来报告，不要自行搜索替代文件 |
| metadata 列 | batch、DATASET、DISEASE、AGE、Gender、RL_3、SUB_REGION_PRECISE、DATA_MODALITY、mg_level3 |
| 参考基因组 | hg38，BSgenome.Hsapiens.UCSC.hg38；基因注释 EnsDb.Hsapiens.v86 |

状态标签：

| 角色 | 标签 |
|---|---|
| 目标状态 | C2_Lipid_GPNMB |
| 稳态参照 | C1_Homeo_CX3CR1、C0_Homeo_LowFeature |

执行前用 `table(obj$mg_level3)` 核对上述标签。若标签名不同，停下来报告，不要自行匹配。

## 2. 通用设置

### 2.1 软件

R 包：Seurat v5、presto（FindMarkers 的快速 wilcox 实现）、Signac、chromVAR、BSgenome.Hsapiens.UCSC.hg38、EnsDb.Hsapiens.v86、UCell、edgeR、limma、splines、data.table、ggplot2、patchwork。执行前检查是否已安装，版本写入 `results/session_info.txt`。执行者不自行安装任何包。缺少的包停下来报告，给出 pak 安装命令，由研究者安装后再继续，不要更换方法。

### 2.2 对象准备

0. 核对第 1 节的状态标签，按第 0 节第 4 条去掉 C5_T_NK_CD8 细胞。
1. RNA assay 若有多个 counts layer，执行 JoinLayers。
2. 对 RNA 运行 NormalizeData，默认 LogNormalize，scale factor 为 10000。
3. 检查 ATAC assay 是否为设置了 genome 与基因注释的 ChromatinAssay。若不是，用同一矩阵、同一 peak 坐标重建为 ChromatinAssay，genome 设为 hg38，加入 EnsDb.Hsapiens.v86 注释，注释的染色体命名改为 UCSC 格式。
4. 对 ATAC 运行 RegionStats，提供 GC 含量，供 LinkPeaks 与 chromVAR 匹配背景 peak。
5. 每个细胞记录 nCount_RNA、nFeature_RNA、nCount_ATAC。ATAC 为二值矩阵，nCount_ATAC 即开放 peak 数，作为 ATAC 深度。
6. 准备好的对象保存为 `input/mg_prepared.rds`，后续脚本只读这个文件。

### 2.3 随机种子

`set.seed(20261102)`，写入日志。

执行时修订（研究者确认）：不做降采样，所有步骤使用全部细胞。原方案按样本分层降采样（每个样本每个状态最多 200 个细胞），但在本数据中只去掉约 14% 的细胞，平衡样本的作用有限，计算量也可以承受。大样本或大研究主导结果的问题，改由跨研究一致性约束处理。

---

## 3. 结果 A：定义 C2 程序

目的：确定 C2 状态激活时使用的基因与调控元件。后续在非 C2 细胞中评估的，就是这一组元件。

### 3.1 C2 基因集 G

目的：G 是 C2 状态的特征基因（marker），用于第 4.2 节在单个细胞上打分，因此要求在单细胞水平上对 C2 有特异性。不使用 pseudobulk 差异表达。原因是 pseudobulk 回答的是样本层面总表达量的差异，偏向 FTL、FTH1、B2M 这类在多个状态中都高表达的基因，且只以 C1 为对照时无法排除在其他激活状态中同样升高的基因。

G 只包含 C2 中上调的基因。

1. 在全部细胞上运行 FindMarkers：assay 为 RNA，使用 LogNormalize 后的 data 层，test.use 为 wilcox，ident.1 为 C2_Lipid_GPNMB，ident.2 为其余 11 个状态合并（即全部非 C2 细胞，含 C8_BAM_LYVE1）。
2. 入选条件：
   - avg_log2FC 大于 1，校正 P 小于 0.05；
   - C2 细胞中的检出比例（pct.1）不少于 25%；
   - pct.1 − pct.2 不少于 0.1；
   - 排除线粒体基因（MT-）与核糖体蛋白基因（RPL、RPS）。
3. 按 avg_log2FC 排序取前 100 个。不足 10 个时停下来报告。
4. 单细胞检验把细胞当作独立重复，P 值偏小，因此这里的 P 只用于筛选，不作为统计推断报告。
5. 输出：
   - `results/A_program/G_genes.csv`：基因、avg_log2FC、校正 P、pct.1、pct.2；
   - `results/A_program/G_findmarkers_all.csv`：FindMarkers 的完整结果，供检查阈值。

执行记录：
- v2 曾使用配对 pseudobulk（C2 vs C1，limma voom）定义 G，得到 80 个基因，其中多为高丰度、低特异性基因。经研究者确认改为本节的定义，原结果不再使用。
- 2026-11-04 曾尝试同时定义下调基因 G_down（对称条件）。结果为 0 个：稳态基因在 C2 中只是轻度下降（CX3CR1 log2FC −0.97，P2RY12 −0.59，检出比例不低于对照），下调最强的基因是其他小状态的 marker（IL1B、MKI67 等）。经研究者确认不使用 G_down。
- 同次运行得到 G 共 20 个基因，少于原定的 50 个。经研究者确认直接使用这 20 个基因，停止条件改为不足 10 个。

### 3.2 C2 调控 peak 集 P

1. **peak 与基因的连接。** 在全部细胞上运行 LinkPeaks，genes.use 为 G，使用默认参数：500 kb 距离，|score| 大于 0.05，P 小于 0.05。LinkPeaks 的 P 为 `pnorm(-|z|)`，正、负两个方向的连接都会保留。两个方向的连接都输出，先查看结果，再决定后续是否只用正连接（2026-11-04 起逐步执行，后续步骤待 LinkPeaks 结果出来后再定）。
2. **差异可及性。** 在全部细胞上比较 C2 与 C1_Homeo_CX3CR1：FindMarkers，assay 为 ATAC，test.use 为 LR，latent.vars 为 nCount_ATAC，min.pct 为 0.02。保留 avg_log2FC 大于 0 且校正 P 小于 0.05 的 peak。
3. **P 取两者的交集。** 用差异可及性筛选，可以排除在所有 microglia 中都恒定开放的启动子，只保留需要开放的元件。
4. 按距最近 TSS 是否在 2 kb 以内，把 P 分为启动子 peak 与远端 peak，分别记录。
5. 若 P 少于 50 个，先把差异可及性的阈值放宽到校正 P 小于 0.1。仍不足时停下来报告。
6. 输出 `results/A_program/P_peaks.csv`：peak、连接基因、link score、DA 的 log2FC 与校正 P、启动子或远端。

### 3.3 阳性对照

在全部细胞上，C2 细胞的染色质分数与表达分数都应显著高于 C1 细胞。计算方法见第 4 节。若不成立，停下来报告，说明程序定义失败。

---

## 4. 结果 B：每个细胞的 primed 指数

### 4.1 染色质分数 A

目的：度量每个细胞在 P 上的开放程度，并校正细胞的总体可及性与 peak 的 GC 偏好，使不同深度的细胞可以比较。

1. 用全部 microglia 的二值 ATAC 矩阵构建 SummarizedExperiment，addGCBias 使用 hg38。
2. getBackgroundPeaks 使用默认参数。
3. 注释矩阵包含：P，以及 20 个阴性对照 peak 集。阴性对照 peak 集的大小与 P 相同，从全部 peak 中按 GC 含量与平均可及性分层随机抽取，且不与 P 重叠。
4. computeDeviations 输出每个细胞在各 peak 集上的偏差 z 值。A 为 P 的 z 值。
5. 输出 `results/B_scores/chromvar_deviation_z.rds`。

### 4.2 表达分数 R

目的：度量每个细胞对 C2 程序的转录程度。

用 UCell 对 G 打分，使用 RNA counts，maxRank 为 1500。UCell 基于细胞内基因排序，对测序深度差异不敏感。输出 `results/B_scores/ucell_R.csv`。

### 4.3 primed 指数

目的：在扣除表达水平与测序深度的影响后，找出染色质开放程度超出预期的细胞。

1. **参照细胞**：Healthy 样本中的稳态参照细胞，即 C1_Homeo_CX3CR1 与 C0_Homeo_LowFeature。
2. **参照模型**：在参照细胞上拟合
   `A ~ ns(R, df = 3) + log(nCount_ATAC) + log(nFeature_RNA)`
3. **残差**：对全部非 C2 细胞，用参照模型预测 A，残差 e 等于观测 A 减预测值，再除以参照细胞残差的 MAD，得到 primed 指数。
4. **primed 细胞**：primed 指数高于参照细胞残差分布的第 95 百分位，且 R 低于参照细胞 R 的中位数。即染色质开放超出预期，同时程序没有被转录。
5. **另记 C2 样表达细胞**：非 C2 细胞中 R 高于参照细胞第 95 百分位的细胞。它们代表转录已经启动的细胞，与 primed 细胞分开统计。
6. 对 20 个阴性对照 peak 集重复第 2 至第 4 步，得到对照 primed 指数。
7. 输出 `results/B_scores/cell_primed.csv`：细胞、样本、状态、A、R、primed 指数、是否 primed、是否 C2 样表达，以及第 4.4 节的 RNA 距离分层。

### 4.4 按 RNA 空间中到 C2 的距离分层

目的：区分两种解释。一种是正在向 C2 转变的过渡细胞，染色质先于表达开放。另一种是转录上仍处于稳态、却携带开放 C2 位点的细胞，后者对应表观记忆。

1. 在 RNA 上计算 PCA。若对象中已有只基于 RNA 的降维，直接使用并记录名称；否则用 2000 个高变基因计算 30 个主成分。不使用 WNN 降维，因为它包含 ATAC 信息，会使分层与 A 不独立。
2. 在前 30 个主成分上，为每个细胞找 30 个最近邻，计算邻居中 C2 细胞的比例。
3. 分层：
   - 远离 C2：邻居中没有 C2 细胞；
   - 靠近 C2：邻居中至少有 1 个 C2 细胞。

### 4.5 样本水平汇总

对每个样本，在以下三个细胞层中分别计算细胞数、primed 细胞数、primed 比例、平均 primed 指数、C2 样表达细胞比例：

1. 稳态参照细胞全体，为主分析层；
2. 稳态参照细胞中远离 C2 的部分，为记忆检验层；
3. 全部非 C2 细胞，为补充层。

同时记录样本的 C2 比例、稳态细胞中 ATAC 深度的中位数、RNA nFeature 的中位数。

只纳入该层细胞数不少于 30 的样本。

输出 `results/B_scores/sample_primed.csv`。

---

## 5. 结果 C：疾病与 Healthy 的比较

目的：检验疾病样本的 primed 比例是否高于同研究的 Healthy 样本，以及这种升高是否超出 C2 扩增本身所能解释的部分。

### 5.1 纳入的比较

与 variance partition 方案第 5.2 节相同，病例与对照各不少于 3 个：

| 研究 | 比较 | 脑区类型 |
|---|---|---|
| AD_Multi_CG_1 | AD | 皮层 |
| AD_Multi_SA | AD | 皮层与海马，多脑区 |
| AD_RNA_NC_1 | AD | 皮层，多脑区 |
| ALSFTLD_RNA_CNS | ALS，FTLD | 皮层 |
| ALS_Multi_PNAS_1 | ALS，FTLD，TDP | 皮层；AD 只有 1 例，不报告 |
| ASD_RNA_CNS | ASD | 皮层，多脑区 |
| COVID_RNA_CNS | COVID-19 | 皮层 |
| MDD_RNA_NC | MDD | 皮层 |
| PD_RNA_STM | PD | 皮层 |
| Drug_RNA_NC_1 | Drug | 中脑 |
| PD_Multi_NA_1 | PD | 中脑 |
| PD_RNA_Brain | PD | 中脑 |
| PD_RNA_MN | PD | 中脑 |
| HD_RNA_NC | Huntington | 基底核与皮层，多脑区 |
| PDAD_RNA_NA | AD，PD | 基底核 |

不纳入：Alcohol_RNA_HMG_1，MS 各研究，PTSD_RNA_CNS。这些研究可在描述性图中展示，不做检验。

过滤后若某一比较的病例或对照不足 3 个，记录并跳过。

### 5.2 模型

在每个研究内，对每个细胞层拟合 quasibinomial GLM：

- **M1**：`cbind(n_primed, n_cells - n_primed) ~ disease + age10 + sex + depth_atac + depth_rna`
- **M2**：在 M1 中加入 `logit_C2`，即样本 C2 比例的 logit，pseudocount 为 0.5 个细胞。

其中：
- disease 以 Healthy 为参照；
- age10 为年龄除以 10；
- depth_atac 与 depth_rna 分别为该层细胞 ATAC 深度和 RNA nFeature 中位数的对数；
- 多脑区研究加入 region_sub 作为固定效应；
- sex 只有一个水平时从公式中去掉，并记录。
- Drug_RNA_NC_1 有 10 个样本的 Gender 为字符串 "NA"，其余 34 个为 M、1 个为 F。经研究者确认，该研究保留全部样本，公式中去掉 sex，并记录。

M1 回答疾病样本的 primed 比例是否升高，M2 回答升高是否独立于 C2 扩增。

稳健性检验：对 primed 比例做研究内的 Mann-Whitney 检验。

### 5.3 跨研究合并

把每个比较的 M1 和 M2 的疾病效应 P 值，按效应方向转为有符号的 Z，用 Stouffer 法合并，权重为样本量，与此前组成分析一致。分三个层次合并：

1. 每种疾病内部；
2. 神经退行性疾病，即 AD、PD、FTLD、ALS、HD、TDP；
3. 精神类与物质暴露类，即 ASD、MDD、Drug，以及 COVID-19。

同时报告效应方向为正的比较数与总比较数。

### 5.4 阴性对照校准

对 20 个阴性对照 peak 集，重复 M1 与 Stouffer 合并，得到对照分布。报告真实 P 集的合并 Z 在对照分布中的经验百分位。

### 5.5 输出

1. `results/C_disease/per_study_effects.csv`：研究、比较、细胞层、模型、log OR、SE、P、Mann-Whitney P、样本数。
2. `results/C_disease/combined.csv`：合并层次、细胞层、模型、合并 Z、P、正向比较数与总数、阴性对照百分位。
3. 图：
   - 森林图，纵轴为比较，横轴为 log OR，按细胞层分面，M1 与 M2 并列；
   - 每个研究一张样本点图，横轴为 C2 比例，纵轴为 primed 比例，按疾病着色。

---

## 6. 结果 D：pTDP-43 梯度

目的：这是区分 priming 是否先于 C2 扩增的最直接检验。在 ALS_Multi_PNAS_1 中，C2 比例在 TDPneg 与 TDPmed 中都约为 0.2%，在 TDPhigh 中为 16%。如果 TDPmed 的 primed 比例已高于 TDPneg，就说明染色质 priming 出现在 C2 扩增之前。

1. 按样本名解析 TDPneg、TDPmed、TDPhigh 三组。
2. 主检验：在稳态参照层与远离 C2 层中，比较 TDPmed 与 TDPneg 的 primed 比例，使用 5.2 的 M1 结构，用 pTDP 分组代替 disease，样本数不足以纳入的协变量去掉并记录；同时做 Mann-Whitney 检验。
3. 趋势检验：primed 比例与 pTDP 分组的有序编码 0、1、2 做 Spearman 相关。
4. 输出 `results/D_tests/tdp_gradient.csv`，并作图：横轴为 pTDP 分组，纵轴为 primed 比例与 C2 比例，两者并列。

---

## 7. 目录结构与执行顺序

```
tasks/20261031_micro_primed_cells/
  plan.md
  input/
  scripts/
    00_check_env.R
    01_prepare_object.R
    02_A_define_G.R
    03_A_define_P.R
    04_B_chromvar_scores.R
    05_B_ucell_scores.R
    06_B_primed_index.R
    07_B_rna_distance.R
    08_B_sample_summary.R
    09_C_disease_models.R
    10_C_combine_and_null.R
    11_D_tdp_gradient.R
    15_report.R
  results/
    A_program/  B_scores/  C_disease/  D_tests/  logs/
  figures/
```

每个脚本可单独运行，读取上一步的输出。chromVAR 与 LinkPeaks 耗时较长，先在 1 个研究的子集上调通，再在全部细胞上运行。

运行方式：
- 所有命令从仓库根目录通过 `./remote.sh` 执行。脚本开头定义 `task_dir <- "tasks/20261031_micro_primed_cells"`，所有输入输出路径都由它拼接，只有 `MICROGLIA_OBJ` 例外。
- 长任务用 `./remote.sh bg -T tasks/20261031_micro_primed_cells <name> 'Rscript tasks/20261031_micro_primed_cells/scripts/<script>.R'`，用 `./remote.sh status -T tasks/20261031_micro_primed_cells <name>` 查看进度。脚本输出、启动记录和 pid 文件由 `remote.sh` 写入 `tasks/20261031_micro_primed_cells/logs/<name>.log` 和 `<name>.pid`。
- 每个脚本显式设置线程数，不超过 16 核。

## 8. 停止并报告的情形

1. `MICROGLIA_OBJ` 指向的文件不存在，或 mg_level3 中找不到第 1 节的标签。
2. G 少于 50 个基因，或放宽阈值后 P 仍少于 50 个 peak。
3. 3.3 的阳性对照不成立。
4. 缺少必需的 R 包。
5. 参照模型的残差在任一研究的 Healthy 样本中的中位数偏离 0 超过 0.5 个 MAD。此时记录各研究的偏移值，等研究者决定是否加入研究项。

## 9. 完成检查

执行完毕后逐项核对，结果写入 `results/CHECKS.md`：

1. G 与 P 的规模，启动子 peak 与远端 peak 的比例。
2. 阳性对照：C2 细胞与 C1 细胞的 A、R 差异，以效应量和 P 值表示。
3. 参照模型：参照细胞中残差与 nCount_ATAC、nFeature_RNA 的 Spearman 相关应接近 0；各研究 Healthy 样本的残差中位数。
4. 在 Healthy 样本中，primed 比例与样本 ATAC 深度中位数的 Spearman 相关，用于确认 primed 比例不是深度的反映。
5. 置换检验校准：在 ALSFTLD_RNA_CNS 内随机打乱 disease 标签 200 次，P 小于 0.05 的比例应接近 5%。
6. 阴性对照 peak 集的合并 Z 分布应以 0 为中心。
7. 每个模型的样本数与第 5.1 节的表格是否一致，列出被跳过的比较及原因。

## 10. 最终报告

`results/REPORT.md`，包含：
- 结果 A 至 D 的主表与主图；
- 第 9 节的检查结果。

只陈述结果，不扩展生物学推论。