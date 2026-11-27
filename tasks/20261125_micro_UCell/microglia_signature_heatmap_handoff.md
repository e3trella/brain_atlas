# Handoff：Brain Atlas microglia 亚群功能 signature 热图

## 1. 任务目标

对 brain atlas microglia 各亚群计算功能基因集的 UCell 分数，按细胞水平汇总到亚群，绘制与 Chu 等 2023 年 Nature Medicine Fig. 2e 同类型的热图。行为基因集，按 Identity_State、Function、Metabolism、Apoptosis 四个类别分块；列为 microglia 亚群；颜色为每个基因集跨亚群的 z-score。

本任务只做描述性汇总。不做 pseudobulk，不做样本层面汇总，不做以细胞为单位的统计检验。

## 2. 运行环境

- 分析在用户 Windows 机器的 WSL 中进行，R 已安装 Seurat v5 等工具。
- R 版本由 rig 管理，R 包用 pak 安装。如缺少 UCell、ComplexHeatmap、GSEABase，用 `pak::pak()` 安装，安装前先告知用户。
- Python 如有需要，用 uv 管理。

## 3. 输入

1. **microglia Seurat v5 对象**。RNA assay 存放 counts，ATAC assay 存放二值化矩阵，临床信息在 metadata 中。路径由用户提供；如未提供，先询问，不要自行猜测。
2. **基因集文件**：`microglia_signatures.gmt`，共 25 个基因集；配套注释表 `microglia_signatures.tsv`。核糖体基因集未写入 GMT，需要在脚本中生成，见第 5 节。
3. 需要用到的 metadata 列：
   - `mg_level3`：亚群注释
   - `DISEASE`：疾病分组
   - `nFeature_RNA`：用于 QC

## 4. 细胞过滤

1. 删除 `mg_level3 == "C11_IRF4_striatum"` 的全部细胞。
2. 删除 `DISEASE` 为 Huntington 的全部细胞。

执行要求：

- 过滤前先打印 `unique(obj$mg_level3)` 和 `unique(obj$DISEASE)`，确认两个目标取值的确切字符串。Huntington 组在 metadata 中可能写作 `Huntington`、`Huntington's disease` 或 `HD`。如果找不到与 Huntington 明确对应的取值，或存在多个可能对应的取值，停止执行并询问用户，不要自行选择。
- 分别报告两步过滤前后的细胞数，以及被删除的细胞数。
- 过滤后对 `mg_level3` 执行 `droplevels()`，使 C11 不再出现在因子水平和热图列中。

过滤后应保留 12 个亚群：

```
C1_Homeo_CX3CR1, C0_Homeo_LowFeature, C9_Homeo_PCDH9, C10_Homeo_GPR183,
C6_Stress_HSP, C3_Inflam_TMEM163, C7_Inflam_IL1B, C2_Lipid_GPNMB,
C4_Ribo_MHC, C12_Prolif_MKI67, C8_BAM_LYVE1, C5_T_NK_CD8
```

如果实际亚群名称与此列表不一致，报告差异并询问用户。

## 5. 基因集准备

1. 用 `GSEABase::getGmt()` 读入 GMT，转为命名列表。基因集名称格式为 `类别__名称`，例如 `Function__Lysosome`。
2. 生成核糖体基因集 `Metabolism__Ribosome_translation`：从对象的 RNA 行名中匹配 `^RP[LS][0-9]`。排除 `RPL*P` 等假基因和 `RPS6KA*` 这类激酶基因，只保留核糖体蛋白基因，并打印最终基因列表供核对。
3. **基因名核对**。对每个基因集，列出不在对象行名中的基因。部分基因名可能因注释版本而不同，例如 `ATP5F1A` 对应旧名 `ATP5A1`，`ATP5F1B` 对应 `ATP5B`，`ATP5MC3` 对应 `ATP5G3`，`CCL3L3`、`CCL4L2`、HLA 基因也可能缺失。缺失基因先尝试按旧名匹配；仍匹配不上的，记录但不替换为其他基因。
4. **低检出基因过滤**。在过滤后的全部 microglia 细胞中，计算每个基因 counts 大于 0 的细胞比例，去除比例低于 1% 的基因。
5. 输出基因覆盖表 `gene_set_coverage.tsv`，列为：基因集名称、原始基因数、对象中存在的基因数、通过检出过滤的基因数、被去除的基因及去除原因。
6. 过滤后基因数少于 5 的基因集保留在分析中，但在覆盖表中标记 `low_coverage = TRUE`，并在热图对应行名后加星号。

## 6. UCell 打分

1. 先查看 `nFeature_RNA` 的中位数，总体报告一次，再按亚群各报告一次。
2. `maxRank` 默认 1500。如果 C0_Homeo_LowFeature 的 `nFeature_RNA` 中位数低于 1500，改为 1000，并在日志中说明。
3. 调用方式：

```r
library(UCell)
obj <- AddModuleScore_UCell(obj, features = sets, assay = "RNA", slot = "counts",
                            maxRank = max_rank, ncores = n_cores, name = "_UCell")
```

Seurat v5 中参数名可能是 `slot` 或 `layer`，以已安装的 UCell 版本为准。细胞数较多时，按 UCell 文档设置 `chunk.size`，注意控制内存。
4. 保存每个细胞的分数：`ucell_cell_scores.rds`，包含 cell barcode、`mg_level3`、`DISEASE`、`nFeature_RNA` 和全部基因集分数。

## 7. 汇总到亚群

1. **按细胞水平汇总**：对每个亚群、每个基因集，取该亚群全部细胞 UCell 分数的**均值**。不要用中位数，因为小基因集的单细胞分数零值多，中位数在多个亚群中可能都为 0。
2. 不做样本层面汇总，不做按样本加权。
3. 保存原始均值矩阵 `cluster_mean_scores.tsv`，行为基因集，列为亚群。
4. 对每个基因集，即矩阵的每一行，跨 12 个亚群做 z-score。z-score 矩阵另存为 `cluster_zscore.tsv`。
5. 同时输出每个亚群的细胞数 `cluster_cell_counts.tsv`。

## 8. 热图

使用 ComplexHeatmap 绘制，版式参照 Fig. 2e：

- **颜色**：蓝白红发散色标，中点为 0，色标范围固定为 -1 到 1，超出部分截断到边界色。图例标题为 `Signature score`。
- **行分块**：按类别分块，顺序为 Identity_State、Function、Metabolism、Apoptosis。块内行顺序沿用 TSV 中的顺序，不做行聚类。每块左侧加类别色条，块右侧标注类别名，配色与原图类似：浅黄、浅蓝、浅棕、浅粉。
- **核糖体行**：`Metabolism__Ribosome_translation` 包含约 100 个基因，远多于其他基因集。将其从 Metabolism 块中移出，放在热图最底部单独成块，块标签写 `Ribosome`。
- **行名**：去掉类别前缀，下划线替换为空格。`low_coverage` 行后加星号。
- **列**：输出两个版本：
  - 版本 A：列按第 4 节列出的顺序排列，不聚类。
  - 版本 B：列做层次聚类，距离为 1 减 Pearson 相关，聚类方法为 complete，计算时排除核糖体行。
- **列名**：旋转 90 度，置于底部。
- **格子**：方形，加白色细边框。
- **导出**：每个版本各导出 PDF 和 600 dpi 的 PNG：`heatmap_signature_A_fixed.pdf/png`，`heatmap_signature_B_clustered.pdf/png`。

## 9. QC

1. 对每个基因集，计算单细胞 UCell 分数与 `nFeature_RNA` 的 Spearman 相关系数，保存为 `qc_score_vs_nfeature.tsv`。相关系数绝对值大于 0.3 的基因集在终端输出中列出，不修改热图。
2. 将每个亚群 `nFeature_RNA` 中位数作为热图顶部的列注释条，便于判断 C0 等低深度亚群中，各行分数偏低是否与深度有关。
3. 检查是否有基因集的分数在全部亚群中都接近 0，即均值小于 0.01。如果有，在日志中报告。

## 10. 输出目录

全部结果写入 `results/microglia_signature_heatmap/`：

```
gene_set_coverage.tsv
ucell_cell_scores.rds
cluster_mean_scores.tsv
cluster_zscore.tsv
cluster_cell_counts.tsv
qc_score_vs_nfeature.tsv
heatmap_signature_A_fixed.pdf / .png
heatmap_signature_B_clustered.pdf / .png
run_log.txt
```

`run_log.txt` 记录以下内容：过滤前后细胞数、实际匹配到的 Huntington 取值、`maxRank` 取值及理由、缺失基因及按旧名匹配的结果、R 和主要包的版本。

分析脚本保存为 `scripts/microglia_signature_heatmap.R`，可从头到尾独立运行。

## 11. 需要停下来询问用户的情况

- 未提供 Seurat 对象路径。
- `DISEASE` 中找不到与 Huntington 明确对应的取值，或存在多个可能对应的取值。
- 过滤后的亚群名称与第 4 节列表不一致。
- 某个基因集过滤后剩余基因数为 0。
- 需要安装新的 R 包，或运行时内存不足。

## 12. 不做的内容

- 不做 pseudobulk，不做样本层面汇总，不剔除细胞数占比高的样本。
- 不做亚群之间的显著性检验。
- 不修改基因集内容。只按第 5 节做旧名匹配和低检出过滤，不添加或替换基因。
