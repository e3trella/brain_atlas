# Astrocyte 探索性分析

本文件夹用于对 brain atlas 中的 astrocyte 做探索性分析。每项具体分析建为一个子任务（`YYYYMMDD_xxxxxx/`），按根目录 `AGENTS.md` 的约定写 `TASK.md` 和 `config.yaml`。开始任何子任务前，先读本文件夹的 `TASK.md` 和相关子任务的 `TASK.md`。

## 分析原则
- 不要关注测序深度方面的影响

## 数据

| 内容 | 路径 | 读取方式 |
|---|---|---|
| SeuratObject | `data/processed/Atlas_20260721/output/wnn/pure_astro/00_pure_astro_wnn_seurat.qs2` | `qs2::qs_read(path, nthreads = ...)` |
| cell meta.data | `data/processed/Atlas_20260721/output/wnn/pure_astro/00_pure_astro_wnn_seurat.cell_meta_20261201.qs2` | `qs2::qs_read(path)` |
| clinical data | `data/metadata/2026-11-11_brain_atlas.xlsx` | `readxl::read_excel(path, sheet = 1)`，只保留 `Enrollment == "Y"` 的行 |

- 三个路径写进各子任务的 `config.yaml`，脚本中不要写死路径。
- cell meta.data 与 clinical data 通过 `batch` 列对应（xlsx 中的列名就是 `batch`；enrolled 的 499 行中 `batch` 唯一）。`batch` 是样本 ID，不是个体 ID，一个人可以有多个样本。
- cell meta.data 只有 cell-level 的列（`batch`、QC、`level1` / `level2` / `level3` 标签、`astro_region` 等），没有疾病、年龄、性别、脑区等 sample-level 变量；这些变量需要从 xlsx 按 `batch` join 进来。
- cell meta.data 文件是最新、经过校正的 meta.data，以它为准，不使用对象自带的 `obj@meta.data`（Mike，2026-12-10）。
- SeuratObject 约 7.5 GB：凡是需要加载对象的脚本都用 `./remote.sh bg` 运行；只需要 meta.data 的分析不加载对象。

### 已知情况（来自 `20261202_pb_de_disease`，2026-12-02 核实）
- cell meta.data：196,658 个细胞，464 个样本，31 列。HD_RNA_NC 与 Alcohol 样本已在 `20261130_annot_excl_HD_Alc` 中排除。
- 对象中 RNA 的 `counts` layer 是 MIDAS 重建的 RNA，不是实测 counts；实测矩阵在 `data/processed/Atlas_20260721/merged_rna.h5ad`。每个细胞都同时有 RNA 和 ATAC，其中 snATAC-only 细胞的 RNA 和 snRNA-only 细胞的 ATAC 是 MIDAS 预测值。分析结果依赖于这一点时（如 DE、marker），先询问 Mike 用哪种数据。
- 早于 `20261202_pb_de_disease` 的子任务使用的是旧对象 `candidate_pure_astro_wnn_seurat.rds`（211,802 个细胞）及 `cell_meta_20261113.rds`，其结果与新数据不能直接对照。

## 工作方式

- 遇到任何不确定的地方，或任何需要做决定的地方，先停下来询问 Mike，不要自作主张。包括但不限于：
  - 纳入或排除哪些样本、数据集、疾病、细胞或标签
  - 阈值、参数、统计方法和模型设计
  - 用 MIDAS 重建的 counts 还是实测 counts
  - 数据中出现与预期不符的情况（细胞数、样本数、列名、`batch` 对不上等）
- 询问时说明需要决定什么、有哪些选项、各自的利弊，并给出建议。
- Mike 做出的决定记录到对应子任务 `TASK.md` 的 Decisions 部分，注明日期并写明是 Mike 的决定。
- 汇报结果时区分已核实的事实与推测。
