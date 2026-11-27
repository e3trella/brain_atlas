library(monocle3)
library(Seurat)
library(SeuratWrappers)  # 可选，这里我们手动转换

# 只取 Homeo & reactive 进行轨迹分析
seurat_list <- SplitObject(seuobj, split.by = "RL_1")

seuobj_subset <- seurat_list$Cerebrum

saveRDS(seuobj_subset, "../claude/astro_NonCer.rds")

# 1. 构建 cell_data_set 对象 ----

# 提取必要矩阵
expression_matrix <- GetAssayData(seuobj_subset, assay = "RNA", layer = "counts")  # V5用layer=
cell_metadata <- seuobj_subset@meta.data
gene_metadata <- data.frame(
  gene_short_name = rownames(expression_matrix),
  row.names = rownames(expression_matrix)
)

# 构建 cds
cds <- new_cell_data_set(
  expression_data = expression_matrix,
  cell_metadata = cell_metadata,
  gene_metadata = gene_metadata
)

# 2. 导入 z_c 降维结果 ----
# 导入 z_c embeddings（32维）
reducedDim(cds, "PCA") <- Embeddings(seuobj_subset, reduction = "z_c")
# monocle3 的 learn_graph 默认用名为 "PCA" 的降维
# 也可以命名为其他，但后续要对应
# 3. 导入 UMAP 坐标 ----
# 导入 Seurat 的 UMAP 坐标
reducedDim(cds, "UMAP") <- Embeddings(seuobj_subset, reduction = "umap")
# 4. 跳过 monocle3 自带的预处理步骤 ----
# 因为已经有降维结果了，直接跳到 cluster 这步
# 但 monocle3 内部需要 clusters 信息，手动赋值

# 用 Seurat 的 leiden 结果
cds@clusters[["UMAP"]] <- list(
  cluster_result = NULL,
  clusters = setNames(
    factor(seuobj_subset$leiden_z_c_T),
    colnames(cds)
  )
)

# 5. 学习轨迹图 ----
cds <- learn_graph(cds, use_partition = F)  
cds <- learn_graph(
  cds,
  use_partition = FALSE,
  close_loop = FALSE,
  learn_graph_control = list(
    ncenter = 300
  )
)
# use_partition=FALSE 让所有细胞连成一张图
# 如果你的细胞群有明显不连续，可以改为 TRUE

# 6. 可视化轨迹 ----
# 先画图看看
plot_cells(
  cds,
  color_cells_by = "leiden_z_c_T",
  label_groups_by_cluster = FALSE,
  label_leaves = TRUE,
  label_branch_points = TRUE
)

# 手动选 root node（交互式）
cds <- order_cells(cds)  
# 运行后会弹出交互界面，点击你想要的起始节点，然后点 Done

# 7. 可视化 pseudotime ----
plot_cells(
  cds,
  color_cells_by = "pseudotime",
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  graph_label_size = 3
)