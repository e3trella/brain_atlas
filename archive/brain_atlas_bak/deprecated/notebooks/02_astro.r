library(anndataR)
library(Seurat)

# load data ----
h5ad_path <- file.path("data/processed/Atlas_20260302/mdata_astro_rna.h5ad")
adata <- read_h5ad(h5ad_path)
sce <- adata$as_SingleCellExperiment()

# SCE → Seurat
seuobj <- as.Seurat(
    sce,
    counts = "counts",      # 对应 counts layer
    data = "lognorm"        # 对应 lognorm layer（会放进 data slot）
)

# 检查
seuobj
DefaultAssay(seuobj)

seuobj <- RenameAssays(seuobj, originalexp = "RNA")

seuobj$RL_1 <- ifelse(seuobj$RL_2 == "Cerebrum", "Cerebrum", "Non_Cer")
# 使用 z_c 降维构建邻接图
seuobj <- FindNeighbors(seuobj, reduction = "z_c", dims = 1:32)

# 聚类
# seuobj <- FindClusters(seuobj, resolution = 1.2)

# 从 z_c 计算 UMAP
seuobj <- RunUMAP(seuobj, reduction = "z_c", dims = 1:32)

# 绘制 UMAP 图，标签显示在图上
cols <- randomcoloR::distinctColorPalette(length(unique(seuobj$leiden_z_c_T)))
DimPlot(seuobj, 
  reduction = "umap", 
  group.by = "leiden_z_c_T",
  label = TRUE, 
  label.size = 5,
  cols = cols)

# Annotation ----
## 可视化一些marker ----
marker_genes = c(
    # 稳态标志
    "SLC1A2",    # 覆盖C1/2/3/7/8/13/27，稳态最广谱
    "GLUL",      # C7/27特异，perisynaptic标志
    "GRM3",      # C3/7/13/27，homeostatic亚型区分
    "SPARCL1",   # 稳态参考基因

    # 纤维型/反应性区分
    "GFAP",      # C0/15/20/22，反应性与纤维型共享
    "TNC",       # C0/4/6/12/15，ECM/纤维型
    "CD44",      # C0/12/15/20/22，反应性标志
    "VCAN",      # C0/15/22，纤维型ECM

    # 反应性（A1/炎症型）
    "CHI3L1",    # C17/20高度特异，YKL-40
    "SERPINA3",  # C17/20/26
    "OSMR",      # C17/20，IL-6受体
    "VIM",       # C17/18/26

    # 热休克/UPR
    "HSPA1A",    # C22/26核心
    "CRYAB",     # C15/22/26
    "HSPA5",     # C26唯一，ER stress金标准
    "NLRP1",     # C26，炎症小体

    # MT/铁应激
    "MT3",       # C18/21特异
    "FTH1",      # C17/18/21/26，铁应激广谱

    # APOE/脂质型
    "APOE",      # C4/21/25
    "CLU",       # C21/22/25/27

    # NR4A应激保护
    "NR4A3",     # C24高度特异（AUC=0.915）

    # Bergmann glia (C19)
    "GRIA1",     # C19唯一
    "GRID2",     # C19特异（AUC=1.0）

    # 线粒体高代谢 (C27)
    "MT-ATP6",   # C22/26/27，C27高代谢标志

    # C23
    "KCNIP4",    # C23唯一（AUC=0.731）

    # C9
    "XIST"      # C9唯一，性别标志
)

DotPlot(
  seuobj, 
  cols = c("#ffff","#a52a34"),
  features = unique(marker_genes), 
  group.by = "leiden_z_c_T",
  cluster.idents = F,
  scale = T,
  scale.by = 'size',
  col.min=0) +
  RotatedAxis()

EnhancedDotPlot(
  seuobj = seuobj,
  features = marker_genes,
  group_by = "leiden_z_c_T",
  cluster_genes = TRUE,
  cluster_cells = TRUE,
  scale = TRUE,
  col_low = "#1b64a0",
  col_mid = "#ffff",
  col_high = "#a52a34"
) +
  RotatedAxis()
## 注释细胞类型 ----
annotation_map <- read.csv("parameters/astro_mapper.csv")[,1:3]
# 确保 leiden_z_c_T 为字符型以便匹配
annotation_map$leiden_z_c_T <- as.character(annotation_map$leiden_z_c_T)

# 创建命名向量用于映射
cell_type_map <- setNames(annotation_map$CELL_L1, annotation_map$leiden_z_c_T)
cell_type_map <- cell_type_map[as.character(seuobj$leiden_z_c_T)]
names(cell_type_map) <- colnames(seuobj)
# 添加细胞类型注释到 Seurat 对象
seuobj$CELL_L1 <- cell_type_map

# 检查注释结果
table(seuobj$CELL_L1, useNA = "ifany")

# 6个好看的颜色
cell_colors <- c(
  "Homeostatic" = "#4DBBD5",           # 青蓝色
  "Reactive" = "#E64B35",              # 珊瑚红
  "Bergmann" = "#F39B7F",              # 青绿色
  "Female" = "#3C5488",                # 深蓝色
  "Homeostatic-Non-Cer" = "#91D1C2",   # 珊瑚橙
  "unknown" = "#6B5B95"                # 浅青色
)

# 使用自定义颜色绘图
DimPlot(seuobj, 
  reduction = "umap", 
  group.by = "CELL_L1",
  label = FALSE, 
  cols = cell_colors)
## 注释TNC/WIF1/LMO2 ----
VlnPlot(
  seuobj,
  features = c("TNC", "WIF1","LMO2"),
  ncol = 1,
  pt.size = .0,
  group.by = 'leiden_z_c_T'
)

annotation_map <- read.csv("parameters/astro_mapper.csv")[,1:3]
annotation_map$leiden_z_c_T <- as.character(annotation_map$leiden_z_c_T)

# 创建命名向量用于映射
cell_type_map <- setNames(annotation_map$R_GW, annotation_map$leiden_z_c_T)
cell_type_map <- cell_type_map[as.character(seuobj$leiden_z_c_T)]
names(cell_type_map) <- colnames(seuobj)
# 添加细胞类型注释到 Seurat 对象
seuobj$R_GW <- cell_type_map

# 检查注释结果
table(seuobj$R_GW, useNA = "ifany")

## 可视化 R_GW 注释 ----
DimPlot(seuobj,group.by = 'R_GW')
DimPlot(seuobj,group.by = 'leiden_z_c_T',split.by = 'R_GW',cols = cols)
## 按照Cerebrum/Non-Cer分开可视化 Reactive/Homeostatic ----
seurat_list <- SplitObject(seuobj, split.by = "RL_1")

FeaturePlot(
  seurat_list$Cerebrum,
  features = c("Reactive1", "Homeostatic2"),
  reduction = "umap",
  cols = c("gray95", "#911d1c"),
  pt.size = 0.5,
  min.cutoff = "q10",
  max.cutoff = "q90"
)+patchwork::plot_annotation("Cerebrum")

VlnPlot(
  seurat_list$Non_Cer,
  features = c("Reactive1", "Homeostatic2"),
  group.by = 'leiden_z_c_T',
  pt.size = .0,
  ncol = 1
)+patchwork::plot_annotation("Non_Cer")
## 按照WM,GM分开可视化 Reactive/Homeostatic ----
seurat_list <- SplitObject(seuobj, split.by = "R_GW")

FeaturePlot(
  seurat_list$G_WIF1,
  features = c("Reactive1", "Homeostatic2"),
  reduction = "umap",
  cols = c("gray95", "#440154"),
  pt.size = 0.5,
  min.cutoff = "q10",
  max.cutoff = "q90"
)+patchwork::plot_annotation("G_WIF1")

# Gene Module Scoring ----
reactive <- c('GFAP', 'TNC', 'CD44', 'CHI3L1', 'VCAN', 'HSPB1', 'CRYAB', 
              'HSPA1A', 'FKBP5', 'IL6ST', 'ID1', 'ID3', 'FOS', 'JUN', 
              'TIMP3', 'SERPINI2',
              'LCN2','CXCL10','C3','STAT3','VIM','NES')
homeo <- c('SLC1A2', 'SLC1A3', 'GLUL', 'SLC6A11', 'KCNJ10', 'AQP4', 
           'SLC4A4', 'ATP1A2', 'SPARCL1', 'MEGF10', 'GPC6', 'ALDH1L1', 
           'FGFR3', 'GJB6', 'HEPACAM', 'ALDOC', 'NRXN1',
          'SLC1A2','EAAT2','S100B','SOX9','GJA1','PRODH','PHGDH')

# 筛选不在seuobj中的基因
genes_in_data <- rownames(seuobj)
reactive_filtered <- intersect(reactive, genes_in_data)
## 打印不在数据中的基因
setdiff(reactive, genes_in_data)
homeo_filtered <- intersect(homeo, genes_in_data)
## 打印不在数据中的基因
setdiff(homeo, genes_in_data)
## addModuleScore 计算得分
seuobj <- AddModuleScore(
  seuobj,
  features = list(reactive_filtered, homeo_filtered),
  name = c("Reactive", "Homeostatic")
)
## FeaturePlot 可视化
# 更美观的可视化
FeaturePlot(
  seuobj,
  features = c("Reactive1", "Homeostatic2"),
  reduction = "umap",
  cols = c("gray95", "#911d1c"),
  pt.size = 0.5,
  min.cutoff = "q10",  # 去除底部10%的值
  max.cutoff = "q90"   # 去除顶部10%的值
)+patchwork::plot_annotation("All Regions")

VlnPlot(
  seuobj,
  features = c("Reactive1", "Homeostatic2"),
  group.by = 'leiden_z_c_T',
  pt.size = .0,
  ncol = 1
)+patchwork::plot_annotation("Non_Cer")
# # 定义功能基因模块

# functional_modules <- list(
#   "Astrocyte_身份与稳态保留" = c("ABCC9", "ALDH1L1", "MAOB", "SLC44A3"),
#   "反应性_astrocyte_分泌型应答" = c("CHI3L1", "OSMR", "OSMR-AS1", "IGFBP7", "FSTL1", "C1RL", "CTSD", "NDRG1", "PLSCR1", "TPST1", "PAMR1", "TGFBR3"),
#   "免疫与信号转导重编程" = c("TRAF3", "MAPK11", "KREMEN1", "ITPKC", "PTPN9", "PTPRF", "PTPRJ", "RASGEF1B", "ADCY9", "AKAP10", "PIP4K2A", "CMIP", "SH3RF3", "SHISA5", "TBL1X"),
#   "脂质代谢与能量重编程" = c("CPT1A", "ELOVL5", "HSD17B7", "LDLR", "PNPLA7", "GPT2", "PDXK", "PAQR8"),
#   "线粒体与氧化应激" = c("MT-CO1", "MT-CO2", "MT-CO3", "MT-CYB", "MT-ND1", "MT-ND4", "FOXO1", "NXN", "PIR", "EEF2K", "TMBIM1"),
#   "金属离子与膜稳态" = c("SLC39A12", "SLC39A14", "FLOT2", "EPN2", "PACS1"),
#   "细胞骨架_黏附与突起重塑" = c("ABLIM1", "ACTN1", "ARHGAP35", "ARHGEF3", "BICD1", "COBL", "CTNND1", "EPB41", "MAPRE2", "MRTFB", "PLEKHA7", "RHPN2", "SEPTIN11", "SORBS3", "SPECC1", "TRAK1", "UBAP2", "ZFYVE28"),
#   "转录_RNA调控与细胞状态维持" = c("AFF1", "ANKRD12", "BACH2", "CDKL5", "DIP2C", "ERI3", "MNAT1", "MSI2", "NACC2", "NEK6", "SAMD4B", "SOX2", "YTHDF1", "ZCCHC24", "ZNF721"),
#   "糖基化_分泌加工与细胞外基质重塑" = c("FAM20C", "GALNT16", "MAN2A1", "IGFBP7", "FSTL1", "CTSD", "TPST1"),
#   "神经元样_突触相关程序" = c("CLSTN1", "CNTNAP3B", "DAB1", "DOCK3", "DPP10", "KCND3", "LINGO1", "PPFIA2", "PPP3R1", "TENM4"),
#   "lncRNA_低注释基因" = c("AC108519.1", "AL160272.1", "AL512662.2", "ARL17B", "FAM66D", "FAM85B", "LINC00472", "LINC00598", "LINC00894", "MROH7", "NUTM2B-AS1", "PTCHD1-AS", "TMEM220-AS1", "XIST")
# )

# # 过滤只保留存在于数据中的基因
# genes_in_data <- rownames(seuobj)
# functional_modules_filtered <- lapply(functional_modules, function(genes) {
#   intersect(genes, genes_in_data)
# })

# # 查看每个模块有多少基因在数据中
# sapply(functional_modules_filtered, length)

# # 一次性添加所有模块得分
# seuobj <- AddModuleScore(
#   seuobj,
#   features = functional_modules_filtered,
#   name = "Module"
# )

# # 得分会存储为 Module1, Module2, ... Module11
# # 重命名列
# module_names <- names(functional_modules_filtered)
# for (i in seq_along(module_names)) {
#   old_name <- paste0("Module", i)
#   new_name <- gsub("[/_]", ".", module_names[i])
#   if (old_name %in% colnames(seuobj@meta.data)) {
#     colnames(seuobj@meta.data)[colnames(seuobj@meta.data) == old_name] <- new_name
#   }
# }
# # 可视化某个模块得分
# FeaturePlot(seuobj, features = "反应性.astrocyte.分泌型应答1", reduction = "umap")

# # 或使用 VlnPlot 查看不同聚类的得分分布
# VlnPlot(seuobj, features = c("反应性.astrocyte.分泌型应答1", "免疫与信号转导重编程1"), group.by = "seurat_clusters")


# # 获取所有模块得分的列名
# module_scores <- grep("^Astrocyte|^反应性|^免疫|^脂质|^线粒体|^金属|^细胞骨架|^转录|^糖基化|^神经元样|^lncRNA", 
#                       colnames(seuobj@meta.data), value = TRUE)

# DotPlot(seuobj, 
#         features = module_scores, 
#         group.by = "leiden_z_c_T") + 
#   RotatedAxis() +
#   theme(axis.text.x = element_text(size = 8))

# # 方法1：使用 scale 和排序
# DotPlot(seuobj, 
#         features = module_scores, 
#         group.by = "leiden_z_c_T",
#         cluster.idents = TRUE,
#         scale = TRUE) + 
#   RotatedAxis() +
#   theme(axis.text.x = element_text(size = 8))


# library(yaml)

# # 读取 YAML 文件
# astro_genes <- yaml::read_yaml("parameters/astro_genes.yaml")

# # 转换为列表格式
# astro_modules <- astro_genes

# # 过滤只保留存在于数据中的基因
# genes_in_data <- rownames(seuobj)
# astro_modules_filtered <- lapply(astro_modules, function(genes) {
#   intersect(genes, genes_in_data)
# })

# # 查看每个模块有多少基因在数据中
# sapply(astro_modules_filtered, length)

# # 计算基因集得分
# seuobj <- AddModuleScore(
#   seuobj,
#   features = astro_modules_filtered,
#   name = "Astro"
# )

# # 重命名得分列
# astro_names <- names(astro_modules_filtered)
# for (i in seq_along(astro_names)) {
#   old_name <- paste0("Astro", i)
#   new_name <- astro_names[i]
#   if (old_name %in% colnames(seuobj@meta.data)) {
#     colnames(seuobj@meta.data)[colnames(seuobj@meta.data) == old_name] <- new_name
#   }
# }

# # 查看新增的得分列
# grep("^general$|^homeostasis$|^activities$|^proinflammatory$|^antiinflammatory$|^neurotoxic$|^regeneration$", 
#      colnames(seuobj@meta.data), value = TRUE)

# # DotPlot 可视化
# astro_scores <- c("general", "homeostasis", "activities", "proinflammatory", 
#                   "antiinflammatory", "neurotoxic", "regeneration")

# DotPlot(seuobj, 
#         features = astro_scores, 
#         group.by = "leiden_z_c_T",
#         cluster.idents = TRUE,
#         scale = TRUE) + 
#   RotatedAxis() +
#   theme(axis.text.x = element_text(size = 10))

# Cell proportion ----

cols <- randomcoloR::distinctColorPalette(length(unique(seuobj$leiden_z_c_T)))
seuobj@meta.data |>
  dplyr::count(DISEASE_NEW, leiden_z_c_T) |>
  dplyr::group_by(DISEASE_NEW) |>
  dplyr::mutate(fraction = n / sum(n)) |>
  ggplot(aes(x = DISEASE_NEW, y = fraction, fill = leiden_z_c_T)) +
  geom_col() +
  labs(x = "DISEASE_NEW", y = "Fraction", fill = "leiden_z_c_T") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

