# 预处理 snRNA-seq 数据，使用新的基因列表（2026-02-21）
source('./code/src/r/utils.r')


rna_h5_files <- list.files(
  "./data/raw/20260221_h5seurat",
  pattern = "rna.h5seurat$",
  recursive = TRUE,
  full.names = TRUE
)

align_rna_features(
  rna_h5seurat_paths = rna_h5_files,
  ref_genes_path = "parameters/fxl_gene.csv",
  workers = 8
)

move_rna_files(
  source_dir = "data/raw/20260221_h5seurat",
  dest_base = "data/processed/Atlas_20260309_fxl_gene/data"
)
