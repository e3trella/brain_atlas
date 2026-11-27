import scanpy as sc
import numpy as np
import pandas as pd
import mudata as md
import anndata as ad
import muon as mu
import os
import matplotlib.pyplot as plt
import sys
from importlib import reload
# import rapids_singlecell as rsc
import matplotlib.font_manager as fm
sys.path.append("./code")
from src.py import plot_utils
from src.py import meta_data_utils
from src.py import fc_tl
from src.py import utils
font_path = '/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'  # 根据实际路径调整
fm.fontManager.addfont(font_path)
plt.rcParams['font.family'] = fm.FontProperties(fname=font_path).get_name()
plt.rcParams['axes.unicode_minus'] = False  # 防止负号乱码
sc.settings.figdir = "results/plots"

# mdata_astro = mdata[mdata.obs['L1_CELL_TYPE_NEW'] == 'Astrocytes']
mdata_astro = md.read_h5mu("data/processed/Atlas_20260302/gene13049_epoch_2000_mdata_astro.h5mu")

# 定义疾病分类映射
disease_category_map = {
    'Healthy': 'Healthy',
    'AD': 'Neurodegeneration',
    'PD': 'Neurodegeneration',
    'ALS': 'Neurodegeneration',
    'FTLD': 'Neurodegeneration',
    'Huntington_disease': 'Neurodegeneration',
    'Schizophrenia': 'Mental',
    'MDD': 'Mental',
    'ASD': 'Mental',
    'PTSD': 'Mental',
    'MS': 'Neuroinflammation',
    'COVID-19': 'Neuroinflammation',
    'COVID-19(Influenza)': 'Neuroinflammation',
    'Alcohol': 'Addiction',
    'Drug': 'Addiction'
}

# 新增疾病分类列
mdata_astro.obs['DISEASE_CATEGORY'] = mdata_astro.obs['DISEASE_NEW'].map(disease_category_map)

sc.pp.neighbors(mdata_astro, use_rep='z_c')
sc.tl.umap(mdata_astro)

sc.tl.leiden(
    mdata_astro,
    resolution=1.2,              # 可调
    key_added="leiden_z_c_T"    # 新的聚类结果列名
)

sc.pl.umap(
    mdata_astro,
    color=['RL_2','DISEASE_NEW'],
    frameon=False,
    legend_loc='right margin',
    legend_fontsize=8,
    legend_fontoutline=2,
    legend_fontweight='bold',
    show=True
)
sc.pl.umap(
    mdata_astro,
    color=['leiden_z_c_T'],
    frameon=False,
    legend_loc='on data',
    legend_fontsize=8,
    legend_fontoutline=2,
    legend_fontweight='bold',
    show=True
)

astro_gene = {
    'general':['GFAP', 'S100B', 'AQP4', 'P2RY12', 'CX3CR1',"ALDH1L1"],
    'Tel':['SLC1A2', 'AQP4', 'ALDH1L1','EMX1','FOXG1'],
    'Non-Tel':['SLC1A3','GFAP','HOX','OTX2'],
    'region':['WIF1','TNC','LMO2'],
}

astro_gene, info = plot_utils.filter_existing_genes(mdata_astro['rna'], astro_gene)

mdata_astro.push_obs(columns=['DISEASE_NEW','RL_2','leiden_z_c_T'],mods=['rna'])
# 移除为0的类别
mdata_astro['rna'].obs["DISEASE_NEW"] = (
    mdata_astro['rna'].obs["DISEASE_NEW"]
    .cat.remove_unused_categories()
)

sc.pl.dotplot(
    mdata_astro['rna'],
    var_names=astro_gene,
    groupby='leiden_z_c_T',
    # standard_scale='var',
    show=True
)

sc.tl.rank_genes_groups(mdata_astro['rna'], groupby='leiden_z_c_T', method='wilcoxon')
df = sc.get.rank_genes_groups_df(
    mdata_astro['rna'],
    group=None   # 所有cluster
)
df_filtered = df[df['pvals_adj'] < 0.1]

mdata_astro.push_obs(columns=['DISEASE_CATEGORY'],mods=['rna'])
sc.tl.rank_genes_groups(
    mdata_astro['rna'], 
    groupby='DISEASE_CATEGORY', 
    method='wilcoxon',
    key_added='rank_genes_disease_category'
)
df = sc.get.rank_genes_groups_df(
    mdata_astro['rna'],
    group=None,   # 所有cluster
    key='rank_genes_disease_category'
)
df_filtered = df[df['pvals_adj'] < 0.1]

plot_utils.plot_umap_highlight(
                            mdata_astro,
                            umap_key="X_umap",
                            celltype_col="RL_2",
                            target_celltypes=[
                                "Cerebrum"
                                ],
                            highlight_colors=['red']
                            )

#----------------------DEG healthy vs every disease----------------------
# 获取所有疾病类型（排除Healthy）
diseases = [d for d in mdata_astro.obs['DISEASE_NEW'].cat.categories if d != 'Healthy']

# 创建保存目录
output_dir = "data/processed/Atlas_20260302/DEG"

# 遍历每种疾病，与Healthy比较
for disease in diseases:
    # 筛选当前疾病和Healthy的细胞
    mask = mdata_astro['rna'].obs['DISEASE_NEW'].isin([disease, 'Healthy'])
    adata_subset = mdata_astro['rna'][mask].copy()
    
    # 移除未使用的类别
    adata_subset.obs['DISEASE_NEW'] = adata_subset.obs['DISEASE_NEW'].cat.remove_unused_categories()
    print(f"Processing {disease} vs Healthy: {adata_subset.n_obs} cells")
    # 差异基因分析
    sc.tl.rank_genes_groups(
        adata_subset,
        groupby='DISEASE_NEW',
        method='wilcoxon',
        key_added=f'rank_genes_{disease}'
    )
    
    # 获取差异基因结果
    df = sc.get.rank_genes_groups_df(
        adata_subset,
        group=disease,
        key=f'rank_genes_{disease}'
    )
    
    # 筛选显著差异基因
    df_filtered = df[df['pvals_adj'] < 0.05].copy()
    
    # 保存到CSV
    output_path = os.path.join(output_dir, f"astro_{disease}.csv")
    df_filtered.to_csv(output_path, index=False)
    print(f"{disease}: {len(df_filtered)} DEGs saved to {output_path}")
#-----------------------END----------------------
neurodeg_diseases = [
    'data/processed/Atlas_20260302/DEG/astro_AD.csv',
    'data/processed/Atlas_20260302/DEG/astro_ALS.csv',
    'data/processed/Atlas_20260302/DEG/astro_FTLD.csv',
    'data/processed/Atlas_20260302/DEG/astro_PD.csv'
]
# 求neurodegenerative diseases的共同上调基因----
fc_tl.get_common_degs(
    file_paths=neurodeg_diseases,
    direction='up'
)


functional_modules = {
      "Astrocyte 身份与稳态保留": ["ABCC9", "ALDH1L1", "MAOB", "SLC44A3"],
      "反应性 astrocyte / 分泌型应答": ["CHI3L1", "OSMR", "OSMR-AS1", "IGFBP7", "FSTL1", "C1RL", "CTSD", "NDRG1", "PLSCR1", "TPST1",
  "PAMR1", "TGFBR3"],
      "免疫与信号转导重编程": ["TRAF3", "MAPK11", "KREMEN1", "ITPKC", "PTPN9", "PTPRF", "PTPRJ", "RASGEF1B", "ADCY9", "AKAP10",
  "PIP4K2A", "CMIP", "SH3RF3", "SHISA5", "TBL1X"],
      "脂质代谢与能量重编程": ["CPT1A", "ELOVL5", "HSD17B7", "LDLR", "PNPLA7", "GPT2", "PDXK", "PAQR8"],
      "线粒体与氧化应激": ["MT-CO1", "MT-CO2", "MT-CO3", "MT-CYB", "MT-ND1", "MT-ND4", "FOXO1", "NXN", "PIR", "EEF2K", "TMBIM1"],
      "金属离子与膜稳态": ["SLC39A12", "SLC39A14", "FLOT2", "EPN2", "PACS1"],
      "细胞骨架、黏附与突起重塑": ["ABLIM1", "ACTN1", "ARHGAP35", "ARHGEF3", "BICD1", "COBL", "CTNND1", "EPB41", "MAPRE2", "MRTFB",
  "PLEKHA7", "RHPN2", "SEPTIN11", "SORBS3", "SPECC1", "TRAK1", "UBAP2", "ZFYVE28"],
      "转录、RNA 调控与细胞状态维持": ["AFF1", "ANKRD12", "BACH2", "CDKL5", "DIP2C", "ERI3", "MNAT1", "MSI2", "NACC2", "NEK6",
  "SAMD4B", "SOX2", "YTHDF1", "ZCCHC24", "ZNF721"],
      "糖基化、分泌加工与细胞外基质重塑": ["FAM20C", "GALNT16", "MAN2A1", "IGFBP7", "FSTL1", "CTSD", "TPST1"],
      "神经元样 / 突触相关程序": ["CLSTN1", "CNTNAP3B", "DAB1", "DOCK3", "DPP10", "KCND3", "LINGO1", "PPFIA2", "PPP3R1", "TENM4"],
      "lncRNA / 低注释基因": ["AC108519.1", "AL160272.1", "AL512662.2", "ARL17B", "FAM66D", "FAM85B", "LINC00472", "LINC00598",
  "LINC00894", "MROH7", "NUTM2B-AS1", "PTCHD1-AS", "TMEM220-AS1", "XIST"],
  }


utils.export_mudata_rna_to_r(
    mdata_astro, 
    "data/processed/Atlas_20260302/mdata_astro_rna.h5ad"
    )