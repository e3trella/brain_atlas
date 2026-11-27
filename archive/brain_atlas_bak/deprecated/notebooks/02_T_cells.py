import scanpy as sc
import numpy as np
import pandas as pd
import mudata as md
import anndata as ad
import muon as mu
import matplotlib.pyplot as plt
import sys
# import rapids_singlecell as rsc
import matplotlib.font_manager as fm
sys.path.append("./code")
from src.py import plot_utils
from src.py import meta_data_utils
from src.py import fc_tl
font_path = '/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'  # 根据实际路径调整
fm.fontManager.addfont(font_path)
plt.rcParams['font.family'] = fm.FontProperties(fname=font_path).get_name()
plt.rcParams['axes.unicode_minus'] = False  # 防止负号乱码
sc.settings.figdir = "results/plots"

mdata_t_cells = md.read_h5mu("data/processed/Atlas_20260302/gene13049_epoch_2000_mdata_t_cells.h5mu")

sc.pp.neighbors(mdata_t_cells, use_rep='z_c')
sc.tl.umap(mdata_t_cells)

sc.tl.leiden(
    mdata_t_cells,
    resolution=1.0,              # 可调
    key_added="leiden_z_c_T"    # 新的聚类结果列名
)

sc.pl.umap(
    mdata_t_cells,
    color=['RL_2','DISEASE_NEW','leiden_z_c_T'],
    frameon=False,
    legend_loc='right margin',
    legend_fontsize=8,
    legend_fontoutline=2,
    legend_fontweight='bold',
    show=True
)

T_cells_gene = [
    'CD3G', 'CD4', 'CD8A', 'CD8B', 'IL7R', 'CCR7', 'SELL', 'TCF7', 'LEF1',
    'GZMA', 'GZMB', 'PRF1', 'NKG7', 'IFNG', 'TNF', 'GNLY','IL1B','IL6', "IL18",'IL12A','IL12B',
    'NCAM1','NCR1','KLRD1','KLRK1',
    'PDCD1', 'CTLA4', 'LAG3', 'HAVCR2', 'TIGIT',
    'CXCL10','CXCR6'
]

T_cells_gene, info = plot_utils.filter_existing_genes(mdata_t_cells['rna'], T_cells_gene)

mdata_t_cells.push_obs(columns=['DISEASE_NEW','RL_2','leiden_z_c_T'],mods=['rna'])
# 移除为0的类别
mdata_t_cells['rna'].obs["DISEASE_NEW"] = (
    mdata_t_cells['rna'].obs["DISEASE_NEW"]
    .cat.remove_unused_categories()
)

sc.pl.dotplot(
    mdata_t_cells['rna'],
    var_names=T_cells_gene,
    groupby='leiden_z_c_T',
    standard_scale='var',
    show=True
)

sc.pl.violin(mdata_t_cells['rna'], ['IFNG','GNLY'], groupby='leiden_z_c_T',ncols=2)

sc.pl.dotplot(
    mdata_t_cells['rna'],
    var_names=T_cells_gene,
    groupby='RL_2',
    standard_scale='var',
    show=True
)

sc.pl.violin(mdata_t_cells['rna'], ['IFNG'], groupby='RL_2')

sc.pl.dotplot(
    mdata_t_cells['rna'],
    var_names=T_cells_gene,
    groupby='DISEASE_NEW',
    standard_scale='var',
    show=True
)

sc.pl.violin(mdata_t_cells['rna'], ['IFNG'], groupby='DISEASE_NEW')

mu.pl.embedding(
    mdata_t_cells, 
    basis="X_umap", 
    color=["rna:NRXN3",'rna:CD3D'], 
    size=50,
    sort_order=True,
    frameon=False,
    vmax= 10,
    vmin= 0
)

sc.tl.rank_genes_groups(
    mdata_t_cells['rna'],
    groupby="DISEASE_NEW",
    groups=["FTLD"],   # 目标组
    reference="Healthy",        # 对照组
    method="wilcoxon"
)
df = sc.get.rank_genes_groups_df(
    mdata_t_cells['rna'],
    group=None   # 所有cluster
)

a = fc_tl.find_markers_by_region(
        mdata= mdata_t_cells,
        filters = {"RL_2":'Cerebrum','DISEASE_NEW':['Healthy','PD','Drug']},
        group_col = 'DISEASE_NEW',
        target_group = 'PD',
        reference_group = 'Healthy',
        layer = 'lognorm',
        method = 'wilcoxon',
        pts = 'True',
        min_logfc = 0.1,
        pval_adj_thresh = 0.1
    )

a = fc_tl.find_markers_by_region(
        mdata= mdata_t_cells,
        filters = {"RL_2":'Brainstem','DISEASE_NEW':['Healthy','PD','Drug']},
        group_col = 'DISEASE_NEW',
        target_group = 'PD',
        reference_group = 'Healthy',
        layer = 'lognorm',
        method = 'wilcoxon',
        pts = 'True',
        min_logfc = 0.1,
        pval_adj_thresh = 0.1
    )

tmp =  (mdata_t_cells.obs
    .groupby(['DISEASE_NEW','RL_2'],observed=True)
    .size()
    .reset_index(name='count')
    .sort_values('count', ascending=False)
    )

sc.pl.violin(mdata_t_cells['rna'], ['NRXN3','CD3D'], groupby='DISEASE_NEW')

plot_utils.plot_umap_highlight(
                            mdata_t_cells,
                            umap_key="X_umap",
                            celltype_col="DISEASE_NEW",
                            target_celltypes=["Healthy","FTLD"],
                            highlight_colors=['blue','red']
                            )

fxl_mdata = md.read_h5mu('')
df = fc_tl.find_markers_by_region(
        mdata= fxl_mdata,
        filters = {"celltype":'T cells'},
        group_col = 'disease_new',
        target_group = 'dementia',
        reference_group = 'healthy',
        layer = 'logcounts',
        method = 'wilcoxon',
        pts = 'True',
        min_logfc = 0.0,
        pval_adj_thresh = 0.1
    )

a = fc_tl.find_markers_by_region(
        mdata= mdata_t_cells,
        filters = None,
        group_col = 'DISEASE_NEW',
        target_group = 'FTLD',
        reference_group = 'Healthy',
        layer = 'lognorm',
        method = 'wilcoxon',
        pts = 'True',
        min_logfc = 0,
        pval_adj_thresh = 0.1
    )
