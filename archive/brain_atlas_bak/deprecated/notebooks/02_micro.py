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

mdata_micro = md.read_h5mu("data/processed/Atlas_20260302/gene13049_epoch_2000_mdata_micro.h5mu")
# mdata_micro = mdata[mdata.obs['L1_CELL_TYPE_NEW'] == 'Microglia']
sc.pp.neighbors(mdata_micro, use_rep='z_c')
sc.tl.umap(mdata_micro)

sc.tl.leiden(
    mdata_micro,
    resolution=1.2,              # 可调
    key_added="leiden_z_c_T"    # 新的聚类结果列名
)

sc.pl.umap(
    mdata_micro,
    color=['RL_2','DISEASE_NEW'],
    frameon=False,
    legend_loc='right margin',
    legend_fontsize=8,
    legend_fontoutline=2,
    legend_fontweight='bold',
    show=True
)

sc.pl.umap(
    mdata_micro,
    color=['leiden_z_c_T'],
    frameon=False,
    legend_loc='on data',
    legend_fontsize=8,
    legend_fontoutline=2,
    legend_fontweight='bold',
    show=True
)

astro_gene = [
    'P2RY12', 'CX3CR1', 'CSF1R', 'C3','APOE',
    'APBB1IP','SPP1','TBXAS1',
    'PCDH9','SPTLC2','CTTNBP2'
]

astro_gene, info = plot_utils.filter_existing_genes(mdata_micro['rna'], astro_gene)

mdata_micro.push_obs(columns=['DISEASE_NEW','RL_2','leiden_z_c_T'],mods=['rna'])
mdata_micro['rna'].obs["DISEASE_NEW"] = (
    mdata_micro['rna'].obs["DISEASE_NEW"]
    .cat.remove_unused_categories()
)

sc.pl.dotplot(
    mdata_micro['rna'],
    var_names=astro_gene,
    groupby='leiden_z_c_T',
    standard_scale='var',
    show=True
)
