import scanpy as sc
import numpy as np
import pandas as pd
import mudata as md
import anndata as ad
import muon as mu
import matplotlib.pyplot as plt
import sys
import rapids_singlecell as rsc
import matplotlib.font_manager as fm
sys.path.append("./code")
from src.py import plot_utils
from src.py import meta_data_utils
font_path = '/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'  # 根据实际路径调整
fm.fontManager.addfont(font_path)
plt.rcParams['font.family'] = fm.FontProperties(fname=font_path).get_name()
plt.rcParams['axes.unicode_minus'] = False  # 防止负号乱码
sc.settings.figdir = "results/plots"


df_obs = pd.read_feather("data/metadata/obs_for_my_mdata.feather")
mdata = md.read_h5mu("data/processed/Atlas_20260302/gene13049_epoch_2000_mdata.h5mu")

mdata.obs_names = df_obs.index
mdata['rna'].obs_names = df_obs.index
mdata['atac'].obs_names = df_obs.index
mdata.obs = df_obs.copy()

mdata['rna'].obs.drop(columns=['batch'],inplace=True)
mdata['atac'].obs.drop(columns=['batch'],inplace=True)

# Normalize the data
rna_adata = mdata['rna']
rna_adata.X = rna_adata.X.astype(np.float32)
rna_adata.layers['counts'] = rna_adata.X.copy()  # 保留原始计数数据
sc.pp.normalize_total(rna_adata, target_sum=1e4)  # 每个细胞总计数归一化到 10,000
sc.pp.log1p(rna_adata)  # 对数据进行 log 转换

adata_proxy = ad.AnnData(
    obs=mdata.obs[[]].copy(),  
    obsp={'connectivities': mdata.obsp['connectivities'].copy()}
)

# 确保 uns 中有 neighbors 的基础配置，这是 scanpy/rapids_singlecell 寻找图结构的默认指针
# 如果你的 mdata.uns 里已经有 'neighbors'，可以直接 copy 过来；如果没有，按下方手动构建：
adata_proxy.uns['neighbors'] = mdata.uns.get(
    'neighbors', 
    {'connectivities_key': 'connectivities'}
    ).copy()

# 2. 转移到 GPU 显存
# 这一步会自动将 obsp 中的 scipy.sparse 稀疏矩阵极速转换为 GPU 上的 cupyx.scipy.sparse 矩阵
rsc.get.anndata_to_GPU(adata_proxy)

# 3. 直接在 GPU 上执行 Leiden 聚类
# 因为图结构已经存在，它会直接跳过计算图的步骤，光速完成聚类
rsc.tl.leiden(adata_proxy, key_added='leiden_z_c', resolution=1.2)

# 4. 将包含结果的对象从 GPU 内存转回 CPU 内存
rsc.get.anndata_to_CPU(adata_proxy)

# 5. 将聚类结果存回原来的 MuData 对象
mdata.obs['LEIDEN_z_c_r1_2'] = adata_proxy.obs['leiden_z_c']
# 查看结果
print(mdata.obs['LEIDEN_z_c_r1_2'].value_counts())

#--解决GPU聚类后标签顺序混乱的问题，按照数量降序重新排序并重命名为 '0', '1', '2' ... 'n' ----------

ordered_old_labels = mdata.obs['LEIDEN_z_c_r1_2'].value_counts().index.tolist()
mdata.obs['LEIDEN_z_c_r1_2'] = (
    mdata.obs['LEIDEN_z_c_r1_2']
    .cat.reorder_categories(ordered_old_labels)
)
new_labels = [str(i) for i in range(len(ordered_old_labels))]
mdata.obs['LEIDEN_z_c_r1_2'] = (
    mdata.obs['LEIDEN_z_c_r1_2'].cat.rename_categories(new_labels)
)
# 验证结果：此时数量最多（117437）的簇应该变成 0 了
print(mdata.obs['LEIDEN_z_c_r1_2'].value_counts())
mdata.push_obs(columns=['LEIDEN_z_c_r1_2'],mods=['rna'])


# mdata.write_h5mu("data/gene13049_epoch_000_mdata.h5mu", compression="lzf")

# annotation ----------
L1_marker = {'Neurons':["INA"],
             'Excitatory':["SLC17A6","SLC17A7"],
             'Inhibitory':["SLC32A1"],
             'Immune':["PTPRC",'CD3G','CD4','CD8A'],
             'Endothelial':["CLDN5", "FLT1", "PECAM1","ACTA2"],
             'Fibroblasts':["LUM"],
             'OPCs':["PDGFRA","CSPG4","SOX10"],
             'Oligodendrocytes':["SOX10","PLP1"],
             'Astrocytes':['GFAP','ALDH1L1', 'S100B', 'AQP4', 'CX3CR1','SLC1A2'],
             'Bergmann':['ADAMTSL1','LINC01727','ALDH1A1'],
             'Microglia':['P2RY12','TMEM119','AIF1','CD68','CX3CR1','CSF1R','C3',
                          'SPP1','APBB1IP','CD74'],
             'Macrophage':['CD68'],
             'Ependymal':["FOXJ1"],
             'Choroid_plexus':["TTR",'FOLR1','PRLR']} 

L1_marker, info = plot_utils.filter_existing_genes(mdata['rna'], L1_marker)
sc.pl.dotplot(
    mdata['rna'],
    var_names=L1_marker,
    groupby='LEIDEN_z_c_r1_2',
    standard_scale='var',
    show=True
)

mu.pl.embedding(
    mdata, 
    basis="X_umap", 
    color=["rna:LMO2"], 
    size=5,
    sort_order=True,
    frameon=False,
    vmax= 10,
    vmin= 0
)

sc.pl.umap(
    mdata,
    color=['LEIDEN_z_c_r1_2'],
    frameon=False,
    legend_loc='on data',
    legend_fontsize=8,
    legend_fontoutline=2,
    legend_fontweight='bold',
    show=False
)


plot_utils.plot_umap_highlight(
                            mdata,
                            umap_key="X_umap",
                            celltype_col="LEIDEN_z_c_r1_2",
                            target_celltypes=["41"],
                            highlight_colors=['blue']
                            )

cl_annotation ={
    "0": "Oligodendrocytes",
    "1": "Excitatory",
    "2": "Astrocytes",
    "3": "Oligodendrocytes",
    "4": "Microglia",
    "5": "Oligodendrocytes",
    "6": "Astrocytes",
    "7": "Oligodendrocytes",
    "8": "OPCs",
    "9": "Excitatory",
    "10": "Oligodendrocytes",
    "11": "Inhibitory",
    "12": "Inhibitory",
    "13": "Excitatory",
    "14": "Inhibitory",
    "15": "Oligodendrocytes",
    "16": "Excitatory",
    "17": "Excitatory",
    "18": "Inhibitory",
    "19": "Excitatory",
    "20": "Oligodendrocytes",
    "21": "Excitatory",
    "22": "Excitatory",
    "23": "Inhibitory",
    "24": "Endothelial",
    "25": "Microglia",
    "26": "Excitatory",
    "27": "Excitatory",
    "28": "Unassigned",
    "29": "OPCs",
    "30": "Oligo_Astro_Micro",
    "31": "Inhibitory",
    "32": "Inhibitory",
    "33": "Excitatory",
    "34": "Fibroblasts",
    "35": "Oligodendrocytes",
    "36": "Inhibitory",
    "37": "Astrocytes",
    "38": "Inhibitory",
    "39": "Excitatory",
    "40": "Excitatory",
    "41": "Endothelial",
    "42": "Excitatory",
    "43": "Excitatory",
    "44": "Excitatory",
    "45": "T_cells",
    "46": "Astrocytes",
    "47": "Ependymal",
    "48": "Excitatory",
    "49": "Inhibitory",
    "50": "Excitatory",
    "51": "Inhibitory",
    "52": "Oligodendrocytes",
    "53": "Inhibitory"
}


mdata.obs["L1_CELL_TYPE_NEW"] = mdata.obs['LEIDEN_z_c_r1_2'].map(cl_annotation)
sc.pl.umap(
    mdata,
    color=['L1_CELL_TYPE_NEW'],
    frameon=False,
    legend_loc='on data',
    legend_fontsize=8,
    legend_fontoutline=2,
    legend_fontweight='bold'
)

plot_utils.plot_umap_highlight(
                            mdata,
                            umap_key="X_umap",
                            celltype_col="L1_CELL_TYPE_NEW",
                            target_celltypes=[
                                "Oligo_Astro_Micro","Ependymal"
                                ],
                            highlight_colors=['blue','red']
                            )

mdata.obs[mdata.obs["L1_CELL_TYPE_NEW"] == 'T_cells'].UNIQUE_ID.value_counts()

# FindAllMarkers ----
sc.tl.rank_genes_groups(
    mdata['rna'],
    groupby='LEIDEN_z_c_r1_2',
    method='wilcoxon',  # 或 't-test', 'logreg'
    key_added='rank_genes_r1_2'
)

marker_df = sc.get.rank_genes_groups_df(
    mdata['rna'],
    group=None,  # None返回所有group，或指定特定cluster如 '0'
    key='rank_genes_r1_2'
)
marker_df_filtered = marker_df[
    (marker_df['logfoldchanges'] > 1) & 
    (marker_df['pvals_adj'] < 0.05)
]
