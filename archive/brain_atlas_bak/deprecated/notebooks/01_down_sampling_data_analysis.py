import scanpy as sc
import numpy as np
import pandas as pd
import mudata as md
import muon as mu
import matplotlib.pyplot as plt
import sys
sys.path.append("./code/")
from src.py import plot_utils
from src.py import meta_data_utils
plt.rcParams['font.family'] = 'STFangsong'  # 替换为你选择的字体

mdata = md.read_h5mu("data/processed/fxl_provided/brain_atlas_sub_100k.h5mu")
mdata.obs['CONDITION_L1'] = mdata.obs['DISEASE_NEW'].map(
    lambda x: 'Healthy' if x == 'Healthy' else 'Disease'
)
plot_utils.plot_umap_highlight(
                            mdata,
                            celltype_col="celltype_r2",
                            target_celltypes=["T cells","Astrocytes",'Microglias','Ependymals','Endothelial'],
                            highlight_colors=['blue','red','green','orange','#98c379']
                            )

mu.pl.embedding(
    mdata, 
    basis="umap_midas", 
    color=["rna:A2M"], 
    layer="logcounts",      # 指定使用 logcounts 层的数据
    frameon=False,
    vmax='p99'              # 设置最大值以去除离群点影响，让颜色更清晰
)


L1_marker = {'Neurons':["INA"],
             'Excitatory':["SLC17A6","SLC17A7"],
             'Inhibitory':["SLC32A1"],
             'Immune':["PTPRC"],
             'Endothelial':["CLDN5", "FLT1", "PECAM1","ACTA2"],
             'Fibroblasts':["LUM"],
             'OPCs':["PDGFRA","CSPG4","SOX10"],
             'Oligodendrocytes':["SOX10","PLP1"],
             'Astrocytes':['GFAP', 'S100B', 'AQP4', 'P2RY12', 'CX3CR1'],
             'Microglia':['P2RY12', 'CX3CR1', 'CSF1R', 'C3'],
             'Ependymal':["FOXJ1"],
             'Choroid_plexus':["TTR"]} 

L1_marker, info = plot_utils.filter_existing_genes(mdata['rna'], L1_marker)
# 画 dotplot
sc.pl.dotplot(
    mdata['rna'],
    var_names=L1_marker,
    groupby='leiden_midas',
    standard_scale='var' # 每个基因标准化
)

cl_annotation ={
    "0": "Oligodendrocytes",
    "1": "Oligodendrocytes",
    "2": "Excitatory",
    "3": "Astrocytes",
    "4": "Microglia",
    "5": "OPCs",
    "6": "Oligo_Astro",
    "7": "Excitatory",
    "8": "Inhibitory",
    "9": "Inhibitory",
    "10": "Inhibitory",
    "11": "Astrocytes",
    "12": "Oligo_Astro",
    "13": "Excitatory",
    "14": "Inhibitory",
    "15": "Excitatory",
    "16": "Excitatory",
    "17": "Inhibitory",
    "18": "Endothelial",
    "19": "Excitatory",
    "20": "Excitatory",
    "21": "Excitatory",
    "22": "Astrocytes",
    "23": "Inhibitory",
    "24": "Oligo_Astro",
    "25": "Oligo_Astro_Micro",
    "26": "Inhibitory",
    "27": "Inhibitory",
    "28": "OPCs",
    "29": "Inhibitory",
    "30": "Excitatory",
    "31": "Excitatory",
    "32": "Inhibitory",
    "33": "Inhibitory",
    "34": "Excitatory",
    "35": "Excitatory",
    "36": "Immune_Micro",
    "37": "Excitatory",
    "38": "Immune",
    "39": "Inhibitory",
    "40": "Astrocytes",
    "41": "Astrocytes",
    "42": "Excitatory",
    "43": "Inhibitory",
    "44": "Excitatory",
    "45": "Endothelial",
    "46": "Inhibitory",
    "47": "Oligo_Astro",
    "48": "Inhibitory",
    "49": "Excitatory",
    "50": "Astrocytes",
    "51": "Excitatory"
}

mdata.obs["L1_CELL_TYPE"] = mdata.obs.leiden_midas.map(cl_annotation)

p1 = pd.crosstab(mdata.obs['L1_CELL_TYPE'],mdata.obs['DISEASE_NEW'], normalize='columns').T.plot(kind='bar',colormap='tab20', stacked=True)
p1.legend(
    title='Cell Type',
    bbox_to_anchor=(1.05, 1),  # x=1.05 在图外，y=1 顶部对齐
    loc='upper left'            # 图例左上角对齐锚点
)


p1 = pd.crosstab(mdata.obs['L1_CELL_TYPE'],mdata.obs['REGION_CLASS'], normalize='columns').T.plot(kind='bar',colormap='tab20', stacked=True)
p1.legend(
    title='Cell Type',
    bbox_to_anchor=(1.05, 1),  # x=1.05 在图外，y=1 顶部对齐
    loc='upper left'            # 图例左上角对齐锚点
)

mu.pl.embedding(
    mdata, 
    basis="umap_midas", 
    color=["L1_CELL_TYPE"],
    size=5, 
    frameon=False,
    legend_loc='on data'
)

mu.pl.embedding(
    mdata, 
    basis="umap_midas", 
    color=["rna:PCDH9"], 
    size=5,
    sort_order=True,
    layer="logcounts",      # 指定使用 logcounts 层的数据
    frameon=False,
    vmax='p99'              # 设置最大值以去除离群点影响，让颜色更清晰
)

cluster_6_subset = mdata.obs[mdata.obs['leiden_midas'] == '6']
count_cluster_6 = cluster_6_subset['DISEASE_NEW'].value_counts()
count_total = mdata.obs['DISEASE_NEW'].value_counts()
ratio = count_cluster_6 / count_total
ratio = ratio.fillna(0)

mu.pl.embedding(
    mdata,
    basis="umap_midas",
    color=["REGION_SPECIFIC"],
    size=8,
    frameon=False
)

mu.pl.embedding(
    mdata, 
    basis="umap_midas", 
    color=["DISEASE_NEW"], 
    size=8,
    frameon=False
)
