import pandas as pd
import mudata as md
import sys
sys.path.append("./code")
from src.py import meta_data_utils

# mdata = md.read_h5mu("data/processed/midas_out/fxl_provided/brain_atlas.h5mu", backed="r")

# df_obs = mdata.obs.copy()
# df_obs.rename(columns={'dataset': 'SUBSET_ID'}, inplace=True)
# df_obs.drop(columns=['cell'], inplace=True)
# df_obs.to_feather("data/metadata/obs_for_my_mdata.feather")

df_obs = pd.read_feather("data/metadata/obs_for_my_mdata.feather")

## 跟已经整理好的meta信息merge
# hierarchical_region = pd.read_excel("data/metadata/hierarchical_brain_region.xlsx", index_col=None)
# hierarchical_region.drop(columns=['TISSUE_TYPE'], inplace=True)
# cols_to_convert = [
#     'DATA_MODALITY', 
#     'CELL_SORTING', 
#     'SUBSET_ID',
#     'PATIENT_ID', 
#     'DISEASE_NEW', 
#     'REGION_CLASS',
#     'REGION_SPECIFIC', 
#     'SUB_REGION_PRECISE', 
#     'REGION_L4', 
#     'REGION_L1',
#     'REGION_L2', 
#     'REGION_L3', 
#     'FUNCTION_L1']
# hierarchical_region = meta_data_utils.optimize_dataframe_to_categorical(
#     hierarchical_region, 
#     columns=cols_to_convert, 
#     cardinality_threshold=1.1
# )

# df_obs = (df_obs.reset_index()
#     .merge(hierarchical_region, 
#         on="SUBSET_ID", 
#         how="left")
#     .set_index(df_obs.index.name if df_obs.index.name else 'index'))

## 处理subset_51的meta信息
# B51_metadata = pd.read_csv("data/metadata/subset_51.csv", index_col=0)
# B51_metadata.rename(columns={'celltype': 'celltype_origin'}, inplace=True)
# B51_metadata = meta_data_utils.optimize_dataframe_to_categorical(
#     B51_metadata, 
#     columns=B51_metadata.columns.to_list(), 
#     cardinality_threshold=1.1
# )


# df_obs = (df_obs
#     .merge(B51_metadata,
#         left_index=True, 
#         right_index=True, 
#         how="left")
# )

# meta_data_utils.update_metadata_custom(
#     df=df_obs,
#     subset_col='SUBSET_ID',
#     subset_list=['subset_51'],
#     target_col='REGION_L4',
#     source_col='tissue',
#     overwrite_na=True,
#     inplace=True
# )

# meta_data_utils.update_metadata_custom(
#     df=df_obs,
#     subset_col='REGION_L4',
#     subset_list=['PFC','medulla','choroidplexus'],
#     target_col='REGION_L3',
#     mapping_dict={
#         'PFC': '额叶_(Frontal_lobe)', 
#         'medulla': '延髓_(Medulla_oblongata)', 
#         'choroidplexus': '脉络丛_(Choroid_plexus)'},
#     overwrite_na=True,
#     inplace=True
# )

# meta_data_utils.update_metadata_custom(
#     df=df_obs,
#     subset_col='REGION_L4',
#     subset_list=['PFC','medulla','choroidplexus'],
#     target_col='REGION_L2',
#     mapping_dict={
#         'PFC': '端脑(Telencephalon)', 
#         'medulla': '脑干(Brainstem)', 
#         'choroidplexus': '分泌系统(Secreting_system)'},
#     overwrite_na=True,
#     inplace=True
# )

# meta_data_utils.update_metadata_custom(
#     df=df_obs,
#     subset_col='REGION_L4',
#     subset_list=['PFC','medulla','choroidplexus'],
#     target_col='REGION_L1',
#     mapping_dict={
#         'PFC': 'Telencephalon', 
#         'medulla': 'Non-Telencephalon', 
#         'choroidplexus': 'Barrier-Secretory-Systems'},
#     overwrite_na=True,
#     inplace=True
# )


# meta_data_utils.update_metadata_custom(
#     df=df_obs,
#     subset_col='REGION_L4',
#     subset_list=['PFC','medulla','choroidplexus'],
#     target_col='FUNCTION_L1',
#     mapping_dict={
#         'PFC': '高级认知轴_(Cognitive)', 
#         'medulla': '运动调控轴_(Motor-System)', 
#         'choroidplexus': ''},
#     overwrite_na=True,
#     inplace=True
# )
## subset_51 删除不需要的列
# columns_to_drop = B51_metadata.columns.to_list()
# df_obs.drop(columns=columns_to_drop, inplace=True)

# 处理subset_148-subset_181的meta信息
# target_subsets = [f"subset_{i}" for i in range(148, 182)]
# mask = df_obs['SUBSET_ID'].isin(target_subsets)
# df_obs.loc[mask, 'SUBSET_148-182'] = df_obs.loc[mask].index.str.split(":").str[0]

# meta_data_utils.update_metadata_custom(
#     df=df_obs,
#     subset_col='SUBSET_148-182',
#     subset_list=['B148_10X353_1','B148_10X353_2'],
#     target_col='REGION_L4',
#     mapping_dict={
#         # 'B148_10X353_1': 'Claustrum - Cla', 
#         # 'B148_10X353_2': 'Claustrum - Cla'
#         },
#     overwrite_na=True,
#     inplace=True
# )
# 拿到新的obs后，重新写回h5mu文件
# mdata.obs = df_obs