import os
import sys
sys.path.append("./code")
from src.py import utils
from src.py import midas_2_mdata
import pandas as pd
import warnings
import lightning as L
import scanpy as sc
import muon as mu
import seaborn as sns
import argparse
from scmidas.config import load_config
from scmidas.model import MIDAS
warnings.filterwarnings('ignore')

os.environ['CUDA_VISIBLE_DEVICES']='0'  # Set the GPU device to be used
sc.set_figure_params(figsize=(4, 4))    # Set plotting parameters for scanpy
L.seed_everything(42)                   # Set a global random seed for reproducibility

# 解析命令行参数
parser = argparse.ArgumentParser(description='Run MIDAS prediction')
parser.add_argument('--task', type=str, required=True, help='Task name (e.g., Atlas_0630)')
parser.add_argument('--model_file', type=str, required=True, help='Path to model checkpoint file')
parser.add_argument('--run_name', type=str, required=True, help='run name (e.g., epoch600)')
parser.add_argument('--input_dir', type=str, default=None, help='Path to input data directory (optional, defaults to data/processed/{task}/data)')

args = parser.parse_args()

task = args.task
model_file = args.model_file
run_name = args.run_name
feat_name_rna_path = f'data/processed/{task}/data/feat/feat_names_rna.csv'
feat_name_atac_path = f'data/processed/{task}/data/feat/feat_names_atac.csv'

h5mu_path = f"data/processed/{task}/midas_out/{run_name}_mdata.h5mu"
utils.ensure_dir_exists(h5mu_path)  # 确保输出目录存在
sc.settings.figdir = f'data/processed/{task}/midas_out'

# 如果用户输入了input_dir则使用用户输入的路径，否则使用task构建的路径
if args.input_dir is not None:
    input_dir = args.input_dir
else:
    input_dir = f'data/processed/{task}/data'



print(f"Input directory: {input_dir}")
print(f"Task: {task}")
print(f"Model file: {model_file}")
print(f"Output path: {h5mu_path}")

configs = load_config()
configs['num_workers'] = 4  # Adjust based on your system's CPU cores for data loading
transform = {'atac':'binarize'}  # For the fragment counts ATAC data, we binarize them for stability

model = MIDAS.configure_data_from_dir(
                                    configs=configs, 
                                    dir_path=input_dir,
                                    format = 'mtx',
                                    transform=transform, 
                                    sampler_type = 'auto',
                                    viz_umap_tb = False,
                                    n_save=200,
                                    save_model_path='data/processed/'+task+'/saved_models/')

model.load_checkpoint(model_file)

outputs = model.predict(
    return_in_memory=True,
    save_dir = None,
    save_format = None,
    joint_latent = True,
    mod_latent = True,
    impute = False,
    batch_correct = True,
    translate = False,
    input = False,
    verbose = True
)


mdata = midas_2_mdata.build_adata_mdata(outputs, consume_input=True)


var_df_rna = pd.read_csv(feat_name_rna_path,index_col=1)
var_df_rna.rename(columns = {"count":"feat_count"}, inplace=True)
mdata['rna'].var = var_df_rna

var_df_atac = pd.read_csv(feat_name_atac_path, index_col=1)
var_df_atac = var_df_atac.iloc[:,1:]
mdata['atac'].var = var_df_atac


sc.pp.neighbors(mdata, use_rep='z_c')
sc.tl.umap(mdata)

mdata.write_h5mu(h5mu_path)


# 生成 182 种不同的颜色 (虽然人眼很难分辨 182 种，但能保证代码不报错并有颜色区分)
n_batches = len(mdata['rna'].obs['batch'].cat.categories)
new_palette = sns.color_palette("husl", n_batches).as_hex()
sc.pl.umap(
    mdata, 
    color='batch', 
    palette=new_palette, 
    size=0.5,           # 1.3M 细胞点必须极小
    alpha=0.6,          # 增加透明度，观察重叠情况
    frameon=False,
    legend_loc=None,    # 182 个图例会撑爆屏幕，建议先关掉
    save=f"_{run_name}.pdf",
)

mu.pl.embedding(
    mdata, 
    basis="X_umap", 
    color=["rna:CD3G","rna:CD4","rna:CD8A"], 
    layer="logcounts",      # 指定使用 logcounts 层的数据
    frameon=False,
    vmax='p99',
    save=f"_T_marker_{run_name}.pdf"
)

mu.pl.embedding(
    mdata, 
    basis="X_umap", 
    color=['rna:P2RY12', 'rna:CX3CR1', 'rna:CSF1R', 'rna:C3','rna:PCDH9'], 
    layer="logcounts",      # 指定使用 logcounts 层的数据
    frameon=False,
    vmax='p99',
    save=f"_microglia_marker_{run_name}.pdf"
)
