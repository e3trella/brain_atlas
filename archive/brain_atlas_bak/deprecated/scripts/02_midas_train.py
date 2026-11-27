import warnings
warnings.filterwarnings('ignore')
import os
import subprocess
from pathlib import Path

import lightning as L
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad

from scmidas.config import load_config
from scmidas.data import download_data, download_models, download_script
from scmidas.plot import plot_umap, plot_umap_grid
from scmidas.model import MIDAS

os.environ['CUDA_VISIBLE_DEVICES']='0'  # Set the GPU device to be used
sc.set_figure_params(figsize=(4, 4))    # Set plotting parameters for scanpy
L.seed_everything(42)                   # Set a global random seed for reproducibility

from lightning.pytorch import loggers as pl_loggers

task = 'Atlas_20260302'

# Initialize TensorBoard logging
tb_logger = pl_loggers.TensorBoardLogger(
    save_dir='results/logs',
    version=task  # Replace with a descriptive version name
)

configs = load_config()
configs['num_workers'] = 8  # Adjust based on your system's CPU cores for data loading
transform = {'atac':'binarize'}  # For the fragment counts ATAC data, we binarize them for stability
model = MIDAS.configure_data_from_dir(
                                    configs=configs, 
                                    dir_path='data/processed/'+task+'/data',
                                    format = 'mtx',
                                    transform=transform, 
                                    sampler_type = 'auto',
                                    viz_umap_tb = False,
                                    n_save=200,
                                    save_model_path='data/processed/'+task+'/saved_models/')


use_pretrained = False # To train from scratch, set it to False

if use_pretrained:
    model.load_checkpoint(f'')
    trainer = L.Trainer(max_epochs=1000, logger=tb_logger)
    trainer.fit(model=model)
else:
    trainer = L.Trainer(max_epochs=2000, logger=tb_logger)
    trainer.fit(model=model)

# outputs = model.predict(
#                     return_format = "anndata",
#                     save_dir = "./midas_out",
#                     joint_latent=True,
#                     mod_latent=True,
#                     impute=True,
#                     batch_correct=True,
#                     translate=True
#                     )

# # Load labels.
# for i in model.batch_names:
#     outputs[i].obs['label'] = pd.read_csv('./dataset/'+task+'/label/%s.csv'%i, index_col=0).values.flatten()
# adata = sc.concat(outputs)

# tmp = sc.read_h5ad('midas_out/w1.h5ad')
# tmp = ad.AnnData(X=adata.obsm['x_bc_adt'])
# # Load feature names
# feat_adt = pd.read_csv("dataset/teadog_mosaic_mtx/data/feat/feat_names_adt.csv")
# feat_adt = feat_adt['x'].values.tolist()
# # Load cell names
# cell_names = pd.read_csv("dataset/teadog_mosaic_mtx/data/w1/cell_names.csv")
# cell_names = cell_names['x'].values.tolist()

# tmp.obs_names = cell_names
# tmp.var_names = feat_adt
# tmp.obs = adata.obs.copy()
