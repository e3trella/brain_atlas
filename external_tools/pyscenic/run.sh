N=32
ENV=/opt/conda/envs/pyscenic
ARB=$ENV/bin/arboreto_with_multiprocessing.py   # find 出来的路径为准

# 优先
python "$ARB" \
  astro_grn.csv ref/allTFs_hg38.txt \
  --method grnboost2 --output adj.tsv \
  --num_workers $N --seed 42

# 没有该脚本时
# pyscenic grn astro_grn.csv ref/allTFs_hg38.txt \
#   --method grnboost2 --output adj.tsv --num_workers $N

pyscenic ctx adj.tsv \
  ref/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
  ref/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
  --annotations_fname ref/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl \
  --expression_mtx_fname astro_grn.csv \
  --mode custom_multiprocessing \
  --mask_dropouts \
  --output regulons.csv \
  --num_workers $N

pyscenic aucell astro_all.csv regulons.csv \
  --output auc_mtx.csv \
  --num_workers $N
