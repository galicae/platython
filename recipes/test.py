#!/usr/bin/env python

# first mute future warnings and only then import pandas
import warnings
import yaml
import sys

# from threadpoolctl import threadpool_limits

warnings.simplefilter(action="ignore", category=FutureWarning)

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad

from platython import preprocessing as pre
from platython import plotting as pl
from platython import cluster as cl
from platython import util

SN001_loc = "/g/arendt/Phil/cellranger/cellranger_count/outs/SN001/outs/filtered_feature_bc_matrix"
SN002_loc = "/g/arendt/Phil/cellranger/cellranger_count/outs/SN002/outs/filtered_feature_bc_matrix"
SN003_loc = "/g/arendt/Phil/cellranger/cellranger_count/outs/SN003/outs/filtered_feature_bc_matrix"
SN004_loc = "/g/arendt/Phil/cellranger/cellranger_count/outs/SN004/outs/filtered_feature_bc_matrix"
rencken_loc = (
    "/g/arendt/npapadop/data/single_cell/10x/references/top_expressed_genes_merged.txt"
)
k1m_mito_loc = "/g/arendt/npapadop/data/single_cell/10x/references/platy_mtdna-mapping_K1Mtranscripts.csv"
bonus_mtdna_loc = "/g/arendt/npapadop/data/single_cell/10x/references/mmseqs2-discovered_bonus_mtDNAs.txt"
lut_loc = "/g/arendt/npapadop/data/single_cell/10x/references/twolut_slim.txt"
tf_loc = "/g/arendt/npapadop/data/single_cell/10x/references/humanTFs_20201015.tsv"
prospr_loc = "/g/arendt/npapadop/data/single_cell/10x/references/niko_prospr24_list.tsv"
num_genes = 20
min_cells = 10
fold_difference = 2
adj_p_value = 0.05
verbose = False
cluster_resolution = 20
original_clustering = "leiden"

# set scanpy verbosity to maximum for now
sc.settings.verbosity = 3  # verbosity: errors (0), warnings (1), info (2), hints (3)
sc.settings.set_figure_params(dpi=80, facecolor="white")


with open("locations.yml") as f:
    locations = yaml.load(f, Loader=yaml.FullLoader)
locals().update(locations)  # TODO: change to globals accordingly

with open("cluster_params.yml") as f:
    cluster_params = yaml.load(f, Loader=yaml.FullLoader)
locals().update(cluster_params)  # TODO: change to globals accordingly

# read data
SN001 = sc.read_10x_mtx(
    SN001_loc,
    var_names="gene_ids",
    cache=True,
)
SN002 = sc.read_10x_mtx(
    SN002_loc,
    var_names="gene_ids",
    cache=True,
)
SN003 = sc.read_10x_mtx(
    SN003_loc,
    var_names="gene_ids",
    cache=True,
)
SN004 = sc.read_10x_mtx(
    SN004_loc,
    var_names="gene_ids",
    cache=True,
)

# make list that holds the objects for convenience
platy_list = [SN001, SN002, SN003, SN004]
platy_names = ["SN001", "SN002", "SN003", "SN004"]

# read annotations
mito = pre.get_mtdna(rencken_loc, k1m_mito_loc, bonus_mtdna_loc)
ribo = pre.get_rrna(rencken_loc)
remove = np.concatenate((mito, ribo))
LUT = pd.read_csv(lut_loc, sep="\t")
LUT["gene"] = LUT["gene"].str.replace("-", "_")
LUT = LUT.set_index("gene")
# TFs = pd.read_csv(tf_loc, sep="\t", index_col=0)
# prospr = pd.read_csv(prospr_loc, sep="\t")

# populate data with mito/ribo/good genes/LUT
for adata in platy_list:
    pre.add_percent_mtdna(adata, mito)
    pre.add_percent_rrna(adata, ribo)
    pre.add_percent_good_genes(adata)
    pre.add_count_stats(adata)
    # adata.var["emapper"] = LUT.loc[adata.var.index].name_emapper

# build input object
pd_6dpf_nuclei = SN001.concatenate(platy_list[1:], batch_categories=platy_names)

# equivalent to Seurat::NormalizeData
sc.pp.normalize_per_cell(pd_6dpf_nuclei, counts_per_cell_after=1e4)
sc.pp.log1p(pd_6dpf_nuclei)
# save normalised, log-transformed counts in .raw for later
pd_6dpf_nuclei.raw = pd_6dpf_nuclei
# equivalent to Seurat::FindVariableFeatures
# sc.pp.highly_variable_genes(pd_6dpf_nuclei, flavor='seurat', n_top_genes=2000)
# scale and center data before calculating PCA
# sc.pp.scale(pd_6dpf_nuclei)
sc.pp.pca(pd_6dpf_nuclei, n_comps=200)
# equivalent to Seurat::FindNeighbors with Jake's parameters
sc.pp.neighbors(pd_6dpf_nuclei, n_neighbors=20, n_pcs=200, metric="cosine")
sc.tl.umap(pd_6dpf_nuclei, min_dist=0.01)

if original_clustering == "louvain":
    sc.tl.louvain(pd_6dpf_nuclei, resolution=cluster_resolution)
elif original_clustering == "leiden":
    sc.tl.leiden(pd_6dpf_nuclei, resolution=cluster_resolution)
else:
    print(
        "The clustering options are 'leiden' or 'louvain'; please choose one of the two."
    )
    sys.exit(1)

# pd_6dpf_nuclei.write_h5ad('./write/pd_6dpf_nuclei_jake.h5ad')
cl.merge_clusters(
    pd_6dpf_nuclei,
    original_clustering,
    num_genes=num_genes,
    min_cells=min_cells,
    fold_difference=fold_difference,
    adj_p_value=adj_p_value,
    verbose=verbose,
)

# calculate differential expression for the merged clusters
merged_clustering = original_clustering + "_merged"
sc.tl.rank_genes_groups(
    adata, groupby=merged_clustering, key_added=merged_clustering, method="wilcoxon"
)

# pd_6dpf_nuclei.write_h5ad('./write/pd_6dpf_nuclei_jake.h5ad')