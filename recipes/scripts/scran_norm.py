# first mute future warnings and only then import pandas
import warnings

warnings.simplefilter(action="ignore", category=FutureWarning)

import numpy as np
import scipy
import pandas as pd
import scanpy as sc

from platython import preprocessing as pre

import rpy2.rinterface_lib.callbacks
import logging

from rpy2.robjects import pandas2ri
from rpy2.robjects import r
from rpy2 import robjects as ro
import anndata2ri

sc.settings.verbosity = 3  # verbosity: errors (0), warnings (1), info (2), hints (3)
sc.settings.set_figure_params(dpi=80, facecolor="white")

# Ignore R warning messages
# Note: this can be commented out to get more verbose R output
rpy2.rinterface_lib.callbacks.logger.setLevel(logging.ERROR)

# Automatically convert rpy2 outputs to pandas dataframes
pandas2ri.activate()
anndata2ri.activate()
# %load_ext rpy2.ipython

adata = sc.read_10x_mtx(
    filein,
    var_names="gene_ids",
    cache=True,
)

rencken_loc = (
    "/g/arendt/npapadop/data/single_cell/10x/references/top_expressed_genes_merged.txt"
)
k1m_mito_loc = "/g/arendt/npapadop/data/single_cell/10x/references/platy_mtdna-mapping_K1Mtranscripts.csv"
bonus_mtdna_loc = "/g/arendt/npapadop/data/single_cell/10x/references/mmseqs2-discovered_bonus_mtDNAs.txt"

mito = pre.get_mtdna(rencken_loc, k1m_mito_loc, bonus_mtdna_loc)
ribo = pre.get_rrna(rencken_loc)

LUT = pd.read_csv(
    "/g/arendt/npapadop/data/single_cell/10x/references/twolut_slim.txt", sep="\t"
)
LUT["gene"] = LUT["gene"].str.replace("-", "_")
LUT = LUT.set_index("gene")

remove = np.concatenate((mito, ribo))

pre.add_percent_mtdna(adata, mito)
pre.add_percent_rrna(adata, ribo)
pre.add_percent_good_genes(adata)
pre.add_count_stats(adata)
adata.var["emapper"] = LUT.loc[adata.var.index].name_emapper

adata.raw = adata

adata

adata_pp = adata.copy()
sc.pp.normalize_per_cell(adata_pp, counts_per_cell_after=1e6)
sc.pp.log1p(adata_pp)
sc.pp.pca(adata_pp, n_comps=100)

sc.pp.neighbors(adata_pp, n_pcs=100)
sc.tl.leiden(adata_pp, key_added="groups", resolution=0.5)

# Preprocess variables for scran normalization
input_groups = adata_pp.obs["groups"]
data_mat = adata.X.T

ro.globalenv["data_mat"] = data_mat
ro.globalenv["input_groups"] = input_groups

size_factors = r(
    """size_factors = BiocGenerics::sizeFactors(
        scran::computeSumFactors(
            SingleCellExperiment::SingleCellExperiment(list(counts=data_mat)), clusters=input_groups, min.mean=0.1
))"""
)

adata.obs["size_factors"] = size_factors

del input_groups, data_mat, adata_pp

# Normalize adata
adata.X /= adata.obs["size_factors"].values[:, None]
# immediately convert to csr else we have a matrix object at tidy.raw.X later
adata.X = scipy.sparse.csr_matrix(adata.X)
sc.pp.log1p(adata)