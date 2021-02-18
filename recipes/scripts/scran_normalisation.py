import logging

import scanpy as sc
import scipy

import rpy2.rinterface_lib.callbacks
from rpy2.robjects import pandas2ri
from rpy2.robjects import r
from rpy2 import robjects as ro
import anndata2ri

sc.settings.verbosity = 3  # verbosity: errors (0), warnings (1), info (2), hints (3)

# Ignore R warning messages
# Note: this can be commented out to get more verbose R output
rpy2.rinterface_lib.callbacks.logger.setLevel(logging.ERROR)

# Automatically convert rpy2 outputs to pandas dataframes
pandas2ri.activate()
anndata2ri.activate()
# %load_ext rpy2.ipython

adata = sc.read(snakemake.input[0])
adata.raw = adata

# make a copy of the data so that we don't save unnecessary cluster assignments etc.
# in the real object
adata_pp = adata.copy()
# perform fast CPT normalisation, log-transform and cluster coarsely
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
# use the coarse clusters to calculate size factors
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

adata.write(snakemake.output[0])