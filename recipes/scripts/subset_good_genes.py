import scanpy as sc
import numpy as np
import pandas as pd
from platython import preprocessing as pre

annotation = snakemake.config["annotation"]

adata = sc.read(snakemake.input[0])
print(adata.shape)

if "good_genes" not in adata.var.keys():
    # read annotations
    mito = pre.get_mtdna(
        annotation["rencken_loc"],
        annotation["k1m_mito_loc"],
        annotation["bonus_mtdna_loc"],
    )
    ribo = pre.get_rrna(annotation["rencken_loc"])
    remove = np.concatenate((mito, ribo))

    # populate data with mito/ribo/good genes/LUT
    pre.add_percent_mtdna(adata, mito)
    pre.add_percent_rrna(adata, ribo)
    pre.add_percent_good_genes(adata)

adata = adata[:, adata.var["good_genes"]]
print(adata.shape)
adata.write_h5ad(snakemake.output[0])