import yaml
import pandas as pd
import numpy as np
import scanpy as sc
from platython import preprocessing as pre

with open(snakemake.input[0]) as f:
    locations = yaml.load(f, Loader=yaml.FullLoader)

samples = locations["samples"]
annotation = locations["annotation"]

name_list = list(samples.keys())
loc_list = list(samples.values())
data_list = [None] * len(samples)

for i, loc in enumerate(loc_list):
    data_list[i] = sc.read_10x_mtx(
        loc,
        var_names="gene_ids",
        cache=True,
    )
    print(loc)

# read annotations
mito = pre.get_mtdna(
    annotation["rencken_loc"], annotation["k1m_mito_loc"], annotation["bonus_mtdna_loc"]
)
ribo = pre.get_rrna(annotation["rencken_loc"])
remove = np.concatenate((mito, ribo))
LUT = pd.read_csv(annotation["lut_loc"], sep="\t")
LUT["gene"] = LUT["gene"].str.replace("-", "_")
LUT = LUT.set_index("gene")
# TFs = pd.read_csv(tf_loc, sep="\t", index_col=0)
# prospr = pd.read_csv(prospr_loc, sep="\t")

# populate data with mito/ribo/good genes/LUT
for adata in data_list:
    pre.add_percent_mtdna(adata, mito)
    pre.add_percent_rrna(adata, ribo)
    pre.add_percent_good_genes(adata)
    pre.add_count_stats(adata)
    # adata.var["emapper"] = LUT.loc[adata.var.index].name_emapper

# build input object
pd_6dpf_nuclei = data_list[0].concatenate(data_list[1:], batch_categories=name_list)
pd_6dpf_nuclei.write_h5ad("pd_6dpf_all.h5ad")
