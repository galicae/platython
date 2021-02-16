import scanpy as sc
import platython

adata = sc.read(snakemake.input[0])
sc.tl.louvain(adata, resolution=snakemake.config["clustering"]["cluster_resolution"])

platython.cluster.merge_clusters(
    adata,
    "louvain",
    num_genes=snakemake.config["clustering"]["num_genes"],
    min_cells=snakemake.config["clustering"]["min_cells"],
    fold_difference=snakemake.config["clustering"]["fold_difference"],
    adj_p_value=snakemake.config["clustering"]["adj_p_value"],
    verbose=snakemake.config["clustering"]["verbose"],
)

sc.tl.rank_genes_groups(
    adata, groupby="louvain_merged", key_added="louvain_merged", method="wilcoxon"
)
adata.write_h5ad(snakemake.output[0])