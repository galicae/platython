import scanpy as sc
import platython

adata = sc.read(snakemake.input[0])
sc.tl.leiden(adata, resolution=snakemake.config["clustering"]["cluster_resolution"])

platython.cluster.merge_clusters(
    adata,
    "leiden",
    num_genes=snakemake.config["clustering"]["num_genes"],
    min_cells=snakemake.config["clustering"]["min_cells"],
    fold_difference=snakemake.config["clustering"]["fold_difference"],
    adj_p_value=snakemake.config["clustering"]["adj_p_value"],
    verbose=snakemake.config["clustering"]["verbose"],
)

sc.tl.rank_genes_groups(
    adata, groupby="leiden_merged", key_added="leiden_merged", method="wilcoxon"
)
adata.write_h5ad(snakemake.output[0])