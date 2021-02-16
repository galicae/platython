import scanpy as sc

adata = sc.read(snakemake.input[0])
sc.pp.pca(adata, n_comps=snakemake.config["dimred"]["PCs"])
# equivalent to Seurat::FindNeighbors with Jake's parameters
sc.pp.neighbors(
    adata,
    n_neighbors=snakemake.config["dimred"]["NNs"],
    n_pcs=snakemake.config["dimred"]["PCs"],
    metric="cosine",
)
sc.tl.umap(adata, min_dist=snakemake.config["dimred"]["min_dist"])
adata.write_h5ad(snakemake.output[0])