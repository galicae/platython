import scanpy as sc

for i, loc in enumerate(snakemake.input):
    adata = sc.read_10x_mtx(loc, var_names="gene_ids", cache=True)
    adata.write(snakemake.output[i])