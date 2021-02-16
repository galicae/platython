import scanpy as sc

adata = sc.read(snakemake.input[0])
# equivalent to Seurat::NormalizeData
sc.pp.normalize_per_cell(adata, counts_per_cell_after=1e4)
sc.pp.log1p(adata)
# save normalised, log-transformed counts in .raw for later
adata.raw = adata
adata.write_h5ad(snakemake.output[0])