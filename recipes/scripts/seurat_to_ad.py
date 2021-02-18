import scanpy as sc
import anndata2ri
from rpy2.robjects import r
from rpy2 import robjects as ro

ro.globalenv["snake_in"] = snakemake.input[0]
r("library(Seurat)")
r("library(SeuratDisk)")
r("seurat <- LoadH5Seurat(snake_in)")

anndata2ri.activate()
adata = r("as.SingleCellExperiment(seurat)")
# re-save some .obs columns so python doesn't complain
adata.obs.nFeature_SCT = adata.obs.nFeature_SCT.astype(int)
adata.obs.nFeature_RNA = adata.obs.nFeature_RNA.astype(int)
adata.write(snakemake.output[0])