suppressPackageStartupMessages({
  library("reticulate")
  library("ggplot2")
  library("scater")
  library("Seurat")
  library("SeuratDisk")
})

# import necessary python libraries
sc <- import("scanpy", convert = FALSE)
pd <- import("pandas", convert=FALSE)

input <- "./write/pdum_6dpf_nuclei_with_raw.h5ad"

adata <- sc$read_h5ad(input)
csc_raw <- py_to_r(adata$layers["raw"]$tocsc())
csc_data <- py_to_r(adata$X$tocsc())
distances <- py_to_r(adata$obsp["distances"]$tocsc())
# save differential gene expression for later
scores <- py_to_r(pd$DataFrame(adata$uns["rank_genes_groups"]$scores))
logfoldchanges <- py_to_r(pd$DataFrame(adata$uns["rank_genes_groups"]$logfoldchanges))
pvals <- py_to_r(pd$DataFrame(adata$uns["rank_genes_groups"]$pvals))
names <- py_to_r(pd$DataFrame(adata$uns["rank_genes_groups"]$names))

adata <- py_to_r(adata)
# save the raw data in the counts slot
counts <- t(csc_raw)
colnames(counts) <- adata$obs_names$to_list()
rownames(counts) <- adata$var_names$to_list()

# save the normalised data in the data slot
data <- t(csc_data)
colnames(data) <- adata$obs_names$to_list()
rownames(data) <- adata$var_names$to_list()

# create the Seurat object and add the counts/normalised counts
seurat <- CreateSeuratObject(counts)
seurat <- SetAssayData(seurat, slot = "data", new.data = data, assay = "RNA")
seurat <- AddMetaData(seurat, adata$obs)

# add UMAP
embedding <- adata$obsm["X_umap"]
rownames(embedding) <- adata$obs_names$to_list()
colnames(embedding) <- c("umap_1", "umap_2")
seurat[["umap"]] <- CreateDimReducObject(embedding, key = "umap_")

# add PCA
embedding <- adata$obsm["X_pca"]
rownames(embedding) <- adata$obs_names$to_list()
colnames(embedding) <- paste("pca", seq(dim(embedding)[2]), sep = "_")
seurat[["pca"]] <- CreateDimReducObject(embedding, key = "pca_", loadings = adata$varm["PCs"])

# copy neighbours
graph.name <- paste("RNA", adata$uns["neighbors"]["params"]$method, sep = "_")
seurat@graphs[graph.name] <- distances

# copy differentially expressed genes
seurat@misc[["scores"]] <- scores
seurat@misc[["logfoldchanges"]] <- logfoldchanges
seurat@misc[["pvals"]] <- pvals
seurat@misc[["names"]] <- names

# DimPlot(seurat, group.by = "leiden") + ggtitle("SN005 in Seurat!")
name <- strsplit(input, "h5ad")[[1]][1]
seurat_name <- paste(name, "h5Seurat", sep = "")
SeuratDisk::SaveH5Seurat(seurat, seurat_name)

saveRDS(seurat, paste(name, "RDS", sep = ""))
