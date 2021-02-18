library(Seurat)
library(SeuratDisk)

dataset <- strsplit(snakemake@input[[1]], "\\.")[[1]][1]
tmp <- paste(dataset, "_tmp.h5seurat", sep="")
corrected <- paste(dataset, "_sct.h5seurat", sep="")
Convert(snakemake@input[[1]], tmp)
adata <- LoadH5Seurat(tmp)
adata <- SCTransform(adata, conserve.memory=TRUE)
SaveH5Seurat(adata, corrected)