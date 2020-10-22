library(Seurat)
library(ggplot2)
# library(future)
# 
# plan("multiprocess", workers = 16)
# options(future.globals.maxSize = 10000 * 1024^2)

# # read object that contains all six datasets we are interested in and split by sample ID
# slist <- readRDS("/g/arendt/Phil/Platynereis_dumerilii/34_LIbrary_Merging_Factory_ft_Sept2020_revolutions/outs/seurat_objects_precautionarysaves/list_of_seuratobjects_tidied_objects.rds")
# platy.list <- SplitObject(slist[[4]], split.by = "sampleID")
# rm(slist)

# run SCTransform for each dataset and SAVE the object. This is the part that doesn't work on
# Seneca because of memory constraints.
# for (i in 1:length(platy.list)) {
#     printf("dataset: %s", unique(platy.list[[i]]@meta.data$sampleID))
#     platy.list[[i]] <- SCTransform(platy.list[[i]], verbose = FALSE)
#     name <- unique(platy.list[[i]]@meta.data$sampleID)
#     save_as <- paste("/g/arendt/npapadop/data/single_cell/seurat_integrate/", name, ".RDS", sep="")
#     saveRDS(platy.list[[i]], save_as)
# }

setwd("/g/arendt/npapadop/data/single_cell/seurat_integrate")
platy.list <- c()
platy.list[[1]] <- readRDS("./SC105.RDS")
platy.list[[2]] <- readRDS("./SC106.RDS")
platy.list[[3]] <- readRDS("./SC107.RDS")
platy.list[[4]] <- readRDS("./SC108.RDS")
platy.list[[5]] <- readRDS("./SN003.RDS")
platy.list[[6]] <- readRDS("./SN004.RDS")

# platy.features <- SelectIntegrationFeatures(object.list = platy.list, nfeatures = 6000)
# saveRDS(platy.features, "/g/arendt/npapadop/data/single_cell/seurat_integrate/platy_features.RDS")
platy.features <- readRDS("./platy_features.RDS")
print("Calculated platy features")
platy.list <- PrepSCTIntegration(object.list = platy.list, anchor.features = platy.list,verbose = TRUE)
saveRDS(platy.list, "/g/arendt/npapadop/data/single_cell/seurat_integrate/platy_list_integrated.RDS")
print("Prepared SCT integration")

platy.anchors <- FindIntegrationAnchors(object.list = platy.list, normalization.method = "SCT", 
                                        anchor.features = platy.features, verbose = FALSE)
saveRDS(platy.anchors, "/g/arendt/npapadop/data/single_cell/seurat_integrate/platy_anchors.RDS")
print("Found anchors")
platy.integrated <- IntegrateData(anchorset = platy.anchors, normalization.method = "SCT", 
                                  verbose = FALSE)
saveRDS(platy.integrated, "/g/arendt/npapadop/data/single_cell/seurat_integrate/platy_integrated.RDS")
print("Integrated data")

platy.integrated <- RunPCA(platy.integrated, verbose = FALSE)
platy.integrated <- RunUMAP(platy.integrated, dims = 1:50)
saveRDS(platy.integrated, "/g/arendt/npapadop/data/single_cell/seurat_integrate/platy_integrated_reduced.RDS")
print("Calculated PCA and UMAP")
