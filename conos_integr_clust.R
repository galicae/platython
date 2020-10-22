library(Seurat)
library(SeuratWrappers)
library(conos)
library(ggplot2)
# library(future)
# 
# plan("multiprocess", workers = 16)
# options(future.globals.maxSize = 10000 * 1024^2)

# read object that contains all six datasets we are interested in and split by sample ID
slist <- readRDS("/g/arendt/Phil/Platynereis_dumerilii/34_LIbrary_Merging_Factory_ft_Sept2020_revolutions/outs/seurat_objects_precautionarysaves/list_of_seuratobjects_tidied_objects.rds")
platy.list <- SplitObject(slist[[4]], split.by = "sampleID")
rm(slist)

for (i in 1:length(platy.list)) {
    printf("dataset: %s", unique(platy.list[[i]]@meta.data$sampleID))
    platy.list[[i]] <- NormalizeData(platy.list[[i]]) %>% FindVariableFeatures() %>% ScaleData() %>% 
      RunPCA(verbose = FALSE)
    name <- unique(platy.list[[i]]@meta.data$sampleID)
    save_as <- paste("/g/arendt/npapadop/data/single_cell/seurat_integrate/conos_", name, ".RDS", sep="")
    saveRDS(platy.list[[i]], save_as)
}

setwd("/g/arendt/npapadop/data/single_cell/seurat_integrate")
# platy.list <- c()
# platy.list[[1]] <- readRDS("./SC105.RDS")
# platy.list[[2]] <- readRDS("./SC106.RDS")
# platy.list[[3]] <- readRDS("./SC107.RDS")
# platy.list[[4]] <- readRDS("./SC108.RDS")
# platy.list[[5]] <- readRDS("./SN003.RDS")
# platy.list[[6]] <- readRDS("./SN004.RDS")

platy.con <- Conos$new(platy.list)
platy.con$buildGraph(k = 15, k.self = 5, space = "PCA", ncomps = 30, n.odgenes = 2000,
                     matching.method = "mNN", metric = "angular", score.component.variance = TRUE, verbose = TRUE)
saveRDS(platy.con, "./conos_graph.RDS")

plotComponentVariance(platy.con, space='PCA')

platy.con$findCommunities()
saveRDS(platy.con, "./conos_graph_communities.RDS")
platy.con$embedGraph()
saveRDS(platy.con, "./conos_graph_communities_embed.RDS")
platy <- as.Seurat(platy.con)
saveRDS(platy, "./conos_seurat.RDS")
DimPlot(platy, reduction = "largeVis", group.by = "sampleID")

FeaturePlot(platy, c("DN216275-c3-g2 OPN4", "DN220219-c0-g1 FOPNL",
                     "DN213002-c0-g1 OPN5", "DN229588-c1-g1 OPN5",
                     "DN220613-c1-g2 OPN4", "DN197517-c1-g3 OPN4"),
            reduction = "largeVis")

saveRDS(platy, "./conos_seurat.RDS")



