library(Seurat)
library(ggplot2)

object <- readRDS("/g/arendt/npapadop/repos/pdum_analysis/nuclei-integration/outs/2020-10-23/SN001_to_SN004/seurat_objects_precautionarysaves/qc_4nuclei.RDS")

# Set the default assay, in case it has wandered
DefaultAssay(object) <- "RNA"

# Run SCTransform to normalize the data, then do the rest of the standard Seurat workflow
object <- SCTransform(object, conserve.memory = T)
object <- RunPCA(object, verbose = T, assay = "SCT", npcs = 200)
object <- RunUMAP(object, assay = "SCT", dims = 1:200, min.dist = 0.1, metric = "cosine", verbose = T)
# object <- FindNeighbors(object, dims = 1:200, k.param = 20, verbose = T)
# object <- FindClusters(object, resolution = 20, algorithm = 4, verbose = T, method = "igraph")

# Save out the new identities, make sure they are active
object[["goodgenes_sct_leiden_res20"]] <- Idents(object)
Idents(object) <- "goodgenes_sct_leiden_res20"

saveRDS(object, "/g/arendt/npapadop/repos/pdum_analysis/nuclei-integration/outs/2020-10-23/SN001_to_SN004/seurat_objects_precautionarysaves/sct_4nuclei.RDS")
