library(flowCore)
library(flowWorkspace)
library(Seurat)
library(ggplot2)
library(tidyverse)
library(dplyr)
library(FlowSOM)
library(reshape2)
library(pheatmap)
library(wadeTools)

#Step 0- Import Seurat object
proj_base = "C:/Users/jhnoll/Box Sync/3 PhD Penn/2 Thesis/1 Projects/JHN_105_Luca_FlowSOM/Revisions"
#julia(home) or jhnoll (work)
int_base = tight(proj_base,"/intermediate_objects")  # Path for intermediate files
fig_base = tight(proj_base,"/figures") 

setwd(int_base)
seurat.integrated <- readRDS(file = "seurat_integrated.rds")  # Load Seurat object


#Step 1- Run FlowSOM
setwd(proj_base)

set.seed(0)
fSOM.15 <- FlowSOM(
  t(as.matrix(seurat.integrated@assays$flow$data)), 
  compensate = FALSE,
  transform = FALSE,
  scale = FALSE,
  nClus = 15)

seurat.integrated[["FlowSOM_clusters"]] <- as.character(GetClusters(fSOM.15))
seurat.integrated[["FlowSOM_metaclusters_15"]] <- GetMetaclusters(fSOM.15)

setwd(fig_base)
DimPlot(seurat.integrated, group.by = "FlowSOM_metaclusters_15",split.by = "FlowSOM_metaclusters_15", pt.size=0.5, label=TRUE)
ggsave("UMAP_FLowSOM.pdf", width=8, height=6)
DimPlot(seurat.integrated, group.by = "FlowSOM_metaclusters_15", split.by ="time", label=TRUE, ncol=5)
ggsave("UMAP_FLowSOM_byTime.pdf", width=8, height=6)

setwd(int_base)
saveRDS(fSOM.15, file="All_fSOM.15.RDS")

#get cluster proportions
fSOM.15_cluster_proportions <- seurat.integrated@meta.data %>% 
  group_by(SampleName, FlowSOM_metaclusters_15) %>% 
  summarise(n = n()) %>%
  mutate(freq = n / sum(n))
levels(fSOM.15_cluster_proportions$FlowSOM_metaclusters_15) <- paste0("fSOM.15_cluster", levels(fSOM.15_cluster_proportions$FlowSOM_metaclusters_15))

fSOM.15_cluster_proportions <- dcast(fSOM.15_cluster_proportions, SampleName~FlowSOM_metaclusters_15, value.var="freq")
fSOM.15_cluster_proportions[is.na(fSOM.15_cluster_proportions)] <- 0

setwd(int_base)
saveRDS(fSOM.15_cluster_proportions, file="fSOM.15_cluster_proportions.RDS")

#get cluster MFI

fSOM.15_cluster_MFI <- GetMetaclusterMFIs(fSOM.15, colsUsed = FALSE, prettyColnames = FALSE)
pheatmap(fSOM.15_cluster_MFI)
saveRDS(fSOM.15_cluster_MFI, file="fSOM.15_cluster_MFI.RDS")
fSOM.15_cluster_MFI <- readRDS(file="fSOM.15_cluster_MFI.RDS")

fSOM.15_cluster_MFI_scaled <-scale(fSOM.15_cluster_MFI)
pheatmap(fSOM.15_cluster_MFI_scaled, cluster_rows = FALSE)
pheatmap(fSOM.15_cluster_MFI_scaled)

