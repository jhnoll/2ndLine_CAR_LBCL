# Load required libraries ----
library(flowCore)        # Handling flow cytometry data
library(flowWorkspace)   # Flow cytometry data analysis and visualization
library(Seurat)          # Single-cell data analysis toolkit
library(Matrix)          # Handling matrix objects
library(ggplot2)         # Visualization tool
library(tidyverse)       # Data manipulation and visualization
library(dplyr)           # Data manipulation
library(gtools)          # Miscellaneous functions for data analysis
library(wadeTools)       # Tools specific to flow cytometry analysis
library(gridExtra)       # Grid graphics, used for combining plots


# Step 0 - Import Matrix ----
# Define project base directory for file paths and set working directory.
# Adjust the paths for home (julia) or work (jhnoll) computer.
proj_base = "C:/Users/jhnoll/Box Sync/3 PhD Penn/2 Thesis/1 Projects/JHN_105_Luca_FlowSOM/Revisions"
int_base = tight(proj_base,"/intermediate_objects")  # Path for intermediate files
fig_base = tight(proj_base,"/figures") 

setwd(int_base)  # Set working directory to project base

# Load transformed data matrix and metadata from previous steps
transformed_data.t <- readRDS(file = "flowMatrix_transformed.rds")

metadata <- readRDS(file = "metadata.rds")


# Step 1 - Create Seurat Object ----
# Create a Seurat object using the flow matrix and metadata.
# This object will store flow cytometry data for analysis and visualization.
transformed_data.t[is.na(transformed_data.t)] <- 0

seurat.concat <- CreateSeuratObject(counts = transformed_data.t, data=transformed_data.t, assay="flow", meta.data = metadata)
seurat.concat[["all.cells"]] <- "Cell"  # Add a new metadata column to indicate all cells are included


# Step 2 - Scale and integrate Data ----
seurat.concat$time <- ifelse(grepl("Apheresis", seurat.concat$SampleName), "Apheresis",
                      ifelse(grepl("Day 7", seurat.concat$SampleName), "D7",
                      ifelse(grepl("D28", seurat.concat$SampleName), "D28", NA)))



DefaultAssay(seurat.concat) <- "flow"

all.features <- rownames(seurat.concat)

anchor.features <- c(
  "Comp.BUV395.A....CD3",
  "Comp.BV510.A....CD4",
  "Comp.BV605.A....CD8"
)

obj.list <- SplitObject(seurat.concat, split.by = "time")

max.cells <- 25000  # or even 20k

obj.list <- lapply(obj.list, function(x) {
  if (ncol(x) > max.cells) {
    set.seed(1)
    x <- subset(x, cells = sample(colnames(x), max.cells))
  }
  x
})


obj.list <- lapply(obj.list, function(x) {
  DefaultAssay(x) <- "flow"
  x <- ScaleData(x, features = all.features, verbose = FALSE)
  x <- RunPCA(
    x,
    features = all.features,
    npcs = 10,          # up to 10 PCs from your 12 markers
    verbose = FALSE
  )
  x
})


anchors <- FindIntegrationAnchors(
  object.list = obj.list,
  anchor.features = anchor.features, 
  reduction = "rpca",
  dims = 1:5,                         # must be ≤ npcs (10 here)
  verbose = FALSE
)

seurat.integrated <- IntegrateData(
  anchorset = anchors,
  features  = all.features,
  dims      = 1:5,   # SAME as above, not default 1:30
  k.weight  = 10,    # lower because of the earlier anchor warning
  verbose   = FALSE
)

plan("sequential")  # no parallel workers
options(future.globals.maxSize = 10 * 1024^3)  # 10 GB
# or if you want no cap:
# options(future.globals.maxSize = Inf)

getOption("future.globals.maxSize")

DefaultAssay(seurat.integrated) <- "integrated"

seurat.integrated <- ScaleData(seurat.integrated, verbose = FALSE)
seurat.integrated <- RunPCA(seurat.integrated, npcs = 10, verbose = FALSE)
seurat.integrated <- RunUMAP(seurat.integrated, dims = 1:10)
seurat.integrated <- FindNeighbors(seurat.integrated, dims = 1:10)
seurat.integrated <- FindClusters(seurat.integrated, resolution = 0.3)

DimPlot(seurat.integrated)
FeaturePlot(seurat.integrated, features = rownames(seurat.integrated), reduction="umap", pt.size=1, min.cutoff = "q05", max.cutoff = "q95", ncol = 4)
DimPlot(seurat.integrated, split.by = "time")

setwd(int_base)
saveRDS(seurat.integrated, file="seurat_integrated.rds")


# Step 3 - Perform visualization and clustering ----
# Conduct PCA, find nearest neighbors, identify clusters, and perform UMAP for dimensionality reduction and visualization.

# Save UMAP plot as a PDF file.
setwd(fig_base)

DimPlot(seurat.integrated, reduction="umap", pt.size=1, label = TRUE, raster=TRUE)  # Generate UMAP plot
ggsave("UMAP.pdf", width=6, height=4) 
# Generate UMAP feature plot for individual markers.

rownames(seurat.integrated) <- sub(".*\\.\\.\\.\\.", "", rownames(seurat.integrated))


FeaturePlot(seurat.integrated, features = rownames(seurat.integrated), reduction="umap",raster = TRUE, pt.size=4, min.cutoff = "q05", max.cutoff = "q95", ncol = 4)
ggsave("UMAP_FeaturePlot.pdf", width=6*4*0.75, height=4*3*0.75)  # Save the UMAP feature plot


# Split the UMAP plot by "Time" for comparison across different timepoints.

seurat.integrated@meta.data$response <- ifelse(
  grepl(paste(c("8226", "8254", "8269", "8272", "8319", "8358", "8383", "8399", "8259", "8243", "8356"), collapse = "|"), 
        seurat.integrated@meta.data$SampleName), 
  "CR", 
  "PR"
)

seurat.integrated@meta.data$CRS <- ifelse(
  grepl(paste(c("8235","8269","8316","8385"), collapse = "|"), 
        seurat.integrated@meta.data$SampleName), 
  "NO_CRS", 
  "YES_CRS"
)

seurat.integrated@meta.data$CRS_level <- ifelse(
  grepl(paste(c("8202","8272","8361","8226","8386","8399"), collapse = "|"), 
        seurat.integrated@meta.data$SampleName), 
  "Grade2_3",   
  "Grade0_1"
)

seurat.integrated@meta.data$ICANS <- ifelse(
  grepl(paste(c("8222", "8272", "8356", "8361"), collapse = "|"), 
        seurat.integrated@meta.data$SampleName), 
  "YES_ICANS", 
  "NO_ICANS"
)

seurat.integrated@meta.data$time <- factor(
  seurat.integrated@meta.data$time,
  levels = c("Apheresis", "D7", "D28")
)

DimPlot(seurat.integrated, reduction="umap",group.by = "time", pt.size=1, split.by = "time")
ggsave("UMAP_Time.pdf", width=9*4*0.75, height=4.5*3*0.75)  # Save the UMAP feature plot
DimPlot(seurat.integrated, reduction = "umap", group.by = "response", pt.size=1, split.by = "response")
ggsave("UMAP_response.pdf", width=9*4*0.75, height=4.5*3*0.75)  # Save the UMAP feature plot


# Step 4 - Density Plot ----

# Prepare data for UMAP visualization with density plots.
setwd(fig_base)
dat <- data.frame(seurat.integrated@meta.data)
dat$UMAP1 <- seurat.integrated@reductions$umap@cell.embeddings[,1]  # UMAP dimension 1
dat$UMAP2 <- seurat.integrated@reductions$umap@cell.embeddings[,2]  # UMAP dimension 2


ggplot(dat, aes(x=UMAP1, y=UMAP2)) +
  geom_density_2d_filled(contour_var = "ndensity") +  # Add filled contour density
  geom_density_2d(linewidth = 0.25, colour = "black") +  # Add contour lines
  facet_wrap(~ time, nrow = 3) +  # Facet by Time and arrange into 2 rows
  scale_x_continuous(expand = c(0, 0)) +  # Adjust X-axis scale
  scale_y_continuous(expand = c(0, 0))  # Adjust Y-axis scale

ggsave("density_UMAP_time.pdf", width=20, height=30, limitsize = FALSE)  # Save density plot


ggplot(dat, aes(x=UMAP1, y=UMAP2)) +
  geom_density_2d_filled(contour_var = "ndensity") +  # Add filled contour density
  geom_density_2d(linewidth = 0.25, colour = "black") +  # Add contour lines
  facet_wrap(~ response, nrow = 3) +  # Facet by Time and arrange into 2 rows
  scale_x_continuous(expand = c(0, 0)) +  # Adjust X-axis scale
  scale_y_continuous(expand = c(0, 0))  # Adjust Y-axis scale

ggsave("density_UMAP_response.pdf", width=20, height=20, limitsize = FALSE)  # Save density plot

ggplot(dat, aes(x=UMAP1, y=UMAP2)) +
  geom_density_2d_filled(contour_var = "ndensity") +  # Add filled contour density
  geom_density_2d(linewidth = 0.25, colour = "black") +  # Add contour lines
  facet_wrap(~ CRS, nrow = 3) +  # Facet by Time and arrange into 2 rows
  scale_x_continuous(expand = c(0, 0)) +  # Adjust X-axis scale
  scale_y_continuous(expand = c(0, 0))  # Adjust Y-axis scale

ggsave("density_UMAP_CRS.pdf", width=20, height=20, limitsize = FALSE)  # Save density plot

ggplot(dat, aes(x=UMAP1, y=UMAP2)) +
  geom_density_2d_filled(contour_var = "ndensity") +  # Add filled contour density
  geom_density_2d(linewidth = 0.25, colour = "black") +  # Add contour lines
  facet_wrap(~ CRS_level, nrow = 3) +  # Facet by Time and arrange into 2 rows
  scale_x_continuous(expand = c(0, 0)) +  # Adjust X-axis scale
  scale_y_continuous(expand = c(0, 0))  # Adjust Y-axis scale

ggsave("density_UMAP_CRS_level.pdf", width=20, height=20, limitsize = FALSE)  # Save density plot

ggplot(dat, aes(x=UMAP1, y=UMAP2)) +
  geom_density_2d_filled(contour_var = "ndensity") +  # Add filled contour density
  geom_density_2d(linewidth = 0.25, colour = "black") +  # Add contour lines
  facet_wrap(~ ICANS, nrow = 3) +  # Facet by Time and arrange into 2 rows
  scale_x_continuous(expand = c(0, 0)) +  # Adjust X-axis scale
  scale_y_continuous(expand = c(0, 0))  # Adjust Y-axis scale

ggsave("density_UMAP_ICANS.pdf", width=20, height=20, limitsize = FALSE)  # Save density plot

# Step 5 - Save and Load Intermediate Files ----
# Save the Seurat object to file for future use.
setwd(int_base)
saveRDS(seurat.integrated, file="seurat_integrated.rds")  # Save Seurat object

# If needed later, reload the Seurat object from file.
seurat.concat <- readRDS(file = "seurat_object.rds")  # Load Seurat object
