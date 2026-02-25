# 2ndLine_CAR_LBCL

Code for unbiased analysis of flow cytometry data 

**1_FlowJoExcel** 

Import FCS files from FlowJo.
Apply an asinh transformation (adjust cofactor as needed).
Convert to Seurat for Clustering & UMAP

**2_UMAP_visualization**
   
Normalize, scale, and perform PCA.
Run UMAP for visualization.
FlowSOM Clustering & Cluster Analysis

**3_FlowSOM** 
   
Compare cluster abundances across conditions.
