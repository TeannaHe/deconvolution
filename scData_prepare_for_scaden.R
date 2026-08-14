library(MuSiC)
library(Biobase)
library(SingleCellExperiment)
library(Seurat)
library(edgeR)
library(Biobase)
library(Matrix)

#export R_MAX_MEM_SIZE=240G
#export R_MAX_PPSIZE=500000

## install.packages("ggplot2", dependencies = TRUE)
## install devtools if necessary
#install.packages('devtools')
## install the MuSiC package
#devtools::install_github('xuranw/MuSiC')
#install.packages(c("digest","Matrix","ggplot2","cowplot","patchwork"))
#install.packages("ellipsis")

scadenPath <- '/mpathd/users/jiaying/Project/deconvolution/Deconvolution-seuratObj-from-Wing/scaden'
dataPath <- '/mpathd/users/jiaying/Project/deconvolution/seuratObj-from-Wing'
setwd(dataPath)

#### load seurat objects
#seuratObj1 <- readRDS("seuratObj1_Wing_Annotated.rds")
#seuratObj2 <- readRDS("seuratObj2_cleaned_Wing_Annotated.rds")
#seuratObj_combined <- readRDS("seuratObj_combined_Wing_Annotated.rds")

### load the joined count layer
seuratObj1_ref <- readRDS("seuratObj1_ref.rds")
seuratObj2_ref <- readRDS("seuratObj2_ref.rds")
seuratObj_combined_ref <- readRDS("seuratObj_combined_ref.rds")

commonGenes_ref1 <- readLines("commonGenes_ref1.txt")

seuratObj1_ref_common_genes = seuratObj1_ref[commonGenes_ref1,]
seuratObj2_ref_common_genes = seuratObj2_ref[commonGenes_ref1,]
seuratObj_ref_combined_common_genes = seuratObj_combined_ref[commonGenes_ref1,]

write.table(seuratObj1_ref_common_genes, paste(scadenPath,"ref1_counts.txt",sep='/'), sep="\t", row.names=TRUE, col.names=TRUE, quote=FALSE)
write.table(seuratObj2_ref_common_genes, paste(scadenPath,"ref2_counts.txt",sep='/'), sep="\t", row.names=TRUE, col.names=TRUE, quote=FALSE)
write.table(seuratObj_ref_combined_common_genes, paste(scadenPath,"ref_combined_counts.txt",sep='/'), sep="\t", row.names=TRUE, col.names=TRUE, quote=FALSE)

#### create the sce reference objects for MuSiC
#seuratObj1@meta.data$celltype_Wing <- Idents(seuratObj1)
#seuratObj2@meta.data$celltype_Wing <- Idents(seuratObj2)
#seuratObj_combined@meta.data$celltype_Wing <- Idents(seuratObj_combined)
#
#ref1_sc_meta <- seuratObj1@meta.data
#ref1_pheno <- ref1_sc_meta[, c("celltype_Wing","orig.ident"), drop=FALSE]
#
#ref2_sc_meta <- seuratObj2@meta.data
#ref2_pheno <- ref2_sc_meta[, c("celltype_Wing","orig.ident"), drop=FALSE]
#
#ref_combined_sc_meta <- seuratObj_combined@meta.data
#ref_combined_pheno <- ref_combined_sc_meta[, c("celltype_Wing","orig.ident"), drop=FALSE]
#
#write.csv(ref1_pheno, paste(scadenPath,"ref1_celltypes_with_cellIDs.csv",sep='/'), row.names = TRUE)
#write.csv(ref2_pheno, paste(scadenPath,"ref2_celltypes_with_cellIDs.csv",sep='/'), row.names = TRUE)
#write.csv(ref_combined_pheno, paste(scadenPath,"ref_combined_counts_with_cellIDs.csv",sep='/'), row.names = TRUE)

