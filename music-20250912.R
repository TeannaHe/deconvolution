library(MuSiC)
library(Biobase)
library(SingleCellExperiment)
library(Seurat)
library(edgeR)
library(Biobase)
library(Matrix)

## install.packages("ggplot2", dependencies = TRUE)
## install devtools if necessary
#install.packages('devtools')
## install the MuSiC package
#devtools::install_github('xuranw/MuSiC')
#install.packages(c("digest","Matrix","ggplot2","cowplot","patchwork"))
#install.packages("ellipsis")

refPath <- '/mpathd/users/jiaying/Project/deconvolution/refForRNASeqDeconvolution'
dataPath <- '/mpathd/users/jiaying/Project/deconvolution/MuSiC'
setwd(dataPath)

#################################################################################################
#### test data ###
### bulk RNASeq input
#GSE50244.bulk.eset = readRDS('GSE50244bulkeset.rds')
### sc RNASeq input
#EMTAB.sce = readRDS('EMTABsce_healthy.rds')
### bulk expression matrix
#bulk.mtx = exprs(GSE50244.bulk.eset)
## Estimate cell type proportions
#Est.prop.GSE50244 = music_prop(bulk.mtx = bulk.mtx, sc.sce = EMTAB.sce, clusters = 'cellType',samples = 'sampleID', select.ct = c('alpha', 'beta', 'delta', 'gamma', 'acinar', 'ductal'), verbose = F)
#################################################################################################
## dataInput single cell data ##
seuratObj1 <- readRDS(paste(refPath,'dataset1_refForDeconvolution-20250912.rds',sep='/'))
seuratObj2 <- readRDS(paste(refPath,'dataset2-refForDeconvolution.rds',sep='/'))

################################################################################################
## bulk RNASeq data input ##
bulkRNASeq <- read.csv('RSEM.geneMerged',sep='\t',row.names = 1)

## bulk meta input ##
bulk_sample_meta <- read.csv('bulkMeta.csv',sep='\t',row.names=1)
############################################################
## CPM 计算 ##
# bulk RNASeq data 行基因 列样本
keep_bulk_gene <- rowSums(bulkRNASeq) > 0
bulk_counts_filt <- bulkRNASeq[keep_bulk_gene, , drop=FALSE]
cpm_bulk <- cpm(bulk_counts_filt)

# sc：从 Seurat v5 取原始counts再转CPM
seuratObj <- seuratObj1
seuratObj <- seuratObj2

sc_counts <- GetAssayData(seuratObj, assay="RNA", slot="counts")
cpm_sc <- cpm(sc_counts)

############################################################
## overlap gene get ##
commonGenes <- intersect(rownames(cpm_sc), rownames(cpm_bulk))
length(commonGenes)
#[1] 16464
## 根据overlap gene 去除subset
cpm_sc_use <- cpm_sc[commonGenes, ,drop=FALSE]
cpm_bulk_use <- cpm_bulk[commonGenes, ,drop=FALSE]

###########################################################
#构建 MuSiC 的 ExpressionSet
# sc ExpressionSet ##
# 获取 meta 信息,构建 phenoData：只保留 cell_type 和 subject
sc_meta <- seuratObj@meta.data
# 子集顺序要与cpm_sc_use列顺序一致
sc_meta_use <- sc_meta[colnames(cpm_sc_use), , drop=FALSE]
pheno <- sc_meta_use[, c("celltype20250912","orig.ident"), drop=FALSE]# dataset1
pheno <- sc_meta_use[, c("celltype_joy20250910","orig.ident"), drop=FALSE]# dataset2
rownames(pheno) <- colnames(cpm_sc_use)

sce <- SingleCellExperiment(assays = list(counts = as.matrix(cpm_sc_use)),  # CPM 或 TPM
			    colData = pheno
)

# 构建 bulk ExpressionSet（按 cohort 分组更灵活）
# 假设 bulk_sample_meta 存在，行名为列名(samples)
bulk_sample_meta <- bulk_sample_meta[colnames(cpm_bulk_use), , drop=FALSE]
bulk_eset <- ExpressionSet(assayData = as.matrix(cpm_bulk_use),
		       	   phenoData = AnnotatedDataFrame(bulk_sample_meta)
)

# 运行 MuSiC
# 直接估计比例
res <- music_prop(bulk.eset = bulk_eset,
		  bulk.mtx  = as.matrix(exprs(bulk_eset)),  # 需要手动传 bulk 表达矩阵
		  sc.sce   = sce,
#		  clusters  = "celltype20250912",#dataset1
		  clusters  = "celltype_joy20250910",#dataset2
		  samples   = "orig.ident",
		  markers   = NULL,         # NULL 表示 MuSiC 不自动选 marker
		  normalize = FALSE,        # 我们已用 CPM/TPM，不再 normalize
		  verbose = TRUE)

# Est.prop.weighted 是加权估计的比例：行=样本，列=细胞类型
prop_mat <- as.data.frame(res$Est.prop.weighted)
prop_mat$sample <- rownames(prop_mat)
prop_mat[is.na(prop_mat)] <- 0

# 2. 保存为 CSV 文件
write.csv(prop_mat, file = "MuSiC_prop_mat_dataset1-20250912.csv", row.names = TRUE)
write.csv(prop_mat, file = "MuSiC_prop_mat_dataset2-20250912.csv", row.names = TRUE)
