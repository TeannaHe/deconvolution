#library("devtools");
#install_github("Danko-Lab/BayesPrism/BayesPrism")

if (!require("devtools")) install.packages("devtools")
devtools::install_github("Danko-Lab/BayesPrism/BayesPrism",force=TRUE)

####################################################################
#### test data ###
#dataPath = '/mpathd/users/jiaying/Project/deconvolution/BayesPrism-example'
#setwd(dataPath)
#load('tutorial.gbm.rdata')
#ls()
#[1] "bk.dat"            "cell.state.labels" "cell.type.labels"        "sc.dat"

#prism <- new.prism(reference = sc.dat,input.type = "count.matrix",cell.type.labels = cell.type.labels,cell.state.labels = cell.state.labels,key = NULL,mixture = bk.dat,outlier.cut = 0.01,outlier.fraction = 0.1,pseudo.min = 1e-8)

####################################################################
library(BayesPrism)

inputDataPath = '/mpathd/users/jiaying/Project/deconvolution/seuratObj-from-Wing'
outputDataPath = '/mpathd/users/jiaying/Project/deconvolution/Deconvolution-seuratObj-from-Wing/BayesPrism'
setwd(inputDataPath)

### load the joined count layer
seuratObj1_ref <- readRDS("seuratObj1_ref.rds")
#seuratObj2_ref <- readRDS("seuratObj2_ref.rds")
#seuratObj_combined_ref <- readRDS("seuratObj_combined_ref.rds")
### load bulk rna data
bk_data <- read.csv('RSEM.geneMerged',sep='\t',row.names = 1)
# 简单的基因名清理函数
simple_clean <- function(x) {
	  make.names(x, unique = TRUE)  # R 标准的名称格式化
}
# 清理基因名
rownames(seuratObj1_ref) <- simple_clean(rownames(seuratObj1_ref))
#rownames(seuratObj2_ref) <- simple_clean(rownames(seuratObj2_ref))
#rownames(seuratObj_combined_ref) <- simple_clean(rownames(seuratObj_combined_ref))
rownames(bk_data) <- simple_clean(rownames(bk_data))
### common genes get 
commonGenes <- intersect(rownames(seuratObj1_ref), rownames(bk_data))
seuratObj1_ref_common = seuratObj1_ref[commonGenes,,drop=FALSE]
#seuratObj2_ref_common = seuratObj2_ref[commonGenes,,drop=FALSE]
#seuratObj_combined_ref_common = seuratObj_combined_ref[commonGenes,,drop=FALSE]
bk_data_common <- bk_data[commonGenes, , drop = FALSE]
## change the sparse data to dense data
ref_matrix <- t(as.matrix(seuratObj1_ref_common))
#ref_matrix <- t(as.matrix(seuratObj2_ref_common))
#ref_matrix <- t(as.matrix(seuratObj_combined_ref_common))
bulk_matrix <- t(as.matrix(bk_data_common))
# 使用简单的数字作为基因名（避免任何字符问题）
gene_ids <- as.character(1:ncol(ref_matrix))
colnames(ref_matrix) <- gene_ids
colnames(bulk_matrix) <- gene_ids
### 确保数据类型
storage.mode(ref_matrix) <- "double"
storage.mode(bulk_matrix) <- "double"
# 最终验证
cat("Final dimensions:\n")
cat("Reference:", dim(ref_matrix), "(cells × genes)\n")
cat("Bulk:", dim(bulk_matrix), "(samples × genes)\n")
cat("Genes match:", all(colnames(ref_matrix) == colnames(bulk_matrix)), "\n")
## celltype
celltype1Df <- read.csv('/mpathd/users/jiaying/Project/deconvolution/Deconvolution-seuratObj-from-Wing/scaden/ref1/ref1_celltypes_with_cellIDs.csv',row.names=1)
celltype2Df <- read.csv('/mpathd/users/jiaying/Project/deconvolution/Deconvolution-seuratObj-from-Wing/scaden/ref2/ref2_celltypes_with_cellIDs.csv',row.names=1)
celltype_combined_Df <- read.csv('/mpathd/users/jiaying/Project/deconvolution/Deconvolution-seuratObj-from-Wing/scaden/ref_combined/ref_combined_celltypes_with_cellIDs.csv',row.names=1)
celltype <- as.character(celltype1Df$celltype_Wing)
celltype <- as.character(celltype2Df$celltype_Wing)
celltype <- as.character(celltype_combined_Df$celltype_Wing)

cat("Creating prism object with numeric gene names...\n")

### reference：cells × genes, numeric matrix
### mixture：samples × genes, numeric matrix
### 行列名都是 character
### cell.type.labels 长度 = cells
prism <- new.prism(reference = ref_matrix,
		   input.type = "count.matrix",
		   cell.type.labels = celltype,
		   cell.state.labels = celltype,
		   key = NULL,
		   mixture = bulk_matrix,
		   outlier.cut = 0.01,
		   outlier.fraction = 0.1,
		   pseudo.min = 1e-8        # 默认为极小值，避免 exact zeros
		   )

# 运行 BayesPrism 反卷积
bp.res <- run.prism(prism = prism, 
		    n.cores = 60)

# 获取后验均值的细胞类型比例（最常用）
celltype_fractions <- get.fraction(bp.res,
				   which.theta = "final",
				   state.or.type = "type")

# 查看结果
head(celltype_fractions)

write.csv(celltype_fractions,paste(outputDataPath,'ref1_bayesprism.csv',sep='/'),row.names=TRUE)
write.csv(celltype_fractions,paste(outputDataPath,'ref2_bayesprism.csv',sep='/'),row.names=TRUE)
write.csv(celltype_fractions,paste(outputDataPath,'ref_combined_bayesprism.csv',sep='/'),row.names=TRUE)
