rm(list = ls())
setwd('/path/working/Celltype7_Bulk87_wild16_domWT71_Sample3_Scissor/')
options(mc.cores = 16)
library(Seurat)
library(Scissor)
library(ggplot2)
library(tidyverse)

outdir = './'
pro = 'Celltype7_Sample87_wild16_domWT71_Sample3_Scissor_alpha0.3'
rds = 'sample10_ASG_MPSG_celltype11_celltypeMerge7.rds'

sc = readRDS(rds)
dim(sc)
head(sc@meta.data)
colnames(sc@meta.data)

sc = subset(sc, Sample %in% c('D_L5D3', 'D_L5D5', 'W_L5D5'))
table(sc$CellType, sc$sample)


## 加载bulk_dataset表达矩阵
bulk_dataset = read.csv('../Bmor_bulk168_logCPM_matrix.csv', header = T, row.names = 1)
dim(bulk_dataset)
head(bulk_dataset)
tail(bulk_dataset)
length(colnames(bulk_dataset))

any(duplicated(colnames(bulk_dataset)))
colnames(bulk_dataset)[duplicated(colnames(bulk_dataset))]
colnames(bulk_dataset)[str_detect(colnames(bulk_dataset), '\\.1$')]  ## 如果有重复的样本ID，在转 CPM 时，第二个样本ID的后面会加
bulk_dataset = as.matrix(bulk_dataset) ## 将其转成matrix


# 转置矩阵，使样本在行（PCA要求样本在行）
pca_res <- prcomp(t(bulk_dataset), scale. = TRUE)
pca_df <- as.data.frame(pca_res$x)
head(pca_df)
pca_df$Sample <- rownames(pca_df)

# 可视化（PC1 vs PC2）
library(ggplot2)
ggplot(pca_df, aes(x = PC1, y = PC2 , label = Sample))+
geom_point(size = 3) +
  geom_text(vjust = -1.2, size = 2.5) +
  theme_minimal() +
  labs(title = "PCA of Batch-Corrected CPM",
       x = paste0("PC1 (", round(summary(pca_res)$importance[2,1] * 100, 1), "% variance)"),
       y = paste0("PC2 (", round(summary(pca_res)$importance[2,2] * 100, 1), "% variance)")) +
 stat_ellipse( type = "norm", linetype = 2)
 
 
## 加载bulk RNA的表型数据
bulk_phen = read.csv('./bulkRNA_Sample87_wild16_domWT71.csv', header = T, row.names = 1)
dim(bulk_phen)
head(bulk_phen)

## B. mandarina 为野蚕, 设置为0   。 B. mori 为家蚕，设置为1
bulk_phen$State = ifelse(bulk_phen$Species == 'B. mandarina', 0, 1)  
table(bulk_phen$State)
head(bulk_phen)
write.csv(bulk_phen, file = 'bulkRNA_Sample87_wild16_domWT71_state.csv', quote = F)

## 将bulk_dataset 与 bulk_phen的样本数调成一致
if (all(colnames(bulk_dataset) == rownames(bulk_phen))) {
    print('bulk dataset 与 bulk survival 一致 ！！！')
} else {
    stop('bulk dataset 与 bulk survival 不一致,请检查数据 ！！！')
}

## 把 phenotype 制作成一个向量，向量的名字是样本id, 对应的是 0 或 1
head(bulk_phen)
phenotype = bulk_phen$State
names(phenotype) = rownames(bulk_phen)
head(phenotype)
tag <- c('B. mandarina', 'B. mori')

## alpha = 0.3 
if (all(colnames(bulk_dataset) == names(phenotype))) {
  print("bulk_dataset and phenotype dimensions are compatible.")
  print("Starting Scissor...")
    # bulk_dataset <- as.matrix(bulk_dataset)
    infos4 <- Scissor(bulk_dataset, sc, phenotype, tag = tag, alpha = 0.3, 
                 family = "binomial", Save_file = "Celltype7_Sample87_wild16_domWT71_Sample3_Scissor_alpha0.3.RData")
  
   print("Scissor process completed successfully.")
 } else {
   stop("Error: Dimensions of bulk_dataset and phenotype do not match. Scissor cannot proceed.")
 }
 
 ## in which 1 stand for Scissor+ cells and 2 stand for Scissor- cells.
Scissor_select <- rep('Backgroud', ncol(sc))
names(Scissor_select) <- colnames(sc)
Scissor_select[infos4$Scissor_pos] <- 'Scissor_pos'
Scissor_select[infos4$Scissor_neg] <- 'Scissor_neg'
sc <- AddMetaData(sc, metadata = Scissor_select, col.name = "scissor")
print('sc is done !!!')

myColor = c('grey','indianred1','royalblue')
names(myColor) = c('Backgroud', 'Scissor_pos', 'Scissor_neg')

p1 = DimPlot(sc, reduction = 'umap', group.by = 'scissor', 
             cols = myColor, 
             pt.size = 1, 
             order = c('Scissor_pos','Scissor_neg'))
p1
ggsave(p1, file = 'Celltype7_Sample87_wild16_domWT71_Sample3_Scissor_alpha0.3.pdf')

print('umap is done !!!')
saveRDS(sc, file = 'Celltype7_Sample87_wild16_domWT71_Sample3_Scissor_alpha0.3.rds')
save.image(file = 'Celltype7_Sample87_wild16_domWT71_Sample3_Scissor_image_alpha0.3.Rdata')