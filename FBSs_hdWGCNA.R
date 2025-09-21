rm(list = ls())
setwd('/path/working/Celltype7_hdWGCNA/')

# single-cell analysis package
library(Seurat)
library(tidyverse)
library(cowplot)
library(patchwork)
library(WGCNA)
library(hdWGCNA)
theme_set(theme_cowplot())
set.seed(12345) # set random seed for reproducibility
enableWGCNAThreads(nThreads = 40) # optionally enable multithreading

outdir = './'
pro = 'sample10_ASG_MPSG_FBS'
rds = 'sample10_ASG_MPSG_celltype11_celltypeMerge7.rds'

# load the Zhou et al snRNA-seq dataset
seurat_obj <- readRDS(rds)
dim(seurat_obj)
head(seurat_obj@meta.data)

## 设置Seurat对象
# variable: use the genes stored in the Seurat object’s VariableFeatures.
# fraction: use genes that are expressed in a certain fraction of cells for in the whole dataset or in each group of cells, specified by group.by.
# custom: use genes that are specified in a custom list

seurat_obj <- SetupForWGCNA(
  seurat_obj,
  gene_select = "fraction", # the gene selection approach
  fraction = 0.05, # fraction of cells that a gene needs to be expressed in order to be included
  wgcna_name = "fraction_all" # the name of the hdWGCNA experiment
)


# optionally enable multithreading
enableWGCNAThreads(nThreads = 40)

seurat_obj <- MetacellsByGroups(
  seurat_obj = seurat_obj,
  group.by = c("sample", "celltype_merge"), # specify the columns in seurat_obj@meta.data to group by
  k = 60, # nearest-neighbors parameter
  min_cells = 100,
  max_shared = 40, # maximum number of shared cells between two metacells
  reduction = 'harmony', # select the dimensionality reduction to perform KNN on
  ident.group = 'celltype_merge' # set the Idents of the metacell seurat object
)

# normalize metacell expression matrix:
seurat_obj <- NormalizeMetacells(seurat_obj)
saveRDS(seurat_obj, file = paste0(outdir, pro, '_hdWGCNA_metacell.rds'))

seurat_obj <- SetDatExpr(
  seurat_obj,
  group_name = "FBSs", # the name of the group of interest in the group.by column
  group.by='celltype_merge', # the metadata column containing the cell type info. This same column should have also been used in MetacellsByGroups
  assay = 'RNA', # using RNA assay
  slot = 'data' # using normalized data
)

options(repr.plot.width = 8, repr.plot.height = 8)
# Test different soft powers:
seurat_obj <- TestSoftPowers(
  seurat_obj,
  networkType = 'signed' # you can also use "unsigned" or "signed hybrid"
)

# plot the results:
plot_list <- PlotSoftPowers(seurat_obj)

# assemble with patchwork
p1 = wrap_plots(plot_list, ncol=2)
print(p1)
ggsave(p1, file = paste0(outdir, pro, '_softPower_signed.pdf'), w = 8, h = 8)
ggsave(p1, file = paste0(outdir, pro, '_softPower_signed.png'), w = 8, h = 8, dpi = 600)


power_table <- GetPowerTable(seurat_obj)
head(power_table)

options(repr.plot.width = 8, repr.plot.height = 8)
# Test different soft powers:
seurat_obj <- TestSoftPowers(
  seurat_obj,
  networkType = 'unsigned' # you can also use "unsigned" or "signed hybrid"
)

# plot the results:
plot_list <- PlotSoftPowers(seurat_obj)

# assemble with patchwork
p1 = wrap_plots(plot_list, ncol=2)
print(p1)
ggsave(p1, file = paste0(outdir, pro, '_softPower_unsigned.pdf'), w = 8, h = 8)
ggsave(p1, file = paste0(outdir, pro, '_softPower_unsigned.png'), w = 8, h = 8, dpi = 600)

power_table <- GetPowerTable(seurat_obj)
head(power_table)


options(repr.plot.width = 8, repr.plot.height = 8)
# Test different soft powers:
seurat_obj <- TestSoftPowers(
  seurat_obj,
  networkType = 'signed hybrid' # you can also use "unsigned" or "signed hybrid"
)

# plot the results:
plot_list <- PlotSoftPowers(seurat_obj)

# assemble with patchwork
p1 = wrap_plots(plot_list, ncol=2)
print(p1)
ggsave(p1, file = paste0(outdir, pro, '_softPower_signedHybrid.pdf'), w = 8, h = 8)
ggsave(p1, file = paste0(outdir, pro, '_softPower_signedHybrid.png'), w = 8, h = 8, dpi = 600)

power_table <- GetPowerTable(seurat_obj)
head(power_table)


# construct co-expression network:
seurat_obj <- ConstructNetwork(
  seurat_obj,
  soft_power = 7,
  tom_name = 'FBSs' # name of the topoligical overlap matrix written to disk
)


## PlotDendrogram来可视化WGCNA树状图
options(repr.plot.width = 12, repr.plot.height = 6)
pdf(paste0(outdir, pro, '_hdWGCNA_Dendrogram.pdf'), w = 8, h = 6)
PlotDendrogram(seurat_obj, main= paste0(pro, ' hdWGCNA Dendrogram'))
dev.off()

png(paste0(outdir, pro, '_hdWGCNA_Dendrogram.png'))
PlotDendrogram(seurat_obj, main= paste0(pro, ' hdWGCNA Dendrogram'))
dev.off()

## 检查拓扑重叠矩阵（TOM）
TOM <- GetTOM(seurat_obj)
print(TOM[1:4, 1:4])


## 模块特征基因（ME）是一个常用的指标，总结整个共表达模块的基因表达谱
# need to run ScaleData first or else harmony throws an error:
seurat_obj <- ScaleData(seurat_obj, features=VariableFeatures(seurat_obj))

# compute all MEs in the full single-cell dataset
seurat_obj <- ModuleEigengenes(
 seurat_obj,
 group.by.vars="sample"
)

# harmonized module eigengenes:
hMEs <- GetMEs(seurat_obj)
print(head(hMEs))

# In co-expression network analysis, we often want to focus on the “hub genes”, 
# those which are highly connected within each module. 
# compute eigengene-based connectivity (kME):
seurat_obj <- ModuleConnectivity(
  seurat_obj,
  group.by = 'celltype_merge', group_name = pro  # 'FBSs'
)

# rename the modules
seurat_obj <- ResetModuleNames(
  seurat_obj,
  new_name = paste0(pro, '-M')
)

# plot genes ranked by kME for each module
options(repr.plot.width = 20, repr.plot.height = 8)
p1 <- PlotKMEs(seurat_obj, ncol=5, n_hubs = 10,text_size = 2)

print(p1)
ggsave(p1, file = paste0(outdir, pro, '_module_hubGenes_top10.pdf'), width = 20, h = 8)
ggsave(p1, file = paste0(outdir, pro, '_module_hubGenes_top10.png'), width = 20, h = 8, dpi = 600)

## 提取每个模块中的基因
# get the module assignment table:
modules <- GetModules(seurat_obj) %>% subset(module != 'grey')

# show the first 6 columns:
head(modules[,1:6])
write.csv(modules, file = paste0(outdir, pro, '_modules_genes.csv'), quote = FALSE)

# get hub genes top10
hub_df10 <- GetHubGenes(seurat_obj, n_hubs = 10)
head(hub_df10)
write.csv(hub_df10, file = paste0(outdir, pro, '_modules_hubGenes_TOP10.csv'), quote = FALSE)

# get hub genes top50
hub_df50 <- GetHubGenes(seurat_obj, n_hubs = 50)
head(hub_df50)
write.csv(hub_df50, file = paste0(outdir, pro, '_modules_hubGenes_TOP50.csv'), quote = FALSE)


# compute gene scoring for the top 25 hub genes by kME for each module
# with UCell method
library(UCell)
seurat_obj <- ModuleExprScore(
  seurat_obj,
  n_genes = 25,
  method='UCell'
)

# hdWGCNA includes the ModuleCorrelogram function to visualize the correlation between each module based on their hMEs, MEs, or hub gene scores using the R package corrplot.
pdf(paste0(pro, '_module_correlation.pdf'), w = 7, h = 7)
ModuleCorrelogram(seurat_obj)
dev.off()

png(paste0(pro, '_module_correlation.png'))
ModuleCorrelogram(seurat_obj)
dev.off()

# make a featureplot of hMEs for each module
plot_list <- ModuleFeaturePlot(
  seurat_obj,
  features='hMEs', # plot the hMEs
  order=TRUE # order so the points with highest hMEs are on top
)

# stitch together with patchwork
wrap_plots(plot_list, ncol=6)

 make a featureplot of hMEs for each module
plot_list <- ModuleFeaturePlot(
  seurat_obj,
  features='hMEs', # plot the hMEs
  order=TRUE # order so the points with highest hMEs are on top
)

# stitch together with patchwork
wrap_plots(plot_list, ncol=6)

# make a featureplot of hub scores for each module
plot_list <- ModuleFeaturePlot(
  seurat_obj,
  features='scores', # plot the hub gene scores
  order='shuffle', # order so cells are shuffled
  ucell = TRUE # depending on Seurat vs UCell for gene scoring
)

# stitch together with patchwork
wrap_plots(plot_list, ncol=6)

# get hMEs from seurat object
MEs <- GetMEs(seurat_obj, harmonized=TRUE)
modules <- GetModules(seurat_obj)
mods <- levels(modules$module); mods <- mods[mods != 'grey']

# add hMEs to Seurat meta-data:
seurat_obj@meta.data <- cbind(seurat_obj@meta.data, MEs)

# plot with Seurat's DotPlot function
p <- DotPlot(seurat_obj, features=mods, group.by = 'celltype_merge')

# flip the x/y axes, rotate the axis labels, and change color scheme:
p <- p +
  RotatedAxis() +
  scale_color_gradient2(high='red', mid='grey95', low='blue')


## Combined hub gene network plots
HubGeneNetworkPlot(
  seurat_obj,
  n_hubs = 3,   ## 可调
    n_other=5,  ## 可调
  edge_prop = 0.75,
   return_graph = FALSE, ## 出图
  mods = 'all')
## 将每个module的hub基因组合，构建网络图
pdf(file = paste0(outdir, pro, '_modules_hubGene_network.pdf'), w = 10, h = 10)
HubGeneNetworkPlot(
  seurat_obj,
  n_hubs = 3,   ## 可调
    n_other=5,  ## 可调
  edge_prop = 0.75,
   return_graph = FALSE, ## 出图
  mods = 'all'
)
dev.off()

dev.off()
pdf('./FBSs_module_UMAP_plot_hubgene.pdf', w = 8, h = 8)
ModuleUMAPPlot(
  seurat_obj,
  edge.alpha=0.25,
  sample_edges=TRUE,
  edge_prop=0.1, # proportion of edges to sample (20% here)
  label_hubs=2 ,# how many hub genes to plot per module?
  keep_grey_edges=FALSE,
    return_graph = FALSE
)

dev.off()

dev.off()
pdf('./FBSs_module_feature_plot.pdf', w = 9, h = 9)

# make a featureplot of hub scores for each module
plot_list <- ModuleFeaturePlot(
  seurat_obj,
  features='scores', # plot the hub gene scores
  order='shuffle', # order so cells are shuffled
  ucell = TRUE # depending on Seurat vs UCell for gene scoring
)

# stitch together with patchwork
wrap_plots(plot_list, ncol=3)
dev.off()

# make a featureplot of hub scores for each module
plot_list <- ModuleFeaturePlot(
  seurat_obj,
  features='scores', # plot the hub gene scores
  order='shuffle', # order so cells are shuffled
  ucell = TRUE # depending on Seurat vs UCell for gene scoring
)

# stitch together with patchwork
p2 = wrap_plots(plot_list, ncol=3)
p2
ggsave(p2, file = 'FBSs_module_featurePlot_M1-7.pdf', w=9,h=9)
