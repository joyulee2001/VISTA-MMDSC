# 1. Load R packages ------------------------------------------------------

cran_packages <- c('Matrix',  'tibble',   'dplyr', 'stringr',  'ggplot2', 'ggpubr', "ggrepel","ggsci", "gplots",
                   'factoextra', 'FactoMineR', 'devtools','cowplot', 'patchwork', "pheatmap",  'basetheme',
                   'paletteer','AnnoProbe', 'ggthemes',  'VennDiagram', 'tinyarray') 
Biocductor_packages <- c('ReactomePA', "Seurat",'EnhancedVolcano',"Seurat","TENxPBMCData","GSEABase", "GSVA","pagoda2","scRNAseq",
                         "clusterProfiler","org.Hs.eg.db","UpSetR", "clustree","conos","cowplot","dorothea","entropy","future","msigdbr", 
                         "scRNAstat",   "tidyverse", "viper", "progeny","preprocessCore",  "enrichplot","GSEABase", "AUCell", "SummarizedExperiment",
                         "singscore", "GSVA", "ComplexHeatmap", "ggtree", "Nebulosa",'SCP','glmGamPoi','harmony')
for (pkg in c(Biocductor_packages,cran_packages)){
  require(pkg,character.only=T) }


# 2. data load ------------------------------------------------------
#load 3 pretreatment sample: 'GSM9197630','GSM9197632','GSM9197634'
list.files('./GSE306339_RAW/')
fs = paste0("./GSE306339_RAW/",dir("./GSE306339_RAW/"))
fs
samples = dir("./GSE306339_RAW/") %>% 
  str_split_i(pattern = "_",i = 1) %>% 
  unique()
samples
ctr = function(s){
  ns = paste0("./GSE306339_RAW/",s) 
  if(!file.exists(ns))
    dir.create(ns,recursive = T)
}
lapply(samples, ctr)
list.files("./GSE306339_RAW/")
lapply(fs, function(s){
  for(i in 1:length(samples)){
    if(str_detect(s,samples[[i]])){
      file.copy(s,paste0("./GSE306339_RAW/",samples[[i]]))
    }U
  }
})
on = paste0("./GSE306339_RAW/data/",dir("./GSE306339_RAW/data/",recursive = T));on
nn = str_remove(on, "^(GSM[^_]*_[^_]*-[^_]*?)_");nn
file.rename(on,nn)
on
dir='./GSE306339_RAW/data/'     
samples=list.files(dir)
samples 
library(data.table)
sceList = lapply(samples[c(1:3)],function(pro){ 
  print(pro) 
  sce=CreateSeuratObject(counts =  Read10X(file.path(dir,pro) ) ,
                         project =  pro ,
                         min.cells = 5,
                         min.features = 300,)
  return(sce)
})
for (i in 1:3) {
  sceList[[i]][["percent.mt"]] <- PercentageFeatureSet(sceList[[i]], pattern = "^MT-")
  sceList[[i]] <- subset(sceList[[i]], subset = nFeature_RNA >300 & nFeature_RNA < 6000 &percent.mt < 10)
}
aml.list = lapply(sceList,function(i) {
  tmp = NormalizeData(i, verbose = FALSE)
  tmp = FindVariableFeatures(tmp, selection.method = "vst", nfeatures = 4000, verbose = FALSE) 
  return(tmp)})
merged_seurat <- merge(aml.list[[1]], aml.list[2:3])
merged_seurat[["RNA"]] <- JoinLayers(merged_seurat[["RNA"]])
print(merged_seurat)


# 3. scDblFinder -------------------------------------------------------------------
library(scDblFinder)  
library(SingleCellExperiment)
library(BiocParallel)

merged_seurat=JoinLayers(merged_seurat)
merged_seurat <- as.SingleCellExperiment(merged_seurat)
merged_seurat <- scDblFinder(
  merged_seurat, 
  BPPARAM = SnowParam(10) )
merged_seurat <- CreateSeuratObject(
  counts = assay(merged_seurat, "counts"),
  assay = "RNA", 
  meta.data = as.data.frame(colData(merged_seurat))
)
merged_seurat <- subset(merged_seurat, scDblFinder.class == "singlet")

# 4. UMAP -------------------------------------------------------------------

merged_seurat[["percent.mt"]] <- PercentageFeatureSet(merged_seurat, pattern = "^MT-")
VlnPlot(merged_seurat,features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3,raster=FALSE,pt.size=0)
FeatureScatter(merged_seurat,feature1 = 'nCount_RNA',feature2 = 'nFeature_RNA',raster=FALSE,pt.size=0.5)
FeatureScatter(merged_seurat,feature1 = 'nCount_RNA',feature2 = 'percent.mt',raster=FALSE,pt.size=0.2)
merged_seurat <- subset(merged_seurat, subset = nFeature_RNA > 300 & nFeature_RNA <6000 & percent.mt < 10)

merged_seurat=SCTransform(merged_seurat,vars.to.regress = 'percent.mt',variable.features.n = 4000, verbose=F)
merged_seurat <- RunPCA(merged_seurat, assay = 'SCT', verbose = FALSE)
ElbowPlot(merged_seurat,ndims=50)
merged_seurat <- RunHarmony(merged_seurat, group.by.vars = "orig.ident", dims = 1:40,assay.use='SCT')
merged_seurat <- FindNeighbors(merged_seurat, reduction = "harmony", dims = 1:40)
merged_seurat <- FindClusters(merged_seurat, resolution = 1)
set.seed(123)
merged_seurat <- RunUMAP(merged_seurat, reduction = "harmony", dims = 1:40,
                         reduction.name = 'UMAP',min.dist =0.5,n.neighbors = 50)

# 5. Annotation -------------------------------------------------------------------

marker <- FindAllMarkers(merged_seurat,only.pos = T,min.pct = 0.25,logfc.threshold =1.5,group.by = 'seurat_clusters')

list_genes=list(
  Blast=c('CD34','KIT','CDK6'),
  Gran=c('MPO','CEBPA','AZU1'),
  Baso=c('FCER1A','GATA2','IL3RA'),
  Mono=c('S100A9','FCN1','LYZ','CD14','FCGR3A'),
  NK=c('GZMB','NKG7', 'GNLY'),
  T=c('CD3E','IL7R','TRAC','BCL11B',"CD247",'IKZF2','IL2RA','LAG3','HAVCR2','FOXP3','CD4','CD8A',
      'PDCD1','CD274','VSIR','LGALS9','TIGIT','TBX21','MECOM'),
  B=c('CD79A','MS4A1','MZB1', 'IGHG1'),
  Ery=c( 'HBA1','HBB'),
  MK=c('PPBP','PF4'))

Plot=DotPlot(merged_seurat,
             features=list_genes,
             cluster.idents =F,
             scale.max = 100,scale.min =0,col.max =2,col.min = -2)+
  scale_color_gradientn(
    colors = c('blue', 'white', '#E44A33'),
    values = scales::rescale(c(-2, 0, 2))  
  )+
  RotatedAxis()+
  theme(
    panel.border = element_rect(color="black",linewidth = 1), 
    panel.spacing = unit(1, "mm"),
    strip.background = element_rect(color="black",fill = 'lightgrey',linewidth =1),
    strip.text = element_text(margin=margin(b=1.5,t =1.5, unit="mm")),
    strip.placement = 'outlet',
    axis.line = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1)
  )+labs(x="", y="");Plot


library(dplyr)
current_ids <- as.character(Idents(merged_seurat))
new_cell_types <- recode(current_ids,
                         "0"= "GMP",
                         "1"= "Tn & Tcm", 
                         "2"= "Cytotoxic T", 
                         "3"= "Blast", 
                         "4"= "Erythrocyte", 
                         "5"= "Blast",
                         "6"= "CD14+ Monocyte", 
                         "7"= "B", 
                         "8"= "NK", 
                         "9"= "Erythrocyte",
                         "10"= "ILC",
                         "11"= "Erythrocyte", 
                         "12"= "Erythrocyte", 
                         "13"= "Erythrocyte",
                         "14"= "Mast", 
                         "15"= "Blast", 
                         "16"= "Erythrocyte",
                         "17"= "GMP", 
                         "18"= "Promyelocyte", 
                         "19"= "Megakaryocyte",
                         "20"= "GMP",
                         "21"= "GMP", 
                         "22"= "Basophil", 
                         "23"= "GMP", 
                         "24"= "Plasma",
                         "25"= "CD16+ Monocyte")
merged_seurat$Celltype <- new_cell_types
desired_order <- c('Blast','GMP','Promyelocyte','Mast','Basophil','CD14+ Monocyte','CD16+ Monocyte','NK',
                   'Tn & Tcm','Cytotoxic T','ILC',
                   'B','Plasma','Erythrocyte','Megakaryocyte' )

desired_order <- rev(desired_order)

merged_seurat$Celltype <- factor(merged_seurat$Celltype, levels = desired_order)
Idents(merged_seurat) <- merged_seurat$Celltype

plot=CellDimPlot(merged_seurat, group.by = "Celltype",reduction = "UMAP",pt.size =0.5,label = T,
                 pt.alpha = 1,theme_use = "theme_blank",palcolor = c(
                   "#E9877F", "#C5959C", "#F9CDE4", "#E6E5C1", "#D9B382",
                   "#88ADCC", "#FFED6F", "#BA95C7", "#8DD3C7", "#A6CEE3",
                   "#F2CFD5", "#C7D98C", "#FFC81D", "#DED7DA", "#C1B6D3"));plot

# 6. Fetch CD14+Mono -------------------------------------------------------------------

Mono=subset(merged_seurat,subset=merged_seurat$Celltype%in%c('CD14+ Monocyte'))
set.seed(123)
Mono <- NormalizeData(object = Mono,assay = "RNA",scale.factor = 10000)
Mono = ScaleData(Mono, verbose = FALSE,features=rownames(MDSC)) 
Mono=SCTransform(Mono,vars.to.regress = 'percent.mt',variable.features.n=4000,verbose=F)
Mono <- RunPCA(Mono, assay = 'SCT', verbose = FALSE)
ElbowPlot(Mono,ndims = 50)
Mono <- RunHarmony(Mono, group.by.vars = "orig.ident", dims = 1:25,assay.use='SCT')
Mono <- FindNeighbors(Mono, reduction = "harmony", dims = 1:25)
Mono <- FindClusters(Mono, resolution = 0.3)
Mono <- RunUMAP(Mono, reduction = "harmony", dims = 1:7,reduction.name = 'UMAP')

# 7. Annotate CD14+Mono -------------------------------------------------------------------


Myeloidmarker <- FindAllMarkers(Mono,only.pos = T,min.pct = 0.05,logfc.threshold =1)

list_genes=list(
  `MDSC`=c('S100A8','S100A9','ITGAM','CD33'),
  `Monocyte`=c('HLA-DRA','HLA-DRB1','HLA-DRB5','CST3','SPI1'),
  `Dendritic`=c('ITGAX','CD86','PTPRG'),
  Macro=c('CD163','NLRP3','CSF3R'))
Plot=DotPlot(Mono,
             features=list_genes,
             group.by = 'Celltype',
             cluster.idents =F,
             scale.max = 80,scale.min =0,col.max =1.25,col.min = -1.5)+
  scale_color_gradientn(
    colors = c('#0000CD', 'white', '#E44A33'),
    values = scales::rescale(c(-2, 0, 2)) 
  )+
  RotatedAxis()+
  theme(panel.border = element_rect(color="black",linewidth = 1), 
        panel.spacing = unit(1, "mm"), 
        strip.background = element_rect(color="black",fill = 'lightgrey',linewidth =1),
        strip.text = element_text(margin=margin(b=1.5,t =1.5, unit="mm")),
        strip.placement = 'outlet',
        axis.line = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 11))+labs(x="", y="");Plot

current_ids <- as.character(Mono$seurat_clusters)
new_cell_types <- recode(current_ids,
                         "0"= "Proliferating Mono",
                         "2"= "Inflammatory Mono",
                         "1"= "Dendritic Cell", 
                         "3"= "M-MDSC",
                         "4"= "Macrophage")

Mono$Celltype <- new_cell_types
desired_order <- c("Macrophage","Dendritic Cell","Proliferating Mono","Inflammatory Mono", "M-MDSC" )
desired_order <- rev(desired_order)

Mono$Celltype <- factor(Mono$Celltype, levels = desired_order)
#Idents(Mono) <- Mono$seurat_clusters
Idents(Mono) <- Mono$Celltype

plot=CellDimPlot(Mono,group.by = "Celltype",theme_use = "theme_blank" ,
                 reduction = "UMAP",pt.size =1.5,pt.alpha=1,label = T,label_insitu = F,
                 palcolor = c("#E9877F",'#FFED94','#88ADCC','#D3A5B4','#8DD3C7','#E6F5B7'));plot

# 8.  GSVA heatmap of subclusters of monocyte -------------------------------------------------------------------

setH <- msigdbr(species = "Homo sapiens",category = "H") %>%dplyr::select(gs_name,gene_symbol)
geneset=rbind(setH)
genelist=split(geneset$gene_symbol,geneset$gs_name)

expr <- AverageExpression(Mono, assays = "RNA", slot = "data",return.seurat = FALSE,group.by = 'Celltype')
expr <- expr$RNA
expr <- expr[rowSums(expr) > 0, ]
dim(expr)
expr=as.matrix(expr)
GSVA <- gsva(gsvaParam(expr,genelist)) 
GSVA_zscore <- t(scale(t(GSVA)))
rownames(GSVA_zscore)=str_remove(rownames(GSVA_zscore),'HALLMARK_')
col_fun <- colorRamp2(
  c(-2, 0, 2),
  c("#3B4CC0", "white", "#B40426")
)

genes_to_label <- c(
  'G2M_CHECKPOINT',
  'INTERFERON_GAMMA_RESPONSE',
  'HEME_METABOLISM',
  'P53_PATHWAY',
  'TGF_BETA_SIGNALING',
  'TNFA_SIGNALING_VIA_NFKB',
  'INFLAMMATORY_RESPONSE',
  'HYPOXIA',
  'WNT_BETA_CATENIN_SIGNALING',
  'IL6_JAK_STAT3_SIGNALING',
  'KRAS_SIGNALING_UP',
  'IL2_STAT5_SIGNALING',
  'PI3K_AKT_MTOR_SIGNALING',
  'REACTIVE_OXYGEN_SPECIES_PATHWAY',
  'OXIDATIVE_PHOSPHORYLATION',
  'E2F_TARGETS',
  'MTORC1_SIGNALING')

label_indices <- match(genes_to_label, rownames(GSVA_zscore))
right_anno <- rowAnnotation(
  gene_label = anno_mark(
    at = label_indices,
    labels = genes_to_label,
    labels_gp = gpar(fontsize =8),
    link_width = unit(4, "mm"),
    padding = unit(2, "mm")))
ComplexHeatmap::Heatmap(
  GSVA_zscore,
  name = "Z-score",
  col = col_fun,
  cluster_rows =T,
  cluster_columns = F,
  show_row_dend = F,
  show_row_names = F,
  show_column_dend = F,
  row_names_gp = gpar(fontsize = 8),
  column_names_gp = gpar(fontsize = 10),
  border = T,
  right_annotation = right_anno,
  rect_gp = gpar(col = NA),
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 10),
    labels_gp = gpar(fontsize = 10)))


# 9. Addmodulescore -------------------------------------------------------------------

geneset='M-MDSC gene signature'

genelist= list(MMDSC=c('ARG1', 'S100A12', 'S100A8', 'AIM2', 
                       'MMP8', 'SLPI', 'MPO', 'CD274', 'TNFAIP6', 'CXCL5'))

geneset='Immuneinhibitory'
genelist= list(immuneinhibit=c('FOXP3','PTGS2','TNFSF14','S100A9','LILRB3','S100A8','CLEC4A','IGF2','ARG1','TNFRSF18','LAIR1'
                               ,'CD33','TNFRSF14','CD47','CLEC12A','HAVCR2','PDCD1LG2','CD300LF','SIRPA','CD276','LILRB2','LAG3','PILRA','SIGLEC5',
                               'IL10','LILRB1','FCER2','NT5E','SIGLEC9','LILRA5','SIGLEC15','TGFB2','LILRA1','C10orf54','SELPLG','FCGR2B','CD274',
                               'CTLA4','TIGIT','PVR','CD244','CD200','PDCD1','CD300LB'))

Mono <- AddModuleScore(Mono, features = genelist, name = geneset,assay = 'SCT')
col <- str_detect(colnames(Mono@meta.data), geneset)
colnames(Mono@meta.data)[col] <- geneset
plot_data <- FetchData(Mono, vars = c("Celltype",geneset))
colnames(plot_data) <- c("Group", "Score")
group_levels <- levels(factor(plot_data$Group))
my_comparisons <- list(c('M-MDSC', 'Inflammatory Monocyte'),
                       c('M-MDSC', 'Proliferating Monocyte'),
                       c('M-MDSC', 'Dendritic Cell'),
                       c('M-MDSC', 'Macrophage'))
my_comparisons <- list(c('M-MDSC', 'Inflammatory Monocyte'),
                       c('Inflammatory Monocyte', 'Proliferating Monocyte'),
                       c('Inflammatory Monocyte', 'Dendritic Cell'),
                       c('Inflammatory Monocyte', 'Macrophage'))
my_comparisons <- list(c('M-MDSC', 'Proliferating Monocyte'),
                       c('Inflammatory Monocyte', 'Proliferating Monocyte'),
                       c('Proliferating Monocyte', 'Dendritic Cell'),
                       c('Proliferating Monocyte', 'Macrophage'))
my_comparisons <- combn(group_levels, 2, simplify = FALSE)
p=ggplot(plot_data, aes(x = Group, y = Score,
                        fill = Group, color = Group)) +
  geom_violin(scale = "width", alpha = 0.7, size =1) +
  geom_boxplot(width = 0.2, fill = "white",
               size = 1, outlier.shape = NA, fatten = 1.75) +
  labs(title = "Inflammatory response (Huang. et al. 2024 Nat Cancer)", x = "", y = "Geneset scores") +
  theme_bw() +
  theme(
    axis.text.x = element_text(color = 'black',size = 11, angle = 45,
                               hjust = 1,
                               vjust = 1),
    axis.text.y = element_text(color = 'black'),
    axis.title.y = element_text(color = 'black', size = 12),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", size = 1.2),
    plot.title = element_text(hjust = 0.5, face = "plain",size = 12),
    legend.position = 'none'
  ) +
  scale_x_discrete(
    labels = c(
      "M-MDSC" = "M-MDSC",
      "Inflammatory Monocyte" = "Inflammatory Mono",
      "Proliferating Monocyte" = "Proliferating Mono",
      "Dendritic Cell"='Dendritic Cell',
      "Macrophage"='Macrophage'
    )
  ) +
  stat_compare_means(method = "wilcox",
                     comparisons = my_comparisons,
                     label = "p.signif",
                     bracket.size = 0.5,
                     tip.length = 0,
                     size =4,vjust = 0.1,  step.increase = 0.1
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.075))) +
  scale_fill_manual(values = fill_colors) +
  scale_color_manual(values = line_colors);p


# 10. VSIR expression ridgeplot -------------------------------------------------------------------

library(ggplot2)
library(ggridges)
library(viridis)
plot_data <- FetchData(Mono, vars = c('VSIR', 'Celltype'),layer = 'scale.data')
colnames(plot_data) <- c('gene_exp','cluster')

plot=ggplot(plot_data, aes(x = gene_exp, y = cluster, fill = cluster)) +
  geom_density_ridges_gradient(scale =1.6, rel_min_height = 0,color = "white", 
                               size = 2, 
                               alpha = 0) +
  #geom_vline(xintercept = 0.35, linetype = "dashed", color = "black", linewidth = 0.4) +
  scale_y_discrete(expand = c(-0.2)) +
  labs(title = "", x = "VSIR mRNA Levels", y = "") +
  theme_ridges() +
  scale_fill_manual(values = custom_colors) + 
  scale_x_continuous(limits = c(-2, 8), breaks = seq(-2, 10, by = 2)) +
  #scale_fill_brewer(palette =7,type = 'div',direction=-1) +###type=seq/div/qual
  theme(axis.text.y = element_text( size = 12),
        axis.text.x =  element_text( size = 12),
        axis.title.x = element_text(color = 'black', size = 14, vjust = 0.5,hjust = 0.5),
        plot.title = element_text(hjust = 0, vjust = 1, face = "bold", size = 14));plot
print(plot)

# 11. DEG of VISTA+\- M-MDSC  -------------------------------------------------------------------

MDSC=subset(Mono,subset=Mono$Celltype%in%'M-MDSC')
MDSC <- NormalizeData(object = MDSC,assay = "RNA",scale.factor = 10000)
MDSC = ScaleData(MDSC, verbose = FALSE,features=rownames(MDSC)) 
MDSC=SCTransform(MDSC,variable.features.n = 10000,verbose=F)
gene_exp <- FetchData(MDSC, vars = "VSIR",assay='RNA', layer = "data")
MDSC$VSIR_group <- ifelse(gene_exp$VSIR >0, "Pos", "Neg")
table(MDSC$VSIR_group)
Idents(MDSC) <- MDSC$VSIR_group
VlnPlot(MDSC, features = c('nCount_RNA','nFeature_RNA'),group.by = 'VSIR_group')
DEG=FindMarkers(MDSC,ident.1 = "Pos",ident.2 = "Neg",
                min.pct = 0.1,logfc.threshold =0,test.use = "wilcox",
                assay = 'RNA',layer='data')
DEG <- DEG[!grepl("\\.", rownames(DEG)),]
DEG <- DEG[!grepl("\\-", rownames(DEG)),]
DEG <- DEG[!grepl("^MT-", rownames(DEG), ignore.case = TRUE),]
DEG <- DEG[!grepl("^RP[SL]", rownames(DEG), ignore.case = TRUE),]
DEG <- DEG[!grepl("^HB[ABDEGQZ]", rownames(DEG), ignore.case = TRUE),]
DEG=DEG[-1,]

#volcano plot
DEG$logP=-log10(DEG$p_val)
DEG$group='NS'
DEG$group[which((DEG$p_val<0.05)&(DEG$avg_log2FC>0.585))]='Up'
DEG$group[which((DEG$p_val<0.05)&(DEG$avg_log2FC<(-0.585)))]='Down'
table(DEG$group)
DEG$label=ifelse(DEG$p_val  <0.001&abs(DEG$avg_log2FC)>0.585|DEG$p_val  <0.005&abs(DEG$avg_log2FC)>3 , as.character(rownames(DEG)), '')
plot=ggscatter(DEG,x='avg_log2FC',y='logP',color='group',palette=c('#2166ac','#E0E0E0','#c10000')
               ,size=1.5,
               font.label = 10,
               repel=T,
               xlab = 'log2FoldChange',
               ylab = '-log10(Pval)',
               mean.point.size =2)+
  theme_test()+
  geom_text_repel(
    data = subset(DEG, label != ""),
    aes(
      x = avg_log2FC,
      y = logP,
      # color = group,
      label = label
    ),
    size = 3.4,
    show.legend = FALSE,
    segment.color = "grey40",               
    segment.size  = 0.5,              
    segment.linetype = 1,  
    min.segment.length = 0, 
    box.padding   = 0.5,        
    point.padding = 0.3,
    max.overlaps  = Inf   ,
    nudge_x   = 0.5, 
    nudge_y = 0.1
  ) +
  geom_hline(yintercept=1.3,linetype=2)+    
  geom_vline(xintercept=c(-0.585,0.585),linetype=2)+
  theme(
    axis.title.y = element_text(size = 13,  margin = margin(r = 10)), 
    axis.title.x = element_text(size = 13, margin = margin(t = 10)),
    legend.position = "none"  );plot


# 12. VSIR+/- GSVA barplot -------------------------------------------------------------------

MDSC <- NormalizeData(
  object = MDSC,
  assay = "RNA",              
  normalization.method = "LogNormalize", 
  scale.factor = 10000
)
gene_matrix <- GetAssayData(MDSC,assay = 'RNA')
gene_matrix=as.matrix(gene_matrix)
GSVA <- gsva(gsvaParam(gene_matrix,genelist))
library(limma)
group_list=ifelse(gene_matrix['VSIR',]>0 ,'VSIR_high','VSIR_low')
table(group_list)
group_list <- factor( group_list, levels = c("VSIR_high","VSIR_low"))
group_list
design <- model.matrix(~0+group_list)
colnames(design)=levels(as.factor(group_list))
fit <- lmFit(GSVA,design)
fit = contrasts.fit(fit,makeContrasts(VSIR_high - VSIR_low,levels = design))
fit <- eBayes(fit)
diff <- topTable(fit,coef=1 , adjust.method ='BH', number =Inf) 
diff$name=rownames(diff)
diff=diff[diff$P.Value<0.1,]
diff=diff[rownames(diff)%in%c( 
  'GOBP_CAMP_BIOSYNTHETIC_PROCESS'
  ,'GOBP_CANONICAL_NF_KAPPAB_SIGNAL_TRANSDUCTION'
  ,'GOBP_CGMP_BIOSYNTHETIC_PROCESS'
  ,'GOBP_DETOXIFICATION_OF_NITROGEN_COMPOUND'
  ,'GOBP_GLUTATHIONE_CATABOLIC_PROCESS'
  ,'GOBP_INTEGRIN_BIOSYNTHETIC_PROCESS'
  ,'GOBP_INTERLEUKIN_10_PRODUCTION'
  #,'GOBP_NEGATIVE_REGULATION_OF_CD8_POSITIVE_ALPHA_BETA_T_CELL_ACTIVATION'
  ,'GOBP_NEGATIVE_REGULATION_OF_T_CELL_PROLIFERATION'
  ,'GOBP_POSITIVE_REGULATION_OF_REGULATORY_T_CELL_DIFFERENTIATION'
  ,'HALLMARK_MTORC1_SIGNALING'
  ,'HALLMARK_OXIDATIVE_PHOSPHORYLATION'
  ,'HALLMARK_PI3K_AKT_MTOR_SIGNALING'
  ,'HALLMARK_PROTEIN_SECRETION',
  'GOBP_ASPARTATE_METABOLIC_PROCESS',
  'GOBP_GLUTATHIONE_CATABOLIC_PROCESS',
  'GOBP_NEGATIVE_REGULATION_OF_CD8_POSITIVE_ALPHA_BETA_T_CELL_ACTIVATION',
  'GOBP_REACTIVE_NITROGEN_SPECIES_METABOLIC_PROCESS',
  'GOCC_NADPH_OXIDASE_COMPLEX',
  'GOMF_SUPEROXIDE_GENERATING_NADPH_OXIDASE_ACTIVITY'
  #'GOBP_SUPEROXIDE_METABOLIC_PROCESS',
  #'GOCC_NADPH_OXIDASE_COMPLEX',
  #'GOMF_SUPEROXIDE_GENERATING_NADPH_OXIDASE_ACTIVITY',
),]
dat_plot <- data.frame(id=diff$name, p=diff$adj.P.Val, tvalue= diff$t)
dat_plot$group <- ifelse(dat_plot$tvalue >0 ,1,-1)
dat_plot$g <- "Not"
dat_plot$g[ dat_plot$tvalue>0 & dat_plot$p < 0.05 ] <- "Up"
dat_plot$g[ dat_plot$tvalue<0 & dat_plot$p < 0.05 ] <- "Down"
table(dat_plot$g)
dat_plot$g <- factor(dat_plot$g, levels=c('Up','Down','Not'))
dat_plot$color <- ifelse(dat_plot$g=="Not", '#cccccc',"black")
dat_plot <- dat_plot[order(dat_plot$tvalue,decreasing = T), ]
dat_plot$id <- factor(dat_plot$id,levels = rev(dat_plot$id))
dat_plot$lable_hjust <- ifelse(dat_plot$tvalue>0, 1, 0)
dat_plot$lable_xloc <- ifelse(dat_plot$tvalue>0, -0.05, 0.05)
t_up <- min(dat_plot[dat_plot$g=="Up","tvalue"]);t_up
t_down <- max(dat_plot[dat_plot$g=="Down","tvalue"]);t_down
p <- ggplot(data = dat_plot,aes(x = id, y = tvalue, fill = g)) +
  geom_col() +
  coord_flip() + 
  scale_fill_manual(values = c('Up'= '#E9877F','Not'='#E0E0E0','Down'='#88ADCC')) +
  #geom_hline(yintercept = c(t_down,t_up), color = 'white', size = 0.5,lty='dashed') +
  xlab('') + 
  ylab('t value of GSVA score') + 
  guides(fill="none") +
  theme_classic()+
  theme( axis.text.y = element_blank(),
         axis.ticks.y = element_blank() ) +
  geom_text(data = dat_plot, aes(x=id, y = lable_xloc, label = id, hjust = lable_hjust), 
            color=dat_plot$color, size =2.7)+
  scale_y_continuous(
    expand = expansion(mult = c(0.6,0)));p

# 13. scTenifoldKnk -------------------------------------------------------------------

library(remotes)
library(dplyr)
library(Seurat)
library(scTenifoldKnk)
library(ggplot2)
library(ggrepel)
set.seed(1234)
MDSC <- FindVariableFeatures(object=MDSC, 
                             selection.method="vst",
                             nfeatures=1500)
hvgs <- VariableFeatures(MDSC)
countMatrix <- GetAssayData(MDSC,assay='RNA', layer  = "counts")
target_genes <- unique(c('VSIR', hvgs))
target_genes <- target_genes[!grepl("\\.", target_genes)]
target_genes <- target_genes[!grepl("\\-", target_genes)]
target_genes <- target_genes[!grepl("^MT-", target_genes, ignore.case = TRUE)]
target_genes <- target_genes[!grepl("^RP[SL]", target_genes, ignore.case = TRUE)]
target_genes <- target_genes[!grepl("^HB[ABDEGQZ]", target_genes, ignore.case = TRUE)]
valid_genes <- intersect(target_genes, rownames(countMatrix))
data <- as.data.frame(countMatrix[valid_genes, ])
result <- scTenifoldKnk(countMatrix = data, 
                        gKO = 'VSIR',
                        qc = F,
                        qc_minLSize = 100,
                        nc_nNet = 10, 
                        nc_nCells = 100, 
                        nc_nComp = 2,
                        nCores = 10
)
top_genes <- head(result$diffRegulation[order(-result$diffRegulation$FC), ], 500)
top_genes <-result$diffRegulation[result$diffRegulation$p.value<0.05, ]
top_genes=top_genes[-1,]
ggplot(top_genes, aes(x=reorder(gene, FC), y=FC)) +
  geom_bar(stat='identity', fill='steelblue') +
  coord_flip() +
  labs(title="Top 20 Differentially Regulated Genes",
       x="Gene", y="FC") +
  theme_minimal()
df <- result$diffRegulation
df=df[-1,]
df$log_pval <- -log10(df$p.value)
label_genes <- subset(df, df$gene %in% c('ANXA1','VCAN'))

ggplot(df, aes(x = Z, y = log_pval)) +
  geom_point(alpha = 0.25,size = 1) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  geom_vline(xintercept = c(1), linetype = "dashed", color = "black") +
  geom_text_repel(
    data = label_genes,
    aes(label = gene),
    size =4,
    max.overlaps = 50,
    segment.color = "black", 
    segment.size = 0.6,     
    segment.alpha = 0.8,      
    segment.linetype = 1,    
    arrow = arrow(
      length = unit(0, "npc"), 
      type = "open"                
    ),
    nudge_x = 0.8,  
    nudge_y = -0.3  
  ) +
  labs(x = "Z-score", y = "-log10(p-value)") +
  theme_classic()

max_limit <- 10 
df$log_pval_display <- ifelse(df$log_pval > max_limit, max_limit, df$log_pval)
ggplot(df, aes(x=Z, y=log_pval_display)) +
  geom_point(aes( alpha=0.5)) + 
  geom_text_repel(data=subset(df, log_pval > max_limit | gene %in% label_genes$gene), 
                  aes(label=gene)) +
  geom_hline(yintercept=-log10(0.05), linetype="dashed", color="#B40426") +
  geom_vline(xintercept=c(1), linetype="dashed", color="#B40426") +
  labs( x="Z-score", y="-log10(p-value)") +
  theme_classic()

#enrichment analysis
keytypes(org.Hs.eg.db) 
entrezid_all = mapIds(x = org.Hs.eg.db, 
                      keys =top_genes$gene,
                      keytype = "SYMBOL",
                      column = "ENTREZID")
entrezid_all  = na.omit(entrezid_all) 
entrezid_all = data.frame(entrezid_all)
head(entrezid_all)

GO_enrich = enrichGO(gene = entrezid_all[,1], 
                     OrgDb = org.Hs.eg.db, 
                     keyType = "ENTREZID",
                     ont = "ALL", 
                     pvalueCutoff = 0.5,qvalueCutoff = 0.5,
                     readable = T) 
GO_enrich  = data.frame(GO_enrich) 
enrichment_fold=apply(GO_enrich,1,function(x){
  GeneRatio=eval(parse(text=x["GeneRatio"]))
  BgRatio=eval(parse(text=x["BgRatio"]))
  enrichment_fold=round(GeneRatio/BgRatio,2)
  enrichment_fold
})

GO_enrich$term <- paste(GO_enrich$ID, GO_enrich$Description, sep = ': ') 
GO_enrich$term <- factor(GO_enrich$term, levels = GO_enrich$term,ordered = T)
GO_enrich1=GO_enrich[GO_enrich$Count>1,]
GO_enrich1=GO_enrich1[GO_enrich1$pvalue<0.05,]
GO_enrich1=GO_enrich1[GO_enrich1$FoldEnrichment>1,]
GO_enrich1=GO_enrich1[GO_enrich1$ONTOLOGY=='BP',]
GO_enrich1=GO_enrich1[GO_enrich1$ONTOLOGY=='MF',]
GO_enrich1=GO_enrich1[GO_enrich1$ONTOLOGY=='CC',]
GO_enrich1=na.omit(GO_enrich1)
GO_enrich1=GO_enrich1[GO_enrich1$Description%in%c(
  'positive regulation of reactive oxygen species metabolic process',
  'signal release',
  'positive regulation of leukocyte cell-cell adhesion',
  'chemotaxis',
  'tumor necrosis factor production',
  # 'reactive oxygen species biosynthetic process',
  # 'positive regulation of reactive oxygen species biosynthetic process',
  'negative regulation of immune response',
  'NADPH oxidase complex',
  'negative regulation of alpha-beta T cell activation'
),]

p=ggplot(GO_enrich1,
         aes(y=reorder(Description,FoldEnrichment),x=(FoldEnrichment)))+
  geom_point(aes(size=Count,
                 color=p.adjust))+
  facet_grid(ONTOLOGY~., scale = 'free_y', space = 'free_y')+
  scale_color_gradientn(colors =c( "#CC4165",'#FFE26F')
  )+
  scale_size(name = "Count",range = c(5,7))+
  labs(color=expression(P.adjust,size="Count"), 
       x="Fold Enrichment",y="GO term",title="VSIR perturbed genes in virtual KO")+
  theme_bw()+
  theme(
    plot.title = element_text(
      size = 12,          
      hjust = 0,
      vjust = 1,         
      color = "black"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    strip.text = element_text(size = 10),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )




