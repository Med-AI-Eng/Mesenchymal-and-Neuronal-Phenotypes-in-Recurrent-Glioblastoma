gene <- c("TCF12", "SOX4", "SHD", "OLIG1", "NEU4", "MT-ND3", "MFNG", "MARCKSL1", 
          "MALAT1", "LRRN1", "KCNQ1OT1", "HES6", "ETV1", "DLL3", "DLL1", "DCX", 
          "BTG1", "BCAN", "ASCL1")
features <- list("invasion"=gene)
# 输出结果
#将基因转为list
# 获取人类 KEGG 通路数据
#homo_KEGG <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "KEGG") %>%
# dplyr::select(gs_name, gene_symbol)

# 按基因集名称分组，生成基因集列表
#homo_KEGG_gene <- homo_KEGG %>%
# split(x = .$gene_symbol, f = .$gs_name)

# 查看结果
#head(homo_KEGG_gene)

cells_rankings<-AUCell_buildRankings(sce.all_annotation_neuron@assays$RNA$data,splitByBlocks=TRUE)
cells_rankings
cells_AUC<-AUCell_calcAUC(features,cells_rankings,
                          aucMaxRank=nrow(cells_rankings)*0.05)
cells_AUC
#提取P53Pathway

geneSet <- "invasion"
AUCell_auc <- getAUC(cells_AUC)[geneSet, ]
AUCell_auc
#添加至metadata中
#Tumor8_seurat$MP9<-AUCell_auc
#head(sce.all@meta.data)
# 遍历每个基因集，将AUC评分添加到Seurat对象的元数据中
sce.all_annotation_neuron[[paste0("AUC_", geneSet)]] <- AUCell_auc

# 查看元数据的前几行，确认是否正确添加
head(Tumor8_seurat@meta.data)
marker_genes <- colnames(sce.all_annotation_neuron@meta.data)[grep("AUC_",colnames(sce.all_annotation_neuron@meta.data))]
# 使用FeaturePlot绘制特征基因的UMAP图
p <- FeaturePlot(sce.all_annotation_neuron, features = marker_genes, order = TRUE, ncol = 3)
p

# 保存为PDF文件
ggsave("feature_plot.pdf", plot = p, width =20, height = 20)
