devtools::install_github('immunogenomics/presto')
library(CellChat)
library(Seurat)
library(patchwork)
library(presto)
# 提取表达矩阵（推荐使用normalized数据，如log1p或SCT）
data.input <- GetAssayData(CellChat_no_malignant, assay ="RNA", slot ="data") # 默认是log-normalized数据
# 提取细胞注释（替换"celltype"为你的metadata中细胞类型列名）
meta <- CellChat_no_malignant@meta.data
celltypes <- meta$celltype_final # 确保这是因子或字符向量
names(celltypes) <- rownames(meta) # 细胞名称对应细胞类型


cellchat <- createCellChat(object= data.input, meta = meta,group.by="celltype_final")
CellChatDB<- CellChatDB.human # 人类数据库（若用小鼠：CellChatDB.mouse）
showDatabaseCategory(CellChatDB)

# CellChatDB <- CellChatDB.mouse # 小鼠数据库
# 可选：使用子集（如仅分泌性信号）
CellChatDB.use <- subsetDB(CellChatDB, search =c("Secreted Signaling","Non-protein Signaling"))
cellchat@DB<- CellChatDB.use
cellchat<- subsetData(cellchat) # 仅保留信号基因
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, type = "triMean")
#细胞通讯过滤(设置每个亚群中进行细胞间通讯所需的最小细胞数)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
# 热图展示总体通讯强度
netVisual_heatmap(cellchat, color.heatmap ="Reds")
# 查看所有通路
cellchat@netP$pathways

