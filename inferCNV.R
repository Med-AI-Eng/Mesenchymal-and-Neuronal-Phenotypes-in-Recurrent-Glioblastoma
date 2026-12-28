setwd("D:\\第2篇sci\\配对\\GSE174554R结果\\3-cell\\tumor")
Sys.setenv(JAGS_HOME="D:\\apackage\\JAGS")
library(rjags)
library(infercnv)
library(Seurat)
library(gplots)
library(ggplot2)
library(qs)
sce <- qread("./4-Corrective-data/sce.all.qs")

#检查一下自己导入进来的数据
DimPlot(sce,reduction ='umap',
        label =TRUE,pt.size =0.5) +NoLegend()

dir.create("infercnv")
setwd("./infercnv")

table(Idents(sce))
table(sce@meta.data$seurat_clusters)
table(sce@meta.data$orig.ident)

# 提取部分细胞
sce@meta.data
sce0 <- sce[,sce$seurat_clusters %in% "0"]

# 文件制作1：表达量矩阵
# 除了用GetAssayData函数其实也可以直接sce@assays$RNA@count即可
dat <- GetAssayData(sce,layer ='counts',assay ='RNA')
dat[1:4,1:4]

# 文件制作2：样本的描述
groupinfo <- data.frame(v1 = colnames(dat),v2 = sce@meta.data$seurat_clusters)
head(groupinfo)


# 文件制作3：基因在染色体中的坐标
library(AnnoProbe)
#annoGene 函数返回一个数据框，包含输入基因的详细注释信息。
#注释信息可能包括基因名称、染色体位置、基因描述等。
geneInfor <- annoGene(rownames(dat),"SYMBOL","human")#物种需要小心哦
# 使用逻辑条件来移除包含 chrM, chrX, 和 chrY 的行
geneInfor <- geneInfor[!geneInfor$chr %in% c("chrM","chrX","chrY"), ]
#提取chr后后面的数字并转化为num，从而按这个num排序
#sub函数用于把chr替换为空
geneInfor$chr_num <- as.numeric(sub("chr","", geneInfor$chr))
colnames(geneInfor)

#with函数的作用是简化写法，可问gpt
geneInfor <- geneInfor[with(geneInfor,order(chr_num,start)),c(1,4:6)]
geneInfor <- geneInfor[!duplicated(geneInfor[,1]),]

length(unique(geneInfor[,1]))
head(geneInfor)

#保留行名在geneInfor第一列中存在的行。
dat <- dat[rownames(dat) %in% geneInfor[,1],]
#match(x, table)：match函数返回x中每个元素在table中的位置索引。
#获得位置后对dat进行重新排序使其跟geneInfor中的顺序一致
dat <- dat[match(geneInfor[,1],rownames(dat)),]
dim(dat)
head(groupinfo)
dat[1:4,1:4]
table(groupinfo$v2)
dim(groupinfo)

# 保存细胞注释文件
groupFiles <-'groupFiles.txt'
#注意连字符在中间还是下面
#groupinfo$v1 <- gsub("-","_", groupinfo$v1)
write.table(groupinfo,file = groupFiles, sep ='\t',
            quote =F, col.names =F, row.names =F)
# 保存基因排序文件
head(geneInfor)
geneFile <-'geneFile.txt'
write.table(geneInfor, file = geneFile, sep ='\t',
            quote =F, col.names =F, row.names =F)

#创建对象，请注意文件需要一一对应哦！
#ref_group_names 这里的细胞是正常对照，然后跟其他的细胞比较
#这里的dat是稀疏矩阵，而groupfiles，genefiles是TXT文件，所以delim需要。
infercnv_obj <- CreateInfercnvObject(raw_counts_matrix = dat,
                                     annotations_file = groupFiles,
                                    delim="\t",
                                     gene_order_file = geneFile,
                                     ref_group_names = c("0","8")#这里用plasma和fibroblasts做参照
)

infercnv_obj1 <- infercnv::run(infercnv_obj,
                              cutoff = 0.1,#smart-seq选择1,10X选择0.1
                              out_dir ="infercnv_output",# dir is auto
                              # 是否根据细胞注释文件的分组
                              # 对肿瘤细胞进行分组
                              # 影响read.dendrogram, 如果有多个细胞类型，且设置为TRUE，
                              # 后续的read.dendrogram无法执行
                              cluster_by_groups = TRUE,#是否根据细胞类型(由细胞注释文件中定义)
                              hclust_method ="ward.D2",# ward.D2 方法进行层次聚类
                              analysis_mode ="subclusters",# 默认是samples，推荐是subclusters
                              denoise =TRUE,# 去噪音
                              HMM =F, ##特别耗时间,是否要去背景噪音
                              plot_steps =F,#不在每个步骤后生成图形。
                              leiden_resolution ="auto",#可以手动调参数
                              
)

