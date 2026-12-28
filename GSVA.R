# 清空变量
remove(list = ls())

# 读取标准化后的表达矩阵
input <- read.table("data/GSE1297.exp.txt", sep="\t",
                    header=T, row.names = 1, check.names=F)
exp <- as.matrix(input)

# 加载所需R包
library(GSEABase)
library(GSVA)

# 设置gmt文件路径，这次我们用MsigDb数据集
msigdb_GMTs <- "msigdb_v7.0_GMTs"
msigdb <- "msigdb.v7.0.entrez.gmt"

# 获取gmt文件内容
geneset <- getGmt(file.path(msigdb_GMTs, msigdb))  
# 进行GSVA分析
## build GSVA parameter object
#ssgseaParam,gsvaparam
gsvapar <- gsvaParam(exp, geneset)

## estimate GSVA enrichment scores for the three sets
gsva_es <- gsva(gsvapar)


# 查看GSVA结果的前几列
head(es.max[1:10,1:2])

# 写出GSVA结果到文件
write.table(es.max, file="data/GSVA_MsigDb_result.txt",sep="\t",
            quote=F,row.names = T)

# 将GSVA结果保存为R二进制格式
save(es.max, file = "data/GSVA_MsigDb_result.Rda")
