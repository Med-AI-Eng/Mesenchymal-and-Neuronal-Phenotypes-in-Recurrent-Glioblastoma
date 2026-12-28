setwd("D:/单细胞分析/GSE273274_RAW")
library(Seurat)

# 定义要读取的目录
dirs <- list('GS', 'GC')

# 初始化一个列表来存储每个目录的结果
seuratLists <- list()

# 遍历每个目录
for (dir in dirs) {
  # 获取目录下的文件名
  samples <- list.files(dir)
  
  # 读取每个文件并创建 Seurat 对象
  sceList <- lapply(samples, function(pro) {
    # 读取 10X 数据
    tmp <- Read10X(file.path(dir, pro))
    if (length(tmp) == 2) {
      counts <- tmp[[1]]
    } else {
      counts <- tmp
    }
    # 创建 Seurat 对象
    CreateSeuratObject(
      counts = counts,
      project = pro,
      min.cells = 5,
      min.features = 300
    )
  })
  
  # 将当前目录的 Seurat 对象列表存储到 seuratLists 中
  seuratLists[[dir]] <- sceList
}

# 查看结果
str(seuratLists)
# 提取所有 Seurat 对象到一个列表
# 提取所有 Seurat 对象到一个列表
# 提取所有 Seurat 对象到一个列表
seuratAll <- unlist(seuratLists, recursive = FALSE)

# 合并所有 Seurat 对象
# 确保 seuratAll 是一个列表，包含多个 Seurat 对象

# 如果 seuratAll 中的对象没有 project 插槽，可以手动创建 cell_ids
cell_ids <- paste0(rep(c("GS", "GC"), each = 3), seq_len(length(seuratAll)))

# 合并所有 Seurat 对象
sce.all <- merge(seuratAll[[1]], y = seuratAll[-1], add.cell.ids = cell_ids)

# 检查 RNA 层的名称
names(sce.all@assays$RNA@layers)
