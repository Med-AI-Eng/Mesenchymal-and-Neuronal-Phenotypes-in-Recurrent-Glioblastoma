genes <- c('CD68', 'CD14','CD163','MBP', 'MOG', 'MAG', 'MOBP', 'PLP1',
           'CD3D', 'CD3E', 'CD4', 'CD8A'
           )
library(ggplot2)

p_all_markers <- DotPlot(seurat_obj_filtered,
                         features = genes,
                         assay = 'RNA',
                         group.by = 'celltype') +
  coord_flip() +
  scale_color_gradient(low = "pink", high = "purple")  # 自定义颜色
