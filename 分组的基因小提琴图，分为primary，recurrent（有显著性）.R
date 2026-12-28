library(Seurat)
library(ggsignif)
library(ggplot2)
library(ggpubr)

#数据读入和提取
seu=readRDS("new.rds")
DefaultAssay(seu)="RNA"
Idents(seu)<-"celltype"

features<-c("CBX5")
# 使用 GetAssayData 函数获取数据
expr <- (as.matrix(GetAssayData(object = seu, slot = "data", assay = "RNA")[features, ]))
colnames(expr)[1] <- "CBX5"
expr <- data.frame(expr)
posi=match(rownames(expr),rownames(seu@meta.data))
ts=cbind(expr,seu@meta.data[posi,c("group","celltype")])

#这里是画了单个基因的图，把基因名替换掉即可绘制其他基因的图
gene="CBX5"
expr_single=ts[,gene]
pt<-ggplot(ts,aes(x=celltype,y=expr_single,fill=group))+
  geom_violin(scale="width",alpha=0.8,width=0.6,size=0.8)+
  scale_fill_manual(values=c("#A40545","#4B65AF"))+
  stat_compare_means(aes(group=group),
                     method="wilcox.test",
                     label="p.signif",
                     label.y=by(ts[,gene],ts$celltype,max)+0.02,size=4.5)+
  xlab("")+
  ylab("Expression Level")+
  theme_bw()+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        panel.border=element_rect(size=1.2),
        axis.text.x=element_text(angle=45,size=10,vjust=1,hjust=1,color="black"),
        axis.text.y=element_text(size=10))+
  labs(fill=gene)+
  ggtitle(gene)+
  theme(plot.title=element_text(hjust=0.5))
pt
ggsave(paste0("./",gene,".png"),pt,height=5,width=12)
ggsave(paste0("./",gene,".pdf"),pt,height=5,width=12)