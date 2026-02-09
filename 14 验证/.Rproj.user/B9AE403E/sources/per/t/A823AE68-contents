rm(list = ls())
library(tidyverse)
library(ggpubr)
rt<-read.csv("GSE112943矩阵.csv",header = T,sep = ",",row.names = 1)
clindata<-read.table("GSE112943样本.txt",header = T,sep = "\t")

# express=rt
# # 针对复杂基因名的状况
# express$ID=NA
# for (i in 1:nrow(express)) {
#   express$ID[i]<-unlist(str_split_fixed(rownames(express)[i],"//",3))[2]
# }
# express$ID<-str_replace_all(express$ID," ","")
# express<-distinct(express,ID,.keep_all = T)
# rownames(express)<-express$ID
# express<-dplyr::select(express,-ID)
# rt=express

ccc=intersect(clindata$Accession,colnames(rt))
rt=rt[,ccc]
range(rt)


fegene<-read.table("机器学习交集.txt",header = T,sep = "\t")
fegene<-fegene[,1]
aaa<-intersect(fegene,rownames(rt))
rt=rt[aaa,]
rt<-as.data.frame(t(rt))
rt$ID<-rownames(rt)


colnames(clindata)[1]<-"ID"

drawdara<-inner_join(clindata,rt,by="ID")
gene=fegene[1]

pdata<-drawdara
colnames(pdata)[2]<-"group"
pdata_melt <- reshape2::melt(pdata,
                             id.vars = c("ID","group"),
                             variable.name ="genename",
                             value.name = "expression")
pdata_melt$expression<-log2(pdata_melt$expression)
#开始画图
# 使用ggplo2画图
c <- ggplot(pdata_melt,
            aes(x=genename, y=expression, 
                fill = group, #按类填充颜色
                color = group)) + #按类给边框着色
  geom_boxplot(notch = F, alpha = 0.95, 
               outlier.shape = 16,
               outlier.colour = "black", #outlier点用黑色
               outlier.size = 0.65) +
  #自定义配色
  scale_fill_manual(values= c("#E7B800","#E31A1C","#2E9FDF")) +
  #ggtitle(paste0(Index[[i]],"_signature score")) + 
  labs("gene expression")+
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1,vjust=0.5, size = 10), 
        axis.text.y = element_text(angle = 90, size = 12),
        axis.title.y = element_text(angle = 90, size = 15)) +
  theme(legend.position = "top")+
  theme(plot.title = element_text(hjust = 0.5)) 

# 标注*
# `****` = 1e-04, `***` = 0.001, `**` = 0.01, `*` = 0.05, ns = 1
p <- c + stat_compare_means(label = "p.signif",method = "t.test")


ggsave(p, filename =paste0("差异表达图.pdf"), width = 15, height = 6)




rm(list = ls())
library(circlize)
library(ggsci)
library(parallel)
library(tidyverse)
Sys.setenv(LANGUAGE = "en") #显示英文报错信息
options(stringsAsFactors = FALSE) #禁止chr转成factor

inputtemp <- read.csv("GSE112943矩阵.csv", header = T,sep = "," ,row.names = 1)



aaa<-read.table("机器学习交集.txt",header = T)
aaa<-aaa[,1]
inputtemp<-as.data.frame(t(inputtemp))
inputtemp<-dplyr::select(inputtemp,aaa)

inputtemp$lasso=inputtemp$G0S2*-2.945025464+    inputtemp$PDE4B*-6.741868906+    inputtemp$ITGAM*2.711139981+
  inputtemp$DYSF*5.088655302+   inputtemp$BST1*-1.95219412+
  inputtemp$SELP *-9.644357853+   inputtemp$ITGB2*2.827329972+    inputtemp$LILRB2*4.237892595+inputtemp$TLR2*0.245910648



clin<-read.table("GSE112943样本.txt",header = T)
inputtemp=inputtemp[clin$Accession,]

ccc<-inputtemp
ddd<-clin
colnames(ddd)[1]="ID"
ccc$ID<-rownames(ccc)
eee<-inner_join(ddd,ccc,by="ID")
write.table(eee,file = "mergeROC.txt",row.names = F,sep = "\t")



df <- read.table("mergeROC.txt",head=T,sep="\t",check.names = F)
head(df)
df<-df[,-1]


library("pROC")

#定义足够多的颜色，后面画线时从这里选颜色
mycol <- c("slateblue","seagreen3","dodgerblue","firebrick1","lightgoldenrod","magenta","orange2","grey","green","red")

df$condition[df$condition=="Control"]=0
df$condition[df$condition=="LN"]=1






pdf("ROC.pdf",height=6,width=6)
auc.out <- c()


#先画第一条线，此处是miRNA1
x <- plot.roc(df[,1],df[,2],ylim=c(0,1),xlim=c(1,0),
              smooth=F, #绘制平滑曲线
              ci=TRUE, 
              main="",
              #print.thres="best", #把阈值写在图上，其sensitivity+ specificity之和最大
              col=mycol[2],#线的颜色
              lwd=2, #线的粗细
              legacy.axes=T)#采用大多数paper的画法，横坐标是“1-specificity”，从0到1

ci.lower <- round(as.numeric(x$ci[1]),3) #置信区间下限
ci.upper <- round(as.numeric(x$ci[3]),3) #置信区间上限

auc.ci <- c(colnames(df)[2],round(as.numeric(x$auc),3),paste(ci.lower,ci.upper,sep="-"))
auc.out <- rbind(auc.out,auc.ci)


#再用循环画第二条和后面更多条曲线
for (i in 3:ncol(df)){
  x <- plot.roc(df[,1],df[,i],
                add=T, #向前面画的图里添加
                smooth=F,
                ci=TRUE,
                col=mycol[i],
                lwd=2,
                legacy.axes=T)
  
  ci.lower <- round(as.numeric(x$ci[1]),3)
  ci.upper <- round(as.numeric(x$ci[3]),3)
  
  auc.ci <- c(colnames(df)[i],round(as.numeric(x$auc),3),paste(ci.lower,ci.upper,sep="-"))
  auc.out <- rbind(auc.out,auc.ci)
}


# 输出AUC、AUC CI到文件
auc.out <- as.data.frame(auc.out)
colnames(auc.out) <- c("Name","AUC","AUC CI")



#绘制图例
legend.name <- paste(colnames(df)[2:length(df)],"AUC",auc.out$AUC,sep=" ")
legend("bottomright", 
       legend=legend.name,
       col = mycol[2:length(df)],
       lwd = 2,
       bty="n")
dev.off()


