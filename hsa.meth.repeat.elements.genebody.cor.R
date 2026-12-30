# load packages
{
  library(ggplot2)
  library(data.table)
  library(ggpubr)
  library(dplyr)
  options(stringsAsFactors = F)
}

meta.deg = data.frame(fread("../../rawdata/hsa.oocyte_pbat.meta.deg.csv"))
rownames(meta.deg) = meta.deg$sample
# remove CNV abnormal sample
goodSample = meta.deg$cnv != "GCcontaminate"
meta.deg = meta.deg[goodSample,]

# only consider MII sample
MIISample = meta.deg$stage == "MII"
meta.deg = meta.deg[MIISample,]

# only consider no CNV sample
cnvNormalSample = meta.deg$cnv == "normal"
meta.deg = meta.deg[cnvNormalSample,]

used.sample = meta.deg$sample

# load raw data
mat.deg = data.frame(fread("../../rawdata/hsa.oocyte_repeatmaskers.mat_2021.2.13.csv"))
colnames(mat.deg) = gsub("[.]","-",colnames(mat.deg))
rownames(mat.deg) = mat.deg[,1]
mat.deg = mat.deg[,-1]

mat.deg = mat.deg[,colnames(mat.deg) %in% meta.deg$sample]
###########
meta.deg = meta.deg[order(rownames(meta.deg)),]
mat.deg = mat.deg[,order(colnames(mat.deg))]

identical(meta.deg$sample, colnames(mat.deg))
##################  part.1 draw global average boxplot 
repeatmaskers = rownames(mat.deg)[c(8,11,9,13:15,  19:21)]

mat.deg = mat.deg[rownames(mat.deg) %in% repeatmaskers,]
plot.df = mat.deg
plot.df$gene = rownames(mat.deg)
plot.df = reshape::melt(plot.df, id=c("gene"))
### insert function
getCorrelation = function(x = "year", y = "H19" ){
  #x = "year"
  #y = "H19"
  max.y = abs(max(meta.deg.cor[,colnames(meta.deg.cor) %in% y],na.rm = T))
  ggplot(meta.deg.cor, aes(!!sym(x), !!sym(y)) ) +
    geom_point( alpha = 0.6) + 
    geom_smooth(method = "lm",colour = "blue", alpha = 0.2)+
    stat_cor( label.y = max.y * 1.2 , size = 5)+
    theme_classic() + 
    theme(axis.text=element_text(size=12),
          axis.title=element_text(size=12))
}
#### plot 
library(ggsci)
library(scales)
#color = c('#26469B', '#C22E2F', '#94BE3A','#799CD1',
#                '#593E95','#742222','#4558A6', '#BD1A78',
#                '#B5AE62', '#9ED6E0', '#C3569A', '#95C96C',
#                '#305172', '#B0AFB0', '#E2B0BD', '#A98425')
pdf(file = "hsa.repeatmaster.boxplot.pdf", width = 4,height =3)
plot.df$gene = factor(plot.df$gene, levels = repeatmaskers)
ggplot(plot.df) +
  geom_boxplot( aes(x = gene , y = value ), outlier.shape = NA , fill = "darkblue", color = "grey") +
  scale_y_continuous(expand = c(0, 0)) +
  scale_y_continuous(limit = c(0, 1))+
  #scale_color_manual(values = color) +
  theme_classic() + 
  theme(axis.text=element_text(size=12),
        axis.title=element_text(size=12)) +
  coord_flip()
dev.off()

##################  part.2  calculate correlation for each region
feature.mat = data.frame(t(mat.deg))
meta.deg.cor = meta.deg[meta.deg$sample %in% rownames(feature.mat),]
identical(rownames(feature.mat), rownames(meta.deg.cor) )
meta.deg.cor = cbind(feature.mat, meta.deg.cor)
### make table, check significant regions
options(scipen = 4)
### age 
element.vs.age.cor.list = list()
for(region in repeatmaskers ){
  # icr = "FAM50B"
  print(region)
  x = meta.deg.cor$year
  y = meta.deg.cor[, colnames(meta.deg.cor) %in%  region]
  cor.res = cor.test(x, y,)
  cor.res.p = cor.res$p.value
  cor.res.r = cor.res$estimate
  delta = max(y) -  min(y)
  cor.res.df = data.frame(gene = region,
                          cor = cor.res.r,
                          pvalue = cor.res.p,
                          delta = delta)
  element.vs.age.cor.list[[region]] = cor.res.df
}
element.vs.age.cor.df = bind_rows(element.vs.age.cor.list)

####### dotplot
pdf(file = "hsa.element.vs.age.dotplot.pdf", width = 4,height =3)
ggplot(element.vs.age.cor.df, aes(x = gene, y = cor))+
  geom_point(aes(size = pvalue , color = delta) ) +
  scale_size(trans = 'reverse')+
  scale_color_gradientn(colours = c("grey",'red') ) +
  scale_y_continuous(limits = c(-1,1))+
  geom_hline(yintercept=0, linetype="dashed") +
 
  theme_classic()+
  theme(axis.text=element_text(size=12),
        axis.title=element_text(size=12))+
  coord_flip()
dev.off()
fwrite(element.vs.age.cor.df, "hsa.element.vs.age.dotplot.csv")
# pdf 4:3 for plot,   5:5 for legend
### AMH
element.vs.AMH.cor.list = list()
for(region in repeatmaskers ){
  # icr = "FAM50B"
  print(region)
  x = meta.deg.cor$AMH
  y = meta.deg.cor[, colnames(meta.deg.cor) %in%  region]
  cor.res = cor.test(x, y,)
  cor.res.p = cor.res$p.value
  cor.res.r = cor.res$estimate
  delta = max(y) -  min(y)
  cor.res.df = data.frame(gene = region,
                          cor = cor.res.r,
                          pvalue = cor.res.p,
                          delta = delta)
  element.vs.AMH.cor.list[[region]] = cor.res.df
}
element.vs.AMH.cor.df = bind_rows(element.vs.AMH.cor.list)
####### dotplot
pdf(file = "hsa.element.vs.AMH.dotplot.pdf", width = 4,height = 3)
ggplot(element.vs.AMH.cor.df, aes(x = gene, y = cor))+
  geom_point(aes(size = pvalue , color = delta) ) +
  scale_size(trans = 'reverse')+
  scale_color_gradientn(colours = c("grey",'red') ) +
  scale_y_continuous(limits = c(-1,1))+
  geom_hline(yintercept=0, linetype="dashed") +
  
  theme_classic()+
  theme(axis.text=element_text(size=12),
        axis.title=element_text(size=12))+
  coord_flip()
dev.off()
fwrite(element.vs.AMH.cor.df, "hsa.element.vs.AMH.dotplot.csv")
# pdf 4:3 for plot,   5:5 for legend

