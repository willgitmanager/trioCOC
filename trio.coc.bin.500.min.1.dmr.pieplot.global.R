# load packages
{
  library(ggplot2)
  library(data.table)
  library(ggpubr)
  library(dplyr)
  options(stringsAsFactors = F)
}

meta.deg = data.frame(fread("../../rawdata/hsa.oocyte_pbat.meta.deg.csv"))
# goodSample = meta.deg$cnv == "normal"
goodSample = meta.deg$cnv == "normal" 
meta.deg = meta.deg[goodSample,]

# only consider MII sample
MIISample = meta.deg$stage == "MII" 
meta.deg = meta.deg[MIISample,]

# load raw data
mat.deg = data.frame(fread("../../rawdata/hsa.oocyte_CG_3_1M_Genome_Bins_hsa_hg38_500.bed.csv"))
colnames(mat.deg) = gsub("[.]","-",colnames(mat.deg))
rownames(mat.deg) = mat.deg[,1]
mat.deg = mat.deg[,-1]

mat.deg = mat.deg[,colnames(mat.deg) %in% meta.deg$sample]
###########

rownames(meta.deg) = meta.deg$sample
identical(meta.deg$sample, colnames(mat.deg))

# filter gene with more than 10 samples

na_counts_base <- rowSums(!is.na(mat.deg))

QC.gene = na_counts_base[na_counts_base >= 10]
QC.gene = names(QC.gene)

cor.df = mat.deg[ rownames(mat.deg) %in% QC.gene,  ]

cor.df = data.frame(t(cor.df))
identical(rownames(cor.df), rownames(meta.deg))

cor.meta.deg = dplyr::bind_cols(meta.deg, cor.df)
##############
library(doParallel)
registerDoParallel(cores = 8)
calculateDMRcor = function(data = cor.meta.deg  ,type = "year"){
  # type = "year"
  type.idx = colnames(data) %in% type
  Delta = foreach(gene =  QC.gene) %dopar% {
    x = data[,type.idx]
    y = data[, colnames(data) %in% gene]
    res = cor.test(x,y)
    res.p = res$p.value
    res.cor = res$estimate
    
    cor.df = data.frame(gene = gene, pvalue = res.p, cor = res.cor) # 输出结果
    #  paste(gene, logFC.gene, collapse = "\t") 
  }
  # must split into 10 part to bind_rows!!!
  length(Delta)
  delta.part1 = Delta[1:40000]
  delta.df1 = bind_rows(delta.part1)
  
  delta.part2 = Delta[40001:80000]
  delta.df2 = bind_rows(delta.part2)
  
  delta.part3 = Delta[80001:120000]
  delta.df3 = bind_rows(delta.part3)
  
  delta.part4 = Delta[120001:161551]
  delta.df4 = bind_rows(delta.part4)
  
  cor.result.df = bind_rows(delta.df1, delta.df2, delta.df3, delta.df4)
  cor.result.df = cor.result.df[!is.na(cor.result.df$cor),]
  return(cor.result.df)
}
cor.result.df.age = calculateDMRcor(data = cor.meta.deg ,type = "year")
positive.genes.age = cor.result.df.age[cor.result.df.age$pvalue <= 0.05 & cor.result.df.age$cor >= 0.5,]
negative.genes.age = cor.result.df.age[cor.result.df.age$pvalue <= 0.05 & cor.result.df.age$cor <= -0.5,]

##############  pie chart
library(ggsci)
library(scales)
pal_npg("nrc")(10)
color =  pal_npg("nrc")(10)[1:2]
library(ggplot2)
pie.df = data.frame(type =c("positive", "negative"),
                    number = c(1588, 215),
                    percent = c(1588/(1588+215),215/(1588+215)),
                    label =c("88%", "12%")) 
pdf(file = "age.related.DMR.trio.COC.pcut.0.5.pvalue.0.05.minsample.10.pieplot.pdf",width = 4,height = 3)
ggplot(pie.df, aes(x = "", y =percent, fill = type)) +
  geom_col() +
  geom_text(aes(label = label), color ="white",
            position = position_stack(vjust = 0.5)) +
  coord_polar(theta = "y") +
  scale_fill_manual(values = color ) +
  theme_void()
fwrite(plot.df, "age.related.DMR.trio.COC.pcut.0.5.pvalue.0.05.minsample.10.pieplot.csv")
