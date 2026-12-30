# load packages
{
  library(ggplot2)
  library(data.table)
  library(ggpubr)
  library(dplyr)
  options(stringsAsFactors = F)
}
if(T){
  meta.deg = data.frame(fread("../../rawdata/hsa.coupled_meta.deg.csv"))
  #  load pbat meta, find qualified pbat with rna in same cell
  rownames(meta.deg) = meta.deg$sample
  meta.deg = meta.deg[meta.deg$type == "oocyte", ]
  
  meta.deg = meta.deg[meta.deg$contaminate == "good", ]
  
  meta.deg = meta.deg[meta.deg$stage == "MII", ]
  
  # load raw data
  mat.deg = data.frame(fread("../../rawdata/hsa.coupled_TPM.txt"))
  colnames(mat.deg) = gsub("[.]","-",colnames(mat.deg))
  rownames(mat.deg) = mat.deg[,1]
  mat.deg = mat.deg[,-1]
  
  mat.deg = mat.deg[,colnames(mat.deg) %in% meta.deg$sample]
  ###########
  meta.deg = meta.deg[order(rownames(meta.deg)),]
  mat.deg = mat.deg[,order(colnames(mat.deg))]
  
  identical(meta.deg$sample, colnames(mat.deg))
  
  # filter gene with more than 10 samples
  cor.df = data.frame(t(mat.deg))
  colnames(cor.df)[ colnames(cor.df) %in% "AMH"] = "AMH_gene" # avoid meta.deg's AMH conflict with expression gene AMH
  
  identical(rownames(cor.df), rownames(meta.deg))
  cor.meta.deg = cbind(meta.deg, cor.df)
  
  
  QC.gene = colnames(cor.df )
}

##############
library(doParallel)
registerDoParallel(cores = 8)
Delta = foreach(gene =  QC.gene) %dopar% {
  x = cor.meta.deg$year
  y = cor.meta.deg[, colnames(cor.meta.deg) %in% gene]
  res = cor.test(x,y)
  res.p = res$p.value
  res.cor = res$estimate
  
  cor.df = data.frame(gene = gene, 
                      pvalue = res.p, 
                      cor = res.cor) 
  #  paste(gene, logFC.gene, collapse = "\t") 
}
# must split into 10 part to bind_rows!!!
cor.result.df = bind_rows(Delta)
cor.result.df = cor.result.df[!is.na(cor.result.df$cor),]  # NA from all 0 exp genes

positive.genes = cor.result.df[cor.result.df$pvalue <= 0.05 & cor.result.df$cor >= 0.5,]
negative.genes = cor.result.df[cor.result.df$pvalue <= 0.05 & cor.result.df$cor <= -0.5,]
positive.genes$type = "positive"
negative.genes$type = "negative"

all.rna.deg = rbind(positive.genes, negative.genes)
fwrite(all.rna.deg, "trio.coc.rna.deg.all.csv")
### check gene


