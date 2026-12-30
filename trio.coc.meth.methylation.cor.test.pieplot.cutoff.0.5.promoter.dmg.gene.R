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
mat.deg = data.frame(fread("../../rawdata/hsa.oocyte_CG_3_1M_hg38.TSS.up.1000bp.down.500.grange.modified.genename.bed.csv"))
colnames(mat.deg) = gsub("[.]","-",colnames(mat.deg))
rownames(mat.deg) = mat.deg[,1]
mat.deg = mat.deg[,-1]

mat.deg = mat.deg[,colnames(mat.deg) %in% meta.deg$sample]
###########

rownames(meta.deg) = meta.deg$sample
identical(meta.deg$sample, colnames(mat.deg))

# filter gene with more than 10 samples

na_counts_base <- rowSums(!is.na(mat.deg))

QC.gene = na_counts_base[na_counts_base >= 8]
QC.gene = names(QC.gene)

cor.df = mat.deg[ rownames(mat.deg) %in% QC.gene,  ]

cor.df = data.frame(t(cor.df))
identical(rownames(cor.df), rownames(meta.deg))

colnames(cor.df)[colnames(cor.df) %in% "AMH"] = "AMH_gene"
cor.meta.deg = dplyr::bind_cols(meta.deg, cor.df)
##############
library(doParallel)
registerDoParallel(cores = 8)
Delta = foreach(gene =  QC.gene) %dopar% {
  x = cor.meta.deg$year
  y = cor.meta.deg[, colnames(cor.meta.deg) %in% gene]
  res = cor.test(x,y)
  res.p = res$p.value
  res.cor = res$estimate
  delta = max(y, na.rm = T) -  min(y, na.rm = T)
  cor.df = data.frame(gene = gene, 
                      pvalue = res.p, 
                      cor = res.cor,
                      delta = delta) 
  #  paste(gene, logFC.gene, collapse = "\t") 
}
cor.result.df = dplyr::bind_rows(Delta)
cor.result.df = cor.result.df[!is.na(cor.result.df$cor),]

positive.genes = cor.result.df[cor.result.df$pvalue <= 0.05 & cor.result.df$cor >= 0.5,]
negative.genes = cor.result.df[cor.result.df$pvalue <= 0.05 & cor.result.df$cor <= -0.5,]
### check gene
source("./labelGene.R") # insert gene info to check function

positive.genes.labeled = labelGene(positive.genes)
negative.genes.labeled = labelGene(negative.genes)
table(positive.genes.labeled$coding)

##############  pie chart
library(ggsci)
library(scales)
pal_npg("nrc")(10)
color =  pal_npg("nrc")(10)[1:2]
library(ggplot2)
pie.df = data.frame(type =c("positive", "negative"),
                    number = c(1555, 125),
                    percent = c(1555/(1555+125),125/(1555+125)),
                    label =c("93%", "7%")) 
pdf(file = "age.related.dmg.trio.COC.promoter.pcutoff.0.5.pvalue.0.05.minsample.8.pieplot.pdf",width = 3,height = 3)
ggplot(pie.df, aes(x = "", y =percent, fill = type)) +
  geom_col() +
  geom_text(aes(label = label), color ="white",
            position = position_stack(vjust = 0.5)) +
  coord_polar(theta = "y") +
  scale_fill_manual(values = color ) +
  theme_void()
fwrite(pie.df, "age.related.dmg.trio.COC.promoter.pcutoff.0.5.pvalue.0.05.minsample.8.pieplot.csv")


################################  annotation ############################################
source("./annoGeneGO.R")
as.character(positive.genes$gene)
all.annotation = annoGeneGO( c( as.character(positive.genes$gene), as.character(negative.genes$gene )) )
all.annotation = all.annotation[all.annotation$pvalue < 0.05,]
all.annotation = all.annotation[all.annotation$Count > 15,]
all.annotation.bp = all.annotation[all.annotation$ONTOLOGY  == "BP",]


source("./plotAnno.R")

select.item = c("GO:0051783",  # regulation of nuclear division"
                "GO:0003713", # transcription coactivator activity",  
                "GO:0034470", # ncRNA processing",  
                "GO:0005911", # cell-cell junction",
                "GO:0071383") #cellular response to steroid hormone stimulus



plotAnno(all.annotation, select.item = select.item)

pdf(file = "hsa.global.meth.vsAge.pdf", width = 3.5,height = 3)
getCorrelation("year", "DNMT3L")
dev.off()
getCorrelation("year", "DNMT3A")
getCorrelation("year", "DNMT3B")
getCorrelation("year", "DNMT1")


##### save  DEGs and annotation #####
fwrite(positive.genes.labeled , "positive.genes.RNA.deg.labeled.coc.aging.trio.csv ")
fwrite(negative.genes.labeled , "negative.genes.RNA.deg.labeled.coc.aging.trio.csv ")

