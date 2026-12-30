{
  library(ggplot2)
  library(data.table)
  library(ggpubr)
  options(stringsAsFactors = F)
}

meta.deg = data.frame(fread("../../rawdata/hsa.oocyte_pbat.meta.deg.csv"))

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

####
global.meth.list = list()
for( sample in used.sample){
  print(sample)
  # sample = "O45_FKDL202608080-1a-10"
  sample.location = paste0("E:/Trio_COC_CG_QC_part/CG/" ,sample)
  df = data.frame(fread(sample.location))
  colnames(df) = c("chr", "start", "strand", "mC", "umC","context", "type")
  df$coverage = df$mC + df$umC
  df$ratio = df$mC/df$coverage
  mean.ratio = mean(df$ratio)
  global.meth.list[[sample]] = mean.ratio
}
global.meth = data.frame(sample = names(global.meth.list), ratio = as.numeric(global.meth.list) )

# match sample meta with mean meth value
identical(global.meth$sample, meta.deg$sample)  # must make sure sample value matched!
meta.deg$mean = global.meth$ratio

############################## global methylation no CNV samples #################################
# pdf:  3.5 : 3
getCorrelation = function(x = "year", y = "mean" ){
  max.y = abs(max(meta.deg[,colnames(meta.deg) %in% y],na.rm = T))
  ggplot(meta.deg, aes(!!sym(x), !!sym(y)) ) +
    geom_point( alpha = 0.6) + 
    geom_smooth(method = "lm",colour = "blue", alpha = 0.2)+
    stat_cor( label.y = max.y * 1.025 , size = 5)+
    theme_classic() + 
    theme(axis.text=element_text(size=12),
          axis.title=element_text(size=12))
}
pdf(file = "hsa.global.meth.vsAge.pdf", width = 3.5,height = 3)
getCorrelation("year", "mean")
dev.off()

pdf(file = "hsa.global.meth.vsFollicle.pdf", width = 3.5,height = 3)
getCorrelation("follicle.1", "mean")
dev.off()

pdf(file = "hsa.global.meth.vsAMH.pdf", width = 3.5,height = 3)
getCorrelation("AMH", "mean")
dev.off()

pdf(file = "hsa.global.meth.vsBMI.pdf", width = 3.5,height = 3)
getCorrelation("BMI", "mean")
dev.off()

pdf(file = "hsa.global.meth.vsFSH.pdf", width = 3.5,height = 3)
getCorrelation("FSH", "mean")
dev.off()

pdf(file = "hsa.global.meth.vsLH.pdf", width = 3.5,height = 3)
getCorrelation("LH", "mean")
dev.off()

pdf(file = "hsa.global.meth.vsE2.pdf", width = 3.5,height = 3)
getCorrelation("E2", "mean")
dev.off()

pdf(file = "hsa.global.meth.vsP.pdf", width = 3.5,height = 3)
getCorrelation("P", "mean")
dev.off()

pdf(file = "hsa.global.meth.vsFertilization.rate.pdf", width = 3.5,height = 3)
getCorrelation("Fertilization.rate", "mean")
dev.off()

pdf(file = "hsa.global.meth.vsEmbryo.formation.rate.pdf", width = 3.5,height = 3)
getCorrelation("Embryo.formation.rate", "mean")
dev.off()

pdf(file = "hsa.global.meth.vsBlastocyst.rate.pdf", width = 3.5,height = 3)
getCorrelation("Blastocyst.rate", "mean")
dev.off()
