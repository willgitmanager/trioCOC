library(ggplot2)
library(data.table)
library(doParallel)
library(pheatmap)
library(methylKit)

options(stringsAsFactors = F)

meta.deg = data.frame(fread("../../rawdata/hsa.oocyte_pbat.meta.deg.csv"))
cumulusDMRlocation = "./hsa.oocyte_CG_3_1M_cumulus_hg38_DMRs.txt.csv"
oocyteDMRlocation = "./hsa.oocyte_CG_3_1M_oocyte_hg38_DMRs.txt.csv"

######################### load ######################################
# remove GV samples
meta.deg = meta.deg[meta.deg$stage %in% "MII",]
meta.deg = meta.deg[meta.deg$wuran %in% "good",]

#########################################
loadDMR = function(fileLocation){
  # fileLocation = "./C_O_DMRs/hsa.oocyte_CG_3_1M_cumulus_hg38_DMRs.txt.csv"
  # group = "cnv"
  # groupType = "bad"
  DMR =  data.frame(fread(fileLocation ))
  colnames(DMR) = gsub("[.]","-" , colnames(DMR))
  rownames(DMR) = DMR$gene
  DMR = DMR[,-1]
  return( DMR )
}

########################## check #############################
library(ggplot2)
DMRcheck = function(DMR, idents= c("normal", "bad")  ,split = "cnv"){
  # DMR = cumulusDMR
  # name = "cumulus"
  # part.1 heatmap
  # goodSample = meta.deg$sample[meta.deg$cnv == "normal"]
  # DMR = DMR[, colnames(DMR) %in% goodSample]
  
  # part.2 boxplot
  DMR <<- DMR
  DMRboxDf = melt(DMR)
  colnames(DMRboxDf)[1] = "sample"
  DMRboxDf = merge(meta.deg, DMRboxDf, by = "sample" )
  colnames(DMRboxDf)[colnames(DMRboxDf) %in% split] = "split" 
  DMRboxDf$split = factor(DMRboxDf$split, levels = idents)
  #
  DMRboxPlot = ggplot(DMRboxDf, aes(x = sample, y = value)) + 
    geom_boxplot(fill = "brown",color = "gray",  outlier.colour = NA) + 
    facet_wrap(vars(split),scales = "free_x") +
    theme_classic()+
    theme(axis.text.x = element_text(angle = 270))
  DMRboxPlot <<- DMRboxPlot
  print(DMRboxPlot)

  DMRcheckHeatmap = pheatmap(DMR, cluster_rows = F, cluster_cols = F, show_rownames = F, show_colnames = T)
  print(DMRcheckHeatmap)
  
}

cumulusDMRcnvGood = loadDMR(fileLocation =  cumulusDMRlocation)
DMRcheck(cumulusDMRcnvGood,idents = c("normal", "cnv", "GCcontaminate"), split = "cnv" )
pdf(file = "cumulus.DMR.check.pdf", width = 7, height = 6)
DMRboxPlot  # pdf : 7:7
dev.off()

oocyteDMRcnvGood = loadDMR(fileLocation =  oocyteDMRlocation)
DMRcheck(oocyteDMRcnvGood,idents =c("normal", "cnv", "GCcontaminate"), split = "cnv")
pdf(file = "oocyte.DMR.check.pdf", width = 7, height = 6)
DMRboxPlot  # pdf : 7:7
dev.off()

