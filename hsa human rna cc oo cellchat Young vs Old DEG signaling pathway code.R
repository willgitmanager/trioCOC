{
  library(data.table)
  library(ggplot2)
  library(NMF)
  library(CellChat)
  library(dplyr)
  library(Seurat)
}

cellchat.young = readRDS("cellchat.young.rds")
cellchat.old = readRDS("cellchat.old.rds")


#####################
###  D6-D8  #########
#####################
# step.1 load data
object.list.young.old <- list("young" = cellchat.young, "old" = cellchat.old )
object.list.young.old

cellchat.young.old <- mergeCellChat(object.list.young.old, add.names = names(object.list.young.old))

rankNet(cellchat.young.old, mode = "comparison", stacked = F, do.stat = T)
path.deg.plot.young.old = rankNet(cellchat.young.old, mode = "comparison", stacked = T, do.stat = T)

pdf(file = "path.deg.plot.young.old.pdf", width = 4, height = 9.5)
path.deg.plot.young.old
dev.off()

cellchat.young <- aggregateNet(cellchat.young)
l.r.number.young = sum(rowSums(cellchat.young@net$count))

cellchat.old <- aggregateNet(cellchat.old)
l.r.number.old = sum(rowSums(cellchat.old@net$count))
###
library(data.table)
library(ggplot2)
########################## infered LR-pairs counts plot #############################
lr_count_plot_df = data.frame(group = c("Young", "Old"), counts = c(l.r.number.young, l.r.number.old))
lr_count_plot_df$group = factor(lr_count_plot_df$group, levels = c("Young", "Old"))

ggplot(lr_count_plot_df, aes(x = group, y = counts, fill = group)) + 
  geom_col(width = 0.7) +
  theme_classic() +
  theme(axis.text = element_text(size = 13))


### calculate deg pathways, for venn plot
getDiffNetInfo = function(cellchat = cellchat, ident.1 = "d5", ident.2 = "d6"){
  #> Compute the distance of signaling networks between datasets 1 2
  cellchat = cellchat.young.old
  ident.1 = "young"
  ident.2 = "old"
  
  
  diffNet = rankNet(cellchat, mode = "comparison", 
                    stacked = F, do.stat = TRUE,cutoff.pvalue =  0.05)
  diffNetList = data.frame(diffNet$data)
  diffNetList = filter(diffNetList, pvalues < 0.05)
  
  
  ident.1.df = diffNetList[ diffNetList$group == ident.1,]
  ident.2.df = diffNetList[ diffNetList$group == ident.2,]
  diffNetDf = data.frame(gene = ident.1.df$name,
                         contribution.scaled = ident.2.df$contribution.scaled - ident.1.df$contribution.scaled,
                         pvalue = diffNetList$pvalues)
  diffNetDf$cluster = "s"
  diffNetDf$cluster[diffNetDf$contribution.scaled > 0] = ident.2
  diffNetDf$cluster[diffNetDf$contribution.scaled < 0] = ident.1
  return(diffNetDf)
  # rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE)
}
diffNet.young.old = getDiffNetInfo(cellchat = cellchat.young.old, ident.1 = "young", ident.2 = "old")
diffNet.young.old = diffNet.young.old[!duplicated(diffNet.young.old$gene),]
write.table(diffNet.young.old, "diffNet.young.old.txt", col.names = T, row.names = F)

table(diffNet.young.old$cluster)
#
pathway.show = "TGFb"
plotGeneExpression(cellchat.young.old, group.by = "type",signaling = pathway.show, split.by = "age")

#
pathway.show = "COLLAGEN"
genes <- extractEnrichedLR(cellchat.young.old, 
                           signaling = pathway.show, 
                           geneLR.return = TRUE, 
                           enriched.only = T)
feature.enriched <- genes$geneLR
print(feature.use)
#####################################

human.deg.pathway = data.frame(fread("diffNet.young.old.hsa.txt"))
mouse.deg.pathway = data.frame(fread("diffNet.young.old.mmu.txt"))

hsa.young = human.deg.pathway$gene[human.deg.pathway$cluster %in% "young"]
hsa.old = human.deg.pathway$gene[human.deg.pathway$cluster %in% "old"]

mmu.young = mouse.deg.pathway$gene[mouse.deg.pathway$cluster %in% "young"]
mmu.old = mouse.deg.pathway$gene[mouse.deg.pathway$cluster %in% "old"]
intersect(hsa.young, mmu.young)
intersect(hsa.old, mmu.old)


