{
  library(data.table)
  library(ggplot2)
  library(NMF)
  library(CellChat)
  library(dplyr)
  library(Seurat)
}
meta.deg = data.frame(fread("../../rawdata/hsa.coupled_meta.deg.csv"))
#  load pbat meta, find qualified pbat with rna in same cell
rownames(meta.deg) = meta.deg$sample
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

# step.2 
# build CellChat project
buildCellChat = function( group = "Young", nPatterns = 2){
  ### choose sample
  meta.deg = meta.deg[meta.deg$age ==  group, ]
  mat.deg = mat.deg[,colnames(mat.deg) %in% meta.deg$sample]
  meta.deg = meta.deg[order(rownames(meta.deg)),]
  mat.deg = mat.deg[,order(colnames(mat.deg))]
  print(identical(meta.deg$sample, colnames(mat.deg)))
  ####
  pro = CreateSeuratObject(counts =  mat.deg,meta.data =  meta.deg, min.cells = 0, min.features = 0)
  CellChatDB <- CellChatDB.human
  CellChatDB.use <- CellChatDB
  future::plan("multiprocess", workers = 10)
  cellchat = createCellChat(object = pro,group.by = "type") 
  cellchat@DB <- CellChatDB.use
  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  # project gene expression data onto PPI 
  # (Optional: when running it, USER should set `raw.use = FALSE` in the function `computeCommunProb()` in order to use the projected data)
  cellchat <- projectData(cellchat, PPI.human)

  cellchat <- computeCommunProb(cellchat,
                                do.fast = T, 
                                seed.use = 123,
                                trim = 0.25, nboot = 20,raw.use = F)
  # 
  cellchat <- filterCommunication(cellchat, min.cells = 5)
  # df.net <- subsetCommunication(cellchat)
  cellchat <- computeCommunProbPathway(cellchat)
  # 
  cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
  return(cellchat)
}
#####################################################
# check Young group detailed information
#####################################################
cellchat = buildCellChat(group = "Old", nPatterns = 2)

cellchat <- aggregateNet(cellchat)
groupSize <- as.numeric(table(cellchat@idents))
LR_count_df = data.frame(cellchat@net$count)
LR_strength_df = data.frame(cellchat@net$weight)

sum(rowSums(LR_count_df)) ### the number of infered LR pairs
length(cellchat@netP$pathways) ### the number of infered pathways

# Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
ht1 = netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing",width = 3,height =24)
ht2 = netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming",width = 3,height =24)

pdf(file = "outgoing_pattern.pdf", width = 4, height = 11)
ht1 
dev.off()

pdf(file = "incoming_pattern.pdf", width = 4, height = 11)
ht2
dev.off()

enriched.pathway = rownames(ht1@matrix)
write.table(enriched.pathway, "hsa.cc.oo_infered_pathway_list.txt", col.names = F, row.names = F)

#pathways.show = "GDF"
pathways.show = "LAMININ"

netAnalysis_signalingRole_network(cellchat, signaling = pathways.show, font.size = 10)
netAnalysis_contribution(cellchat, signaling = pathways.show, 
                         title = paste0("L-R Contribution of ",pathways.show) )
netVisual_aggregate(cellchat,
                    weight.scale = T,
                    label.edge= F, 
                    signaling = pathways.show, 
                    layout = "circle")
netVisual_bubble(cellchat,
                 #sources.use = "EPI", 
                 #targets.use = "PE", 
                 signaling =pathways.show, remove.isolate = T)
plotGeneExpression(object = cellchat,signaling = pathways.show, group.by = "type")


#####################################################
# check Old group detailed information
#####################################################
cellchat.old = buildCellChat(group = "Old", nPatterns = 2)

saveRDS(cellchat, "cellchat.old.rds")
