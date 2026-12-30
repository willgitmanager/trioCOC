options(stringsAsFactors = F)
###################
# step.1 load data
###################
library(data.table)

# load meta
meta.deg = data.frame(fread("../../rawdata/hsa.coupled_meta.deg.csv"))
rownames(meta.deg) = meta.deg$sample
meta.deg = meta.deg[order(rownames(meta.deg)),]

# load mat
mat.deg = data.frame(fread("../../rawdata/hsa.coupled_TPM.txt"))
colnames(mat.deg) = gsub("[.]", "-", colnames(mat.deg))
rownames(mat.deg) = mat.deg[,1]
mat.deg = mat.deg[,-1]
mat.deg = mat.deg[,order(colnames(mat.deg))]

identical(rownames(meta.deg), colnames(mat.deg))
# choose only oocyte samples
oocyte.idx = meta.deg$type %in% "oocyte"
mat.deg = mat.deg[,oocyte.idx]
meta.deg = meta.deg[oocyte.idx,]
identical(rownames(meta.deg), colnames(mat.deg))
##################
# step.2 plot!
##################
library(Seurat)
### make seurat project
pro = CreateSeuratObject(mat.deg, meta.data = meta.deg, min.cells = 5, min.features = 3000)
meta.deg = pro@meta.data
pro = FindVariableFeatures(pro)
pro = ScaleData(pro, features = rownames(pro))

pro = RunPCA(pro,npcs = 26)
# pro = RunUMAP(pro, dims = 1:10, seed.use = 123)
# pro = FindNeighbors(pro)
# pro = FindClusters(pro)
# 
### oocyte GV and MII markers, TOP10 used
### PMID: 33908703
GV.oocyte.markers= c("TRIM13", "CSTB", "RPL39L", "GTF3C6", "OSER1", "PAIP2", "GEMIN6", "ANAPC13", "CTD.2201l18.1", "ZFAND2A")
GV.oocyte.markers = GV.oocyte.markers[GV.oocyte.markers %in% rownames(pro)] # 不过滤PercentageFeatureSet会报错

MII.oocyte.markers = c("BCL2L10", "ZNF280C", "LIN7C", "TMEM128", "B3GNT2", "MED30", "OOEP", "PAXIP1", "ZNF738", "KLHL28" )
MII.oocyte.markers = MII.oocyte.markers[MII.oocyte.markers %in% rownames(pro)]

# part.1 GV卵：
GV.oocyte.markersDf = mat.deg[rownames(mat.deg) %in% GV.oocyte.markers,]
GV.oocyte.markersDf = data.frame(colMeans(GV.oocyte.markersDf))  #  calculate  mean markers expression as single value
colnames(GV.oocyte.markersDf)[1] = "GV_markers"
pro[["GV_markers"]] = GV.oocyte.markersDf
# part.2 MII卵：
MII.oocyte.markersDf = mat.deg[rownames(mat.deg) %in% MII.oocyte.markers,]
MII.oocyte.markersDf = data.frame(colMeans(MII.oocyte.markersDf)) #  calculate  mean markers expression as single value
colnames(MII.oocyte.markersDf)[1] = "MII_markers"
pro[["MII_markers"]] = MII.oocyte.markersDf

FeaturePlot(pro, features = c("GV_markers", "MII_markers"), pt.size = 2 ) 

# due to huge epigenetic difference, 4 GV will be removed for downstream analysis
GV.df = pro[["GV_markers"]]  
MII.df = pro[["MII_markers"]]

### plot ###
library(ggsci)
library(scales)
pal_npg("nrc")(10)
color =  pal_npg("nrc")(10)[1:2]
DimPlot(pro, pt.size = 2,shape.by = "type", cols = color)
#pdf:   4:3

###########################
#### marker plot ####
###########################
#  GV markers
FeaturePlot(pro,pt.size = 2, features = "TDRKH") 
FeaturePlot(pro,pt.size = 2, features = c("CSTB","RPL39L")) #  pdf: 7:3
FeaturePlot(pro,pt.size = 2, features = "RPL39L")


#  MII markers
FeaturePlot(pro,pt.size = 2, features = c("BCL2L10","ZNF280C")) #  pdf: 7:3
FeaturePlot(pro,pt.size = 2, features = "ZNF280C")
FeaturePlot(pro,pt.size = 2, features = c("WEE2", "DNMT1"))
FeaturePlot(pro,pt.size = 2, features = "LIN7C")

############################################
#### marker average value bar plot ####
###############################################

# ### plot ###
library(ggsci)
library(scales)
pal_npg("nrc")(10)
color =  pal_npg("nrc")(10)[5:6]
library(ggplot2)
checkMeta = pro@meta.data
checkSample = pro@meta.data
checkSample = subset(checkSample, select = c(sample, type, GV_markers, MII_markers))
checkSample = melt(checkSample)
ggplot(checkSample, aes(x = sample, y = value)) +
  geom_col(aes(fill = variable)) + 
  facet_wrap(vars(type),scales = "free_x") +
  theme(axis.text.x = element_text(angle =90, hjust = 1)) +
  scale_fill_manual(values = color ) +
  scale_color_manual(values = color ) +
  theme_classic()
# pdf:  6:3