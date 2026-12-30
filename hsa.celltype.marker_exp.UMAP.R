options(stringsAsFactors = F)
###################
# step.1 load data
###################
library(data.table)
meta.deg = data.frame(fread("../../rawdata/hsa.coupled_meta.deg.csv"))
#  load pbat meta, find qualified pbat with rna in same cell
meta.deg = meta.deg[meta.deg$contaminate == "good", ]
meta.deg = meta.deg[meta.deg$stage == "MII", ]
rownames(meta.deg) = meta.deg$sample
# load raw data
mat.deg = data.frame(fread("../../rawdata/hsa.coupled_TPM.txt"))
colnames(mat.deg) = gsub("[.]","-",colnames(mat.deg))
rownames(mat.deg) = mat.deg[,1]
mat.deg = mat.deg[,-1]

mat.deg = mat.deg[,colnames(mat.deg) %in% meta.deg$sample]
###########
meta.deg = meta.deg[order(rownames(meta.deg)),]
mat.deg = mat.deg[,order(colnames(mat.deg))]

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

pro = RunPCA(pro)
pro = RunUMAP(pro, dims = 1:30, seed.use = 123)
pro = FindNeighbors(pro)
pro = FindClusters(pro)
# 
### oocyte and GC cell markers
oocyteMarkers = c("ZP2", "DDX4", "SYCP3", "SOX30", "ZAR1", "DAZL", "YBX2", "LHX8", "NOL4", "CTCTF")
oocyteMarkers = oocyteMarkers[oocyteMarkers %in% rownames(pro)] # 不过滤PercentageFeatureSet会报错

gcMarkers = c("CYP11A1", "STAR", "INHBA", "AMH", "ZEB2", "CD44" )
gcMarkers = gcMarkers[gcMarkers %in% rownames(pro)]

# part.1：
oocyteMarkersDf = mat.deg[rownames(mat.deg) %in% oocyteMarkers,]
oocyteMarkersDf = data.frame(colMeans(oocyteMarkersDf))  #  calculate  mean markers expression as single value
colnames(oocyteMarkersDf)[1] = "Oocyte_markers"
pro[["Oocyte_markers"]] = oocyteMarkersDf
# part.2
cmulusMarkersDf = mat.deg[rownames(mat.deg) %in% gcMarkers,]
cmulusMarkersDf = data.frame(colMeans(cmulusMarkersDf)) #  calculate  mean markers expression as single value
colnames(cmulusMarkersDf)[1] = "Cumulus_markers"
pro[["Cumulus_markers"]] = cmulusMarkersDf

FeaturePlot(pro, features = c("Cumulus_markers", "Oocyte_markers"), pt.size = 2 )
FeaturePlot(pro, features = oocyteMarkers, pt.size = 2 ) 
FeaturePlot(pro, features = gcMarkers, pt.size = 2 ) 

pro.meta = pro@meta.data
group.id = colnames(pro.meta) %in% "type"
temp <- factor(pro.meta[,group.id], levels = c("cumulus", "oocyte"))
names(temp) <- names(pro@active.ident)
pro@active.ident <- temp

DimPlot(pro, pt.size = 2,cols =c("#E64B35FF" , "#4DBBD5FF") )  # pdf  4.3:3
#pdf:   4:3

###########################
#### marker plot ####
###########################
# pdf:  3.5 : 3
FeaturePlot(pro,pt.size = 2, features = "ZP2") 
FeaturePlot(pro,pt.size = 2, features = "FIGLA")
FeaturePlot(pro,pt.size = 2, features = "ZAR1")

FeaturePlot(pro,pt.size = 2, features = "CYP11A1")
FeaturePlot(pro,pt.size = 2, features = "GJA1")
FeaturePlot(pro,pt.size = 2, features = "DDX4")

FeaturePlot(pro,pt.size = 2, features = "INHBA")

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
checkSample = subset(checkSample, select = c(sample, type, Oocyte_markers, Cumulus_markers))
checkSample = melt(checkSample)
ggplot(checkSample, aes(x = sample, y = value)) +
  geom_col(aes(fill = variable)) + 
  facet_wrap(vars(type),scales = "free_x") +
  theme(axis.text.x = element_text(angle =90, hjust = 1)) +
  scale_fill_manual(values = color ) +
  scale_color_manual(values = color ) +
  theme_classic()
# pdf:  6:3