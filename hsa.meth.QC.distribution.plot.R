library(ggplot2)
library(data.table)
library(doParallel)
library(pheatmap)
library(methylKit)

options(stringsAsFactors = F)

meta.deg = data.frame(fread("./rawdata/hsa.oocyte_pbat.meta.deg.csv"))
# goodSample = meta.deg$cnv == "normal"
goodSample = meta.deg$wuran == "good"
meta.deg = meta.deg[goodSample,]

# only consider MII sample
MIISample = meta.deg$stage == "MII" 
meta.deg = meta.deg[MIISample,]

group = "age"
group.order = c("Young", "Old")
groupId = meta.deg[,colnames(meta.deg) %in% group]
control =  group.order[1]
exp = group.order[2]

# fileLocation
fileDir = "E:/temp/data/pbat/zc/human/hsa.oocyte/07.meth/CG/"
controlFileLocation = paste0(fileDir, controlSample)
expFileLocation = paste0(fileDir, expSample)
###
sample.id=c(expAlias,controlAlias)
sample.id = as.list(sample.id)

#####################
# read the files to a methylRawList object: myobj
myobj=methRead(file.list, 
               sample.id=sample.id, mincov = 1,
               assembly="hg38", 
               pipeline = "bismarkCytosineReport",
               treatment=c( rep(1,length(expSample)), rep(0,length(controlSample)) ), 
               context="CpG"
               #dbtype = "tabix", 
               #dbdir = "methylDB"
)

# distribution bar plot 
registerDoParallel(cores = 8)
histList = foreach(id = 1:length(myobj)) %dopar% {
  # object = myobj[[2]]
  objectName = as.character(sample.id[id])
  print(objectName)
  print(id)
  object = myobj[[id]]
  plot=T
  both.strands=FALSE
  labels=TRUE
  chunk.size=1e6
  plus.met=100* object[object$strand=="+",]$numCs/object[object$strand=="+",]$coverage
  mnus.met=100* object[object$strand=="-",]$numCs/object[object$strand=="-",]$coverage
  all.met =100* object$numCs/object$coverage
  a=hist((all.met),plot=FALSE)
  
  labels = paste0( a$mids-2.5 , "%-", a$mids + 2.5, "%")
  histDf = data.frame(label =  labels,
                      counts = round(a$counts/sum(a$counts) *100, 2),
                      sample = objectName) 
}

###
histDf = dplyr::bind_rows(histList)
barwidth = 1.2
ggplot(histDf, aes(x= label, y = counts))+
  stat_summary(geom = "errorbar", fun.data = mean_se, position = "dodge", color = "navy",
               width= barwidth/2, size=0.4) +
  stat_summary(geom = "bar", fun = mean, fill = "navy" ,position = "dodge",width= barwidth)+
  ylab(label = "Percent") +
  xlab(label = "Methylation") +
  scale_y_continuous(limits = c(0,100))+
  theme_classic()+
  theme(axis.text.x= element_text(angle = 45, vjust = 0.5),
        axis.text.y =element_text( face = "bold") )

 