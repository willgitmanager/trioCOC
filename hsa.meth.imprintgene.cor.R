# load packages
{
  library(ggplot2)
  library(data.table)
  library(ggpubr)
  library(dplyr)
  library(ChIPpeakAnno)
  options(stringsAsFactors = F)
}

meta.deg = data.frame(fread("../../rawdata/hsa.oocyte_pbat.meta.deg.csv"))
rownames(meta.deg) = meta.deg$sample
# remove CNV abnormal sample
goodSample = meta.deg$cnv != "GCcontaminate"
meta.deg = meta.deg[goodSample,]

# only consider MII sample
MIISample = meta.deg$stage == "MII" 
meta.deg = meta.deg[MIISample,]

#'white only consider no CNV sample
cnvNormalSample = meta.deg$cnv == "normal"
meta.deg = meta.deg[cnvNormalSample,]

used.sample = meta.deg$sample

# mapCGtoBed : input is raw bismark CG file, output is mean meth value within given bed region
mapCGtoBed = function(sample.location =  "../../rawdata/CG.test/O44_FKDL202608080-1a-9",
                      bed.name = "./hg38.TSS.up.1000bp.down.500.grange.modified.genename.bed",
                      # cg.type = "CG",   # if bismark report contain three type, this will be filtered.
                      min.site.coverage = 1 , 
                      sample.sites = 1000000, 
                      min.bin.sites = 3){

  #  sample.location = "E:/Trio_COC_CG_QC_part/CG/DO-11-DO-11_FKDL202582171-1a-32_H7VYNCCX2_L1"
  gene.bed = data.frame(fread(bed.name))
  rownames(gene.bed) = gene.bed$gene
  gene.bed <<- gene.bed
  # id = "../../rawdata/CG.test/O44_FKDL202608080-1a-9"
  meth = data.frame(fread(sample.location, header = T, sep = "\t"))
  
  if(dim(meth)[1] < sample.sites){
    notEnoughSites
  }
  
  # 2021.12.7 YP paternal maternal COOLSEQ.
  colnames(meth) = c("chr", "start", "strand", "mC", "umC","context", "type")
  meth$coverage = meth$mC + meth$umC
  # filter sites coverage, usually site coverage no less than 3
  meth = meth[meth$coverage >= min.site.coverage,]
  
  meth$ratio = meth$mC/meth$coverage
  
  meth.mat = data.frame(chr = meth$chr, 
                        start = meth$start,
                        end = meth$start,
                        value = meth$mC/(meth$mC + meth$umC))
  ###
  mat.grange <- toGRanges(meth.mat, format="MACS")
  ###
  if(!exists('gene.grange')){
    gene.grange <- toGRanges(gene.bed)
  }
  
  # View(head(data.frame(gene.grange)))
  

  mat=IRanges::as.matrix(findOverlaps(gene.grange, mat.grange))
  if(dim(mat)[1] ==0){
    print("no sites map to bed!")
  }else{
    gene.mat = data.frame(seq = gene.bed$gene[mat[,1]], meth.mat[mat[,2],]) 
    
    gene.mat$sites_num = 1
    gene.mat.site.df = subset(gene.mat, select= c(seq, sites_num))
    gene.mat.value.df = subset(gene.mat, select = c(seq, value))
    
    gene.mat.site.df = aggregate(.~seq, gene.mat.site.df, sum)
    gene.mat.value.df = aggregate(.~seq, gene.mat.value.df, mean)
    identical(gene.mat.site.df$seq, gene.mat.value.df$seq)
    ### filter gene; promotor sites >= 5
    gene.mat.value.df.sites = gene.mat.value.df[gene.mat.site.df$sites_num >= min.bin.sites,] 
    sample.name = basename(sample.location) 
    colnames(gene.mat.value.df.sites) = c("gene", sample.name)
    return(gene.mat.value.df.sites)
  }
  
}
# samples 
CG.file.dir = "E:/Trio_COC_CG_QC_part/CG/"

sample.location.list = paste(CG.file.dir, used.sample, sep = "" )
########
mat.imprint.meth.list = list()
for(sample.location in sample.location.list){
  print(sample.location)
  # sample.location = "E:/Trio_COC_CG_QC_part/CG/DO-5_FKDL192547524-1a-5"
 
  meth = mapCGtoBed(sample.location = sample.location,
                    bed.name = "./human imprint hg38 coordinate bed sagi 31491396 liftover.csv",
                    min.site.coverage = 1,
                    sample.sites = 1000000,
                    min.bin.sites = 3 )
  sample.name = basename(sample.location)
  mat.imprint.meth.list[[sample.name]] = meth
}

###
merge.all = data.frame(gene = rownames(gene.bed)) 
for(id in 1:length(mat.imprint.meth.list)){
  
  if( dim(mat.imprint.meth.list[[id]])[1] !=0 ){
    merge.all = merge(merge.all, mat.imprint.meth.list[[id]], by = 'gene', all = T)
  }
}


feature.mat = merge.all
rownames(feature.mat) = feature.mat[,1]
feature.mat = feature.mat[,-1]
dim(feature.mat)
feature.mat = feature.mat[rowSums(!is.na(feature.mat)) > 6,]
### these samples not enough site map to ICR region:
# "E:/Trio_COC_CG_QC_part/CG/DO-5_FKDL192547524-1a-5"
feature.mat = data.frame(t(feature.mat), check.names = F)
meta.deg.cor = meta.deg[meta.deg$sample %in% rownames(feature.mat),]
identical(rownames(feature.mat), rownames(meta.deg.cor) )
meta.deg.cor = cbind(feature.mat, meta.deg.cor)
### insert function
library(ggplot2)
library(ggpubr)
getCorrelation = function( df =  "test"  , x = "year", y = "mean" ){
  
  max.y = abs(max(df[,colnames(df) %in% y],na.rm = T))
  ggplot(df, aes(!!sym(x), !!sym(y)) ) +
    geom_point( alpha = 0.6) + 
    geom_smooth(method = "lm",colour = "blue", alpha = 0.2)+
    stat_cor( label.y = max.y * 1.075 , size = 5)+
    theme_classic() + 
    theme(axis.text=element_text(size=12),
          axis.title=element_text(size=12))
}

########################
getCorrelation(df =  meta.deg.cor ,x = "year", y = "RB1")
getCorrelation(df =  meta.deg.cor ,x = "year", y = "PEG3")
getCorrelation(df =  meta.deg.cor ,x = "year", y = "FAM50B")
getCorrelation(df =  meta.deg.cor ,x = "year", y = "GRB10")
getCorrelation(df =  meta.deg.cor ,x = "year", y = "MEST")
getCorrelation(df =  meta.deg.cor ,x = "year", y = "MCTS2/HM13")
getCorrelation(df =  meta.deg.cor ,x = "year", y = "IGF2_DMR2")
##################  part.1 draw global average boxplot 
mat.imprints = colnames(feature.mat)
plot.df = meta.deg.cor[,colnames(meta.deg.cor) %in% mat.imprints]
plot.df$sample = rownames(plot.df)
plot.df = reshape::melt(plot.df, id=c("sample"))

sperm.DMR = gene.bed$gene[gene.bed$methylated_allel %in% "P"]
oocyte.DMR = gene.bed$gene[gene.bed$methylated_allel %in% "M"]

plot.df$origin = "s"
plot.df$origin[plot.df$variable %in% oocyte.DMR] = "M"
plot.df$origin[plot.df$variable %in% sperm.DMR] = "P"
### insert function
#### plot 
library(ggsci)
library(scales)

#pdf(file = "hsa.mat.imprints.boxplot.pdf", width = 5,height = 5)
ggplot(plot.df) +
  geom_boxplot( aes(x = variable , y = value, fill = origin ), outlier.shape = NA , color = "grey") +
  scale_y_continuous(expand = c(0, 0)) +
  scale_y_continuous(limit = c(0, 1))+
  #scale_color_manual(values = color) +
  theme_classic() + 
  theme(axis.text=element_text(size=12),
        axis.title=element_text(size=12)) +
  coord_flip()
# dev.off()

##################  part.2  calculate correlation for each gene
sperm.DMR = gene.bed$gene[gene.bed$methylated_allel %in% "P"]
oocyte.DMR = gene.bed$gene[gene.bed$methylated_allel %in% "M"]
options(scipen = 4)
### age 
mat.imprints.vs.age.cor.list = list()
for(gene in mat.imprints ){
  # gene = "KCNQ1DN"
  print(gene)
  x = meta.deg.cor$year
  y = meta.deg.cor[, colnames(meta.deg.cor) %in%  gene]
  cor.res = cor.test(x, y,)
  cor.res.p = cor.res$p.value
  cor.res.r = cor.res$estimate
  delta = max(y, na.rm = T) -  min(y, na.rm = T)
  cor.res.df = data.frame(gene = gene,
                          cor = cor.res.r,
                          pvalue = cor.res.p,
                          delta = delta)
  mat.imprints.vs.age.cor.list[[gene]] = cor.res.df
}
mat.imprints.vs.age.cor.df = bind_rows(mat.imprints.vs.age.cor.list)
mat.imprints.vs.age.cor.df = mat.imprints.vs.age.cor.df[!is.na(mat.imprints.vs.age.cor.df$cor),]
####### dotplot
pdf(file = "mat.imprints.vs.age.dotplot.pdf", width = 5,height = 5)
ggplot(mat.imprints.vs.age.cor.df, aes(x = gene, y = cor))+
  geom_point(aes(size = pvalue , color = delta) ) +
  scale_size(trans = 'reverse')+
  scale_color_gradientn(colours = c("grey",'red') ) +
  scale_y_continuous(limits = c(-1,1))+
  geom_hline(yintercept=0, linetype="dashed") +
  theme_classic()+
  theme(axis.text=element_text(size=12),
        axis.title=element_text(size=12))+
  coord_flip()
dev.off()
fwrite(mat.imprints.vs.age.cor.df, "hsa.mat.imprints.vs.age.dotplot.csv")
# pdf 4:3 for plot,   5:5 for legend


