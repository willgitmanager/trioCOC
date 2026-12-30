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

# only consider no CNV sample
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
repeats.meth.list = list()
for(sample.location in sample.location.list){
  print(sample.location)
  # sample.location = "E:/Trio_COC_CG_QC_part/CG/DO-5_FKDL192547524-1a-5"
  meth = mapCGtoBed(sample.location = sample.location,
                    bed.name = "./ucsc_hg38_modified.repeatmasker.bed",
                    min.site.coverage = 1,
                    sample.sites = 1000000,
                    min.bin.sites = 3 )
  sample.name = basename(sample.location)
  repeats.meth.list[[sample.name]] = meth
}


repeatmaskers = c('_ERVL-MaLR_', 
                  '_ERVL_', '_Alu_', '_SVA_', '_MIR_', '_ERV1_',
                  '_ERVK_', '_LINE_', '_SINE_', '_LTR_','_L1_', '_L2_')

###
merge.all = data.frame(gene = rownames(gene.bed)) 
for(id in 1:length(repeats.meth.list)){
  
  if( dim(repeats.meth.list[[id]])[1] !=0 ){
    merge.all = merge(merge.all, repeats.meth.list[[id]], by = 'gene', all = T)
  }
}
feature.mat = merge.all
rownames(feature.mat) = feature.mat[,1]
feature.mat = feature.mat[,-1]
dim(feature.mat)
rowMeans(feature.mat, na.rm = T)
### these samples not enough site map to ICR region:
# "E:/Trio_COC_CG_QC_part/CG/DO-5_FKDL192547524-1a-5"
feature.mat = data.frame(t(feature.mat))
meta.deg.cor = meta.deg[meta.deg$sample %in% rownames(feature.mat),]
identical(rownames(feature.mat), rownames(meta.deg.cor) )
meta.deg.cor = cbind(feature.mat, meta.deg.cor)