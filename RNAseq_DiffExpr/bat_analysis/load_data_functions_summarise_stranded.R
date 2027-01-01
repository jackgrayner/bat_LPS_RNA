# Differential expression (DE) analysis of RNA-seq data from untreated and LPS-treated blood of Phyllostomus hastatus

# load_data_functions_summarise.R
## 00. load packages, define functions
## 01. read, filter, organise data
## 02. create summary plots

# run_DE_analyses.R
## 03. run DE analysis of paired untreated/LPS-treated samples
## 04. Spp comparison of LPS effect
## 05. Sex-specific LPS effect
## 06. Sex and age patterns in untreated samples
## 07. Sex and age patterns in LPS treated samples
## 08. Sex-specific age patterns in LPS treated samples

# run_WGCNA.R
## 09. WGCNA module analyses of LPS-treated samples

#####################

## load libraries and set working directory
library(DESeq2) 
library(edgeR) 
library(ggplot2) 
library(reshape2) 
library(patchwork)
library(gridExtra)
library(dplyr)
library(variancePartition)
library(sva)
library(clusterProfiler)
#organism<-'org.Hs.eg.db'
#library(organism, character.only = TRUE)
install.packages("./org.PPhha.eg.db", repos = NULL, type = "source")
library(org.PPhha.eg.db)
library(ggrepel)
library(ggridges)
library(ggbeeswarm)
library(ggplotify)
library(pheatmap)
library(ggupset)
library(tidyverse)
library(lme4)
library(car)
library(GO.db)
library(AnnotationDbi)
library(data.table)
library(rtracklayer)
library(ggeffects)
library(factoextra)

## create functions and global variables for use in analysis
alpha=0.05

### add extra info to results files
gene_desc <- read.delim("gene_descriptions.tsv", header = TRUE, fill = TRUE)
gene_desc <- gene_desc[!duplicated(gene_desc$gene),]
colnames(gene_desc)[2]<-"description_Phha"
gene_desc$gene_symbol_human<-NA
gene_desc$description_human<-NA
recip.blastp<-read.csv("Hs_Ph_LOCs_reciprocalbesthits.csv",h=T)
colnames(recip.blastp)[3]<-'gene'
recip.blastp<-recip.blastp[,-c(1,2,7,8)]
gene_desc<-gene_desc[!gene_desc$gene %in% recip.blastp$gene,]
gene_desc<-rbind(recip.blastp,gene_desc)
add_gene_info<-function(x){
  #x<-x[!is.na(x$padj),]#get rid of NAs
  x$sig<-FALSE
  x[x$padj<alpha & !is.na(x$padj),]$sig<-TRUE
  x$gene<-rownames(x)
  x<-merge(x,gene_desc,by='gene')
  x<-x[order(x$pvalue),]
  return(x)
}

#read in Phha gaf
gaf <- fread(
  "GCF_019186645.2_TTU_PhHast_1.1_gene_ontology.gaf.gz",
  skip = "!gaf-version"
) %>% filter(Aspect=="P")
TERM2GENE <- unique(gaf[, GO_ID, Symbol])
TERM2GENE <- unique(gaf[, .(GO_ID,Symbol)])

terms <- AnnotationDbi::select(
  GO.db,
  keys = unique(TERM2GENE$GO),
  columns = "TERM",
  keytype = "GOID"
)

TERM2NAME <- terms[, c("GOID", "TERM")]

### reduce legend sizes for GO overrepreesntation plots
addSmallLegend <- function(myPlot, pointSize = 0.75, textSize = 8, spaceLegend = 0.5) {
  myPlot + guides(shape = guide_legend(override.aes = list(size = pointSize)),
                  color = guide_legend(override.aes = list(size = pointSize))) +
    theme(legend.text  = element_text(size = textSize),
          legend.key.size = unit(spaceLegend, "lines"))
}

### Define theme for plots
SexPalette<-c("#C74955","#5090bf")#Sex
TrtPalette<-c("#888","#81ad50")#Treatment
StPalette<-c("#319ceb","#083c61")#Male status
SexStPalette<-c("#C74955","#319ceb","#083c61")#Male status
bgcolor<-"#FAF7F2"
cust.theme<-function(){
  theme_minimal() %+replace%
    theme(panel.grid=element_blank(),axis.ticks=element_line(),
          plot.background=element_rect(fill='white',colour='white'),
          panel.background=element_rect(fill=bgcolor,colour='black',linewidth = 0.8))+
    theme(plot.tag=element_text(face = 'bold'))
}

charlim=45 #limit num. characters to show on X-axis (GO term descriptions)
plot_GO_overrep.ph<-function(results_table,dir){
  gene_list_interest<-results_table[results_table$padj<alpha & !is.na(results_table$padj),]
  if(dir=="up"){
    gene_list_interest<-gene_list_interest[gene_list_interest$log2FoldChange>0,]$gene
  }else if (dir=="dn"){
    gene_list_interest<-gene_list_interest[gene_list_interest$log2FoldChange<0,]$gene
  }else{
    gene_list_interest<-gene_list_interest
  }
  go.OR<-(enricher(gene = gene_list_interest,
                   universe = results_table$gene,#list of all genes
                   TERM2GENE = TERM2GENE,
                   TERM2NAME = TERM2NAME,
                   pAdjustMethod = "BH",
                   pvalueCutoff = 1)@result)
  plot_GO_fun(go.OR)
}

run_GSE.ph<-function(results_table){
  set.seed(100)
  results_table$gene<-results_table$gene
  results_table<-results_table[!is.na(results_table[,1]),]
  genelist<-results_table$log2FoldChange
  names(genelist)<-results_table$gene
  genelist<-sort(genelist,decreasing = TRUE)

  gse.res<-(GSEA(geneList = genelist,
                 TERM2GENE = TERM2GENE,
                 TERM2NAME = TERM2NAME,
                 pAdjustMethod = "BH",
                 verbose       = FALSE,eps=0))
  gse.res<-gse.res@result
  gse.res<-gse.res[order(gse.res$p.adjust),]
  #gse.res<-gse.res[order(gse.res$p.adjust),] %>% head(n=10)

  return((gse.res))

}


base_breaks_x <- function(x){
  b <- pretty(c(0,x))
  d <- data.frame(y=-Inf, yend=-Inf, x=0, xend=max(b))
  list(geom_segment(data=d, aes(x=0, y=y, xend=xend, yend=yend), inherit.aes=FALSE),
       scale_x_continuous(breaks=b))
}


plot_GO_fun<-function(go.OR){

  go.OR<-go.OR[order(go.OR$p.adjust),]
  go.OR<-go.OR[!duplicated(go.OR$geneID),]
  go.OR<-go.OR[order(go.OR$p.adjust),] %>% head(n=8)
  min1<-min(-log10(go.OR$p.adjust))
  max1<-max(-log10(go.OR$p.adjust))
  min2<-min((go.OR$Count))
  max2<-max((go.OR$Count))
  go.OR$Description <- str_wrap(go.OR$Description, width = 40)

  return(
    addSmallLegend(
      ggplot(go.OR,aes(x=-log10(p.adjust),y=Description#,fill=-log10(p.adjust)
                       ))+
        theme_minimal()+
        theme(axis.title.y=element_blank(),panel.grid=element_blank(),plot.tag=element_text(face='bold'),
              axis.ticks.y=element_line(),axis.ticks.x=element_line(),
              #panel.background=element_rect(fill="#fcfbfa",colour='black',linewidth = 0.8,
              plot.background=element_rect(fill='white',colour='white'),
              panel.background=element_rect(fill=bgcolor,colour='white',linewidth = 0.25),
              panel.border = element_blank(),legend.direction = "horizontal",legend.position='top',legend.title=element_blank())+
        geom_segment(aes(x=0,xend=-log10(p.adjust),y=Description,group=Description),colour="#999",linewidth=0.5)+
        geom_point(size=5,shape=21,fill="#fff",stroke=1)+#aes(size=Count),shape=21)+
        scale_fill_gradient(low = "#eddd8e", high = "#ba3636", na.value = NA)+
        #scale_fill_viridis(option="A")+
        #scale_size(range=c(3,7),limits=c(min2,max2))+
        xlim(c(0,max1))+
        xlab("-log10(Padj)")+ guides(fill = "none")+base_breaks_x(-log10(go.OR$p.adjust))
    )
  )
}

plot_GSE_fun<-function(go.OR,dir,scale=FALSE,pal=NA){
  if(dir=="up" & is.na(pal)){
    go.OR<-go.OR[go.OR$NES>0,]
    col1 = "#8d8af2"
  }else if(dir=='dn' & is.na(pal)){
    go.OR<-go.OR[go.OR$NES<0,]
    col1 = "#fa9907"
  }
  else if(dir=='up' & pal=="Sex"){
    col1=SexPalette[2]
    go.OR<-go.OR[go.OR$NES>0,]
    }
  else if(dir=='dn' & pal=="Sex"){
    col1=SexPalette[1]
    go.OR<-go.OR[go.OR$NES<0,]
    }
  else{break}
  go.OR<-go.OR[order(go.OR$p.adjust),]
  #min1<-min(-log10(go.OR$p.adjust))
  min1<-0
  max1<-max(-log10(go.OR$p.adjust))
  min2<-min((go.OR$setSize))
  max2<-max((go.OR$setSize))
  if(scale==TRUE){
    go.OR<-go.OR[order(go.OR$p.adjust),] %>% head(n=10)
    charlim=40 #limit num. characters to show on X-axis (GO term descriptions)
    if(any(nchar(go.OR$Description)>charlim)){
      go.OR[nchar(go.OR$Description)>charlim,]$Description<-
        paste0(substr(go.OR[nchar(go.OR$Description)>charlim,]$Description,start=0,stop = charlim),"...")
    }
    low = "#eddd8e"
    high = "#ba3636"
    addSmallLegend(
      ggplot(go.OR,aes(x=-log10(p.adjust),y=Description))+
        theme_minimal()+
        theme(axis.title.y=element_blank(),panel.grid=element_blank(),
              axis.ticks.x=element_line(),
              #axis.line.x=element_line(),
              axis.text.x = element_text(lineheight = 0.2), plot.tag=element_text(face='bold'),
              plot.background=element_rect(fill='white',colour='white'),
              panel.background=element_rect(fill=bgcolor,colour='white',linewidth = 0.25),
              panel.border = element_blank(),legend.direction = "horizontal",legend.position='top',legend.title=element_blank())+
        geom_segment(aes(x=min1,xend=-log10(p.adjust),y=Description,group=Description),colour="#999",linewidth=0.5)+
        geom_point(shape=21,size=5,fill='white',stroke=1)+guides(fill = "none")+
        scale_fill_gradient(low = low, high = high, na.value = NA,
                            guide = guide_colorbar(frame.colour = "black", frame.linewidth = 0.25))+
        #scale_fill_viridis(option="A")+
        #scale_size(range=c(3,6),breaks = seq(10,250,40),limits = c(10, 250))+
        xlab("-log10(Padj.)")+base_breaks_x(-log10(go.OR$p.adjust))
    )
  } else{
    go.OR<-go.OR[order(go.OR$p.adjust),] %>% head(n=8)
    charlim=60 #limit num. characters to show on X-axis (GO term descriptions)
    if(any(nchar(go.OR$Description)>charlim)){
      go.OR[nchar(go.OR$Description)>charlim,]$Description<-
        paste0(substr(go.OR[nchar(go.OR$Description)>charlim,]$Description,start=0,stop = charlim),"...")
    }
    
    #gse.res$Description <- (strwrap(gse.res$Description, width = 30))
    go.OR$Description <- str_wrap(go.OR$Description, width = 35)
  return(
    addSmallLegend(
      ggplot(go.OR,aes(x=-log10(p.adjust),y=Description,fill=-log10(p.adjust)))+
        theme_minimal()+
        theme(axis.title.y=element_blank(),panel.grid=element_blank(),
              axis.ticks.x=element_line(),
              #axis.line.x=element_line(),
              axis.text.x = element_text(lineheight = 0.2), 
              plot.background=element_rect(fill='white',colour='white'),plot.tag=element_text(face='bold'),
              panel.background=element_rect(fill=bgcolor,colour='white',linewidth = 0.25),
              panel.border = element_blank(),legend.position='none',legend.title=element_blank())+
        geom_segment(aes(x=min1,xend=-log10(p.adjust),y=Description,group=Description),colour="#999",linewidth=0.5)+
        geom_point(shape=21,size=5,fill=col1,stroke=1)+guides(fill = "none")+
        #scale_fill_viridis(option="A")+
        #scale_size(range=c(3,6),breaks = seq(10,250,40),limits = c(10, 250))+
        xlab("-log10(Padj.)")+base_breaks_x(-log10(go.OR$p.adjust))
      )
    )
  }
}

### plot volcano
plot_volcano<-function(df){
  if (any(df$pvalue==0 & !is.na(df$pvalue))){
    df[df$pvalue==0 & !is.na(df$pvalue),]$pvalue<-1.520048e-299#replace 0 values for finite log-transformation
  }
  df<-df[!is.na(df$padj),]
  anno.set<-df[abs(df$log2FoldChange)>quantile(abs(df$log2FoldChange),0.95) & df$padj<0.05 | 
                 -log10(df$pvalue)>quantile(-log10(df$pvalue),0.95)  & df$padj<0.05,]
  anno.set<-anno.set[-grep("^LOC",anno.set$gene),]#don't bother display non-functionally annotated genes
  g.volcano<-ggplot(df,aes(x=log2FoldChange,y=-log10(pvalue)))+
    cust.theme()+theme(legend.position='none')+
    geom_vline(xintercept=0,linetype='dashed')+
    geom_point(aes(colour=padj<alpha),size=1.5,alpha=0.75)+scale_colour_manual(values=c("#aaaaaa","#e07575"))+
    geom_text_repel(data=anno.set,colour='black',fontface = 'italic',
                    aes(label=gene),segment.size = 0.25,size = 2,max.overlaps = 8,min.segment.length = 0)
  return(g.volcano)
}

plot_volcano.col<-function(df){
  if (any(df$pvalue==0 & !is.na(df$pvalue))){
    df[df$pvalue==0 & !is.na(df$pvalue),]$pvalue<-1.520048e-299#replace 0 values for finite log-transformation
  }
  df<-df[!is.na(df$padj),]
  anno.set<-df[abs(df$log2FoldChange)>quantile(abs(df$log2FoldChange),0.95) & df$padj<0.05 | 
                 -log10(df$pvalue)>quantile(-log10(df$pvalue),0.95)  & df$padj<0.05,]
  anno.set<-anno.set[-grep("^LOC",anno.set$gene),]#don't bother display non-functionally annotated genes
  
  g.volcano<-ggplot(df,aes(x=log2FoldChange,y=-log10(pvalue)))+
    cust.theme()+theme(legend.position='none')+
    geom_vline(xintercept=0,linetype='dashed')+
    geom_point(size=1,alpha=0.75,colour="#aaaaaa")+
    geom_point(data=df[df$sig,],aes(x=log2FoldChange,y=-log10(pvalue),colour=log2FoldChange>0),size=1,alpha=0.5)+
    scale_colour_manual(values=c("#fa9907","#8d8af2"))+
    geom_text_repel(data=anno.set,colour='black',fontface = 'italic',
                    aes(label=gene),segment.size = 0.25,size = 2,max.overlaps = 8,min.segment.length = 0)
  return(g.volcano)
}


# 01. read, filter, organise data
#####################

samples.all <- read.csv("Ph_LPS_samples.csv", header = TRUE,row.names = 1)
rownames(samples.all)<-paste0("phase",samples.all$Phase,".",samples.all$Band,".",samples.all$Trtmt)
cts.all<-read.csv("Phha_all_phases.csv",row.names=1)
hist(colSums(cts.all))
ncol(cts.all)
samples.all[!colSums(cts.all)>5e+06,]
cts.all<-cts.all[,colSums(cts.all)>5e+06]
samples.all<-samples.all[rownames(samples.all) %in% colnames(cts.all),]

summary(rownames(samples.all)==colnames(cts.all))#check sample order matches

#### IF REMOVING DUPLICATE BANDS
# samples.all$Band.Trt<-paste0(samples.all$Band,"_",samples.all$Trtmt)
# samples.all<-samples.all[!duplicated(samples.all$Band.Trt),]
# cts.all<-cts.all[,colnames(cts.all) %in% rownames(samples.all)]

hems<-read_tsv("hemoglobins.tsv") %>% dplyr::select(Symbol)
rrnas<-read_tsv("rrnas.tsv") %>% dplyr::select(Symbol)
rna.glob.seqs<-c(hems$Symbol,rrnas$Symbol)
rna.glob.seqs.cts<-data.frame(prop=colSums(cts.all[rownames(cts.all) %in% rna.glob.seqs,])/colSums(cts.all),phase=samples.all$Phase.batch)
summary(rna.glob.seqs.cts$prop)

#### remove those sequences from cts
cts.all<-cts.all[!rownames(cts.all) %in% rna.glob.seqs,]

## scale age, ensure variables are treated appropriately (e.g., band and year treated as factors)
samples.all$Age<-scale(samples.all$Est.Age)
samples.all$Band<-(factor(samples.all$Band))
samples.all$Yr<-(factor(samples.all$Yr))
colnames(samples.all)[which(colnames(samples.all)=="LN.N.L..")]<-"lnNLR"
samples.all$Phase<-samples.all$Phase.batch
samples.all$Batch<-samples.all$Phase
samples.all$social<-"group"
samples.all[samples.all$STATUS=="B" & !is.na(samples.all$STATUS),]$social<-"bach"


## make subsets for use in analysis
cts.all<-cts.all[,samples.all$Trtmt %in% c("C0","TH")]
samples.all<-samples.all[samples.all$Trtmt %in% c("C0","TH"),]

cts.all.th<-cts.all[,samples.all$Trtmt=="TH"]
samples.all.th<-samples.all[samples.all$Trtmt=="TH",]
cts.all.c0<-cts.all[,samples.all$Trtmt=="C0"]
samples.all.c0<-samples.all[samples.all$Trtmt=="C0",]

samples.paired.p5<-samples.all.c0[grep("Phase5",samples.all.c0$Phase),]$Ban_Yr_Mo
samples.paired.p5<-samples.all[samples.all$Ban_Yr_Mo %in% samples.paired.p5,]
samples.paired.p7<-samples.all[samples.all$Phase=="Phase7.1"| samples.all$Phase=="Phase7.2",]
samples.paired<-rbind(samples.paired.p5,samples.paired.p7)
cts.paired<-cts.all[,colnames(cts.all) %in% rownames(samples.paired)]

#####################
# 02. SUMMARY PLOTS

## plot age distributions
g.ages.th<-ggplot(samples.all.th,aes(x=Est.Age,fill=Sex))+cust.theme()+geom_histogram(alpha=0.75,colour='black',bins=20)+
  scale_fill_manual(values=SexPalette)+facet_grid(Sex~.)+theme(legend.position='none')+
  ggtitle("LPS-treated samples")
g.ages.c0<-ggplot(samples.all.c0,aes(x=Est.Age,fill=Sex))+cust.theme()+geom_histogram(alpha=0.75,colour='black',bins=20)+
  scale_fill_manual(values=SexPalette)+facet_grid(Sex~.)+theme(legend.position='none')+
  ggtitle("Untreated samples")
g.ages.paired<-ggplot(samples.paired[samples.paired$Trtmt=="C0",],aes(x=Est.Age,fill=Sex))+
  cust.theme()+geom_histogram(alpha=0.75,colour='black',bins=20)+
  scale_fill_manual(values=SexPalette)+facet_grid(Sex~.)+theme(legend.position='none')+
  ggtitle("Paired individuals")

g.ages.th+g.ages.c0+g.ages.paired+plot_layout(nrow=3)
#ggsave("sex_age_distribution.png",width=4,height=8)

## variance partition - exploratory (takes a while to run)

# form <- ~  Age + lnNLR + WT + (1 |Phase.batch) + (1 | Sex) + (1 | Cave)
# varPart <- fitExtractVarPartModel(cts.all.th, form, samples.all.th,n=1000)
# vp <- sortCols(varPart)
# vp<-plotVarPart(vp)$data
# g2<-ggplot(vp,aes(x=variable,y=value,fill=variable))+
#   theme_bw()+theme(panel.grid=element_blank())+
#   theme(axis.text.x=element_text(angle = 45,vjust=1, hjust=1,size=8),axis.title.y=element_blank(),
#         panel.background = element_rect(fill='white',colour='#aaaaaa',linewidth=0.25))+
#   geom_quasirandom(size=0.5,alpha=0.5,colour='#888888')+
#   geom_boxplot(colour='black',width=0.5,alpha=0.75,outlier.shape=NA)+
#   theme(legend.position='none')+ylab("Variance explained (%)")
# g2<-g2+coord_flip(ylim=c(0,100)) 
