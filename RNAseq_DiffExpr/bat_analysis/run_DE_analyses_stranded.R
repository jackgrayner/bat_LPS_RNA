# Differential expression (DE) analysis of RNA-seq data from untreated and LPS-treated blood of Phyllostomus hastatus

# load_data_functions_summarise.R
## 00. load packages, define functions
## 01. read, filter, organise data
## 02. create summary plots

# run_DE_analyses.R
## 01. run DE analysis of paired untreated/LPS-treated samples
## 02. Spp comparison of LPS effect
## 03. Sex-specific LPS effect
## 04. Sex and age patterns in untreated samples
## 05. Sex and age patterns in LPS treated samples
## 06. Sex-specific age patterns in LPS treated samples

# run_WGCNA.R
## 01. WGCNA module analyses of LPS-treated samples

#####################

# script assumes you have run load_data_functions_summarise.R

#####################
# 01. DE ANALYSIS OF PAIRED SAMPLES

## Run model
dds.paired <- DESeq(DESeqDataSetFromMatrix(
  countData = round(cts.paired),
  colData = samples.paired,
  design= ~ Trtmt+Band))
resultsNames(dds.paired)
summary(results(dds.paired, name="Trtmt_TH_vs_C0",alpha=alpha))
#res.th.vs.c0.shrunk<- add_gene_info(data.frame(lfcShrink(dds.paired, coef="Trtmt_TH_vs_C0", type="apeglm")))
res.th.vs.c0<- add_gene_info(data.frame(results(dds.paired, name="Trtmt_TH_vs_C0",alpha=alpha)))
lps.genes<-res.th.vs.c0[res.th.vs.c0$sig,]$gene
head(res.th.vs.c0)

## save results and vst counts
write.csv(res.th.vs.c0,"phase7_paired_th_vs_c0.csv",row.names = FALSE)

## inspecting some genes of interest
res.th.vs.c0[res.th.vs.c0$gene %in% c("NFKB1","IL1A","IL1B","IL6"),]
res.th.vs.c0[res.th.vs.c0$gene %in% c("TNF","NLRP3"),]
res.th.vs.c0[res.th.vs.c0$gene %in% c("IL23R","TNFRSF11A","SLC11A1"),]

## plot PCA
pca.trt<-plotPCA(vst(dds.paired),intgroup=c("Sex","Est.Age","Band","Phase.batch","Trtmt","social"),returnData=TRUE,ntop=1000)
pca.trt$Trtmt<-factor(pca.trt$Trtmt)
levels(pca.trt$Trtmt)=c("none","LPS")
p7.pca<-ggplot(pca.trt,aes(x=PC1,y=PC2,fill=Trtmt))+
  cust.theme()+
  geom_line(aes(group=Band),colour="#aaaaaa",linewidth = 0.25)+
  geom_point(size=3,shape=21)+scale_fill_manual(values=TrtPalette)+
  xlab("PC1 (51% var.)")+ylab("PC2 (8% var.)")+
  theme(legend.position = "inside",legend.title=element_blank(),
        legend.position.inside = c(0.5, 0.1),legend.direction = "horizontal",
        legend.box.background = element_rect(colour = "#999",fill="#fffff9", linewidth = 0.25))+
  guides(fill = guide_legend(override.aes = list(size = 2)))+
  coord_cartesian(xlim=c(-35,45),ylim=c(-30,22))


### Plot Volcano  for TH-affected genes
g.volcano<-plot_volcano(res.th.vs.c0)+coord_cartesian(ylim=c(0,310))

### Plot GO overrepresentation for TH-affected genes
#go.all.th.up<-plot_GO_overrep(res.th.vs.c0,'up')

### Run GSEA
gsea.all.th.up<-plot_GSE_fun(run_GSE.ph(res.th.vs.c0),'up',scale=TRUE)

### run and plot KEGG enrichment for TH-affected genes
gff_data <- readGFF("GCF_019186645.2_TTU_PhHast_1.1_genomic.gff.gz") %>% as.data.frame() %>%
  filter(type=="gene") %>% mutate(Symbol=gsub("gene-","",ID),ID=gsub("GeneID:","",Dbxref)) %>% dplyr::select("ID","Symbol")
df2<-merge(res.th.vs.c0[!is.na(res.th.vs.c0$log2FoldChange),],gff_data,by.x='gene',by.y="Symbol")
df2<-df2[order(df2$log2FoldChange,decreasing = TRUE),]
kegg_gene_list <- df2$log2FoldChange
names(kegg_gene_list) <- df2$ID
kk2 <- gseKEGG(geneList=kegg_gene_list,#organism='human',
               organism='phas',
               minGSSize= 3,maxGSSize=800,eps = 0,
               pvalueCutoff=0.05,pAdjustMethod = "BH",
               keyType="ncbi-geneid")@result

kk2<-head(kk2,n=10)
kk2$Count<-kk2$setSize
kk2$Description<-gsub(" - Phyllostomus.*","",kk2$Description)
charlim=40 #limit num. characters to show on X-axis (GO term descriptions)
if(any(nchar(kk2$Description)>charlim)){
  kk2[nchar(kk2$Description)>charlim,]$Description<-
    paste0(substr(kk2[nchar(kk2$Description)>charlim,]$Description,start=0,stop = charlim),"...")
}
### set axis lims 
min1<-min(-log10(kk2$p.adjust))-0.5
max1<-max(-log10(kk2$p.adjust))+0.5
min2<-min((kk2$setSize))
max2<-max((kk2$setSize))
dotplot.kegg<-ggplot(kk2,aes(x=-log10(p.adjust),y=Description,fill=-log10(p.adjust)))+
  theme_minimal()+theme(axis.title.y=element_blank(),panel.grid=element_blank(),plot.background=element_rect(fill='white',colour='white'),
                        panel.background=element_rect(fill=bgcolor,colour='white',linewidth = 0.25),panel.border = element_blank(),
                        legend.direction = "horizontal",legend.position='top',axis.ticks.x=element_line(),,legend.title=element_blank())+
  geom_segment(aes(x=0,xend=-log10(p.adjust),y=Description,group=Description),colour="#999",linewidth=0.5)+
  geom_point(shape=21,size=5,fill='white',stroke=1)+
  scale_fill_gradient(low = "#eddd8e", high = "#ba3636", na.value = NA)+
  scale_size(range=c(3,7),limits=c(min2,max2))+
  xlim(c(0,max1))+xlab("-log10(Padj)")+ guides(fill = "none")+
  base_breaks_x(-log10(kk2$p.adjust))


#####################
# 04. SPP COMPARISON -> create multi spp heatmap of LPS genes
lps<-read.table("lps_GO_genes.txt",h=F)
lps<-lps$V1

bat.lfc<-res.th.vs.c0
bab.lfc<-read.csv("../baboon_reanalysis/baboon_LPS.csv") %>% mutate(log2FoldChange=-log2FoldChange)#correct contrast direction
mac.lfc<-read.csv("../macaque_reanalysis/macaque_LPS.csv") %>% mutate(log2FoldChange=-log2FoldChange)
pig.lfc<-read.csv("../pig_reanalysis/pig_LPS.csv")

## define significant genes in each spp.
bat.sig<-bat.lfc[bat.lfc$padj<0.05  & !is.na(bat.lfc$padj),]$gene
bab.sig<-bab.lfc[bab.lfc$padj<0.05 & !is.na(bab.lfc$padj),]$gene
mac.sig<-mac.lfc[mac.lfc$padj<0.05 & !is.na(mac.lfc$padj),]$gene
pig.sig<-pig.lfc[pig.lfc$padj<0.05 & !is.na(pig.lfc$padj),]$gene

## create vector of LPS GO term genes sig. in at least one spp. 
lps<-lps[lps %in% c(bat.sig,bab.sig,mac.sig,pig.sig)]

## create a heatmap of the LPS GO term genes
bat.lfc1<-bat.lfc[bat.lfc$gene %in% lps,c("gene","log2FoldChange")] %>% `colnames<-`(c("gene","bat"))
bab.lfc1<-bab.lfc[bab.lfc$gene %in% lps,c("gene","log2FoldChange")] %>% `colnames<-`(c("gene","baboon"))
mac.lfc1<-mac.lfc[mac.lfc$gene %in% lps,c("gene","log2FoldChange")] %>% `colnames<-`(c("gene","macaque"))
pig.lfc1<-pig.lfc[pig.lfc$gene %in% lps,c("gene","log2FoldChange")] %>% `colnames<-`(c("gene","pig"))

imp.gene.lfc<-left_join(bat.lfc1,pig.lfc1,by="gene") %>% left_join(.,bab.lfc1,by='gene') %>% left_join(.,mac.lfc1,by='gene')
imp.gene.lfc <- data.frame(imp.gene.lfc[,-1], row.names = imp.gene.lfc[,1])
imp.gene.lfc<-imp.gene.lfc[complete.cases(imp.gene.lfc),]

neg_colors <- colorRampPalette(c("#5a9fdb", "#ffffff"))(10)
pos_colors <- colorRampPalette(c("#f7f2e1","#f2d479","#f5ad1d", "#d62302"))(20)
my_colors  <- c(neg_colors, pos_colors)

breaks <- c(
  seq(min(imp.gene.lfc, na.rm = TRUE), 0, length.out = 10),
  seq(0, max(imp.gene.lfc, na.rm = TRUE), length.out = 20)[-1]
)

## transpose dataframe, add significance annotations
imp.gene.lfc.t<-data.frame((imp.gene.lfc))
anno_col.lps<-data.frame(lps.gene=factor(as.integer(rownames(imp.gene.lfc.t) %in% lps)))
rownames(anno_col.lps)<-rownames(imp.gene.lfc.t)
anno_col.dge<-data.frame(macaque=case_when(rownames(imp.gene.lfc.t) %in% mac.sig ~ "Y",.default = "N"),
                         baboon=case_when(rownames(imp.gene.lfc.t) %in% bab.sig ~ "Y",.default = "N"),
                         pig=case_when(rownames(imp.gene.lfc.t) %in% pig.sig ~ "Y",.default = "N"),
                         bat=case_when(rownames(imp.gene.lfc.t) %in% bat.sig ~ "Y",.default = "N")
)
rownames(anno_col.dge)<-rownames(imp.gene.lfc.t)
my_colour=list('macaque' = c("N"="white","Y"='black'),
               'baboon' = c("N"="white","Y"='black'),
               'pig' = c("N"="white","Y"='black'),
               'bat' = c("N"="white","Y"='black'))

# create heatmap
spp.lps.heatmap.vert<-(pheatmap((imp.gene.lfc.t),cluster_cols = FALSE,cluster_rows = TRUE,
                           border_color = "#666",treeheight_col = 10,angle_row = 90,treeheight_row = 0,cutree_rows = 9,
                           color = my_colors,breaks=breaks,na_col = "#bbbbbb",fontsize_row = 7.5,fontsize_col = 10,
                           annotation_row = anno_col.dge,annotation_colors = my_colour,annotation_legend = FALSE))
  
## now create plots of correlations in LPS response across one-to-one orthologs
sc_orthos<-read.table("../orthofinder_dir/single_copy_ortho_groups.txt",h=T) %>% `colnames<-`(c("OG","V2","V3","V4","V5"))

#Augh!!! the column orders are not consistently separated species!!! It took me forever to work out why I was losing so many
sc_orthos<-melt(sc_orthos,id.vars = "OG") %>% dplyr::select(OG,value)
nrow(sc_orthos)/4

add_prot_acc<-function(spp,df){
  gff<-Sys.glob(paste0("../",spp,"*/GCF*.gff.gz"))
  gff_data <- import(gff) %>% as.data.frame() 
  annot <- gff_data %>%
    dplyr::filter(type == "CDS") %>% 
    dplyr::select(gene,Name)
  
  new.df <- df %>%
    left_join(annot, by = "gene") %>% distinct()

  new.df<-new.df[new.df$Name %in% sc_orthos$value,]
  
  new.df <- new.df %>% dplyr::select(gene,Name,log2FoldChange,pvalue,padj,sig) %>% inner_join(sc_orthos,by = c("Name" = "value"))
  colnames(new.df)[1:6] <- paste0(
    colnames(new.df)[1:6],".",
    spp
  )
  return(new.df)
}

bab.prot<-add_prot_acc("baboon",bab.lfc)
mac.prot<-add_prot_acc("macaque",mac.lfc)
pig.prot<-add_prot_acc("pig",pig.lfc)
bat.prot<-add_prot_acc("bat",bat.lfc)

library(purrr)

prot.merged <- purrr::reduce(
  list(bab.prot, mac.prot, pig.prot, bat.prot),
  inner_join,
  by = "OG",
)

g.cor.mac<-ggplot(prot.merged,aes(x=log2FoldChange.bat,y=log2FoldChange.macaque))+cust.theme()+
  xlab("bat Log2FC")+ylab("macaque Log2FC")+
  geom_point(data=prot.merged[prot.merged$sig.bat | prot.merged$sig.macaque,],
             aes(x=log2FoldChange.bat,y=log2FoldChange.macaque,colour=paste(sig.bat,sig.macaque)),alpha=0.85,size=1.5)+
  geom_hline(yintercept=0,linetype='dotted')+geom_vline(xintercept=0,linetype='dotted')+
  theme(legend.position=c(4,2.5))+scale_colour_manual(values=c("#0fab7a","#EF6F6C","#444D5D"))+
  ylim(c(-3.25,5))+
  geom_text_repel(data=prot.merged[prot.merged$sig.macaque & prot.merged$sig.bat,],aes(x=log2FoldChange.bat,y=log2FoldChange.macaque,label=gene.macaque),
                  size=2,fontface='italic',alpha=1,max.overlaps = 10,segment.size = 0.25,min.segment.length = 0)


## define up-regulated genes
bat.sig.2<-prot.merged[prot.merged$sig.bat & prot.merged$log2FoldChange.bat>0,]$OG
bab.sig.2<-prot.merged[prot.merged$sig.baboon & prot.merged$log2FoldChange.baboon>0,]$OG
mac.sig.2<-prot.merged[prot.merged$sig.macaque & prot.merged$log2FoldChange.macaque>0,]$OG
pig.sig.2<-prot.merged[prot.merged$sig.pig & prot.merged$log2FoldChange.pig>0,]$OG

## ggplot2 compatible upset plot
gg.up.df<-data.frame(bat=prot.merged$OG %in% bat.sig.2,
                     baboon=prot.merged$OG %in% bab.sig.2,
                     macaque=prot.merged$OG %in% mac.sig.2,
                     pig=prot.merged$OG %in% pig.sig.2,row.names = prot.merged$OG)

tidy_up_spp <- gg.up.df %>%
  as_tibble(rownames = "gene") %>%
  gather(spp, Member, -gene) %>%
  filter(Member) %>%
  dplyr::select(- Member)

tidy_up_spp<-tidy_up_spp %>%
  group_by(gene) %>%
  summarize(spp = list(spp))

tidy_up_spp$unique=TRUE
tidy_up_spp[lengths(tidy_up_spp$spp)>1,]$unique<-FALSE

upset.plot<-ggplot(tidy_up_spp,aes(x = spp,fill=unique)) + cust.theme()+
  geom_text(stat='count', aes(label=after_stat(count)), vjust=-1,size=2.75) +
  geom_bar(colour="#555555") +scale_fill_manual(values=c("#ccc","#888"))+
  scale_x_upset()+theme(panel.grid=element_blank(),legend.position=c(0.8,0.8))+
  scale_y_continuous(breaks = NULL, lim = c(0, 1050), name = "",expand=c(0,0))+
  #ylim(c(0,1050))+
  theme(axis.title.x=element_blank(),axis.title.y=element_text())+ylab("Count")

## plot fig 1 - combine panels outside of R
ggsave("fig1_vert_pan1.svg",height=11,width=8,plot=
         grid.arrange(p7.pca+labs(tag="A"),g.volcano+labs(tag="B"),
                      gsea.all.th.up+labs(tag="D"),dotplot.kegg+labs(tag="E"),
                      upset.plot+labs(tag="F"),g.cor.mac+labs(tag="G"),heights=c(1,0.9,1)))
ggsave("fig1_vert_pan2.svg",height=11,width=3,plot=
         (as.ggplot(spp.lps.heatmap.vert)+labs(tag="C")))


## test overrepresentation of LPS-responsive genes that are shared/unique across spp.
table(gg.up.df$bat,gg.up.df$baboon | gg.up.df$macaque | gg.up.df$pig)
fisher.test(table(gg.up.df$bat,gg.up.df$baboon | gg.up.df$macaque | gg.up.df$pig))

bats.other.lps<-rownames(gg.up.df[gg.up.df$bat & (gg.up.df$baboon | gg.up.df$macaque | gg.up.df$pig),])

bats.only.lps<-rownames(gg.up.df[gg.up.df$bat & !(gg.up.df$baboon | gg.up.df$macaque | gg.up.df$pig),])

#go overrep for bat only
bats.only.lps.gene<-merge(bats.only.lps,bat.prot,by.x=1,by.y="OG")
bats.only.lps.gene<-bats.only.lps.gene$gene.bat

go.OR.batonly<-enricher(gene = bats.only.lps.gene,
                  universe = bat.prot$gene.bat,#list of all genes
                  TERM2GENE = TERM2GENE,
                  TERM2NAME = TERM2NAME,
                  pAdjustMethod = "BH",
                  pvalueCutoff = 1)@result
plot_GO_fun(go.OR.batonly)+labs(title="Bat only")

#go overrep for bat and other mammal
bats.other.lps.gene<-merge(bats.other.lps,bat.prot,by.x=1,by.y="OG")
bats.other.lps.gene<-bats.other.lps.gene$gene.bat

go.OR.bat.shared<-enricher(gene = bats.other.lps.gene,
                universe = bat.prot$gene.bat,#list of all genes
                TERM2GENE = TERM2GENE,
                TERM2NAME = TERM2NAME,
                pAdjustMethod = "BH",
                pvalueCutoff = 1)@result

plot_GO_fun(go.OR.batonly)+labs(title="Bat only")+geom_vline(xintercept=1.3,linetype='dashed',colour='darkred')+
  plot_GO_fun(go.OR.bat.shared)+labs(title="Bat and >= one other mammal")+geom_vline(xintercept=1.3,linetype='dashed',colour='darkred')+
  plot_layout(nrow=2,ncol=1)

ggsave("bat_other_GOoverrep.png",dpi=600,height=7,width=5)

#####################
# 03.5. PCA of all samples (not just paired)

## Run model
dds.all <- DESeq(DESeqDataSetFromMatrix(
  countData = round(cts.all),
  colData = samples.all,
  design= ~ 1))
resultsNames(dds.all)

#run prcomp

# calculate the variance for each gene
vst.all<-assay(vst(dds.all))
rv <- rowVars(vst.all)
ntop <- 1000
select <- order(rv, decreasing=TRUE)[seq_len(min(ntop, length(rv)))]
pca <- prcomp(t(vst.all[select,]))

pca.cont<-get_pca_var(pca)$contrib
pca.cont<-pca.cont[,1]
pca.cont<-sort(pca.cont,decreasing = TRUE)

pca.cont.df<-data.frame(gene=names(pca.cont),cont=pca.cont,cum.cont=NA)
for (i in c(1:nrow(pca.cont.df))){
  pca.cont.df[i,]$cum.cont<-sum(pca.cont.df[c(1:i),]$cont)
}

top90pct.conts<-pca.cont.df[which(pca.cont.df$cum.cont<90),]$gene

go.OR.top1000<-enricher(gene = top90pct.conts,
                        universe = rownames(vst.all),#list of all genes
                        TERM2GENE = TERM2GENE,
                        TERM2NAME = TERM2NAME,
                        pAdjustMethod = "BH",
                        pvalueCutoff = 1)@result
g.go.OR.top1000<-plot_GO_fun(go.OR.top1000)+theme(axis.text.y=element_text(size=8))



#run PCA
pca.all<-plotPCA(vst(dds.all),intgroup=c("Sex","Est.Age","Band","Phase.batch","Trtmt","lnNLR","STATUS","social"),returnData=TRUE,ntop=1000)
pca.all$Trtmt<-factor(pca.all$Trtmt)
levels(pca.all$Trtmt)=c("none","LPS")
plotPCA(vst(dds.all),intgroup="Trtmt",returnData=FALSE,ntop=1000) #to get %var explained
pca.all$trt<-factor(pca.all$Trtmt)
levels(pca.all$trt)=c("none","LPS")
#change pc1 direction for interpretability
pca.all$PC1=-pca.all$PC1

#plot PCA (PC1 negated for interpreation - so higher PC1 = more different from untreated samples)
all.pca<-ggplot(pca.all,aes(x=PC1,y=PC2,fill=trt))+
  cust.theme()+
  geom_line(data=pca.all[rownames(pca.all) %in% row.names(pca.trt),],aes(group=Band),colour="#aaaaaa",linewidth = 0.25)+
  geom_point(size=2,shape=21,stroke=0.35)+scale_fill_manual(values=TrtPalette)+
  xlab("PC1 (47% var.)")+ylab("PC2 (8% var.)")+
  theme(legend.position='left')+labs(fill="Treatment")

#create sex.status variable
pca.all[!pca.all$STATUS %in% c("B","H"),]$STATUS<-NA
pca.all$sex.status<-paste0(pca.all$Sex,"_",pca.all$STATUS)

## plot differences in PC1 between untreated and LPS treated samples
pca.paired<-pca.all[rownames(pca.all) %in% rownames(samples.paired),]
pca.paired$phase.band<-paste0(pca.paired$Phase.batch,".",pca.paired$Band)
pca.paired<-merge(pca.paired[pca.paired$Trtmt=="none",],
                  pca.paired[pca.paired$Trtmt=="LPS",],by="phase.band")
rownames(pca.paired)<-pca.paired$phase.band 
pca.paired$diff<-pca.paired$PC1.y-pca.paired$PC1.x

## run LM of PC1, testing sex and age effects
lm.pca.paired<-lmer(diff~Sex.x*Est.Age.x+(1|Phase.batch.x),data=pca.paired)
#lm.pca.paired<-lmer(diff~Sex.x*Est.Age.x+lnNLR.x+(1|Phase.batch.x),data=pca.paired)
#lm.pca.paired<-lmer(diff~Sex.x*Est.Age.x+social.x+(1|Phase.batch.x),data=pca.paired)# no social effect
plot(lm.pca.paired)
qqnorm(resid(lm.pca.paired))
qqline(resid(lm.pca.paired))
car::Anova(lm.pca.paired,type="III")#sex * age interaction

#create predicted value for plot
max.m.age<-ceiling(max(pca.paired[pca.paired$Sex.x=="M",]$Est.Age.x))+1
max.f.age<-ceiling(max(pca.paired[pca.paired$Sex.x=="F",]$Est.Age.x))+1
min.age<-floor(min(pca.paired$Est.Age.x))
pcdiff<-data.frame(ggpredict(lmer(diff~Sex.x*Est.Age.x+(1|Phase.batch.x),data=pca.paired),terms = c("Est.Age.x","Sex.x")))
pcdiff<-pcdiff[!(pcdiff$group=="M" & pcdiff$x>max.m.age) & !(pcdiff$group=="F" & pcdiff$x>max.f.age) ,]
#add age=1 interval
pcdiff[c(1:2),]<-rbind(data.frame((pcdiff[pcdiff$x==0 & pcdiff$group=="F",c(1:5)]+
                    pcdiff[pcdiff$x==2 & pcdiff$group=="F",c(1:5)])/2,group="F"),
  data.frame((pcdiff[pcdiff$x==0 & pcdiff$group=="M",c(1:5)]+
              pcdiff[pcdiff$x==2 & pcdiff$group=="M",c(1:5)])/2,group="M"))

p7.pcdiff<-ggplot(pca.paired,aes(x=Est.Age.x,y=diff,fill=Sex.x))+
  cust.theme()+
  geom_line(data=pcdiff,aes(x=x,y=predicted,colour=group),inherit.aes=FALSE,linewidth=1)+
  geom_ribbon(data=pcdiff,aes(x=x,ymin = conf.low,ymax=conf.high,fill=group),alpha=0.25,inherit.aes=FALSE,show.legend=FALSE)+
  geom_point(shape=21,size=2,stroke=0.25,alpha=0.8)+
  scale_colour_manual(values=SexPalette)+
  scale_fill_manual(values=SexPalette)+
  labs(fill="Sex",colour='Sex',x="Age",y="PC1 difference")+
  xlim(c(min.age,max.f.age))

#full LPS sample

#plot differences in PC1 between LPS-treated samples
#lm.pca.all.int<-lmer(PC1~Sex*Est.Age+(1|Phase.batch),data=pca.all[pca.all$Trtmt=="LPS",])
lm.pca.all<-lmer(PC1~Sex+Est.Age+(1|Phase.batch),data=pca.all[pca.all$Trtmt=="LPS",])
#lm.pca.all<-lmer(PC1~Sex+Est.Age+(1|Phase.batch),data=pca.all[pca.all$Trtmt=="none",])
#lm.pca.all<-lmer(PC1~Sex+Est.Age+lnNLR+(1|Phase.batch),data=pca.trt[pca.trt$Trtmt=="TH",])
plot(lm.pca.all)
qqnorm(resid(lm.pca.all))
qqline(resid(lm.pca.all))
#car::Anova(lm.pca.all.int,type="III")#no sex * age interaction
car::Anova(lm.pca.all,type="II")
vif(lm.pca.all)

max.m.age<-ceiling(max(pca.all[pca.all$Sex=="M",]$Est.Age))+1
max.f.age<-ceiling(max(pca.all[pca.all$Sex=="F",]$Est.Age))+1

test<-data.frame(ggpredict(lm.pca.all,terms = c("Est.Age","Sex")))
test<-test[!(test$group=="M" & test$x>max.m.age) & !(test$group=="F" & test$x>max.f.age),]

library(ggbeeswarm)
test<-data.frame(ggpredict(lm.pca.all,terms = c("Sex")))
test$Sex<-test$x

g.pcall.th<-ggplot(pca.all[pca.all$Trtmt=="LPS",],aes(x=Sex,y=PC1,fill=Sex,colour=Sex))+
  cust.theme()+#geom_smooth(method='lm')+
  geom_quasirandom(alpha=0.75,shape=21,stroke=0.25,size=2)+
  geom_errorbar(data=test,aes(x=Sex,ymin=conf.low,ymax=conf.high),
                lineend = 'square',inherit.aes=FALSE,width=0.2)+
  geom_point(data=test,aes(x=Sex,y=predicted,fill=Sex),inherit.aes=FALSE,size=3,shape=21)+
  scale_fill_manual(values=SexPalette)+
  scale_colour_manual(values=SexPalette)+
  ylab("PC1 (47% var.)")+xlab("Sex")+
  theme(legend.position='left')+labs(fill="Sex")


#####################
# 05. SEX-SPECIFIC LPS EFFECTS

dds.trt.m <- DESeq(DESeqDataSetFromMatrix(
  countData = round(cts.paired[,samples.paired$Sex=="M"]),
  colData = samples.paired[samples.paired$Sex=="M",],
  design= ~ Trtmt+Band))
summary((results(dds.trt.m, name="Trtmt_TH_vs_C0",alpha=alpha)))
res.th.vs.c0.m<- add_gene_info(data.frame(results(dds.trt.m, name="Trtmt_TH_vs_C0",alpha=alpha)))

dds.trt.f <- DESeq(DESeqDataSetFromMatrix(
  countData = round(cts.paired[,samples.paired$Sex=="F"]),
  colData = samples.paired[samples.paired$Sex=="F",],
  design= ~ Trtmt+Band))
summary((results(dds.trt.f, name="Trtmt_TH_vs_C0",alpha=alpha)))
res.th.vs.c0.f<- add_gene_info(data.frame(results(dds.trt.f, name="Trtmt_TH_vs_C0",alpha=alpha)))

write.csv(res.th.vs.c0.m,"./phase7_paired_th_vs_c0_male_only.csv",row.names = FALSE)
write.csv(res.th.vs.c0.m,"./phase7_paired_th_vs_c0_female_only.csv",row.names = FALSE)

table(res.th.vs.c0.m$sig,res.th.vs.c0.f$sig)

## compare logFC
fm_slopes<-merge(res.th.vs.c0.f,res.th.vs.c0.m,by='gene')
fm_slopes$Trt_female=fm_slopes$log2FoldChange.x
fm_slopes$Trt_male=fm_slopes$log2FoldChange.y
fm_slopes$P_female=fm_slopes$padj.x
fm_slopes$P_male=fm_slopes$padj.y
fm_slopes$geneset<-"All genes"

fm_slopes.sig<-fm_slopes[(fm_slopes$sig.x | fm_slopes$sig.y),]
fm_slopes.conc<-fm_slopes[(fm_slopes$sig.x | fm_slopes$sig.y) & (fm_slopes$Trt_female*fm_slopes$Trt_male)>0,]
nrow(fm_slopes.sig)
nrow(fm_slopes.conc)

#fm_slopes<-fm_slopes.conc

### test correlation across all genes
cor.test(fm_slopes$Trt_female,fm_slopes$Trt_male)
### test correlation across LPS-responsive genes
cor.test(fm_slopes[fm_slopes$gene %in% res.th.vs.c0[res.th.vs.c0$sig,]$gene,]$Trt_female,
         fm_slopes[fm_slopes$gene %in% res.th.vs.c0[res.th.vs.c0$sig,]$gene,]$Trt_male)

g.fm_slopes<-ggplot(fm_slopes[fm_slopes$gene %in% res.th.vs.c0[res.th.vs.c0$sig,]$gene,],aes(x=Trt_female,y=Trt_male))+
  geom_point(data=fm_slopes,colour='#aaaaaa',size=1,aes(x=Trt_female,y=Trt_male))+
  geom_point(size=1,colour="#ed7272")+
  #geom_smooth(method='lm')+
  geom_abline(intercept=0,slope=1,colour='black',linewidth=0.5,linetype='dashed')+
  annotate(geom = 'text',x=8,y=-3,label="r = 0.961",colour="#ed7272")+
  annotate(geom = 'text',x=8,y=-4,label="r = 0.832",colour="#aaaaaa")+
  cust.theme()+xlab("Trt log2FC in females")+ylab("Trt log2FC in males")

### now keep only concordant, sig genes
summary(fm_slopes$gene %in% res.th.vs.c0[res.th.vs.c0$sig,]$gene)
fm_slopes<-fm_slopes[fm_slopes$Trt_female*fm_slopes$Trt_male>0 & 
                       fm_slopes$gene %in% res.th.vs.c0[res.th.vs.c0$sig,]$gene,]

### test difference across LPS-responsive, concordant genes
t.test(fm_slopes[fm_slopes$gene %in% res.th.vs.c0[res.th.vs.c0$sig,]$gene,]$Trt_female,
       fm_slopes[fm_slopes$gene %in% res.th.vs.c0[res.th.vs.c0$sig,]$gene,]$Trt_male,paired=TRUE)

### plot differences in slope
fm_slopes$diff<-abs(fm_slopes$Trt_male)-abs(fm_slopes$Trt_female)
summary(fm_slopes$diff)

library(ggridges)
g.slope<-ggplot(fm_slopes,aes(x=diff,y=1))+
  geom_density_ridges2(scale = 0.85,alpha=1,colour='white',linewidth=0)+
  geom_boxplot(width=0.2,outlier.shape = NA,alpha=0.5,fill='white')+
  geom_vline(xintercept=0,linetype='dashed')+
  cust.theme()+theme(axis.text.y=element_blank(),legend.position='left',
                     axis.title.y=element_blank(),axis.ticks.y=element_blank(),legend.title=element_blank())+
  xlab('male abs. logFC - female abs. logFC')+
  coord_cartesian(xlim=c(-0.75,0.75))

ggsave('sex-specific_Trt_effect.png',
       plot=(g.fm_slopes+labs(tag="A",title='Sex correlation')+g.slope+labs(tag="B",title='Sex differences in LPS response'))+
         plot_layout(widths=c(1,1.2)),
       dpi=600,height=3.5,width=7)


#####################
# 06. VARIATION IN UNTREATED SAMPLES - BOTH SEXES

#test sex and sex effects across all C0 samples
dds.all.c0 <- DESeq(DESeqDataSetFromMatrix(
  countData = round(cts.all.c0[,!is.na(samples.all.c0$lnNLR)]),
  colData = samples.all.c0[!is.na(samples.all.c0$lnNLR),],
  design= ~ Sex+Age+#lnNLR+#including lnNLR or not has massive effect on sex-biased genes
    Phase))
resultsNames(dds.all.c0)
summary((results(dds.all.c0, name="Age",alpha=alpha)))
summary((results(dds.all.c0, name="Sex_M_vs_F",alpha=alpha)))
# summary((results(dds.all.c0, name="lnNLR",alpha=alpha)))
# summary((results(dds.all.c0, name="SexM.Age",alpha=alpha)))
dds.trt.c0.age<-add_gene_info(data.frame(results(dds.all.c0, name="Age",alpha=alpha)))
dds.trt.c0.sex<-add_gene_info(data.frame(results(dds.all.c0, name="Sex_M_vs_F",alpha=alpha)))
write.csv(dds.trt.c0.age,"./phases3-7_C0_age_effect.csv",row.names = FALSE)
write.csv(dds.trt.c0.sex,"./phases3-7_C0_sex_effect.csv",row.names = FALSE)


#####################
# 07. VARIATION IN LPS-TREATED SAMPLES - BOTH SEXES

#test sex and sex effects across all TH samples
dds.all.th <- DESeq(DESeqDataSetFromMatrix(
  countData = round(cts.all.th),
  #countData = round(cts.all.th[,!is.na(samples.all.th$lnNLR)]),#for running lnNLR model
  colData = samples.all.th,
  #colData = samples.all.th[!is.na(samples.all.th$lnNLR),],#for running lnNLR model
  design= ~ Sex+Age+#lnNLR+#including lnNLR or not has massive effect on sex-biased genes
    Phase))
resultsNames(dds.all.th)
summary((results(dds.all.th, name="Age",alpha=alpha)))
summary((results(dds.all.th, name="Sex_M_vs_F",alpha=alpha)))
#summary((results(dds.all.th, name="lnNLR",alpha=alpha)))

dds.trt.th.age<-add_gene_info(data.frame(results(dds.all.th, name="Age",alpha=alpha)))
dds.trt.th.sex<-add_gene_info(data.frame(results(dds.all.th, name="Sex_M_vs_F",alpha=alpha)))
table(dds.trt.th.age$sig)
table(dds.trt.th.sex$sig)
write.csv(dds.trt.th.age,"./phases3-7_TH_age_effect.csv",row.names = FALSE)
write.csv(dds.trt.th.sex,"./phases3-7_TH_sex_effect.csv",row.names = FALSE)

#pca
pca.sexage<-plotPCA(vst(dds.all.th),intgroup=c("Sex","Est.Age","Band","Phase.batch","STATUS","social","lnNLR"),returnData=TRUE,ntop=1000)
plotPCA(vst(dds.all.th),intgroup=c("Sex"),ntop=1000)
sexage.pca<-ggplot(pca.sexage,aes(x=PC1,y=PC2,colour=Sex,shape=STATUS))+
  cust.theme()+
  geom_point(size=3,alpha=0.75)+scale_colour_manual(values=SexPalette)+
  xlab("PC1 (18% var.)")+ylab("PC2 (14% var.)")+
  guides(fill = guide_legend(override.aes = list(size = 2)))

#are sex-biased genes overrepresented for LPS-affected genes
dds.trt.th.sex<-dds.trt.th.sex[!is.na(dds.trt.th.sex$padj),]
dds.trt.th.sex$LPS_affected<-FALSE
dds.trt.th.sex[dds.trt.th.sex$gene %in% lps.genes,]$LPS_affected<-TRUE
table(dds.trt.th.sex$sig,dds.trt.th.sex$LPS_affected)
fisher.test(table(dds.trt.th.sex$sig,dds.trt.th.sex$LPS_affected))

#are age-associated genes overrepresented for LPS-affected genes
dds.trt.th.age<-dds.trt.th.age[!is.na(dds.trt.th.age$padj),]
dds.trt.th.age$LPS_affected<-FALSE
dds.trt.th.age[dds.trt.th.age$gene %in% lps.genes,]$LPS_affected<-TRUE
table(dds.trt.th.age$sig,dds.trt.th.age$LPS_affected)
fisher.test(table(dds.trt.th.age$sig,dds.trt.th.age$LPS_affected))

#plot sex-associated genes from lps-treated samples in C0 samples
dds.sex.c0.th.thsig<-merge(dds.trt.c0.sex,dds.trt.th.sex[dds.trt.th.sex$sig,],by="gene")
cor.test(dds.sex.c0.th.thsig$log2FoldChange.x,dds.sex.c0.th.thsig$log2FoldChange.y,method = 'spearman')
dds.sex.c0.th.thsig.conc<-dds.sex.c0.th.thsig[dds.sex.c0.th.thsig$log2FoldChange.x*dds.sex.c0.th.thsig$log2FoldChange.y>0,]
t.test(abs(dds.sex.c0.th.thsig.conc$log2FoldChange.x),abs(dds.sex.c0.th.thsig.conc$log2FoldChange.y),paired=TRUE)

g.c0.th.sexcomp<-ggplot(dds.sex.c0.th.thsig,aes(x=log2FoldChange.x,y=log2FoldChange.y,fill=log2FoldChange.x*log2FoldChange.y>0))+
  cust.theme()+
  geom_hline(yintercept = 0,linetype='dashed',linewidth=0.25)+
  geom_vline(xintercept = 0,linetype='dashed',linewidth=0.25)+
  geom_abline(intercept=0,slope=1,linetype='solid',linewidth=0.25)+
  geom_point(shape=21,alpha=0.75,stroke=0.25)+#geom_smooth(method='lm')+
  coord_cartesian(xlim=c(-2,3),ylim=c(-2,3))+
  theme(legend.position='none')+labs(subtitle="Sex-biased",tag="B",x='Untreated log2FC',y='LPS-treated log2FC')+
  scale_fill_manual(values=c("#aaaaaa","#b459ff"))+
  annotate("text",x=2,y=-1,label='rho = 0.66\nP < 0.001',size=3)

#plot age-associated genes from lps-treated samples in C0 samples
dds.age.c0.th.thsig<-merge(dds.trt.c0.age,dds.trt.th.age[dds.trt.th.age$sig,],by="gene")
cor.test(dds.age.c0.th.thsig$log2FoldChange.x,dds.age.c0.th.thsig$log2FoldChange.y,method = 'spearman')
dds.age.c0.th.thsig.conc<-dds.age.c0.th.thsig[dds.age.c0.th.thsig$log2FoldChange.x*dds.age.c0.th.thsig$log2FoldChange.y>0,]
t.test(abs(dds.age.c0.th.thsig.conc$log2FoldChange.x),abs(dds.age.c0.th.thsig.conc$log2FoldChange.y),paired=TRUE)

g.c0.th.agecomp<-ggplot(dds.age.c0.th.thsig,aes(x=log2FoldChange.x,y=log2FoldChange.y,fill=log2FoldChange.x*log2FoldChange.y>0))+
  cust.theme()+
  geom_hline(yintercept = 0,linetype='dashed',linewidth=0.25)+
  geom_vline(xintercept = 0,linetype='dashed',linewidth=0.25)+
  geom_abline(intercept=0,slope=1,linetype='solid',linewidth=0.25)+
  geom_point(shape=21,alpha=0.75,stroke=0.25)+#geom_smooth(method='lm')+
  coord_cartesian(xlim=c(-1.6,1.15),ylim=c(-1.6,1.15))+
  theme(legend.position='none')+labs(subtitle="Age-associated",tag="E",x='Untreated log2FC',y='LPS-treated log2FC')+
  scale_fill_manual(values=c("#aaaaaa","#E3E7AF"))+
  annotate("text",x=0.75,y=-1.25,label='rho = 0.80\nP < 0.001',size=3)

dds.trt.th.sex1<-dds.trt.th.sex
#dds.trt.th.sex1$log2FoldChange=dds.trt.th.sex1$log2FoldChange

sex.vol<-plot_volcano.col(dds.trt.th.sex1[-log10(dds.trt.th.sex1$pvalue)<12,])+
  labs(title='Sex-biased',x='log2FC')+scale_colour_manual(values=(SexPalette))+
  theme(plot.title=element_text(hjust = 0.5))
age.vol<-plot_volcano.col(dds.trt.th.age)+
  labs(title='Age-associated',x='log2FC')+
  theme(plot.title=element_text(hjust = 0.5))

gse.f.up<-plot_GSE_fun(run_GSE.ph(dds.trt.th.sex),dir='dn',pal="Sex")+ labs(subtitle="Sex: F up (log2FC < 0)")
gse.m.up<-plot_GSE_fun(run_GSE.ph(dds.trt.th.sex),dir='up',pal="Sex")+ labs(subtitle="Sex: M up (log2FC > 0)")

gse.age.up<<-plot_GSE_fun(run_GSE.ph(dds.trt.th.age),'up')+ labs(subtitle="Age: up (log2FC > 0)")
gse.age.dn<-plot_GSE_fun(run_GSE.ph(dds.trt.th.age),'dn')+ labs(subtitle="Age: down (lo2gFC < 0)")

ggsave('fig2_new.png',
       plot=
         gse.f.up+labs(tag="A")+theme(legend.position='none')+sex.vol+gse.m.up+theme(legend.position='none')+
         gse.age.dn+labs(tag="B")+theme(legend.position='none')+age.vol+gse.age.up+
         plot_layout(nrow=2,widths=c(0.8,1,0.8)),dpi=600,height=7,width=10)

# ggsave('fig2_new_nodupes.png',
#        plot=
#          gse.f.up+labs(tag="A")+theme(legend.position='none')+sex.vol+gse.m.up+theme(legend.position='none')+
#          gse.age.dn+labs(tag="B")+theme(legend.position='none')+age.vol+gse.age.up+
#          plot_layout(nrow=2,widths=c(0.8,1,0.8)),dpi=600,height=7,width=10)
# 

#####################
# 07.25 VARIATION IN LPS-TREATED SAMPLES - including only bachelor or harem males

samples.th.bonly<-samples.all.th[!samples.all.th$STATUS=="H",]
cts.th.bonly<-cts.all.th[colnames(cts.all.th) %in% rownames(samples.th.bonly)]
samples.th.honly<-samples.all.th[!samples.all.th$STATUS=="B",]
cts.th.honly<-cts.all.th[colnames(cts.all.th) %in% rownames(samples.th.honly)]

dds.th.bonly <- DESeq(DESeqDataSetFromMatrix(
  countData = round(cts.th.bonly[,!is.na(samples.th.bonly$lnNLR)]),#for running lnNLR model
  colData = samples.th.bonly[!is.na(samples.th.bonly$lnNLR),],#for running lnNLR model
  design= ~ Sex+Age+Phase))

summary((results(dds.th.bonly, name="Age",alpha=alpha)))
summary((results(dds.th.bonly, name="Sex_M_vs_F",alpha=alpha)))

dds.th.honly <- DESeq(DESeqDataSetFromMatrix(
  countData = round(cts.th.honly[,!is.na(samples.th.honly$lnNLR)]),#for running lnNLR model
  colData = samples.th.honly[!is.na(samples.th.honly$lnNLR),],#for running lnNLR model
  design= ~ Sex+Age+Phase))

summary((results(dds.th.honly, name="Age",alpha=alpha)))
summary((results(dds.th.honly, name="Sex_M_vs_F",alpha=alpha)))

#compare sex diffs
dds.th.bonly.sex<-add_gene_info(data.frame(results(dds.th.bonly, name="Sex_M_vs_F",alpha=alpha)))
dds.th.honly.sex<-add_gene_info(data.frame(results(dds.th.honly, name="Sex_M_vs_F",alpha=alpha)))

colnames(dds.th.bonly.sex)<-paste0(colnames(dds.th.bonly.sex),".b")
colnames(dds.th.honly.sex)<-paste0(colnames(dds.th.honly.sex),".h")
res.bh.sex<-merge(dds.th.bonly.sex,dds.th.honly.sex,by.x='gene.b',by.y='gene.h')
table(res.bh.sex$sig.b,res.bh.sex$sig.h)
cor.test(res.bh.sex$log2FoldChange.b,res.bh.sex$log2FoldChange.h)
t.test(res.bh.sex$log2FoldChange.b,res.bh.sex$log2FoldChange.h,paired=TRUE)

res.bh.sex.sig<-res.bh.sex[res.bh.sex$gene.b %in% dds.trt.th.sex[dds.trt.th.sex$sig,]$gene,]
cor.test(res.bh.sex.sig$log2FoldChange.b,res.bh.sex.sig$log2FoldChange.h)
t.test(res.bh.sex.sig$log2FoldChange.b,res.bh.sex.sig$log2FoldChange.h,paired=TRUE)


g.bh.sex<-ggplot(res.bh.sex,aes(x=log2FoldChange.b,y=log2FoldChange.h))+
  cust.theme()+
  geom_abline(intercept=0,slope=1)+
  geom_point(alpha=0.5,colour='#aaaaaa',size=1)+
  #geom_point(data=res.bh.sex[res.bh.sex$sig.x | res.bh.sex$sig.y,],alpha=1,aes(colour=interaction(sig.x,sig.y)))+
  geom_point(data=res.bh.sex[res.bh.sex$gene.b %in% dds.trt.th.sex[dds.trt.th.sex$sig,]$gene,],alpha=0.75,colour='darkred',size=1)+
  geom_hline(yintercept = 0,linetype='dotted')+geom_vline(xintercept = 0,linetype='dotted')+
  #geom_smooth(data=res.bh.sex[res.bh.sex$gene.b %in% dds.trt.th.sex[dds.trt.th.sex$sig,]$gene,],method='lm')+
  xlim(c(-3,5))+ylim(c(-3,5))+
  xlab("log2FC including only bachelor males")+
  xlab("log2FC (bach. males only)")+
  ylab("log2FC (harem males only)")+labs(subtitle="Sex-biased genes")

#GSEA
plot_GSE_fun(run_GSE.ph(dds.th.honly.sex),dir='up')+ labs(subtitle="Sex: harem M up")
#plot_GSE_fun(run_GSE.ph(dds.th.honly.sex),dir='dn')+ labs(subtitle="Sex: harem M up (log2FC < 0)")
plot_GSE_fun(run_GSE.ph(dds.th.bonly.sex),dir='up')+ labs(subtitle="Sex: bach M up")


#compare age diffs
dds.th.bonly.age<-add_gene_info(data.frame(results(dds.th.bonly, name="Age",alpha=alpha)))
dds.th.honly.age<-add_gene_info(data.frame(results(dds.th.honly, name="Age",alpha=alpha)))

plot_GSE_fun(run_GSE.ph(dds.th.bonly.age),dir='up')
plot_GSE_fun(run_GSE.ph(dds.th.honly.age),dir='up')

colnames(dds.th.bonly.age)<-paste0(colnames(dds.th.bonly.age),".b")
colnames(dds.th.honly.age)<-paste0(colnames(dds.th.honly.age),".h")
res.bh.age<-merge(dds.th.bonly.age,dds.th.honly.age,by.x='gene.b',by.y='gene.h')
table(res.bh.age$sig.b,res.bh.age$sig.h)
cor.test(res.bh.age$log2FoldChange.b,res.bh.age$log2FoldChange.h)
t.test(res.bh.age$log2FoldChange.b,res.bh.age$log2FoldChange.h,paired=TRUE)

res.bh.age.sig<-res.bh.age[res.bh.age$gene.b %in% dds.trt.th.age[dds.trt.th.age$sig,]$gene,]
cor.test(res.bh.age.sig$log2FoldChange.b,res.bh.age.sig$log2FoldChange.h)
t.test(abs(res.bh.age.sig$log2FoldChange.b),abs(res.bh.age.sig$log2FoldChange.h),paired=TRUE)


table(samples.all.th$STATUS)

g.bh.age<-ggplot(res.bh.age,aes(x=log2FoldChange.b,y=log2FoldChange.h))+
  cust.theme()+
  geom_abline(intercept=0,slope=1)+
  geom_point(colour='#aaaaaa',alpha=0.5,size=1.5)+
  #geom_point(data=res.bh.age[res.bh.age$sig.x | res.bh.age$sig.y,],alpha=1,aes(colour=interaction(sig.x,sig.y)))+
  geom_point(data=res.bh.age[res.bh.age$gene.b %in% dds.trt.th.age[dds.trt.th.age$sig,]$gene,],alpha=0.75,colour='darkred',size=1)+
  geom_hline(yintercept = 0,linetype='dotted')+geom_vline(xintercept = 0,linetype='dotted')+
  #geom_smooth(method='lm')+
  xlim(c(-2.5,2))+ylim(c(-2.5,2))+
  xlab("log2FC (bach. males only)")+
  ylab("log2FC (harem males only)")+labs(subtitle="Age-associated genes")
  
g.bh.sex+g.bh.age

#####################
# 07.5. ADD STATUS PLOTS

#c0 first
dds.all.c0.m <- DESeq(DESeqDataSetFromMatrix(
  countData = round(cts.all.c0[,samples.all.c0$Sex=="M" & !is.na(samples.all.c0$lnNLR),]),
  colData = samples.all.c0[samples.all.c0$Sex=="M" & !is.na(samples.all.c0$lnNLR),],
  design= ~ Age+Phase+STATUS))
resultsNames(dds.all.c0.m)
summary(results(dds.all.c0.m, name="Age",alpha=0.05))
summary(results(dds.all.c0.m, name="STATUS_H_vs_B",alpha=0.05))
nrow(samples.all.c0[samples.all.c0$Sex=="M" & !is.na(samples.all.c0$lnNLR),])

#TH
## run sex-specific models, WITHOUT sex-specific z-scaling of ages
dds.all.th.m <- DESeq(DESeqDataSetFromMatrix(
  countData = round(cts.all.th[,samples.all.th$Sex=="M"]),# & !is.na(samples.all.th$lnNLR),]),
  colData = samples.all.th[samples.all.th$Sex=="M",], #& !is.na(samples.all.th$lnNLR),],
  design= ~ Age+Phase+STATUS#+lnNLR
  ))
resultsNames(dds.all.th.m)
summary(results(dds.all.th.m, name="Age",alpha=0.05))
summary(results(dds.all.th.m, name="STATUS_H_vs_B",alpha=0.05))
nrow(samples.all.th[samples.all.th$Sex=="M" & !is.na(samples.all.th$lnNLR),])

dds.trt.th.m.status<-add_gene_info(data.frame(results(dds.all.th.m, name="STATUS_H_vs_B",alpha=0.05)))

dds.trt.th.m.status$LPS_affected<-dds.trt.th.m.status$gene %in% lps.genes
table(dds.trt.th.m.status$sig,dds.trt.th.m.status$LPS_affected)
fisher.test(table(dds.trt.th.m.status$sig,dds.trt.th.m.status$LPS_affected))

#are lps-sensitive genes up-reg'd in harem males in general?
vst.m<-reshape2::melt(assay(vst(dds.all.th.m,blind=FALSE)))
vst.m<-vst.m[vst.m$Var1 %in% lps.genes,]
vst.m<-merge(vst.m,samples.all.th,by.x="Var2",by.y="row.names")
vst.m<-vst.m %>% group_by(Var1) %>% mutate(scaled.expr=scale(value))
vst.m.mean<-vst.m %>% group_by(Var1,STATUS) %>% summarise(mean.expr=mean(scaled.expr))
wilcox.test(vst.m.mean[vst.m.mean$STATUS=="B",]$mean.expr,vst.m.mean[vst.m.mean$STATUS=="H",]$mean.expr,paired=TRUE)

ggplot(vst.m.mean,aes(x=STATUS,y=mean.expr))+
  cust.theme()+
  geom_line(alpha=0.1,colour="#888",aes(group=Var1))+
  geom_boxplot(width=0.25,alpha=0.75,aes(fill=STATUS),outlier.shape=NA)+
  scale_fill_manual(values=StPalette)

dds.trt.th.m.status$Hbiased<-dds.trt.th.m.status$sig & dds.trt.th.m.status$log2FoldChange>0 & !is.na(dds.trt.th.m.status$log2FoldChange)
dds.trt.th.m.status$Bbiased<-dds.trt.th.m.status$sig & dds.trt.th.m.status$log2FoldChange<0 & !is.na(dds.trt.th.m.status$log2FoldChange)
table(dds.trt.th.m.status$Hbiased,dds.trt.th.m.status$LPS_affected)
fisher.test(table(dds.trt.th.m.status$Hbiased,dds.trt.th.m.status$LPS_affected))
fisher.test(table(dds.trt.th.m.status$Bbiased,dds.trt.th.m.status$LPS_affected))

lps.stat<-dds.trt.th.m.status[dds.trt.th.m.status$LPS_affected & dds.trt.th.m.status$sig,]
ggplot(lps.stat,aes(x=log2FoldChange,y=-log10(padj)))+cust.theme()+geom_point()
plot_volcano.col(lps.stat)

volc.status<-plot_volcano.col(dds.trt.th.m.status)+
  labs(x='log2FC')+scale_colour_manual(values=StPalette)

gse.m.status.h<-plot_GSE_fun(run_GSE.ph(dds.trt.th.m.status),'up')+ labs(subtitle="Status: Harem up (log2FC > 0)")
gse.m.status.b<-plot_GSE_fun(run_GSE.ph(dds.trt.th.m.status),'dn')+ labs(subtitle="Status: B up (log2FC < 0)")

gse.m.status.b+volc.status+gse.m.status.h+plot_layout(nrow=1)

vst.stat<-assay(vst(dds.all.th.m))
vst.stat<-vst.stat[rownames(vst.stat) %in% lps.genes,]
q0.002<-quantile(dds.trt.th.m.status[!is.na(dds.trt.th.m.status$pvalue),]$pvalue,0.002)
m.status.sig<-dds.trt.th.m.status[dds.trt.th.m.status$pvalue<q0.002 & !is.na(dds.trt.th.m.status$pvalue),]$gene
length(m.status.sig)
vst.stat<-reshape::melt(vst.stat[rownames(vst.stat) %in% m.status.sig & rownames(vst.stat) %in% lps.genes,])
#vst.stat<-reshape::melt(vst.stat[rownames(vst.stat) %in% c("IL6","TNF","IL1A","IL1B"),])
colnames(vst.stat)<-c("gene","ID","value")
vst.stat<-merge(vst.stat,samples.all.th,by.x="ID",by.y='row.names')

ggplot(vst.stat,aes(x=STATUS,y=value,colour=STATUS,fill=STATUS))+cust.theme()+
  geom_quasirandom(alpha=0.5,size=0.5)+
  stat_summary(shape=21)+
  stat_summary(fun='mean',geom='line',alpha=1,aes(group=paste0(gene)),colour='black')+
  scale_color_manual(values=StPalette)+scale_fill_manual(values=StPalette)+
  facet_wrap(.~gene,scales='free')+theme(axis.text=element_blank(),axis.ticks=element_blank())

g.stat.lps<-ggplot(vst.stat,aes(x=Est.Age,y=scale(value),colour=STATUS,fill=STATUS))+cust.theme()+
  geom_point(alpha=0.5,size=0.5)+
  geom_smooth(method='lm')+
  scale_color_manual(values=StPalette)+scale_fill_manual(values=StPalette)+
  facet_wrap(.~gene,scales='free_y')+
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),legend.position='right',
        axis.text.x=element_text(size=8),strip.text=element_text(size=6))+
  labs(fill='Status',colour='Status',y='Scaled expression')+scale_x_continuous(breaks=c(1,6,11),limits=c(0.8,11))


#(p2 / p3 + plot_layout(guides = 'auto')) | p1) + plot_layout(guides = 'collect')

(volc.status + labs(tag="A")) / 
    (gse.m.status.h  + labs(tag="C")) + plot_layout(heights = c(2.5, 1)) | (g.stat.lps  + labs(tag="B"))

g.bh.sex

left=((volc.status+labs(tag="A"))/(gse.m.status.h+labs(tag="B"))+plot_layout(heights=c(2.5,1)))
right=(g.bh.sex+labs(tag="C")+g.bh.age+labs(tag="D"))+plot_layout(nrow=2)
(left | right)+plot_layout(ncol=2,widths=c(1.5,1))

ggsave('fig4_stat.svg',dpi=1200,height=5.5,width=7)
#ggsave('fig4_stat_nodupes.png',dpi=1200,height=5.5,width=7)

# ggsave('fig2_stat.svg',
#        plot=sex.vol+gse.m.up+theme(legend.position='none')+gse.f.up+theme(legend.position='none')+
#          age.vol+gse.age.dn+theme(legend.position='none')+gse.age.up+
#          volc.status + gse.m.status.b+theme(legend.position='none') + gse.m.status.h+theme(legend.position='none')+
#          plot_layout(nrow=3,widths=c(1,0.8,0.8)),dpi=600,height=7,width=10)

ggsave('fig2_stat.svg',
       plot=
         gse.m.up+labs(tag="A")+theme(legend.position='none')+sex.vol+gse.f.up+theme(legend.position='none')+
         gse.age.dn+labs(tag="B")+theme(legend.position='none')+age.vol+gse.age.up+
        gse.m.status.b+labs(tag="C")+theme(legend.position='none')+volc.status+gse.m.status.h+theme(legend.position='none')+
         plot_layout(nrow=3,widths=c(0.8,1,0.8)),dpi=600,height=7,width=10)





#####################
# 08. SEX-SPECIFIC AGE EFFECTS

## Perform sex-specific z-scaling
samples.all.th$ss.age<-samples.all.th$Est.Age
samples.all.th[samples.all.th$Sex=="M",]$ss.age<-scale(samples.all.th[samples.all.th$Sex=="M",]$Est.Age)
samples.all.th[samples.all.th$Sex=="F",]$ss.age<-scale(samples.all.th[samples.all.th$Sex=="F",]$Est.Age)

## run sex-specific models, WITH sex-specific z-scaling of ages
dds.all.th.f <- DESeq(DESeqDataSetFromMatrix(
  countData = round(cts.all.th[,samples.all.th$Sex=="F"]),
  colData = samples.all.th[samples.all.th$Sex=="F",],
  design= ~ ss.age+Phase))
dds.all.th.m <- DESeq(DESeqDataSetFromMatrix(
  countData = round(cts.all.th[,samples.all.th$Sex=="M",]),
  colData = samples.all.th[samples.all.th$Sex=="M",],
  design= ~ ss.age+Phase+STATUS))
resultsNames(dds.all.th.m)
summary(results(dds.all.th.f, name="ss.age",alpha=0.05))
summary(results(dds.all.th.m, name="ss.age",alpha=0.05))
#summary(results(dds.all.th.m, name="STATUS_H_vs_B",alpha=alpha))

#dds.trt.th.age.f<- add_gene_info(data.frame(lfcShrink(dds.all.th.f, coef="ss.age", type="apeglm")))
#dds.trt.th.age.m<- add_gene_info(data.frame(lfcShrink(dds.all.th.m, coef="ss.age", type="apeglm")))

dds.trt.th.age.f<-add_gene_info(data.frame(results(dds.all.th.f, name="ss.age",alpha=0.05)))
dds.trt.th.age.m<-add_gene_info(data.frame(results(dds.all.th.m, name="ss.age",alpha=0.05)))

dds.th.age.ss<-merge(dds.trt.th.age.f,dds.trt.th.age.m,by='gene')
dds.th.age.ss.concord<-dds.th.age.ss[dds.th.age.ss$log2FoldChange.x*dds.th.age.ss$log2FoldChange.y>0 & 
                                       dds.th.age.ss$sig.x & dds.th.age.ss$sig.y,]
t.test(abs(dds.th.age.ss.concord$log2FoldChange.x),abs(dds.th.age.ss.concord$log2FoldChange.y),paired=TRUE)

## run sex-specific models, WITHOUT sex-specific z-scaling of ages
dds.all.th.f <- DESeq(DESeqDataSetFromMatrix(
  countData = round(cts.all.th[,samples.all.th$Sex=="F"]),
  colData = samples.all.th[samples.all.th$Sex=="F",],
  design= ~ Age+Phase))
dds.all.th.m <- DESeq(DESeqDataSetFromMatrix(
  countData = round(cts.all.th[,samples.all.th$Sex=="M",]),
  colData = samples.all.th[samples.all.th$Sex=="M",],
  design= ~ Age+Phase+STATUS))
resultsNames(dds.all.th.m)
summary(results(dds.all.th.f, name="Age",alpha=0.05))
summary(results(dds.all.th.m, name="Age",alpha=0.05))
summary(results(dds.all.th.m, name="STATUS_H_vs_B",alpha=0.05))

#dds.trt.th.age.f<- add_gene_info(data.frame(lfcShrink(dds.all.th.f, coef="Age", type="apeglm")))
#dds.trt.th.age.m<- add_gene_info(data.frame(lfcShrink(dds.all.th.m, coef="Age", type="apeglm")))

dds.trt.th.age.f<-add_gene_info(data.frame(results(dds.all.th.f, name="Age",alpha=0.05)))
dds.trt.th.age.m<-add_gene_info(data.frame(results(dds.all.th.m, name="Age",alpha=0.05)))

#go enrichment
plot_GSE_fun(run_GSE.ph(dds.trt.th.age.m),'up')+ labs(subtitle="M age: up")
plot_GSE_fun(run_GSE.ph(dds.trt.th.age.m),'dn')+ labs(subtitle="M age: dn")

plot_GSE_fun(run_GSE.ph(dds.trt.th.age.f),'up')
plot_GSE_fun(run_GSE.ph(dds.trt.th.age.f),'dn')

#compare variances between sexes
summary(rowVars(cts.all.th[rownames(cts.all.th) %in% dds.trt.th.age.f[dds.trt.th.age.f$baseMean>200 & dds.trt.th.age.m$baseMean>200,]$gene,samples.all.th$Sex=="F"])-
            rowVars(cts.all.th[rownames(cts.all.th) %in% dds.trt.th.age.f[dds.trt.th.age.f$baseMean>200 & dds.trt.th.age.m$baseMean>200,]$gene,samples.all.th$Sex=="M"]))
wilcox.test(rowVars(cts.all.th[rownames(cts.all.th) %in% dds.trt.th.age.f[dds.trt.th.age.f$baseMean>200 & dds.trt.th.age.m$baseMean>200,]$gene,samples.all.th$Sex=="F"]),
            rowVars(cts.all.th[rownames(cts.all.th) %in% dds.trt.th.age.f[dds.trt.th.age.f$baseMean>200 & dds.trt.th.age.m$baseMean>200,]$gene,samples.all.th$Sex=="M"]),paired=TRUE)

dds.th.age<-merge(dds.trt.th.age.f,dds.trt.th.age.m,by='gene')
summary(dds.trt.th.age.f$sig)
summary(dds.trt.th.age.m$sig)
summary(factor(paste(dds.th.age$sig.x,dds.th.age$sig.y)))

plot(dds.th.age[dds.th.age$sig.x & dds.th.age$sig.y,]$log2FoldChange.x,dds.th.age[dds.th.age$sig.x & dds.th.age$sig.y,]$log2FoldChange.y,)

table(dds.th.age$log2FoldChange.x*dds.th.age$log2FoldChange.y>0,
      dds.th.age$sig.x | dds.th.age$sig.y)
fisher.test(table(dds.th.age$log2FoldChange.x*dds.th.age$log2FoldChange.y>0,
      dds.th.age$sig.x | dds.th.age$sig.y))
table(dds.th.age$log2FoldChange.x*dds.th.age$log2FoldChange.y>0,
      dds.th.age$sig.x & dds.th.age$sig.y)
table(dds.th.age$sig.x,dds.th.age$sig.y)

dds.th.age.concord<-dds.th.age[dds.th.age$log2FoldChange.x*dds.th.age$log2FoldChange.y>0 & 
                                 dds.th.age$sig.x & dds.th.age$sig.y,]
dds.th.age.concord<-dds.th.age[dds.th.age$log2FoldChange.x*dds.th.age$log2FoldChange.y>0 & 
                                 (dds.th.age$sig.x | dds.th.age$sig.y),]
t.test(abs(dds.th.age.concord$log2FoldChange.x),abs(dds.th.age.concord$log2FoldChange.y),paired=TRUE)

## run GO overrep. test of down-reg'd genes
summary(dds.th.age.concord$log2FoldChange.x<0)
go.concord.dn<-enricher(gene = dds.th.age.concord[dds.th.age.concord$log2FoldChange.x<0,]$gene,
                                 universe = dds.th.age$gene,#list of all genes
                                 TERM2GENE = TERM2GENE,
                                 TERM2NAME = TERM2NAME,
                                 pAdjustMethod = "BH",
                                 pvalueCutoff = 0.1)@result
plot_GO_fun(go.concord.dn)
ggsave("conc_downreg_MF_GOs.png",dpi=600,height=4,width=6)

## plot sex-specific age-related patterns, pre and post- z-scaling
dds.th.age.ss$sig<-factor(paste(dds.th.age.ss$sig.y,dds.th.age.ss$sig.x))
levels(dds.th.age.ss$sig)<-c(NA,"F","M","Both")

dds.th.age$sig<-factor(paste(dds.th.age$sig.y,dds.th.age$sig.x))
levels(dds.th.age$sig)<-c(NA,"F","M","Both")
summary(dds.th.age$sig)

#age distribution panels
g.age<-ggplot(samples.all.th,aes(x=Age,fill=Sex))+theme_minimal()+geom_density(alpha=0.5,linewidth=0.25)+
  scale_fill_manual(values=SexPalette)+xlab("Age")+
  theme(axis.title.y=element_blank(),axis.text=element_blank(),axis.ticks=element_blank(),
        panel.grid=element_blank(),legend.position='none',plot.tag=element_text(face='bold'))
g.ss.age<-ggplot(samples.all.th,aes(x=ss.age,fill=Sex))+theme_minimal()+geom_density(alpha=0.5,linewidth=0.25)+
  scale_fill_manual(values=SexPalette)+xlab("z-scaled age")+
  theme(axis.title.y=element_blank(),axis.text=element_blank(),axis.ticks=element_blank(),
        panel.grid=element_blank(),legend.position='none',plot.tag=element_text(face='bold'))

#correlation panels
g.slope.th<-ggplot(dds.th.age,aes(x=log2FoldChange.x,y=log2FoldChange.y,colour=sig))+
  cust.theme()+geom_point(colour='grey',size=0.7)+
  geom_abline(intercept=0,slope=1,linewidth=0.25)+
  geom_point(data=dds.th.age[dds.th.age$sig.x | dds.th.age$sig.y,],
             alpha=0.75,shape=21,stroke=0.25,aes(fill=sig),size=2,colour='black')+scale_fill_manual(values=c(SexPalette,"#b459ff"))+
  geom_point(data=dds.th.age[dds.th.age$sig.x & dds.th.age$sig.y,],#overlay genes sig in both sexes, so they're on top layer
             alpha=0.75,shape=21,stroke=0.25,size=2,colour='black',aes(x=log2FoldChange.x,y=log2FoldChange.y),fill='#b459ff')+
  theme(legend.position = 'right')+
  geom_hline(yintercept=0,linetype='dashed',linewidth=0.25)+
  geom_vline(xintercept=0,linetype='dashed',linewidth=0.25)+
  #geom_smooth(data=dds.th.age[dds.th.age$gene %in% dds.trt.c0.age[dds.trt.c0.age$sig,]$gene,],
  #            aes(x=log2FoldChange.x,y=log2FoldChange.y),colour='black',method='lm',linewidth=1.5,se=FALSE)+
  #geom_smooth(data=dds.th.age[dds.th.age$sig.x | dds.th.age$sig.y,],
  #            aes(x=log2FoldChange.x,y=log2FoldChange.y),colour='#555',method='lm',linewidth=1,se=FALSE)+#this just serves as a black outline
  geom_smooth(data=dds.th.age[dds.th.age$sig.x & dds.th.age$sig.y,],
              aes(x=log2FoldChange.x,y=log2FoldChange.y),colour='black',method='lm',linewidth=1.5,se=FALSE)+#this just serves as a black outline
  geom_smooth(data=dds.th.age[dds.th.age$sig.x & dds.th.age$sig.y,],
              aes(x=log2FoldChange.x,y=log2FoldChange.y),colour='#b459ff',method='lm',linewidth=0.5,se=FALSE)+
  xlab("Age log2FC in LPS-treated females")+ylab("Age log2FC in LPS-treated males")+
  xlim(c(-1.5,1.5))+ylim(c(-1.5,1.5))

g.ss.slope.th<-ggplot(dds.th.age.ss,aes(x=log2FoldChange.x,y=log2FoldChange.y,colour=sig))+
  cust.theme()+geom_point(colour='grey',size=0.7)+
  geom_abline(intercept=0,slope=1,linewidth=0.25)+
  geom_point(data=dds.th.age.ss[dds.th.age$sig.x | dds.th.age.ss$sig.y,],
             alpha=0.75,shape=21,stroke=0.25,aes(fill=sig),size=2,colour='black')+scale_fill_manual(values=c(SexPalette,"#b459ff"))+
  geom_point(data=dds.th.age.ss[dds.th.age.ss$sig.x & dds.th.age.ss$sig.y,],#overlay genes sig in both sexes, so they're on top layer
             alpha=0.75,shape=21,stroke=0.25,size=2,colour='black',aes(x=log2FoldChange.x,y=log2FoldChange.y),fill='#b459ff')+
  theme(legend.position = 'right')+
  geom_hline(yintercept=0,linetype='dashed',linewidth=0.25)+
  geom_vline(xintercept=0,linetype='dashed',linewidth=0.25)+
  #geom_smooth(data=dds.th.age.ss[dds.th.age.ss$gene %in% dds.trt.c0.age[dds.trt.c0.age$sig,]$gene,],
  #            aes(x=log2FoldChange.x,y=log2FoldChange.y),colour='black',method='lm',linewidth=1.5,se=FALSE)+#this just serves as a black outline
  #geom_smooth(data=dds.th.age.ss[dds.th.age.ss$sig.x | dds.th.age.ss$sig.y,],
  #            aes(x=log2FoldChange.x,y=log2FoldChange.y),colour='#555',method='lm',linewidth=1,se=FALSE)+#this just serves as a black outline
  geom_smooth(data=dds.th.age.ss[dds.th.age.ss$sig.x & dds.th.age.ss$sig.y,],
              aes(x=log2FoldChange.x,y=log2FoldChange.y),colour='black',method='lm',linewidth=1.5,se=FALSE)+#this just serves as a black outline
  geom_smooth(data=dds.th.age.ss[dds.th.age.ss$sig.x & dds.th.age.ss$sig.y,],
              aes(x=log2FoldChange.x,y=log2FoldChange.y),colour='#b459ff',method='lm',linewidth=0.5,se=FALSE)+
  xlab("Z-age log2FC in LPS-treated females")+ylab("Z-age log2FC in LPS-treated males")+
  xlim(c(-1.5,1.5))+ylim(c(-1.5,1.5))

g.age+labs(tag="G")+g.ss.age+labs(tag="H")+
  g.slope.th+theme(legend.position='none')+
  coord_cartesian(xlim=c(-1.5,1.5),ylim=c(-1.5,1.5))+
  g.ss.slope.th+labs(fill="Padj. < 0.05")+coord_cartesian(xlim=c(-1.5,1.5),ylim=c(-1.5,1.5))+
  plot_layout(heights=c(0.2,1))

#ggsave('sex_age.svg',width=8,height=4.25)
#ggsave('sex_age_nodupes.svg',width=8,height=4.25)

