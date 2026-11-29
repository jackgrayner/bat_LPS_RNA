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

# nb. script assumes load_data_functions_summarise.R already run.

#####################
# 09. WGCNA module analyses of LPS-treated samples

library(sva)
library(WGCNA)
library(DESeq2)
library(flashClust)

samples.all <- read.csv("Ph_LPS_samples.csv", header = TRUE)
samples.all.th<-samples.all[samples.all$Trtmt=="TH",]
samples.all.th$Age<-scale(samples.all.th$Est.Age)
rownames(samples.all.th)<-paste0("phase",samples.all.th$Phase,".",samples.all.th$Band,".",samples.all.th$Trtmt)
#rownames(samples.all)<-paste0("phase",samples.all$Phase,".",samples.all$Band,".",samples.all$Trtmt)
cts.all<-read.csv("Phha_all_phases.csv",row.names=1)
cts.all<-cts.all[!rownames(cts.all) %in% rna.glob.seqs,]
cts.all.th<-cts.all[,samples.all$Trtmt=="TH"]

summary(colnames(cts.all.th)==rownames(samples.all.th))

cts.all<-cts.all[rowSums(cpm(cts.all)>0)>=ncol(cts.all)/4, ]

dds.all.th <- DESeq(DESeqDataSetFromMatrix(
  countData = round(cts.all.th),
  colData = samples.all.th,
  design= ~ 1))

#take variance stabilised counts
vst<-data.frame(assay(vst(dds.all.th,blind=FALSE)))
#renmove phase effects
vst = ComBat(dat=vst, batch=samples.all.th$Phase.batch, mod=NULL, par.prior=TRUE, prior.plots=FALSE)
write.csv(vst,"stranded_vst_phases3_7_TH_combat.csv",quote=FALSE)

#datExpr<-vst
datExpr<-read.csv("stranded_vst_phases3_7_TH_combat.csv",row.names = 1)
datTraits = samples.all.th
table(rownames(datTraits)==colnames(datExpr)) 

rowvars.dat<-(rowVars(as.matrix(datExpr)))
rowsums.dat<-(rowSums(as.matrix(datExpr)))
summary(rowvars.dat>quantile(rowvars.dat,0.5))
datExpr<-datExpr[rowvars.dat>quantile(rowvars.dat,0.5),]
nrow(datExpr)

datExpr = as.data.frame(t(datExpr)) 
dim(datExpr)
gsg = goodSamplesGenes(datExpr, verbose = 3)
gsg$allOK

#If the last statement returns TRUE, all genes have passed the cuts. If not, we remove the offending genes and samples from the data with the following:
if (!gsg$allOK){
  if (sum(!gsg$goodGenes)>0)
    printFlush(paste("Removing genes:", paste(names(datExpr)[!gsg$goodGenes], collapse= ", ")));
  if (sum(!gsg$goodSamples)>0)
    printFlush(paste("Removing samples:", paste(rownames(datExpr)[!gsg$goodSamples], collapse=", ")))
  datExpr= datExpr[gsg$goodSamples, gsg$goodGenes]
}

gsg = goodSamplesGenes(datExpr, verbose = 3)
gsg$allOK

powers = c(c(1:10), seq(from =10, to=30, by=1)) #choosing a set of soft-thresholding powers
sft = pickSoftThreshold(datExpr, powerVector=powers, verbose =5, networkType="signed") #call network topology analysis function
sizeGrWindow(9,5)
par(mfrow= c(1,2))
cex1=0.9
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2], xlab= "Soft Threshold (power)", ylab="Scale Free Topology Model Fit, signed R^2", type= "n", main= paste("Scale independence"))
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2], labels=powers, cex=cex1, col="red")
abline(h=0.90, col="red")
plot(sft$fitIndices[,1], sft$fitIndices[,5], xlab= "Soft Threshold (power)", ylab="Mean Connectivity", type="n", main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1, col="red")

enableWGCNAThreads()
picked_power = 5
temp_cor <- cor       
cor <- WGCNA::cor         # Force it to use WGCNA cor function (fix a namespace conflict issue)
netwk <- blockwiseModules(datExpr,                # <= input here
                          
                          # == Adjacency Function ==
                          power = picked_power,                # <= power here
                          networkType = "signed",
                          
                          # == Tree and Block Options ==
                          deepSplit = 2,
                          pamRespectsDendro = F,
                          detectCutHeight = 0.99,
                          minModuleSize = 100,
                          maxBlockSize = 4000,
                          
                          # == Module Adjustments ==
                          reassignThreshold = 0.2,
                          mergeCutHeight = 0.2,#0.25
                          
                          # == TOM == Archive the run results in TOM file (saves time)
                          saveTOMs = T,
                          saveTOMFileBase = "ER",
                          
                          # == Output Options
                          numericLabels = T,
                          verbose = 3)

mergedColors = labels2colors(netwk$colors)
# Plot the dendrogram and the module colors underneath
plotDendroAndColors(
  netwk$dendrograms[[1]],
  mergedColors[netwk$blockGenes[[1]]],
  "Module colors",
  dendroLabels = FALSE,
  hang = 0.03,
  addGuide = TRUE,
  guideHang = 0.05 )

module_df <- data.frame(
  gene_id = names(netwk$colors),
  colors = labels2colors(netwk$colors)
)

table(module_df$colors)

write_delim(module_df,
           file = "gene_modules.txt",
           delim = "\t")

# Get Module Eigengenes per cluster
MEs0 <- moduleEigengenes(datExpr, mergedColors)$eigengenes
#AEs0 <- moduleEigengenes(datExpr, mergedColors)$averageExpr
#cor.test(MEs0[,1],AEs0[,1])

#colnames(AEs0)<-gsub("AE","ME",colnames(AEs0))
#MEs0<-AEs0

module <- 1
ME <- netwk$MEs[, paste0("ME", module)]
inModule <- netwk$colors == module
summary(cor(datExpr[, inModule], ME))

# Reorder modules so similar modules are next to each other
MEs0 <- orderMEs(MEs0)
module_order = names(MEs0) %>% gsub("ME","", .)

MEs0<-merge(MEs0,samples.all.th,by='row.names')

head(MEs0)

#REMOVE DUPES?
#MEs0<-MEs0[!duplicated(MEs0$Band),]


#run main scrpt first for pca plots
#MEs0$Est.Age<-samples.all.th$Est.Age
#MEs0$STATUS<-samples.all.th$STATUS

plot_GO_overrep_mods<-function(col){
  go.OR<-enricher(gene = module_df[module_df$colors==col,]$gene_id,
                  universe = module_df$gene_id,#list of all genes
                  #universe = rownames(cts.all.th),#list of all genes
                  #keyType = "SYMBOL",
                                            TERM2GENE = TERM2GENE,
                                            TERM2NAME = TERM2NAME,
                                           # ont = "BP",
                                            pAdjustMethod = "BH",
                                            pvalueCutoff = 1)@result
  plot_GO_fun(go.OR)
}

# plot_GO_overrep_mods<-function(col){
#   go.OR<-clusterProfiler::simplify(enrichGO(gene = module_df[module_df$colors==col,]$gene_id,,
#                                             universe =module_df$gene_id,#list of all genes
#                                             keyType = "SYMBOL",
#                                             OrgDb = organism,
#                                             ont = "BP",
#                                             pAdjustMethod = "BH",
#                                             pvalueCutoff = 1,
#                                             readable = TRUE),
#                                    cutoff=0.7,by = "p.adjust",select_fun = min,
#                                    measure = "Wang",semData = NULL)@result
#   plot_GO_fun(go.OR)
# }

head(MEs0)

#first, identify immune-associated GO categories

colnames(MEs0)
#plot_GO_overrep_mods("cyan")#NA
goplots<-
  plot_GO_overrep_mods("green")+geom_vline(xintercept=1.3,linetype='dashed',colour='darkred')+labs(subtitle="green")+#
  plot_GO_overrep_mods("turquoise")+geom_vline(xintercept=1.3,linetype='dashed',colour='darkred')+labs(subtitle="turquoise")+#inflammation! (SEX)
  plot_GO_overrep_mods("grey")+geom_vline(xintercept=1.3,linetype='dashed',colour='darkred')+labs(subtitle="grey")+#T cell/antigen processing
  plot_GO_overrep_mods("brown")+geom_vline(xintercept=1.3,linetype='dashed',colour='darkred')+labs(subtitle="brown")+#rRNA
  plot_GO_overrep_mods("red")+geom_vline(xintercept=1.3,linetype='dashed',colour='darkred')+labs(subtitle="red")+#
  plot_GO_overrep_mods("blue")+geom_vline(xintercept=1.3,linetype='dashed',colour='darkred')+labs(subtitle="blue")+#telomere maintenance/DNA damage repair
  plot_GO_overrep_mods("black")+geom_vline(xintercept=1.3,linetype='dashed',colour='darkred')+labs(subtitle="black")#+#B cell immunity and IL6 production (sex)
  #plot_GO_overrep_mods("tan")#NA

ggsave('module_gos.png',plot=goplots+plot_layout(ncol=2),dpi=1200,height=12,width=9)

all.mods<-unique(module_df$colors)

#create df for models, remove unused vars
summary(factor(MEs0$sex.status))
mod.df<-MEs0

library(broom)

for (colour in all.mods){
  df<-mod.df[,colnames(mod.df) %in% c(paste0("ME",colour),"Sex","Age","population")]
  colnames(df)[1]<-'value'
  maxlm <- lm(value ~ Sex*Age, data = df)
  selectedmod <- step(maxlm,trace = FALSE)
  print(colour)
  print(tidy(car::Anova(selectedmod,type="III")))
  assign(paste0('aov.',colour),car::Anova(selectedmod,type="III"))
  #assing(paste0('pred.',colour),)
  #vif(lmpink)
}
aov.green
aov.grey #(sex, age: T cells)
aov.blue #(sex: inflammation)
aov.black #(age: antigen processing)

#imm related: green, grey, blue, black

#of which sex/age related: grey, blue, black

max.m.age<-ceiling(max(mod.df[mod.df$Sex=="M",]$Est.Age))
max.f.age<-ceiling(max(mod.df[mod.df$Sex=="F",]$Est.Age))

#
car::Anova(lm((MEgrey) ~ Sex+as.numeric(Est.Age), data = mod.df))
grey<-data.frame(ggpredict(lm(MEgrey ~ Sex+as.numeric(Est.Age), data = mod.df),terms = c("Est.Age","Sex")))
grey<-grey[!(grey$group=="M" & grey$x>max.m.age) & !(grey$group=="F" & grey$x>max.f.age),]
g.grey<-ggplot(mod.df,aes(x=Est.Age,y=MEgrey,colour=Sex))+cust.theme()+
  geom_point(alpha=0.5)+
  geom_line(data=grey,aes(x=x,y=predicted,colour=group),inherit.aes=FALSE,linewidth=1)+
  geom_ribbon(data=grey,aes(x=x,ymin = conf.low,ymax=conf.high,fill=group),alpha=0.25,inherit.aes=FALSE,show.legend=FALSE)+
  scale_color_manual(values=SexPalette)+
  scale_fill_manual(values=SexPalette)+theme(legend.position='none',axis.text.y=element_blank(),axis.ticks.y=element_blank(),
                                             plot.title = element_text(size=10),plot.subtitle=element_text(size=8))+
  annotate("text", x = Inf, y = -Inf, label = "Sex \nAge ",hjust = 1.5, vjust = -0.4,size=2.5)+
  labs(title="Grey module",subtitle="T cell signaling / regulation of \ncytokine production (N = 5042)",x="Age")


car::Anova(lm((MEbrown) ~ Sex+as.numeric(Est.Age), data = mod.df))
brown<-data.frame(ggpredict(lm(MEbrown ~ Sex*as.numeric(Est.Age), data = mod.df),terms = c("Est.Age","Sex")))
brown<-brown[!(brown$group=="M" & brown$x>max.m.age) & !(brown$group=="F" & brown$x>max.f.age),]
g.brown<-ggplot(mod.df,aes(x=Est.Age,y=MEbrown,colour=Sex))+cust.theme()+
  geom_point(alpha=0.5)+
  geom_line(data=brown,aes(x=x,y=predicted,colour=group),inherit.aes=FALSE,linewidth=1)+
  geom_ribbon(data=brown,aes(x=x,ymin = conf.low,ymax=conf.high,fill=group),alpha=0.25,inherit.aes=FALSE,show.legend=FALSE)+
  scale_color_manual(values=SexPalette)+
  scale_fill_manual(values=SexPalette)+theme(legend.position='none',axis.title.y=element_blank(),axis.text.y=element_blank(),axis.ticks.y=element_blank(),
                                             plot.title = element_text(size=10),plot.subtitle=element_text(size=8))+
  annotate("text", x = Inf, y = -Inf, label = "Sex \nAge ",hjust = 1.5, vjust = -0.4,size=2.5)+
  labs(title="Brown module",subtitle="Negative regulation of \ntranscription (N = 1136)",x="Age")


car::Anova(lm((MEblue) ~ Sex+as.numeric(Est.Age), data = mod.df))
blue<-data.frame(ggpredict(lm(MEblue ~ Sex+as.numeric(Est.Age), data = mod.df),terms = c("Est.Age","Sex")))
blue<-blue[!(blue$group=="M" & blue$x>max.m.age) & !(blue$group=="F" & blue$x>max.f.age),]
blue<-data.frame(ggpredict(lm(MEblue ~ Sex, data = mod.df),terms = c("Sex")))
g.blue<-ggplot(mod.df,aes(x=Sex,y=MEblue,colour=Sex,fill=Sex))+cust.theme()+
  geom_quasirandom(alpha=0.75,shape=21,stroke=0.25,size=2)+
  geom_errorbar(data=blue,aes(x=x,ymin=conf.low,ymax=conf.high),
                lineend = 'square',inherit.aes=FALSE,width=0.2)+
  geom_point(data=blue,aes(x=x,y=predicted,fill=x),inherit.aes=FALSE,size=3,shape=21)+
  scale_color_manual(values=SexPalette)+
  scale_fill_manual(values=SexPalette)+theme(legend.position='none',
                                             axis.title.y=element_blank(),axis.text.y=element_blank(),axis.ticks.y=element_blank(),
                                             plot.title = element_text(size=10),plot.subtitle=element_text(size=8))+
  annotate("text", x = Inf, y = -Inf, label = "Sex ",hjust = 1.5, vjust = -1.5,size=2.5)+
  labs(title="Blue module",subtitle="Inflammatory response \n(N = 1552)")


car::Anova(lm((MEblack) ~ Sex+as.numeric(Est.Age), data = mod.df))
black<-data.frame(ggpredict(lm(MEblack ~ Sex+as.numeric(Est.Age), data = mod.df),terms = c("Est.Age","Sex")))
black<-black[!(black$group=="M" & black$x>max.m.age) & !(black$group=="F" & black$x>max.f.age),]
g.black<-ggplot(mod.df,aes(x=Est.Age,y=MEblack,colour=Sex))+cust.theme()+
  geom_point(alpha=0.5)+
  geom_line(data=black,aes(x=x,y=predicted,colour=group),inherit.aes=FALSE,linewidth=1)+
  geom_ribbon(data=black,aes(x=x,ymin = conf.low,ymax=conf.high,fill=group),alpha=0.25,inherit.aes=FALSE,show.legend=FALSE)+
  scale_color_manual(values=SexPalette)+
  scale_fill_manual(values=SexPalette)+theme(legend.position='none',axis.title.y=element_blank(),axis.text.y=element_blank(),axis.ticks.y=element_blank(),
                                             plot.title = element_text(size=10),plot.subtitle=element_text(size=8))+
  annotate("text", x = Inf, y = -Inf, label = "Age ",hjust = 1.5, vjust = -1.5,size=2.5)+
  labs(title="Black module",subtitle="Antigen processing (N = 316)",x="Age")


#g.grey+labs(y="Scaled eigengene expression")+g.black+g.blue+g.brown+plot_layout(nrow=1)
#ggsave('module_expr_patterns.png',dpi=1200,height=4,width=9)


# top <- all.pca + labs(tag="A",subtitle="PCA, all samples") + p7.pcdiff + labs(tag="B",subtitle=expression(PC1[LPS] - PC1[untreated])) + 
#   theme(legend.position='none') +
#   g.pcall.th + labs(tag="C",subtitle="PC1, LPS-treated only")+theme(legend.position='right')

g.pcall.th+theme(legend.position='none')
ggsave('PC1_allLPS.png',dpi=1200,height=4,width=4)

top <- all.pca + labs(tag="A",subtitle="PCA, all samples") + p7.pcdiff + 
  labs(tag="B",subtitle=expression(PC1[LPS] - PC1[untreated])) + 
  theme(legend.position='none',axis.title.y=element_blank()) +
  g.go.OR.top1000 + labs(tag="C",subtitle="Top PC1 contributions")+
  theme(legend.position='right',legend.direction = 'vertical',plot.tag=element_text(face='bold'))+
  plot_layout(widths=c(1,1,1))


#mid <- g.grey+labs(tag="B")+g.black+g.brown+g.blue+plot_layout(nrow=1)
bottom<-g.grey+labs(tag="F",y="Scaled eigengene expression")+g.black+g.blue+g.brown+plot_layout(nrow=1)

mid <-
  (g.age + labs(tag = "D")  |
     g.ss.age + labs(tag = "E")) /
  (g.slope.th +
     theme(legend.position = "none") +
     coord_cartesian(xlim = c(-1.5,1.5), ylim = c(-1.5,1.5)) |
     g.ss.slope.th +
     labs(fill = "Padj. < 0.05") +
     coord_cartesian(xlim = c(-1.5,1.5), ylim = c(-1.5,1.5)))+plot_layout(heights=c(0.15,1))


(top / mid / bottom)+plot_layout(heights = c(1, 2.3, 1))

ggsave('new_fig3.svg',dpi=1200,width=9.5,height=9.25)


bottom <-
  (g.age + labs(tag = "E")  |
     g.ss.age + labs(tag = "F")) /
  (g.slope.th +
     theme(legend.position = "none") +
     coord_cartesian(xlim = c(-1.5,1.5), ylim = c(-1.5,1.5)) |
     g.ss.slope.th +
     labs(fill = "Padj. < 0.05") +
     coord_cartesian(xlim = c(-1.5,1.5), ylim = c(-1.5,1.5)))+plot_layout(heights=c(0.15,1))


(top / bottom)+plot_layout(heights = c(1, 2.5))

ggsave('new_fig3_pc.svg',dpi=1200,width=10,height=7.5)
#ggsave('new_fig3_pc_nodupes.svg',dpi=1200,width=10,height=7.5)


