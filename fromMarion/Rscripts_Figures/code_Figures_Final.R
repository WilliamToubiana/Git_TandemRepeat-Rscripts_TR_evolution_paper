library(ggplot2)
library(ggridges)
library(RColorBrewer)
library(tidyr)

## Define colors
cbbPalette <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")
mycols <- hsv(h = sample(1:40/40), s = sample(3:12)/15, v = sample(3:12)/15)


### Fig. 3 panel B ----
# input: xxx_cleaned_withMainRepresentant.rds for studied species (prepared in prepare_Tps_cleaned_final.R)
# input: Tps_motif_representants_nonOverlapping.txt (prepared in prepare_Tps_cleaned_final.R)

speciesToShow=c("Tbi","Tce","Tcm","Tdi","Tpa","Tps")
infiles=list.files(path="./TR_cleaned/",pattern="_cleaned_withMainRepresentant.rds$", full.names = TRUE)
tmp.l=sapply(infiles, function(infile){
  d=readRDS(infile)
  if(grepl("Tbi",infile)){
    d$chrID=sapply(d$chr, function(s){as.numeric(unlist(strsplit(s,"_ctg"))[2])})
  }else{
    d$chrID=sapply(d$chr, function(s){as.numeric(unlist(strsplit(s,"_scf"))[2])})
  }
  return(d)
}, simplify=FALSE)
names(tmp.l)=gsub("_cleaned_withMainRepresentant.rds","",gsub("./TR_cleaned//","",names(tmp.l)))


tmp.df=do.call(rbind, tmp.l[speciesToShow])
#[1] 1482538      14
tmp.df$specie <- sub("_.*", "", tmp.df$chr)
tmp.dff = tmp.df %>% group_by(motif_representant) %>% summarise(foundInSpecie=paste(sort(unique(specie)), collapse=";"),
                                                                nSpecies=dplyr::n_distinct(specie),
                                                                .groups = "drop" 
                                                                )  

chms<-subset(tmp.l[["Tps"]], chr=="Tps_LRv5b_scf1" | chr=="Tps_LRv5b_scf2" | chr=="Tps_LRv5b_scf3" | chr=="Tps_LRv5b_scf4" | chr=="Tps_LRv5b_scf5"  | chr=="Tps_LRv5b_scf6" | chr=="Tps_LRv5b_scf7" | chr=="Tps_LRv5b_scf8" | chr=="Tps_LRv5b_scf9" | chr=="Tps_LRv5b_scf10"             | chr=="Tps_LRv5b_scf11" | chr=="Tps_LRv5b_scf12")
#[1] 258036     14

chms_grpByMotifRepresentant=chms%>% group_by(motif_representant) %>% summarise(L_motif_representant=head(L_motif_representant,1),
                                                                               foundInChrs=paste(sort(unique(chr)), collapse=";"), 
                                                                               nChrs=length(unique(chr)), 
                                                                               .groups = "drop" # Remove unnecessary grouping
                                                                               )
#111137      4

chms_grpByMotifRepresentant.df = merge(chms_grpByMotifRepresentant, tmp.dff, by.x="motif_representant", by.y="motif_representant", all.x=TRUE, all.y=FALSE)
#[1] 111137      6

## filter to keep only the motif representants present in Tps_motif_representants_nonOverlapping.txt (used for Fig panel A)
  d <- read.delim("./TR_cleaned/Tps_motif_representants_nonOverlapping.txt")
  # length(unique(d$motif_representant)) => 98736

dim(chms_grpByMotifRepresentant.df %>% filter(motif_representant %in% unique(d$motif_representant)))
#92988 x 6
chms_grpByMotifRepresentant.dff=chms_grpByMotifRepresentant.df %>% filter(motif_representant %in% unique(d$motif_representant)) %>% group_by(nChrs,nSpecies) %>% summarise("nMotifs"=length(unique(motif_representant)))

#chms_grpByMotifRepresentant.dff <- read.csv("./Figures/barplot_nSpecies_nChr_data.csv")
chms_grpByMotifRepresentant.dff$grp <- ifelse(chms_grpByMotifRepresentant.dff$nChrs == 1, "chromosome-specific",
                                              ifelse(chms_grpByMotifRepresentant.dff$nChrs >=2 & chms_grpByMotifRepresentant.dff <=4, "low sharing",
                                                     ifelse(chms_grpByMotifRepresentant.dff$nChrs >=5 & chms_grpByMotifRepresentant.dff <=8, "moderate",
                                                            ifelse(chms_grpByMotifRepresentant.dff$nChrs >=9 & chms_grpByMotifRepresentant.dff <=11, "high","ubiquitous"))))
chms_grpByMotifRepresentant.dff$grp <- factor(chms_grpByMotifRepresentant.dff$grp, levels=c("chromosome-specific","low sharing","moderate","high", "ubiquitous"))

g <- ggplot(chms_grpByMotifRepresentant.dff, aes(fill=factor(nSpecies), y=nMotifs, x=grp)) + geom_bar(position="stack", stat="identity")
g <- g + theme_light() + scale_fill_grey(name = waiver(), start = 0.2,end = 0.9,aesthetics = "fill")
g <- g + theme(
  panel.grid.major.x = element_blank(),
  panel.grid.minor.x = element_blank()
) 

gg <- ggplot(chms_grpByMotifRepresentant.dff, aes(fill=factor(nSpecies), y=nMotifs, x=grp, color=factor(nSpecies)))  + geom_bar(position="fill", stat="identity")
gg <- gg + theme_light() + scale_fill_grey(name = waiver(), start = 0.2,end = 0.9,aesthetics = "fill") + scale_color_grey(name = waiver(), start = 0.2,end = 0.9,aesthetics = "colour") + ylab("%motifs") 
gg <- gg + theme(
  panel.grid.major.x = element_blank(),
  panel.grid.minor.x = element_blank()
)+ guides(color="none") 

#pdf("./Figures/barplot_nSpecies_nChr_5grps.pdf", width=10, height=6)
#g + ylab("Shared TR sequences") + xlab("Number of chromosomes") + labs(fill = "Number\nof species")  + theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12), axis.title.x = element_text(size = 12), axis.title.y = element_text(size = 12))
#dev.off()

#pdf("./Figures/barplot_nSpecies_nChr_pc_5grps.pdf", width=10, height=6)
#gg + ylab("Shared TR sequences (%)") + xlab("Number of chromosomes") + scale_y_continuous(labels = scales::percent) + labs(fill = "Number\nof species") + theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12), axis.title.x = element_text(size = 12), axis.title.y = element_text(size = 12))
#dev.off()

#write.csv(chms_grpByMotifRepresentant.dff %>% group_by(nChrs), file="./Figures/barplot_nSpecies_nChr_5grps_data.csv", row.names = FALSE, quote=FALSE)





### Fig. 3 panel C ----
# input: Tps_motif_representants_nonOverlapping.txt (prepared in prepare_Tps_cleaned_final.R)
# input: above80_Oct2024_withMotifs_and_MotifRepresentant.rds" (prepared in prepare_Tps_cleaned_final.R)

outTRs_nonOverlapping <- read.delim("./TR_cleaned/Tps_motif_representants_nonOverlapping.txt") # prepared in script prepare_Tps_cleaned_final.R
outTRs_nonOverlapping <- outTRs_nonOverlapping %>% select(c("motif_representant","chr","start","end","copy_nb")) 
outTRs_nonOverlapping <- outTRs_nonOverlapping %>% mutate(L_motif_representant = nchar(motif_representant))
outTRs_nonOverlapping$chrID=sapply(outTRs_nonOverlapping$chr, function(s){as.numeric(unlist(strsplit(s,"_scf"))[2])})

chromToKeep= paste("Tps_LRv5b_scf",1:12,sep="")
d_groupedByMotifRep = outTRs_nonOverlapping %>%
  group_by(motif_representant) %>% 
  mutate(nChrs=length(unique(chr)),
         foundInChrs=paste(sort(unique(chr)),collapse=";"),
         foundInChrs_selected=paste(sort(intersect(unique(chr),chromToKeep)),collapse=";"),
         inOurChrs=ifelse(chr %in% chromToKeep,TRUE,FALSE)) %>% 
  mutate(monoMultiChr=ifelse(any(!inOurChrs),"unknown", ifelse(nChrs>1,"multiChr","monoChr")),
         chrID=gsub("Tps_LRv5b_scf","",foundInChrs_selected)) %>% 
  ungroup()
# 247714      12 #from Tps_motif_representants_nonOverlapping.txt

dd_groupedByMotifRep_all <- unique(d_groupedByMotifRep %>% as.data.frame() %>% select("motif_representant","L_motif_representant","nChrs","foundInChrs","foundInChrs_selected","monoMultiChr","chrID"))
# 98736  x 7 
# "motif_representant; L_motif_representant; nChrs; foundInChrs; foundInChrs_selected; monoMultiChr; chrID"

## add infos about motif to pairs: only for pairs involving on chr_spec motifRep (and do it per chromosome)
dd_chromSpec = dd_groupedByMotifRep_all %>% filter(monoMultiChr=="monoChr") 
dd_chromSpec_perChr.l=split(dd_chromSpec, f=dd_chromSpec$foundInChrs_selected)


res_venn_all_thpc.l=list() #to get the number of motifRep
lists_motifReps_venn_all_thpc.l=list() # to get the lists of motifRep 

#based on pairs_80pc_withMotifRep (then apply further filtering in case of 90% similarity)
# and needs dd_groupedByMotifRep_all 
th_dist=10 # 90% similarity => distance < 10

pairs_80pc_withMotifRep=readRDS("above80_Oct2024_withMotifs_and_MotifRepresentant.rds") # prepared in R script prepare_Tps_cleaned_final.R
#6157499      12
#"block"               "seq1"                "seq2"                "LevensteinDistance"  "normalised_Distance" "execution_Time"      "length_seq1"         "length_seq2"         "motif_seq1"         
#[10] "motif_seq2"          "motifRep_seq1"       "motifRep_seq2"

for(curChr in names(dd_chromSpec_perChr.l)){
  print(curChr)
  curChr.s=gsub("Tps_LRv5b_","",curChr)
  
  motif_monoChr_curChr=unique(dd_chromSpec_perChr.l[[curChr]]$motif_representant) 
  print(sprintf("%d unique motif representant in %s", length(motif_monoChr_curChr),curChr ))
  
  pairs_thpc_withMotifRep_curChr = pairs_80pc_withMotifRep %>% filter(normalised_Distance < th_dist) %>% filter(motifRep_seq1 %in% motif_monoChr_curChr | motifRep_seq2 %in% motif_monoChr_curChr)
  print(sprintf("%d pairs involving these motifs (th<%d%%)",nrow(pairs_thpc_withMotifRep_curChr), 100-th_dist))
  
  tmp_ = merge(pairs_thpc_withMotifRep_curChr, dd_groupedByMotifRep_all, by.x="motifRep_seq1", by.y="motif_representant",all.x=TRUE)
  colnames(tmp_)[13:18]=paste("infosSeq1_",colnames(tmp_)[13:18],sep="")
  pairs_thpc_curChr.df=merge(tmp_, dd_groupedByMotifRep_all, by.x="motifRep_seq2", by.y="motif_representant",all.x=TRUE)
  colnames(pairs_thpc_curChr.df)[19:24]=paste("infosSeq2_",colnames(pairs_thpc_curChr.df)[19:24],sep="")
  
  pairs_thpc_curChr.dff=pairs_thpc_curChr.df
  pairs_thpc_curChr.dff$type = apply(pairs_thpc_curChr.df[,c("infosSeq1_monoMultiChr","infosSeq2_monoMultiChr")], 1, function(v){paste(sort(as.character(v)),collapse="_")})
  pairs_thpc_curChr.dff$class=paste(pairs_thpc_curChr.dff$infosSeq1_foundInChrs==curChr,pairs_thpc_curChr.dff$infosSeq2_foundInChrs==curChr,sep="_")
  
  A=pairs_thpc_curChr.dff %>% filter(class=="TRUE_TRUE" & type=="monoChr_monoChr") 
  AA=union(unique(A$motifRep_seq1),unique(A$motifRep_seq2)) 
  B=pairs_thpc_curChr.dff %>% filter( (class=="TRUE_FALSE" | class=="FALSE_TRUE") & (type != "monoChr_unknown") ) 
  BB=union(unique(B$motifRep_seq1),unique(B$motifRep_seq2)) 
  C=pairs_thpc_curChr.dff %>% filter(type=="monoChr_unknown") 
  CC=union(unique(C$motifRep_seq1),unique(C$motifRep_seq2)) 
  
  a <- gplots::venn(list("motifInPairs_monoAndSame"=intersect(AA,unique(motif_monoChr_curChr)),
                         "motifInPairs_diffChr"=intersect(BB,unique(motif_monoChr_curChr)),
                         "motifsInPairs_otherChrs"=intersect(CC,unique(motif_monoChr_curChr))
                         ),
                    show.plot = FALSE
                    )
  
  inters <- attr(a,"intersections");

  res_venn_all_thpc.l[[curChr]]=unlist(lapply(inters, length))
  lists_motifReps_venn_all_thpc.l[[curChr]]=inters
  
}
names(lists_motifReps_venn_all_thpc.l)=gsub("Tps_LRv5b_","",names(lists_motifReps_venn_all_thpc.l))
names(res_venn_all_thpc.l)=gsub("Tps_LRv5b_","",names(res_venn_all_thpc.l))
res_venn_all_thpc.df = do.call(rbind,res_venn_all_thpc.l)
#12  7

nMotifRepPerChr=unlist(lapply(dd_chromSpec_perChr.l, function(d){length(unique(d$motif_representant))}))
names(nMotifRepPerChr)=gsub("Tps_LRv5b_","",names(nMotifRepPerChr))

I_grpDiff=c("motifInPairs_monoAndSame:motifInPairs_diffChr","motifInPairs_monoAndSame:motifInPairs_diffChr:motifsInPairs_otherChrs","motifInPairs_diffChr","motifInPairs_diffChr:motifsInPairs_otherChrs")
I_grpUnk=c("motifsInPairs_otherChrs","motifInPairs_monoAndSame:motifsInPairs_otherChrs")
I_grpSame=c("motifInPairs_monoAndSame")

res_venn_all_thpc.dff=data.frame("similar_unknown_chr"=rowSums(res_venn_all_thpc.df[,I_grpUnk]),
                                 "similar_diff_chr"=rowSums(res_venn_all_thpc.df[,I_grpDiff]),
                                 "similar_same_chr"=res_venn_all_thpc.df[,I_grpSame],
                                 "nMotifRep_chr"=nMotifRepPerChr)

res_venn_all_thpc.dff$similar_motif = res_venn_all_thpc.dff$similar_same_chr + res_venn_all_thpc.dff$similar_diff_chr + res_venn_all_thpc.dff$similar_unknown_chr
res_venn_all_thpc.dff$noSimilarMotif = res_venn_all_thpc.dff$nMotifRep_chr - res_venn_all_thpc.dff$similar_motif
res_venn_all_thpc.dff$specificOrSameChr = res_venn_all_thpc.dff$similar_same_chr + res_venn_all_thpc.dff$noSimilarMotif
res_venn_all_thpc.dff$pcSpecOrSameChr = res_venn_all_thpc.dff$specificOrSameChr / res_venn_all_thpc.dff$nMotifRep_chr


res_venn_all_thpc.dff=res_venn_all_thpc.dff[,c("nMotifRep_chr",
                                               "similar_motif","noSimilarMotif",
                                               "similar_same_chr","similar_unknown_chr","similar_diff_chr",
                                               "specificOrSameChr","pcSpecOrSameChr")]
#12 x 8
#"nMotifRep_chr"       "similar_motif"       "noSimilarMotif"      "similar_same_chr"    "similar_unknown_chr" "similar_diff_chr"    "specificOrSameChr"   "pcSpecOrSameChr"  

# saveRDS(res_venn_all_thpc.dff, file="res_venn_all_90pc_dff_fromNonOverlapping.rds") 


toPlot=data.frame("chromosome"=rownames(res_venn_all_thpc.dff), 
                  "specificOrSameChr"=res_venn_all_thpc.dff$specificOrSameChr, 
                  "similar_diff_chr"=res_venn_all_thpc.dff$similar_diff_chr,
                  "similar_unknown_chr"=res_venn_all_thpc.dff$similar_unknown_chr)
toPlot.melt=melt(toPlot)
toPlot.melt=merge(toPlot.melt, res_venn_all_thpc.dff, by.x="chromosome", by.y=0)
chromToKeep.s=gsub("Tps_LRv5b_","",chromToKeep)
toPlot.melt$chromosome=factor(toPlot.melt$chromosome, levels=chromToKeep.s)
toPlot.melt$variable=factor(toPlot.melt$variable, levels=c("specificOrSameChr","similar_diff_chr","similar_unknown_chr"))
g <- ggplot(toPlot.melt, aes(fill=variable, y=value, x=chromosome)) + 
  #  geom_bar(position="fill", stat="identity") + theme_light()  + ylab("#motif representant")
  geom_bar(position="stack", stat="identity") + theme_light()  + ylab("#motif representant")
g <- g + scale_fill_manual(values=c("darkgoldenrod1","grey","black"))
g <- g + ggtitle("TR locations")
g <- g + theme(legend.position="top",legend.justification='left',legend.direction='horizontal') 
g <- g + geom_text(data=toPlot.melt %>% filter(variable=="specificOrSameChr"),aes(label=nMotifRep_chr, y=nMotifRep_chr), vjust=0) 
g <- g + geom_text(data=toPlot.melt %>% filter(variable!="similar_unknown_chr"), aes(label=value), vjust=1, col="black")
g <- g + geom_text(data=toPlot.melt %>% filter(variable=="similar_unknown_chr"), aes(y=0,label=value), vjust=1, col="black")  

#write.csv(toPlot.melt, file="./Figures/barplot_TRsLocations_data.csv", row.names = FALSE, quote=FALSE)
pdf("./Figures/barplot_TRsLocations.pdf", width=8, height=6)
print(g)
dev.off()

## pies TRs Locations
toPlot=data.frame("chromosome"=rownames(res_venn_all_thpc.dff), 
                  "specificOrSameChr"=res_venn_all_thpc.dff$specificOrSameChr, 
                  "shared"=res_venn_all_thpc.dff$nMotifRep_chr-res_venn_all_thpc.dff$specificOrSameChr)
toPlot.melt=melt(toPlot)
toPlot.melt=merge(toPlot.melt, res_venn_all_thpc.dff, by.x="chromosome", by.y=0)
chromToKeep.s=gsub("Tps_LRv5b_","",chromToKeep)
toPlot.melt$chromosome=factor(toPlot.melt$chromosome, levels=chromToKeep.s)

plots.l=list()
for(curChr in chromToKeep.s){
  gg <- ggplot(toPlot.melt %>% filter(chromosome==curChr), aes(fill=variable, y=value, x="")) + 
    geom_bar(position="fill", stat="identity") + theme_light()  + ylab("%motif representant") +  coord_polar("y", start=0)
  gg <- gg + scale_fill_manual(values=c("darkgoldenrod1","grey")) +  theme_void() + ggtitle(curChr) +  theme(legend.position="none") 
  plots.l[[curChr]]=gg
}
cowplot::plot_grid(plotlist = plots.l, nrow=1)

write.csv(toPlot.melt, file="./Figures/pie_TRsLocations_data.csv", row.names = FALSE, quote = FALSE)

pdf("./Figures/pie_TRsLocations.pdf", width=8, height=6)
print(cowplot::plot_grid(plotlist = plots.l, nrow=1))
dev.off()


### Fig. 3 panel D -----
# input: Tps_motif_representants_nonOverlapping.txt (prepared in prepare_Tps_cleaned_final.R)

outTRs_nonOverlapping <- read.delim("./TR_cleaned/Tps_motif_representants_nonOverlapping.txt") 

outTRs_nonOverlapping$chr_s=gsub("Tps_LRv5b_","",outTRs_nonOverlapping$chr)
outTRs_nonOverlapping = outTRs_nonOverlapping %>% filter(chr_s %in% chromToKeep.s) %>% group_by(motif_representant) %>% 
  mutate(nChrs=length(unique(chr_s))) %>% ungroup() %>% 
  group_by(nChrs,chr_s, motif_representant) %>% summarise("nOcc"=n())
outTRs_nonOverlapping$chr_s=factor(outTRs_nonOverlapping$chr_s, levels=chromToKeep.s)
outTRs_nonOverlapping$chr_id=factor(gsub("scf","",as.character(outTRs_nonOverlapping$chr_s)), levels=1:12)
outTRs_nonOverlapping = outTRs_nonOverlapping %>% mutate(L_motif_representant = nchar(motif_representant))

outTRs_nonOverlapping$grp <- ifelse(outTRs_nonOverlapping$nChrs == 1, "chromosome-specific",
                 ifelse(outTRs_nonOverlapping$nChrs >=2 & outTRs_nonOverlapping <=4, "low sharing",
                        ifelse(outTRs_nonOverlapping$nChrs >=5 & outTRs_nonOverlapping <=8, "moderate",
                               ifelse(outTRs_nonOverlapping$nChrs >=9 & outTRs_nonOverlapping <=11, "high","ubiquitous"))))
outTRs_nonOverlapping$grp <- factor(outTRs_nonOverlapping$grp, levels=c("chromosome-specific","low sharing","moderate","high", "ubiquitous"))

outTRs_nonOverlapping$grp_ = factor(outTRs_nonOverlapping$grp, levels=rev(levels(outTRs_nonOverlapping$grp)))
g <- ggplot(outTRs_nonOverlapping, aes(x = grp_, y = L_motif_representant, fill = grp_))
g <- g + geom_flat_violin(
  position = position_nudge(x = 0, y = 0),
  adjust = 2, trim = TRUE, scale = "width",
  color = NA, alpha = 0.7, fill="#B0AEAC"
)
g <- g + geom_boxplot( col="grey33", fill="#B0AEAC",
                       position = position_nudge(x = -0.14, y = 0),
                       outlier.shape = NA, width = .18, lwd = .2
)
g <- g + coord_flip() +
  theme_light() +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank()
  ) + ylim(c(0, 180)) + xlab("Number of chromosomes") + ylab("sequence length (bps)")
g <- g + ggtitle("Lengths of TR sequences shared in N chr") + theme(legend.position = "none")

#pdf("./Figures/VlnPlots_nOcc_TRsharedinNchr_5grps_BW_vertical.pdf", width=6, height=10)
#print(g)
#dev.off()

toPlot$nOcc_bin <- cut(toPlot$nOcc, breaks = c(0,1,5,10,100,1000,4000), labels=c("1","(1,5]","(5,10]","(10,100]", "(100,1000]", ">1000"))
g <- ggplot(table(toPlot$nOcc_bin, toPlot$grp) %>% as.data.frame(), aes(x=Var2, y=Freq, fill=Var1)) + geom_bar(position="fill",stat="identity") 
g <- g + theme_light()
g <- g + scale_fill_brewer(palette = "Blues", name="nOcc") + scale_y_continuous(labels = scales::percent)
g <- g + ylab("Shared TR sequences (%)") + xlab("Number of chromosomes") + scale_y_continuous(labels = scales::percent) + labs(fill = "Number\nof occurrences") + theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12), axis.title.x = element_text(size = 12), axis.title.y = element_text(size = 12))

#pdf("./Figures/barplot_nOcc_TRsharedinNchr_5grps.pdf", width=10, height=6)
#print(g)
#dev.off()

#write.csv(toPlot, file="./Figures/barplot_nOcc_TRsharedinNchr_5grps_data.csv", row.names = FALSE, quote=FALSE)


### Supp. Fig 5 ----

## pie version of this barplot_nSpecies_nChr.pdf (Jan 2026)
# input: chms_grpByMotifRepresentant.dff => from Fig 3 Panel B
toPlot = chms_grpByMotifRepresentant.dff %>% as.data.frame()
toPlot$nChrs_grp = factor(toPlot$nChrs, levels=unique(toPlot$nChrs))

toPlot.df = toPlot %>% group_by(nChrs) %>% 
  summarise(nMotifs=sum(nMotifs)) %>% ungroup() 
toPlot.df <- toPlot.df %>%
  mutate(
    perc = nMotifs / sum(nMotifs) * 100,
    label = ifelse(perc> 50, paste0(round(perc, 1), "%"),""),
    ypos = cumsum(perc) - 0.5 * perc
  )
toPlot.df$nChrs_grp = factor(toPlot.df$nChrs, levels=unique(toPlot.df$nChrs))
gg <- ggplot(toPlot.df, aes(x = "", y = perc, fill = nChrs_grp)) +
  geom_bar(stat = "identity", width = 1) + coord_polar("y", start = 0) +
  geom_text(aes(y = ypos, label = label), color = "black", size = 8) 
gg <- gg + scale_fill_brewer(palette = "Set3", name="Number of chromosomes") +  theme_void() + ggtitle("Proportion of chromosome-specific TRs") 
gg <- gg +  theme(legend.position="top") + guides(fill = guide_legend(nrow = 2, byrow = TRUE))

pdf("./Figures/pie_nSpecies_nChr.pdf", width=6, height=6)
print(gg)
dev.off()
write.csv(toPlot.df, file="./Figures/pie_nSpecies_nChr_data.csv", row.names = FALSE, quote=FALSE)

# same idea, but representing only 2 categories: Chromosome-specific & Multiple-chromosomes
toPlot$isChrSpecific = ifelse(toPlot$nChrs==1,"Chromosome-specific", "Multiple-chromosomes")
toPlot.df = toPlot %>% group_by(isChrSpecific) %>% 
  summarise(nMotifs=sum(nMotifs)) %>% ungroup() 
toPlot.df <- toPlot.df %>%
  mutate(
    perc = nMotifs / sum(nMotifs) * 100,
    #    label = ifelse(perc> 50, paste0(round(perc, 1), "%\n(",nMotifs,")"),""),
    label = paste0(round(perc, 1), "%\n(",nMotifs,")"),
    ypos = cumsum(perc) - 0.5 * perc
  )
gg <- ggplot(toPlot.df, aes(x = "", y = perc, fill = isChrSpecific)) +
  geom_bar(stat = "identity", width = 1) + coord_polar("y", start = 0) +
  geom_text(aes(y = ypos, label = label), color = "black", size = 8) 
gg <- gg + scale_fill_manual(values=c("darkgoldenrod1","grey"))  +  theme_void() +  theme(legend.position="top",legend.title = element_blank()) 
gg <- gg + ggtitle("Proportion of chromosome-specific TRs", subtitle="66 TRs (<0.1%) are shared in all 12 chroms") 

#pdf("./Figures/pie_nChrSpecTRs.pdf", width=6, height=6)
#print(gg)
#dev.off()

#write.csv(toPlot.df, file="./Figures/pie_nChrSpecTRs_data.csv", row.names = FALSE, quote=FALSE)



### Supp. Fig 5 ----
# input: Tps_motif_representants_nonOverlapping.txt (prepared in prepare_Tps_cleaned_final.R)

outTRs_nonOverlapping <- read.delim("./TR_cleaned/Tps_motif_representants_nonOverlapping.txt") 

outTRs_nonOverlapping$chr_s=gsub("Tps_LRv5b_","",outTRs_nonOverlapping$chr)
toPlot = outTRs_nonOverlapping %>% filter(chr_s %in% chromToKeep.s) %>% group_by(motif_representant) %>% 
  mutate(nChrs=length(unique(chr_s))) %>% ungroup() %>% 
  group_by(nChrs,chr_s, motif_representant) %>% summarise("nOcc"=n())
toPlot$chr_s=factor(toPlot$chr_s, levels=chromToKeep.s)
toPlot$chr_id=factor(gsub("scf","",as.character(toPlot$chr_s)), levels=1:12)
toPlot = toPlot %>% mutate(L_motif_representant = nchar(motif_representant))

g <- ggplot(toPlot , aes(x=chr_id, y=log10(nOcc))) + geom_boxplot() 
g <- g + theme_light() + ylab("number of occurrences per chr (log10)") + xlab("chromosome") 
g <- g + ggtitle("TR sequences shared in N chr", subtitle="from Tps_motif_representants_nonOverlapping.txt") 
g <- g + theme(
  panel.grid.major.x = element_blank(),
  panel.grid.minor.x = element_blank()
)
g <- g + facet_wrap(.~nChrs, ncol=6)

#pdf("./Figures/boxplots_nOcc_TRsharedinNchr_supp.pdf", width=12, height=8)
#print(g)
#dev.off()

#write.csv(toPlot, file="./Figures/boxplots_nOcc_TRsharedinNchr_supp_data.csv", row.names = FALSE, quote=FALSE)

### Supp. Fig 5 ----
## the boxplot + violin version
# input: Tps_motif_representants_nonOverlapping.txt (prepared in prepare_Tps_cleaned_final.R)

library(PupillometryR) #geom_flat_violin
g <- ggplot(toPlot, aes(x=as.factor(nChrs), y=L_motif_representant, fill=as.factor(nChrs))) 
g <- g + geom_flat_violin(
  position = position_nudge(x = 0, y = 0),
  adjust = 2, trim = TRUE, scale = "width", color = NA, alpha = 0.7
) 
g <- g + geom_boxplot(
  position = position_nudge(x = -.2, y = 0),
  outlier.shape = NA, width = .2, lwd = .2,
) 
g <- g + theme_light() + ylim(c(0,180)) + xlab("Number of chromosomes") + ylab("sequence length (bps)")
g <- g + scale_fill_brewer(palette = "Set3", name="Number of chromosomes") 
g <- g + ggtitle("Lengths of TR sequences shared in N chr") + theme(legend.position = "none")

#pdf("./Figures/VlnPlots_nOcc_TRsharedinNchr.pdf", width=10, height=6)
#print(g)
#dev.off()

### reproduce plots VlnPlots_nOcc_TRsharedinNchr.pdf and xxx with _5grp
toPlot$grp <- ifelse(toPlot$nChrs == 1, "chromosome-specific",
                 ifelse(toPlot$nChrs >=2 & toPlot <=4, "low sharing",
                        ifelse(toPlot$nChrs >=5 & toPlot <=8, "moderate",
                               ifelse(toPlot$nChrs >=9 & toPlot <=11, "high","ubiquitous"))))
toPlot$grp <- factor(toPlot$grp, levels=c("chromosome-specific","low sharing","moderate","high", "ubiquitous"))

g <- ggplot(toPlot, aes(x=grp, y=L_motif_representant, fill=grp)) 
g <- g + geom_flat_violin(
  position = position_nudge(x = 0, y = 0),
  adjust = 2, trim = TRUE, scale = "width", color = NA, alpha = 0.7
) 
g <- g + geom_boxplot(
  position = position_nudge(x = -.2, y = 0),
  outlier.shape = NA, width = .2, lwd = .2,
) 
g <- g + theme_light() + ylim(c(0,180)) + xlab("Number of chromosomes") + ylab("sequence length (bps)")
g <- g + scale_fill_brewer(palette = "Set3", name="Number of chromosomes") 
g <- g + ggtitle("Lengths of TR sequences shared in N chr") + theme(legend.position = "none")

#pdf("./Figures/VlnPlots_nOcc_TRsharedinNchr_5grps_BW.pdf", width=10, height=6)
#print(g + scale_fill_manual( values=c("#E7E4E1","#D5D2CF","#B0AEAC","#787877","grey33")))
#dev.off()
