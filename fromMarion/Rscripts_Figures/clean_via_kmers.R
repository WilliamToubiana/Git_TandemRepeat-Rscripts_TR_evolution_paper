library(dplyr)

#### main function to clean up TRs resulting from perl script (via k-mers like approach) -----
## This function aims at identifying redundant motifs, by detecting repeatable k-mers within our TR set.
## To reduce the search space, only k-mers whose lengths share a common divisor with the motif lengths are considered 

clean_via_kmers <- function(inputTRs, outpref="specie"){
  
  extendMotif <- function(s, n){
    ss=paste(rep(s, length.out = n), collapse = "")
    substring(ss,1,n)
  }
  
  print(outpref)
  allLengths = setdiff(sort(unique(inputTRs$motif_length)),1) # no need to treat k-mers from motif of length 1
  tot_aomfi=0;
  remain=inputTRs   #inputTRs already removed copy_nb < 5 & duplicated motifs & duplicated aomf
  
  marked=data.frame("motif_length"=inputTRs$motif_length,"motif"=inputTRs$motif,"aomfi"=inputTRs$aomfi)
  nRemoved.l=list()
  motifsRemoved.l=list()
  for(i in allLengths){
    v = allLengths[which(allLengths %% i == 0)] # find all motif lengths sharing a common divisor
    if(length(v)>0){v_max=max(v)}else{v_max=i} # then extend to the max length 
    dd = remain %>% filter(motif_length %in% v) # consider motifs with these lengths and extend their aomfi to v_max => group_by(aomfi_ext) and keep the 1st one (object order per motif length -> keep shortest representative) 
    print(sprintf("length %d: concerned %d different lengths (v_max: %d) => %d rows", i, length(v), v_max,nrow(dd)))
    #   print(nrow(dd))
    if(nrow(dd)>0){
      dd = dd[,1:7]
      dd$isDuplicated=duplicated(dd$motif)
      dd$aomfi_ext=sapply(dd$aomfi,extendMotif,v_max)
      dd = dd %>% arrange(aomfi_ext, motif_length)
      dd$isDuplicated_aomfi=duplicated(dd$aomfi)
      dd$isDuplicated_aomfi_ext=duplicated(dd$aomfi_ext)
      dd$isDupNew_aomfi=dd$isDuplicated_aomfi_ext==TRUE & dd$isDuplicated_aomfi==FALSE
      aomfiToRemove = unique(dd %>% filter(isDuplicated_aomfi_ext==TRUE) %>% pull(aomfi_ext))
      motifsToKeep = unique(dd %>% filter(isDuplicated_aomfi_ext==FALSE) %>% pull(motif))
      toRemove = dd %>% group_by(aomfi_ext) %>% reframe("n"=length(aomfi_ext),"minMotif"=head(motif,1), "minAomfi"=head(aomfi,1), "dupMotifs"=paste(motif, collapse=";",sep=""), "dupMotifs_chrs"=paste(chr, collapse=";",sep="")) 
      motifsToRemove=dd %>% filter(aomfi_ext %in% aomfiToRemove) %>% pull(motif)
      motifsToRemove_nonMin = setdiff(motifsToRemove,motifsToKeep)
      marked[,paste0("L_",i)]=ifelse(inputTRs$motif %in% dd$motif, 
                                     ifelse(inputTRs$motif %in% motifsToRemove,
                                            ifelse(inputTRs$motif %in% motifsToRemove_nonMin,
                                                   "duplicated","MinMotif"),
                                            "notDup"),
                                     "notTreated")
      nBefore=nrow(remain)

      remain=rbind(remain %>% filter(!motif_length %in% v), dd %>% filter(motif %in% motifsToKeep) %>% select(colnames(remain)))
      tot_aomfi <- tot_aomfi + (nBefore - nrow(remain))
      nRemoved.l[[paste0("L_",i)]]=list("nLengths"=length(v),"nRemoved"=nBefore - nrow(remain), "nRemain"=nrow(remain),
                                        "pc_removed"=100* (nBefore - nrow(remain)) / nBefore,
                                        "remaining_Lengths"=length(unique(remain$motif_length)))
      motifsRemoved.l[[paste0("L_",i)]]=list("toRemove"=toRemove,"motifsToRemove"=motifsToRemove,"aomfiToRemove"=aomfiToRemove)
    }
  }
  print("1st part done")
  nRemoved.df=do.call(rbind,lapply(nRemoved.l,unlist)) %>% as.data.frame()
  View(nRemoved.df %>% filter(nRemoved>0)) # 35

  #save_if_needed <- function(objToSave, outfile, name = "object"){
  #  if(!file.exists(outfile)){ 
  #    saveRDS(objToSave, file=outfile)
  #    print(paste0("will save ",name," into ",outfile)); 
  #  } else{print(paste0(outfile, " already exists. Object ",name," not saved"))}
  #}
   
  saveOutfiles=FALSE
  if(saveOutfiles){ 
  #saveRDS(inputTRs, file="Tps_inputTRs.rds")
    outfile=paste0("./TR_cleaned/",outpref, "_inputTRs.rds")
    if(!file.exists(outfile)){ 
      print(paste0("will save inputTRs into ",outfile)); 
      #saveRDS(inputTRs, file=outfile)
      } else{print(paste0(outfile, " already exists. Object inputTRs not saved"))}
  
    #saveRDS(remain,file="Tps_remain.rds")#118243
    outfile=paste0("./TR_cleaned/",outpref, "_remain.rds")
    if(!file.exists(outfile)){ print(paste0("will save remain into ",outfile)); saveRDS(remain, file=outfile)} else{print(paste0(outfile, " already exists. Object remain not saved"))}
    
    #saveRDS(marked, file="Tps_marked.rds") 
    outfile=paste0("./TR_cleaned/",outpref, "_marked.rds")
    if(!file.exists(outfile)){ print(paste0("will save marked into ",outfile)); saveRDS(marked, file=outfile)} else{print(paste0(outfile, " already exists. Object marked not saved"))}
    
    #saveRDS(motifsRemoved.l, file="Tps_motifsRemoved_l.rds") # list of 606 (1 per length group -> the one used to do the cleaning per block of motif lengths sharing the same common divisor)
    outfile=paste0("./TR_cleaned/",outpref, "_motifsRemoved_l.rds")
    if(!file.exists(outfile)){ print(paste0("will save motifsRemoved.l into ",outfile)); saveRDS(motifsRemoved.l, file=outfile)} else{print(paste0(outfile, " already exists. Object motifsRemoved.l not saved"))}
    
    #saveRDS(nRemoved.df, file="Tps_nRemoved_df.rds")
    outfile=paste0("./TR_cleaned/",outpref, "_nRemoved_df.rds")
    if(!file.exists(outfile)){ print(paste0("will save nRemoved.df into ",outfile)); saveRDS(nRemoved.df, file=outfile)} else{print(paste0(outfile, " already exists. Object nRemoved.df not saved"))}
    
    #write.table(Tps_remain, file="Tps_cleaned.txt", row.names = FALSE, quote=FALSE, sep="\t") -> the one used to calculate pairwise Levenstein distances
    outfile=paste0("./TR_cleaned/",outpref, "_cleaned.txt")
    if(!file.exists(outfile)){ print(paste0("will save remain into ",outfile)); write.table(remain, file=outfile, row.names = FALSE, quote=FALSE, sep="\t")} else{print(paste0(outfile, " already exists. TRs remain not exported"))}
}

  motifsRemoved.df=do.call(rbind,lapply(motifsRemoved.l, function(ll){ll$toRemove})) %>% data.frame() # 504670      7 (120895 unique min_motif [same for minAomfi], 234627 aomfi_ext but not important)
  #saveRDS(motifsRemoved.df, file="motifsRemoved_df.rds")
  outfile=paste0("./TR_cleaned/",outpref, "_motifsRemoved_df.rds")
  if(!file.exists(outfile)){ 
    print(paste0("will save remain into ",outfile)); 
    #ok: saveRDS(motifsRemoved.df, file=outfile)
  } else{print(paste0(outfile, " already exists. Object motifsRemoved.df not saved"))}
  
  # length(unique(motifsRemoved.df$minMotif)) => 120895
  return(motifsRemoved.df)
}
