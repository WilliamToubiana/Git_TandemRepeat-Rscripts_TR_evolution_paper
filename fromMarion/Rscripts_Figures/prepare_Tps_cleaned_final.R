library(dplyr)


## main function to clean up TRs resulting from perl script (via k-mers like approach)
# This function aims at identifying redundant motifs, by detecting repeatable k-mers within our TR set.
# To reduce the search space, only k-mers whose lengths share a common divisor with the motif lengths are considered 
source("R/clean_via_kmers.R") #load fuction clean_via_kmers()


## prepare Tps_cleaned_withMainRepresentant.rds ----
# Input: TRs in xxx_parse_minimal_rotation.txt (e.g., "TR_annotation/Tps_LRv5b/Tps_LRv5b_mtDNAv350.fasta.2.7.7.80.10.50.2000_parse_minimal_rotation.txt")
# Output: TRs completed with minimal representative (Tps_cleaned_withMainRepresentant.rds)
# required function: clean_via_kmers() in R script clean_via_kmers.R
# parameter: curSpecies (e.g., curSpecies="Tps") # set it to the desired species.

curSpecies="Tps" # set it to the desired species.

srcfiles=list.files(path="TR_annotation",pattern="_parse_minimal_rotation.txt", recursive=TRUE, full=TRUE)
inputfile = grep(curSpecies, srcfiles, value=TRUE) #"TR_annotation/Tps_LRv5b/Tps_LRv5b_mtDNAv350.fasta.2.7.7.80.10.50.2000_parse_minimal_rotation.txt"

### Step1: load TRs & retain unique TRs with copy_nb > 5 ----
allTRs = read.delim(inputfile, header=TRUE) # 632723 x 7
message(paste0(nrow(allTRs)," TRs in total"))

n_minCopyNb=5
allTRs_filtered = allTRs %>% filter(copy_nb > n_minCopyNb) #277265 x 7
message(paste0(nrow(allTRs_filtered)," TRs with copy_nb > ",n_minCopyNb))

allTRs_filtered$isDuplicated=duplicated(allTRs_filtered$motif)
allTRs_filtered = allTRs_filtered %>% filter(isDuplicated==FALSE) #141949 x 7
message(paste0(nrow(allTRs_filtered)," TR unique motifs"))

allTRs_filtered$isDuplicated_aomfi=duplicated(allTRs_filtered$aomfi)
allTRs_filtered = allTRs_filtered %>% filter(isDuplicated_aomfi==FALSE) #124871 x 7
message(paste0(nrow(allTRs_filtered)," TR unique motifs & aomfi"))

# prepare a named vector motif -> aomfi 
motif2aomfi.df=unique(allTRs_filtered %>% select("motif","aomfi")) 
motif2aomfi <- setNames(motif2aomfi.df$aomfi, motif2aomfi.df$motif)

### Step2: identify redundant motifs (k-mers approach) & keep a unique minimal motif representative per TR ----

#### Step 2a: Identify redundant motifs based on the presence of repeatable k-mers. ----
## At this stage, a given motif may appear multiple times (once per valid repeatable k-mer).
motifsRemoved.df<-clean_via_kmers(allTRs_filtered, outpref = curSpecies) #also in Tps_inputTRs.rds
#motifsRemoved.df=readRDS("./TR_cleaned/Tps_motifsRemoved_df.rds")

#### Step 2b: Clean the table to retain only a single representative — the shortest repeatable k-mer — for each motif. ----
dupMotif_motif2grpAomfi <- apply(motifsRemoved.df, 1, function(v) {
  # Extract the minimal motif representative
  curAomfi <- as.character(v["minAomfi"])
  
  # Split the duplicated motifs by ";"
  dupMotifs_str <- as.character(v["dupMotifs"])
  dupMotifs <- unlist(strsplit(dupMotifs_str, ";"))
  
  # Map each duplicated motif to its corresponding motif2aomfi group and pair it with the minimal motif
  tt <- t(sapply(dupMotifs, function(motif) {
    c(as.character(motif2aomfi[motif]), curAomfi)
  }))
  
  # Assign meaningful column names
  colnames(tt) <- c("motif", "motif_representative")
  
  return(tt)
})

# retains only the shortest representative for each unique motif
motifs_df <- do.call(rbind, dupMotif_motif2grpAomfi) %>%
  as.data.frame() %>%
  arrange(motif, motif_representative) %>%
  distinct(motif, .keep_all = TRUE) %>% 
  group_by(motif) %>%
  mutate(L_motif_representative = nchar(motif_representative)) %>%
  filter(L_motif_representative == min(L_motif_representative)) %>%
  ungroup()


# motifRep could also been represented by a motifRep itself=>  Resolve transitive motif relationships (motif → motif_representative → final_representative)
motif_transitive_pairs <- merge(
  motifs_df[, c("motif", "motif_representative")],
  motifs_df[, c("motif", "motif_representative")],
  by.x = "motif_representative", by.y = "motif"
)

motifs2MotifRepresentative.df <- unique(rbind(
  motif_transitive_pairs[, c("motif_representative", "motif_representative.y")],
  motif_transitive_pairs[, c("motif", "motif_representative.y")]
))
colnames(motifs2MotifRepresentative.df) <- c("motif", "motif_representative")
motifs2MotifRepresentative.df$L_motif_representative <- nchar(motifs2MotifRepresentative.df$motif_representative)


## Adds manual representative assignments for single-nucleotide motifs.
# Single-nucleotide motifs: collapse complementary-strand equivalents
# (T≡A and G≡C since reverse-complement gives the same TR).
motifs2MotifRepresentative.df=rbind(motifs2MotifRepresentative.df, 
                                  data.frame("motif"=c("A","T","G","C"),
                                             "motif_representative"=c("A","A","C","C"),
                                             "L_motif_representative"=c(1,1,1,1)
                                  )
)
#124873 x 3


### Step 3: Complete the initial TR table with motif representative ----
outTRs <- allTRs %>%
  filter(copy_nb > n_minCopyNb) %>%
  mutate(
    isDuplicated = duplicated(motif),
    isDuplicated_aomfi = duplicated(aomfi)
  )

outTRs=merge(outTRs, motifs2MotifRepresentative.df, by.x="aomfi", by.y="motif", all.x=TRUE) 
#277265   x  11 [motif representative has been decided to by the aomfi]

outTRs <- outTRs %>%
  group_by(motif_representative) %>%
  mutate(
    min = min(motif_length),
    max = max(motif_length),
    nMotifsRepresented = n() #number of rows in the current group
  ) %>%
  ungroup()


outrds_ = paste0("./TR_cleaned/",curSpecies,"_cleaned_withMainRepresentant.rds") 
message(outrds_) # e.g., /TR_cleaned/Tps_cleaned_withMainRepresentant.rds
#saveRDS(outTRs, outrds_)


## Prepare Tps_motif_representants_nonOverlapping.txt ----
outTRs <- readRDS("./TR_cleaned/Tps_cleaned_withMainRepresentant.rds") #277265     14
outTRs$chr_start<-paste(outTRs$chr, outTRs$start, sep = "_")
outTRs$chr_end<-paste(outTRs$chr, outTRs$end, sep = "_")
outTRs_filtered <- outTRs %>%
  group_by(chr_start) %>%              # Group by the start position
  filter(motif_length == min(motif_length)) %>%  # Keep only the rows with the shortest motif
  ungroup()                                 # Ungroup after filtering
# 255163     16

outTRs_filtered2 <- outTRs_filtered %>%
  group_by(chr_end) %>%              # Group by the end position
  filter(motif_length == min(motif_length)) %>%  # Keep only the rows with the shortest motif
  ungroup()                                 # Ungroup after filtering
#247714     16

outTRs_nonOverlapping <- outTRs_filtered2
write.table(outTRs_filtered2, file= "./TR_cleaned/Tps_motif_representants_nonOverlapping.txt", quote=FALSE, row.names = FALSE, sep="\t")
# note: our local version only gets 5 columns: "motif_representant"   "chr"                  "start"                "end"                  "copy_nb"
# renamed it ../TR_cleaned/Tps_motif_representants_nonOverlapping_5columns.txt


## Prepare above80_Oct2024_withMotifs.rds ----
# Input: above80_Oct2024.txt & Tps_cleaned_input.txt (from steps 6 and 2 respectively) 
# Output: above80_Oct2024_withMotifs.rds

table_<-read.table("above80_Oct2024.txt", header=F, sep="\t", quote="")
table$seq1<-gsub(">","",as.character(table$seq1))
table$seq2<-gsub(">","",as.character(table$seq2))

## add corresponding motifs 
Tps_cleaned_input <- read.delim("Tps_cleaned_input.txt", header=FALSE) ## these are the mapping between motif (in Tps_cleaned and sequence ID -- e.g. >seq_1, >seq_2,... -- used in the levenstein distance)
colnames(Tps_cleaned_input)=c("seqID","motif")
Tps_cleaned_input$seqID=gsub("^>","",Tps_cleaned_input$seqID)
table_ = merge(table, Tps_cleaned_input, by.x="seq1", by.y="seqID", all.x=TRUE)
colnames(table_)[ncol(table_)]="motif_seq1"

pairs_80pc = merge(table_, Tps_cleaned_input, by.x="seq2", by.y="seqID", all.x=TRUE)
colnames(pairs_80pc)[ncol(pairs_80pc)]="motif_seq2"
pairs_80pc=pairs_80pc[,c("block", "seq1", "seq2", "LevensteinDistance", "normalised_Distance",  "execution_Time","length_seq1", "length_seq2","motif_seq1","motif_seq2")]
# 6157499 x 10
#saveRDS(pairs_80pc,file="above80_Oct2024_withMotifs.rds")

outTRs <- readRDS("./TR_cleaned/Tps_cleaned_withMainRepresentant.rds") #277265     14
d_ = unique(outTRs[,c("motif","motif_representant")]) # 141949      2 (118'243 motif representant)
tmp <- merge(pairs_80pc, d_, by.x="motif_seq1", by.y="motif")
colnames(tmp)[11]="motifRep_seq1"
pairs_80pc_withMotifRep <- merge(tmp, d_, by.x="motif_seq2", by.y="motif") # 6157499      12
colnames(pairs_80pc_withMotifRep)[12]="motifRep_seq2"
pairs_80pc_withMotifRep=pairs_80pc_withMotifRep[,c(colnames(pairs_80pc)[1:10],"motifRep_seq1","motifRep_seq2")] #reorder columns
#saveRDS(pairs_80pc_withMotifRep, file="above80_Oct2024_withMotifs_and_MotifRepresentant.rds")

