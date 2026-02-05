library("readxl")
library("dplyr")
library("rlist")
library("stringr")
#downloaded RLBP-TFChip-Seq  source  data pool  comes from PMID:35666183  Table S1 S3
##
RLBPs_all_meta_loc<-"/media//hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/PMID_35666183_TableS1.xlsx"
#
RLBPs_IP_MS<-read_xlsx(RLBPs_all_meta_loc,sheet = 1)
RLBPs_IP_MS<-RLBPs_IP_MS[4:nrow(RLBPs_IP_MS),1:3]
colnames(RLBPs_IP_MS)<-c("Cristini_2018_IPMS","Wang_2018_IPMS","Wu_2021_IPMS")
#
RLBPs_Prox_MS<-read_xlsx(RLBPs_all_meta_loc,sheet = 2)
RLBPs_Prox_MS<-RLBPs_Prox_MS[4:nrow(RLBPs_Prox_MS),1:2]
colnames(RLBPs_Prox_MS)<-c("Mosler_ProxMS","Yan_ProxMS")
#
All_RLBPs<-bind_rows(RLBPs_IP_MS,RLBPs_Prox_MS)
All_RLBPs_vec<-unique(unlist(apply(All_RLBPs,2,na.omit)))
saveRDS(All_RLBPs_vec,file = "/media//hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/all_candidate_rlbps.rds")

##
library("rtracklayer")
library("BSgenome")
library("BSgenome.Hsapiens.UCSC.hg38")
# download files
# STEP1: click https://www.encodeproject.org/
# STEP2: click Data-Experiment search
# STEP3：click Report
# STEP4：click Download TSV
# url：https://www.encodeproject.org/report.tsv?type=Experiment&control_type!=*&status=released&perturbed=false
encode_Func_meta_loc<-"/media//hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/ENCODE_proj/experiment_report_2025_10_20_2h_15m.tsv"
encode_proj_meta<-read.table(encode_Func_meta_loc,sep = "\t",skip = 1,header = T,check.names = F,quote = "",comment.char = "")
encode_proj_meta_human_TFChIP<-encode_proj_meta[encode_proj_meta$Organism=="Homo sapiens"&encode_proj_meta$`Assay title`=="TF ChIP-seq",]
#
RLBP_genes<-All_RLBPs_vec
encode_genes<-c()
for(gene in encode_proj_meta_human_TFChIP$`Target gene symbol`){
  if(length(grep(",",gene))>0){
    gene<-unlist(strsplit(gene,","))
  }else
    gene<-gene
  encode_genes<<-c(encode_genes,gene)  
}

#
encode_genes<-as.character(na.omit(unique(encode_genes)))
inter_BPs<-intersect(encode_genes,RLBP_genes) #276

#setdiff
all_canditate_tfs<-readRDS("/media//hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/Merged_MEMEs/all_candidate_tfs.rds")
bina_RLBPs_TFs<-inter_BPs[inter_BPs%in%all_canditate_tfs]
pick_BPs_final<-inter_BPs[!inter_BPs%in%all_canditate_tfs] # 157


## now go to encode and download the metadata
# condition：
##Assay 
# Assay type:DNA binding
# Assay title：TF ChIP-seq；
# Target of assay：pick_BPs_final
# Hide control experiments:yes;
##Biosample
# organism:Homo Sapiens
# Biosample treatment:NT
# Perturbation: not perturbed
##Analysis
# Genome assembly:GRCh38
# Availiable file types:bed narrowPeak
##Quality
# status:released
# Audit category 
### 
### click Add all items to cart 474

# tick Show default data only，
# tick Expreiment,TF-ChIP-seq,released,GRCh38,Bed file,ENCODE Processing Pipeline
# click Download default files  bigBed files, meta: the first line of urls

meta_info<-read.table("/media//hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/ENCODE_proj/RLBPs_download/rlbp_chip_seq_474_metadata.tsv",sep = "\t",header = T,quote = "")
no_genetic_mod<-meta_info$Biosample.genetic.modifications.methods==""
meta_info_fil1<-meta_info[no_genetic_mod,]
#
low_rank_rep<-meta_info_fil1$Output.type=="pseudoreplicated IDR thresholded peaks"
meta_info_fil2<-meta_info_fil1[!low_rank_rep,]
#
priority <- c(
  "optimal IDR thresholded peaks" = 1,
  "IDR thresholded peaks" = 2,
  "conservative IDR thresholded peaks" = 3
)
meta_info_fil3 <- meta_info_fil2 %>%
  mutate(priority = priority[Output.type]) %>%
  # 
  mutate(priority = ifelse(is.na(priority), 999, priority))
  # 
meta_info_fil3 <- meta_info_fil3 %>%
  group_by(Experiment.accession) %>%
  slice_min(order_by = priority, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(-priority)  

write.table(meta_info_fil3,"/media//hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/ENCODE_proj/RLBPs_download/rlbp_chip_seq_after_fil_metadata.tsv",sep = "\t",col.names = T,row.names = F,quote = F)
write.table(meta_info_fil3$File.download.URL,"/media//hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/ENCODE_proj/RLBPs_download/rlbp_chip_seq_after_fil_download_urls.txt",sep = "\t",quote = F,row.names = F,col.names = F)
