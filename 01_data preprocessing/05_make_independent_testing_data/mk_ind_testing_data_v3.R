library(tidyverse)
library("dplyr")
library(GenomicRanges)
library("plyr")
library(data.table)
library(BSgenome.Hsapiens.UCSC.hg38)
#
get_ind_test_data<-function(condition,peak_len,merging_ratio,benchmark,generalization){
load("/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/RLBase_metadata/rlsamples.rda")
load("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/samples_meta/Pos_samples_meta.RData")
rlsamples$tissue[grepl("HT108\\d+",rlsamples$tissue)]<-"HT1080"
#
# STEP1: select data

# condition1,better than DRIP-Seq
if(condition=="condition1"){sel_seq_modes<-c("DRIPc","DRIPc-HBD","R-ChIP","RDIP","RLCnT-HBD","RR-ChIP","sDRIP","ssDRIP")}
if(condition%in%c("condition2","condition3")){sel_seq_modes<-"DRIP"}

# check
# test1<-rlsamples[rlsamples$genome=="hg38",]
# test2<-test1[test1$label=='POS'&test1$prediction=='POS',]
# test3<-test2[test2$mode%in%c("DRIPc","DRIPc-HBD","R-ChIP","RDIP","RLCnT-HBD","RR-ChIP","sDRIP","ssDRIP","DRIP"),]
# test4<-test3[!test3$rlsample%in%Pos_samples_meta$experiment,]
# test5<-test4[test4$tissue%in%c("JURKAT","HT1080")]

#
Ind_test_data<-rlsamples[(!rlsamples$rlsample%in%Pos_samples_meta$experiment)
                         &(rlsamples$mode%in%sel_seq_modes)
                         &(rlsamples$genome=="hg38")
                         &(rlsamples$label=='POS')
                         &(rlsamples$prediction=='POS')
                         &(!rlsamples$tissue%in%c("JURKAT","HT1080")),]
Ind_test_data <- Ind_test_data %>%
  dplyr::filter(!if_all(everything(), is.na))


experiment<-Ind_test_data$rlsample
control<-Ind_test_data$control
genome<-Ind_test_data$genome
mode<-Ind_test_data$mode
name<-paste(Ind_test_data$rlsample,Ind_test_data$tissue,sep="__")
if(condition=="condition1"){
  strand_specific<-"yes"
}else{
  strand_specific<-"no"
}

Ind_test_meta<-data.frame(experiment,control,genome,mode,name,strand_specific)
write.csv(x = Ind_test_meta,file = paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/samples_meta_Ind_test/samples_meta_Ind_test_",condition,".csv"),quote = F,row.names = F)

# RLPIPEs
# run RLPIPEs shell script. see rlpipes_Ind_test_non_stranded.sh and rlpipes_Ind_test_stranded.sh


# sample groups
sample_group<-paste(Ind_test_data$mode,Ind_test_data$tissue,sep = "__")
Ind_test_data$sample_group<-sample_group
sel_cols<-c("rlsample","label","mode","lab","tissue","genotype","other","PMID","family","ip_type","strand_specific","study","paired_end","read_length","control","eff_genome_size","sample_group")
peak_merging_loc<-paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging_Ind_test_",condition,"/")
write.table(Ind_test_data[,sel_cols],paste0(peak_merging_loc,"/Ind_test_sample_meta_for_peak_merging.csv"),quote = F,row.names = F,col.names = T,na = '',sep = ",")


# STEP2: make summit files
source("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/mk_summit.R")
merging_loc<-paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging_Ind_test_",condition,"/")
sample_meta<-read.csv(paste0(peak_merging_loc,"/Ind_test_sample_meta_for_peak_merging.csv"))
if(condition=="condition3"){
  raw_peak_loc<-paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/DeepRloop_rawpeak/rlpipes_out_Ind_test_condition2/peaks/")  
}else{
  raw_peak_loc<-paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/DeepRloop_rawpeak/rlpipes_out_Ind_test_",condition,"/peaks/") 
}

prepare_summit(sample_meta = sample_meta,merging_loc=merging_loc,raw_peak_loc=raw_peak_loc,IndTest=T)

# STEP2.1 if condition3, Restrict peak length between 100 bps and 639 bps
if(condition=="condition3"){
  library("dplyr")
  library("stringr")
  orig_file_path <- paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging_Ind_test_",condition)
  all_files<-list.files(orig_file_path,pattern = "_summits.bed$",full.names = T,recursive = T)%>%as.data.frame()
  colnames(all_files)<-"orig_summit_file"
  
  for(file_path in all_files$orig_summit_file){
    is_narrow<-grepl("narrow",file_path)
    rlsample<-str_extract(string = file_path,pattern = "(SRX|ERX)\\d+")
    if(is_narrow){
      raw_peak_file<-file.path("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/DeepRloop_rawpeak/rlpipes_out_Ind_test_condition2/peaks/",paste0(rlsample,"_hg38.narrowPeak"))  
    }else{
      raw_peak_file<-file.path("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/DeepRloop_rawpeak/rlpipes_out_Ind_test_condition2/peaks/",paste0(rlsample,"_hg38.broadPeak"))  
    }
    library(vroom)
    orig_peak<-vroom(raw_peak_file, col_select = c(1:3), col_names = c("chr", "start", "end"))%>%as.data.frame()
    peak_len_lower<-100
    if(is_narrow){
      peak_len_upper<-639
    }else{
      peak_len_upper<-823
    }
    peak_len_orig<-orig_peak$end-orig_peak$start
    fil_idx<-which(peak_len_orig>=peak_len_lower&peak_len_orig<=peak_len_upper)
    orig_summit<-read.table(file_path, header = FALSE, col.names = c("chr", "start", "end","peak_name","score"))
    filtered_summit<-orig_summit[fil_idx,]
    #
    backup_file_path<-str_replace(file_path,pattern = "\\.bed",replacement = ".bedbk")
    file.rename(file_path, backup_file_path)
    write.table(filtered_summit[, c("chr", "start", "end","peak_name","score")], file_path, row.names = FALSE, col.names = FALSE,sep = "\t",quote = F)
  }
}

# STEP3: Merge peaks within the same group
script      <- "/home/user/exten_data/DSB/DSB_datasets/Preprocessing/ATAC_IterativeOverlapPeakMerging/createIterativeOverlapPeakSet.R"
blacklist   <- "/home/user/exten_data/DSB/DSB_datasets/black_list/all_problematic_regions.bed"
width <- peak_len
extend <- (width - 1) / 2

strictness_idx<-0
for( rule in c("1","max(1, round(n*0.1))","max(1, round(n*0.15))","max(1, round(n*0.2))","max(1, round(n*0.25))")){
  strictness_idx = strictness_idx + 1
  for( mode in unique(Ind_test_meta$mode) ){ 
    if( mode %in% c("DRIP","DRNA","MapR","RNH-CnR")){
      print("non-strand-spe mode, do not comb together")
      peak_types=c("broad_all","narrow_all")
    }else{
      print("strand-spe mode, comb together")
      peak_types=c("broad_all","broad_minus","broad_plus","narrow_all","narrow_minus","narrow_plus")
    }
    metadata=paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging_Ind_test_",condition,"/",mode,"/",mode,"_sample_meta.txt")
    for(peak_type in peak_types){
      print(paste0(rule,"--",mode,"--",peak_type,"--", width))
      summit_loc  <- paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging_Ind_test_",condition,"/",mode,"/peak_summit_dir/",peak_type,"/")
      outdir      <- paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging_Ind_test_",condition,"/out/","strictness_",strictness_idx,"/",mode,"/merged_peaks/",peak_type,"/merged_peaks_",width,"bps")
      if(!dir.exists(outdir)){dir.create(outdir,recursive = T)}
      cmd <- sprintf(
        "/home/user/Workdir/software/mamba/envs/R422/bin/Rscript %s \
          --metadata %s \
          --macs2dir %s \
          --outdir %s \
          --suffix _summits.bed \
          --blacklist %s \
          --genome hg38 \
          --spm 0 \
          --rule %s \
          --extend %s",
        shQuote(script),
        shQuote(metadata),
        shQuote(summit_loc),
        shQuote(outdir),
        shQuote(blacklist),
        shQuote(rule),
        extend
      )
      cmd <- gsub("[\n\r]+\\s*", " ", cmd)
      system(cmd,intern = T)
    }
  }
  
}

# STEP4: Merge peaks on positive and negative strands
if(condition=="condition1"){
source("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/scripts/mk_clean_merging_data.R")
for(strictness in seq(1,strictness_idx)){
  for(seq_mode in unique(Ind_test_meta$mode)){
    print(seq_mode)
    merged_peaks_loc<-paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging_Ind_test_",condition,"/out/","strictness_",strictness,"/",seq_mode,"/merged_peaks/")
    get_clean_merging_data(merged_peaks_loc,seqlen = peak_len)
  }
}
}
# make meta file
for(strictness in seq(1,strictness_idx)){
    all_peaks_loc<-list.dirs(paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging_Ind_test_",condition,"/out/strictness_",strictness),recursive = T)
    all_peaks_loc<-all_peaks_loc[grepl(pattern = "merged_peaks\\/.*_all$",all_peaks_loc)]
    all_peaks_meta<-matrix(NA,ncol = 5,dimnames = list(NULL,c("all_candidate_peaks","seq_mode","peak_type","peak_lens","group_name")))
    for(loc in all_peaks_loc){
    for(seq_len_ in c(width)){
      tgt_dir<-paste0(loc,"/merged_peaks_",seq_len_,"bps")
      all_peaks_loc_rank2<-list.dirs(tgt_dir)[-1]
      all_candidate_peaks<-dir(all_peaks_loc_rank2,full.names = T,pattern = ".bed$")
      base_name_ls<-lapply(strsplit(all_candidate_peaks,split = "\\/"),function(x){x})
      seq_mode<-unlist(lapply(base_name_ls,FUN = function(x){x[10]}))
      peak_type<-unlist(lapply(base_name_ls,FUN = function(x){x[12]}))
      peak_lens<-unlist(lapply(base_name_ls,FUN = function(x){x[13]}))
      peak_lens<-str_replace(string = peak_lens,pattern = "merged_peaks_",replacement = "")
      group_name<-unlist(lapply(base_name_ls,FUN = function(x){x[14]}))
      bed_meta<-data.frame(all_candidate_peaks,seq_mode,peak_type,peak_lens,group_name)
      all_peaks_meta<-rbind(all_peaks_meta,bed_meta)
    }
    }
    all_peaks_meta <- all_peaks_meta %>%dplyr::filter(!if_all(everything(), is.na))
    all_peaks_meta$"strand_spe"<-FALSE
    all_peaks_meta$"strand_spe"[grepl("strand",all_peaks_meta$peak_type)]<-TRUE
    all_peaks_meta$"peak"<-str_extract(all_peaks_meta$peak_type,pattern = "broad|narrow")
    all_peaks_meta$"input"<-TRUE
    all_peaks_meta$"input"[grepl("NA",all_peaks_meta$group_name)]<-FALSE
    all_peaks_meta$"cell_line"<-unlist(lapply(strsplit(all_peaks_meta$group_name,split = "__"),function(x){x[2]}))
    all_peaks_meta$"model_id"<-paste(all_peaks_meta$group_name,all_peaks_meta$peak_type,all_peaks_meta$peak_lens,sep = "__")
    
    write.table(all_peaks_meta,file = paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging_Ind_test_",condition,"/out/strictness_",strictness,"/all_peaks_merging_meta.txt"),sep="\t",quote = F,row.names = F,col.names = T)
}

# STEP5: collect training data
seq_length<-paste0(peak_len,"bps")
#
train_DeepRloop<-data.table::fread(paste0("/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/",condition,"/merging_ratio_",merging_ratio,"/",seq_length,"/data_sets_meta.txt"),nThread = 4)%>%as.data.frame()
train_DeepRloop_pos<-train_DeepRloop[train_DeepRloop$label==1,]
train_DeepRloop_neg<-train_DeepRloop[train_DeepRloop$label==0,]
#
train_DeepER_pos<-read.table("/media/user/hard_disk3/DeepRloop_proj/down_ana/benchmark/DeepER_data/RChIP.intersect.bed")
train_DeepER_neg<-read.table("/media/user/hard_disk3/DeepRloop_proj/down_ana/benchmark/DeepER_data/neg_5k.bed")
# POS data
excluded_region_pos <- rbindlist(
  list(
    as.data.table(train_DeepRloop_pos)[, c(1,2,3)],
    as.data.table(train_DeepER_pos)[, c(1,2,3)]
  ),
  use.names = FALSE
)
colnames(excluded_region_pos)[1]<-"chr"
excluded_region_pos_gr<-makeGRangesFromDataFrame(excluded_region_pos, 
                                                 keep.extra.columns = TRUE,
                                                 ignore.strand = TRUE,
                                                 starts.in.df.are.0based = TRUE)
excluded_region_pos_gr_reduced<-IRanges::reduce(excluded_region_pos_gr)
# NEG data
excluded_region_neg <- rbindlist(
  list(
    as.data.table(train_DeepRloop_neg)[, c(1,2,3)],
    as.data.table(train_DeepER_neg)[, c(1,2,3)]
  ),
  use.names = FALSE
)
colnames(excluded_region_neg)[1]<-"chr"
excluded_region_neg_gr<-makeGRangesFromDataFrame(excluded_region_neg, 
                                                 keep.extra.columns = TRUE,
                                                 ignore.strand = TRUE,
                                                 starts.in.df.are.0based = TRUE)
excluded_region_neg_gr_reduced<-IRanges::reduce(excluded_region_neg_gr)

# STEP6. Exclude used training data from Test-data
source("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/scripts/mktrain_data/mktrain_data_multi_tgts.R")
seq_len_<-paste0(peak_len,"bps")
for(strictness in seq(1,strictness_idx)){
  all_peaks_meta<-paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging_Ind_test_",condition,"/out/strictness_",strictness,"/all_peaks_merging_meta.txt")
  all_peaks_meta<-read.table(all_peaks_meta,sep="\t",header = T,check.names = T)
  if(condition=="condition1"){
    data_meta_sel<-subset(all_peaks_meta,peak=="narrow"&strand_spe=="TRUE"&seq_mode%in%unique(all_peaks_meta$seq_mode)&(!cell_line%in%c("JURKAT","HT1080"))) 
  }else{
    data_meta_sel<-subset(all_peaks_meta,peak=="narrow"&seq_mode%in%unique(all_peaks_meta$seq_mode)&(!cell_line%in%c("JURKAT","HT1080")))
  }
  
  rloop_features_loc<-paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/rloop_features_Ind_test/strictness_",strictness,"/")
  if(!dir.exists(rloop_features_loc)){dir.create(rloop_features_loc)}
  final_out<-paste0("/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/Ind_test_clean_data_v2/strictness_",strictness,"/")
  peak_width<-paste0(peak_len,"bps")
  
  if(benchmark){
    gc_content<-get_clean_dataset(data_meta = data_meta_sel,cond_name = condition,seq_len_ = peak_width,rloop_features_loc = rloop_features_loc,merging_ratio = merging_ratio,overlap_ratio=0.2,out_loc=final_out,Ind_test = TRUE,excluded_region_neg_gr=excluded_region_neg_gr_reduced,excluded_region_pos_gr = excluded_region_pos_gr_reduced)
  }else if(generalization){
    gc_content<-get_clean_dataset(data_meta = data_meta_sel,cond_name = condition,seq_len_ = peak_width,rloop_features_loc = rloop_features_loc,merging_ratio = merging_ratio,overlap_ratio=0.2,out_loc=final_out,Ind_test = TRUE,excluded_region_neg_gr=NULL,excluded_region_pos_gr = NULL)
  }
}

}

#
get_ind_test_data(condition = "condition1",peak_len = 1201,merging_ratio = 0.8,benchmark=T,generalization=F) # 1201bps benchmark with DeepER、finder
