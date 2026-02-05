library(GenomicRanges)
library(BSgenome.Hsapiens.UCSC.hg38)  
library(Biostrings)
library("dplyr")
library("stringr")
library("rtracklayer")
#
get_datasets<-function(pos_data_loc,out_loc,genome_gc_bins,all_rl_regions,overlap_ratio=0.2,strategy='chr_split',Ind_test=F,excluded_region_pos_gr=NULL,excluded_region_neg_gr=NULL){
  
  if(is.character(pos_data_loc)&&grepl(pattern = "\\.rds$",x = pos_data_loc)){
    pos_data<-readRDS(pos_data_loc)
    if(!grepl("All_Samples",basename(pos_data_loc))){
      pos_data<-pos_data@rowRanges
    }
  }else{
    pos_data<-pos_data_loc
  }
  chr_lvs<-c(paste0("chr",seq(1,22)),"chrX")
  genome<-BSgenome.Hsapiens.UCSC.hg38
  #
  pos_data<-pos_data[seqnames(pos_data)%in%chr_lvs]
  seqlevels(pos_data)<-chr_lvs
  pos_seqs <- getSeq(x = genome,pos_data)
  pos_gc <- letterFrequency(pos_seqs, "GC", as.prob = TRUE)[,1]
  mcols(pos_data)$gc<-pos_gc
  # Use the median of positive entry counts across all labels as the sampling number for absolute negative samples
  
  if(Ind_test){
    if(!is.null(excluded_region_pos_gr)){
      pos_region_overlap<-findOverlaps(query =  pos_data,subject = excluded_region_pos_gr,minoverlap = overlap_ratio*width(pos_data)[1],ignore.strand=TRUE)
      pos_data<-pos_data[-pos_region_overlap@from]}
    pos_data$"name"<-paste0("pos_seq_",seq_along(pos_data))
    mid_pos_items<-ceiling(median(apply(as.data.frame(mcols(pos_data))[,grep(pattern = "__",x = names(mcols(pos_data)))],MARGIN = 2,sum))) 
  }else{
    mid_pos_items<-ceiling(median(apply(as.data.frame(mcols(pos_data))[,grep(pattern = "ERP|SRP",x = names(mcols(pos_data)))],MARGIN = 2,sum)))
  }
  set.seed(2)
  pos_data_fil<-pos_data[sample(length(pos_data),mid_pos_items)]
  # drop out positive GC-bins
  all_rl_regions<-readRDS(all_rl_regions)
  overlaps<-findOverlaps(query = all_rl_regions,subject = genome_gc_bins,minoverlap = overlap_ratio*width(pos_data)[1],ignore.strand=TRUE)
  gc_bins_fil<-genome_gc_bins[-overlaps@to]
  gc_bins_fil<-gc_bins_fil[gc_bins_fil$gc>=min(pos_data$gc)&gc_bins_fil$gc<=max(pos_data$gc)]
  
  # GC content distribution of positive regions
  pos_gc_breaks <- seq(min(pos_data_fil$gc), max(pos_data_fil$gc), length.out = 50) # interval
  pos_gc_counts <- hist(pos_data_fil$gc, breaks = pos_gc_breaks, plot = FALSE)$counts # frequency
  neg_gc<- numeric(0) 
  sel_neg_idx<-numeric(0)
  #
  #
  hist_data_ls<-list()
  for (i in 1:length(pos_gc_counts)) {
    # print(i)
    if (pos_gc_counts[i] > 0) {
      pool_idx<-which(gc_bins_fil$gc > pos_gc_breaks[i] & gc_bins_fil$gc <= pos_gc_breaks[i + 1])
      if(length(pool_idx)>0){
        set.seed(2)
        neg_in_interval <- gc_bins_fil$gc[pool_idx]
        sel_size<-pos_gc_counts[i]
        if(sel_size>length(pool_idx)){
          sel_size<-length(pool_idx) 
          print(paste0("insufficient neg region ",i))
        }
        sel_idx_local<-sample(1:length(pool_idx), size = sel_size, replace = FALSE)
        neg_gc <- c(neg_gc, neg_in_interval[sel_idx_local])
        
        sel_idx_global<-pool_idx[sel_idx_local]
        sel_neg_idx<-c(sel_neg_idx,sel_idx_global)
      }else{
        print(paste0("no neg region in chunk ",i))  
      }
    }
  }
  ks_test <- ks.test(pos_data_fil$gc, neg_gc)
  #
  print(paste0("ks test p-value: ",ks_test$p.value))
  if(ks_test$p.value<=0.05){
    print("Inconsistent GC distribution of positive and negative sample data")
  }else{
    print("Positive and negative samples have consistent GC distribution")
  }
  max_len <- max(length(pos_data_fil$gc), length(neg_gc))
  length(pos_data_fil$gc) <- max_len
  length(neg_gc) <- max_len
  hist_data_ls[['pos_neg_gc']]<-data.frame(pos_gc_content=pos_data_fil$gc,neg_gc_content=neg_gc)
  #
  neg_data<-gc_bins_fil[sel_neg_idx]
  
  if(Ind_test){
    if(!(is.null(excluded_region_neg_gr))){
      neg_region_overlap<-findOverlaps(query =  neg_data,subject = excluded_region_neg_gr,minoverlap = overlap_ratio*width(pos_data)[1],ignore.strand=TRUE)
      neg_data<-neg_data[-neg_region_overlap@from] 
    }
  }
  mcols(neg_data)$"name"<-paste0("neg_seq_",seq(1,length(neg_data)))
  # saveRDS(neg_data,paste0(out_loc,"/neg_data.rds"))
  export.bed(neg_data, paste0(out_loc,"/neg_data.bed"),ignore.strand=TRUE)
  # make datasets
  conda_env <- "/home/user/Workdir/software/anaconda/condabin/conda run -n bwamem2 "
  hg38_fa<-"/home/user/exten_data/DSB/DSB_datasets/ref_genome/hg38/bwa-mem2/hg38.fa"
  mcols(pos_data)$"label"<-1
  mcols(neg_data)$"label"<-0
  data_sets<-c(pos_data[,c("name","label")],neg_data[,c("name","label")])%>%as.data.frame()
  set.seed(2)
  if(strategy=='all_split'){
    train_ratio<-0.6;train_idx<-sample(seq_along(data_sets),size = train_ratio*length(data_sets))
    valid_ratio<-0.2;valid_idx<-sample(seq_along(data_sets)[-train_idx],size = valid_ratio*length(data_sets))
    test_idx<-seq_along(data_sets)[-c(train_idx,valid_idx)] 
    data_sets$"data_set"<-NA
    data_sets$"data_set"[train_idx]<-"train"
    data_sets$"data_set"[valid_idx]<-"valid"
    data_sets$"data_set"[test_idx]<-"test"
  }else if(strategy=='chr_split'){
    chr_lv<-levels(data_sets$seqnames)
    data_sets_split<-matrix(data = NA,nrow = nrow(data_sets),ncol = length(chr_lv)-1)
    colnames(data_sets_split)<-paste0('dataset_',seq_len(length(chr_lv)-1))
    test_chr<-names(sort(table(data_sets$seqnames)))[ceiling(median(seq_along(chr_lv)))]
    train_val_chr<-sort(chr_lv[!chr_lv%in%c(test_chr)])
    for(i in seq_len(ncol(data_sets_split))){
      valid_chr<-train_val_chr[i]
      train_chr<-train_val_chr[!train_val_chr%in%valid_chr]
      data_sets_split[,i]<-as.character(plyr::mapvalues(x = data_sets$seqnames,from = c(test_chr,valid_chr,train_chr),to =c("test","valid",rep("train",length(train_chr)))))
    }
    data_sets<-cbind(data_sets,data_sets_split)%>%as.data.frame()
  }
  if (Ind_test){
    data_sets<-data_sets %>% dplyr::select(!matches("^dataset_([2-9]|\\d{2,})$"))
    data_sets$dataset_1<-"test"
  }
  data_sets$"seq_id"<-paste0(data_sets$seqnames,":",data_sets$start-1,"-",data_sets$end,"(",data_sets$strand,")")
  gr2df <- function(gr) {
    df <- as.data.frame(gr)
    colnames(df) <- gsub("\\.", "\\-", names(df))
    df
  }
  
  pos_data_df<-gr2df(pos_data)
  
  data_sets <- data_sets %>%
    dplyr::left_join(
      pos_data_df %>% dplyr::select(rl_region,if (isTRUE(Ind_test)) matches(".*__.*") else matches("^(SRP|ERP)")),
      by = c("seq_id" = "rl_region")        
    )
  data_sets[is.na(data_sets)]<-0
  
  data_sets<-makeGRangesFromDataFrame(data_sets,keep.extra.columns = T,starts.in.df.are.0based = F)
  bed_file<-paste0(out_loc,"/data_sets.bed")
  export.bed(object = data_sets,con = bed_file)
  # 
  data_sets_df<-gr2df(data_sets)
  # 0-based
  data_sets_df$start<-data_sets_df$start-1
  write.table(data_sets_df,paste0(out_loc,"/data_sets_meta.txt"),sep = "\t",col.names = T,row.names = F,quote = F)
  bash_get_fa<-paste(conda_env,"bedtools getfasta -s -fi",hg38_fa,"-bed",bed_file,"-fo",paste0(out_loc,"/data_sets.fa"),sep = " ") 
  system(bash_get_fa,wait =T, timeout=3600) 
  gc()
  return(hist_data_ls)
}

# -y: ignore chr Y;
# -m: min overlap;
# -s: extend to 601 bps; 
# -o: output filename
# -c: chromosome length file

get_clean_dataset<-function(data_meta,cond_name,seq_len_,rloop_features_loc,merging_ratio=0.8,overlap_ratio=0.2,out_loc,Ind_test=F,excluded_region_pos_gr=NULL,excluded_region_neg_gr=NULL){
  seq_len_nu<-as.numeric(str_extract(seq_len_,"\\d+"))
  data_meta_sel<-data_meta[data_meta$peak_lens==seq_len_,]
  target_beds_df<-data_meta_sel[,c("model_id","all_candidate_peaks")]
  save_loc<-paste0(rloop_features_loc,cond_name,"/","merging_ratio_",merging_ratio,"/",seq_len_)
  if(!dir.exists(save_loc)){dir.create(save_loc,recursive = T)}
  write.table(x = target_beds_df,file = paste0(save_loc,"/rl_region_tgt_beds_file.txt"),sep = "\t",quote = F,col.names = F,row.names = F)
  #
  prefix<-paste0(save_loc,"/rl_region_multi_tgts")
  conda<-"/home/user/Workdir/software/mamba/bin/conda"
  python2_env<-"/home/user/Workdir/software/miniforge/miniforge/envs/python2"
  pre_processing_code<-"/media/user/hard_disk3/DeepRloop_proj/Preprocessing/scripts/mktrain_data/preprocess_features.py"
  hg38_size<-"/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/ref_genome/hg38/hg38.chrom.sizes"
  code<-paste(conda," run -p ",python2_env,pre_processing_code," -y -m ",ceiling(seq_len_nu*merging_ratio), "-s ",seq_len_nu," -o ",prefix, "-c ", hg38_size,paste0(save_loc,"/rl_region_tgt_beds_file.txt"),collapse = " ")
  system(code)
  #
  rl_region_multi_tgts_act<-read.table(paste0(save_loc,"/rl_region_multi_tgts_act.txt"),header = T,sep = "\t",check.names = F)
  colnames(rl_region_multi_tgts_act)[1]<-"rl_region"
  tmp <- rl_region_multi_tgts_act %>%
    tidyr::extract(rl_region,
                   into = c("chr", "start", "end", "strand"),
                   regex = "(chr[^:]+):(\\d+)-(\\d+)\\(([+-])\\)")
  rl_region_multi_tgts_act<-cbind(rl_region_multi_tgts_act$rl_region,tmp)
  colnames(rl_region_multi_tgts_act)[1]<-"rl_region"
  #
  rl_region_multi_tgts_gr<-makeGRangesFromDataFrame(rl_region_multi_tgts_act,keep.extra.columns = TRUE,
                                                    ignore.strand = FALSE,
                                                    starts.in.df.are.0based = TRUE)
  rl_region_multi_tgts_gr$"name"<-paste0("pos_seq_",seq_along(rl_region_multi_tgts_gr))
  out_loc<-paste0(out_loc,cond_name,"/")
  if(!dir.exists(out_loc)){dir.create(out_loc,recursive = T)}
  out_loc<-paste0(out_loc,"merging_ratio_",merging_ratio,"/",seq_len_,"/")
  if(!dir.exists(out_loc)){dir.create(out_loc,recursive = T)}
  genome_gc_bins<-readRDS(paste0("/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/ref_genome/hg38/gc_bins_",seq_len_,".rds"))
  all_rl_regions<-paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/Rloop_regions_gr/rl_regions_",seq_len_,".rds")
  gc_content<-get_datasets(pos_data_loc = rl_region_multi_tgts_gr,out_loc = out_loc,genome_gc_bins = genome_gc_bins,all_rl_regions = all_rl_regions,overlap_ratio = overlap_ratio,strategy = "chr_split",Ind_test=Ind_test,excluded_region_pos_gr=excluded_region_pos_gr,excluded_region_neg_gr=excluded_region_neg_gr)
  #
  saveRDS(gc_content,paste0(out_loc,"gc_content.rds"))
  return(gc_content)
}


# Referenced by external code (mk_ind_testing_data_v3.R); uncomment below for standalone analysis
# 
# data_meta<-"/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/all_peaks_merging_meta.txt"
# data_meta_df<-read.table(data_meta,sep = "\t",header = T,check.names = F)%>%as.data.frame()
# rloop_features_loc<-"/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/rloop_features/"



# 
# # condition1
# condition<-"condition1"
# sel_seq_modes<-c("DRIPc","DRIPc-HBD","R-ChIP","RDIP","RLCnT-HBD","RR-ChIP","sDRIP","ssDRIP")
# data_meta_sel<-subset(data_meta_df,peak=="narrow"&strand_spe=="TRUE"&seq_mode%in%sel_seq_modes&(!cell_line%in%c("JURKAT","HT1080")))
# 
# # condition2
# condition<-"condition2"
# sel_seq_modes_2<-c("DRIP")
# data_meta_sel<-subset(data_meta_df,peak=="narrow"&seq_mode%in%sel_seq_modes_2&(!cell_line%in%c("JURKAT","HT1080"))&(!peak_lens%in%c("823bps","639bps")))

# ###
# widths<-c("151bps","301bps","601bps","1201bps","2401bps","4801bps")
# all_hist_ls<-list()
# 
# for(merging_ratio in c(0.2,0.4,0.6,0.8)){
#   print(paste0("merging_ratio: ",merging_ratio))
#   for(peak_width in widths){
#     dataset_dir<-paste0("/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/",condition,"/","merging_ratio_",merging_ratio,"/",peak_width,"/")
#     print(peak_width)
#     all_hist_ls[[peak_width]]<-get_clean_dataset(data_meta = data_meta_sel,cond_name = condition,seq_len_ = peak_width,rloop_features_loc = rloop_features_loc,merging_ratio = merging_ratio,overlap_ratio=0.2,out_loc="/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/")
#     saveRDS(all_hist_ls,paste0(dataset_dir,"/gc_content.rds"))
#     #batch_info
#     data_set_header<-as.character(read.table(paste0(dataset_dir,"/data_sets_meta.txt"),nrows = 1,check.names = F))
#     model_ids<-data_set_header[grepl("ERP|SRP",data_set_header)]
#     model_batch<-cbind(model_ids,str_extract(model_ids,"(ERP|SRP)\\d+"))%>%as.data.frame()
#     colnames(model_batch)<-c("model_id","batch")
#     batch_matrix <- model.matrix(~ batch - 1, data = model_batch)
#     rownames(batch_matrix) <- model_batch$model_id
#     colnames(batch_matrix) <- gsub("batch", "", colnames(batch_matrix))%>%unique()
#     write.table(batch_matrix,paste0(dataset_dir,"/batch_info.txt"),sep = "\t",quote = F,col.names = T,row.names = T)
#   }
#   }
# #





# condition3
# data_meta<-"/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/all_peaks_merging_meta.txt"
# data_meta_df<-read.table(data_meta,sep = "\t",header = T,check.names = F)%>%as.data.frame()
# rloop_features_loc<-"/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/rloop_features/"
# condition<-"condition3"
# sel_seq_modes_2<-c("DRIP")
# data_meta_sel<-subset(data_meta_df,peak_type=="narrow_strict_all"&seq_mode%in%sel_seq_modes_2&(!cell_line%in%c("JURKAT","HT1080"))&(peak_lens=="639bps"))
# #
# merging_ratio<-0.8
# peak_width<-"639bps"
# dataset_dir<-paste0("/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/",condition,"/","merging_ratio_",merging_ratio,"/",peak_width,"/")
# gc_content<-get_clean_dataset(data_meta = data_meta_sel,cond_name = condition,seq_len_ = peak_width,rloop_features_loc = rloop_features_loc,merging_ratio = merging_ratio,overlap_ratio=0.2,out_loc="/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/")
# 
# #batch_info
# data_set_header<-as.character(read.table(paste0(dataset_dir,"/data_sets_meta.txt"),nrows = 1,check.names = F))
# model_ids<-data_set_header[grepl("ERP|SRP",data_set_header)]
# model_batch<-cbind(model_ids,str_extract(model_ids,"(ERP|SRP)\\d+"))%>%as.data.frame()
# colnames(model_batch)<-c("model_id","batch")
# batch_matrix <- model.matrix(~ batch - 1, data = model_batch)
# rownames(batch_matrix) <- model_batch$model_id
# colnames(batch_matrix) <- gsub("batch", "", colnames(batch_matrix))%>%unique()
# write.table(batch_matrix,paste0(dataset_dir,"/batch_info.txt"),sep = "\t",quote = F,col.names = T,row.names = T)




# # Analyze the data
# data_meta<-"/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/all_peaks_merging_meta.txt"
# data_meta_df<-read.table(data_meta,sep = "\t",header = T)
# 
# # condition1
# sel_seq_modes_1<-c("DRIPc","DRIPc-HBD","DRNA","R-ChIP","RDIP","RLCnT-HBD","RR-ChIP","sDRIP","ssDRIP")
# condition_1<-subset(data_meta_df,peak=="narrow"&strand_spe=="TRUE"&seq_mode%in%sel_seq_modes_1&(!cell_line%in%c("JURKAT","HT1080"))&peak_lens=="1201bps")
# condition_1_meta<-condition_1[,c("seq_mode","peak_lens","group_name","peak","input","cell_line","study")]
# write.table(condition_1_meta,"/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/final_data_meta/DeepRloop_strand_data_meta.tsv",sep = "\t",row.names = F,col.names = T,quote = F)
# # condition3
# sel_seq_modes_3<-c("DRIP")
# condition_3<-subset(data_meta_df,peak_type=="narrow_strict_all"&seq_mode%in%sel_seq_modes_3&(!cell_line%in%c("JURKAT","HT1080"))&peak_lens=="639bps")
# condition_3_meta<-condition_3[,c("seq_mode","peak_lens","group_name","peak","input","cell_line","study")]
# write.table(condition_3_meta,"/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/final_data_meta/DeepRloop_DRIP_data_meta.tsv",sep = "\t",row.names = F,col.names = T,quote = F)