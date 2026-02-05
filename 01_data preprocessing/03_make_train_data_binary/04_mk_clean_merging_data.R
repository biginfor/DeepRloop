library("stringr")

get_clean_merging_data<-function(merged_peaks_loc,seqlen=c(151,301,601,1201,2401,4801)){
  #
  strand_all_ls<-list()
  pair_broad<-c("broad_plus","broad_minus")
  pair_narrow<-c("narrow_plus","narrow_minus")
  #
  for(peak_type in c("broad_strand_all","narrow_strand_all")){
    if(peak_type == "broad_strand_all"){
      pairs <- pair_broad
    }else{
      pairs <- pair_narrow
    }
    for (pair in pairs) {
      for(seqlen in seqlen){
        print(paste0("Processing seq_len of ",seqlen))
        tgt_dir<-paste0(merged_peaks_loc,pair,"/merged_peaks_",seqlen,"bps")
        all_groups<-list.dirs(tgt_dir,full.names = F)[-1]
        for(group in all_groups){
          bed_file<-paste0(tgt_dir,"/",group,"/",group,".fwp.filter.non_overlapping.bed")
          tmp<-read.table(bed_file,sep = "\t")
          colnames(tmp)<-c("chrom","chromStart","chromEnd","name","score","strand")
          tmp$strand <- ifelse(pair %in% c("broad_plus","narrow_plus"), "+", "-")
          strand_all_ls[[pair]][[paste0(seqlen,"bps")]][[group]]<-tmp
        }
      }
    }
    merge_branch <- lapply(strand_all_ls[[1]], function(x){
      tmp <- vector("list", length(x))
      names(tmp) <- names(x)
      tmp
    }
    )
    for (i in seq_along(strand_all_ls[[1]])) {            # peak widths
      for (j in seq_along(strand_all_ls[[1]][[i]])) {     # group
        if(peak_type=="broad_strand_all"){
          df_plus  <- strand_all_ls[["broad_plus"]][[i]][[j]]
          df_minus <- strand_all_ls[["broad_minus"]][[i]][[j]]
        }else{
          df_plus  <- strand_all_ls[["narrow_plus"]][[i]][[j]]
          df_minus <- strand_all_ls[["narrow_minus"]][[i]][[j]]
        }
        
        merge_branch[[i]][[j]] <- rbind(df_plus, df_minus)
      }
    }
    strand_all_ls[[peak_type]]<-merge_branch
  }
  strand_all_ls<-strand_all_ls[c("broad_strand_all","narrow_strand_all")]
  
  
  for(peak_type_ in names(strand_all_ls)){
    tmp_rank1<-strand_all_ls[[peak_type_]]
    for(seq_len_ in names(tmp_rank1)){
      tmp_rank2<-tmp_rank1[[seq_len_]]
      lapply(names(tmp_rank2),FUN = function(x){
        tmp_rank3<-tmp_rank2[[x]]
        save_loc<-paste0(merged_peaks_loc,peak_type_,"/merged_peaks_",seq_len_,"/",x,"/")
        dir.create(save_loc,recursive = T,showWarnings = F)
        write.table(x = tmp_rank3,file = paste0(save_loc,x,".fwp.filter.non_overlapping.bed"),quote = F,sep = "\t",row.names = F,col.names = F)
      })
    }
    
  }
}




# Referenced by external code (mk_ind_testing_data_v3.R); uncomment below for standalone analysis

# strand_spe_seq_modes=c("DRIPc-HBD", "DRIPc", "qDRIP", "RDIP", "RLCnT-HBD", "RLCnT-S96", "RR-ChIP", "sDRIP", "ssDRIP", "R-ChIP")
# for(seq_mode in strand_spe_seq_modes){
#   print(seq_mode)
#   merged_peaks_loc<-paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/each_mode/",seq_mode,"/merged_peaks/")
#   get_clean_merging_data(merged_peaks_loc)
# 
# }
# 
# library('stringr')
# all_peaks_loc<-list.dirs("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/each_mode/",recursive = T)
# all_peaks_loc<-all_peaks_loc[grepl(pattern = "merged_peaks\\/.*_all$",all_peaks_loc)]
# all_peaks_meta<-matrix(NA,ncol = 5,dimnames = list(NULL,c("all_candidate_peaks","seq_mode","peak_type","peak_lens","group_name")))
# for(loc in all_peaks_loc){
#   for(seq_len_ in c(151,301,601,1201,2401,4801,639,823)){
#     #
#     is_strict  <- grepl("broad_strict_all|narrow_strict_all", loc)
#     is_special <- seq_len_ %in% c(639, 823)
#     if (is_strict != is_special) next
#     #
#     tgt_dir<-paste0(loc,"/merged_peaks_",seq_len_,"bps")
#     all_peaks_loc_rank2<-list.dirs(tgt_dir)[-1]
#     all_candidate_peaks<-dir(all_peaks_loc_rank2,full.names = T,pattern = ".bed$")
#     base_name_ls<-lapply(strsplit(all_candidate_peaks,split = "\\/"),function(x){x})
#     seq_mode<-unlist(lapply(base_name_ls,FUN = function(x){x[10]}))
#     peak_type<-unlist(lapply(base_name_ls,FUN = function(x){x[12]}))
#     peak_lens<-unlist(lapply(base_name_ls,FUN = function(x){x[13]}))
#     peak_lens<-str_replace(string = peak_lens,pattern = "merged_peaks_",replacement = "")
#     group_name<-unlist(lapply(base_name_ls,FUN = function(x){x[14]}))
#     bed_meta<-data.frame(all_candidate_peaks,seq_mode,peak_type,peak_lens,group_name)
#     all_peaks_meta<-rbind(all_peaks_meta,bed_meta)
#   }
# }
# all_peaks_meta<-all_peaks_meta[-1,]
# all_peaks_meta$"strand_spe"<-FALSE
# all_peaks_meta$"strand_spe"[grepl("strand",all_peaks_meta$peak_type)]<-TRUE
# all_peaks_meta$"peak"<-str_extract(all_peaks_meta$peak_type,pattern = "broad|narrow")
# all_peaks_meta$"input"<-TRUE
# all_peaks_meta$"input"[grepl("NA",all_peaks_meta$group_name)]<-FALSE
# all_peaks_meta$"cell_line"<-unlist(lapply(strsplit(all_peaks_meta$group_name,split = "__"),function(x){x[4]}))
# all_peaks_meta$"study"<-str_extract(all_peaks_meta$group_name,pattern = "(ERP|SRP)\\d+")
# all_peaks_meta$"model_id"<-paste(all_peaks_meta$group_name,all_peaks_meta$peak_type,all_peaks_meta$peak_lens,sep = "__")
# 
# write.table(all_peaks_meta,file = "/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/all_peaks_merging_meta.txt",sep="\t",quote = F,row.names = F,col.names = T)
