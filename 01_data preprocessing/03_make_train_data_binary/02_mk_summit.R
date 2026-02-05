# peak merging
library("data.table")
library("dplyr")
get_summit<-function(raw_peak_loc,sample_,peak_type,mode_,IndTest=F){
  if(peak_type=="broad_all"){
    suffix<-"_hg38_broad__summits.bed"
    broadpeak_loc<-paste0(raw_peak_loc,mode_,"/peaks/",sample_,"_hg38.broadPeak")
  }else if(peak_type=="broad_plus"){
    suffix<-"_hg38_broad_plus__summits.bed"
    broadpeak_loc<-paste0(raw_peak_loc,mode_,"/peaks/",sample_,"_hg38_plus.broadPeak")
  }else if(peak_type=="broad_minus"){
    suffix<-"_hg38_broad_minus__summits.bed"
    broadpeak_loc<-paste0(raw_peak_loc,mode_,"/peaks/",sample_,"_hg38_minus.broadPeak")
  }
  peak_summit_file<-paste0(raw_peak_loc,mode_,"/peaks/",sample_,suffix)
  if(IndTest){
    peak_summit_file<-gsub(pattern = paste0(mode_,"/peaks"),replacement = "",peak_summit_file)
    broadpeak_loc<-gsub(pattern = paste0(mode_,"/peaks"),replacement = "",broadpeak_loc)
  }
  #
  broadpeak<-read.table(broadpeak_loc,sep = "\t")%>%as.data.frame()
  colnames(broadpeak)<-c("chrom","chromStart","chromEnd","name","score","strand","signalValue","pValue","qValue")
  broad_peak_summit<-dplyr::select(broadpeak,c("chrom","chromStart","chromEnd","name","qValue"))
  broad_peak_summit$chromStart<-(broad_peak_summit$chromStart+broad_peak_summit$chromEnd)%/%2
  broad_peak_summit$chromEnd<-broad_peak_summit$chromStart+1
  print(paste0("generating ",peak_summit_file,"!"))
  write.table(broad_peak_summit,file = peak_summit_file,col.names = F,row.names = F,quote = F,sep = "\t")
  return(peak_summit_file)
}
prepare_summit<-function(sample_meta,merging_loc,raw_peak_loc,IndTest=F){
  for(mode_ in unique(sample_meta$mode)){
    print(mode_)
    mode_set <- sample_meta[sample_meta$mode==mode_,]
    if(all(mode_set$strand_specific)){
      peak_types<-c("narrow_all","narrow_plus","narrow_minus","broad_all","broad_plus","broad_minus") 
    }else{
      peak_types<-c("narrow_all","broad_all") 
    }
    Sample<-mode_set$rlsample
    Group<-mode_set$sample_group
    sig_summit<-TRUE
    sample_meta_for_merging<-data.frame(Sample,Group,sig_summit)
    save_loc<-paste0(merging_loc,mode_)
    if(!dir.exists(save_loc)){dir.create(save_loc,recursive = T)}
    write.table(sample_meta_for_merging,file = paste0(save_loc,"/",mode_,"_sample_meta.txt"),sep = "\t",row.names = F,col.names = T,quote = F)
    
    for(sample_ in sample_meta_for_merging$Sample){
      # move or generate summit_file
      for(peak_type in peak_types){
        summit_loc<-paste0(save_loc,"/peak_summit_dir/",peak_type)
        if(!dir.exists(summit_loc)){dir.create(summit_loc,recursive = T)}
        if(peak_type=="narrow_all"){
          peak_summit<-paste0(raw_peak_loc,mode_,"/peaks/",sample_,"_hg38_narrow__summits.bed")
        }else if(peak_type=="narrow_plus"){
          peak_summit<-paste0(raw_peak_loc,mode_,"/peaks/",sample_,"_hg38_narrow_plus__summits.bed")
        }else if(peak_type=="narrow_minus"){
          peak_summit<-paste0(raw_peak_loc,mode_,"/peaks/",sample_,"_hg38_narrow_minus__summits.bed") 
        }else if(peak_type%in%c("broad_all","broad_plus","broad_minus")){
          peak_summit<-get_summit(raw_peak_loc = raw_peak_loc,sample_ = sample_,peak_type = peak_type,mode_ = mode_,IndTest = IndTest)
        }
        if(IndTest){
          peak_summit<-gsub(pattern = paste0(mode_,"/peaks"),replacement = "",peak_summit)
        }
        file.copy(from = peak_summit,to = paste0(summit_loc,"/",sample_,"_summits.bed"),overwrite = TRUE)
      }
    }
  }
}



# Referenced by external code (mk_ind_testing_data_v3.R); uncomment below for standalone analysis
# 
# # Training data
# merging_loc<-"/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/each_mode/"
# sample_meta<-read.csv("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/final_sample_meta.csv")
# raw_peak_loc<-"/media/user/hard_disk3/DeepRloop_proj/Preprocessing/DeepRloop_rawpeak/rlpipes_out/"

# Due to issues with input file SRX8961675, delete files SRX8961671 and SRX8961673  which use file SRX8961675
# sample_meta<-sample_meta[!sample_meta$rlsample%in%c("SRX8961671","SRX8961673"),]
# # write.csv(x = sample_meta,"/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/final_sample_meta_fil.csv",quote = F,row.names = F)
# prepare_summit(sample_meta = sample_meta,merging_loc=merging_loc)







# # Limit peak length for DRIP-seq data
# library(GenomicRanges)
# library("stringr")
# load("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/DeepRloop_rawpeak/region_gr_ls.RData")
# region_gr<-unlist(region_gr_ls)
# names(region_gr)<-region_gr$peak_name
# peak_summit_dir<-"/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/each_mode/DRIP/peak_summit_dir/"
# peak_summits<-list.files(peak_summit_dir,full.names = T,recursive = T)
# all_rl_samples<-unique(str_extract(peak_summits,pattern = "(SRX|ERX)\\d+"))
# region_gr_DRIP<- region_gr[region_gr$rlsample%in%all_rl_samples]
# region_gr_DRIP_narrow<-region_gr_DRIP[region_gr_DRIP$peak_type=="narrow",]
# region_gr_DRIP_broad<-region_gr_DRIP[region_gr_DRIP$peak_type=="broad",]
# 
# # find outliers
# 
# mad_outliers <- function(x, k = 3) {
#   med <- median(x, na.rm = TRUE)
#   mad_val <- mad(x, constant = 1, na.rm = TRUE)  # MAD
#   cutoff <- k * 1.4826 * mad_val                 # 1.4826
# 
#   lower <- med - cutoff
#   upper <- med + cutoff
# 
#   list(
#     lower = lower,
#     upper = upper,
#     outliers = x[x < lower | x > upper]
#   )
# }
# 
# #
# rawpeak_len_narrow<-width(x = region_gr_DRIP_narrow)
# res_narrow <- mad_outliers(rawpeak_len_narrow, k = 2)
# low_thr_narrow<-ceiling(max(res_narrow$lower, 100)) # 100
# high_thr_narrow<-ceiling(res_narrow$upper) # 639
# #
# rawpeak_len_broad<-width(x = region_gr_DRIP_broad)
# res_broad <- mad_outliers(rawpeak_len_broad, k = 2)
# low_thr_broad<-ceiling(max(res_broad$lower, 100)) # 100
# high_thr_broad<-ceiling(res_broad$upper) # 823
# 
# 
# raw_peak_loc<-"/media/user/hard_disk3/DeepRloop_proj/Preprocessing/DeepRloop_rawpeak/rlpipes_out/DRIP/peaks/"
# strict_summit_loc<-"/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/each_mode/DRIP/peak_summit_dir/"
# 
# peak_summits_ls<-list()
# lapply(X = peak_summits,FUN = function(x){
#   tmp<-unlist(strsplit(x,"\\/"))
#   peak_type<-tmp[grepl(pattern = "broad|narrow",x = tmp)]
#   rlsample<-as.character(na.omit(str_extract(string = tmp,pattern = "(SRX|ERX)\\d+")))
#   print(rlsample)
#   if(peak_type=="broad_all"){
#     raw_peak_file<-file.path(raw_peak_loc,paste0(rlsample,"_hg38.broadPeak"))
#     header<-c("chrom","chromStart","chromEnd","name","score","strand","signalValue","pValue","qValue")
#     high_thr<-high_thr_broad
#     low_thr<-low_thr_broad
#   }else{
#     raw_peak_file<-file.path(raw_peak_loc,paste0(rlsample,"_hg38.narrowPeak"))
#     header<-c("chrom","chromStart","chromEnd","name","score","strand","signalValue","pValue","qValue","summit")
#     high_thr<-high_thr_narrow
#     low_thr<-low_thr_narrow
#   }
#   raw_peak<-read.table(file = raw_peak_file,sep = "\t",check.names = F,header = F)
#   
#   colnames(raw_peak)<-header
#   peak_summit<-read.table(x,sep = "\t",check.names = F,header = F)
#   colnames(peak_summit)<-c("chrom","chromStart","chromEnd","name","qValue")
#   raw_peak_gr<-makeGRangesFromDataFrame(raw_peak,keep.extra.columns = T,starts.in.df.are.0based = T)
#   
#   keep_idx<-  which(width(raw_peak_gr)<=high_thr&width(raw_peak_gr)>=low_thr)
#   raw_peak_gr_fil<-raw_peak_gr[keep_idx]
#   keep_items<-raw_peak_gr_fil$name
#   peak_summit_fil<-peak_summit[match(keep_items,peak_summit$name),]
#   #
#   outdir<-file.path(strict_summit_loc,paste0(peak_type,"_strict"))
#   dir.create(outdir,recursive = T)
#   write.table(x = peak_summit_fil,file = file.path(outdir,paste0(rlsample,"_summits.bed")),sep = "\t",quote = F,row.names = F,col.names = F)
# })
# 