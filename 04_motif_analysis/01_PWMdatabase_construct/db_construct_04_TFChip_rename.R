library("stringr")
library("plyr")
library(dplyr)
peaks_loc<-"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/ENCODE_proj/RLBPs_download/encode_rlbp_peaks/"
TF_chip_meta<-read.table("/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/ENCODE_proj/RLBPs_download/rlbp_chip_seq_after_fil_metadata.tsv",sep = "\t",header = T,quote = "")
peaks<-dir(peaks_loc)
peaks_df<-as.data.frame(cbind(str_replace(peaks,pattern = ".narrowPeak",replacement = ""),peaks))
colnames(peaks_df)<-c("File.accession","file")
peaks_df$"TF"<-mapvalues(x = peaks_df$File.accession,from = TF_chip_meta$File.accession,to = TF_chip_meta$Experiment.target)
peaks_df$TF<-str_replace( peaks_df$TF,pattern= "-human",replacement = "")
#
peaks_df <- peaks_df %>% group_by(TF) %>% dplyr::mutate(rep=row_number())
#
for_jaspar_loc<-"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/ENCODE_proj/RLBPs_download/encode_rlbp_peaks_renamed/"
for( i in peaks_df$File.accession){
  TF_name<-peaks_df[peaks_df$File.accession==i,"TF"]
  orign_file_name<-paste0(peaks_loc,i,".narrowPeak")
  new_file_name<-paste0(for_jaspar_loc,"Encode-hg38_",TF_name,"_",peaks_df[peaks_df$File.accession==i ,"rep"],".narrowPeak")
  if(!file.exists(paste0(for_jaspar_loc,new_file_name))){
    file.copy(orign_file_name,to = new_file_name)
  }
}

############ filter
old_dir  <- "/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/ENCODE_proj/RLBPs_download/encode_rlbp_peaks_renamed/"   # origin dir
new_dir  <- "/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/ENCODE_proj/RLBPs_download/encode_rlbp_peaks_filtered/"         # out
all_problematic_regions    <- "/home/user/exten_data/DSB/DSB_datasets/black_list/all_problematic_regions.bed"  # exclusion
system(sprintf("mkdir -p %s", new_dir))
system(sprintf(
  "cd %s && for f in *.narrowPeak; do
      echo \"Processing $f...\"
     /home/user/Workdir/software/anaconda/envs/basset/bin/bedtools intersect -v -a \"$f\" -b %s |
     awk '$1~/^chr([1-9]|1[0-9]|2[0-2]|X)$/' > %s/\"$f\" &
   done; wait",
  old_dir, all_problematic_regions, new_dir
))

message("Done! The results are displayed in ", new_dir)



#####
library(stringr)
peaks_loc<-"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/ENCODE_proj/RLBPs_download/encode_rlbp_peaks_filtered/"
re_ordered_peak_loc<-"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/ENCODE_proj/jaspar_pipeline_files/encode_rlbp_peaks_reordered/"
for(file_ in list.files(peaks_loc,full.names = T,recursive = T)){
  TF_name<-str_extract(file_, "(?<=Encode-hg38_).*?(?=_\\d+\\.narrowPeak)")
  print(TF_name)
  new_loc<-paste0(re_ordered_peak_loc,TF_name,"/")
  if(!dir.exists(new_loc)){dir.create(new_loc)}
  file.copy(file_,new_loc,)
}
