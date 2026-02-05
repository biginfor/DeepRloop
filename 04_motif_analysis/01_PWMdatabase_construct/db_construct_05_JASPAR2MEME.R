library("dplyr")
library("stringr")
#
output_dir<-"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/ENCODE_proj/jaspar_pipeline_files/jaspar_pipelines_out/"
jaspar_res<-read.table(paste0(output_dir,"/curation_tables/Encode_human_Vertebrates_curation_table_corrected.tsv"),sep = "\t",header = T)
# 
jaspar_res_fil<-jaspar_res[jaspar_res$Cent_val<=0.05,]
jaspar_res_fil_best <-jaspar_res_fil%>% 
              group_by(Dataset_TF_NAME) %>% 
              slice_min(Cent_val, n = 1, with_ties = TRUE) %>%   
              ungroup()
jaspar_res_fil_best <- jaspar_res_fil %>% 
  group_by(Dataset_TF_NAME) %>% 
  slice_min(Cent_val, n = 1, with_ties = TRUE) %>%   
  mutate(ID = paste0(paste0(Dataset_TF_NAME,"_",str_extract(pattern = "DatasetID_\\d+",curation_id)), "-", row_number())) %>% 
  ungroup()

#
cleaned_rlbp_pwms<-file(paste0(output_dir,"/cleaned_pwms/cleaned_rlbp_pwms.jaspar"),'a')
pwms_ls<-list()
for(curation_id in jaspar_res_fil_best$curation_id){
  ID<-as.character(jaspar_res_fil_best[jaspar_res_fil_best$curation_id==curation_id,"ID"])
  print(curation_id)
  pwm<-as.character(jaspar_res_fil_best[jaspar_res_fil_best$curation_id==curation_id,"PWM"])
  pwm<-readLines(pwm)
  pwm[1]<-gsub(pattern = curation_id,ID,pwm[1])
  writeLines(pwm,cleaned_rlbp_pwms)
}
close(cleaned_rlbp_pwms)


#
inputjaspar=paste0(output_dir,"/cleaned_pwms/cleaned_rlbp_pwms.jaspar")
outputmeme<-"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/Meme_files/denovo_RLBPs_best_motif.meme"
bg_file="/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/bkgd.txt"
conda<-"/home/user/Workdir/software/mamba/bin/conda"
code1<-paste(conda," run -n MEME  jaspar2meme -bundle -bg ", bg_file, inputjaspar, " > ", outputmeme,sep = " ")
system(code1)
code2<-paste("tail -n +10 ",outputmeme," > /media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/Meme_files/denovo_RLBPs_best_motif_no_header.meme",sep = " ")
system(code2)
