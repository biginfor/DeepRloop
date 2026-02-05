library("stringr")
#
PWM_files<-dir("/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/CISBP/pwms_all_motifs",full.names = T)
#the most matched TF
CISBP_meta<-read.table("/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/CISBP/TF_Information.txt",sep = "\t",check.names = F,comment.char = "",header = T)
id_vec<-c()
for(PWMs in PWM_files){
  id<- regmatches(PWMs, regexpr("M.*?(?=\\.txt)", PWMs, perl = TRUE))
  id_vec<<-c(id,id_vec)
}

PWM_files_df<-data.frame(PWM_files)
PWM_files_df$Motif_ID<-regmatches(PWM_files_df$PWM_files, regexpr("M\\d+.*?(?=\\.txt)", PWM_files_df$PWM_files, perl = TRUE))
res<-c()
for(i in PWM_files_df$PWM_files){
  nums<-system(command = paste0("tail -1  ", i, "| awk {'print $1'}"),intern = T)
  res<-c(res,nums)
}
PWM_files_df$motif_len<-res
PWM_files_df<-PWM_files_df[grep("\\d+",PWM_files_df$motif_len),]
PWM_files_df$motif_len<-as.numeric(PWM_files_df$motif_len)
#
CISBP_meta_fil<-CISBP_meta[(CISBP_meta$Motif_ID)%in%(PWM_files_df$Motif_ID),]
#
library("plyr")
CISBP_meta_fil$File_loc<-mapvalues(x = CISBP_meta_fil$Motif_ID,from = PWM_files_df$Motif_ID,to = PWM_files_df$PWM_files,warn_missing = F)
CISBP_meta_fil$motif_len<-mapvalues(x = CISBP_meta_fil$Motif_ID,from = PWM_files_df$Motif_ID,to = PWM_files_df$motif_len,warn_missing = F)
CISBP_meta_fil$motif_len<-as.numeric(CISBP_meta_fil$motif_len)
#write.table(CISBP_meta_fil,"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/CISBP/CISBP_meta_fil.txt",sep = "\t",quote = F,col.names = T,row.names = F)


#Then filter PWMs,goto /media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/scripts/db_construct_02_filterPWMs.R
CISBP_meta_fil_for_meme<-read.table("/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/CISBP/CISBP_meta_fil_for_meme.txt",header = T,comment.char = "",sep = "\t")

get_meme_from_CISBP<-function(meta_info,file_prefix){
apply(X = meta_info,MARGIN = 1,FUN = function(x){
  tmp_file<-read.table(x[29],header = T,sep = "\t")
  tmp_len<-as.numeric(x[30])
  tmp_id<-x[4]
  tmp_name<-x[7]
  L1<-paste("MOTIF",  tmp_id, tmp_name)
  L2<-paste0("letter-probability matrix: alength= 4 w= ",tmp_len," nsites= 1 E= 0")
  L3<-c()
  for(i in 1:nrow(tmp_file)){
    options(digits = 6)
    L3_1<-paste0("  ",paste0(sprintf("%0.6f",tmp_file[i,2:5]),collapse = "    "),collapse = "")
    L3<-c(L3, L3_1)
    L3
  }
  L4<-paste("URL",x[29],sep = " ")
  ###
  file_path <- paste0("/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/merging_memes/",file_prefix,"_withoutheader.meme")#Human_lastest
  file_conn <- file(file_path,"a")
  lines<-c(L1,L2,L3,L4)
  for( j in 1:2){
    writeLines(lines[j],file_conn)
    if(j == 1 )
      writeLines("",file_conn)
  }
  for( k in 3:(3+tmp_len-1)){
    writeLines(lines[k],file_conn)
  }
  writeLines("",file_conn)#
  writeLines(lines[length(lines)],file_conn)
  writeLines("",file_conn)
  close(file_conn)
})
file_path <- paste0("/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/merging_memes/",file_prefix,"_withoutheader.meme")#Human_lastest
header <- "/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/merging_memes/header_for_tf_chip.txt"
setwd("/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/merging_memes/")
system(command = paste("cat ",header," ", file_path," > ","./",file_prefix,"_withheader.meme",sep=""))
}
get_meme_from_CISBP(meta_info = CISBP_meta_fil_for_meme,file_prefix = "remained_CISBP_TFs")
