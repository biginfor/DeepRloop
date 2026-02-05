library("stringr")
#
motif_memes_loc_condition1<-"/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/condition1/motif_annotation/motifs/filters_meme.txt"
motif_memes_loc_condition3<-"/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/condition3/motif_annotation/motifs/filters_meme.txt"
motif_memes_contidion1<-readLines(motif_memes_loc_condition1)
motif_memes_contidion3<-readLines(motif_memes_loc_condition3)

# base freq of bg 
meme_header_contidion1<-motif_memes_contidion1[1:7]
meme_header_contidion3<-motif_memes_contidion3[1:7]
con1_letter_freq<-as.numeric(unlist(strsplit(meme_header_contidion1[length(meme_header_contidion1)-1],split = " "))[c(2,4,6,8)])
con2_letter_freq<-as.numeric(unlist(strsplit(meme_header_contidion3[length(meme_header_contidion3)-1],split = " "))[c(2,4,6,8)])
mean_letter_freq<-sprintf("%.4f", round((con1_letter_freq+con2_letter_freq)/2,4))
meme_header<-meme_header_contidion1
meme_header[6]<-paste(c("A","C","G","T"),mean_letter_freq,collapse = " ")

# merging
motif_memes_contidion1<-str_replace(string =motif_memes_contidion1,pattern = "MOTIF filter",replacement = "MOTIF condition_1_filter")
motif_memes_contidion3<-str_replace(string =motif_memes_contidion3,pattern = "MOTIF filter",replacement = "MOTIF condition_3_filter")
motif_memes<-c(meme_header,motif_memes_contidion1[8:length(motif_memes_contidion1)],motif_memes_contidion3[8:length(motif_memes_contidion3)])

#  
filter_names<-na.omit(str_extract(pattern = "condition_\\d+_filter\\d+",motif_memes))
MOTIF_start_idx<-which(grepl(pattern = "^MOTIF",motif_memes))
spand_width<-as.numeric(str_extract(string = na.omit(str_extract(pattern = "w= \\d+",string =motif_memes)),pattern = "\\d+"))+2
MOTIF_end_idx<-MOTIF_start_idx+spand_width


#
meme_out_loc<-"/media/user/hard_disk3/DeepRloop_proj/down_ana/motif_clustering/motif_memes/merged_memes/"
dir.create(meme_out_loc,recursive = T)
filter_meme_meta<-as.data.frame(matrix(data = NA,nrow = length(MOTIF_start_idx),ncol = 3,dimnames = list(NULL,NULL)))
for(i in 1:length(MOTIF_start_idx)){ 
  print(i)
  start_idx<-MOTIF_start_idx[i]
  end_idx<-MOTIF_end_idx[i]
  motif_meme<-c(meme_header,motif_memes[start_idx:end_idx])
  filter_name<-filter_names[i]
  out_file<-paste0(meme_out_loc,filter_name,".meme")
  writeLines(motif_meme,out_file)
  filter_meme_meta[i,1:3]<-c(paste0("/data/in/",filter_name,'.meme'),filter_name,'meme')
}

write.table(filter_meme_meta,paste0(meme_out_loc,"merged_memes.tab"),sep = "\t",col.names = F,row.names = F,quote = F)
