library("stringr")
#
get_uniq_id<-function(filename){
  file_con <- file(filename,'r')
  tmp<-readLines(file_con)
  gene_IDs<- unlist(lapply(strsplit(tmp[grep("MOTIF",tmp)]," "),function(x){
    ID<-x[length(x)]
    ID<-str_extract(ID,"(?<=\\.)[^.]+$")
    ID
  }))
  close(file_con)
  gene_IDs_uniq<-unique(gene_IDs)
}
#CIS-BP
CISBP_meta_fil<-read.table("/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/CISBP/CISBP_meta_fil.txt",sep = "\t",comment.char = "",header = T)
gene_IDs_CISBP_uniq<-unique(CISBP_meta_fil$TF_Name)
#JASPAR-human
jaspar_meme_human<-"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/JASPAR/20251017111011_JASPAR2024_combined_matrices_human_meme.txt"
gene_IDs_JASPAR_uniq_human<-get_uniq_id(jaspar_meme_human)
#JASPAR-mouse
jaspar_meme_mouse<-"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/JASPAR/20251017111336_JASPAR2024_combined_matrices_mouse_meme.txt"
gene_IDs_JASPAR_uniq_mouse<-get_uniq_id(jaspar_meme_mouse)
#CIS-BP-specific TFs
CISBP_ID_spec <- setdiff(gene_IDs_CISBP_uniq,gene_IDs_JASPAR_uniq_human)
CISBP_uniq_meta <- CISBP_meta_fil[CISBP_meta_fil$TF_Name%in%CISBP_ID_spec,]
TF_freq<-as.data.frame(table(CISBP_uniq_meta$TF_Name))
TF_need2trans<-as.character(TF_freq$Var1[TF_freq$Freq>1])
TF_noneed2trans<-as.character(TF_freq$Var1[TF_freq$Freq==1])
#homogene,human:9606,mouse:10090
library("homologene")
TF_need2trans_mouse<-homologene(TF_need2trans, inTax = 9606, outTax = 10090)$`10090`
matched_genes_mouse<- gene_IDs_JASPAR_uniq_mouse[gene_IDs_JASPAR_uniq_mouse%in%TF_need2trans_mouse]
matched_genes_mouse_9606<-homologene(matched_genes_mouse, inTax = 10090, outTax = 9606)$`9606`
#
unmatched_genes<-TF_need2trans[!TF_need2trans%in%matched_genes_mouse_9606]
CISBP_meta_fil_for_meme<-CISBP_meta_fil[CISBP_meta_fil$TF_Name%in%c(unmatched_genes,TF_noneed2trans),]
write.table(CISBP_meta_fil_for_meme,"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/CISBP/CISBP_meta_fil_for_meme.txt",sep = "\t",quote = F,col.names = T,row.names = F)
##ALL TFs CANDIDATES
all_tfs<-c(unique(CISBP_meta_fil_for_meme$TF_Name),gene_IDs_JASPAR_uniq_human,matched_genes_mouse_9606)
saveRDS(all_tfs,file="/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/Merged_MEMEs/all_candidate_tfs.rds")
#now goto /media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/scripts/db_construct_01_CISBP2MEME.R

##JASPAR_PFMs-mouse merge
jaspar_meme_mouse<-"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/JASPAR/20251017111336_JASPAR2024_combined_matrices_mouse_meme.txt"
jaspar_mouse_fil_meme<-"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/JASPAR/JASPAR_mouse_fil.meme"
JASPAR_mouse_con<-file(jaspar_meme_mouse,"r")
JASPAR_mouse_fil_con<-file(jaspar_mouse_fil_meme,"a")

JASPAR_mouse_meme_edit<-readLines(JASPAR_mouse_con)
wait2write<-NA
del_mark<-NA
for(i in 10:length(JASPAR_mouse_meme_edit)){
  if(grepl("MOTIF",JASPAR_mouse_meme_edit[i])){
    tmp<-JASPAR_mouse_meme_edit[i]
    gene_id<-str_extract(tmp,"(?<=\\.)[^.]+$")
    if(gene_id%in%matched_genes_mouse){
      print(gene_id)
      writeLines(text = tmp,con = JASPAR_mouse_fil_con)
    }else{
      del_mark<-i+1
    }
    }
  if(grepl("letter-probability",JASPAR_mouse_meme_edit[i])){
    tmp2<-JASPAR_mouse_meme_edit[i]
    tmp2<-unlist(strsplit(tmp2," "))
    motif_len<-as.numeric(tmp2[which(tmp2=="w=")+1])
    #print(paste0("motif_len: ",motif_len))
    #print(del_mark)
    if(i %in% del_mark){
    wait2del<-(i+1):(i+motif_len+2)
    }else{
      #print(i)
    writeLines(text = JASPAR_mouse_meme_edit[i],con = JASPAR_mouse_fil_con)
    wait2write<-(i+1):(i+motif_len+2)}#URL 
    print(paste0(wait2write[1],"_",wait2write[length(wait2write)]))
  }
  if(i %in% wait2write){
    print(i)
    writeLines(text = JASPAR_mouse_meme_edit[i],con = JASPAR_mouse_fil_con) 
  }
}
close(JASPAR_mouse_con)
close(JASPAR_mouse_fil_con)
