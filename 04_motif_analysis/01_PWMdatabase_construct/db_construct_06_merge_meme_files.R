# only TFs
header<-"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/merging_memes/header_for_tf_chip.txt"
JASPAR_TFs_human<-"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/JASPAR/20251017111011_JASPAR2024_combined_matrices_human_meme.txt"
JASPAR_TFs_mouse<-"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/JASPAR/JASPAR_mouse_fil.meme"
CISBP_TFs_remained<-"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/merging_memes/remained_CISBP_TFs_withoutheader.meme"
RLBP_denovo_human<-"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/source_data/RLBP/Meme_files/denovo_RLBPs_best_motif_no_header.meme"
#
TFs_PFMs_output<-"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/merging_memes/just_TFs/"
#
merge_script<-paste0("cat ",header," ", JASPAR_TFs_human," ",JASPAR_TFs_mouse," ",CISBP_TFs_remained," > ",TFs_PFMs_output,"TFs_withheader.meme")
system(merge_script)
#
TFs_RLBPs_PFMs_output<-"/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/merging_memes/TFs_RLBPs/"
merge_script_all<-paste0("cat ",header," ", JASPAR_TFs_human," ",JASPAR_TFs_mouse," ",CISBP_TFs_remained," ",RLBP_denovo_human," > ",TFs_RLBPs_PFMs_output,"TFs_RLBPs_withheader.meme")
system(merge_script_all)
