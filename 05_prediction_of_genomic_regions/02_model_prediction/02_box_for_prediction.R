library("ggplot2")
library(tidyr)
#

get_res<-function(condition,out_loc,metrics){
  if(condition=="condition1"){
    meta_file<-"/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/genome_region_clean_data_v1/segment_len_1201/data_sets_meta.txt"
  }else if(condition=="condition3"){
    meta_file<-"/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/genome_region_clean_data_v1/segment_len_639/data_sets_meta.txt"
  }
  
  meta<-read.table(meta_file,sep = "\t",header = T)
  if(metrics=="ROC"){
    res<-read.csv(file.path("/media/user/hard_disk3/DeepRloop_proj/down_ana/eval_the_model/genome_region_predict/",condition,"preds_roc_thr.csv"),check.names = F)
  }else if(metrics=="PRC"){
    res<-read.csv(file.path("/media/user/hard_disk3/DeepRloop_proj/down_ana/eval_the_model/genome_region_predict/",condition,"preds_prc_thr.csv"),check.names = F)
  }
  
  
  res$"region"<-meta$name
  plot_data <- res %>%
    pivot_longer(cols = 1:(ncol(res)-1),            
                 names_to = "feature",     
                 values_to = "val") %>%    
    dplyr::group_by(region, feature) %>%         
    dplyr::summarise(rate = mean(val), .groups = "drop")   
  
  
  region_median <- plot_data %>%
    dplyr::group_by(region) %>%
    dplyr::summarise(median_rate = median(rate), .groups = "drop")%>%
    dplyr::arrange(median_rate)
  
  
  plot_data$region<-factor(plot_data$region,levels = region_median$region)
  
  p1<-ggplot(plot_data, aes(x = region, y = rate)) +
    geom_boxplot(width = 0.5,outlier.shape = NA) +
    geom_point(
      position = position_jitter(width = 0.2, height = 0),                                     
      size = 1.5,                                         
      color = "black"
    )+
    labs(x = "Genomic region", y = "R-loop formation ratios") +
    theme_classic()
  ggsave(filename = file.path(out_loc,condition,paste0(metrics,"_region_predict.pdf")),plot = p1,width = 8,height = 6)
}

get_res(condition = "condition1",out_loc = "/media/user/hard_disk3/DeepRloop_proj/down_ana/eval_the_model/genome_region_predict/",metrics = "ROC")
get_res(condition = "condition3",out_loc = "/media/user/hard_disk3/DeepRloop_proj/down_ana/eval_the_model/genome_region_predict/",metrics = "ROC")
#
get_res(condition = "condition1",out_loc = "/media/user/hard_disk3/DeepRloop_proj/down_ana/eval_the_model/genome_region_predict/",metrics = "PRC")
get_res(condition = "condition3",out_loc = "/media/user/hard_disk3/DeepRloop_proj/down_ana/eval_the_model/genome_region_predict/",metrics = "PRC")
