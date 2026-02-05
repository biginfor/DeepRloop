library(ggplot2)
library("stringr")
library("dplyr")
#
set.seed(1)
all_peaks_merging_data<-read.table("//wsl.localhost/Ubuntu-22.04/home/user/workdir/DeepRloop_proj/down_ana/eval_the_model/all_peaks_merging_meta.txt",header = T)

# check
strand_modes<-c("sDRIP","R-ChIP","DRIPc","RLCnT-HBD","RLCnT-S96","qDRIP","DRIPc-HBD","RDIP","ssDRIP","RR-ChIP")
nonstrand_modes<-c("DRIP","MapR","RNH-CnR","DRNA")
strand_data<-all_peaks_merging_data[all_peaks_merging_data$seq_mode%in%strand_modes,]
non_strand_data<-all_peaks_merging_data[all_peaks_merging_data$seq_mode%in%nonstrand_modes,]

get_acc_auc<-function(loc,model_){
metrics_files<-dir(loc,pattern = ".csv$",recursive = T,full.names = T)
#
metric_df_all<-as.data.frame(matrix(data = NA,nrow = length(metrics_files),ncol = 5,dimnames = list(NULL,c("seq_len","data_set","random_seed","best_acc","best_auc"))))
idx=0
for(metric in metrics_files){
  idx=idx+1
  seq_len<-"601bps"
  data_set<-head(tail(unlist(str_split(metric,pattern = "\\/")),3),1)
  random_seed<-str_extract(metric,pattern = "val_data\\d+")
  metric_df<-read.csv(metric)
  best_acc<-max(na.omit(metric_df$val_acc))
  best_auc<-max(na.omit(metric_df$val_auc))
  metric_df_all[idx,]<-c(seq_len,data_set,random_seed,best_acc,best_auc)
}
metric_df_all$best_acc<-as.numeric(metric_df_all$best_acc)
metric_df_all$best_auc<-as.numeric(metric_df_all$best_auc)
metric_df_all$seq_len<-factor(metric_df_all$seq_len,levels = paste0(c(601),"bps"))
metric_df_all$data_set<-factor(metric_df_all$data_set)
metric_df_all_m<-metric_df_all%>%left_join(all_peaks_merging_data%>%select(model_id,group_name,strand_spe,peak,input,cell_line,study,seq_mode),by=c("data_set"="model_id"))
return(metric_df_all_m)
}

res_DeepRloop<-get_acc_auc(loc = "//wsl.localhost/Ubuntu-22.04/home/user/workdir/DeepRloop_proj/Rloop_bina_class/single_tgts/",model_ ="DeepRloop" )

library('lmerTest')
res_DeepRloop_clean<-res_DeepRloop[!is.infinite(res_DeepRloop$best_auc),]
res_DeepRloop_clean$"AUC_logit"<-log(res_DeepRloop_clean$best_auc/(1-res_DeepRloop_clean$best_auc))
res_DeepRloop_clean$"AUC_rank"<-rank(res_DeepRloop_clean$best_auc)
res_DeepRloop_clean$strand_spe <- as.factor(res_DeepRloop_clean$strand_spe)
res_DeepRloop_clean$input <- as.factor(res_DeepRloop_clean$input)
res_DeepRloop_clean$seq_mode<-as.factor(res_DeepRloop_clean$seq_mode)
res_DeepRloop_clean$seq_mode <- relevel(res_DeepRloop_clean$seq_mode, ref = "DRIP")

# Linear Mixed Models
my_model<-lmer(best_auc ~ seq_mode + strand_spe + peak + input + cell_line +
                 (1 | data_set) + (1 | random_seed)+ (1 | study),
               data = res_DeepRloop_clean)
summary(my_model)


# 
p1<-plot_model(my_model, type = "est", 
           title = "Fixed Effects Estimates",
           show.values = TRUE,
           value.offset = 0.3,
           colors = "Set1")+
  theme_classic()
ggsave(filename = "~/plot_for_lmer.pdf",p1,width = 10,height = 10)