library('stringr')
library('dplyr')
library(ggimage)
library('data.table')
library("rlist")
library("plyr")
library(rhdf5)

#
cluster_info<-'/media/user/hard_disk3/DeepRloop_proj/down_ana/motif_clustering/clustering_res/merged_memes/merged_memes_clusters_tables/clusters.tab'
compa_info<-'/media/user/hard_disk3/DeepRloop_proj/down_ana/motif_clustering/clustering_res/merged_memes/merged_memes_clusters_tables/pairwise_compa_matrix_descriptions.tab'
tree_info_loc<-'/media/user/hard_disk3/DeepRloop_proj/down_ana/motif_clustering/clustering_res/merged_memes/merged_memes_clusters_trees/'
cor_info<-'/media/user/hard_disk3/DeepRloop_proj/down_ana/motif_clustering/clustering_res/merged_memes/merged_memes_clusters_tables/pairwise_compa.tab'

#
rad_2_ang<-function(radian){
  return( radian / (pi / 180))
}
ang_2_rad<-function(angle){
  return(angle*(pi/180))
}
#
cor_info_tab<-fread(cor_info,fill = T,nThread = 20)
cor_info_tab<-as.data.frame(cor_info_tab[-c(1,length(cor_info_tab)),])
cor_info_tab[1,1]<-'id1'
colnames(cor_info_tab)<-cor_info_tab[1,]
cor_info_tab<-cor_info_tab[-1,]
#
compa_tab<-read.table(compa_info,sep = "\t",header = F)
colnames(compa_tab)<-c('nu','id','name','width','consensus','rc_consensus','IC','nb_sites')
#
cluster_tab<-read.table(cluster_info)
colnames(cluster_tab)<-c('cluster_name','items')
cluster_tab$items_nu<-str_count(cluster_tab$items,',')+1
#
filter_infl_con1_h5<-"/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/condition1/filter_infl.h5"
filter_infl_con3_h5<-"/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/condition3/filter_infl.h5"
filter_infl_con1  <- h5read(filter_infl_con1_h5, "/filter_infl")
filter_infl_con3  <- h5read(filter_infl_con3_h5, "/filter_infl")
filter_infl<-data.frame("condition"=c(rep("condition_1",length(filter_infl_con1)),rep("condition_3",length(filter_infl_con3))),
                        "filter_name"=c(paste0("filter",seq_along(filter_infl_con1)-1),paste0("filter",seq_along(filter_infl_con3)-1)),
                        "filter_infl_score"=c(filter_infl_con1,filter_infl_con3))

#
get_scores<-function(x){
  #
  ids<-unlist(strsplit(x,","))
  groups<-str_extract(ids,pattern = "condition_\\d+")
  filter_name<-str_extract(ids,pattern = "filter\\d+")
  # IC,nbsites,filter infl
  ids_sta<-cbind(groups,filter_name,ids,compa_tab[compa_tab[,'id']%in%ids,c('IC','nb_sites')])
  vec1<-paste0(ids_sta$groups,ids_sta$filter_name)
  vec2<-paste0(filter_infl$condition,filter_infl$filter_name)
  filter_infl_sel<-filter_infl[match(vec1,vec2),"filter_infl_score"]
  ids_sta$"filter_infl_sel"<-filter_infl_sel
 
  mean_IC<-mean(ids_sta$IC)
  mean_nb_sites<-mean(ids_sta$nb_sites)
  mean_filter_infl<-mean(ids_sta$filter_infl_sel)
  
  # balance_score
  balance_score <- function(counts){
    p <- counts[1] / sum(counts)
    return(1 - abs(p - 0.5))
  }
  condition1_filter_nu<-length(which(grepl("condition_1",ids_sta$groups)))
  condition3_filter_nu<-length(which(grepl("condition_3",ids_sta$groups)))
  balance_score<-balance_score(counts = c(condition1_filter_nu,condition3_filter_nu))
  return(c(mean_IC,mean_nb_sites,mean_filter_infl,balance_score))
}
#
all_scores<-t(sapply(cluster_tab$cluster_name,function(x){
  print(x)
  #
  tmp_filters<-cluster_tab[cluster_tab$cluster_name==x,'items']
  scores_cluster<-get_scores(tmp_filters)
  filters<-unlist(strsplit(tmp_filters,','))
  cor_tmp<-cor_info_tab[cor_info_tab$id1%in%filters&cor_info_tab$id2%in%filters,]
  # representative motif
  if(length(filters)<2){
    min_cor_df=data.frame(cluster='rootcluster',best_id=tmp_filters,min_cor=1)
  }else{
    
  load(paste0(tree_info_loc,'tree_',x,'.Rdata'))
  min_cor<-0
  counter<-1
  while(min_cor<0.4){
    tmp_tree<-cutree(tree,k = counter)
    tmp_tree_df<-data.frame(cluster=paste0('subcluster_',tmp_tree),filter=names(tmp_tree))
    #
    min_cor_df<-aggregate(filter~cluster,tmp_tree_df,function(x){
      if(length(x)>=2){
      compa_tmp<-compa_tab[compa_tab$id%in%x,c('id','IC','nb_sites')]
      res_norm<-list()
      
      for(i in c('IC','nb_sites')){
        set.seed(2025)
        eps <- 1e-12
        res_norm[[i]] <- scale(compa_tmp[, i] + eps * rnorm(nrow(compa_tmp)))
      }
      res_norm_df<-as.data.frame(list.cbind(res_norm))
      res_norm_df$'scores'<-apply(res_norm_df,1,sum)
      res_norm_df$'id'<-compa_tmp$id
      max_id<-res_norm_df$id[which.max(res_norm_df$scores)]
      min_cor<-min(cor_tmp[cor_tmp$id1%in%x&cor_tmp$id2%in%x,'Ncor'])}else{
        max_id<-x
        min_cor<-1
      }
      return(c(max_id,min_cor))
    })
    min_cor_df<-as.matrix(min_cor_df)%>%as.data.frame
    colnames(min_cor_df)[2:3]<-c('best_id','min_cor')
    #
    min_cor<-min(as.numeric(min_cor_df$min_cor))
    counter<-counter+1
  }
  
  }
  #
  return(c(scores_cluster,nrow(min_cor_df),paste0(paste(min_cor_df$cluster,min_cor_df$best_id,sep= '='),collapse = ';')))
  }))

cluster_tab[,c('mean_IC','mean_nb_sites','mean_filter_infl','balance_score','best_cluster_nu','best_filters')]<-all_scores
cluster_tab[,3:8]<-apply(cluster_tab[,3:8], 2, as.numeric)

res_norm<-list()
for(i in c('items_nu','mean_IC','mean_nb_sites','mean_filter_infl','balance_score')){
  res_norm[[i]]<-scale(as.numeric(cluster_tab[,i]))
}
res_norm_df<-as.data.frame(list.cbind(res_norm))
#
w<-c(0.15,0.15,0.15,0.3,0.25)
names(w)<-c('items_nu','mean_IC','mean_nb_sites','mean_filter_infl','balance_score')
# final score
res_norm_df$scores <- as.matrix(res_norm_df) %*% w
cluster_tab$'scores'<-res_norm_df$'scores'
cluster_tab<-cluster_tab%>%arrange(dplyr::desc(scores))
cluster_tab$'ranks'<-seq(1,nrow(cluster_tab))
dir.create("/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/condition_1_3_best_motifs/",recursive = T)
write.table(cluster_tab,file = "/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/condition_1_3_best_motifs/motif_cluster_tab.tsv",sep = "\t",row.names = F,col.names = T,quote = F)



#######-------tree diagram-------#######
library(ggtree)
get_tree_plots<-function(topN=25,clusters=F,gaps_angle=3,logo_root_loc,best_logos_loc){
  cluster_tab<-cluster_tab[cluster_tab$items_nu>=2,]
  if(topN){
  clusters=cluster_tab[1:topN,"cluster_name"]}else if(any(grepl('cluster_\\d+',clusters))){
  clusters=cluster_tab$cluster_name[cluster_tab$cluster_name%in%clusters]
  }
# 
 gaps<-length(clusters)
 gaps_angle<-gaps_angle
 remained_angle<-360-gaps*gaps_angle
 #
  cluster_tab_df_tmp<-cluster_tab[cluster_tab$cluster_name%in%clusters,c('cluster_name','items_nu')]
  cluster_tab_df_tmp$'open_angle'<-360-(remained_angle*cluster_tab_df_tmp%>%reframe(items_nu/sum(items_nu)))
    pic_ls<-list()
    for(i in cluster_tab_df_tmp$cluster_name){
      # tree_info_loc
      tree_info<-paste0('tree_',i)
      load(paste0(tree_info_loc,tree_info,'.Rdata'))
      assign(tree_info,tree)
      pic_ls[[i]]<-ggtree(get(tree_info),layout = "fan",open.angle =as.numeric(cluster_tab_df_tmp[cluster_tab_df_tmp$cluster_name==i,'open_angle']),ladderize=FALSE,branch.length="none")
      rm(list=ls()[grep('tree_cluster',ls())])
    }
 merge_pic_data<-lapply(names(pic_ls),function(x){
   tmp<-pic_ls[[x]]
   cbind(x,tmp$data)
   })
 merge_pic_data_df<-list.rbind(merge_pic_data)
 colnames(merge_pic_data_df)[1]<-'cluster_id'
 merge_pic_data_df$cluster_id<-factor(merge_pic_data_df$cluster_id,levels = unique(merge_pic_data_df$cluster_id))
 merge_pic_data_df<-merge_pic_data_df%>%arrange(cluster_id,y)
 levs_cluster<-levels(merge_pic_data_df$cluster_id)
 init_pic_df<-merge_pic_data_df[merge_pic_data_df$cluster_id==levs_cluster[1],]
 init_root_node<-init_pic_df$parent[which(init_pic_df$branch.length==0)]
 #
   for(i in 2:length(levs_cluster)){
   # polar coordinates and angles
     for(j in c('y','angle')){
       orig<-merge_pic_data_df[merge_pic_data_df$cluster_id==levs_cluster[i],j]
       if(j == 'y'){
         per_gap<-init_pic_df%>%summarise((max(angle)-min(angle))/(max(y)-1))
         orig<-orig+as.numeric(gaps_angle/per_gap)
       }
       if(j == 'angle'){
         orig<-orig+gaps_angle
       }
       merge_pic_data_df[merge_pic_data_df$cluster_id==levs_cluster[i],j]<-max(merge_pic_data_df[merge_pic_data_df$cluster_id==levs_cluster[i-1],j])+orig
       }
   # start of node
   merge_pic_data_df[merge_pic_data_df$cluster_id==levs_cluster[i],c('parent','node')]<-max(merge_pic_data_df[merge_pic_data_df$cluster_id==levs_cluster[i-1],'node'])+merge_pic_data_df[merge_pic_data_df$cluster_id==levs_cluster[i],c('parent','node')]
   # 
   fold<-max(abs(init_pic_df$x))/max(abs(merge_pic_data_df[merge_pic_data_df$cluster_id==levs_cluster[i],'x']))
   merge_pic_data_df[merge_pic_data_df$cluster_id==levs_cluster[i],'x']<- fold*merge_pic_data_df[merge_pic_data_df$cluster_id==levs_cluster[i],'x']
 }
 
p_all<-pic_ls[[1]]
p_all$data<- merge_pic_data_df
# annotation
cluster_tab_new<-cluster_tab
colnames(cluster_tab_new)[1]<-'cluster_id'
p_all$data$"best_cluster_nu"<-mapvalues(p_all$data$cluster_id,from = cluster_tab_new$cluster_id,to = cluster_tab_new$best_cluster_nu,warn_missing = F)
match_res<-unlist(strsplit(cluster_tab_new$best_filters,'\\=|;'))
all_best_filters<-match_res[!grepl('rootcluster|subcluster',match_res)]
#
p_all$data$'filter_class'<-sapply(p_all$data$label,function(x){
   if (is.na(x)){return(NA)}
   if(x %in% all_best_filters){
     return('best_filter')
   }else{
     return('redundant')
   }
})
#
load('/home/user/Workdir/Basset_Unblocked/picture/colours25.Rdata')
p_all$data$label2<-p_all$data$label
p_all$data$label[!grepl('best_filter',p_all$data$filter_class)]<-''
p_all$data$'color_for_dot'<-mapvalues(p_all$data$filter_class,from = c('best_filter','redundant',NA),to = c('red','grey',NA))
color_for_dot<-na.omit(p_all$data$'color_for_dot')
names(colors25)<-cluster_tab_new$cluster_id[1:25]
p_all$data$colour<-mapvalues(p_all$data$cluster_id,from = names(colors25),to =colors25 ,warn_missing = F)#
#
logos_loc<-sapply(p_all$data$label[nchar(p_all$data$label)!=0],function(x){
  condition<-gsub(pattern = "_",replacement = "",x = str_extract(x,pattern = "condition_\\d+"))
  logo_name<-str_extract(x,pattern = "filter\\d+")
  eps_loc <- file.path(logo_root_loc, condition, "motif_annotation", "motifs", paste0(logo_name, "_logo.eps"))
  # print(file.exists(eps_loc))
  return(eps_loc)
})


p_all$data$logos_loc<-NA
p_all$data$logos_loc[match(names(logos_loc),p_all$data$label)]<-logos_loc
# write.table(p_all$data,'/home/user/Workdir/Basset_Unblocked/data/cleandata/flank_seqs/all_classes_flank/tree_meta.tsv',sep = '\t',row.names = F,col.names = T,quote = F)
# cp 
for(i in unique(p_all$data$cluster_id)){
  cluster_loc<-paste0(best_logos_loc,i,'/')
  if (!dir.exists(cluster_loc)) dir.create(cluster_loc)
  for(j in na.omit(p_all$data$logos_loc[p_all$data$cluster_id==i])){
    label<-p_all$data$label[which(p_all$data$logos_loc==j)]
    script_cp<-paste0('cp ',j,' ',cluster_loc)
    system(script_cp)
    str_vec<-unlist(strsplit(j,'\\/'))
    file_name<-str_vec[grep('\\.eps',str_vec)]
    script_rename<-paste0('mv ',cluster_loc,file_name,' ',cluster_loc,label,'.eps')
    system(script_rename)
  }
  
}
#
p1<-p_all+geom_tiplab2(hjust=0)+
  aes(col=cluster_id)+
  scale_colour_manual(values =colors25)+
  geom_tippoint(size=0.5,color=na.omit(p_all$data$color_for_dot))+
  theme(legend.title=element_text(face="bold"), legend.position="left", legend.box="horizontal", legend.text=element_text(size=rel(0.8)))
  #+geom_tiplab(aes(image= logos_loc), geom="image", offset=2, align=F, size=.16, hjust=0) 
ggsave(filename = file.path(best_logos_loc,paste0("top",topN,'motif_clusters.pdf')),p1,width = 35,height = 35)
return(p1)
}
p1<-get_tree_plots(topN=10,gaps_angle=2,logo_root_loc = "/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/",best_logos_loc='/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/condition_1_3_best_motifs/')
