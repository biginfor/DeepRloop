library("dplyr")
library("tidyverse")
library("ggplot2")
library("ggpubr")
library("data.table")
library("rlist")
library(rtracklayer)
#
get_Phylopscore<-function(condition){
  
  Phylop_loc<-"/media/user/ssd2/ext_data/phyloP100way/hg38.phyloP100way.bw"
  out_dir<-"/media/user/hard_disk3/DeepRloop_proj/down_ana/related_to_transcriptomics/Phylop_ana/"
  out_dir<-file.path(out_dir,condition)
  dir.create(out_dir)
  if(condition=="condition1"){
    query_file<-"/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition1/merging_ratio_0.8/1201bps/data_sets_meta.txt"
    seg_length<-1201
    }else if(condition=="condition3"){
    query_file<-"/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition3/merging_ratio_0.8/639bps/data_sets_meta.txt"
    seg_length<-639
  }
  
  
  act_file<-fread(query_file,sep="\t",header = T,nThread = 4)%>%as.data.frame()
  tgts<-colnames(act_file)[grepl("SRP|ERP",colnames(act_file))]
  seq_loc<-paste0(act_file$seqnames,":",act_file$start,"-",act_file$end,"(",act_file$strand,")")
  act_file<-act_file[,tgts]
  neg_idx<-which(apply(act_file,1,sum)==0)
  act_file<-act_file[-neg_idx,]
  seq_loc<-seq_loc[-neg_idx]
  rownames(act_file)<-seq_loc
  
  #
  peak_count<-as.data.frame(apply(act_file,1,sum))
  peak_count <- cbind(rownames(peak_count),peak_count)
  colnames(peak_count)<-c("region","count")
  peak_count<-dplyr::arrange(peak_count,desc(count))
  peak_freq<-as.data.frame(table(peak_count$count))
  colnames(peak_freq)<-c("co_occur_nu","peak_nu")
  # threshold
  peak_count[peak_count$count<5,3]<-"low_frequency"
  peak_count[peak_count$count>=5,3]<-"high_frequency"
  colnames(peak_count)[3]<-"class"
  
  high_freq_nu<-as.numeric(table(peak_count$class)["high_frequency"])
  
  low_freq_idx<-which(peak_count$class=="low_frequency")
  high_freq_idx<-which(peak_count$class=="high_frequency")
  set.seed(2025)
  low_freq_idx_sel<-sample(low_freq_idx,high_freq_nu)
  peak_count<-peak_count[c(high_freq_idx,low_freq_idx_sel),]
  
  peak_count<-peak_count%>%
    extract(
      col = region,
      into = c("chr", "start", "end", "strand"),
      regex = "(chr[^:]+):(\\d+)-(\\d+)\\(([+*-])\\)",   
      remove = FALSE
    )
  #
  for(i in unique(peak_count$class)){
    print(i)
    tmp<-peak_count[peak_count$class==i,]
    region<-tmp[,c("chr","start","end","strand")]
    region$start<-as.integer(region$start)
    region$end<-as.integer(region$end)
    region_gr<-makeGRangesFromDataFrame(df = region,keep.extra.columns = F,ignore.strand = T,starts.in.df.are.0based = T)
    region_gr<-sort(region_gr)
    bed_loc<-paste0(out_dir,"/",i,"_peak_region.bed")
    export.bed(region_gr,bed_loc)
    #
    Phylop_mean_out<-paste0(out_dir,"/",i,"_peak_phylop.tab")
    avg_tool<-"/home/user/Workdir/software/miniforge/miniforge/envs/rlpipes2/bin/bigWigAverageOverBed"
    code<-paste(avg_tool, Phylop_loc, bed_loc, Phylop_mean_out,collapse = " ")
    system(code)
  }
  
  
  #
  low_group_Phylop<-read.table(paste0(out_dir,"/low_frequency_peak_phylop.tab"))
  colnames(low_group_Phylop)<-c("name","size","covered","sum","mean0","mean")
  low_group_Phylop$"score_class"<-"low_frequency_peak_phylop"
  #
  high_group_Phylop<-read.table(paste0(out_dir,"/high_frequency_peak_phylop.tab"))
  colnames(high_group_Phylop)<-c("name","size","covered","sum","mean0","mean")
  high_group_Phylop$"score_class"<-"high_frequency_peak_phylop"
  #
  Phylop_df<-bind_rows(low_group_Phylop,high_group_Phylop)
  Phylop_df$score_class<-factor(Phylop_df$score_class,levels = c("low_frequency_peak_phylop","high_frequency_peak_phylop"))
  write.table(Phylop_df,paste0(out_dir,"/Phylop_df.txt"),sep="\t",quote = F,col.names = T,row.names = F)
  
  #
  my_comparisons<-list(c("low_frequency_peak_phylop","high_frequency_peak_phylop"))
  mean_Phylop<-aggregate(mean~score_class,Phylop_df,mean)
  mid_Phylop<-aggregate(mean~score_class,Phylop_df,median)
  
  
  anno_text<-paste0("mean:\n","low_freq_group:",mean_Phylop[mean_Phylop$score_class=="low_frequency_peak_phylop",2],"\nhigh_freq_group:",mean_Phylop[mean_Phylop$score_class=="high_frequency_peak_phylop",2],
                    "\nmid:\n","low_freq_group:",mid_Phylop[mid_Phylop$score_class=="low_frequency_peak_phylop",2],"\nhigh_freq_group:",mid_Phylop[mid_Phylop$score_class=="high_frequency_peak_phylop",2])
  
  p1<-ggplot(Phylop_df,aes(x=score_class,y=mean))+geom_violin()+geom_boxplot(width=0.2,position = position_dodge(0.9),outlier.size = 0.1)+stat_compare_means(comparisons = my_comparisons,method = "t.test",size=5)+theme_classic()+theme(text = element_text(size = 15))
  p2<-p1+annotate("text",x=0.7,y=7,label=anno_text)
  ggsave(paste0(out_dir,"/act_file_box.pdf"),p2,width = 15,height = 7.5)
  
  
  
  #RANDOM SEQs
  library(rGREAT)
  library("rtracklayer")
  set.seed(2025)
  chroms <- paste0("chr", c(1:22, "X"))
  keepStd <- function(gr) keepSeqlevels(gr, chroms, pruning.mode="coarse")
  random_gr <- randomRegions(genome="hg38",nr=100000,width_fun=function(n){n=seg_length-1})
  random_gr<-keepStd(random_gr)
  random_gr_sel<-sort(random_gr[sample(seq_along(random_gr), high_freq_nu)])
  names(random_gr_sel)<-paste0(seqnames(random_gr_sel),":",start(random_gr_sel),"-",end(random_gr_sel),"(",strand(random_gr_sel),")")
  random_bed_file<-paste0(out_dir,"/random_seqs_len_",seg_length,".bed")
  export.bed(random_gr_sel,con = random_bed_file)
  #
  Phylop_mean_out<-paste0(out_dir,"/random_seqs_len_",seg_length,"_Phylop.tab")
  avg_tool<-"/home/user/Workdir/software/miniforge/miniforge/envs/rlpipes2/bin/bigWigAverageOverBed"
  code<-paste(avg_tool, Phylop_loc, random_bed_file, Phylop_mean_out,collapse = " ")
  system(code)
  
  #  
  random_group_Phylop<-read.table(Phylop_mean_out)
  colnames(random_group_Phylop)<-c("name","size","covered","sum","mean0","mean")
  random_group_Phylop$"score_class"<-"random_seqs_phylop"
  #
  
  
  #high exp genes
  highexp_bed_loc<-file.path("/media/user/hard_disk3/DeepRloop_proj/down_ana/related_to_transcriptomics/compare_high_exp_genes/tss_all_cell_lines/",condition,"/gene_region")
  lowexp_bed<-file.path("/media/user/hard_disk3/DeepRloop_proj/down_ana/related_to_transcriptomics/compare_high_exp_genes/tss_all_cell_lines/",condition,"/gene_region/low_exp_ratio_0.01/data_sets.bed")
  
  
  get_Phylop<-function(ratio,low_exp=FALSE){
    highexp_bed <- file.path(highexp_bed_loc,paste0("high_exp_ratio_",ratio),"/data_sets.bed")
    high_exp_ratio<-read.table(highexp_bed)
    colnames(high_exp_ratio)<-c("chr","start","end","name","score","strand")
    high_exp_ratio_gr<-makeGRangesFromDataFrame(df = high_exp_ratio,keep.extra.columns = F,ignore.strand = T,starts.in.df.are.0based = T)
    names(high_exp_ratio_gr)<-paste0(seqnames(high_exp_ratio_gr),":",start(high_exp_ratio_gr),"-",end(high_exp_ratio_gr),"(",strand(high_exp_ratio_gr),")")
    set.seed(2025)
    sel_idx<-sample(length(high_exp_ratio_gr),min(length(high_exp_ratio_gr),high_freq_nu))
    high_exp_ratio_gr<-high_exp_ratio_gr[sel_idx]
    #
    high_exp_ratio_gr<-unique(high_exp_ratio_gr)
    high_exp_ratio_gr<-sort(high_exp_ratio_gr)
    high_exp_ratio_file<-paste0(out_dir,"/high_exp_ratio_",ratio,"_sorted.bed")
    export.bed(object = high_exp_ratio_gr,con = high_exp_ratio_file)
    #
    Phylop_mean_out_highexp<-file.path(out_dir,paste0("highexp_",ratio,"_Phylop.tab"))
    avg_tool<-"/home/user/Workdir/software/miniforge/miniforge/envs/rlpipes2/bin/bigWigAverageOverBed"
    Phylop_loc<-"/media/user/ssd2/ext_data/phyloP100way/hg38.phyloP100way.bw"
    code<-paste(avg_tool, Phylop_loc, high_exp_ratio_file, Phylop_mean_out_highexp,collapse = " ")
    system(code)
    #
    highexp_Phylop<-read.table(Phylop_mean_out_highexp)
    colnames(highexp_Phylop)<-c("name","size","covered","sum","mean0","mean")
    highexp_Phylop$"score_class"<-paste0("highexp_ratio_",ratio)
    #
    if(low_exp){
      low_exp_ratio<-read.table(lowexp_bed)
      colnames(low_exp_ratio)<-c("chr","start","end","name","score","strand")
      
      low_exp_ratio_gr<-makeGRangesFromDataFrame(df = low_exp_ratio,keep.extra.columns = F,ignore.strand = T,starts.in.df.are.0based = T)
      names(low_exp_ratio_gr)<-paste0(seqnames(low_exp_ratio_gr),":",start(low_exp_ratio_gr),"-",end(low_exp_ratio_gr),"(",strand(low_exp_ratio_gr),")")
      set.seed(2025)
      sel_idx<-sample(length(low_exp_ratio_gr),min(length(low_exp_ratio_gr),high_freq_nu))
      low_exp_ratio_gr<-low_exp_ratio_gr[sel_idx]
      #
      low_exp_ratio_gr<-unique(low_exp_ratio_gr)
      low_exp_ratio_gr<-sort(low_exp_ratio_gr)
      low_exp_ratio_file<-paste0(out_dir,"/low_exp_ratio_0.01_sorted.bed")
      export.bed(object = low_exp_ratio_gr,con = low_exp_ratio_file)
      #
      Phylop_mean_out_lowexp<-file.path(out_dir,paste0("lowexp_0.01_Phylop.tab"))
      avg_tool<-"/home/user/Workdir/software/miniforge/miniforge/envs/rlpipes2/bin/bigWigAverageOverBed"
      Phylop_loc<-"/media/user/ssd2/ext_data/phyloP100way/hg38.phyloP100way.bw"
      code<-paste(avg_tool, Phylop_loc, low_exp_ratio_file, Phylop_mean_out_lowexp,collapse = " ")
      system(code)
      #
      lowexp_Phylop<-read.table(Phylop_mean_out_lowexp)
      colnames(lowexp_Phylop)<-c("name","size","covered","sum","mean0","mean")
      lowexp_Phylop$"score_class"<-"lowexp_ratio_0.01"
      #
    }else{
      lowexp_Phylop<-NULL
    }
    Phylop_ls<-list(highexp_Phylop,lowexp_Phylop)
    names(Phylop_ls)<-c("highexp_Phylop","lowexp_Phylop")
    return(Phylop_ls)
  }
  
  Phylop_ls<-get_Phylop(ratio = 0.01,low_exp = T)
  
  
  #PLOT
  Phylop_df_all<-rbind(Phylop_df,random_group_Phylop,Phylop_ls$highexp_Phylop,Phylop_ls$lowexp_Phylop)
  mean_Phylop<-aggregate(mean~score_class,Phylop_df_all,mean)
  mid_Phylop<-aggregate(mean~score_class,Phylop_df_all,median)
  anno_text<-paste0("mean:\n","low_freq_group:",mean_Phylop[mean_Phylop$score_class=="low_frequency_peak_phylop",2],
                            "\nhigh_freq_group:",mean_Phylop[mean_Phylop$score_class=="high_frequency_peak_phylop",2],
                            "\nrandom_seqs:",mean_Phylop[mean_Phylop$score_class=="random_seqs_phylop",2],
                            "\nhigh_exp_001:",mean_Phylop[mean_Phylop$score_class=="highexp_ratio_0.01",2],
                            "\nlow_exp_001:",mean_Phylop[mean_Phylop$score_class=="lowexp_ratio_0.01",2],
                    "\nmid:\n","low_freq_group:",mid_Phylop[mid_Phylop$score_class=="low_frequency_peak_phylop",2],
                            "\nhigh_freq_group:",mid_Phylop[mid_Phylop$score_class=="high_frequency_peak_phylop",2],
                            "\nrandom_seqs:",mid_Phylop[mid_Phylop$score_class=="random_seqs_phylop",2],
                            "\nhigh_exp_001:",mid_Phylop[mid_Phylop$score_class=="highexp_ratio_0.01",2],
                            "\nlow_exp_001:",mid_Phylop[mid_Phylop$score_class=="lowexp_ratio_0.01",2])
  Phylop_df_all$score_class<-factor(Phylop_df_all$score_class,levels =c("random_seqs_phylop","low_frequency_peak_phylop","high_frequency_peak_phylop","lowexp_ratio_0.01","highexp_ratio_0.01"))
  
  
  my_comparisons<-list(c("random_seqs_phylop","low_frequency_peak_phylop"),c("random_seqs_phylop","high_frequency_peak_phylop"),c("random_seqs_phylop","lowexp_ratio_0.01"),c("random_seqs_phylop","highexp_ratio_0.01"))
  # boxplot
  p3<-ggplot(Phylop_df_all,aes(x=score_class,y=mean))+geom_violin()+geom_boxplot(width=0.2,position = position_dodge(0.9),outlier.size = 0)+stat_compare_means(comparisons = my_comparisons,method = "t.test",size=5)+theme_classic()+theme(text = element_text(size = 15))+annotate("text",x=5,y=7,label=anno_text)
  
  ggsave(paste0(out_dir,"/Phylop_box.png"),p3,width = 15,height = 10)
  # density plot
  colors<-c("black","#FFBE7A","#0099BB","purple","#EE7733","#EE3377","#2E8B57")
  
  
  names(colors)<-levels(Phylop_df_all$score_class)
  p4<-ggplot(Phylop_df_all,aes(x=mean))+geom_density(aes(color=score_class))+scale_color_manual(values = colors)+geom_vline(data = mean_Phylop,aes(xintercept = mean,color=score_class),linetype="dashed")+theme_classic()
  ggsave(paste0(out_dir,"/Phylop_density.pdf"),p4,width = 20,height = 5)
  # Cumulative distribution map
  Phylop_df_all_sel<-Phylop_df_all[Phylop_df_all$mean>=-1&Phylop_df_all$mean<=3,]
  p5<-ggplot(Phylop_df_all_sel,aes(x=mean,color=score_class))+stat_ecdf(geom = "smooth",linewidth=0.8)+geom_vline(data = mean_Phylop,aes(xintercept = mean,color=score_class),linetype="dashed")+scale_color_manual(values = colors)+theme_classic()
  ggsave(paste0(out_dir,"/Phylop_ecdf.pdf"),p5,width = 20,height = 5)
}
get_Phylopscore(condition = "condition1")
get_Phylopscore(condition = "condition3")
