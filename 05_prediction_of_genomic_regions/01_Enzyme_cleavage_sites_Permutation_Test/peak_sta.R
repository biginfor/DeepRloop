library("dplyr")
library(vroom)
library(ChIPseeker)
library(ggplot2)
library(GenomicRanges)
library(dplyr)
library("stringr")
library(tidyverse)



# raw peak info , run only ONE time!
sample_meta<-read.csv("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/final_sample_meta_fil.csv")
#
strand_spe<-c("sDRIP","R-ChIP","DRIPc","RLCnT-HBD","RLCnT-S96","qDRIP","DRIPc-HBD","RDIP","ssDRIP","RR-ChIP")
non_strand_spe<-c("DRIP","MapR","RNH-CnR","DRNA")
#
raw_peak_loc<-"/media/user/hard_disk3/DeepRloop_proj/Preprocessing/DeepRloop_rawpeak/rlpipes_out/"

region_gr_ls<-GRangesList()
counter<-1
for(rlsample in sample_meta$rlsample){
  print(paste0(counter,"/",length(sample_meta$rlsample)))
  seq_mode<-as.character(sample_meta[sample_meta$rlsample==rlsample,"mode"])
  peak_loc<-paste0(raw_peak_loc,"/",seq_mode,"/peaks/")
  if(seq_mode%in%non_strand_spe){
    broad_peak<-paste0(peak_loc,rlsample,"_hg38.broadPeak")
    region_df_broad<-vroom(broad_peak,col_select = c(1, 2, 3),col_names = FALSE,show_col_types = F)
    colnames(region_df_broad)<-c("chr","start","end")
    region_df_broad$"rlsample"<-rlsample
    region_df_broad$"peak_type"<-"broad"
    region_df_broad$"strand"<-"*"
    region_df_broad$"summit_start"<-(region_df_broad$start+region_df_broad$end)%/%2
    region_df_broad$"summit_end"<-region_df_broad$"summit_start"+1
    
    #
    narrow_peak<-paste0(peak_loc,rlsample,"_hg38.narrowPeak")
    region_df_narrow<-vroom(narrow_peak,col_select = c(1, 2, 3,10),col_names = FALSE,show_col_types = F)
    colnames(region_df_narrow)<-c("chr","start","end","peak")
    region_df_narrow$"rlsample"<-rlsample
    region_df_narrow$"peak_type"<-"narrow"
    region_df_narrow$"strand"<-"*"
    region_df_narrow$"summit_start"<-region_df_narrow$start+region_df_narrow$peak
    region_df_narrow$"summit_end"<-region_df_narrow$"summit_start"+1
    region_df_narrow <- select(region_df_narrow, -peak)
    #
    region_df<-rbind(region_df_broad,region_df_narrow)
  }else if (seq_mode%in%strand_spe){
   #
   broad_plus_peak<-paste0(peak_loc,rlsample,"_hg38_plus.broadPeak")
   region_df_broad_plus<-vroom(broad_plus_peak,col_select = c(1, 2, 3),col_names = FALSE,show_col_types = F)
   colnames(region_df_broad_plus)<-c("chr","start","end")
   region_df_broad_plus$"rlsample"<-rlsample
   region_df_broad_plus$"peak_type"<-"broad_plus"
   region_df_broad_plus$"strand"<-"+"
   region_df_broad_plus$"summit_start"<-(region_df_broad_plus$start+region_df_broad_plus$end)%/%2
   region_df_broad_plus$"summit_end"<-region_df_broad_plus$"summit_start"+1
   #
   broad_minus_peak<-paste0(peak_loc,rlsample,"_hg38_minus.broadPeak")
   region_df_broad_minus<-vroom(broad_minus_peak,col_select = c(1, 2, 3),col_names = FALSE,show_col_types = F)
   colnames(region_df_broad_minus)<-c("chr","start","end")
   region_df_broad_minus$"rlsample"<-rlsample
   region_df_broad_minus$"peak_type"<-"broad_minus"
   region_df_broad_minus$"strand"<-"-"
   region_df_broad_minus$"summit_start"<-(region_df_broad_minus$start+region_df_broad_minus$end)%/%2
   region_df_broad_minus$"summit_end"<-region_df_broad_minus$"summit_start"+1
   #
   narrow_plus_peak<-paste0(peak_loc,rlsample,"_hg38_plus.narrowPeak")
   region_df_narrow_plus<-vroom(narrow_plus_peak,col_select = c(1, 2, 3,10),col_names = FALSE,show_col_types = F)
   colnames(region_df_narrow_plus)<-c("chr","start","end","peak")
   region_df_narrow_plus$"rlsample"<-rlsample
   region_df_narrow_plus$"peak_type"<-"narrow_plus"
   region_df_narrow_plus$"strand"<-"+"
   region_df_narrow_plus$"summit_start"<-region_df_narrow_plus$start+region_df_narrow_plus$peak
   region_df_narrow_plus$"summit_end"<-region_df_narrow_plus$"summit_start"+1
   region_df_narrow_plus <- select(region_df_narrow_plus, -peak)
   
   #
   narrow_minus_peak<-paste0(peak_loc,rlsample,"_hg38_minus.narrowPeak")
   region_df_narrow_minus<-vroom(narrow_minus_peak,col_select = c(1, 2, 3, 10),col_names = FALSE,show_col_types = F)
   colnames(region_df_narrow_minus)<-c("chr","start","end","peak")
   region_df_narrow_minus$"rlsample"<-rlsample
   region_df_narrow_minus$"peak_type"<-"narrow_minus"
   region_df_narrow_minus$"strand"<-"-"
   region_df_narrow_minus$"summit_start"<-region_df_narrow_minus$start+region_df_narrow_minus$peak
   region_df_narrow_minus$"summit_end"<-region_df_narrow_minus$"summit_start"+1
   region_df_narrow_minus <- select(region_df_narrow_minus, -peak)
   #
   region_df<-rbind(region_df_broad_plus,region_df_broad_minus,region_df_narrow_plus,region_df_narrow_minus)
  }
  chr_lvs<-c(paste0("chr",seq(1,22)),"chrX")
  region_df<-region_df[region_df$chr%in%chr_lvs,]
  #
  region_df <- region_df %>%
  group_by(rlsample, peak_type) %>%
  mutate(nu = row_number()) %>%
  ungroup() %>%
  mutate(peak_name = paste(rlsample, peak_type, nu, sep = "_"))%>%
  dplyr::select(chr, start, end, peak_name, rlsample, peak_type, strand,summit_start,summit_end)
  #
  region_gr<-makeGRangesFromDataFrame(region_df, 
                                      keep.extra.columns = TRUE,
                                      ignore.strand = FALSE,
                                      starts.in.df.are.0based = TRUE)
  region_gr_ls[[rlsample]]<-region_gr
  counter<-counter+1
}

saveRDS(region_gr_ls,file = "/media/user/hard_disk3/DeepRloop_proj/Preprocessing/DeepRloop_rawpeak/region_gr_ls.rds")


# run only ONE time!
# D:\workdir\Deep_Rloop_revision\Restriction_enzyme_sites
# https://tools.neb.com/~posfai/TheoFrag/BEDfiles.html
library("dplyr")
chr_lvs<-c(paste0("chr",seq(1,22)),"chrX")
Res_enzy_region_loc<-"/media/user/hard_disk3/DeepRloop_proj/down_ana/Restriction_enzyme_sites/"
sel_res_enzy<-c("HindIII","ApoI EcoRI","BsrGI","XbaI","SspI","EcoRV","MboI","AluI","DdeI","MseI","MspI")
Res_enzy_site_gr_ls<-GRangesList()
for(chr in chr_lvs){
  print(chr)
  Res_enzy_site_region<-data.table::fread(file.path(Res_enzy_region_loc,paste0(chr,".nsites.dat")),sep = "\t",nThread = 2)%>%as.data.frame()
  colnames(Res_enzy_site_region)<-c("chr","start","end","res_enzy")
  Res_enzy_site_region<-Res_enzy_site_region[Res_enzy_site_region$res_enzy%in%sel_res_enzy,]
  Res_enzy_site_gr<-makeGRangesFromDataFrame(df = Res_enzy_site_region,keep.extra.columns = T,starts.in.df.are.0based = T)
  Res_enzy_site_gr <- resize(Res_enzy_site_gr, width = 101, fix = "center") 
  Res_enzy_site_gr_ls[[chr]]<-Res_enzy_site_gr
  gc()
  }
Res_enzy_site_gr_all<-unlist(Res_enzy_site_gr_ls)

saveRDS(Res_enzy_site_gr_all,file = file.path(Res_enzy_region_loc,"Res_enzy_site_gr_all.rds"))






# main func
get_peak_sta<-function(sample_meta,region_gr,res_enzy_gr,condition,out_loc){
  set.seed(2025)
    if(condition=="condition1"){
        sel_seq_modes<-c("DRIPc","DRIPc-HBD","R-ChIP","RDIP","RLCnT-HBD","RR-ChIP","sDRIP","ssDRIP")
        check_strand=TRUE
    }else if(condition=="condition2"){
        sel_seq_modes<-c("DRIP")
        check_strand=FALSE
    }else if(condition=="condition3"){
        sel_seq_modes<-c("DRIP")
        peak_widths_lower=100
        peak_widths_upper=639
        check_strand=FALSE
    }
    #
    data_meta_sel<-subset(sample_meta,mode%in%sel_seq_modes&(!tissue%in%c("JURKAT","HT1080")))
    region_gr_sel<-subset(region_gr,rlsample%in%data_meta_sel$rlsample)
    if(condition=="condition3"){
      region_gr_sel<-region_gr_sel[width(region_gr_sel)>=peak_widths_lower&width(region_gr_sel)<=peak_widths_upper]
    }
    
    if(condition%in%c("condition2","condition3")){
      region_gr_sel_narrow<-region_gr_sel[region_gr_sel$peak_type=="narrow",]  
    }else if(condition=="condition1"){
      region_gr_sel_narrow<-region_gr_sel[region_gr_sel$peak_type%in%c("narrow_plus","narrow_minus"),]  
    }
    
    
    ### 1.raw peak len
    peak_lens_df<-as.data.frame(cbind(mcols(region_gr_sel),width(region_gr_sel)))
    colnames(peak_lens_df)[ncol(peak_lens_df)]<-"peak_lens"
    rownames(peak_lens_df)<-NULL
    peak_lens_df$peak_type_2<-str_extract(peak_lens_df$peak_type,"narrow|broad")

    
    # 1. para
    bin_w <- 100  
    cutoff  <- 1500 
    # 2. ≤3000:normal, >3000 labeled as ">3000"
    df <- peak_lens_df %>%
      mutate(bin_lbl = if_else(
        peak_lens >= cutoff,
        paste0(">=",cutoff),                                
        sprintf("%d",(floor(peak_lens / bin_w) * bin_w))  
      ))
    
    # 3. count
    plot_df <- df %>%
      group_by(peak_type_2, bin_lbl) %>%  
      tally() %>%                   
      ungroup()
    
    # 4. turn bin_lbl to factor
    lv1<-as.character(sort(as.numeric(unique(plot_df$bin_lbl)[!unique(plot_df$bin_lbl) %in% paste0(">=",cutoff)])))
    plot_df <- plot_df %>%
      mutate(bin_lbl = factor(bin_lbl,
                              levels = c(lv1, paste0(">=",cutoff))))
    plot_df$count_k<-plot_df$n/1000
    # 5. plot
    max_limit<-max(plot_df$count_k)+100
    p1<-ggplot(plot_df, aes(x = bin_lbl, y = count_k, fill = peak_type_2)) +
      geom_col(width = 0.7, colour = "white",position = "dodge") +
      scale_y_continuous(
        name     = "Peak count (×10^3)",          
        limits   = c(0, max_limit),     
        breaks   = seq(0, max_limit, 100),  
        labels   = scales::comma      
      )+
      labs(x = "peak_len") +
      theme_classic(base_size = 14)
      ggsave(file.path(out_loc,condition,"raw_peak_lens_distri.pdf"),p1,height = 6,width = 9)
    
      
      
      ### 2.distribution of raw peaks
      require(TxDb.Hsapiens.UCSC.hg38.knownGene)
      txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
      set.seed(2025)
      peakAnno <- annotatePeak(peak = region_gr_sel_narrow,
                               sameStrand = check_strand,
                               annoDb="org.Hs.eg.db",
                               TxDb = txdb,
                               tssRegion = c(-1000,1000))
      pdf(file = file.path(out_loc,condition,"raw_peak_anno.pdf"),width = 8,height = 6)
      plotAnnoPie(peakAnno)
      dev.off()
      
      
      
      #### 3.distribution of merged peaks
      peak_merging_loc<-"/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/each_mode/"
      files <- list.files(
        path      = peak_merging_loc,
        recursive = TRUE,
        pattern   = "\\.fwp\\.filter\\.non_overlapping\\.bed$",full.names = T)
      files <- files[ !grepl("All_Samples\\.fwp\\.filter\\.non_overlapping\\.bed$", files) ]
      all_merged_peaks_meta <- data.frame(merged_peak_loc = files)
      meta_ls<-lapply(str_split(string = all_merged_peaks_meta$merged_peak_loc,pattern = "\\/"),FUN = function(x){
        seq_mode<-x[10]
        peak_type<-x[12]
        seq_lens<-str_extract(string = x[13],pattern = "\\d+bps")
        sample_group<-x[14]
        tissue<-unlist(str_split(string = sample_group,pattern = "__"))[4]
        c(seq_mode,peak_type,seq_lens,sample_group,tissue)
      })
      #
      all_merged_peaks_meta$"seq_mode"<-unlist(lapply(meta_ls, function(x){x[1]}))
      all_merged_peaks_meta$"peak_type"<-unlist(lapply(meta_ls, function(x){x[2]}))
      all_merged_peaks_meta$"seq_lens"<-unlist(lapply(meta_ls, function(x){x[3]}))
      all_merged_peaks_meta$"sample_group"<-unlist(lapply(meta_ls, function(x){x[4]}))
      all_merged_peaks_meta$"tissue"<-unlist(lapply(meta_ls, function(x){x[5]}))
      #
      if(condition=="condition1"){
        merged_peaks_meta_sel<-subset(all_merged_peaks_meta,(seq_mode%in%sel_seq_modes)&(peak_type=="narrow_strand_all")&(seq_lens=="1201bps")&(!tissue%in%c("JURKAT","HT1080")))
      }else if(condition=="condition2"){
        merged_peaks_meta_sel<-subset(all_merged_peaks_meta,(seq_mode%in%sel_seq_modes)&(peak_type=="narrow_all")&(seq_lens=="4801bps")&(!tissue%in%c("JURKAT","HT1080")))
      }else if(condition=="condition3"){
        merged_peaks_meta_sel<-subset(all_merged_peaks_meta,(seq_mode%in%sel_seq_modes)&(peak_type=="narrow_strict_all")&(seq_lens=="639bps")&(!tissue%in%c("JURKAT","HT1080")))
      }
      merged_peaks_gr_ls<-GRangesList()
      counter<-1
      for(i in merged_peaks_meta_sel$sample_group){
        print(paste0(counter,"/",length(merged_peaks_meta_sel$sample_group)))
        merged_peak_loc<-merged_peaks_meta_sel[merged_peaks_meta_sel$sample_group==i,"merged_peak_loc"]
        region_df<-read.table(merged_peak_loc,header = F,sep = "\t",check.names = F)
        colnames(region_df)<-c("chr","start","end","name","score","strand")
        chr_lvs<-c(paste0("chr",seq(1,22)),"chrX")
        region_df<-region_df[region_df$chr%in%chr_lvs,]
        region_gr<-makeGRangesFromDataFrame(region_df,keep.extra.columns = T,starts.in.df.are.0based = T)
        merged_peaks_gr_ls[[i]]<-region_gr
        counter<-counter+1
      }
      merged_peaks_gr<-unlist(merged_peaks_gr_ls)
      names(merged_peaks_gr)<-merged_peaks_gr$peak_name
      #
      require(TxDb.Hsapiens.UCSC.hg38.knownGene)
      txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
      set.seed(2025)
      merged_peaks_Anno <- annotatePeak(peak = merged_peaks_gr,
                                        sameStrand = check_strand,
                                        annoDb="org.Hs.eg.db",
                                        TxDb = txdb,
                                        tssRegion = c(-1000,1000))
      pdf(file = file.path(out_loc,condition,"merged_peak_anno.pdf"),width = 8,height = 6)
      plotAnnoPie(merged_peaks_Anno)
      dev.off()
      
      
  
      ### 4.distribution of processed peaks
      if(condition=="condition1"){
        processed_peak_file<-"/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition1/merging_ratio_0.8/1201bps/data_sets_meta.txt"
      }else if(condition=="condition2"){
        processed_peak_file<-"/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition2/merging_ratio_0.2/4801bps/data_sets_meta.txt"
      }else if(condition=="condition3"){
        processed_peak_file<-"/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition3/merging_ratio_0.8/639bps/data_sets_meta.txt"
      }
      data_set<-data.table::fread(processed_peak_file,sep = "\t",header = T,nThread = 4)
      data_set<-data_set[,c("seqnames","start","end","name","strand","dataset_1")]
      data_set<-data_set[data_set$dataset_1=="train"&(grepl(pattern = "pos",data_set$name))]
      processed_gr<-makeGRangesFromDataFrame(data_set, 
                                             keep.extra.columns = TRUE,
                                             ignore.strand = FALSE,
                                             starts.in.df.are.0based = TRUE)
      names(processed_gr)<-processed_gr$name
      set.seed(2025)
      processed_peakAnno <- annotatePeak(peak = processed_gr,
                                         sameStrand = check_strand,
                                         annoDb="org.Hs.eg.db",
                                         TxDb = txdb,
                                         tssRegion = c(-1000,1000))
      pdf(file = file.path(out_loc,condition,"processed_peak_anno.pdf"),width = 8,height = 6)
      plotAnnoPie(processed_peakAnno)
      dev.off()
      
      
      ### 5.Peak summit–restriction site permutation test
      library(regioneR)
      peak_summit_gr<-region_gr_sel
      start(peak_summit_gr)<-peak_summit_gr$summit_start
      end(peak_summit_gr)<-peak_summit_gr$summit_end
      # 
      peak_summit_gr <- resize(peak_summit_gr, width = 101, fix = "center")
      #
      df1_merged <- left_join(as.data.frame(mcols(peak_summit_gr)), data_meta_sel[, c("rlsample", "mode")], by = "rlsample")
      mcols(peak_summit_gr)<-df1_merged 
      set.seed(2025)
      
        DRIPc_enzy<-c("BsrGI","ApoI EcoRI","HindIII","SspI","XbaI")
        RDIP_enzy<-"EcoRV"
        ssDRIP_enzy<-c("MboI","AluI","DdeI","MseI")
        DRIP_enzy<-c("HindIII","EcoRI","BsrGI","XbaI","SspI")
      
      for(seq_mode in unique(peak_summit_gr$mode)){
        #
        library(parallel)
        options(mc.cores = 8)
        library(BiocParallel)
        register(MulticoreParam(workers = 8))
        #
        print(seq_mode)
        if(seq_mode %in% c("sDRIP","MapR","R-ChIP","RLCnT-HBD","RLCnT-S96","qDRIP","RNH-CnR","DRIPc-HBD","RR-ChIP","DRNA")){
          print("skipping!")
        }else{
          region_gr_mode<-peak_summit_gr[peak_summit_gr$mode==seq_mode]
          if(seq_mode=="DRIP"){
            res_enzy_gr_sel<-res_enzy_gr[res_enzy_gr$res_enzy%in%DRIP_enzy]
          }else if (seq_mode=="DRIPc"){
            res_enzy_gr_sel<-res_enzy_gr[res_enzy_gr$res_enzy%in%DRIPc_enzy]
          }else if (seq_mode=="RDIP"){
            res_enzy_gr_sel<-res_enzy_gr[res_enzy_gr$res_enzy%in%RDIP_enzy]
          }else if (seq_mode=="ssDRIP"){
            res_enzy_gr_sel<-res_enzy_gr[res_enzy_gr$res_enzy%in%ssDRIP_enzy]
          }
          # down-sampling
          idx1<-sample(length(peak_summit_gr), min(length(peak_summit_gr), 100000))
          idx2<-sample(length(res_enzy_gr_sel), min(length(peak_summit_gr), 100000))
          peak_summit_gr<-peak_summit_gr[idx1]
          res_enzy_gr_sel<-res_enzy_gr_sel[idx2]
          #

          genome <- filterChromosomes(getGenome("hg38"),keep.chr=c(paste0("chr",seq(1,22)),"chrX"))
          set.seed(2025)
          pt_peak_vs_res_enzy <- overlapPermTest(A=peak_summit_gr, B=res_enzy_gr_sel, ntimes=100, genome=genome,force.parallel=TRUE,verbose=TRUE,mc.cores=8)
          dir.create(file.path(out_loc,condition),recursive = T)
          pdf(file = file.path(out_loc,condition,paste0(seq_mode,"_pt_peak_vs_enzy.pdf")),width = 10,height = 8)
          plot(pt_peak_vs_res_enzy) 
          dev.off()
          gc()
        }
      }
}



out_loc<-"/media/user/hard_disk3/DeepRloop_proj/down_ana/data_sets_sta/pics/"
region_gr_ls<-readRDS("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/DeepRloop_rawpeak/region_gr_ls.rds")
region_gr<-unlist(region_gr_ls)
names(region_gr)<-region_gr$peak_name
res_enzy_gr<-readRDS("/media/user/hard_disk3/DeepRloop_proj/down_ana/Restriction_enzyme_sites/Res_enzy_site_gr_all.rds")
#
sample_meta<-read.csv("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/final_sample_meta_fil.csv")
get_peak_sta(sample_meta<-sample_meta,res_enzy_gr=res_enzy_gr,region_gr = region_gr,condition = "condition1",out_loc = out_loc)
#get_peak_sta(sample_meta<-sample_meta,res_enzy_gr=res_enzy_gr,region_gr = region_gr,condition = "condition2",out_loc = out_loc)
get_peak_sta(sample_meta<-sample_meta,res_enzy_gr=res_enzy_gr,region_gr = region_gr,condition = "condition3",out_loc = out_loc)

# /media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/mk_summit.R :why 639bps