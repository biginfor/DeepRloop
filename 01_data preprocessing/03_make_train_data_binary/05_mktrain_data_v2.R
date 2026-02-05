library(GenomicRanges)
library(BSgenome.Hsapiens.UCSC.hg38)
library(Biostrings)
library(rtracklayer)
library("data.table")
library("dplyr")
library("ggplot2")
library(patchwork)

# Remove low-quality regions from the genome
Excluded_regions_ls<-GRangesList()
all_problematic_regions<-read.table('/home/user/exten_data/DSB/DSB_datasets/black_list/all_problematic_regions.bed',col.names = c("chr","start","end"),check.names = F)
all_problematic_regions_gr<-makeGRangesFromDataFrame(all_problematic_regions, 
                                                     keep.extra.columns = TRUE,
                                                     ignore.strand = TRUE,
                                                     starts.in.df.are.0based = TRUE)
Excluded_regions_ls[['all_problematic_regions']]<-all_problematic_regions_gr
Excluded_regions_gr<-IRanges::reduce(unlist(Excluded_regions_ls))
#
chr_lvs<-c(paste0("chr",seq(1,22)),"chrX")
precompute_gc_bins <- function(genome = BSgenome.Hsapiens.UCSC.hg38, bin_width = 151,overlap_ratio=0.2) {
  chrom_lengths <- seqlengths(genome)
  chrom_lengths <- chrom_lengths[!is.na(chrom_lengths)]
  chrom_lengths <- chrom_lengths[names(chrom_lengths)%in%chr_lvs]
  
  # whole-genome bins
  bins <- tileGenome(chrom_lengths, tilewidth = bin_width, cut.last.tile.in.chrom = TRUE)
  
  # dropout low-quality bins
  overlaps<-findOverlaps(query = bins,subject = Excluded_regions_gr,minoverlap = overlap_ratio*bin_width,ignore.strand=TRUE)
  bins_fil<-bins[-overlaps@from]
  
  # GC-content of each bin
  seqs <- getSeq(genome, bins_fil)
  gc_ <- letterFrequency(seqs, "GC", as.prob = TRUE)[,1]
  
  # index
  mcols(bins_fil)$gc<-gc_
  return(bins_fil)
}
# 
widths<-c(151,301,601,1201,2401,4801,823,639)
for(width_ in widths){
  print(paste0("processing width of ", width_))
  gc_bins<-precompute_gc_bins(bin_width = width_,overlap_ratio = 0.2) 
  saveRDS(gc_bins,paste0("/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/ref_genome/hg38/gc_bins_",width_,"bps.rds"))
}
#

# 
all_peaks_meta<-read.table("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/all_peaks_merging_meta.txt",sep = "\t",header = T,check.names = F)
for(seq_len_ in c("151bps","301bps","601bps","1201bps","2401bps","4801bps","823bps","639bps")){
  print(seq_len_)
  all_peaks_meta_sel<-all_peaks_meta[all_peaks_meta$peak_lens==seq_len_,]
  Rloop_regions_ls<-GRangesList()
  for(i in 1:nrow(all_peaks_meta_sel)){
    peak_loc<-all_peaks_meta_sel[i,"all_candidate_peaks"]
    data_set_id<-all_peaks_meta_sel[i,"model_id"]
    print(data_set_id)
    peak_tmp<-read.table(peak_loc,check.names = F)
    colnames(peak_tmp)<-c("chrom","chromStart","chromEnd","name","score","strand_")
    peak_tmp_gr<-makeGRangesFromDataFrame(peak_tmp, 
                                          keep.extra.columns = TRUE,
                                          ignore.strand = TRUE,
                                          starts.in.df.are.0based = TRUE)
    Rloop_regions_ls[[data_set_id]]<-peak_tmp_gr
  }
  Rloop_regions_gr<-IRanges::reduce(unlist(Rloop_regions_ls))
  saveRDS(Rloop_regions_gr,paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/Rloop_regions_gr/rl_regions_",seq_len_,".rds"))
}


###PART-II make training data
get_datasets<-function(pos_data_loc,out_loc,genome_gc_bins,overlap_ratio=0.2,strategy='chr_split',all_rl_regions){
  #
  if(is.character(pos_data_loc)&&grepl(pattern = "\\.rds$",x = pos_data_loc)){
    pos_data<-readRDS(pos_data_loc)
    if(!grepl("All_Samples",basename(pos_data_loc))){
      pos_data<-pos_data@rowRanges
    }
  }else{
    pos_data<-pos_data_loc
  }
  
  chr_lvs<-c(paste0("chr",seq(1,22)),"chrX")
  genome<-BSgenome.Hsapiens.UCSC.hg38
  #
  pos_data<-pos_data[seqnames(pos_data)%in%chr_lvs]
  seqlevels(pos_data)<-chr_lvs
  pos_seqs <- getSeq(x = genome,pos_data)
  pos_gc <- letterFrequency(pos_seqs, "GC", as.prob = TRUE)[,1]
  mcols(pos_data)$gc<-pos_gc
  
  # drop out positive GC-bins
  all_rl_regions<-readRDS(all_rl_regions)
  overlaps<-findOverlaps(query = all_rl_regions,subject = genome_gc_bins,minoverlap = overlap_ratio*width(pos_data)[1],ignore.strand=TRUE)
  gc_bins_fil<-genome_gc_bins[-overlaps@to]
  gc_bins_fil<-gc_bins_fil[gc_bins_fil$gc>=min(pos_data$gc)&gc_bins_fil$gc<=max(pos_data$gc)]
  
  # GC content distribution of positive regions
  pos_gc_breaks <- seq(min(pos_gc), max(pos_gc), length.out = 50) # interval
  pos_gc_counts <- hist(pos_gc, breaks = pos_gc_breaks, plot = FALSE)$counts # frequency
  neg_gc<- numeric(0) 
  sel_neg_idx<-numeric(0)
  #
  #hist_pics_ls<-list()
  hist_data_ls<-list()
  for (i in 1:length(pos_gc_counts)) {
    #print(i)
    if (pos_gc_counts[i] > 0) {
      pool_idx<-which(gc_bins_fil$gc > pos_gc_breaks[i] & gc_bins_fil$gc <= pos_gc_breaks[i + 1])
      if(length(pool_idx)>0){
        set.seed(2)
        neg_in_interval <- gc_bins_fil$gc[pool_idx]
        sel_size<-pos_gc_counts[i]
        if(sel_size>length(pool_idx)){
          sel_size<-length(pool_idx) 
          print(paste0("insufficient neg region ",i))
        }
        sel_idx_local<-sample(1:length(pool_idx), size = sel_size, replace = FALSE)
        neg_gc <- c(neg_gc, neg_in_interval[sel_idx_local])
        
        sel_idx_global<-pool_idx[sel_idx_local]
        sel_neg_idx<-c(sel_neg_idx,sel_idx_global)
      }else{
        print(paste0("no neg region in chunk ",i))  
      }
    }
  }
  ks_test <- ks.test(pos_gc, neg_gc)
  #
  print(paste0("ks test p-value: ",ks_test$p.value))
  if(ks_test$p.value<=0.05){
    print("Inconsistent GC distribution of positive and negative sample data")
  }else{
    print("Positive and negative samples have consistent GC distribution")
  }
  
  # # histogram
  # p1 <- ggplot(data.frame(gc_content=pos_gc),aes(x=gc_content)) +
  #   geom_histogram(breaks=pos_gc_breaks, fill = "red", color = "black") +
  #   labs(title = "Histogram of pos data GC", x = "GC content", y = "Frequency") +
  #   theme_minimal()+ scale_x_continuous(limits = c(0, 1))
  # 
  # 
  # p2 <- ggplot(data.frame(gc_content=neg_gc),aes(x=gc_content)) +
  #   geom_histogram(breaks=pos_gc_breaks, fill = "blue", color = "black") +
  #   labs(title = "Histogram of neg data GC", x = "GC content", y = "Frequency") +
  #   theme_minimal()+ scale_x_continuous(limits = c(0, 1))
  # p<-p1+p2
  # hist_pics_ls[[paste0("width_",width(pos_data)[1])]]<-p
  max_len <- max(length(pos_gc), length(neg_gc))
  length(pos_gc) <- max_len
  length(neg_gc) <- max_len
  hist_data_ls[[paste0("width_",width(pos_data)[1])]][['pos_neg_gc']]<-data.frame(pos_gc_content=pos_gc,neg_gc_content=neg_gc)
  #
  neg_data<-gc_bins_fil[sel_neg_idx]
  mcols(neg_data)$"name"<-paste0("neg_seq_",seq_along(neg_data))
  # saveRDS(neg_data,paste0(out_loc,"/neg_data.rds"))
  export.bed(neg_data, paste0(out_loc,"/neg_data.bed"))
  # make datasets
  conda_env <- "/home/user/Workdir/software/anaconda/condabin/conda run -n bwamem2 "
  hg38_fa<-"/home/user/exten_data/DSB/DSB_datasets/ref_genome/hg38/bwa-mem2/hg38.fa"
  mcols(pos_data)$"label"<-1
  mcols(neg_data)$"label"<-0
  data_sets<-c(pos_data[,c("name","label")],neg_data[,c("name","label")])%>%as.data.frame()
  set.seed(2)
  if(strategy=='all_split'){
    train_ratio<-0.6;train_idx<-sample(seq_along(data_sets),size = train_ratio*length(data_sets))
    valid_ratio<-0.2;valid_idx<-sample(seq_along(data_sets)[-train_idx],size = valid_ratio*length(data_sets))
    test_idx<-seq_along(data_sets)[-c(train_idx,valid_idx)] 
    data_sets$"data_set"<-NA
    data_sets$"data_set"[train_idx]<-"train"
    data_sets$"data_set"[valid_idx]<-"valid"
    data_sets$"data_set"[test_idx]<-"test"
  }else if(strategy=='chr_split'){
    chr_lv<-levels(data_sets$seqnames)
    data_sets_split<-matrix(data = NA,nrow = nrow(data_sets),ncol = length(chr_lv)-1)
    colnames(data_sets_split)<-paste0('dataset_',seq_len(length(chr_lv)-1))
    test_chr<-names(sort(table(data_sets$seqnames)))[ceiling(median(seq_along(chr_lv)))]
    train_val_chr<-sort(chr_lv[!chr_lv%in%c(test_chr)])
    for(i in seq_len(ncol(data_sets_split))){
      valid_chr<-train_val_chr[i]
      train_chr<-train_val_chr[!train_val_chr%in%valid_chr]
      data_sets_split[,i]<-as.character(plyr::mapvalues(x = data_sets$seqnames,from = c(test_chr,valid_chr,train_chr),to =c("test","valid",rep("train",length(train_chr)))))
    }
    data_sets<-cbind(data_sets,data_sets_split)%>%as.data.frame()
  }
  data_sets<-makeGRangesFromDataFrame(data_sets,keep.extra.columns = T,starts.in.df.are.0based = FALSE,ignore.strand = FALSE)
  bed_file<-paste0(out_loc,"/data_sets.bed")
  export.bed(object = data_sets,con = bed_file)
  
  write.table(as.data.frame(data_sets),paste0(out_loc,"/data_sets_meta.txt"),sep = "\t",col.names = T,row.names = F,quote = F)
  bash_get_fa<-paste(conda_env,"bedtools getfasta -s -fi",hg38_fa,"-bed",bed_file,"-fo",paste0(out_loc,"/data_sets.fa"),sep = " ") 
  system(bash_get_fa,wait =T, timeout=3600) 
  gc()
  return(hist_data_ls)
}

#
all_peaks_meta<-read.table("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/all_peaks_merging_meta.txt",sep = "\t",header = T,check.names = F)

widths<-c("151bps","301bps","601bps","1201bps","2401bps","4801bps")
all_hist_ls<-list()
for(peak_width in widths){
  print(peak_width)
  all_peaks_meta_sel<-all_peaks_meta[all_peaks_meta$peak_lens==peak_width,]
  gc_bins<-readRDS(paste0("/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/ref_genome/hg38/gc_bins_",peak_width,".rds"))
  all_rl_regions<-paste0("/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/Rloop_regions_gr/rl_regions_",peak_width,".rds")
  overlap_ratio<-0.2
  for(i in 1:nrow(all_peaks_meta_sel)){
    model_id<-all_peaks_meta_sel[i,'model_id']
    print(model_id)
    peak_loc<-all_peaks_meta_sel[i,'all_candidate_peaks']
    peak_loc<-read.table(peak_loc,header = F,sep = "\t",check.names = F)%>%as.data.frame()
    colnames(peak_loc)<-c("chrom","chromStart","chromEnd","name","score","strand")
    peak_loc<-makeGRangesFromDataFrame(peak_loc,keep.extra.columns = T,ignore.strand = FALSE,starts.in.df.are.0based = T)
    dataset_out_loc<-paste0("/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v3/",peak_width,"/",model_id)
    if(!dir.exists(dataset_out_loc)){dir.create(dataset_out_loc,recursive = T)}
    all_hist_ls[[model_id]]<-get_datasets(pos_data_loc = peak_loc,out_loc = dataset_out_loc,genome_gc_bins = gc_bins,overlap_ratio = overlap_ratio,strategy = "chr_split",all_rl_regions = all_rl_regions)
  }
}

gc_df_ls<-list()
for(i in names(all_hist_ls)){
  tmp<-all_hist_ls[[i]][[1]][[1]]
  tmp$"data_set_id"<-i
  gc_df_ls[[i]]<-tmp
}
library("rlist")
gc_df<-list.rbind(gc_df_ls)
rownames(gc_df)<-NULL