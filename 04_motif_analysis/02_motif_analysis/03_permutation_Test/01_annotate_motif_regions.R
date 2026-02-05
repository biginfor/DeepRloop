library(GenomicRanges)
library(BSgenome.Hsapiens.UCSC.hg38)  
library(Biostrings)
library("dplyr")
library("stringr")
library("rtracklayer")
library(tidyverse)
library(ChIPseeker)
library(GenomicFeatures)
library(rtracklayer)
library(regioneR)
library(rGREAT)
#
get_seq_loc<-function(motif_fasta,test_seq_loc,ext_len,sampler_nu=1000){
  test_headers <- read.csv(test_seq_loc)
  test_headers <- test_headers$pos
  res<-list()
  fafile<-read.table(motif_fasta)
  odd_rows = fafile[seq(1,nrow(fafile),by=2),]
  even_rows = fafile[seq(2,nrow(fafile),by=2),]
  fafile<-cbind(odd_rows,even_rows)
  colnames(fafile)<-c("ID","Seq")
  fafile<-as.data.frame(fafile)
  fafile$"ID"<-gsub(pattern = ">",replacement = "",x = fafile$"ID")
  fafile<-separate(data = fafile, col = ID, into = c("seq_no", "loc_no"), sep = "_")
  # 
  fafile$seq_no<-as.numeric(fafile$seq_no)+1
  fafile$loc_no<-as.numeric(fafile$loc_no)+1
  #
  fafile$"chr_region"<-test_headers[fafile$seq_no]
  fafile$"chr_region_bk"<-fafile$"chr_region"
  fafile<-fafile %>% 
      extract(chr_region_bk,
              into      = c("chr", "chr_start", "chr_end", "strand"),
              regex     = "^(chr[0-9A-Za-z]+):(\\d+)-(\\d+)\\(([+*.-])\\)$",
              convert   = TRUE)
  fafile$chr_start<-as.numeric(fafile$chr_start)
  fafile$chr_end<-as.numeric(fafile$chr_end)
  # check
  # tmp_gr<-makeGRangesFromDataFrame(df = fafile,keep.extra.columns = T,starts.in.df.are.0based = T)
  # tmp_seqs<-getSeq(x = BSgenome.Hsapiens.UCSC.hg38,tmp_gr)
  # gregexpr("AGAATTTAT", tmp_seqs[1])
  #
  filter_length<-unique(nchar(fafile$Seq))
  #0-based
  fafile <- fafile %>% 
    mutate(
      seq_start = if_else(
        str_detect(strand, "^[+.].*"),          
        (loc_no - 4) + chr_start - 1,
        chr_end-(loc_no - 4)-filter_length+1,    
      )
    )
  fafile$seq_end<-fafile$seq_start+filter_length
  # check
  # getSeq(x=BSgenome.Hsapiens.UCSC.hg38,GRanges(seqnames = "chr8",ranges = IRanges(start = 8377103+1,end = 8377112),strand = "+"))
  # getSeq(x=BSgenome.Hsapiens.UCSC.hg38,GRanges(seqnames = "chr8",ranges = IRanges(start = 1870507+1,end = 1870516),strand = "-"))
  # test_gr<-makeGRangesFromDataFrame(fafile,keep.extra.columns = T,starts.in.df.are.0based = T,seqnames.field = "chr",start.field = "seq_start",end.field = "seq_end")
  # getSeq(x=BSgenome.Hsapiens.UCSC.hg38,test_gr)
  grangeobj<-makeGRangesFromDataFrame(fafile,keep.extra.columns = T,starts.in.df.are.0based = T,seqnames.field = "chr",start.field = "seq_start",end.field = "seq_end",ignore.strand = F)
  GenomeInfoDb::seqlevels(grangeobj) <- c(paste0("chr",seq(1,22)),"chrX")
  #
  gr_ext <- resize(grangeobj, width = ext_len, fix = "center")
  #
  res[[1]]<-fafile
  set.seed(2025)
  #
  idx <- if (length(grangeobj) > sampler_nu)
    sample(seq_along(grangeobj), sampler_nu)   
  else
    seq_along(grangeobj)                       
  
  grangeobj<-grangeobj[idx]
  gr_ext<-gr_ext[idx]
  res[[2]]<-sort(grangeobj)
  res[[3]]<-gr_ext
  names(res)<-c("motif_loc_df","motif_loc_gr","motif_loc_gr_ext")
  return(res)
}


best_motif_meta_file<-"/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/condition_1_3_best_motifs/motif_cluster_tab.tsv"
best_motif_meta<-read.table(best_motif_meta_file,header = T,sep = "\t")
best_motif_long <- best_motif_meta %>%               
  dplyr::mutate(item = str_split(items, ",")) %>%   
  tidyr::unnest(item) %>%              
  dplyr::select(cluster_name,ranks,item)            

best_motif_long$"condition"<-gsub(pattern = "_",replacement = "",str_extract(best_motif_long$item,pattern = "condition_\\d+"))
best_motif_long$"filter"<-str_extract(best_motif_long$item,pattern = "filter\\d+")
motif_gr_list<-list()
for(i in unique(best_motif_long$ranks)[1:10]){
  print(paste0("rank_",i))
  tmp<-best_motif_long[best_motif_long$ranks==i,]
  for(j in seq_len(nrow(tmp))){
    condition<-as.character(tmp[j,"condition"])
    filter<-as.character(tmp[j,"filter"])
    print(filter)
    motif_fasta_loc<-file.path("/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/",condition,"/motif_annotation/motifs/",paste0(filter,"_logo.fa"))
    test_seq_loc<-file.path("/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/",condition,"test_peak_loc.csv")
    gr_200<-get_seq_loc(motif_fasta = motif_fasta_loc,test_seq_loc = test_seq_loc,ext_len = 200,sampler_nu = 5000)
    gr_30<-get_seq_loc(motif_fasta = motif_fasta_loc,test_seq_loc = test_seq_loc,ext_len = 30,sampler_nu = 5000)
    motif_gr_list[[paste0("rank_",i)]][[paste(condition,filter,sep = "_")]][["gr_200"]]<-gr_200$motif_loc_gr_ext
    motif_gr_list[[paste0("rank_",i)]][[paste(condition,filter,sep = "_")]][["gr_30"]]<-gr_30$motif_loc_gr_ext
  }
}
saveRDS(motif_gr_list,file = "/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/condition_1_3_best_motifs/best_motifs_gr_ext.rds")


# RepeatMasker 200bps
# non-B DNA 30bps


# 1.Repeat Regions 200bps
rmsk_region<-data.table::fread("/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/motifs_anno/anno_db/rmsk.txt",nThread = 2,sep = "\t")
colnames(rmsk_region)<-c("bin","swScore","milliDiv","milliDel","milliIns","genoName","genoStart","genoEnd","genoLeft","strand","repName","repClass","repFamily","repStart","repEnd","repLeft","id")
rmsk_gr<-makeGRangesFromDataFrame(rmsk_region,keep.extra.columns = T,starts.in.df.are.0based = T,seqnames.field = "genoName",start.field = "genoStart",end.field = "genoEnd",strand.field ="strand",ignore.strand = F )
chroms <- paste0("chr", c(1:22, "X"))
keepStd <- function(gr) keepSeqlevels(gr, chroms, pruning.mode="coarse")
rmsk_gr <- keepStd(rmsk_gr)
saveRDS(rmsk_gr,file = "/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/motifs_anno/anno_db/rmsk_regions_gr.rds")

# 2.non-B DNA Motif 30bps
nonB_motif_loc<-"/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/motifs_anno/anno_db/nonBDNA/nonB_motif_tsv/"
nonB_motifs<-list.files(nonB_motif_loc,full.names = T)
grl <- lapply(nonB_motifs, function(f) {
  chroms <- paste0("chr", c(1:22, "X"))
  print(f)
  tmp  <- basename(f)
  chr  <- str_split(tmp, "_|\\.", simplify = TRUE)[1]
  if (!chr %in% chroms) return(NULL)
  df   <- read.table(f, sep = "\t", header = TRUE)
  gr   <- makeGRangesFromDataFrame(df, keep.extra.columns = TRUE,
                                   starts.in.df.are.0based = TRUE,
                                   seqnames.field = "Sequence_name",
                                   start.field = "Start",
                                   end.field   = "Stop",
                                   strand.field = "Strand")
  gr
})

grl<-grl[lengths(grl) > 0]
nonB_motifs_ls <- GRangesList(grl)
nonB_motifs_gr<-unlist(nonB_motifs_ls)
nonB_motifs_ls_by_type <- GRangesList(split(nonB_motifs_gr, mcols(nonB_motifs_gr)$Type))
saveRDS(nonB_motifs_ls_by_type,file = "/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/motifs_anno/anno_db/nonB_regions_gr.rds")




library(parallel)
options(mc.cores = 8)
library(BiocParallel)
register(MulticoreParam(workers = 8))

get_permu_test_res<-function(res_loc,motif_gr_list,rmsk_gr,nonB_gr_ls){
  genome <- filterChromosomes(getGenome("hg38"),keep.chr=c(paste0("chr",seq(1,22)),"chrX"))
  # 
  for(i in paste0("rank_",seq(1,10))){
    filter_name<-names(motif_gr_list[[i]])
    for( j in filter_name){
      print(i)
      print(j)
      # 1. rmsk
      motif_rmsk_loc<-file.path(res_loc,"motif_vs_rmsk",i,j)
      dir.create(motif_rmsk_loc,recursive = T)
      motif_200bps_gr<-motif_gr_list[[i]][[j]][["gr_200"]]
      if(!file.exists(file.path(motif_rmsk_loc,"pt_motif_rmsk_res.rds"))){
        set.seed(2025)
        pt_motif_rmsk<- overlapPermTest(A=motif_200bps_gr, B=rmsk_gr, ntimes=100, genome=genome,force.parallel=TRUE,verbose=TRUE,mc.cores=8)
        gc()
        saveRDS(pt_motif_rmsk,file = file.path(motif_rmsk_loc,"pt_motif_rmsk_res.rds"))
        # plot
        pdf(file = file.path(motif_rmsk_loc,"pt_motif_rmsk_res.pdf"),width = 10,height = 8)
        plot(pt_motif_rmsk, plotType="Tailed") 
        dev.off()
        # 2.nonB
        motif_30bps_gr<-motif_gr_list[[i]][[j]][["gr_30"]]
        lapply(names(nonB_gr_ls),function(x){
          motif_nonB_loc<-file.path(res_loc,"motif_vs_nonB",x,i,j)
          nonB_gr<-nonB_gr_ls[[x]]
          dir.create(motif_nonB_loc,recursive = T)
          set.seed(2025)
          pt_motif_nonB <- overlapPermTest(A=motif_30bps_gr, B=nonB_gr, ntimes=100, genome=genome,force.parallel=TRUE,verbose=TRUE,mc.cores=8)
          saveRDS(pt_motif_nonB,file = file.path(motif_nonB_loc,"pt_motif_nonB_res.rds"))
          pdf(file = file.path(motif_nonB_loc,"pt_motif_nonB_res.pdf"),width = 10,height = 8)
          plot(pt_motif_nonB) 
          dev.off()
        })
      }
      else{
        print("file exsited!")
      }
    }
  }  
}


rmsk_regions_gr<-readRDS("/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/motifs_anno/anno_db/rmsk_regions_gr.rds")
best_motifs_gr_ext<-readRDS("/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/condition_1_3_best_motifs/best_motifs_gr_ext.rds")
nonB_regions_gr<-readRDS("/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/motifs_anno/anno_db/nonB_regions_gr.rds")
get_permu_test_res(res_loc = "/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/motifs_anno/overlapPermTest_res/",motif_gr_list = best_motifs_gr_ext,rmsk_gr = rmsk_regions_gr,nonB_gr_ls = nonB_regions_gr)



# dot-plot
library("stringr")
library("gtools")
res_loc = "/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/motifs_anno/overlapPermTest_res/"
enrich_res_files<-list.files(res_loc,all.files = T,recursive = T,pattern = "\\.rds",full.names = T)
fields<-strsplit(enrich_res_files,split = "\\/")
enrich_pairs<-unlist(lapply(X = fields,FUN = function(x){
  tmp<-x[grepl("vs",x)]
  if(tmp=="motif_vs_nonB"){
    tmp<-x[which(x=="motif_vs_nonB")+1]
    tmp<-paste0("motif_vs_",tmp)
  }
  return(tmp)
  }))
motif_cluster_rank<-unlist(lapply(X = fields,FUN = function(x){x[grepl("rank_\\d+",x)]}))            
filter_name<-unlist(lapply(X = fields,FUN = function(x){x[grepl("condition\\d+_filter\\d+",x)]}))       
condition<-str_extract(filter_name,"condition\\d+")
enrich_file_meta<-data.frame(condition,filter_name,motif_cluster_rank,enrich_pairs,enrich_res_files)


p_value_vec<-c()
z_score_vec<-c()
for(i in 1:nrow(enrich_file_meta)){
  res<-readRDS(enrich_file_meta[i,"enrich_res_files"])
  p_value<-res$numOverlaps$pval
  z_score<-res$numOverlaps$zscore
  p_value_vec<-c(p_value_vec,p_value)
  z_score_vec<-c(z_score_vec,z_score)
}
enrich_file_meta$"p_value"<-p_value_vec
enrich_file_meta$"z_score"<-z_score_vec
enrich_file_meta$"-log(pvalue)"<- -log10(enrich_file_meta$p_value)
enrich_file_meta$"log(zscore)"<-sign(enrich_file_meta$z_score) * log10(abs(enrich_file_meta$z_score) + 1)
enrich_file_meta <- enrich_file_meta %>%
  mutate(size_plot = ifelse(p_value > 0.05, 0.001, -log10(p_value)))
#
enrich_file_meta$filter_name<-factor(enrich_file_meta$filter_name,levels = mixedsort(unique(enrich_file_meta$filter_name)))
enrich_file_meta$enrich_pairs<-factor(enrich_file_meta$enrich_pairs,levels = c(mixedsort(unique(enrich_file_meta$enrich_pairs[enrich_file_meta$enrich_pairs!="motif_vs_rmsk"])),"motif_vs_rmsk"))

p1<-ggplot(enrich_file_meta, aes(x = enrich_pairs, y = filter_name, color = `log(zscore)`, size = size_plot)) +
  geom_point() +
  scale_color_gradient2(low="blue", mid="white", high="red", midpoint=0) +
  scale_size_area(max_size = 2) +  
  theme(axis.text.x = element_text(angle=45, hjust=1)) +
  labs(color="Z-score", size="-log10(p-value)")+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


ggsave(filename = file.path(res_loc,"motif_enrich.pdf"),plot = p1,height = 12,width = 9)
