library(GenomicFeatures)
library(GenomicRanges)
library(rtracklayer)
library(BSgenome.Hsapiens.UCSC.hg38)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(regioneR)
library(rGREAT)


get_genome_region_test_data<-function(seg_length,out_loc){
  # DB
  txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
  
  # CHR
  chroms <- paste0("chr", c(1:22, "X"))
  keepStd <- function(gr) keepSeqlevels(gr, chroms, pruning.mode="coarse")
  
  # candidate regions
  genome_gr <- as(seqinfo(txdb), "GRanges")
  fiveUTR  <- fiveUTRsByTranscript(txdb, use.names=TRUE)
  threeUTR <- threeUTRsByTranscript(txdb, use.names=TRUE)
  exons    <- exons(txdb)
  introns  <- intronsByTranscript(txdb, use.names=TRUE)
  genes    <- genes(txdb)
  
  # promoter
  promoters_2kb <- promoters(txdb, upstream=1000, downstream=1000)
  
  # terminator
  terminators_2kb <- flank(genes, width=2000, start=FALSE)
  
  # Intergenic region
  intergenic <- GenomicRanges::setdiff(genome_gr, reduce(genes, ignore.strand=TRUE),ignore.strand=TRUE)
  
  # filter
  fiveUTR  <- keepStd(unlist(fiveUTR))
  threeUTR <- keepStd(unlist(threeUTR))
  introns  <- keepStd(unlist(introns))
  promoters_2kb <- keepStd(promoters_2kb)
  terminators_2kb <- keepStd(terminators_2kb)
  exons    <- keepStd(exons)
  intergenic <- keepStd(intergenic)
  
  # 
  make_center_windows <- function(gr, width=seg_length) {
    half <- floor(width/2)
    centers <- start(gr) + width(gr)/2
    centers <- round(centers)
    
    new_start <- centers - half
    new_end   <- centers + half
    
    GRanges(seqnames = seqnames(gr),
            ranges   = IRanges(new_start, new_end),
            strand   = strand(gr))
  }
  
  fiveUTR_w  <- make_center_windows(fiveUTR)
  threeUTR_w <- make_center_windows(threeUTR)
  exon_w     <- make_center_windows(exons)
  intron_w   <- make_center_windows(introns)
  promoter_w <- make_center_windows(promoters_2kb)
  terminator_w <- make_center_windows(terminators_2kb)
  intergenic_w <- make_center_windows(intergenic)
  
  # 
  trim_all <- function(gr) trim(gr)
  
  fiveUTR_w      <- trim_all(fiveUTR_w)
  threeUTR_w     <- trim_all(threeUTR_w)
  exon_w         <- trim_all(exon_w)
  intron_w       <- trim_all(intron_w)
  promoter_w     <- trim_all(promoter_w)
  terminator_w   <- trim_all(terminator_w)
  intergenic_w   <- trim_all(intergenic_w)
  
  # 
 keep_spe_len <- function(gr) gr[width(gr) == seg_length]
  
  #
  fiveUTR_w      <-keep_spe_len(fiveUTR_w)
  fiveUTR_w$"name"<-"UTR5"
  threeUTR_w     <-keep_spe_len(threeUTR_w)
  threeUTR_w$"name"<-"UTR3"
  exon_w         <-keep_spe_len(exon_w)
  exon_w$"name"<-"exonic"
  intron_w       <-keep_spe_len(intron_w)
  intron_w$"name"<-"intronic"
  promoter_w     <-keep_spe_len(promoter_w)
  promoter_w$"name"<-"promoter"
  terminator_w   <-keep_spe_len(terminator_w)
  terminator_w$"name"<-"terminator"
  intergenic_w   <-keep_spe_len(intergenic_w)
  intergenic_w$"name"<-"intergenic"
  
  # random selected seqs
  genome_gr_std<-keepStd(genome_gr)
  seqlengths=width(genome_gr_std)
  names(seqlengths)<-names(genome_gr_std)
  set.seed(2025)
  random_gr <- randomRegions(genome="hg38",nr=50000,seqlengths=seqlengths,width_fun=function(n){n=seg_length-1})
  random_gr_std<-keepStd(random_gr)
  random_gr_std$"name"<-"random_seqs"
  
  sample_fixed <- function(gr, n) {
    if (length(gr) >= n) {
      set.seed(2025)
      return(gr[sample(seq_along(gr), n)])
    } else {
      stop("Not enough segments")
    }
  }
  
  #
  min_n <- min(length(fiveUTR_w), length(threeUTR_w), length(exon_w),
               length(intron_w), length(promoter_w),
               length(terminator_w), length(intergenic_w))
  
  sel_nus<-18000
  set.seed(2025)
  gr_5utr_sel        <- sample_fixed(fiveUTR_w,sel_nus)
  gr_3utr_sel        <- sample_fixed(threeUTR_w,sel_nus)
  gr_exon_sel        <- sample_fixed(exon_w,sel_nus)
  gr_intron_sel      <- sample_fixed(intron_w,sel_nus)
  gr_promoter_sel    <- sample_fixed(promoter_w,sel_nus)
  gr_terminator_sel  <- sample_fixed(terminator_w,sel_nus)
  gr_intergenic_sel  <- sample_fixed(intergenic_w,sel_nus)
  gr_random_sel      <- sample_fixed(random_gr_std,sel_nus)
  
  #
  ALL_GR = c(gr_5utr_sel,gr_3utr_sel,gr_exon_sel,gr_intron_sel,gr_promoter_sel,gr_terminator_sel,gr_intergenic_sel,gr_random_sel)
  ALL_GR_meta<-as.data.frame(ALL_GR)
  # 0-based 
  ALL_GR_meta$start<-ALL_GR_meta$start-1
  out_loc<-paste0(out_loc,"/segment_len_",seg_length,"/")
  if(!dir.exists(out_loc)){dir.create(out_loc)}
  write.table(ALL_GR_meta,paste0(out_loc,"/data_sets_meta.txt"),sep = "\t",col.names = T,row.names = F,quote = F)
  bed_file<-paste0(out_loc,"/data_sets.bed")
  export.bed(object = ALL_GR,con = bed_file)
  conda_env <- "/home/user/Workdir/software/anaconda/condabin/conda run -n bwamem2 "
  hg38_fa<-"/home/user/exten_data/DSB/DSB_datasets/ref_genome/hg38/bwa-mem2/hg38.fa"
  bash_get_fa<-paste(conda_env,"bedtools getfasta -s -fi",hg38_fa,"-bed",bed_file,"-fo",paste0(out_loc,"/data_sets.fa"),sep = " ")
  system(bash_get_fa,wait =T, timeout=3600) 
}

out_loc<-"/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/genome_region_clean_data_v1/"

get_genome_region_test_data(seg_length = 1201,out_loc = out_loc)
get_genome_region_test_data(seg_length = 639,out_loc = out_loc)
