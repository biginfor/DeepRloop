library('data.table')
library("tidyr")
library("dplyr")
library("plyr")
library("stringr")
library("rlist")
library("tibble")
library("ggplot2")
library("ggpubr")
library(clusterProfiler)
#
get_cell_line_exp<-function(condition){
set.seed(2025)
#---------STEP1 bulk RNA-Seq-------
CCLE_loc<-"/media/fangzj/hard_disk3/DeepRloop_proj/down_ana/related_to_transcriptomics/CCLE_data/"
#
CCLE_exp<-data.table::fread(paste0(CCLE_loc,"/CCLE_RNAseq_rsem_genes_tpm_20180929.txt"),sep="\t",nThread = 4,header = T)
# all_cell_lines<-unlist(lapply(strsplit(colnames(CCLE_exp),split = "_"),FUN = function(x){x[1]}))
# write.table(all_cell_lines,"/media/fangzj/hard_disk3/DeepRloop_proj/down_ana/related_to_transcriptomics/CCLE_data/all_cell_lines.txt",sep = "\t",quote = F,row.names = F,col.names = F)
# test1<-data.table::fread("/media/fangzj/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition1/merging_ratio_0.8/1201bps/data_sets_meta.txt",sep = "\t",header = T,nrows = 3)
# tgts1<-unique(unlist(lapply(strsplit(colnames(test1)[grepl("SRP|ERP",colnames(test1))],"__"),FUN = function(x){x[4]})))
# #
# test2<-data.table::fread("/media/fangzj/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition3/merging_ratio_0.8/639bps/data_sets_meta.txt",sep = "\t",header = T,nrows = 3)
# tgts2<-unique(unlist(lapply(strsplit(colnames(test2)[grepl("SRP|ERP",colnames(test2))],"__"),FUN = function(x){x[4]})))
# condition1:"HeLa","K562"
# condition3:"786-O","H1299","EWS502","U2OS","K562","MCF7","HeLa","U87","MDA231"
colnames(CCLE_exp)[grepl("HeLa",colnames(CCLE_exp),ignore.case = T)]<-"HeLa"
colnames(CCLE_exp)[grepl("K562",colnames(CCLE_exp),ignore.case = T)]<-"K562"
colnames(CCLE_exp)[grepl("786O",colnames(CCLE_exp),ignore.case = T)]<-"786-O"
colnames(CCLE_exp)[grepl("H1299",colnames(CCLE_exp),ignore.case = T)]<-"H1299"
colnames(CCLE_exp)[grepl("EWS502",colnames(CCLE_exp),ignore.case = T)]<-"EWS502"
colnames(CCLE_exp)[grepl("U2OS",colnames(CCLE_exp),ignore.case = T)]<-"U2OS"
colnames(CCLE_exp)[grepl("MCF7",colnames(CCLE_exp),ignore.case = T)]<-"MCF7"
colnames(CCLE_exp)[grepl("U87MG",colnames(CCLE_exp),ignore.case = T)]<-"U87"
colnames(CCLE_exp)[grepl("MDAMB231_BREAST",colnames(CCLE_exp),ignore.case = T)]<-"MDA231"
#
CCLE_exp<-as.data.frame(CCLE_exp)
if(condition=="condition3"){
  cell_lines_sel<-c("786-O","H1299","EWS502","U2OS","K562","MCF7","HeLa","U87","MDA231")
}else{
  cell_lines_sel<-c("K562","HeLa")
}

CCLE_exp_fil<-CCLE_exp[,c("gene_id",cell_lines_sel)]
rm(CCLE_exp)
CCLE_exp_fil$ENSG_ID<-str_replace(CCLE_exp_fil$gene_id,pattern = "\\.\\d+",replacement = "")
mapped_gene_id<-bitr(CCLE_exp_fil$ENSG_ID,fromType ='ENSEMBL' ,toType ="SYMBOL",OrgDb = 'org.Hs.eg.db')
CCLE_exp_fil$gene_symbol<-mapvalues(x = CCLE_exp_fil$ENSG_ID,from=mapped_gene_id$ENSEMBL,to = mapped_gene_id$SYMBOL,warn_missing = F)
rm(mapped_gene_id)
CCLE_exp_fil<-CCLE_exp_fil[!grepl("^ENSG",CCLE_exp_fil$gene_symbol),]
# mean exp for duplicated genes
CCLE_exp_fil <- CCLE_exp_fil %>%
  group_by(gene_symbol) %>%
  summarise(across(2:(length(cell_lines_sel)+1), \(x) mean(x, na.rm = TRUE)), .groups = "drop")
#
CCLE_exp_fil<-column_to_rownames(CCLE_exp_fil,"gene_symbol")

# log
CCLE_exp_fil_scaled<-log2(CCLE_exp_fil+1)
cell_line_gene<-CCLE_exp_fil_scaled%>%as.data.frame()%>%t()






#---------STEP1.1，cell-line specific high-exp genes-------
#judge matrix
judge_matrix <- matrix(nrow = length(colnames(CCLE_exp_fil_scaled)),ncol=length(rownames(CCLE_exp_fil_scaled)))
#quantile
vec_quan <- c()
for (cell_line_num in seq(1,length(rownames(cell_line_gene)),1)) {
  quan=quantile(cell_line_gene[cell_line_num,],0.9)
  vec_quan <- append(vec_quan,as.numeric(quan))
}

#judge gene and tissue
for (col_i in seq(1,length(colnames(cell_line_gene)),1)) {
  is_top5=rank(cell_line_gene[,col_i])>=length(rownames(cell_line_gene))-(5-1)
  for (row_j in seq(1,length(colnames(CCLE_exp_fil_scaled)),1)) {
    if (is_top5[row_j]) {
      quan=vec_quan[row_j]
      if (cell_line_gene[row_j,col_i] > quan) {
        judge_matrix[row_j,col_i]=1
      } else {
        judge_matrix[row_j,col_i]=0
      }
    } else {
      judge_matrix[row_j,col_i]=0
    }
  }
}
judge_matrix_df<-as.data.frame(judge_matrix)
colnames(judge_matrix_df)<-colnames(cell_line_gene)
rownames(judge_matrix_df)<-rownames(cell_line_gene)
gene_cell_line_specific <- as.data.frame(t(judge_matrix_df))
gene_cell_line_specific <- gene_cell_line_specific[!(rowSums(gene_cell_line_specific)==0),]
#
get_a_DEGs<-function(cell_line_name){
  cell_line_DEGs <- as.data.frame(gene_cell_line_specific[,cell_line_name])
  colnames(cell_line_DEGs) <- c("specific")
  rownames(cell_line_DEGs) <- rownames(gene_cell_line_specific)
  cell_line_DEGs$Name <- rownames(cell_line_DEGs)
  cell_line_DEGs <- filter(cell_line_DEGs,cell_line_DEGs$specific == 1)
  return(cell_line_DEGs)
}
#
sel_cell_line_DEGs<-list()
# tgt cell lines
sel_cell_lines1<-cell_lines_sel
for(i in sel_cell_lines1){
  sel_cell_line_DEGs[[i]]<-get_a_DEGs(cell_line_name = i)
}
dir.create(file.path(CCLE_loc,condition),recursive = T)
saveRDS(object = sel_cell_line_DEGs,file = file.path(CCLE_loc,condition,"sel_cell_line_DEGs.rds"))







#---------STEP2 The genes corresponding to the co-occurrence R loop-------

genesymbol_by_cell_exp<-CCLE_exp_fil 
genesymbol_by_cell_exp_mean<-as.numeric(apply(X = genesymbol_by_cell_exp,MARGIN = 1,FUN = mean))
genesymbol_by_cell_exp_mean<-data.frame("gene_symbol"=rownames(genesymbol_by_cell_exp),"mean_Exp"=genesymbol_by_cell_exp_mean)

library("TxDb.Hsapiens.UCSC.hg38.knownGene")
txdb <-TxDb.Hsapiens.UCSC.hg38.knownGene
genic <- genes(txdb)

# training data 
if(condition=="condition1"){
  query_file<-"/media/fangzj/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition1/merging_ratio_0.8/1201bps/data_sets_meta.txt"
}else if(condition=="condition3"){
  query_file<-"/media/fangzj/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition3/merging_ratio_0.8/639bps/data_sets_meta.txt"
}
act_file<-fread(query_file,sep="\t",header = T,nThread = 4)%>%as.data.frame()
tgts<-colnames(act_file)[grepl("SRP|ERP",colnames(act_file))]
meta_info<-data.frame(tgts=tgts,cell_line=unlist(lapply(strsplit(tgts,split = "__"),function(x){x[4]})))
meta_info<-meta_info[meta_info$cell_line%in%sel_cell_lines1,]
#
seq_loc<-paste0(act_file$seqnames,":",act_file$start,"-",act_file$end,"(",act_file$strand,")")
act_file<-act_file[,tgts]
rownames(act_file)<-seq_loc
#
act_file<-act_file[,meta_info$tgts]
peak_count<-as.data.frame(apply(act_file,1,sum))
peak_count <- cbind(rownames(peak_count),peak_count)
colnames(peak_count)<-c("region","count")
peak_count<-peak_count[!peak_count$count==0,]
peak_count<-dplyr::arrange(peak_count,desc(count))
peak_count<-peak_count%>%
  extract(
    col = region,
    into = c("chr", "start", "end", "strand"),
    regex = "(chr[^:]+):(\\d+)-(\\d+)\\(([+-])\\)",   
    remove = FALSE
  )
peak_count<-peak_count %>% dplyr::select(-region)

#
house_keeping_gene_loc<-"/home/fangzj/Workdir/Basset_Unblocked/data/GeneSets/Housekeeping/HOUNKPE_HOUSEKEEPING_GENES.v2023.2.Hs.gmt"
load(paste0(house_keeping_gene_loc,".RData"))
#
peak_range_for_count<-makeGRangesFromDataFrame(peak_count,keep.extra.columns = T,ignore.strand = F,starts.in.df.are.0based = T)
if(condition=="condition1"){
  minoverlap = 601
}else if(condition=="condition3"){
  minoverlap = 320
}

overlaps<-findOverlaps(query = peak_range_for_count,subject = genic,minoverlap = minoverlap)%>%as.data.frame()
overlaps$"gene_id"<-genic$gene_id[overlaps$subjectHits]
# Exclude housekeeping genes
overlaps<-overlaps[!overlaps$gene_id%in%house_keeping_sets$ENTREZID,]
overlap_result_df<-overlaps%>%group_by(queryHits)%>%dplyr::summarise(gene_ids=paste(gene_id,collapse = ";"))
#
peak_count$"gene_ids"<-NA
peak_count$"gene_ids"[overlap_result_df$queryHits]<-overlap_result_df$gene_ids
#
overlaps$"peak_id"<-rownames(peak_count)[overlaps$queryHits]
mapped_gene<-clusterProfiler::bitr(overlaps$gene_id,fromType ="ENTREZID",toType ="SYMBOL",OrgDb = 'org.Hs.eg.db')
overlaps$"gene_symbol"<-mapvalues(overlaps$gene_id,from = mapped_gene$ENTREZID,to = mapped_gene$SYMBOL)
# filter genes
overlaps<-overlaps[overlaps$gene_symbol%in%genesymbol_by_cell_exp_mean$gene_symbol,]
#
genesymbol_by_cell_exp_bk<-genesymbol_by_cell_exp 
genesymbol_by_cell_exp_bk$"gene_symbol"<-rownames(genesymbol_by_cell_exp_bk)
overlaps<-left_join(x = overlaps,y = genesymbol_by_cell_exp_bk,by = c("gene_symbol" = "gene_symbol"),relationship = "many-to-many")
overlaps$"mean_exp"<-rowMeans(overlaps[,colnames(overlaps)%in%cell_lines_sel])



scaled_exp<-CCLE_exp_fil_scaled[match(overlaps$gene_symbol,rownames(CCLE_exp_fil_scaled)),sel_cell_lines1]
colnames(scaled_exp)<-paste0("scaled_",colnames(scaled_exp))
overlaps<-cbind(overlaps,scaled_exp)
overlaps$"scaled_mean_exp"<-rowMeans(overlaps[,colnames(overlaps)%in%colnames(scaled_exp)])

fold_change_exp<-overlaps[,colnames(overlaps)%in%sel_cell_lines1]/apply(genesymbol_by_cell_exp[,sel_cell_lines1],2,mean)
colnames(fold_change_exp)<-paste0("fold_chg_",colnames(fold_change_exp))
overlaps<-cbind(overlaps,fold_change_exp)
overlaps$"mean_exp"<-genesymbol_by_cell_exp_mean$mean_Exp[match(overlaps$gene_symbol,genesymbol_by_cell_exp_mean$gene_symbol)]

overlaps$"mean_foldchg_exp"<-rowMeans(overlaps[,colnames(overlaps)%in%colnames(fold_change_exp)])
overlaps$"peak_count"<-peak_count$count[match(overlaps$peak_id,rownames(peak_count))]


test_overlaps<-overlaps[overlaps$peak_count>=0,c(paste0("scaled_",sel_cell_lines1),"peak_count","gene_symbol")]
test_overlaps <- test_overlaps %>%
  group_by(peak_count) %>%
  distinct(gene_symbol, .keep_all = TRUE) %>%
  ungroup()
#
gene_count_sta<-as.data.frame(table(test_overlaps$peak_count))
colnames(gene_count_sta)<-c("peak_count","gene_number")

## Collapse groups with fewer than 200 genes into one group
gene_count_sta$Conservative_level <- order(gene_count_sta$peak_count)
low_gene_rows <- gene_count_sta$gene_number < 200
curr_max_lv<-max(gene_count_sta$Conservative_level[!low_gene_rows])

if (any(low_gene_rows)) {
  max_level <- curr_max_lv + 1
  gene_count_sta$Conservative_level[low_gene_rows] <- max_level
}
gene_count_sta$Conservative_level<-paste0("cons_lv_",gene_count_sta$Conservative_level)

overlaps$"Conservative_level"<-mapvalues(x = overlaps$peak_count,from = gene_count_sta$peak_count,to = gene_count_sta$Conservative_level)
test_overlaps$"Conservative_level"<-mapvalues(x = test_overlaps$peak_count,from = gene_count_sta$peak_count,to = gene_count_sta$Conservative_level)
# bootstrap
bin_list <- list()
for (lv in unique(test_overlaps$Conservative_level)) {
  genes <- test_overlaps$gene_symbol[test_overlaps$Conservative_level == lv]
  bin_list[[lv]] <- unique(genes)
}
set.seed(2025)

iterations <- 5000   # bootstrap 次数
k <- 50    # NO of genes
bootstrap_result <- list()

for (bin_name in names(bin_list)) {
  
  genes_in_bin <- bin_list[[bin_name]]
  bin_expr <- test_overlaps[(test_overlaps$gene_symbol%in%genes_in_bin)&(test_overlaps$Conservative_level==bin_name), , drop=FALSE]  # Extract the expression matrix of this bin
  bin_expr <- bin_expr[grepl(pattern = "scaled",colnames(bin_expr))]%>%unique()
  
  # save
  boot_means <- matrix(NA, nrow=iterations, ncol=ncol(bin_expr))
  colnames(boot_means) <- colnames(bin_expr)
  
  for (b in 1:iterations) {
    sampled_genes <- sample(rownames(bin_expr), size=k, replace=TRUE)
    boot_means[b, ] <- colMeans(bin_expr[sampled_genes, , drop=FALSE])
  }
  
  # save
  bootstrap_result[[bin_name]] <- list(
    mean = colMeans(boot_means),
    ci_lower = apply(boot_means, 2, quantile, probs=0.025),
    ci_upper = apply(boot_means, 2, quantile, probs=0.975)
  )
}

library(ggplot2)
plot_df <- do.call(rbind,
                   lapply(names(bootstrap_result), function(bin){
                     data.frame(
                       bin = bin,
                       cellline = names(bootstrap_result[[bin]]$mean),
                       mean = bootstrap_result[[bin]]$mean,
                       ci_lower = bootstrap_result[[bin]]$ci_lower,
                       ci_upper = bootstrap_result[[bin]]$ci_upper
                     )
                   })
)


colors<-c("#808080","#FFBE7A","purple","red","#82B0D2","#2E8B57","blue","#FFD700","#BDB76B")

p1<-ggplot(plot_df, aes(x = factor(bin), y = mean, fill = cellline)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.7), width = 0.7) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), 
                width = 0.25, position = position_dodge(width = 0.7)) +
  scale_fill_manual(values = colors)+
  labs(title = "Expression Mean with Confidence Intervals",
       x = "Bin",
       y = "Expression Mean",
       fill = "Cell Line") +
  theme_minimal()
ggsave(filename = file.path(CCLE_loc,condition,"scaled_mean_exp_with_cell_bootstrap.pdf"),p1,width = 12,height = 8)


## another plot 
test_overlaps<-test_overlaps%>%dplyr::group_by(Conservative_level)%>%dplyr::summarise(across(-c(gene_symbol,peak_count),mean))
test_overlaps<-pivot_longer(data =test_overlaps,cols = starts_with("scaled_"),names_to = "cell_mean_exp",values_to = "scaled_exp")
colors<-c("black","#FFBE7A","purple","red","#82B0D2","#2E8B57","blue","green","#BDB76B")
#
test_overlaps$Conservative_level<-factor(test_overlaps$Conservative_level)
p1<-ggplot(data = test_overlaps,aes(x=Conservative_level,y=scaled_exp))+geom_boxplot(aes(factor(Conservative_level)),outlier.size = 0,outlier.color = NA)+geom_jitter(width = 0.1,size=1,aes(color=cell_mean_exp))+scale_color_manual(values = colors)+theme_classic()+theme(text = element_text(size = 20))
ggsave(filename = file.path(CCLE_loc,condition,"scaled_mean_exp_with_cell.pdf"),p1,width = 12,height = 8)




#---------STEP3 Separate analysis in different samples-------
# one class of cell line with house keeping and random genes
house_keeping_sets_sel<-house_keeping_sets[house_keeping_sets$SYMBOL%in%(rownames(CCLE_exp_fil_scaled)),"SYMBOL"]
sel_cols<-c("queryHits","subjectHits","gene_id","peak_id","gene_symbol","mean_exp","scaled_mean_exp","mean_foldchg_exp","Conservative_level")
#
get_one_tissue_box<-function(cell_line,judge_type,iterations){
  if(judge_type=="scaled_exp"){
    cell_exp<-overlaps[,c(sel_cols,paste0("scaled_",cell_line))]
    #
    cell_exp <- cell_exp %>%
      group_by(Conservative_level) %>%
      distinct(gene_symbol, .keep_all = TRUE) %>%
      ungroup()%>%
      as.data.frame()
    #
    p1<-ggplot(data = cell_exp,aes(x=Conservative_level,y=cell_exp[,paste0("scaled_",cell_line)]))+geom_boxplot(aes(factor(Conservative_level)),outlier.size = 0,outlier.color = NA)+geom_jitter(width = 0.1,size=1)+geom_smooth(method = "lm",formula = y~x,color="red",fill="pink")+stat_cor(digits = 4,method = "pearson",size=5)+theme_classic()+theme(text = element_text(size = 20))
    ggsave(filename = file.path(CCLE_loc,condition,paste0(cell_line,"_",judge_type,"_box.png")),p1,width = 8,height = 5)
    #
    cell_exp_sel<-cell_exp
      
    # 
    bin_list <- list()
    for (lv in unique(cell_exp_sel$Conservative_level)) {
      genes <- cell_exp_sel$gene_symbol[cell_exp_sel$Conservative_level == lv]
      bin_list[[lv]] <- unique(genes)
    }
    
    set.seed(2025)
    
    k <- 50    # NO of genes
    bootstrap_result <- list()
    
    for (bin_name in names(bin_list)) {
      message(bin_name)
      
      #
      genes_in_bin <- bin_list[[bin_name]]
      bin_expr <- cell_exp_sel[(cell_exp_sel$gene_symbol %in% genes_in_bin) &
                                 (cell_exp_sel$Conservative_level == bin_name),
                               grepl(paste0("scaled_", cell_line), colnames(cell_exp_sel)), drop = FALSE]
      
      
      
      # 
      boot_means <- matrix(NA, nrow=iterations, ncol=3)
      colnames(boot_means) <- c(colnames(bin_expr),"random_genes","house_keeping_genes")
      
      # bootstrap index
      gene_ids_bin <- seq_len(nrow(bin_expr))
      sample_mat_bin <- matrix(
        sample(gene_ids_bin, iterations * k, replace = TRUE),
        nrow = k,
        ncol = iterations
      )
      
      # bin expr bootstrap
      boot_bin <- apply(sample_mat_bin, 2, \(idx) colMeans(bin_expr[idx, , drop=FALSE]))
      
      # random genes bootstrap
      all_gene_ids <- rownames(CCLE_exp_fil_scaled)
      sample_mat_random <- matrix(
        sample(all_gene_ids, iterations * k, replace = TRUE),
        nrow = k,
        ncol = iterations
      )
      boot_random <- apply(sample_mat_random, 2,
                           \(ids) mean(CCLE_exp_fil_scaled[ids, cell_line]))
      # housekeeping genes bootstrap 
      sample_mat_hk <- matrix(
        sample(house_keeping_sets_sel, iterations * k, replace = TRUE),
        nrow = k,
        ncol = iterations
      )
      boot_hk <- apply(sample_mat_hk, 2,
                       \(ids) mean(CCLE_exp_fil_scaled[ids, cell_line]))
      
      # megring
      boot_means[, colnames(bin_expr)] <- t(boot_bin)
      boot_means[, "random_genes"] <- boot_random
      boot_means[, "house_keeping_genes"] <- boot_hk

      # save
      bootstrap_result[[bin_name]] <- list(
        mean = colMeans(boot_means),
        ci_lower = apply(boot_means, 2, quantile, probs=0.025),
        ci_upper = apply(boot_means, 2, quantile, probs=0.975)
      )
      }
    
    library(ggplot2)
    plot_df <- do.call(rbind,
                       lapply(names(bootstrap_result), function(bin){
                         data.frame(
                           bin = bin,
                           plot_group = names(bootstrap_result[[bin]]$mean),
                           mean = bootstrap_result[[bin]]$mean,
                           ci_lower = bootstrap_result[[bin]]$ci_lower,
                           ci_upper = bootstrap_result[[bin]]$ci_upper
                         )
                       })
    )
    
    colors<-c("#808080","#FFBE7A","purple","red","#82B0D2","#2E8B57","blue","#FFD700","#BDB76B")
    plot_df$plot_group<-factor(x = plot_df$plot_group,levels = c("random_genes",colnames(bin_expr),"house_keeping_genes"))
    p2<-ggplot(plot_df, aes(x = factor(bin), y = mean, fill = plot_group)) +
      geom_bar(stat = "identity", position = position_dodge(width = 0.7), width = 0.7) +
      geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), 
                    width = 0.25, position = position_dodge(width = 0.7)) +
      scale_fill_manual(values = colors)+
      labs(title = "Expression Mean with Confidence Intervals",
           x = "Bin",
           y = "Expression Mean",
           fill = "Cell Line") +
      theme_minimal()
    #
    ggsave(filename = file.path(CCLE_loc,condition,paste0(cell_line,"_",judge_type,"_",iterations,".pdf")),p2,width = 8,height = 5)
    }
}

for(j in sel_cell_lines1){
  print(j)
  get_one_tissue_box(cell_line = j,judge_type = "scaled_exp",iterations = 1000)
  gc()
}



#---------STEP4,GO enrichment of R-loop associated genes-------
uniqued_gene_symbol<-overlaps%>%dplyr::group_by(Conservative_level)%>%dplyr::reframe(unique(gene_symbol))
colnames(uniqued_gene_symbol)[2]<-"gene_symbol"
uniqued_gene_symbol_ls<-split(uniqued_gene_symbol,uniqued_gene_symbol$Conservative_level)
uniqued_gene_symbol_ls<-lapply(uniqued_gene_symbol_ls,function(x){
  x<-x[,2]
  x<-as.vector(unlist(x))
  })
saveRDS(uniqued_gene_symbol_ls,file = file.path(CCLE_loc,condition,"/uniqued_gene_symbol_ls.rds"))

# GO enrich
GO_res_raw<-list()
GO_res_simp<-list()
lapply(seq(min(length(uniqued_gene_symbol_ls), 10), 1, -1), function(x){
  print(x)
  high_freq_peak_gene<-c()
  lv_nu<-as.numeric(str_extract(string = names(uniqued_gene_symbol_ls),pattern = "\\d+"))
  lv_sel<-paste0("cons_lv_",lv_nu[lv_nu>=x])
  #
  for(i in lv_sel){
    high_freq_peak_gene<-c(high_freq_peak_gene,uniqued_gene_symbol_ls[[i]]) 
  }
  high_freq_peak_gene<-unique(high_freq_peak_gene)
  go_enrich<-clusterProfiler::enrichGO(gene = high_freq_peak_gene,
                                       ont = "all",
                                       keyType = "SYMBOL",
                                       OrgDb = "org.Hs.eg.db",
                                       pAdjustMethod = "BH",
                                       pvalueCutoff = 0.05)
  if(nrow(as.data.frame(go_enrich))!=0){
    go_simp<-clusterProfiler::simplify(go_enrich,cutoff=0.7,by="p.adjust",select_fun=min)
    GO_res_simp[[paste0("conservative_level_at_least",x)]]<<-go_simp
  }
  GO_res_raw[[paste0("conservative_level_at_least",x)]]<<-go_enrich
})

go_res_ls<-list(GO_res_raw,GO_res_simp)
names(go_res_ls)<-c("GO_res_raw","GO_res_simp")

saveRDS(go_res_ls,file = file.path(CCLE_loc,condition,"/Conservative_rloop_gene_GO_res.rds"))

lapply(names(GO_res_simp),function(x){
  p4<-barplot(GO_res_simp[[x]],
              x="GeneRatio",
              color="p.adjust",
              showCategory=10,
              split="ONTOLOGY",
              label_format=Inf)+facet_grid(ONTOLOGY~.,space='free_y',scale='free_y')
  ggsave(filename = file.path(CCLE_loc,condition,paste0(x,".pdf")),p4,width = 15,height = 10)
})





#---------STEP5 scRNA-Seq-------
##
library("Seurat")
library("ggpubr")
#
SCAtlas_data_loc<-"/media/fangzj/hard_disk3/DeepRloop_proj/down_ana/related_to_transcriptomics/SCAtlas_HCL_data/"
dir.create(file.path(SCAtlas_data_loc,condition),recursive = T)
sc_samples   <- list.files(SCAtlas_data_loc, pattern = "\\.count_mtx\\.tsv\\.txt$", full.names = TRUE)
names(sc_samples) <- str_replace(string = basename(sc_samples),pattern = "\\.count_mtx\\.tsv\\.txt",replacement = "")

# read
sobj_list <- lapply(seq_along(sc_samples), function(i){
  cat("Reading", names(sc_samples)[i], "\n")
  
  mat <- read.delim(sc_samples[i], row.names = 1, check.names = FALSE)
  mat <- as.matrix(mat)
  
  sobj <- CreateSeuratObject(
    counts = mat, 
    assay = "RNA",
    project = names(sc_samples)[i]
  )
})

# merge
obj <- merge(
  x = sobj_list[[1]],
  y = sobj_list[2:length(sobj_list)],
  add.cell.ids = names(sc_samples)
)


obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")

obj <- subset(obj, 
              subset = nFeature_RNA > 200 & 
                nFeature_RNA < 6000 & 
                percent.mt < 15)

obj <- NormalizeData(obj, normalization.method = "LogNormalize")
obj <- FindVariableFeatures(obj, nfeatures = 2000)

obj <- ScaleData(obj)
obj <- RunPCA(obj, verbose = FALSE)

obj <- FindNeighbors(obj, dims = 1:30)
obj <- FindClusters(obj, resolution = 0.5)

obj <- RunUMAP(obj, dims = 1:30)

obj = JoinLayers(obj)
#

fil_genes_ls<-  lapply(uniqued_gene_symbol_ls, function(genes) {
  genes[genes %in% rownames(obj)]
})


expr <- GetAssayData(obj, layer = "data")
cell_scores <- list()
for (set_name in names(fil_genes_ls)) {
  genes <- fil_genes_ls[[set_name]]
  genes <- intersect(genes, rownames(expr))  
  score <- Matrix::colMeans(expr[genes, , drop = FALSE])
  cell_scores[[set_name]] <- score
}
cell_scores <- as.data.frame(cell_scores)
obj <- AddMetaData(obj, cell_scores)
cell_scores<-obj@meta.data[,names(fil_genes_ls)]
anno_row<-data.frame(cell_line=obj@meta.data$orig.ident)
rownames(anno_row)<-rownames(cell_scores)
cell_line_cols<-c("#004488","#DDAA33","#BB5566","#228833","#77AADD")
names(cell_line_cols)<-unique(obj@meta.data$orig.ident)
anno_colors<-list(cell_line=cell_line_cols)
p1<-pheatmap::pheatmap(cell_scores,scale = "row",show_rownames = F,cluster_rows = F,cluster_cols = F,annotation_row =anno_row ,annotation_colors = anno_colors,cellwidth=100,cellheight = 0.2)


ggsave(filename =file.path(SCAtlas_data_loc,condition,"avg_gene_exp_cells.pdf") ,p1,width = 12,height = 8)


library(dplyr)
cluster_scores <- obj@meta.data %>%
  group_by(orig.ident) %>%
  summarise(across(colnames(cell_scores), mean))
cluster_scores<-column_to_rownames(cluster_scores,var = "orig.ident")
p2<-pheatmap::pheatmap(
  cluster_scores,
  scale = "none",
  cluster_rows = FALSE,
  cluster_cols = FALSE
)
ggsave(filename =file.path(SCAtlas_data_loc,condition,"avg_gene_exp_cell_lines.pdf") ,p2,width = 12,height = 8)







#---------STEP6, pan-tissue high-exp genes-------
library(clusterProfiler)
library(GenomicRanges)
library(Biostrings)
library(rtracklayer)
#
cell_match_tpm<-CCLE_exp_fil_scaled[,sel_cell_lines1]
# Exclude the housekeeping genes
house_keeping_gene_loc<-"/home/fangzj/Workdir/Basset_Unblocked/data/GeneSets/Housekeeping/HOUNKPE_HOUSEKEEPING_GENES.v2023.2.Hs.gmt"
load(paste0(house_keeping_gene_loc,".RData"))
cell_match_tpm<-cell_match_tpm[!rownames(cell_match_tpm)%in%house_keeping_sets$SYMBOL,]

gene_rank<-apply(cell_match_tpm,2,function(x){rank(dplyr::desc(x))})
save_loc<-"/media/fangzj/hard_disk3/DeepRloop_proj/down_ana/related_to_transcriptomics/compare_high_exp_genes/tss_all_cell_lines/"
#
get_grange_region<-function(grange_region,save_loc,save_name){
  dir.create(save_loc,recursive = T)
  bed_file<-file.path(save_loc,paste0(save_name,".bed"))
  export.bed(grange_region,bed_file,ignore.strand=FALSE)
  
  hg38_fa<-"/home/fangzj/exten_data/DSB/DSB_datasets/ref_genome/hg38/bwa-mem2/hg38.fa"
  bedtools <- '/home/fangzj/Workdir/software/anaconda/envs/basset/bin/bedtools'
  get_seqs<-paste0(bedtools,' getfasta -s -fi  ',hg38_fa, " -bed ",bed_file, " -fo ", gsub(pattern = "\\.bed",replacement = "\\.fa",bed_file))
  system(get_seqs)
}

library("GenomicFeatures")
library("TxDb.Hsapiens.UCSC.hg38.knownGene")
txdb <-TxDb.Hsapiens.UCSC.hg38.knownGene
seqnames_sel <- c(paste0("chr",seq(1,22)),"chrX")
seqlevels(txdb) <- seqnames_sel
all_transcripts<-transcripts(txdb)
if(condition=="condition1"){
  tss_region<-promoters(all_transcripts,upstream = 601,downstream = 600)
}else if(condition=="condition3"){
  tss_region<-promoters(all_transcripts,upstream = 320,downstream = 319)
}

get_grange_region(grange_region = tss_region,save_loc = file.path(save_loc,condition,'/gene_region/all_genic_regions_tss'),save_name="data_sets")

#
extract_grange<-function(ids,txdb,pool_region){
  mapped_gene_id<-bitr(ids,fromType ='SYMBOL' ,toType ="ENTREZID",OrgDb = 'org.Hs.eg.db') # gene symbol ->  ENTREZID
  mapped_meta<-AnnotationDbi::select(txdb, keys = mapped_gene_id$ENTREZID, keytype="GENEID", columns="TXNAME") #  ENTREZID -> TXNAME 
  mapped_meta<-mapped_meta[!is.na(mapped_meta$TXNAME),]
  mapped_tx_name<-mapped_meta$"TXNAME"
  TSS_sel_region<-pool_region[pool_region$tx_name%in%mapped_tx_name]
  rank_class_Exp_genic_grange_df<-as.data.frame(TSS_sel_region) # TXNAME 
  rank_class_Exp_genic_grange_df$"gene_id"<-mapvalues(x = rank_class_Exp_genic_grange_df$tx_name,from = mapped_meta$TXNAME,to = mapped_meta$GENEID,warn_missing = F)
  gene_symbol_meta<-bitr(rank_class_Exp_genic_grange_df$gene_id,fromType ='ENTREZID' ,toType ="SYMBOL",OrgDb = 'org.Hs.eg.db')
  rank_class_Exp_genic_grange_df$"genesymbol"<-mapvalues(rank_class_Exp_genic_grange_df$gene_id,from = gene_symbol_meta$ENTREZID,to=gene_symbol_meta$SYMBOL,warn_missing = F)
  return(list(rank_class_Exp_genic_grange_df,TSS_sel_region))
}

get_special_region<-function(save_loc,rank_class){
  if(rank_class=="high"){range_<-seq(0.01,0.2,0.01)}else{range_<-0.01}
  for(i in range_){
    print(i)
    all_ranks_nu<-apply(gene_rank,2,max)
    
    if(rank_class=="high"){
    gene_rank_res<-apply(gene_rank,1,function(x){
      all(x<=i*all_ranks_nu)
    }) %>%as.matrix()}else{
      if(rank_class=="low"){
        gene_rank_res<-apply(gene_rank,1,function(x){
          all(x>=((1-i)*all_ranks_nu))
        }) %>%as.matrix()
      }
      }
    gene_rank_res<-cbind(rownames(gene_rank_res),gene_rank_res)
    colnames(gene_rank_res)<-c("gene_id","judge")
    gene_rank_res<-as.data.frame(gene_rank_res)
    rank_class_Exp_gene<-gene_rank_res[gene_rank_res$judge=="TRUE",]
    ids = rank_class_Exp_gene$gene_id
    res<-extract_grange(ids = ids,txdb = txdb,pool_region = tss_region)
    rank_class_Exp_genic_grange_df<-res[[1]]
    TSS_sel_region<-res[[2]]
    save_file<-file.path(save_loc,condition,paste0('gene_list/',rank_class,'_exp_ratio_',i,".txt"))
    save_loc_tmp<-dirname(save_file)
    if(!dir.exists(save_loc_tmp)){dir.create(save_loc_tmp)}
    write.table(rank_class_Exp_genic_grange_df,save_file,sep = "\t",quote = F,row.names = F,col.names = T)
    get_grange_region(grange_region = TSS_sel_region,save_loc = file.path(save_loc,condition,'/gene_region/',paste0(rank_class,'_exp_ratio_',i,"/")),save_name="data_sets")
  }
}

get_special_region(save_loc,rank_class = 'high')
get_special_region(save_loc,rank_class = 'low')






#---------STEP7, tissue-specific high-exp genes-------
cell_match_tpm<-CCLE_exp_fil_scaled[,sel_cell_lines1]
# Exclude the housekeeping gene
house_keeping_gene_loc<-"/home/fangzj/Workdir/Basset_Unblocked/data/GeneSets/Housekeeping/HOUNKPE_HOUSEKEEPING_GENES.v2023.2.Hs.gmt"
load(paste0(house_keeping_gene_loc,".RData"))
cell_match_tpm<-cell_match_tpm[!rownames(cell_match_tpm)%in%house_keeping_sets$SYMBOL,]
#
gene_rank<-apply(cell_match_tpm,2,function(x){rank(dplyr::desc(x))})%>%as.data.frame()
genelist_per_cell_line<-list()
#
for(cell in sel_cell_lines1){
  gene_exp_ranked<-dplyr::arrange(gene_rank,gene_rank[,cell])
  max_rank<-max(gene_exp_ranked[,cell])
  for (ratio in seq(0.01,0.2,0.01)) {
    genesets<-rownames(gene_exp_ranked)[gene_exp_ranked[,cell]<=ratio*max_rank]
    genelist_per_cell_line[[cell]][[paste0("ratio_",ratio)]]<-genesets
  }
}

#
library("GenomicFeatures")
library("TxDb.Hsapiens.UCSC.hg38.knownGene")
txdb <-TxDb.Hsapiens.UCSC.hg38.knownGene
seqnames_sel <- c(paste0("chr",seq(1,22)),"chrX")
seqlevels(txdb) <- seqnames_sel
all_transcripts<-transcripts(txdb)

if(condition=="condition1"){
  tss_region<-promoters(all_transcripts,upstream = 601,downstream = 600)
}else if(condition=="condition3"){
  tss_region<-promoters(all_transcripts,upstream = 320,downstream = 319)
}

#
save_loc<-'/media/fangzj/hard_disk3/DeepRloop_proj/down_ana/related_to_transcriptomics/compare_high_exp_genes/tss_spe_cell_lines/'
lapply(names(genelist_per_cell_line),function(x){
  tmp<-genelist_per_cell_line[[x]]
  lapply(names(tmp), function(y){
    tmp2<-tmp[[y]]
    res<-extract_grange(ids = tmp2,txdb = txdb,pool_region = tss_region)
    rank_class_Exp_genic_grange_df<-res[[1]]
    TSS_sel_region<-res[[2]]
    save_file<-file.path(save_loc,condition,paste0('/gene_list/',x,'/high_exp_',x,'_',y,".txt"))
    save_loc_tmp<-dirname(save_file)
    if(!dir.exists(save_loc_tmp)){dir.create(save_loc_tmp,recursive = T)}
    write.table(rank_class_Exp_genic_grange_df,save_file,sep = "\t",quote = F,row.names = F,col.names = T)
    get_grange_region(grange_region = TSS_sel_region,save_loc = file.path(save_loc,condition,paste0('/gene_region/',x,paste0('/high_exp_',y,"/"))),save_name="data_sets")
  })
})
}

get_cell_line_exp(condition = "condition1")
get_cell_line_exp(condition = "condition3")

#---------STEP8, model prediction-------

#/media/fangzj/hard_disk3/DeepRloop_proj/software/DeepRloop/Predict.py


#---------STEP9, get the prediction results-------


get_pred_out<-function(condition){
      pic_loc<-"/media/fangzj/hard_disk3/DeepRloop_proj/down_ana/related_to_transcriptomics/compare_high_exp_genes/pics/"
      if(condition=="condition3"){
        sel_cell_lines1<-c("786-O","H1299","EWS502","U2OS","K562","MCF7","HeLa","U87","MDA231")
      }else{
        sel_cell_lines1<-c("K562","HeLa")
      }
      if(condition=="condition1"){
      query_file<-"/media/fangzj/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition1/merging_ratio_0.8/1201bps/data_sets_meta.txt" 
      }else if(condition=="condition3"){
      query_file<-"/media/fangzj/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition3/merging_ratio_0.8/639bps/data_sets_meta.txt" 
      }
      
      act_file<-fread(query_file,sep="\t",header = T,nThread = 4)%>%as.data.frame()
      tgts<-colnames(act_file)[grepl("SRP|ERP",colnames(act_file))]
      meta_info<-data.frame(tgts=tgts,cell_line=unlist(lapply(strsplit(tgts,split = "__"),function(x){x[4]})))
      meta_info<-meta_info[meta_info$cell_line%in%sel_cell_lines1,]
      
      
      # PART-I,random genes
      best_model_loc = file.path("/media/fangzj/hard_disk3/DeepRloop_proj/down_ana/related_to_transcriptomics/compare_high_exp_genes/tss_all_cell_lines/",condition,"/gene_region/out/")
      allfiles<-list.files(best_model_loc,full.names = T,recursive = T)
      #
      genic_res1<-read.csv(allfiles[grep("all_genic_regions_tss.*\\preds_roc_thr.csv",allfiles,ignore.case = T)],check.names = F)
      res1<-as.data.frame(colMeans(genic_res1))
      res1<-cbind(rownames(res1),res1)
      colnames(res1)<-c("tgt_name","ratio")
      res1<-res1[na.omit(match(meta_info$tgts,res1$tgt_name)),]
      res1$"cell_line"<-mapvalues(res1$tgt_name,from = meta_info$tgts,to = meta_info$cell_line)
      #
      res1_aggr<-res1
      res1_aggr<-aggregate(ratio~cell_line,mean,data=res1_aggr)
      res1_aggr$"exp_ratio_nu"<-"all_genic"
      res1_aggr<-dplyr::select(res1_aggr,exp_ratio_nu,cell_line,ratio)
      res1_aggr$'group'<-'all_genic'
      
      
      # PART-II, pan-tissue and tissue-specific high-exp genes
      pattern1<-"high_exp"
      genic_res2_ls<-list()
      #
      for(i in seq(0.01,0.2,0.01)){
      print(i)
      for(pattern_str in c(pattern1,sel_cell_lines1)){
      if(pattern_str==pattern1){
        model_out<-"/media/fangzj/hard_disk3/DeepRloop_proj/down_ana/related_to_transcriptomics/compare_high_exp_genes/tss_all_cell_lines/"
        pattern<-file.path(model_out,condition,"gene_region","out",paste0(pattern_str,"_ratio_",i),"/preds_roc_thr.csv")
        pattern_str<-"high_exp_in_all_celllines"
      }else{
        model_out<-"/media/fangzj/hard_disk3/DeepRloop_proj/down_ana/related_to_transcriptomics/compare_high_exp_genes/tss_spe_cell_lines/"
        pattern<-file.path(model_out,condition,"model_predict_out",pattern_str, paste0("/high_exp_ratio_",i),"/preds_roc_thr.csv")
        pattern_str<-paste0("high_exp_in_",pattern_str)
      }
      genic_res2<-read.csv(pattern,check.names = F)
      res2<-as.data.frame(colMeans(genic_res2))
      res2<-cbind(rownames(res2),res2)
      colnames(res2)<-c("tgt","ratio")
      res2<-res2[res2$tgt%in%meta_info$tgts,]
      res2$"exp_ratio"<-paste0(pattern_str,"_ratio_",i)
      genic_res2_ls[[paste0(pattern_str,"_ratio_",i)]]<-res2
      }
      }
      
      genic_res2_df<-list.rbind(genic_res2_ls)
      genic_res2_df$"cell_line"<-mapvalues(genic_res2_df$tgt,from = meta_info$tgts,to = meta_info$cell_line)
      genic_res2_df$"exp_ratio_nu"<-as.numeric(str_replace(genic_res2_df$exp_ratio,pattern = ".*_",replacement = ""))
      genic_res2_df$'group'<-str_replace(genic_res2_df$exp_ratio,pattern = "_ratio.*",replacement = "")
      
      genic_res2_df_aggr<-genic_res2_df
      genic_res2_df_aggr<-aggregate(ratio~exp_ratio_nu+cell_line+group,mean,data=genic_res2_df_aggr)
      
      
      # PART-III low-exp genes
      genic_res3<-read.csv(allfiles[grep("low_exp_ratio_0.01/preds_roc_thr.csv",allfiles,ignore.case = T)],check.names = F)
      res3<-as.data.frame(colMeans(genic_res3))
      res3<-cbind(rownames(res3),res3)
      colnames(res3)<-c("tgt","ratio")
      res3<-res3[res3$tgt%in%meta_info$tgts,]
      res3$"cell_line"<-mapvalues(res3$tgt,from = meta_info$tgts,to = meta_info$cell_line)
      #
      res3_aggr<-res3
      res3_aggr<-aggregate(ratio~cell_line,mean,data=res3_aggr)
      res3_aggr$"exp_ratio_nu"<-"lowest_exp"
      res3_aggr<-dplyr::select(res3_aggr,exp_ratio_nu,cell_line,ratio)
      res3_aggr$'group'<-'lowest_exp'
      
      # merging
      df_with_all_genic<-rbind(genic_res2_df_aggr,res1_aggr,res3_aggr)
      df_with_all_genic$'judge'<-paste0(paste(df_with_all_genic$cell_line,df_with_all_genic$group,sep = "_"))
      
      #
      sel_items<-as.character(sapply(X = sel_cell_lines1,FUN = function(x){paste0(x,"_high_exp_in_",x)}))
      df_with_all_genic_sel<-df_with_all_genic[df_with_all_genic$judge%in%sel_items|df_with_all_genic$group%in%c('high_exp_in_all_celllines','all_genic','lowest_exp'),]
      df_with_all_genic_sel$"plot_group"<-df_with_all_genic_sel$judge
      df_with_all_genic_sel$"plot_group"[df_with_all_genic_sel$"plot_group"%in%sel_items]<-"cell_line_spe"
      df_with_all_genic_sel$"plot_group"[grepl("all_celllines",df_with_all_genic_sel$"plot_group")]<-"overall_cell_lines"
      df_with_all_genic_sel$"plot_group"[grepl("lowest_exp",df_with_all_genic_sel$"plot_group")]<-"lowest_exp"
      df_with_all_genic_sel$"plot_group"[grepl("all_genic",df_with_all_genic_sel$"plot_group")]<-"random_genes"
      
      df_with_all_genic_sel$exp_ratio_nu[df_with_all_genic_sel$exp_ratio_nu=='all_genic']=0.21
      df_with_all_genic_sel$exp_ratio_nu[df_with_all_genic_sel$exp_ratio_nu=='lowest_exp']=0.22
      df_with_all_genic_sel$exp_ratio_nu<-as.numeric(df_with_all_genic_sel$exp_ratio_nu)
      #
      set.seed(2025)
      group_colors<-c("#E41A1C","#377EB8","#4DAF4A","#984EA3","#FF7F00","#FFFF33","#A65628","#F781BF","#00CED1","#FFD700","#A9A9A9","#696969")
      names(group_colors)<-unique(df_with_all_genic_sel$group)
      
      cell_line_colors<-c("#E41A1C","#377EB8","#4DAF4A","#984EA3","#FF7F00","#FFD700","#A65628","#F781BF","#999999")
      names(cell_line_colors)<-unique(df_with_all_genic_sel$cell_line)
      
      sorted_cell_lines <- df_with_all_genic_sel %>%
      filter(plot_group == "overall_cell_lines") %>%
      group_by(cell_line) %>%
      summarise(median_exp_ratio_nu = median(as.numeric(ratio), na.rm = TRUE)) %>%
      arrange(desc(median_exp_ratio_nu)) %>%
      pull(cell_line)  
      
      df_with_all_genic_sel$cell_line<-factor(df_with_all_genic_sel$cell_line,levels = sorted_cell_lines)
      
      
      p1<-ggplot(data = df_with_all_genic_sel,aes(x=as.numeric(exp_ratio_nu),y=ratio,shape=plot_group))+geom_line(linewidth=0.3,color="black")+geom_point(size=1.5,color = "black")+theme_classic()+
      facet_wrap(~ cell_line)
      ggsave(file.path(pic_loc,condition,"linechat.pdf"),p1,width = 10,height = 7)
      
      
      #
      res1_raw<-res1
      res1_raw$"exp_ratio_nu"<-"all_genic"
      res1_raw$"group"<-"all_genic"
      #
      genic_res2_df_raw<-genic_res2_df
      genic_res2_df_raw$'judge'<-paste0(paste(genic_res2_df_raw$cell_line,genic_res2_df_raw$group,sep = "_"))
      sel_items<-as.character(sapply(X = sel_cell_lines1,FUN = function(x){paste0(x,"_high_exp_in_",x)}))
      genic_res2_df_raw<-genic_res2_df_raw[genic_res2_df_raw$judge%in%sel_items|genic_res2_df_raw$group%in%c('high_exp_in_all_celllines'),]
      colnames(genic_res2_df_raw)[1]<-"tgt_name"
      genic_res2_df_raw<-genic_res2_df_raw[,colnames(res1_raw)]
      #
      res3_raw<-res3
      res3_raw$"exp_ratio_nu"<-"lowest_exp"
      res3_raw$"group"<-"lowest_exp"
      colnames(res3_raw)[1]<-"tgt_name"
      #
      df_raw<-rbind(res1_raw,genic_res2_df_raw,res3_raw)
      df_raw$exp_ratio_nu[df_raw$exp_ratio_nu=='all_genic']=0.21
      df_raw$exp_ratio_nu[df_raw$exp_ratio_nu=='lowest_exp']=0.22
      df_raw$"plot_group"<-NA
      df_raw$plot_group[df_raw$group=="all_genic"]<-"random_genes"
      df_raw$plot_group[df_raw$group=="high_exp_in_all_celllines"]<-"overall_cell_lines"
      df_raw$plot_group[df_raw$group=="lowest_exp"]<-"lowest_exp"
      df_raw$plot_group[is.na(df_raw$plot_group)]<-"cell_line_spe"
      

      #---------STEP10, GO enrichment for high-exp genes-------
      ##GO enrichment
      set.seed(2025)
      library(org.Hs.eg.db)
      genelist_higher_001<-file.path("/media/fangzj/hard_disk3/DeepRloop_proj/down_ana/related_to_transcriptomics/compare_high_exp_genes/tss_all_cell_lines/",condition,"/gene_list/high_exp_ratio_0.01.txt")
      genelist_higher_001<-read.table(genelist_higher_001,sep = "\t",header = T)
      high_freq_peak_gene<-unique(genelist_higher_001$genesymbol)
      go_enrich<-clusterProfiler::enrichGO(gene = high_freq_peak_gene,
                                           ont = "all",
                                           keyType = "SYMBOL",
                                           OrgDb = org.Hs.eg.db,
                                           pAdjustMethod = "BH",
                                           pvalueCutoff = 0.05)
      go_simp<-clusterProfiler::simplify(go_enrich,cutoff=0.7,by="p.adjust",select_fun=min)
      
      p<-barplot(go_simp,
                  x="GeneRatio",
                  color="p.adjust",
                  showCategory=10,
                  split="ONTOLOGY",
                  label_format=Inf)+facet_grid(ONTOLOGY~.,space='free_y',scale='free_y')
      ggsave(filename =file.path(pic_loc,condition,"/GO_peak_001.pdf"),plot = p,width = 8,height = 6)


      #----STEP11, metaplot of low- and high-exp genes in R-loop profile
      
      if(condition=="condition3"){
        cell_lines_sel<-c("786-O","H1299","EWS502","U2OS","K562","MCF7","HeLa","U87","MDA231")
      }else{
        cell_lines_sel<-c("K562","HeLa")
      }
      
      genelist_higher_001<-file.path("/media/fangzj/hard_disk3/DeepRloop_proj/down_ana/related_to_transcriptomics/compare_high_exp_genes/tss_all_cell_lines/",condition,"/gene_list/high_exp_ratio_0.01.txt")
      genelist_higher_001<-read.table(genelist_higher_001,sep = "\t",header = T)
      high_freq_peak_gene<-unique(genelist_higher_001$genesymbol)
      #
      genelist_lower_001<-file.path("/media/fangzj/hard_disk3/DeepRloop_proj/down_ana/related_to_transcriptomics/compare_high_exp_genes/tss_all_cell_lines/",condition,"/gene_list/low_exp_ratio_0.01.txt")
      genelist_lower_001<-read.table(genelist_lower_001,sep = "\t",header = T)
      low_freq_peak_gene<-unique(genelist_lower_001$genesymbol)
      #
      data_meta<-"/media/fangzj/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/final_sample_meta_fil.csv"
      data_meta_df<-read.csv(data_meta,header = T,check.names = F)%>%as.data.frame()
      if(condition=="condition1"){
        sel_seq_modes<-c("DRIPc","DRIPc-HBD","DRNA","R-ChIP","RDIP","RLCnT-HBD","RR-ChIP","sDRIP","ssDRIP")
      }else if(condition=="condition3"){
        picked_cell_lines<-cell_lines_sel
        sel_seq_modes<-c("DRIP")
      }
      data_meta_sel<-subset(data_meta_df,mode%in%sel_seq_modes&(!tissue%in%c("JURKAT","HT1080")))
      data_meta_sel <- data_meta_sel[data_meta_sel$tissue%in%cell_lines_sel,]
      data_meta_sel$"bam_loc"<-file.path("/media/fangzj/hard_disk3/DeepRloop_proj/Preprocessing/DeepRloop_rawpeak/rlpipes_out/",data_meta_sel$mode,"bam",data_meta_sel$rlsample,paste0(data_meta_sel$rlsample,"_hg38.bam"))
      #
      library(org.Hs.eg.db)
      library(TxDb.Hsapiens.UCSC.hg38.knownGene)
      library(rtracklayer)
      library("metagene2")
      get_tss_region<-function(genes_sel){
        gene_ids <- AnnotationDbi::select(org.Hs.eg.db, keys=genes_sel,
                                               columns="ENTREZID", keytype="SYMBOL")$ENTREZID
        txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
        gene_ranges <- genes(txdb)[genes(txdb)$gene_id%in%gene_ids]
        ext<-3000
        tss <- promoters(gene_ranges, upstream = ext, downstream = ext) 
        return(tss)
      }
      set.seed(2025)
      min_gene_nu<-min(length(high_freq_peak_gene),length(low_freq_peak_gene))
      higher_exp_gr<-get_tss_region(high_freq_peak_gene[sample(length(high_freq_peak_gene),min_gene_nu)])
      lower_exp_gr<-get_tss_region(low_freq_peak_gene[sample(length(low_freq_peak_gene),min_gene_nu)])
      regions_grl<-GRangesList()
      regions_grl[["higher_exp_gr"]]<-higher_exp_gr
      regions_grl[["lower_exp_gr"]]<-lower_exp_gr
      
      
      #
      mg_ls<-list()
      for(i in 1:nrow(data_meta_sel)){
        print(i)
        rlsample<-data_meta_sel[i,"rlsample"]
        bam_file<-data_meta_sel[i,"bam_loc"]
        region<-regions_grl
        paired_end<-data_meta_sel[i,"paired_end"]
        mg<-metagene2$new(bam_files = bam_file,regions = region,cores = 24,paired_end = paired_end,assay='chipseq',force_seqlevels = TRUE)
        mg_ls[[rlsample]]<-mg
      }
      # plot_metagene(mg_all,facet_by=.~region_name)
      
      meta_plot_ls<-list()
      
      for(cell_line in unique(data_meta_sel$tissue)){
        rlsamples<-data_meta_sel[data_meta_sel$tissue==cell_line,"rlsample"]
        tmp<-lapply(rlsamples, FUN = function(name){
          mg_ls[[name]]$plot()+
            scale_color_manual(values = c("red","blue"))+
            ggtitle(paste(c("metagene_plot",name,cell_line),collapse = "-"))+
            theme_classic()
          })
        names(tmp)<-rlsamples
        meta_plot_ls[[cell_line]]<-tmp
      }
      
      lapply(X = names(meta_plot_ls),FUN = function(x){
        tmp<-meta_plot_ls[[x]]
        lapply(names(tmp), function(y){
          p<-tmp[[y]]
          ggsave(filename = file.path(pic_loc,condition,x,paste0(y,"_meta_gene.pdf")),plot = p,width = 10,height = 10)
        })
      })

}

get_pred_out(condition = "condition1")
get_pred_out(condition = "condition3")