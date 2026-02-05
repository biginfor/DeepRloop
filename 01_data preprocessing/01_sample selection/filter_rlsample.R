load('D://workdir/Deep_Rloop_revision/RLHub_file/rlsamples.rda')
library("dplyr")
library("plyr")
library('rlist')
#01-keep hg38 left
human_samples<-rlsamples[rlsamples$genome=="hg38",]
all_genotypes<-paste(unique(human_samples$genotype),collapse = ";")
#View(as.data.frame(sort(unique(human_samples$genotype))))
#02-keep WT-like left
no_muts<-human_samples[human_samples$genotype%in%c("D210N","delta-HC","RNHdFLAG","shCTR","shCTRL","WKKD","WT"),]
no_muts_suppl<-no_muts
no_muts_suppl$other[no_muts_suppl$rlsample%in%c('SRX7582144','SRX7582143','SRX4671912','SRX4671914','SRX4671915')]<-'NT'
no_muts_suppl$other[no_muts_suppl$rlsample%in%c('SRX4671916','SRX4671917')]<-'S9.6-DRIP-RNaseH'
no_muts_suppl$other[no_muts_suppl$rlsample%in%c('SRX4671918','SRX4671919')]<-'m6A-DRIP'
no_muts_suppl$other[no_muts_suppl$rlsample%in%c('SRX4671920','SRX4671921')]<-'m6A-DRIP-RNaseH'
no_muts_suppl$other[no_muts_suppl$rlsample=='SRX6451999']<-'IGG1'
no_muts_suppl$other[no_muts_suppl$rlsample=='SRX6452000']<-'IGG2'
all_treats<-paste(unique(no_muts_suppl$other),collapse = ";")
#View(as.data.frame(sort(unique(no_muts_suppl$other))))

######
#03-keep NT-like left
treatment_info<-read.csv("D://workdir/Deep_Rloop_revision/Upstream_processing/treatment_info.csv")
NT_samples<-no_muts_suppl
NT_samples<-NT_samples[NT_samples$other%in%treatment_info$treatment[treatment_info$control=='yes'],]

#04-keep the double TRUE left
Pos_samples<-NT_samples[NT_samples$label=='POS'&NT_samples$prediction=='POS',]
#make rep groups
sample_group<-paste(Pos_samples$study,Pos_samples$mode,Pos_samples$condition,Pos_samples$tissue,Pos_samples$control,sep = "__")
Pos_samples$sample_group<-sample_group
Pos_samples<-Pos_samples
sel_cols<-c("rlsample","label","mode","lab","tissue","genotype","other","PMID","family","ip_type","strand_specific","study","paired_end","read_length","control","eff_genome_size","sample_group")
#write.table(Pos_samples[,sel_cols],"D://workdir/Deep_Rloop_revision/Upstream_processing/final_sample_meta.csv",quote = F,row.names = F,col.names = T,na = '',sep = ",")

Pos_samples_ls<-list()
for( i in unique(Pos_samples$mode)){
  print(paste('Processing mode',i))
  rl_samples_sel<-Pos_samples[Pos_samples$mode==i,]
  rl_samples_meta<-matrix(data = NA,nrow = nrow(rl_samples_sel),ncol = 6,dimnames = list(NULL,c('experiment', 'control', 'genome', 'mode','name','strand_specific')))%>%as.data.frame()
  rl_samples_meta$experiment<-rl_samples_sel$rlsample
  inputs<-NT_samples[match(rl_samples_meta$experiment,NT_samples$rlsample),'control']%>%unlist()
  tissues<-NT_samples[match(rl_samples_meta$experiment,NT_samples$rlsample),'tissue']%>%unlist()
  rl_samples_meta$control<-inputs
  rl_samples_meta$genome<-'hg38'
  rl_samples_meta$mode<-i
  rl_samples_meta$name<-paste(rl_samples_sel$rlsample,tissues,sep = "__")
  rl_samples_meta$strand_specific<-NT_samples[match(rl_samples_meta$experiment,NT_samples$rlsample),'strand_specific']%>%unlist()
  rl_samples_meta$strand_specific<-mapvalues(x = rl_samples_meta$strand_specific,from = c("TRUE","FALSE"),to = c("yes","no"),warn_missing = F)
  Pos_samples_ls[[i]]<-rl_samples_meta
  write.csv(rl_samples_meta,file = paste0('D://workdir/Deep_Rloop_revision/Upstream_processing/samples_meta/',i,"_samples.csv"),quote = F,na = '',row.names = F)
}
Pos_samples_meta<-list.rbind(Pos_samples_ls)
save(Pos_samples_meta,file = "D://workdir/Deep_Rloop_revision/Upstream_processing/samples_meta/Pos_samples_meta.RData")