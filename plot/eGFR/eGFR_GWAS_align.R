##eGFR Karczewski
##算zscore，db和dosage等位基因顺序相反的SNP beta取负值
library(data.table)
library(stringr)
a=fread("/node1/liuxy/add_plot/allimmu_TWAS/new/usefile/eGFR_Karczewski/GCST90691925.tsv.gz")
db_an=fread("/node1/liuxy/chplot/combind_plasma_B/genotype/usefile/snp_annotation.txt")
colnames(a)[colnames(a) == "chromosome"] <- "chrom"
colnames(a)[colnames(a) == "base_pair_location"] <- "pos"
a <- a[a$chrom %in% c(1:22)]
a$chrom=as.numeric(a$chrom)
db_an$Pos=as.numeric(db_an$Pos)
#db_an$chromosome=as.numeric(db_an$chromosome)

###匹配alle
# 首先，基于CHROM和POS，合并sig_a和db_an，
merged <- merge(a, db_an,
                #by.x = c("#CHROM", "POS"),   
                by.x = c("chrom", "pos"),
                by.y = c("chromosome", "Pos"),   
                all = FALSE)  #5210246 SNPs

# 筛选出满足条件的行  
condition <- merged$ref_vcf == merged$effect_allele & merged$alt_vcf == merged$other_allele
str(which(condition))
merged$other_allele[condition]=merged$ref_vcf[condition]
merged$effect_allele[condition]=merged$alt_vcf[condition]
merged$beta[which(condition)]=-merged$beta[which(condition)]
merged$P.value <- 10 ^ (-merged$neg_log_10_p_value)
sig_a_alle=merged[,-c('ref_vcf','alt_vcf','snp_id_originalVCF')] #提取出sig_a
colnames(sig_a_alle)[colnames(sig_a_alle) == "standard_error"] <- "se"
###求zscore
sig_a_alle$zscore <- sig_a_alle$beta / sig_a_alle$se
sig_a_alle_clean <- sig_a_alle[!is.na(sig_a_alle$zscore) & sig_a_alle$beta != 0 & sig_a_alle$se != 0, ]

fwrite(sig_a_alle_clean, file = "/node1/liuxy/MediCell/trait_compare_2/eGFR/usefile/eGFR_Karczewski_aligned_with_pbmcdb.txt.gz",sep='\t')

#eGFR_Karczewski_serum_creatinine pbmc
library(data.table)
library(stringr)
a=fread("/node1/liuxy/MediCell/trait_compare/eGFR/usefile/GCST90691923.tsv.gz")
db_an=fread("/node1/liuxy/chplot/combind_plasma_B/genotype/usefile/snp_annotation.txt")
colnames(a)[colnames(a) == "chromosome"] <- "chrom"
colnames(a)[colnames(a) == "base_pair_location"] <- "pos"
a <- a[a$chrom %in% c(1:22)]
a$chrom=as.numeric(a$chrom)
db_an$Pos=as.numeric(db_an$Pos)
#db_an$chromosome=as.numeric(db_an$chromosome)

###匹配alle
# 首先，基于CHROM和POS，合并sig_a和db_an，
merged <- merge(a, db_an,
                #by.x = c("#CHROM", "POS"),   
                by.x = c("chrom", "pos"),
                by.y = c("chromosome", "Pos"),   
                all = FALSE)  #5210246 SNPs

# 筛选出满足条件的行  
condition <- merged$ref_vcf == merged$effect_allele & merged$alt_vcf == merged$other_allele
str(which(condition))
merged$other_allele[condition]=merged$ref_vcf[condition]
merged$effect_allele[condition]=merged$alt_vcf[condition]
merged$beta[which(condition)]=-merged$beta[which(condition)]
merged$P.value <- 10 ^ (-merged$neg_log_10_p_value)
sig_a_alle=merged[,-c('ref_vcf','alt_vcf','snp_id_originalVCF')] #提取出sig_a
colnames(sig_a_alle)[colnames(sig_a_alle) == "standard_error"] <- "se"
###求zscore
sig_a_alle$zscore <- sig_a_alle$beta / sig_a_alle$se
sig_a_alle_clean <- sig_a_alle[!is.na(sig_a_alle$zscore) & sig_a_alle$beta != 0 & sig_a_alle$se != 0, ]

fwrite(sig_a_alle_clean, file = "/node1/liuxy/MediCell/trait_compare_2/eGFR/usefile/serum_creatinine_eGFR_Karczewski_aligned_with_pbmcdb.txt.gz",sep='\t')


#eGFR_Karczewski_cystatin_c pbmc
library(data.table)
library(stringr)
a=fread("/node1/liuxy/MediCell/trait_compare/eGFR/usefile/GCST90691924.tsv.gz")
db_an=fread("/node1/liuxy/chplot/combind_plasma_B/genotype/usefile/snp_annotation.txt")
colnames(a)[colnames(a) == "chromosome"] <- "chrom"
colnames(a)[colnames(a) == "base_pair_location"] <- "pos"
a <- a[a$chrom %in% c(1:22)]
a$chrom=as.numeric(a$chrom)
db_an$Pos=as.numeric(db_an$Pos)
#db_an$chromosome=as.numeric(db_an$chromosome)

###匹配alle
# 首先，基于CHROM和POS，合并sig_a和db_an，
merged <- merge(a, db_an,
                #by.x = c("#CHROM", "POS"),   
                by.x = c("chrom", "pos"),
                by.y = c("chromosome", "Pos"),   
                all = FALSE)  #5210246 SNPs

# 筛选出满足条件的行  
condition <- merged$ref_vcf == merged$effect_allele & merged$alt_vcf == merged$other_allele
str(which(condition))
merged$other_allele[condition]=merged$ref_vcf[condition]
merged$effect_allele[condition]=merged$alt_vcf[condition]
merged$beta[which(condition)]=-merged$beta[which(condition)]
merged$P.value <- 10 ^ (-merged$neg_log_10_p_value)
sig_a_alle=merged[,-c('ref_vcf','alt_vcf','snp_id_originalVCF')] #提取出sig_a
colnames(sig_a_alle)[colnames(sig_a_alle) == "standard_error"] <- "se"
###求zscore
sig_a_alle$zscore <- sig_a_alle$beta / sig_a_alle$se
sig_a_alle_clean <- sig_a_alle[!is.na(sig_a_alle$zscore) & sig_a_alle$beta != 0 & sig_a_alle$se != 0, ]

fwrite(sig_a_alle_clean, file = "/node1/liuxy/MediCell/trait_compare_2/eGFR/usefile/cystatin_c_eGFR_Karczewski_aligned_with_pbmcdb.txt.gz",sep='\t')

#eGFR kidney(原本生成它的脚本是"/node1/liuxy/MediCell/trait_compare/eGFR/script/GWAS_eGFR_2.r"，但是输出的时候把GCST90691925写成了GCST90474052，所以"/node1/liuxy/MediCell/trait_compare/eGFR/usefile/eGFR_GWAS/GCST90474052_glom_withdb_2.tsv.gz"是对的。重新整理一下成现在的)
##算zscore，db和dosage等位基因顺序相反的SNP beta取负值
library(data.table)
library(stringr)
a=fread("/node1/liuxy/add_plot/allimmu_TWAS/new/usefile/eGFR_Karczewski/GCST90691925.tsv.gz")
db_an=fread("/node1/liuxy/test_peer_glom/exp0.2/predictDB/usefile/new_gt/snp_annotation.txt")
colnames(a)[colnames(a) == "chromosome"] <- "chrom"
colnames(a)[colnames(a) == "base_pair_location"] <- "pos"
a <- a[a$chrom %in% c(1:22)]
a$chrom=as.numeric(a$chrom)
db_an$Pos=as.numeric(db_an$Pos)
#db_an$chromosome=as.numeric(db_an$chromosome)

###匹配alle
# 首先，基于CHROM和POS，合并sig_a和db_an，
merged <- merge(a, db_an,
                #by.x = c("#CHROM", "POS"),   
                by.x = c("chrom", "pos"),
                by.y = c("chromosome", "Pos"),   
                all = FALSE)  #5210246 SNPs

# 筛选出满足条件的行  
condition <- merged$ref_vcf == merged$effect_allele & merged$alt_vcf == merged$other_allele
str(which(condition))
merged$other_allele[condition]=merged$ref_vcf[condition]
merged$effect_allele[condition]=merged$alt_vcf[condition]
merged$beta[which(condition)]=-merged$beta[which(condition)]
merged$P.value <- 10 ^ (-merged$neg_log_10_p_value)
sig_a_alle=merged[,-c('ref_vcf','alt_vcf','snp_id_originalVCF')] #提取出sig_a
colnames(sig_a_alle)[colnames(sig_a_alle) == "standard_error"] <- "se"
###求zscore
sig_a_alle$zscore <- sig_a_alle$beta / sig_a_alle$se
sig_a_alle_clean <- sig_a_alle[!is.na(sig_a_alle$zscore) & sig_a_alle$beta != 0 & sig_a_alle$se != 0, ]

fwrite(sig_a_alle_clean, file = "/node1/liuxy/MediCell/trait_compare_2/eGFR/usefile/eGFR_Karczewski_aligned_with_kidneydb.txt.gz",sep='\t')
  

##eGFR Karczewski_serum_creatinine
##算zscore，db和dosage等位基因顺序相反的SNP beta取负值
library(data.table)
library(stringr)
a=fread("/node1/liuxy/MediCell/trait_compare/eGFR/usefile/GCST90691923.tsv.gz")
db_an=fread("/node1/liuxy/test_peer_glom/exp0.2/predictDB/usefile/new_gt/snp_annotation.txt")
colnames(a)[colnames(a) == "chromosome"] <- "chrom"
colnames(a)[colnames(a) == "base_pair_location"] <- "pos"
a <- a[a$chrom %in% c(1:22)]
a$chrom=as.numeric(a$chrom)
db_an$Pos=as.numeric(db_an$Pos)
#db_an$chromosome=as.numeric(db_an$chromosome)

###匹配alle
# 首先，基于CHROM和POS，合并sig_a和db_an，
merged <- merge(a, db_an,
                #by.x = c("#CHROM", "POS"),   
                by.x = c("chrom", "pos"),
                by.y = c("chromosome", "Pos"),   
                all = FALSE)  #5210246 SNPs

# 筛选出满足条件的行  
condition <- merged$ref_vcf == merged$effect_allele & merged$alt_vcf == merged$other_allele
str(which(condition))
merged$other_allele[condition]=merged$ref_vcf[condition]
merged$effect_allele[condition]=merged$alt_vcf[condition]
merged$beta[which(condition)]=-merged$beta[which(condition)]
merged$P.value <- 10 ^ (-merged$neg_log_10_p_value)
sig_a_alle=merged[,-c('ref_vcf','alt_vcf','snp_id_originalVCF')] #提取出sig_a
colnames(sig_a_alle)[colnames(sig_a_alle) == "standard_error"] <- "se"
###求zscore
sig_a_alle$zscore <- sig_a_alle$beta / sig_a_alle$se
sig_a_alle_clean <- sig_a_alle[!is.na(sig_a_alle$zscore) & sig_a_alle$beta != 0 & sig_a_alle$se != 0, ]

fwrite(sig_a_alle_clean, file = "/node1/liuxy/MediCell/trait_compare_2/eGFR/usefile/serum_creatinine_eGFR_Karczewski_aligned_with_kidneydb.txt.gz",sep='\t')
  
##eGFR Karczewski_cystatin_c
##算zscore，db和dosage等位基因顺序相反的SNP beta取负值
library(data.table)
library(stringr)
a=fread("/node1/liuxy/MediCell/trait_compare/eGFR/usefile/GCST90691924.tsv.gz")
db_an=fread("/node1/liuxy/test_peer_glom/exp0.2/predictDB/usefile/new_gt/snp_annotation.txt")
colnames(a)[colnames(a) == "chromosome"] <- "chrom"
colnames(a)[colnames(a) == "base_pair_location"] <- "pos"
a <- a[a$chrom %in% c(1:22)]
a$chrom=as.numeric(a$chrom)
db_an$Pos=as.numeric(db_an$Pos)
#db_an$chromosome=as.numeric(db_an$chromosome)

###匹配alle
# 首先，基于CHROM和POS，合并sig_a和db_an，
merged <- merge(a, db_an,
                #by.x = c("#CHROM", "POS"),   
                by.x = c("chrom", "pos"),
                by.y = c("chromosome", "Pos"),   
                all = FALSE)  #5210246 SNPs

# 筛选出满足条件的行  
condition <- merged$ref_vcf == merged$effect_allele & merged$alt_vcf == merged$other_allele
str(which(condition))
merged$other_allele[condition]=merged$ref_vcf[condition]
merged$effect_allele[condition]=merged$alt_vcf[condition]
merged$beta[which(condition)]=-merged$beta[which(condition)]
merged$P.value <- 10 ^ (-merged$neg_log_10_p_value)
sig_a_alle=merged[,-c('ref_vcf','alt_vcf','snp_id_originalVCF')] #提取出sig_a
colnames(sig_a_alle)[colnames(sig_a_alle) == "standard_error"] <- "se"
###求zscore
sig_a_alle$zscore <- sig_a_alle$beta / sig_a_alle$se
sig_a_alle_clean <- sig_a_alle[!is.na(sig_a_alle$zscore) & sig_a_alle$beta != 0 & sig_a_alle$se != 0, ]

fwrite(sig_a_alle_clean, file = "/node1/liuxy/MediCell/trait_compare_2/eGFR/usefile/cystatin_c_eGFR_Karczewski_aligned_with_kidneydb.txt.gz",sep='\t')
