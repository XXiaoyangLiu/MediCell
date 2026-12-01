setwd('/node1/liuxy/MediCell/method_compare/TWAS/output/pseudobulk_5/')
library(stringr)
library(dplyr)
library(parallel)
library(RhpcBLASctl)
blas_set_num_threads(4)
omp_set_num_threads(4)
Sys.setenv(OMP_NUM_THREADS = 4)
Sys.setenv(MKL_NUM_THREADS = 4)
Sys.setenv(OPENBLAS_NUM_THREADS = 4)
"%&%" <- function(a,b) paste(a,b, sep='')
argv <- commandArgs(trailingOnly = TRUE)
CELLTYPE <- argv[1]
CHROM <- argv[2]

snp_annot_file <- "/node1/liuxy/MediCell/pbmc/predictdb/usefile/split_chr/snp_annot/snp_annot.chr" %&% CHROM %&% ".txt"
gene_annot_file <- "/node1/liuxy/MediCell/pbmc/predictdb/usefile/gene/gene_annot.parsed.txt"
genotype_file <- "/node1/liuxy/MediCell/pbmc/predictdb/usefile/split_chr/genotype/genotype.chr" %&% CHROM %&% ".txt"
covariates_file <- "/node1/liuxy/MediCell/method_compare/TWAS/usefile/pseudobulk/cov/transposed_" %&% CELLTYPE %&% "_cov_971.tsv"
expression_file <- "/node1/liuxy/MediCell/method_compare/TWAS/usefile/pseudobulk_5/" %&% CELLTYPE %&% "_pseudobulk_TPM_971.txt"

prmtr <- data.frame(chrom = CHROM, snp_annot_file = snp_annot_file, gene_annot_file = gene_annot_file, genotype_file = genotype_file, covariates_file = covariates_file, expression_file = expression_file)
prmtr$celltype <- gsub(".*/transposed_(.*)_cov.*", "\\1", prmtr$covariates_file)
prmtr$prefix <- sub("transposed_(.*)_cov_\\d+\\.tsv", "\\1", basename(prmtr$covariates_file))
prmtr$prefix <- paste0("Model_training_", prmtr$prefix)
source("/node1/liuxy/add_plot/pbmc_compare/script/gtex_v7_nested_cv_elnet.R")
mapply(main,prmtr$snp_annot_file,prmtr$gene_annot_file,prmtr$genotype_file,prmtr$expression_file,as.character(prmtr$covariates_file),as.numeric(prmtr$chrom),prmtr$prefix,MoreArgs = list(null_testing = FALSE))
