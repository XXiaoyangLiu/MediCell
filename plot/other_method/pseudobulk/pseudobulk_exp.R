library("Seurat")
library("dplyr")

data <- readRDS('/node1/liuxy/chplot/combind_plasma_B/cibersort/usefile/pbmc_14_CellType_geneID_ProCoding.rds')
Gene_pos <- read.csv("/node1/liuxy/index/gene_pos_grch37.82.csv")
coding_ENSG <- Gene_pos[Gene_pos$gene_type %in% "protein_coding",]
random_samples  <- c('395_396', '222_223', '888_889', '564_565', '981_982', '358_359', '962_963', '353_354', '653_654', '610_611')

extracted_data_971samples <- data[, !data@meta.data$individual %in% random_samples]
#合并细胞类型后的是7_CellType
saveRDS(extracted_data_971samples,'/node1/liuxy/chplot/combind_plasma_B/cibersort/usefile/pbmc_14_CellType_971samples.rds')

rm(list=ls())
library(grid)
library(Matrix)
#library(GenomicFiles)
library(dplyr)
library(reshape2)
library(RColorBrewer)
#library(Rtsne)
library(GenomicRanges)
library(gridExtra)
library(dplyr)
library(GenomicFeatures)#yes!!是这个包
library(txdbmaker)

- 971samples pseudobulk and TPM：
```r
#pseudobulk:Sum
library(scater)
library(Seurat)
library(tidyverse)
library(cowplot)
library(Matrix.utils)
library(edgeR)
library(dplyr)
library(magrittr)
library(Matrix)
library(purrr)
library(reshape2)
library(S4Vectors)
library(tibble)
library(SingleCellExperiment)
library(Matrix)

data <- readRDS('/node1/liuxy/chplot/combind_plasma_B/cibersort/usefile/pbmc_14_CellType_971samples.rds')
counts <- data@assays$RNA@counts
meta   <- data@meta.data
cell_types <- unique(meta$cell_label)

for(ct in cell_types) {
  cat("Processing cell type:", ct, "\n")
  idx <- meta$cell_label == ct
  sub_counts <- counts[, idx, drop=FALSE]
  sub_meta   <- meta[idx, ]
  sample_ids <- unique(sub_meta$individual)
  sample_ids <- sort(sample_ids)
  pb <- matrix(0,
               nrow = nrow(sub_counts),
               ncol = length(sample_ids),
               dimnames = list(rownames(sub_counts), sample_ids))
  for(sid in sample_ids) {
    cells <- which(sub_meta$individual == sid)
    if(length(cells) > 0) {
      pb[, sid] <- rowSums(sub_counts[, cells, drop=FALSE])
    }
  }
  out_count <- paste0("/node1/liuxy/MediCell/method_compare/TWAS/usefile/pseudobulk_5/", ct, "_pseudobulk_rawCount_971.txt")
  write.table(as.matrix(pb), file = out_count, sep = "\t", row.names = TRUE, col.names = NA, quote = FALSE)
}

gene_effective_len = read.csv('/node1/zhaoq/scTWAS_PBMC/CIBERSORTx/geneid_efflen_gtf.txt', sep='\t')
gene_effective_len = na.omit(gene_effective_len)

cell_types <- c("CD4all","CD4effCM","CD4TGFbStim","CD8eff","CD8all","CD8unknown","NKmat","NKact","Plasma","Bmem","BimmNaive","MonoC","MonoNC","DC")
for(ct in cell_types){
  input_file = paste0("/node1/liuxy/MediCell/method_compare/TWAS/usefile/pseudobulk_5/", ct, "_pseudobulk_rawCount_971.txt")
  mycounts <- read.csv(input_file, sep='\t', check.names = FALSE, row.name = "")
  mycounts$geneLength = gene_effective_len[match(rownames(mycounts), gene_effective_len$geneid),2]
  kb <- mycounts$geneLength / 1000
  countdata <- mycounts[, !colnames(mycounts) %in% "geneLength"]
  rpk <- countdata / kb
  tpm <- t(t(rpk)/colSums(rpk) * 1000000)
  tpm <- as.data.frame(tpm)
  tpm$GeneID <- rownames(tpm)  
  tpm <- tpm[, c("GeneID", setdiff(names(tpm), "GeneID"))]
  rownames(tpm) <- tpm$GeneID
  tpm$GeneID <- NULL
  tpm <- t(tpm)
  rownames(tpm) <- paste0("X", rownames(tpm))
  output_file = paste0("/node1/liuxy/MediCell/method_compare/TWAS/usefile/pseudobulk_5/", ct, "_pseudobulk_TPM_971.txt")
  write.table(tpm, file = output_file, sep = "\t", row.names = TRUE)
}
