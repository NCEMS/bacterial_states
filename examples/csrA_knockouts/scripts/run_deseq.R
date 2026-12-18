# DESeq2 of the csrA mutant against the wild type in every study of DIR (deseq_<study>.counts.tsv, deseq_<study>.samples.tsv
# from scripts/deseq_inputs.py), as that study alone would analyse it. Writes deseq_<study>.deseq.tsv (feature, baseMean,
# log2FoldChange, lfcSE, stat, pvalue, padj).
#   Rscript scripts/run_deseq.R atlas
suppressMessages(library(DESeq2))
dir <- commandArgs(trailingOnly = TRUE)[1]
for (f in list.files(dir, pattern = "^deseq_.*\\.counts\\.tsv$")) {
  study <- sub("\\.counts\\.tsv$", "", f)        # with the prefix deseq_
  counts <- as.matrix(read.delim(file.path(dir, f), row.names = 1, check.names = FALSE))
  s <- read.delim(file.path(dir, paste0(study, ".samples.tsv")), row.names = 1, stringsAsFactors = FALSE)
  s <- s[colnames(counts), , drop = FALSE]
  s$csrA <- factor(s$csrA, levels = c("wild_type", "csrA_mutant"))
  dds <- suppressMessages(DESeq(DESeqDataSetFromMatrix(round(counts), s, ~ csrA), quiet = TRUE))
  r <- as.data.frame(results(dds, contrast = c("csrA", "csrA_mutant", "wild_type")))
  write.table(cbind(feature = rownames(r), r), file.path(dir, paste0(study, ".deseq.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sub("^deseq_", "", study), ":", sum(r$padj < 0.05 & abs(r$log2FoldChange) >= 1, na.rm = TRUE), "genes at padj < 0.05 and two-fold\n")
}
