# DESeq2 for every within-study pair of atlas/deseq_<condition>/pairs.tsv, high against low, as that study alone would
# analyse it. Writes <pair>.deseq.tsv (feature, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj).
#   Rscript scripts/run_deseq.R atlas/deseq_<condition> [...]
suppressMessages(library(DESeq2))
for (dir in commandArgs(trailingOnly = TRUE)) {
  pairs <- read.delim(file.path(dir, "pairs.tsv"), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(pairs))) {
    p <- pairs$pair[i]
    counts <- as.matrix(read.delim(file.path(dir, paste0(p, ".counts.tsv")), row.names = 1, check.names = FALSE))
    s <- read.delim(file.path(dir, paste0(p, ".samples.tsv")), row.names = 1, stringsAsFactors = FALSE)
    s <- s[colnames(counts), , drop = FALSE]
    s$side <- factor(s$side, levels = c("low", "high")); s$strain <- factor(s$strain)
    dds <- suppressMessages(DESeq(DESeqDataSetFromMatrix(round(counts), s, as.formula(pairs$design[i])), quiet = TRUE))
    r <- as.data.frame(results(dds, contrast = c("side", "high", "low")))
    write.table(cbind(feature = rownames(r), r), file.path(dir, paste0(p, ".deseq.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    cat(dir, p, ":", sum(r$padj < 0.05, na.rm = TRUE), "genes at padj < 0.05\n")
  }
}
