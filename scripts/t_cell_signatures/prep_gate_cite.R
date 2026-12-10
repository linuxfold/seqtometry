# Extract published gate barcodes and their corresponding original RNA counts.
suppressPackageStartupMessages(library(SeuratObject))
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
ref <- readRDS(args[1])
files <- list.files(args[2], pattern = "_citeseq\\.txt$", full.names = TRUE)
labels <- do.call(rbind, lapply(files, function(path) {
  data.frame(cell_id = readLines(path),
             source_gate = sub("_citeseq\\.txt$", "", basename(path)))
}))

meta <- slot(ref, "meta.data")
stopifnot(!anyDuplicated(labels$cell_id), !anyDuplicated(rownames(meta)),
          all(labels$cell_id %in% rownames(meta)))
keep <- c("sample_id", "Status_on_day_collection_summary")
meta <- meta[labels$cell_id, keep, drop = FALSE]
write.table(cbind(labels, meta), file.path(args[3], "labels.tsv"),
            quote = FALSE, sep = "\t", row.names = FALSE)

rna <- slot(ref, "assays")[["RNA"]]
counts <- slot(rna, "counts")
stopifnot(!anyDuplicated(colnames(counts)), all(labels$cell_id %in% colnames(counts)))
x <- counts[, labels$cell_id, drop = FALSE]
stopifnot(identical(colnames(x), labels$cell_id), !anyDuplicated(rownames(x)),
          all(is.finite(x@x)), all(x@x >= 0), all(x@x == floor(x@x)), all(colSums(x) > 0))
writeLines(rownames(x), file.path(args[3], "genes.txt"))
writeMM(x, file.path(args[3], "genes_by_cells.mtx"))
