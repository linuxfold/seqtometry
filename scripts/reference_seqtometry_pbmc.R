# Run the released PBMC workflow against a local 10x PBMC3k Matrix Market folder.
# Rscript reference_seqtometry_pbmc.R TENX_DIR OUTPUT_DIR SEQTOMETRY_RELEASE_SOURCE [SEED]
# Set SEQTOMETRY_SAVE_INTERMEDIATES=1 to keep full normalized and imputed matrices.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 3:4) {
    stop("Expected TENX_DIR OUTPUT_DIR SEQTOMETRY_RELEASE_SOURCE [SEED]")
}
input <- normalizePath(args[[1]])
output <- args[[2]]
release <- normalizePath(args[[3]])
seed <- if (length(args) == 4L) as.integer(args[[4]]) else 1L
stopifnot(!is.na(seed))
dir.create(output, recursive = TRUE, showWarnings = FALSE)
output <- normalizePath(output)
keep_intermediates <- identical(Sys.getenv("SEQTOMETRY_SAVE_INTERMEDIATES"), "1")

# The released R functions and C++ kernel are used verbatim. Attach their
# declared imports, including the sparse MatrixGenerics implementations.
suppressPackageStartupMessages({
    library(Matrix)
    library(MatrixGenerics)
    library(sparseMatrixStats)
    library(checkmate)
    library(zeallot)
    library(purrr)
    library(RSpectra)
    library(RcppHNSW)
    library(future.apply)
    library(data.table)
})
`%<-%` <- zeallot::`%<-%` # future exports an unrelated operator with the same name.
Rcpp::sourceCpp(file.path(release, "src", "wks.cpp"))
source(file.path(release, "R", "impute.R"))
source(file.path(release, "R", "score.R"))
future::plan("sequential")
options(future.globals.maxSize = 1024^3)

member <- function(name) {
    plain <- file.path(input, name)
    if (file.exists(plain)) return(file(plain, open = "rt"))
    if (file.exists(paste0(plain, ".gz"))) return(gzfile(paste0(plain, ".gz"), open = "rt"))
    stop("Missing 10x member: ", name)
}
read_member <- function(name, read) {
    con <- member(name)
    on.exit(close(con))
    read(con)
}
feature_name <- if (any(file.exists(file.path(input, c("features.tsv", "features.tsv.gz"))))) {
    "features.tsv"
} else {
    "genes.tsv"
}
features <- read_member(feature_name, function(con)
    read.delim(con, header = FALSE, colClasses = "character", quote = "", comment.char = ""))
barcodes <- read_member("barcodes.tsv", readLines)
gex <- as(read_member("matrix.mtx", Matrix::readMM), "CsparseMatrix")
stopifnot(nrow(features) == nrow(gex), length(barcodes) == ncol(gex), !anyDuplicated(barcodes))
if (ncol(features) >= 3L) {
    is_rna <- features[[3L]] == "Gene Expression"
    gex <- gex[is_rna, , drop = FALSE]
    features <- features[is_rna, , drop = FALSE]
}
dimnames(gex) <- list(features[[2L]], barcodes)
sets <- read.delim(file.path(release, "vignettes", "signatures.tsv"))
sig <- setNames(strsplit(sets$value, ",", fixed = TRUE), sets$name)

message("QC and normalization")
qc <- scuttle::perCellQCMetrics(gex, subsets = list(Mito = grep("^MT-", rownames(gex))))
filters <- scuttle::perCellQCFilters(qc, sub.fields = "subsets_Mito_percent")
retained <- !filters$discard
kept <- gex[, retained, drop = FALSE]
normalized <- scuttle::normalizeCounts(kept)
size_factors <- rep(NA_real_, ncol(gex))
factors <- scuttle::librarySizeFactors(kept)
# normalizeCounts centers its default librarySizeFactors a second time before division.
size_factors[retained] <- factors / mean(factors)
cells <- data.frame(barcode = barcodes, counts = qc$sum, detected = qc$detected,
    mitochondrial_percent = qc$subsets_Mito_percent, low_library = as.logical(filters$low_lib_size),
    low_features = as.logical(filters$low_n_features), high_mito = as.logical(filters$high_subsets_Mito_percent),
    discard = filters$discard, size_factor = size_factors)
# Write binary64 round-trippable numeric CSV. write.csv's default uses 15 significant digits.
write_precise <- function(x, filename) {
    x <- as.data.frame(x, check.names = FALSE)
    for (name in names(x)) {
        if (is.numeric(x[[name]])) {
            x[[name]] <- ifelse(is.na(x[[name]]), NA_character_, sprintf("%.17g", x[[name]]))
        }
    }
    write.csv(x, file.path(output, filename), row.names = FALSE, na = "")
}
write_precise(cells, "qc.csv")
thresholds <- lapply(filters[1:3], function(f) attr(f, "thresholds"))
writeLines(capture.output(print(thresholds)), file.path(output, "qc-thresholds.txt"))
if (keep_intermediates) saveRDS(normalized, file.path(output, "normalized.rds"), compress = FALSE)

message("MAGIC")
# The vignette leaves the seed unset. Set it immediately before the stochastic
# numerical operations so the independently executed pipelines can be compared.
set.seed(seed)
ref <- impute(normalized, env_ret = TRUE, verbose = TRUE)
imp <- ref$imp
dft <- ref$dft
rm(ref)
gc()
if (keep_intermediates) saveRDS(imp, file.path(output, "imputed.rds"), compress = FALSE)

message("Scoring retained cells and the T/B double-negative gate")
all_scores <- score(imp, sig[c("T cell", "B cell")])
stopifnot(identical(all_scores$id, barcodes[retained]))
gate <- with(all_scores, `T cell` < 0.5 & `B cell` < 0.5)
gated_scores <- score(imp[, gate, drop = FALSE], sig[c("NK cell", "Monocyte")])
stopifnot(identical(gated_scores$id, all_scores$id[gate]))
setnames(all_scores, "id", "cell_id")
setnames(gated_scores, "id", "cell_id")
write_precise(all_scores, "all-scores.csv")
write_precise(gated_scores, "gate-scores.csv")
summary <- data.frame(seed = seed, input_cells = ncol(gex), input_features = nrow(gex),
    retained_cells = ncol(normalized), discarded_cells = sum(filters$discard),
    imputed_features = nrow(imp), diffusion_steps = dft, double_negative = sum(gate))
write_precise(summary, "reference-summary.csv")
release_version <- read.dcf(file.path(release, "DESCRIPTION"))[1, "Version"]
writeLines(c(paste("Seqtometry source version", release_version),
    capture.output(sessionInfo())), file.path(output, "session-info.txt"))
print(summary)
