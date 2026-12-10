# Run the released R scorer from a 10x folder, or from an independently prepared RDS.
# Rscript reference_tissue_scores.R RELEASE INPUT GMT OUT.csv MODE [BARCODES.txt] [raw|scaled]
# BARCODES.txt selects the evaluation population, in order, before processing.
# Set SEQTOMETRY_SAVE_REFERENCE_MATRIX to save a prepared matrix for additional signatures.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5L || length(args) > 7L) stop("Expected RELEASE INPUT GMT OUT.csv MODE [BARCODES.txt] [raw|scaled]")
release <- normalizePath(args[[1L]])
input <- normalizePath(args[[2L]])
prepare_only <- args[[3L]] == "-"
gmt <- if (!prepare_only) normalizePath(args[[3L]])
output <- args[[4L]]
mode <- match.arg(args[[5L]], c("as-supplied", "normalize", "qc-normalize", "qc-normalize-magic", "reference-rds", "reference-csc"))
scaling <- if (length(args) >= 7L) match.arg(args[[7L]], c("raw", "scaled")) else "scaled"
dir.create(dirname(output), recursive=TRUE, showWarnings=FALSE)
start <- proc.time()[["elapsed"]]
suppressPackageStartupMessages({
    library(Matrix)
    library(MatrixGenerics)
    library(sparseMatrixStats)
    library(checkmate)
    library(data.table)
    library(future.apply)
})
Rcpp::sourceCpp(file.path(release, "src", "wks.cpp"))
source(file.path(release, "R", "score.R"))
future::plan("sequential")
options(future.globals.maxSize = Inf)

read_member <- function(input, name, reader) {
    path <- file.path(input, name)
    con <- if (file.exists(path)) file(path, open="rt") else gzfile(paste0(path, ".gz"), open="rt")
    on.exit(close(con))
    reader(con)
}
read_tenx <- function(input) {
    feature_file <- if (any(file.exists(file.path(input,c("features.tsv","features.tsv.gz"))))) "features.tsv" else "genes.tsv"
    features <- read_member(input, feature_file, function(con) read.delim(con, header=FALSE,
        colClasses="character", quote="", comment.char=""))
    ids <- read_member(input, "barcodes.tsv", readLines)
    mat <- as(read_member(input, "matrix.mtx", Matrix::readMM),"CsparseMatrix")
    stopifnot(nrow(features)==nrow(mat), length(ids)==ncol(mat), !anyDuplicated(ids))
    if (ncol(features) >= 3L) {
        keep <- features[[3L]] == "Gene Expression"
        mat <- mat[keep,,drop=FALSE]
        features <- features[keep,,drop=FALSE]
    }
    dimnames(mat) <- list(features[[2L]], ids)
    mat
}
read_csc <- function(folder) {
    genes <- read.delim(file.path(folder, "features.tsv"), header=FALSE, colClasses="character",
                        quote="", comment.char="")[[2]]
    ids <- readLines(file.path(folder, "barcodes.tsv"))
    con <- file(file.path(folder, "expression.csc"), "rb")
    on.exit(close(con))
    size <- readBin(con, integer(), n=3, size=4, endian="little")
    stopifnot(length(size)==3L, size[1L]==length(genes), size[2L]==length(ids), size[3L]>=0L)
    ptr <- readBin(con, integer(), n=size[2L]+1L, size=4, endian="little")
    idx <- readBin(con, integer(), n=size[3L], size=4, endian="little")
    x <- readBin(con, numeric(), n=size[3L], size=8, endian="little")
    stopifnot(length(x)==size[3L], !length(readBin(con,raw(),n=1)))
    # Construct a genes x cells sparse matrix with the exact IEEE-754 input values.
    new("dgCMatrix", Dim=size[1:2], p=ptr, i=idx, x=x, Dimnames=list(genes, ids))
}
matrix <- switch(mode,
    "reference-rds"=readRDS(input),
    "reference-csc"=read_csc(input),
    read_tenx(input))
if (length(args) >= 6L && args[[6L]] != "-") {
    ids <- readLines(args[[6L]])
    indices <- match(ids, colnames(matrix))
    stopifnot(!anyDuplicated(ids), !anyNA(indices), length(ids)>=2)
    matrix <- matrix[,indices,drop=FALSE]
}
input_cells <- ncol(matrix)
if (mode %in% c("qc-normalize", "qc-normalize-magic")) {
    mito <- grep("^MT-", rownames(matrix))
    if (!length(mito)) mito <- grep("^mt-", rownames(matrix))
    qc <- scuttle::perCellQCMetrics(matrix, subsets = list(Mito=mito))
    filters <- scuttle::perCellQCFilters(qc, sub.fields="subsets_Mito_percent")
    if (prepare_only) {
        write.csv(data.frame(cell_id=colnames(matrix), low_library=filters$low_lib_size,
            low_features=filters$low_n_features, high_mito=filters$high_subsets_Mito_percent,
            discard=filters$discard), paste0(output,".qc.csv"), row.names=FALSE)
    }
    matrix <- matrix[,!filters$discard,drop=FALSE]
}
if (mode %in% c("normalize", "qc-normalize", "qc-normalize-magic")) matrix <- scuttle::normalizeCounts(matrix)
steps <- NA_integer_
if (mode == "qc-normalize-magic") {
    suppressPackageStartupMessages({library(zeallot); library(purrr); library(RSpectra); library(RcppHNSW)})
    `%<-%` <- zeallot::`%<-%`
    source(file.path(release, "R", "impute.R"))
    set.seed(1)
    fitted <- impute(matrix, verbose=TRUE,env_ret=TRUE)
    matrix <- fitted$imp
    steps <- fitted$dft
    rm(fitted)
    invisible(gc())
}
if (prepare_only) {
    saveRDS(matrix, output, compress=FALSE)
    writeLines(colnames(matrix),paste0(output,".barcodes.txt"))
    writeLines(c(sprintf("Released Seqtometry %s, seed 1",
        read.dcf(file.path(release,"DESCRIPTION"))[1L,"Version"]),
        sprintf("%s: %d initial and %d retained cells, %d output genes",mode,input_cells,ncol(matrix),nrow(matrix)),
        paste("Diffusion steps",steps),
        sprintf("Elapsed seconds %.3f",proc.time()[["elapsed"]]-start),capture.output(sessionInfo())),
        paste0(output,".session.txt"))
    quit(status=0)
}
rows <- strsplit(readLines(gmt), "\t", fixed=TRUE)
stopifnot(length(rows)>0L, all(lengths(rows)>=3L))
signatures <- setNames(lapply(rows, function(x) x[-c(1L,2L)]), vapply(rows,`[[`,character(1L),1L))
stopifnot(!anyDuplicated(names(signatures)))
message(sprintf("Released R scorer: %d genes x %d cells x %d signatures", nrow(matrix),ncol(matrix),length(signatures)))
before_scoring <- proc.time()[["elapsed"]]
scores <- score(matrix, signatures, minmax=(scaling=="scaled"))
after_scoring <- proc.time()[["elapsed"]]
stopifnot(identical(scores$id,colnames(matrix)))
setnames(scores,"id","cell_id")
for (name in names(signatures)) set(scores, j=name, value=sprintf("%.17g",scores[[name]]))
write.csv(scores, output, row.names=FALSE)
writeLines(c(
    paste("Released Seqtometry", read.dcf(file.path(release,"DESCRIPTION"))[1L,"Version"]),
    sprintf("%s, %s, %d input cells, %d retained, %d features, %d signatures",
        mode,scaling,input_cells,ncol(matrix),nrow(matrix),length(signatures)),
    sprintf("R elapsed seconds: preparation %.3f, score %.3f, total %.3f",
        before_scoring-start,after_scoring-before_scoring,proc.time()[["elapsed"]]-start),
    capture.output(sessionInfo())), paste0(output,".session.txt"))
