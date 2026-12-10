# Run released Seqtometry once on the full sparse matrix. Its documented
# future.apply parallelism schedules cells; all cells share one set of gene moments.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==5L)
release <- normalizePath(args[1])
input <- normalizePath(args[2])
gmt <- normalizePath(args[3])
output <- normalizePath(args[4])
workers <- as.integer(args[5])
stopifnot(is.finite(workers), workers >= 1L)
column_access <- match.arg(Sys.getenv("SEQTOMETRY_REFERENCE_COLUMNS", "standard"),
                           c("standard", "indexed"))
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

# Read the same CSC double values as the serial reference.
ids <- readLines(file.path(input, "barcodes.tsv"))
genes <- read.delim(file.path(input, "features.tsv"), header=FALSE, colClasses="character",
                    quote="", comment.char="")[[2]]
con <- file(file.path(input, "expression.csc"), open="rb")
dim <- readBin(con, integer(), n=3, size=4, endian="little")
stopifnot(length(dim)==3L, dim[1]==length(genes), dim[2]==length(ids), dim[3]>=0L)
p <- readBin(con, integer(), n=dim[2]+1L, size=4, endian="little")
i <- readBin(con, integer(), n=dim[3], size=4, endian="little")
x <- readBin(con, numeric(), n=dim[3], size=8, endian="little")
stopifnot(length(x)==dim[3], !length(readBin(con, raw(), n=1)))
close(con)
matrix <- new("dgCMatrix", Dim=dim[1:2], p=p, i=i, x=x, Dimnames=list(genes,ids))
rm(i,p,x)
if (column_access == "indexed") {
    # For this validation runner only, extract a single dense column directly
    # from CSC pointers. Keep Matrix's methods for gene moments and row filtering.
    setClass("ReferenceIndexedCSC", contains="dgCMatrix")
    setMethod("[", signature(x="ReferenceIndexedCSC", i="missing", j="integer", drop="missing"),
              function(x, i, j, ..., drop) {
        if (length(j) != 1L || is.na(j) || j < 1L || j > ncol(x)) {
            return(as(x, "dgCMatrix")[, j])
        }
        first <- x@p[j]
        last <- x@p[j + 1L]
        values <- numeric(nrow(x))
        if (first < last) {
            idx <- seq.int(first + 1L, last)
            values[x@i[idx] + 1L] <- x@x[idx]
        }
        names(values) <- rownames(x)
        values
    })
    # score() removes constant genes once, before dispatching cells to workers.
    setMethod("[", signature(x="ReferenceIndexedCSC", i="integer", j="missing", drop="missing"),
              function(x, i, j, ..., drop) {
        subset <- as(x, "dgCMatrix")[i, ]
        if (is(subset, "dgCMatrix")) new("ReferenceIndexedCSC", subset) else subset
    })
    matrix <- new("ReferenceIndexedCSC", matrix)
}
rows <- strsplit(readLines(gmt), "\t", fixed=TRUE)
names <- vapply(rows, "[[", character(1), 1)
stopifnot(all(lengths(rows)>=3L), anyDuplicated(names)==0L)
signatures <- setNames(lapply(rows, function(row) row[-c(1,2)]), names)
options(future.globals.maxSize=Inf)
if (workers==1L) {
    future::plan("sequential")
} else {
    if (!parallelly::supportsMulticore()) stop("Choose one worker on systems without fork support")
    future::plan("multicore", workers=workers)
}
message(sprintf("Released %s, %d cells, %d workers, %s column extraction", read.dcf(file.path(release,"DESCRIPTION"))[1,"Version"], length(ids), workers, column_access))
start <- proc.time()[["elapsed"]]
raw <- score(matrix, signatures, minmax=FALSE)
stopifnot(identical(raw$id,ids))
scaled <- copy(raw)
scaled[, (names) := lapply(.SD, .minmax_scale), .SDcols=names]
write_result <- function(scores, scale) {
    setnames(scores, "id", "cell_id")
    for (name in names) set(scores, j=name, value=sprintf("%.17g", scores[[name]]))
    path <- file.path(output, paste0("reference-", scale, ".csv"))
    write.csv(scores, path, row.names=FALSE)
    writeLines(c(sprintf("Released Seqtometry %s",read.dcf(file.path(release,"DESCRIPTION"))[1,"Version"]),
                 sprintf("%d genes, %d cells, %s, %d workers, %.3f seconds", dim[1], dim[2], scale, workers, proc.time()[["elapsed"]]-start),
                 paste("CSC column extraction", column_access),
                 capture.output(sessionInfo())), paste0(path, ".session.txt"))
}
write_result(raw, "raw")
write_result(scaled, "scaled")
