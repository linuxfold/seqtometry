# Seqtometry 1.2.0 gene-space MAGIC. Each column of the sparse diffusion is
# independent; diffusing gene blocks preserves arithmetic and limits peak memory.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
packages <- c("Matrix", "MatrixGenerics", "sparseMatrixStats", "RSpectra", "RcppHNSW")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing MAGIC R packages: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages(library(Matrix))

read_input <- function(path) {
    con <- file(path, "rb")
    on.exit(close(con))
    header <- readBin(con, "integer", 3L, size = 4L, endian = "little")
    stopifnot(length(header) == 3L, all(header > 0L))
    genes <- header[1L]
    cells <- header[2L]
    entries <- header[3L]
    pointers <- readBin(con, "integer", cells + 1L, endian = "little")
    indices <- readBin(con, "integer", entries, endian = "little")
    values <- readBin(con, "double", entries, endian = "little")
    new("dgCMatrix", Dim = c(genes, cells), p = pointers, i = indices, x = values)
}

set.seed(as.integer(args[3L]))
expression <- t(read_input(args[1L]))
expressed <- which(Matrix::colSums(expression) > 0)
expression <- expression[, expressed, drop = FALSE]
if (!length(expressed)) stop("MAGIC requires expressed genes")
center <- MatrixGenerics::colMeans2(expression, useNames = FALSE)
spread <- MatrixGenerics::colSds(expression, center = center, useNames = FALSE)
variable <- which(is.finite(spread) & spread > 0)
cells <- nrow(expression)
if (min(cells, length(variable)) < 3L) {
    stop("MAGIC requires at least three retained cells and three variable genes; deselect MAGIC for this matrix")
}
pcs <- as.integer(min(100L, cells - 1L, length(variable) - 1L))
if (length(variable) == ncol(expression)) {
    pca_input <- expression
} else {
    pca_input <- expression[, variable, drop = FALSE]
}
sv <- RSpectra::svds(pca_input, pcs, opts = list(center = center[variable], scale = spread[variable]))
coordinates <- sweep(sv$u, 2L, sv$d * sqrt(cells - 1), "*")
rm(sv, pca_input)

neighbors <- min(16L, cells)
adaptive <- min(6L, neighbors)
near <- RcppHNSW::hnsw_knn(coordinates, neighbors, distance = "euclidean")
bandwidth <- near$dist[, adaptive]
scaled <- near$dist / bandwidth
# Identical coordinates at every adaptive neighbor have unit affinity to
# other coincident points and zero affinity outside that group.
scaled[near$dist == 0] <- 0
weights <- sparseMatrix(i = rep(seq_len(cells), neighbors), j = as.vector(near$idx),
                        x = exp(-as.vector(scaled)^2), dims = c(cells, cells))
weights <- weights + t(weights)
transition <- weights / rowSums(weights)
center_unit <- function(x) {
    centered <- scale(x, scale = FALSE)
    centered / norm(centered, "F")
}
current <- coordinates
for (step in seq_len(17L)) {
    previous <- current
    current <- transition %*% previous
    agreement <- sum(svd(crossprod(center_unit(previous), center_unit(current)))$d)
    if (!is.finite(agreement)) stop("MAGIC cannot determine diffusion time for these coordinates")
    if (1 - agreement^2 < 0.001) break
}
out <- file(args[2L], "wb")
tryCatch({
    writeBin(as.integer(c(cells, length(expressed), step, pcs, neighbors, adaptive)), out, endian = "little")
    writeBin(as.integer(expressed - 1L), out, endian = "little")
    for (first in seq.int(1L, length(expressed), by = 256L)) {
        genes <- first:min(length(expressed), first + 255L)
        block <- expression[, genes, drop = FALSE]
        for (i in seq_len(step)) block <- transition %*% block
        writeBin(as.numeric(as.matrix(block)), out, endian = "little")
    }
}, finally = close(out))
