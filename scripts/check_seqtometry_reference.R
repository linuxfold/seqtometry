# Rscript scripts/check_seqtometry_reference.R STUDIO [UPSTREAM_SOURCE] [PBMC_10X_FOLDER]
# Use - for UPSTREAM_SOURCE to compare the installed package with real PBMC counts.
args <- commandArgs(TRUE)
stopifnot(length(args) >= 1L)
studio <- normalizePath(args[1])
if (length(args) >= 2L && nzchar(args[2]) && args[2] != "-") {
    library(MatrixGenerics)
    library(checkmate)
    library(data.table)
    library(future.apply)
    Rcpp::sourceCpp(file.path(args[2], "src", "wks.cpp"))
    source(file.path(args[2], "R", "score.R"))
    reference <- score
} else {
    reference <- Seqtometry::score
}
dir <- tempfile("studio-reference-")
dir.create(dir)
# R's default CSV numeric conversion can lose a ULP on round trips. Compare
# the correctly rounded binary64 values represented by the exported decimals.
binary_csv <- function(path, nsig, ncell) {
    py <- file.path(dir,"decode.py")
    writeLines(c("import csv,sys,struct", "with open(sys.argv[1]) as f, open(sys.argv[2],'wb') as out:", "    rows=csv.reader(f); next(rows)", "    for r in rows: out.write(struct.pack('<'+'d'*(len(r)-1), *map(float,r[1:])))"),py)
    temp <- file.path(dir,"binary")
    python <- if (.Platform$OS.type == "windows") "python" else "python3"
    stopifnot(system2(python,shQuote(c(py,path,temp))) == 0L)
    matrix(readBin(temp,"double",n=nsig*ncell,size=8,endian="little"),ncol=nsig,byrow=TRUE)
}
check_exact <- function(actual, expected, ids, signatures) {
    stopifnot(identical(unname(is.na(actual)), unname(is.na(expected))),
              identical(unname(is.nan(actual)), unname(is.nan(expected))))
    mismatches <- which(actual != expected, arr.ind = TRUE)
    if (nrow(mismatches)) {
        i <- mismatches[1, 1]
        j <- mismatches[1, 2]
        stop(sprintf("%s / %s: expected %.17g from R, got %.17g from Studio",
                     ids[i], signatures[j], expected[i, j], actual[i, j]))
    }
}
run <- function(m, sets, label) {
    mat <- file.path(dir,"matrix.csv")
    sets_path <- file.path(dir,"sets.gmt")
    output <- file.path(dir,"scores.csv")
    # Use 17 significant digits on both sides of the CSV interface.
    rows <- as.data.frame(t(apply(m, 2L, function(cell) sprintf("%.17g",cell))))
    names(rows) <- rownames(m)
    write.csv(cbind(cell_id=colnames(m),rows),mat,row.names=FALSE)
    writeLines(vapply(names(sets),function(s) paste(c(s,"Reference",sets[[s]]),collapse="\t"),character(1)),sets_path)
    for (scaled in c(FALSE,TRUE)) {
        expected <- as.data.frame(reference(m,sets,minmax=scaled))
        stopifnot(system2(studio, c("--score",shQuote(mat),shQuote(sets_path),shQuote(output),if(!scaled)"--raw")) == 0L)
        actual <- read.csv(output, check.names=FALSE, colClasses=c("character",rep("numeric",length(sets))))
        stopifnot(identical(actual$cell_id,expected$id))
        a <- binary_csv(output,length(sets),ncol(m)); b <- as.matrix(expected[,-1L,drop=FALSE])
        errs <- abs(a[is.finite(b)]-b[is.finite(b)])
        error <- if (length(errs)) max(errs) else 0
        cat(sprintf("%s: %d cells x %d sets (%s), max absolute error %.17g\n",label,ncol(m),length(sets),if(scaled)"scaled" else "raw",error))
        check_exact(a, b, expected$id, names(sets))
    }
}
set.seed(834)
case <- function(m) {dimnames(m)<-list(sprintf("g%03d",seq_len(nrow(m))),sprintf("cell-%04d",seq_len(ncol(m))));m}
m <- case(matrix(c(1,2,0,4,5,8,7,9,0,2,3,4,2,0,1),5))
run(m,list(Sig=c("g001","g003")),"Upstream example")
# With 19 equivalent gene ranks MSVC and libstdc++ choose different permutations.
tied <- case(matrix(rep(0:2, each=19L), nrow=19L))
run(tied,list(First="g001"),"Nineteen tied genes")
m <- case(matrix(rnorm(200L*37L),200L))
sets <- list(Three=rownames(m)[c(2,9,44)], Broad=rownames(m)[1:72], Absent="NO_HIT", All=rownames(m), Mixed=c("g005","g005","ABSENT"), Case="G005")
run(m,sets,"Continuous")
m <- case(matrix(rpois(101L*81L,0.4),101L))
m[4:18,] <- m[rep(1L,15),]; m[19,] <- 4
run(m,sets,"Ties, zeros and constant genes")
run(m[,seq(2,80,2)],sets,"Rescored gate")
library(sparseMatrixStats)
write_10x <- function(sp, folder, genes_file = NULL) {
    dir.create(folder)
    Matrix::writeMM(sp, file.path(folder, "matrix.mtx"))
    destination <- file.path(folder, "genes.tsv")
    if (is.null(genes_file)) {
        writeLines(paste(seq_len(nrow(sp)), rownames(sp), sep = "\t"), destination)
    } else {
        stopifnot(file.copy(genes_file, destination))
    }
    writeLines(colnames(sp), file.path(folder, "barcodes.tsv"))
}

check_sparse <- function(sp, sets, folder, label) {
    gmt <- file.path(dir, "sparse.gmt")
    writeLines(vapply(names(sets), function(s) paste(c(s, "Reference", sets[[s]]),
                                                     collapse = "\t"), character(1)), gmt)
    compare <- function(matrix, input, scaled, description) {
        ref <- as.data.frame(reference(matrix, sets, minmax = scaled))
        output <- file.path(dir, "sparse.csv")
        flags <- if (!scaled) "--raw"
        stopifnot(system2(studio, c("--score", shQuote(input), shQuote(gmt),
                                    shQuote(output), flags)) == 0L)
        ids <- read.csv(output, colClasses = c("character", rep("NULL", length(sets))))[[1]]
        stopifnot(identical(ids, ref$id), identical(ids, colnames(matrix)))
        expected <- as.matrix(ref[, -1L, drop = FALSE])
        actual <- binary_csv(output, length(sets), ncol(matrix))
        error <- max(abs(expected - actual), na.rm = TRUE)
        cat(sprintf("%s: %d cells x %d sets (%s), max absolute error %.17g\n",
                    description, ncol(matrix), length(sets), if (scaled) "scaled" else "raw", error))
        check_exact(actual, expected, ids, names(sets))
        actual
    }
    compare(sp, folder, FALSE, label)
    scaled <- compare(sp, folder, TRUE, label)
    inside <- which(scaled[, 1] < 0.5 & scaled[, 2] < 0.5)
    stopifnot(length(inside) > 1L, length(inside) < ncol(sp))
    subset <- sp[, inside, drop = FALSE]
    gated_dir <- tempfile("gate-", tmpdir = dir)
    write_10x(subset, gated_dir, file.path(folder, "genes.tsv"))
    compare(subset, gated_dir, TRUE, paste(label, "gated"))
    invisible(NULL)
}

# Pass the tied counts through the 10x reader as a sparse matrix. Implicit
# zeros use a different variance calculation in the Bioconductor reference.
sp <- Matrix::Matrix(m, sparse = TRUE)
folder <- file.path(dir, "synthetic-10x")
write_10x(sp, folder)
check_sparse(sp, sets[c("Three", "Broad", "Absent", "Mixed")], folder, "Sparse 10x")

if(length(args)>=3 && nzchar(args[3])) {
    gene <- read.delim(file.path(args[3],"genes.tsv"),header=FALSE)[,2]
    ids <- readLines(file.path(args[3],"barcodes.tsv"))
    sp <- Matrix::readMM(file.path(args[3],"matrix.mtx"))
    take <- seq_len(min(200,length(ids)))
    m <- as.matrix(sp[,take]);dimnames(m)<-list(gene,ids[take])
    pbmc <- read.delim(file.path(dirname(dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))),"crates/seqtometry-studio/assets/pbmc.tsv"))
    sets <- setNames(strsplit(pbmc$value,","),pbmc$name)
    run(m,sets,"PBMC dense counts")
    sp <- as(sp,"CsparseMatrix")
    dimnames(sp)<-list(gene,ids)
    check_sparse(sp, sets, args[3], "Full sparse PBMC")
}
