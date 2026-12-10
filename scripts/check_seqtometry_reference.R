# Rscript scripts/check_seqtometry_reference.R STUDIO [UPSTREAM_SOURCE] [PBMC_10X_FOLDER]
# Without a source checkout this uses the installed Bioconductor package.
args <- commandArgs(TRUE)
stopifnot(length(args) >= 1L)
studio <- normalizePath(args[1])
if (length(args) >= 2L && nzchar(args[2])) {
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
    stopifnot(system2("python3",shQuote(c(py,path,temp))) == 0L)
    matrix(readBin(temp,"double",n=nsig*ncell,size=8,endian="little"),ncol=nsig,byrow=TRUE)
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
        stopifnot(identical(unname(is.nan(a)),unname(is.nan(b))))
        errs <- abs(a[is.finite(b)]-b[is.finite(b)])
        error <- if (length(errs)) max(errs) else 0
        cat(sprintf("%s: %d cells x %d sets (%s), max absolute error %.17g\n",label,ncol(m),length(sets),if(scaled)"scaled" else "raw",error))
        stopifnot(error == 0)
    }
}
set.seed(834)
case <- function(m) {dimnames(m)<-list(sprintf("g%03d",seq_len(nrow(m))),sprintf("cell-%04d",seq_len(ncol(m))));m}
m <- case(matrix(c(1,2,0,4,5,8,7,9,0,2,3,4,2,0,1),5))
run(m,list(Sig=c("g001","g003")),"Upstream example")
m <- case(matrix(rnorm(200L*37L),200L))
sets <- list(Three=rownames(m)[c(2,9,44)], Broad=rownames(m)[1:72], Absent="NO_HIT", All=rownames(m), Mixed=c("g005","g005","ABSENT"), Case="G005")
run(m,sets,"Continuous")
m <- case(matrix(rpois(101L*81L,0.4),101L))
m[4:18,] <- m[rep(1L,15),]; m[19,] <- 4
run(m,sets,"Ties, zeros and constant genes")
run(m[,seq(2,80,2)],sets,"Rescored gate")
if(length(args)>=3 && nzchar(args[3])) {
    gene <- read.delim(file.path(args[3],"genes.tsv"),header=FALSE)[,2]
    ids <- readLines(file.path(args[3],"barcodes.tsv"))
    sp <- Matrix::readMM(file.path(args[3],"matrix.mtx"))
    take <- seq_len(min(200,length(ids)))
    m <- as.matrix(sp[,take]);dimnames(m)<-list(gene,ids[take])
    pbmc <- read.delim(file.path(dirname(dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))),"crates/seqtometry-studio/assets/pbmc.tsv"))
    sets <- setNames(strsplit(pbmc$value,","),pbmc$name)
    run(m,sets,"PBMC dense counts")
    library(sparseMatrixStats)
    sp <- as(sp,"CsparseMatrix")
    dimnames(sp)<-list(gene,ids)
    sf <- file.path(dir,"real.gmt")
    writeLines(vapply(names(sets),function(s) paste(c(s,"PBMC",sets[[s]]),collapse="\t"),character(1)),sf)
    for (scaled in c(FALSE,TRUE)) {
        rt <- system.time(ref <- reference(sp,sets,minmax=scaled))
        path <- file.path(dir,"sparse.csv")
        st <- system.time(stopifnot(system2(studio,c("--score",shQuote(args[3]),shQuote(sf),shQuote(path),if(!scaled)"--raw"))==0L))
        a <- binary_csv(path,length(sets),length(ids))
        b <- as.matrix(as.data.frame(ref)[,-1L])
        stopifnot(identical(unname(is.nan(a)),unname(is.nan(b))))
        err <- max(abs(a-b),na.rm=TRUE)
        cat(sprintf("Full sparse PBMC: %d cells x %d sets (%s), max error %.17g; R %.2fs; Studio %.2fs\n",ncol(sp),length(sets),if(scaled)"scaled" else "raw", err,rt[["elapsed"]],st[["elapsed"]]))
        stopifnot(err == 0)
        if (scaled) {
            inside <- which(b[,1] < 0.5 & b[,2] < 0.5)
            stopifnot(length(inside)>1L, length(inside)<ncol(sp))
            subset <- sp[,inside,drop=FALSE]; gd <- file.path(dir,"gated");dir.create(gd)
            Matrix::writeMM(subset,file.path(gd,"matrix.mtx"))
            file.copy(file.path(args[3],"genes.tsv"),gd)
            writeLines(ids[inside],file.path(gd,"barcodes.tsv"))
            gated <- as.matrix(as.data.frame(reference(subset,sets))[,-1L])
            stopifnot(system2(studio,c("--score",shQuote(gd),shQuote(sf),shQuote(path)))==0L)
            got <- binary_csv(path,length(sets),length(inside))
            gate_error <- max(abs(gated-got),na.rm=TRUE)
            stopifnot(identical(unname(is.nan(gated)),unname(is.nan(got))),gate_error==0)
            cat(sprintf("Gated sparse PBMC: %d cells x %d sets, max error %.17g\n",length(inside),length(sets),gate_error))
        }
    }
}
