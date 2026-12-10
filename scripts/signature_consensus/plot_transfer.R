# Compare study-held-out average precision for every promoted cell type.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 1L)
root <- args[[1L]]
bank <- read.delim(file.path(root, "consensus.tsv"), check.names=FALSE)
if (!nrow(bank)) stop("The release contains no promoted definitions")
bank$label <- paste0(bank$cell_type, "   (", bank$evaluated_studies, ")")
bank <- bank[order(bank$species, bank$cell_type),]
ink <- "#213947"
new_col <- "#097466"
old_col <- "#64717a"
height <- max(660, 200 + 53*nrow(bank))
png(file.path(root, "transfer.png"), width=1550, height=height, res=150, bg="white")
par(mar=c(4.1, 15.8, 4.0, 1.0), xaxs="i", yaxs="i")
groups <- unique(bank$species)
y <- rev(seq_len(nrow(bank))) + as.numeric(factor(bank$species, levels=rev(groups))) * 1.35
plot.new()
plot.window(xlim=c(-.02,1.02), ylim=c(min(y)-.8,max(y)+2.7))
at <- seq(0,1,.2)
abline(v=at, col="#dde4e7")
axis(1, at=at, las=1, lwd=0, lwd.ticks=1, col.axis=ink)
axis(2, at=y, labels=bank$label, las=1, tick=FALSE, cex.axis=.87, col.axis=ink)
for (species in groups) {
    pos <- max(y[bank$species == species]) + .85
    mtext(species, side=2, line=.6, at=pos, las=1, font=2, adj=1, col=ink)
}
segments(bank$median_baseline_ap, y, bank$median_ap, y, lwd=2.4, col="#b7c5c8")
points(bank$median_baseline_ap, y, pch=21, cex=1.2, lwd=2, col=old_col, bg="white")
points(bank$median_ap, y, pch=18, cex=1.5, col=new_col)
mtext("Median study-held-out average precision", side=1, line=2.35, col=ink)
title("Cross-study performance of promoted signatures", adj=0, line=2.4, col.main=ink)
mtext("Parentheses give the number of held-out studies supporting each comparison.", side=3, adj=0, line=1.2, cex=.83, col=ink)
legend(.01, max(y)+2.65, xjust=0, yjust=1, horiz=TRUE, bty="n",
       legend=c("Original atlas or prevalence baseline","Cross-study signature"),
       pch=c(21,18), pt.bg=c("white",new_col), col=c(old_col,new_col), pt.lwd=c(2,1),
       cex=.76)
dev.off()
