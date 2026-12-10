# Plot the rank of each prespecified named control for the two tissues.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
root <- args[[1]]
load_controls <- function(tissue) {
    tab <- read.csv(file.path(root, tissue, "named-control-ranks.csv"),
                    check.names = FALSE)
    tab <- tab[nzchar(tab$signature), ]
    tab$label <- sub("^Mouse · ", "", tab$signature)
    tab[order(tab$label), ]
}
tissues <- c("trachea", "pancreas")
tables <- lapply(tissues, load_controls)
maxrank <- max(unlist(lapply(tables, function(tab) c(tab$baseline_rank, tab$revised_rank))), na.rm = TRUE)
unranked <- any(vapply(tables, function(tab) anyNA(c(tab$baseline_rank, tab$revised_rank)), logical(1)))
upper <- max(200, ceiling(maxrank / 20) * 20)
ticks <- c(1, 3, 10, 20, 50, 100, upper)
ink <- "#243a45"
old <- "#626d77"
new <- "#097b70"

png(file.path(root, "named-signature-ranks.png"), width = 1550, height = 1360,
    res = 155, bg = "white")
par(mfrow = c(2, 1), oma = c(3.4, .5, 5.7, .5), mar = c(2, 12.4, 2.6, 2),
    family = "sans", col = ink, fg = ink, col.axis = ink)
for (i in seq_along(tables)) {
    tab <- tables[[i]]
    n <- nrow(tab)
    y <- rev(seq_len(n))
    x0 <- ifelse(is.na(tab$baseline_rank), upper * 1.26, tab$baseline_rank)
    x1 <- ifelse(is.na(tab$revised_rank), upper * 1.26, tab$revised_rank)
    plot.new()
    plot.window(xlim = log10(c(.86, if (unranked) upper * 1.38 else upper * 1.07)),
                ylim = c(.45, n + .55), xaxs = "i", yaxs = "i")
    rect(log10(.86), .45, log10(10), n + .55, col = "#eef7f4", border = NA)
    abline(v = log10(ticks), col = "#dbe2e2", lwd = .7)
    abline(v = log10(10), col = "#67a198", lwd = 1.0)
    axis(1, at = log10(ticks), labels = ticks, col = NA, col.axis = ink,
         cex.axis = .85, mgp = c(1, .35, 0))
    if (unranked) axis(1, at = log10(upper * 1.26), labels = "NR", col = NA,
                       cex.axis = .8, mgp = c(1, .35, 0))
    axis(2, at = y, labels = tab$label, las = 1, col = NA, cex.axis = .94,
         mgp = c(2, .45, 0))
    segments(log10(x0), y, log10(x1), y, col = "#a9b6b6", lwd = 2)
    points(log10(x0), y, pch = 21, bg = "white", col = old, cex = 1.25, lwd = 2)
    points(log10(x1), y, pch = 18, col = new, cex = 1.25)
    hits <- function(values) sum(values <= 10, na.rm = TRUE)
    title(main = sprintf("%s     %s of %s previously in top 10 · %s of %s with revised ranking",
                         tools::toTitleCase(tissues[[i]]), hits(tab$baseline_rank), n,
                         hits(tab$revised_rank), n),
          line = .75, cex.main = 1.07, adj = 0)
}
mtext("Which named signatures reached the first ten suggestions?", outer = TRUE,
      side = 3, line = 3.5, adj = .025, font = 2, cex = 1.48)
mtext("Expression-only discovery rankings · Prespecified mouse catalogue matches",
      outer = TRUE, side = 3, line = 1.95, adj = .025, cex = .99)
par(fig = c(0, 1, 0, 1), new = TRUE, mar = rep(0, 4))
plot.new()
legend(grconvertX(.014, "ndc", "user"), grconvertY(.902, "ndc", "user"), legend = c("Previous ranking", "Revised ranking"), bty = "n",
       horiz = TRUE, xpd = NA, pch = c(21, 18), pt.bg = c("white", new),
       col = c(old, new), pt.lwd = 1.7, pt.cex = 1.2, cex = .84)
mtext("Rank among mouse signatures on a logarithmic scale. Earlier suggestions appear to the left.",
      side = 1, line = .21, outer = TRUE, cex = .87, adj = .025)
mtext("Named matches include rare classes. Gate performance on held-out cells is reported separately.",
      side = 1, line = 1.68, outer = TRUE, cex = .87, adj = .025)
invisible(dev.off())
