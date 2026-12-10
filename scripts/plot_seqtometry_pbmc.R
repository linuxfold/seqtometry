# Render the released vignette's plot calls for one run or a side-by-side comparison.
# Rscript plot_seqtometry_pbmc.R RELEASE_DIR REFERENCE_DIR [STUDIO_DIR] OUTPUT.png
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 3:4)
release <- normalizePath(args[[1]])
paired <- length(args) == 4L
dirs <- if (paired) args[2:3] else args[2]
dest <- args[[length(args)]]
if (!grepl("\\.png$", dest, ignore.case = TRUE)) stop("Output must be a PNG")
suppressPackageStartupMessages(library(ggplot2))

# Use the actual released ggplot calls, including the bandwidth, normalized
# density contour break spacing, gate position and axis order.
rmd <- readLines(file.path(release, "vignettes", "Seqtometry.Rmd"), warn = FALSE)
chunk <- function(name) {
    header <- grep(paste0("^\x60\x60\x60\\{r ", name, "(,|\\})"), rmd)
    stopifnot(length(header) == 1)
    rest <- rmd[seq.int(header + 1L, length(rmd))]
    exprs <- parse(text = rest[seq_len(match("\x60\x60\x60", rest) - 1L)])
    # ggplot2 is attached above in place of the vignette's box import.
    Filter(function(expr) !startsWith(deparse1(expr), "box::use("), as.list(exprs))
}
plot_exprs <- chunk("plot")
gate_plot_expr <- tail(chunk("gate"), 1L)[[1L]]
make_panels <- function(directory) {
    context <- new.env(parent = globalenv())
    context$scores <- read.csv(file.path(directory, "all-scores.csv"), check.names = FALSE)
    context$gated_scores <- read.csv(file.path(directory, "gate-scores.csv"), check.names = FALSE)
    top <- eval(as.expression(plot_exprs), context)
    bottom <- eval(gate_plot_expr, context)
    display_theme <- theme(
        axis.title = element_text(size = 14, face = "italic"),
        axis.text = element_text(size = 10, colour = "#252525"),
        plot.title = element_text(size = 12, face = "bold"),
        plot.margin = margin(6, 10, 7, 9))
    list(top + labs(title = paste0("After QC   ·   ", format(nrow(context$scores), big.mark = ","), " cells")) + display_theme,
         bottom + labs(title = paste0("T/B double negative   ·   ", format(nrow(context$gated_scores), big.mark = ","), " cells")) + display_theme)
}
panels <- lapply(dirs, make_panels)
title <- function(text) {
    patchwork::wrap_elements(full = grid::textGrob(text, x = 0.05, just = "left",
        gp = grid::gpar(fontsize = 15, fontface = "bold", col = "#192a32")))
}
pieces <- if (paired) {
    list(title("R reference"), title("Seqtometry Studio"), panels[[1]][[1]], panels[[2]][[1]],
         panels[[1]][[2]], panels[[2]][[2]])
} else {
    list(title("R reference"), panels[[1]][[1]], panels[[1]][[2]])
}
composition <- patchwork::wrap_plots(pieces, ncol = length(dirs), heights = c(0.08, 1, 1)) +
    patchwork::plot_annotation(title = "PBMC3k signature gating",
        subtitle = "T-cell and B-cell scores at the root. NK-cell and monocyte scores after gating and rescoring.",
        theme = theme(plot.title = element_text(size = 19, face = "bold", colour = "#192a32"),
            plot.subtitle = element_text(size = if (paired) 11 else 8),
            plot.margin = margin(12, 12, 6, 12)))
dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
ggsave(dest, composition, width = if (paired) 8.4 else 5.1, height = 8.65,
    units = "in", dpi = 180, bg = "white")
