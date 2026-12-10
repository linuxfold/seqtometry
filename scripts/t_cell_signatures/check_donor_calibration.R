# Independently reconstruct every fitted cutoff and held-out confusion count from released R scores.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: Rscript check_donor_calibration.R folds calibrated-gates.tsv output")
root <- args[1]
rules <- read.delim(args[2], check.names = FALSE, colClasses = "character")
out <- args[3]
stopifnot(identical(sort(rules$target), sort(c("Th1", "Th2", "Th17", "induced Treg"))))

load_root <- function(folder, signature) {
    truth <- read.delim(file.path(folder, "truth.tsv"), colClasses = "character", check.names = FALSE)
    scores <- read.csv(file.path(folder, "reference-scaled.csv"), check.names = FALSE)
    stopifnot(identical(truth$cell_id, scores$cell_id), !anyDuplicated(truth$cell_id),
              signature %in% names(scores), all(is.finite(scores[[signature]])))
    truth$score <- scores[[signature]]
    truth
}

confusion <- function(data, target, cutoff) {
    positive <- data$cell_type == target
    selected <- data$score >= cutoff & data$score <= 1
    c(tp = sum(positive & selected), fp = sum(!positive & selected),
      fn = sum(positive & !selected), tn = sum(!positive & !selected))
}

ratios <- function(m) {
    tp <- unname(m["tp"])
    fp <- unname(m["fp"])
    fn <- unname(m["fn"])
    c(precision = tp / (tp + fp), recall = tp / (tp + fn),
      f1 = 2 * tp / (2 * tp + fp + fn))
}

fit <- function(data, target) {
    stopifnot(length(unique(data$cell_type == target)) == 2)
    grid <- (0:99) / 100
    metrics <- vapply(grid, function(x) ratios(confusion(data, target, x)), numeric(3))
    grid[order(-metrics["f1", ], -metrics["precision", ], -grid, na.last = TRUE)[1]]
}

records <- list()
donor_impact <- list()
for (i in seq_len(nrow(rules))) {
    r <- rules[i, ]
    target <- r$target
    study <- file.path(root, if (target == "induced Treg") "yano" else "healthy")
    full <- load_root(file.path(study, "full"), r$signature)
    expected <- as.numeric(strsplit(r$fold_thresholds, ",", fixed = TRUE)[[1]])
    stopifnot(fit(full, target) == as.numeric(r$threshold),
              nrow(full) == as.integer(r$profiles), sum(full$cell_type == target) == as.integer(r$positives),
              length(unique(full$donor)) == as.integer(r$donors))
    folds <- list()
    for (k in seq_along(expected)) {
        folder <- file.path(study, paste0("fold-", k - 1))
        train <- load_root(file.path(folder, "train"), r$signature)
        test <- load_root(file.path(folder, "test"), r$signature)
        stopifnot(!length(intersect(train$donor, test$donor)),
                  !length(intersect(train$cell_id, test$cell_id)),
                  setequal(full$cell_id, c(train$cell_id, test$cell_id)))
        cutoff <- fit(train, target)
        stopifnot(cutoff == expected[k])
        test$calibrated_cutoff <- cutoff
        folds[[k]] <- test
    }
    held <- do.call(rbind, folds)
    stopifnot(setequal(held$cell_id, full$cell_id), !anyDuplicated(held$cell_id))
    for (method in c("bulk", "single_cell")) {
        cutoff <- if (method == "bulk") rep(as.numeric(r$bulk_threshold), nrow(held)) else held$calibrated_cutoff
        m <- confusion(held, target, cutoff)
        from_asset <- as.numeric(unlist(r[paste(method, names(m), sep = "_")]))
        stopifnot(all(m == from_asset))
        records[[length(records) + 1L]] <- data.frame(target, method, t(m), t(ratios(m)), check.names = FALSE)
        for (id in unique(held$donor)) {
            keep <- held$donor != id
            sub <- confusion(held[keep, ], target, cutoff[keep])
            donor_impact[[length(donor_impact) + 1L]] <- data.frame(
                target, method, omitted_donor = id, remaining_cells = sum(keep),
                t(sub), t(ratios(sub)), check.names = FALSE)
        }
    }
}
results <- do.call(rbind, records)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.table(results, file.path(out, "r-held-out.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, donor_impact), file.path(out, "donor-influence.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")

png(file.path(out, "held-out-gate-recovery.png"), width = 1440, height = 680, res = 150, bg = "white")
par(mfrow = c(1, 2), mar = c(3.4, 6.7, 2.5, 1), oma = c(2.0, 0, 2.4, 0),
    mgp = c(1.7, .5, 0), tcl = -.25, xaxs = "i")
targets <- c("Th1", "Th2", "Th17", "induced Treg")
y <- rev(seq_along(targets))
for (metric in c("precision", "recall")) {
    plot(NA, xlim = c(-0.05, 1.05), ylim = c(.55, 4.45), axes = FALSE, ylab = "", xlab = "")
    axis(1, at = (0:4)/4, labels = paste0((0:4)*25, "%"), col = NA, col.ticks = "grey55")
    axis(2, at = y, labels = c("Th1", "Th2", "Th17", "Induced Treg"), las = 1, tick = FALSE)
    abline(v = (0:4)/4, col = "grey92")
    series <- function(method) {
        rows <- results[results$method == method, ]
        rows[[metric]][match(targets, rows$target)]
    }
    bulk <- series("bulk")
    calibrated <- series("single_cell")
    segments(bulk, y, calibrated, y, col = "grey70", lwd = 2)
    points(bulk, y, pch = 21, bg = "white", col = "#555B63", cex = 1.3, lwd = 2)
    points(calibrated, y, pch = 18, col = "#00766F", cex = 1.7)
    title(if (metric == "precision") "Precision" else "Recall", adj = 0)
}
mtext("Gate recovery on held-out donors", side = 3, outer = TRUE, adj = .04, font = 2, cex = 1.25)
mtext("Open circles show bulk cutoffs. Diamonds show cutoffs fitted on training donors.",
      side = 1, outer = TRUE, adj = .04, cex = .82)
invisible(dev.off())
cat("Verified four full-cohort fits, all fold cutoffs and both pooled confusion matrices per target.\n")
