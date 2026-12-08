#!/usr/bin/env Rscript
# R driver for verify_implementations.py -- sources the release R
# implementation, runs it on the SAME fixture files the Python check
# uses, and writes machine-readable outputs for cross-comparison.
# Args: expr_path strata_path out_dir ruler_R null_R
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) stop("usage: verify_implementations.R <expr> <strata> <outdir> <ruler.R> <null.R>")
expr_path <- args[1]; strata_path <- args[2]; out_dir <- args[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
source(args[4])
source(args[5])

con <- gzfile(expr_path, "rt")
Xdf <- read.delim(con, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
close(con)
X <- as.matrix(Xdf); storage.mode(X) <- "double"
st <- read.delim(strata_path, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(identical(st$sample, colnames(X)))
labels <- st$stratum
sequence <- c("gastritis", "intestinal metaplasia", "gastric cancer")

X0 <- X[, labels == sequence[1], drop = FALSE]
X1 <- X[, labels == sequence[length(sequence)], drop = FALSE]
ruler <- build_ruler(X0, X1)
coords <- project_samples(X, ruler)

# coordinates TSV: sample + coord_<band>
cdf <- data.frame(sample = rownames(coords), coords, check.names = FALSE)
write.table(cdf, file.path(out_dir, "coords.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# delta TSV
write.table(data.frame(gene = names(ruler$delta), delta = as.numeric(ruler$delta)),
            file.path(out_dir, "delta.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# band lists TSV: band, direction, rank, gene
rows <- list()
for (b in ruler$bands) {
  for (dirn in c("up", "down")) {
    genes <- ruler[[dirn]][[as.character(b)]]
    rows[[length(rows) + 1]] <- data.frame(band = b, direction = dirn,
      rank = seq_along(genes), gene = genes, stringsAsFactors = FALSE)
  }
}
write.table(do.call(rbind, rows), file.path(out_dir, "lists.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# stratum medians TSV + classify at band 200
mrows <- list()
med200 <- numeric(length(sequence)); names(med200) <- sequence
for (k in seq_along(ruler$bands)) {
  b <- ruler$bands[k]
  for (s in sequence) {
    v <- stats::median(coords[labels == s, k])
    mrows[[length(mrows) + 1]] <- data.frame(band = b, stratum = s, median = v, stringsAsFactors = FALSE)
    if (b == 200) med200[s] <- v
  }
}
write.table(do.call(rbind, mrows), file.path(out_dir, "medians.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cls <- classify_shape(med200, sequence)

# null smoke: observed_core_counts + permutation_null, single axis, k=1
axes_lists <- list(list(up = ruler$up[["200"]], down = ruler$down[["200"]]))
occ <- observed_core_counts(axes_lists, thresholds = c(1))
pn <- permutation_null(list(list(X = X, labels = labels, sequence = sequence)),
                       thresholds = c(1), n_perm = 50, seed = 20261206, band = 200)

out <- list(shape_class = cls$shape_class,
            adv_precursor_median = cls$adv_precursor_median,
            medians200 = as.list(med200),
            observed_core_counts = occ,
            permutation_null = pn,
            a0 = as.list(ruler$a0), a1 = as.list(ruler$a1))
jsonlite::write_json(out, file.path(out_dir, "results.json"), auto_unbox = TRUE, digits = 17)
cat("R driver done\n")
