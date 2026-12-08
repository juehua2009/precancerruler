# precancer_ruler.R -- PrecancerRuler: reference R implementation
# =====================================================================
#
# This file reproduces, definition for definition, the estimator in the
# original Python build:
#
#   * other_adenocarcinomas/scripts/build_axis.py        (original build)
#   * other_adenocarcinomas/clean_rebuild_2026-12-06/
#         common_clean.py   (frozen construction + classifier +
#                            apply_filters)
#         refs.py           (sex inference + reference sets)
#
# Where any informal summary of the method and the Python code disagree,
# the Python code wins.  The definitions implemented here are:
#
#   PCT          For each sample column, pct = rank(x) / n_genes, with
#                ranks 1..G and average ranks for ties.  This is
#                scipy.stats.rankdata's default ("average") and R's
#                rank(x, ties.method = "average").
#   Endpoint     delta_g = mean PCT over the 1-end pool samples minus
#   delta        mean PCT over the 0-end pool samples.  MEANS, not
#                medians.
#   Ruler        At band B, the up list is the B genes with the largest
#                delta and the down list is the B genes with the
#                smallest delta.  Bands are nested by construction.
#                Tie rule: genes are ordered by delta with ties broken
#                by their original gene order (a stable sort).  R's
#                order(..., method = "radix") is stable, and the Python
#                reference sorts the delta series the same way
#                (pandas Series.sort_values on the delta, whose index is
#                the original gene order).
#   Raw score    At band n, for a sample: mean PCT over the up_n genes
#                minus mean PCT over the down_n genes.
#   Coordinate   At band n: (raw - a0_n) / (a1_n - a0_n), where a0_n is
#                the MEDIAN of the raw score over the 0-end pool and
#                a1_n is the MEDIAN of the raw score over the 1-end pool.
#                Note the asymmetry inherited from the original: delta
#                uses pool means, the anchors use pool medians.
#   Stratum      The median of the coordinates of the samples in the
#   median       stratum.
#
# Matrices are genes x samples throughout: an R matrix or data.frame
# with rownames = gene symbols and colnames = sample ids, in double
# precision.
#
# Dependencies: base R + stats only.
#
# Reference gene sets (protein-coding genes, chromosome-Y genes and
# chromosome-X escapees) are INPUTS to the functions below, never
# hard-coded in this file.  In the reference build they are obtained as
# follows (see clean_rebuild_2026-12-06/refs.py):
#   * protein_coding: gene_name values carrying a protein_coding gene
#     entry in the GENCODE v36 comprehensive annotation GTF (GRCh38).
#   * chry_genes: protein-coding genes whose GENCODE v36 protein-coding
#     entry is on chrY.
#   * chrx_escape_genes: protein-coding genes on chrX whose gene name
#     is listed in Tukiainen et al. 2017, Supplementary Table 1, with
#     Combined XCI status in {"escape", "variable"}.
# =====================================================================


## ------------------------------------------------------------------
## Constants
## ------------------------------------------------------------------

#' Default ruler bands (frozen in the original build).
.PRECANCER_BANDS <- c(10, 20, 50, 100, 200, 500)

#' Y-chromosome marker genes used for sex inference.
#'
#' The set is exactly refs.py's Y_MARKERS; the per-axis marker set is
#' the subset present in the matrix's rownames.  The order below is the
#' order stated for this implementation; the set (not the order) is
#' what matters, because the sex score is a mean over the markers.
Y_MARKERS <- c("RPS4Y1", "KDM5D", "USP9Y", "DDX3Y", "UTY", "NLGN4Y",
               "ZFY", "EIF1AY", "TBL1Y", "TMSB4Y", "PRKY")


## ------------------------------------------------------------------
## Internal helpers
## ------------------------------------------------------------------

# Coerce a genes x samples matrix / data.frame to a numeric (double)
# matrix, preserving dimnames, and validate the minimal structure the
# estimator needs.
.as_gene_matrix <- function(X, arg = "X") {
  if (is.data.frame(X)) {
    rn <- rownames(X)
    cn <- colnames(X)
    X <- as.matrix(X)
    rownames(X) <- rn
    colnames(X) <- cn
  }
  if (!is.matrix(X) || !is.numeric(X)) {
    stop(arg, " must be a numeric matrix or data.frame ",
         "(genes x samples).", call. = FALSE)
  }
  if (is.integer(X)) storage.mode(X) <- "double"
  if (is.null(rownames(X)) || anyNA(rownames(X)) ||
      any(rownames(X) == "")) {
    stop(arg, " must have gene symbols as rownames.", call. = FALSE)
  }
  if (anyDuplicated(rownames(X))) {
    stop(arg, " has duplicated gene symbols in its rownames; ",
         "the ruler gene space must be unique.", call. = FALSE)
  }
  X
}

# Raw score at one band from a PCT matrix: mean PCT over the up genes
# minus mean PCT over the down genes, per sample column.  up_idx /
# down_idx are integer row positions in pct.
.raw_score <- function(pct, up_idx, down_idx) {
  colMeans(pct[up_idx, , drop = FALSE]) -
    colMeans(pct[down_idx, , drop = FALSE])
}


## ------------------------------------------------------------------
## PCT matrix
## ------------------------------------------------------------------

#' Per-sample percentile (PCT) matrix.
#'
#' For each sample column, pct = rank(x, ties.method = "average") /
#' n_genes.  Matches scipy.stats.rankdata's default applied column by
#' column, as in the original pct_matrix().
#'
#' @param X Numeric matrix or data.frame, genes x samples.
#' @return Numeric matrix of the same dimensions and dimnames as X,
#'   with values in (0, 1].
pct_matrix <- function(X) {
  X <- .as_gene_matrix(X)
  g <- nrow(X)
  out <- matrix(NA_real_, nrow = g, ncol = ncol(X),
                dimnames = dimnames(X))
  for (j in seq_len(ncol(X))) {
    out[, j] <- rank(X[, j], ties.method = "average") / g
  }
  out
}


## ------------------------------------------------------------------
## Ruler construction
## ------------------------------------------------------------------

#' Build a PrecancerRuler from the two endpoint pools.
#'
#' @param X0 Expression matrix (genes x samples) of the 0-end pool.
#' @param X1 Expression matrix (genes x samples) of the 1-end pool.
#'   X0 and X1 must share the same gene rows in the same order; if they
#'   carry the same gene set in a different order, X1 is reordered to
#'   X0's order, and if the gene sets differ the function stops.
#' @param bands Band sizes; the frozen default is
#'   c(10, 20, 50, 100, 200, 500).  Every band must be a positive
#'   integer no larger than the number of genes (the original build
#'   assumes a gene space much larger than the largest band).
#' @return A list of class "precancer_ruler" with components:
#'   \describe{
#'     \item{genes}{Character vector: the gene space (rownames).}
#'     \item{bands}{The band sizes, in the order supplied.}
#'     \item{delta}{Named numeric vector: endpoint delta per gene,
#'       mean PCT(1-end) - mean PCT(0-end).}
#'     \item{up, down}{Named lists, one element per band (named by the
#'       band size as a string), each a character vector of gene
#'       symbols of that band's length.}
#'     \item{a0, a1}{Named numeric vectors, one value per band: the
#'       median raw score over the 0-end pool (a0) and over the 1-end
#'       pool (a1).}
#'     \item{n0, n1}{Endpoint pool sizes (numbers of columns of X0, X1).}
#'   }
build_ruler <- function(X0, X1,
                        bands = c(10, 20, 50, 100, 200, 500)) {
  X0 <- .as_gene_matrix(X0, "X0")
  X1 <- .as_gene_matrix(X1, "X1")

  genes <- rownames(X0)
  if (!identical(rownames(X1), genes)) {
    if (setequal(rownames(X1), genes)) {
      X1 <- X1[genes, , drop = FALSE]
    } else {
      stop("X0 and X1 must share the same gene rows: their rownames ",
           "differ beyond a reordering.", call. = FALSE)
    }
  }
  if (ncol(X0) < 1L || ncol(X1) < 1L) {
    stop("Both endpoint pools must contain at least one sample.",
         call. = FALSE)
  }
  if (length(bands) < 1L || anyNA(bands) || any(bands < 1) ||
      any(bands != floor(bands))) {
    stop("bands must be positive integers.", call. = FALSE)
  }
  if (any(bands > length(genes))) {
    stop("band(s) ", paste(bands[bands > length(genes)],
                           collapse = ", "),
         " exceed the gene space size (", length(genes), "); ",
         "the original construction assumes bands smaller than ",
         "the gene space.", call. = FALSE)
  }
  bands <- as.integer(bands)

  pct0 <- pct_matrix(X0)
  pct1 <- pct_matrix(X1)

  # Endpoint delta: pool MEANS of PCT (original definition).
  delta <- rowMeans(pct1) - rowMeans(pct0)
  names(delta) <- genes

  # Stable ordering by delta: method = "radix" is a stable sort, so
  # ties keep their original gene order, as in the Python reference.
  ord_desc <- order(delta, decreasing = TRUE,  method = "radix")
  ord_asc  <- order(delta, decreasing = FALSE, method = "radix")

  band_names <- as.character(bands)
  up <- down <- vector("list", length(bands))
  names(up) <- names(down) <- band_names
  a0 <- a1 <- numeric(length(bands))
  names(a0) <- names(a1) <- band_names

  for (k in seq_along(bands)) {
    b <- bands[k]
    up_idx   <- ord_desc[seq_len(b)]
    down_idx <- ord_asc[seq_len(b)]
    up[[k]]   <- genes[up_idx]
    down[[k]] <- genes[down_idx]
    # Anchors: pool MEDIANS of the raw score (original definition).
    a0[k] <- stats::median(.raw_score(pct0, up_idx, down_idx))
    a1[k] <- stats::median(.raw_score(pct1, up_idx, down_idx))
  }

  structure(
    list(genes = genes, bands = bands, delta = delta,
         up = up, down = down, a0 = a0, a1 = a1,
         n0 = ncol(X0), n1 = ncol(X1)),
    class = "precancer_ruler"
  )
}


## ------------------------------------------------------------------
## Projection
## ------------------------------------------------------------------

#' Project samples onto a ruler, returning coordinates.
#'
#' The rows of X are matched to the ruler's gene space by name (and
#' reordered to it); if any ruler gene is missing from X the function
#' stops with an error naming the missing genes.  Genes in X outside
#' the ruler's space are dropped before ranking, so the PCT ranks are
#' computed within the ruler's gene space.  When X is the full cohort
#' matrix the ruler was built from, the returned coordinates reproduce
#' the original build's coordinates.
#'
#' @param X Expression matrix, genes x samples.
#' @param ruler A "precancer_ruler" object from build_ruler().
#' @return Numeric matrix with one row per sample of X (rownames =
#'   sample ids) and one column per band, named coord_10, coord_20,
#'   ... in the ruler's band order.  Coordinate at band n is
#'   (raw - a0_n) / (a1_n - a0_n); by construction the 0-end pool's
#'   median coordinate is 0 and the 1-end pool's median is 1.
project_samples <- function(X, ruler) {
  if (!inherits(ruler, "precancer_ruler")) {
    stop("ruler must be an object of class \"precancer_ruler\" ",
         "from build_ruler().", call. = FALSE)
  }
  X <- .as_gene_matrix(X)
  genes <- ruler$genes

  missing_genes <- setdiff(genes, rownames(X))
  if (length(missing_genes) > 0L) {
    stop("X is missing ", length(missing_genes),
         " gene(s) from the ruler's gene space: ",
         paste(utils::head(missing_genes, 10), collapse = ", "),
         if (length(missing_genes) > 10L) ", ..." else "",
         call. = FALSE)
  }
  # Genes outside the ruler's space are dropped by this matching;
  # the PCT ranks below are then computed within the ruler's space.
  X <- X[genes, , drop = FALSE]

  pct <- pct_matrix(X)
  gene_pos <- seq_along(genes)
  names(gene_pos) <- genes

  out <- matrix(NA_real_, nrow = ncol(X), ncol = length(ruler$bands),
                dimnames = list(colnames(X),
                                paste0("coord_", ruler$bands)))
  for (k in seq_along(ruler$bands)) {
    b <- as.character(ruler$bands[k])
    up_idx   <- gene_pos[ruler$up[[b]]]
    down_idx <- gene_pos[ruler$down[[b]]]
    raw <- .raw_score(pct, up_idx, down_idx)
    out[, k] <- (raw - ruler$a0[[b]]) / (ruler$a1[[b]] - ruler$a0[[b]])
  }
  out
}


## ------------------------------------------------------------------
## Frozen shape classifier (band 200 in the original build)
## ------------------------------------------------------------------

#' Classify the shape of a stratum-median sequence.
#'
#' The frozen classifier of build_axis.py / common_clean.classify(),
#' applied in the original at band 200, in this exact order.  Let
#' m = the stratum medians in the judged sequence order (first = 0-end
#' stratum, last = invasive stratum, advanced precursor =
#' second-to-last element of m), steps = adjacent differences of m,
#' and inversions = the steps that are < 0.  Then:
#'   1. UNRESOLVED      if the number of inversions is >= 2, OR any
#'                      inversion is < -0.20;
#'   2. EARLY-LOADING   else if the advanced-precursor median >= 0.50;
#'   3. JUMP-AT-INVASION else if the largest step is the last step AND
#'                      the advanced-precursor median < 0.35;
#'   4. GRADED          otherwise.
#' For the largest step, ties resolve to the FIRST maximum: Python's
#' numpy.argmax takes the first maximum, and R's which.max() also
#' takes the first maximum, so which.max() is used and relied on here.
#'
#' @param medians Numeric vector of stratum medians (at band 200 in
#'   the original use) in sequence order.  If `sequence` is NULL, the
#'   names of `medians` are taken as the stratum labels.
#' @param sequence Optional character vector of stratum labels, of the
#'   same length as `medians`, in the judged order.
#' @return A list with components:
#'   \describe{
#'     \item{shape_class}{One of "UNRESOLVED", "EARLY-LOADING",
#'       "JUMP-AT-INVASION", "GRADED".}
#'     \item{margin}{Advanced-precursor median - 0.50.}
#'     \item{invasion_step_share}{(m_last - m_adv) / (m_last - m_first);
#'       NaN when m_last == m_first, as in the Python original.}
#'     \item{adv_precursor_median}{The second-to-last median.}
#'     \item{steps}{Adjacent differences of `medians`.}
#'     \item{n_inversions}{Number of steps < 0.}
#'     \item{largest_step}{The largest step (NA if fewer than 2
#'       medians).}
#'     \item{largest_step_transition}{"from->to" stratum labels of the
#'       largest step when sequence labels are available, otherwise NA.}
#'   }
classify_shape <- function(medians, sequence = NULL) {
  if (!is.numeric(medians) || length(medians) < 2L) {
    stop("medians must be a numeric vector of at least two stratum ",
         "medians, in sequence order.", call. = FALSE)
  }
  m <- as.numeric(medians)
  if (is.null(sequence)) {
    sequence <- names(medians)
  } else {
    if (length(sequence) != length(m)) {
      stop("sequence must have the same length as medians.",
           call. = FALSE)
    }
    sequence <- as.character(sequence)
  }

  steps <- diff(m)
  inv <- steps[steps < 0]
  n_inversions <- length(inv)
  adv <- m[length(m) - 1L]
  total <- m[length(m)] - m[1L]
  share <- if (total != 0) (m[length(m)] - adv) / total else NaN

  # which.max() takes the first maximum, matching numpy.argmax.
  li <- if (length(steps) > 0L) which.max(steps) else NA_integer_

  shape_class <-
    if (n_inversions >= 2L || any(inv < -0.20)) {
      "UNRESOLVED"
    } else if (adv >= 0.50) {
      "EARLY-LOADING"
    } else if (!is.na(li) && li == length(steps) && adv < 0.35) {
      "JUMP-AT-INVASION"
    } else {
      "GRADED"
    }

  transition <- NA_character_
  if (!is.null(sequence) && length(sequence) == length(m) &&
      !is.na(li)) {
    transition <- paste0(sequence[li], "->", sequence[li + 1L])
  }

  list(shape_class = shape_class,
       margin = adv - 0.50,
       invasion_step_share = share,
       adv_precursor_median = adv,
       steps = steps,
       n_inversions = n_inversions,
       largest_step = if (is.na(li)) NA_real_ else steps[li],
       largest_step_transition = transition)
}


## ------------------------------------------------------------------
## Preprocessing: expression filters
##
## These mirror the expression limbs used with
## common_clean.apply_filters(): in the reference drivers the limb is
## a per-gene logical vector, e.g. (X >= 1).sum(axis=1) >= n for FPKM
## data, or the CPM analogue for counts.  n_min_stratum is the
## driver's per-axis threshold (typically the smallest stratum size).
## ------------------------------------------------------------------

#' Expression filter for count data.
#'
#' A gene passes iff its CPM is >= 1 in at least `n_min_stratum`
#' samples, where CPM = X / column-sum * 1e6 (per sample column).
#'
#' @param X Count matrix, genes x samples.
#' @param n_min_stratum Minimum number of samples passing the cutoff.
#' @return Logical vector over the genes (rownames of X).
expression_filter_counts <- function(X, n_min_stratum) {
  X <- .as_gene_matrix(X)
  lib <- colSums(X)
  if (any(lib <= 0)) {
    stop("All samples must have a positive library size (column sum) ",
         "to compute CPM.", call. = FALSE)
  }
  cpm <- sweep(X, 2L, lib, FUN = "/") * 1e6
  pass <- rowSums(cpm >= 1) >= n_min_stratum
  names(pass) <- rownames(X)
  pass
}

#' Expression filter for FPKM (already normalised) data.
#'
#' A gene passes iff its value is >= 1 in at least `n_min_stratum`
#' samples.
#'
#' @param X FPKM matrix, genes x samples.
#' @param n_min_stratum Minimum number of samples passing the cutoff.
#' @return Logical vector over the genes (rownames of X).
expression_filter_fpkm <- function(X, n_min_stratum) {
  X <- .as_gene_matrix(X)
  pass <- rowSums(X >= 1) >= n_min_stratum
  names(pass) <- rownames(X)
  pass
}


## ------------------------------------------------------------------
## Preprocessing: sex inference (refs.py, revision C2(i))
## ------------------------------------------------------------------

#' Infer sex from counts or FPKM via Y-chromosome markers.
#'
#' Mirrors refs.infer_sex_counts().  The marker set is the subset of
#' Y_MARKERS present in rownames(X); if no marker is present the
#' function stops (the Python original asserts the same).  For
#' unit = "cpm" the counts are first converted to CPM
#' (X / column-sum * 1e6); for unit = "fpkm" the values are used as
#' they are.  The score for a sample is the mean of the (converted)
#' marker values, and the call is male ("M") iff score >= 1, else "F".
#'
#' @param X Expression matrix, genes x samples (counts or FPKM).
#' @param unit Either "cpm" (X holds counts) or "fpkm" (X already
#'   normalised).
#' @return A list with components:
#'   \describe{
#'     \item{calls}{Character vector of "M"/"F" per sample.}
#'     \item{scores}{Numeric vector of marker-mean scores per sample.}
#'     \item{markers}{The marker genes actually used.}
#'   }
infer_sex_counts_fpkm <- function(X, unit = c("cpm", "fpkm")) {
  unit <- match.arg(unit)
  X <- .as_gene_matrix(X)
  markers <- Y_MARKERS[Y_MARKERS %in% rownames(X)]
  if (length(markers) == 0L) {
    stop("No Y markers in the gene space of X.", call. = FALSE)
  }
  E <- X
  if (unit == "cpm") {
    lib <- colSums(X)
    if (any(lib <= 0)) {
      stop("All samples must have a positive library size ",
           "(column sum) to compute CPM.", call. = FALSE)
    }
    E <- sweep(X, 2L, lib, FUN = "/") * 1e6
  }
  scores <- colMeans(E[markers, , drop = FALSE])
  calls <- ifelse(scores >= 1.0, "M", "F")
  names(calls) <- colnames(X)
  list(calls = calls, scores = scores, markers = markers)
}

#' Infer sex from normalised array intensities via z-scores.
#'
#' Mirrors refs.infer_sex_array().  Each gene row is z-scored across
#' samples (row mean and row standard deviation, the latter with the
#' n - 1 denominator, as in R's sd() and pandas' .std()).  The score
#' for a sample is the mean z-score of the Y markers present, minus
#' the z-score of XIST when XIST is present; when XIST is absent the
#' marker term alone is used and the return value flags it.  The call
#' is male ("M") iff score > 0, else "F".
#'
#' @param X Normalised intensity matrix, genes x samples.
#' @return A list with components:
#'   \describe{
#'     \item{calls}{Character vector of "M"/"F" per sample.}
#'     \item{scores}{Numeric vector of scores per sample.}
#'     \item{markers}{The marker genes actually used.}
#'     \item{xist_missing}{TRUE when XIST was absent and the marker
#'       term alone was used.}
#'   }
infer_sex_array <- function(X) {
  X <- .as_gene_matrix(X)
  markers <- Y_MARKERS[Y_MARKERS %in% rownames(X)]
  if (length(markers) == 0L) {
    stop("No Y markers in the gene space of X.", call. = FALSE)
  }
  row_mean <- rowMeans(X)
  row_sd <- apply(X, 1L, stats::sd)
  Z <- sweep(sweep(X, 1L, row_mean, FUN = "-"), 1L, row_sd, FUN = "/")
  yterm <- colMeans(Z[markers, , drop = FALSE])
  if ("XIST" %in% rownames(Z)) {
    scores <- yterm - Z["XIST", ]
    xist_missing <- FALSE
  } else {
    scores <- yterm
    xist_missing <- TRUE
  }
  calls <- ifelse(scores > 0, "M", "F")
  names(calls) <- colnames(X)
  list(calls = calls, scores = scores, markers = markers,
       xist_missing = xist_missing)
}


## ------------------------------------------------------------------
## Preprocessing: construction revision (common_clean.apply_filters)
## ------------------------------------------------------------------

#' Apply the frozen construction revision to a gene space.
#'
#' Mirrors common_clean.apply_filters(), in its exact order:
#'   1. protein-coding filter (keep genes in `protein_coding`);
#'   2. expression limb: keep genes for which `expr_pass` is TRUE
#'      (skipped when `expr_pass` is NULL, e.g. array data, where the
#'      limb is not applicable);
#'   3. drop the sex genes: union(chry_genes, chrx_escape_genes,
#'      "XIST").
#'
#' The reference gene sets are inputs, never hard-coded; see the file
#' header for where the reference build obtains them (GENCODE v36;
#' Tukiainen et al. 2017 Supplementary Table 1).
#'
#' @param X Expression matrix, genes x samples, on the original space.
#' @param protein_coding Character vector (set) of protein-coding gene
#'   symbols.
#' @param chry_genes Character vector (set) of chromosome-Y genes.
#' @param chrx_escape_genes Character vector (set) of chromosome-X
#'   escapee genes.
#' @param expr_pass Optional logical vector over the genes of X: either
#'   named by gene symbol (aligned by name, with genes missing from it
#'   treated as FALSE, matching the Python original's
#'   reindex(...).fillna(False)) or unnamed and of length nrow(X)
#'   (taken in row order).  NULL means the expression limb is not
#'   applicable.
#' @return A list with components:
#'   \describe{
#'     \item{X}{The filtered matrix, rows in their original order.}
#'     \item{attrition}{Named integer vector with the Python original's
#'       keys: space_original, dropped_not_protein_coding,
#'       dropped_expression_filter (NA when the limb is not
#'       applicable), dropped_sex_chromosome, dropped_chrY,
#'       dropped_chrX_escapee_or_XIST, space_clean.  As in the
#'       original, each dropped_* count is taken against the genes
#'       still kept at that stage, so dropped_chrY +
#'       dropped_chrX_escapee_or_XIST can double-count a gene present
#'       in both sets, while dropped_sex_chromosome counts the union.}
#'   }
apply_construction_revision <- function(X, protein_coding, chry_genes,
                                        chrx_escape_genes,
                                        expr_pass = NULL) {
  X <- .as_gene_matrix(X)
  genes <- rownames(X)

  is_pc <- genes %in% protein_coding
  keep <- is_pc
  dropped_not_pc <- sum(!is_pc)

  if (!is.null(expr_pass)) {
    if (!is.logical(expr_pass)) {
      stop("expr_pass must be a logical vector or NULL.",
           call. = FALSE)
    }
    if (!is.null(names(expr_pass))) {
      ep <- expr_pass[genes]
      ep[is.na(ep)] <- FALSE
      ep <- as.logical(ep)
    } else {
      if (length(expr_pass) != length(genes)) {
        stop("An unnamed expr_pass must have one value per gene ",
             "(length nrow(X)).", call. = FALSE)
      }
      ep <- expr_pass
      ep[is.na(ep)] <- FALSE
    }
    dropped_expr <- sum(is_pc & !ep)
    keep <- keep & ep
  } else {
    dropped_expr <- NA_integer_
  }

  sex_genes <- union(union(chry_genes, chrx_escape_genes), "XIST")
  is_sex <- genes %in% sex_genes
  is_chry <- genes %in% chry_genes
  is_chrx_or_xist <- genes %in% union(chrx_escape_genes, "XIST")
  dropped_sex <- sum(keep & is_sex)
  dropped_chry <- sum(keep & is_chry)
  dropped_chrx <- sum(keep & is_chrx_or_xist)
  keep <- keep & !is_sex

  attrition <- c(
    space_original                = length(genes),
    dropped_not_protein_coding    = as.integer(dropped_not_pc),
    dropped_expression_filter     = as.integer(dropped_expr),
    dropped_sex_chromosome        = as.integer(dropped_sex),
    dropped_chrY                  = as.integer(dropped_chry),
    dropped_chrX_escapee_or_XIST  = as.integer(dropped_chrx),
    space_clean                   = as.integer(sum(keep))
  )
  list(X = X[keep, , drop = FALSE], attrition = attrition)
}
