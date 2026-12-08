# precancer_ruler_null.R -- Gene-sharing label-permutation null
# =====================================================================
#
# A generalisation of the PERMUTE and REPORT sections of
#   analysis_paper/split_cross_cancer/
#       permutation_null_lineage_core.py
# (Juehua, 2026-12-06), which replaced a uniform-draw null as the gate
# for cross-axis "lineage core" claims (genes recurring in the top
# lists of many axes).
#
# The null design, exactly as in the original: within each axis
# independently, permute the sample stratum labels (stratum sizes are
# preserved by construction, because a permutation only reassigns the
# existing labels), rebuild the endpoint pools from the permuted
# labels (first element of the axis's sequence = 0-end, last = 1-end),
# recompute the endpoint delta from the axis's precomputed PCT matrix,
# and take the top-band up / down gene sets.  Counting, over all axes,
# how many genes then appear in >= k axes' lists gives one replicate
# of the core size at threshold k; repeating this n_perm times gives
# the null distribution against which the observed core size is read.
# Because only labels move, each dataset's gene-gene correlation
# structure and expression distribution are preserved.
#
# Dependencies: this file assumes pct_matrix() from precancer_ruler.R
# is available.  Source that file first, e.g.
#   source("precancer_ruler.R")
#   source("precancer_ruler_null.R")
# The core estimator math (PCT, endpoint delta) is NOT redefined here
# under a second definition; the delta is recomputed from the PCT
# matrix exactly as in precancer_ruler.R / the Python original
# (pool means of PCT, 1-end minus 0-end).
#
# Two cross-language notes:
#   * RNG: the Python original uses numpy.random.default_rng(seed);
#     this file uses R's set.seed(seed) and sample().  The two streams
#     are not the same sequence of permutations, so null summaries from
#     the two implementations agree in distribution, not replicate by
#     replicate.
#   * Boundary ties in permuted lists: the Python original takes the
#     top-200 SET of a permuted axis by numpy.argpartition on the
#     delta, whose deterministic order resolves boundary ties its own
#     way.  This file instead takes the top-band set by the stable,
#     order()-based ordering used for the observed lists (ties broken
#     by original gene order).  When the delta value at the band
#     boundary is tied, the permuted set can therefore differ between
#     the Python and R implementations.  The observed lists in both
#     implementations use the sorted (stable) path.
# =====================================================================


## ------------------------------------------------------------------
## Observed core counts
## ------------------------------------------------------------------

#' Count genes shared by at least k axes' top lists.
#'
#' @param axes_lists A list with one element per axis, each a list with
#'   character vectors `up` and `down` (that axis's top-list gene sets,
#'   e.g. at band 200).  Each axis's vector is treated as a set:
#'   duplicates within an axis count once.
#' @param thresholds Integer vector of recurrence thresholds k.
#' @return A data.frame with one row per direction ("up", "down") and
#'   threshold, and columns direction, threshold, count: the number of
#'   genes appearing in at least k axes' lists for that direction.
observed_core_counts <- function(axes_lists, thresholds) {
  if (length(axes_lists) < 1L) {
    stop("axes_lists must contain at least one axis.", call. = FALSE)
  }
  for (i in seq_along(axes_lists)) {
    a <- axes_lists[[i]]
    if (is.null(a$up) || is.null(a$down)) {
      stop("axes_lists[[", i, "]] must have `up` and `down` gene ",
           "vectors.", call. = FALSE)
    }
  }
  if (length(thresholds) < 1L || anyNA(thresholds) ||
      any(thresholds < 1) || any(thresholds != floor(thresholds))) {
    stop("thresholds must be positive integers.", call. = FALSE)
  }

  rows <- list()
  for (direction in c("up", "down")) {
    # Recurrence of each gene = number of axes whose set contains it.
    all_genes <- unlist(lapply(axes_lists,
                               function(a) unique(as.character(
                                 a[[direction]]))),
                        use.names = FALSE)
    recurrence <- if (length(all_genes) > 0L) {
      table(all_genes)
    } else {
      table(character(0))
    }
    for (k in thresholds) {
      rows[[length(rows) + 1L]] <- data.frame(
        direction = direction,
        threshold = as.integer(k),
        count = as.integer(sum(recurrence >= k)),
        stringsAsFactors = FALSE
      )
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}


## ------------------------------------------------------------------
## Label-permutation null
## ------------------------------------------------------------------

# Top-band up / down gene sets from a delta vector, by the stable
# order()-based ordering (ties broken by original gene order).  See
# the header note on how the Python original's argpartition path can
# resolve boundary ties differently.
.top_band_sets <- function(delta, genes, band) {
  ord_desc <- order(delta, decreasing = TRUE,  method = "radix")
  ord_asc  <- order(delta, decreasing = FALSE, method = "radix")
  list(up   = genes[ord_desc[seq_len(band)]],
       down = genes[ord_asc[seq_len(band)]])
}

# Endpoint delta from a precomputed PCT matrix and a label vector:
# mean PCT over samples labelled with the 1-end stratum minus mean PCT
# over samples labelled with the 0-end stratum.  This is the original
# definition, shared with precancer_ruler.R; it is computed from the
# PCT matrix (not re-derived from raw expression) exactly as the
# Python permutation loop does.
.endpoint_delta <- function(pct, labels, stratum0, stratum1) {
  j0 <- labels == stratum0
  j1 <- labels == stratum1
  rowMeans(pct[, j1, drop = FALSE]) - rowMeans(pct[, j0, drop = FALSE])
}

# Core counts for one collection of per-axis top lists, in the same
# shape as observed_core_counts() but returned as a numeric vector
# keyed "<direction>@<threshold>" for fast accumulation over replicates.
.core_count_vector <- function(axes_lists, thresholds) {
  oc <- observed_core_counts(axes_lists, thresholds)
  v <- oc$count
  names(v) <- paste0(oc$direction, "@", oc$threshold)
  v
}

#' Gene-sharing label-permutation null.
#'
#' @param axes A list with one element per axis, each a list with:
#'   \describe{
#'     \item{X}{Expression matrix, genes x samples.}
#'     \item{labels}{Character vector of stratum labels, aligned to
#'       the columns of X.}
#'     \item{sequence}{Character vector giving the stratum order; its
#'       first element is the 0-end stratum and its last element is
#'       the 1-end stratum.}
#'   }
#'   Axes may have different gene spaces; core counts are taken over
#'   gene symbols, as in the original (whose roster axes each carried
#'   their own measured space over a shared symbol universe).
#' @param thresholds Integer vector of recurrence thresholds k at
#'   which core sizes are counted (per direction).
#' @param n_perm Number of permutation replicates (default 500, as in
#'   the original).
#' @param seed RNG seed (default 20261206, the original's seed).  The
#'   seed is set with set.seed() at the start of the call; see the
#'   header note on R vs numpy RNG streams.
#' @param band Band size of the top lists (default 200, as in the
#'   original).  Must not exceed any axis's gene count.
#' @return A data.frame with one row per direction ("up", "down") and
#'   threshold, and columns:
#'   \describe{
#'     \item{direction, threshold}{The direction and threshold k.}
#'     \item{observed}{Observed core count: genes in >= k axes' lists
#'       under the true labels.}
#'     \item{null_mean, null_median, null_p95, null_max}{Summaries of
#'       the core count over the n_perm permutation replicates.  The
#'       95th percentile uses R's default type-7 quantile, the linear
#'       interpolation numpy.percentile uses by default.}
#'     \item{n_ge}{Number of replicates whose core count was >= the
#'       observed count.}
#'     \item{p_empirical_plus1}{(n_ge + 1) / (n_perm + 1), the
#'       plus-one empirical p-value reported by the original's REPORT
#'       section.}
#'   }
permutation_null <- function(axes, thresholds, n_perm = 500,
                             seed = 20261206, band = 200) {
  if (!exists("pct_matrix", inherits = TRUE)) {
    stop("pct_matrix() is not available: source precancer_ruler.R ",
         "before precancer_ruler_null.R.", call. = FALSE)
  }
  if (length(axes) < 1L) {
    stop("axes must contain at least one axis.", call. = FALSE)
  }
  if (length(n_perm) != 1L || is.na(n_perm) || n_perm < 1 ||
      n_perm != floor(n_perm)) {
    stop("n_perm must be a positive integer.", call. = FALSE)
  }
  if (length(band) != 1L || is.na(band) || band < 1 ||
      band != floor(band)) {
    stop("band must be a positive integer.", call. = FALSE)
  }
  band <- as.integer(band)
  n_perm <- as.integer(n_perm)

  # ---- Prepare each axis once: validate, precompute its PCT matrix.
  prepared <- vector("list", length(axes))
  observed_lists <- vector("list", length(axes))
  for (i in seq_along(axes)) {
    ax <- axes[[i]]
    if (is.null(ax$X) || is.null(ax$labels) || is.null(ax$sequence)) {
      stop("axes[[", i, "]] must have X, labels and sequence.",
           call. = FALSE)
    }
    X <- ax$X
    if (is.data.frame(X)) X <- as.matrix(X)
    if (!is.matrix(X) || !is.numeric(X) ||
        is.null(rownames(X))) {
      stop("axes[[", i, "]]$X must be a numeric matrix (genes x ",
           "samples) with gene symbols as rownames.", call. = FALSE)
    }
    labels <- as.character(ax$labels)
    if (length(labels) != ncol(X)) {
      stop("axes[[", i, "]]$labels must be aligned to the columns ",
           "of X (length ", ncol(X), ").", call. = FALSE)
    }
    sequence <- as.character(ax$sequence)
    if (length(sequence) < 2L) {
      stop("axes[[", i, "]]$sequence must have at least two strata ",
           "(0-end first, 1-end last).", call. = FALSE)
    }
    stratum0 <- sequence[1L]
    stratum1 <- sequence[length(sequence)]
    if (!any(labels == stratum0) || !any(labels == stratum1)) {
      stop("axes[[", i, "]] has no samples at one of its endpoint ",
           "strata (\"", stratum0, "\" / \"", stratum1, "\").",
           call. = FALSE)
    }
    if (band > nrow(X)) {
      stop("band (", band, ") exceeds the gene count of axes[[", i,
           "]] (", nrow(X), ").", call. = FALSE)
    }
    pct <- pct_matrix(X)
    genes <- rownames(X)
    prepared[[i]] <- list(pct = pct, genes = genes, labels = labels,
                          stratum0 = stratum0, stratum1 = stratum1)
    delta_obs <- .endpoint_delta(pct, labels, stratum0, stratum1)
    observed_lists[[i]] <- .top_band_sets(delta_obs, genes, band)
  }

  observed <- .core_count_vector(observed_lists, thresholds)
  keys <- names(observed)

  # ---- Permute: within each axis independently, permute the labels,
  #      rebuild the endpoint pools, recompute delta from the
  #      precomputed PCT matrix, take the top-band sets, recount.
  set.seed(seed)
  null_counts <- matrix(NA_integer_, nrow = n_perm, ncol = length(keys),
                        dimnames = list(NULL, keys))
  for (rep in seq_len(n_perm)) {
    perm_lists <- vector("list", length(prepared))
    for (i in seq_along(prepared)) {
      ax <- prepared[[i]]
      # sample(labels) permutes the label vector, so the permuted
      # endpoint pools keep the true pools' sizes by construction.
      perm_labels <- sample(ax$labels)
      delta <- .endpoint_delta(ax$pct, perm_labels,
                               ax$stratum0, ax$stratum1)
      perm_lists[[i]] <- .top_band_sets(delta, ax$genes, band)
    }
    null_counts[rep, ] <- .core_count_vector(perm_lists, thresholds)
  }

  # ---- Report, in the original's summary form.
  rows <- list()
  for (key in keys) {
    parts <- strsplit(key, "@", fixed = TRUE)[[1L]]
    arr <- null_counts[, key]
    obs <- unname(observed[[key]])
    n_ge <- sum(arr >= obs)
    rows[[length(rows) + 1L]] <- data.frame(
      direction = parts[1L],
      threshold = as.integer(parts[2L]),
      observed = as.integer(obs),
      null_mean = mean(arr),
      null_median = stats::median(arr),
      null_p95 = unname(stats::quantile(arr, probs = 0.95,
                                        type = 7)),
      null_max = as.integer(max(arr)),
      n_ge = as.integer(n_ge),
      p_empirical_plus1 = (n_ge + 1) / (n_perm + 1),
      stringsAsFactors = FALSE
    )
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
