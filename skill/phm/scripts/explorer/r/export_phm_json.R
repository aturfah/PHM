## export_phm_json.R
##
## Generic exporter: turns ANY PHMv2() result into the JSON schema consumed
## by the "PHM Explorer" interactive app. Always exports the FULL fidelity
## merge tree (every fitted component as a leaf, every merge) -- the app
## itself handles collapsing that down to a smaller number of leaves/blocks
## for display, live, so this script never needs to know about a display
## threshold.
##
## Usage:
##   source("export_phm_json.R")
##
##   ## fit is already 2D -- X doubles as both the density input and the plot
##   export_phm_json(phm2, X = X, out_path = "my_result.json", label = "my analysis")
##
##   ## fit is higher-dimensional -- X (full-dimensional) still drives the
##   ## posterior shading, but the scatter is laid out with a separate 2D
##   ## embedding (UMAP, t-SNE, PCA, ...) that has nothing to do with the fit
##   embedding <- umap::umap(X)$layout
##   export_phm_json(phm2, X = X, xy = embedding, out_path = "my_result.json")
##
##   ## no access to the original data at all, only someone else's posteriors
##   ## and a layout -- both supplied directly, X isn't needed
##   export_phm_json(phm2, xy = embedding, z = my_posteriors, out_path = "my_result.json")
##
## Arguments:
##   phm2      A PHMv2() result (required). Works for a single-fit result or
##             a pooled/ensemble paramsList (e.g. from
##             constructPmcParamsSubAggMclust) -- nothing here assumes an
##             mclust object exists.
##   X         Optional original-space data, matrix/data.frame, used ONLY to
##             compute posterior probabilities when `z` isn't supplied. Its
##             column count must match the fit's own dimensionality (every
##             column PHMv2 was fit on) -- this is deliberately NOT truncated
##             to 2 columns for the posteriors. When `xy` isn't given, X[, 1:2]
##             also serves as the scatter layout (see `xy`).
##   xy        Optional n x 2 coordinates for the scatter panel specifically
##             -- what the point actually LOOKS like on screen. Any 2D
##             layout works: the fit's own two dimensions, a UMAP or t-SNE
##             embedding computed separately, a PCA projection, and so on.
##             It's never used for anything but placing the dots. If omitted
##             and `X` is given, the first two columns of `X` are used
##             (xy = X[, 1:2]) -- for a 2D fit that is the fitted space itself.
##   z         Optional n x K posterior-probability matrix (K = number of
##             fitted components), e.g. mcl$z for a single Mclust fit. If X
##             is supplied but z is not, it is computed generically from
##             phm2$paramsList (Gaussian mixture posterior via Cholesky
##             log-density + softmax), so this works even when there is no
##             mclust object at all (pooled/ensemble fits included). Supply
##             this directly when you have posteriors from elsewhere (or a
##             non-Gaussian fit) -- X is then not needed at all.
##   annotation  Optional length-n factor/character/logical/integer vector of
##             categorical labels, one per row of the layout (`xy`, or `X` when
##             it is already 2D). Adds a second, static scatter panel in which
##             every category gets its own color. It is display-only: it plays
##             no part in the fit or in the posterior shading, and it works even
##             without `X`/`z` (then only that static panel is shown). Factor
##             level order is kept as the legend order; NA = "unlabeled".
##   annotation_name  Optional short name for the annotation (e.g. "cell type"),
##             shown as the static panel's title.
##   out_path  Output JSON path.
##   label     Short free-text string identifying this fit/run, shown in
##             the page footer (e.g. "compound benchmark, n=11700, seed=202").
##   digits    Rounding for point coordinates and heights (default 4).
##   prob_eps  Posterior probabilities below this are treated as zero and
##             dropped from the (sparse) exported representation (default
##             0.005) -- mixture posteriors are typically concentrated on a
##             handful of components per point, so this keeps the export
##             small regardless of how many components were fitted.
##   threshold Merges whose value is not above this are left out of the
##             drawn tree, exactly as in PHM's plotPHMv2Dendrogram() (default
##             0: a merge with value exactly 0 -- no overlap at all -- is
##             shown as a dashed join above the tree, not at a d* height).
##   chunk_rows  Points per chunk when computing posteriors (default 10000).
##             Peak memory for that step is about 3 * chunk_rows * K * 8
##             bytes, whatever the number of points.
##
## Needs only jsonlite; the PHM package itself is not required. The merge
## tree is read straight from phm2$mergeComps / phm2$mergeValues, with the
## same leaf order and d* heights as PHM's own constructVisData().
##
## Alignment: row i of `xy`, `z` and `annotation` must describe the same
## observation as row i of `X` -- this function can only check the lengths,
## and stops with an error if they disagree; verifying that the rows are in
## the same ORDER is the caller's job.
##
## The scatter panel appears only when BOTH a 2D layout (`xy`, or X[, 1:2]
## when `xy` is omitted) and a source of posterior probabilities (`z`, or `X` in
## the fit's native dimensionality) are available. A layout with no way to
## shade it is not enough on its own -- the app has nothing else to color
## the points by.

suppressPackageStartupMessages({
  library(jsonlite)
})

export_phm_json <- function(phm2, X = NULL, xy = NULL, z = NULL, annotation = NULL,
                             annotation_name = NULL, out_path = "phm_export.json",
                             label = NULL, digits = 4, prob_eps = 0.005,
                             threshold = 0, chunk_rows = 10000) {

  stopifnot(!is.null(phm2), !is.null(phm2$paramsList))
  K <- length(phm2$paramsList)
  d <- length(phm2$paramsList[[1]]$mean)

  if (!is.null(X)) X <- as.matrix(X)
  if (!is.null(xy)) {
    xy <- as.matrix(xy)
    if (ncol(xy) != 2) stop("xy must have exactly 2 columns (it's the scatter panel's plot layout).")
  }

  ## No separate layout given: plot the first two columns of X. For a 2D fit
  ## that is the fitted space itself; for higher-dimensional X it is just
  ## X[, 1:2] (X itself, all columns, still drives the posteriors).
  if (is.null(xy) && !is.null(X) && ncol(X) >= 2) {
    if (ncol(X) > 2) {
      message("xy not supplied: plotting the first two columns of X (X[, 1:2]) in the scatter panel. ",
              "Pass `xy` to use a different 2D layout (e.g. UMAP/t-SNE/PCA).")
    }
    xy <- X[, 1:2, drop = FALSE]
  }

  has_layout <- !is.null(xy)
  n <- if (has_layout) nrow(xy) else if (!is.null(X)) nrow(X) else NA_integer_

  ## ---- alignment checks: sizes only -- row ORDER can't be verified here ----
  if (has_layout && !is.null(X) && nrow(X) != nrow(xy)) {
    stop(sprintf("xy has %d row(s) but X has %d -- they must describe the same observations, in the same order.",
                 nrow(xy), nrow(X)))
  }
  if (has_layout && !is.null(z) && nrow(z) != nrow(xy)) {
    stop(sprintf("z has %d row(s) but the layout has %d.", nrow(z), nrow(xy)))
  }
  has_annot <- !is.null(annotation)
  if (has_annot) {
    if (!has_layout) stop("annotation needs a 2D layout: pass `xy` (or a 2-column X) as well.")
    if (length(annotation) != n) {
      stop(sprintf("annotation has %d element(s) but the layout has %d row(s).", length(annotation), n))
    }
    if (!is.factor(annotation)) annotation <- factor(annotation)
    annotation <- droplevels(annotation)
  }

  ## ---- posterior probabilities, only needed if there's a layout to shade ----
  ## Computed (or, for a supplied z, sparsified) in chunks of `chunk_rows`
  ## points, so the dense n x K matrix of component densities is never held
  ## in memory: peak use is about 3 * chunk_rows * K * 8 bytes.
  compute_z <- FALSE
  if (has_layout && is.null(z)) {
    if (is.null(X)) {
      ## With an annotation the static category panel still has something to
      ## show; only the posterior-shaded panel is dropped (no z to shade it).
      if (!has_annot) {
        warning("xy was supplied without X or z -- no posterior probabilities to shade the ",
                "scatter with, so the scatter panel will be omitted. Pass `z` directly, or ",
                "pass `X` (the fit's own original-space data) so it can be computed.")
        has_layout <- FALSE
      }
    } else if (ncol(X) != d) {
      stop(sprintf(
        paste("X has %d column(s) but the fit has %d dimension(s) -- pass the fit's FULL",
              "original-space data as X (used only to compute posteriors; never truncated",
              "or plotted), and use `xy` for whatever 2D layout you actually want plotted",
              "(e.g. a UMAP/t-SNE embedding). If you don't have the original data, compute",
              "posteriors yourself and pass them as `z` instead."),
        ncol(X), d
      ))
    } else {
      compute_z <- TRUE
    }
  }

  has_scatter <- has_layout && (compute_z || !is.null(z))
  has_points <- has_scatter || (has_layout && has_annot)

  if (has_points) {
    ## Rough size of what this export will put in front of a browser: the
    ## coordinates plus a few sparse posterior entries per point.
    est_mb <- n * (if (has_scatter) 60 else 20) / 1e6
    chunk_mb <- 3 * min(chunk_rows, n) * K * 8 / 1e6
    message(sprintf("exporting %d points x %d components: posterior working memory ~%.0f MB (chunks of %d points); ",
                    n, K, chunk_mb, min(chunk_rows, n)),
            sprintf("expected export size ~%.0f MB", est_mb))
    if (n > 200000) {
      warning(sprintf(paste("%d points is a lot for a browser page: the export will be roughly %.0f MB",
                            "and every hover recolors every point. Consider exporting a random subsample",
                            "(the same rows of X, xy and annotation)."), n, est_mb), call. = FALSE)
    }
  }

  ## Gaussian log-density constants, with one Cholesky factor per DISTINCT
  ## covariance (an EEE fit shares a single one across all components).
  if (compute_z) {
    params <- phm2$paramsList
    cov_key <- vapply(params, function(p) paste(signif(as.vector(p$var), 12), collapse = ","), "")
    cov_id <- match(cov_key, unique(cov_key))
    chols <- lapply(seq_len(max(cov_id)), function(j) {
      tryCatch(chol(matrix(params[[which(cov_id == j)[1]]]$var, d, d)), error = function(e) NULL)
    })
    log_const <- vapply(seq_len(K), function(k) {
      R <- chols[[cov_id[k]]]
      if (is.null(R)) return(-Inf)
      log(params[[k]]$prob) - 0.5 * d * log(2 * pi) - sum(log(diag(R)))
    }, 0)
    white_means <- matrix(NA_real_, d, K)      # R^{-T} mu_k, one column per component
    for (k in seq_len(K)) {
      R <- chols[[cov_id[k]]]
      if (!is.null(R)) white_means[, k] <- backsolve(R, as.vector(params[[k]]$mean), transpose = TRUE)
    }
  }
  chunk_posterior <- function(rows) {
    if (!compute_z) return(as.matrix(z[rows, , drop = FALSE]))
    Xc <- X[rows, , drop = FALSE]
    log_dens <- matrix(-Inf, length(rows), K)
    for (j in seq_along(chols)) {
      R <- chols[[j]]
      if (is.null(R)) next
      comps <- which(cov_id == j)
      W <- t(backsolve(R, t(Xc), transpose = TRUE))
      M <- white_means[, comps, drop = FALSE]
      maha <- outer(rowSums(W^2), colSums(M^2), "+") - 2 * (W %*% M)
      log_dens[, comps] <- sweep(-0.5 * pmax(maha, 0), 2, log_const[comps], "+")
    }
    m <- log_dens[cbind(seq_along(rows), max.col(log_dens, ties.method = "first"))]
    unnorm <- exp(log_dens - m)
    unnorm / rowSums(unnorm)
  }

  ## ---- sparse per-point posterior probabilities (only components with
  ## prob > prob_eps are kept, largest first; this is what lets the export
  ## stay small even for a pooled/ensemble fit with thousands of components).
  ## Each point is a 2-column matrix, written as [[component, prob], ...]. ----
  sparse_z <- NULL
  if (has_scatter) {
    sparse_z <- vector("list", n)
    for (s in seq(1, n, by = chunk_rows)) {
      rows <- s:min(n, s + chunk_rows - 1)
      zc <- chunk_posterior(rows)
      hit <- which(zc > prob_eps, arr.ind = TRUE)
      p <- zc[hit]
      o <- order(hit[, 1], -p)
      hit <- hit[o, , drop = FALSE]; p <- round(p[o], 3)
      by_row <- split(seq_along(p), factor(hit[, 1], levels = seq_along(rows)))
      sparse_z[rows] <- lapply(by_row, function(ii) cbind(hit[ii, 2], p[ii]))
    }
    names(sparse_z) <- NULL
  }

  ## ---- the merge tree, read straight from the fit ----
  ## PHMv2 records merge K -> K-1, ..., 2 -> 1 in mergeComps[[k]] = c(i, j):
  ## cluster j (of the k current ones) is folded into cluster i -- exactly
  ## what PHM::recoverGroupsv2() replays. Leaf order and d* heights follow
  ## PHM's own constructVisData(): merges whose value is not above
  ## `threshold` (e.g. exactly 0 -- no overlap at all) are the ones PHM
  ## leaves out of its dendrogram, drawing the remaining subtrees side by
  ## side with dashed tops. They are kept here, flagged `disconnected`, with
  ## no d* height, so the app can draw them the same way.
  merge_vals <- phm2$mergeValues
  merge_comps <- phm2$mergeComps
  if (is.null(merge_comps) || is.null(merge_vals) || length(merge_comps) < K) {
    stop("the fit has no complete mergeComps/mergeValues -- is it a PHMv2() result?")
  }
  if (!identical(phm2$mergeCriterion, "alpha")) {
    stop("only PHMv2 fits with mergeCriterion = \"alpha\" are supported (heights use PHM's d* scale)")
  }
  ## PHM draws merges K..stop_idx: everything from the first merge that is
  ## not above the threshold upward is left out
  stop_idx <- suppressWarnings(min(which(merge_vals > threshold)))
  draw <- if (is.finite(stop_idx)) seq_len(K) >= stop_idx else rep(FALSE, K)
  draw[1] <- FALSE

  members <- as.list(seq_len(K))            # current clusters, in PHM's slot order
  subtree <- as.list(seq_len(K))            # nested left/right, for the leaf order
  base <- rep(0, K)                         # height each current cluster was formed at
  n_drawn <- sum(draw[2:K])
  d_heights <- log1p(1 / merge_vals[K:2][seq_len(n_drawn)]) + seq_len(n_drawn) * 1e-6
  merges <- vector("list", K - 1)
  for (step in seq_len(K - 1)) {
    k <- K - step + 1                       # merging k clusters into k - 1
    ij <- as.integer(unname(merge_comps[[k]]))
    i <- ij[1]; j <- ij[2]
    if (draw[k]) {
      h <- d_heights[step]
      h <- max(h, base[i] + 1e-6, base[j] + 1e-6)   # never below a child (as PHM does)
    } else {
      h <- NA_real_
    }
    merges[[step]] <- list(left = members[[i]], right = members[[j]], height = h,
                           value = merge_vals[k], disconnected = !draw[k])
    members[[i]] <- c(members[[i]], members[[j]]); members[[j]] <- NULL
    subtree[[i]] <- list(subtree[[i]], subtree[[j]]); subtree[[j]] <- NULL
    base[i] <- if (is.na(h)) base[i] else h; base <- base[-j]
  }
  flatten <- function(t) if (is.list(t)) c(flatten(t[[1]]), flatten(t[[2]])) else t
  xlab_order <- as.integer(flatten(subtree[[1]]))   # position (1..K) -> component label
  pos_of <- setNames(seq_along(xlab_order), xlab_order)

  ## ---- build 2K-1 "nodes": K leaves + (K-1) internal merges, in the SAME
  ## full-fidelity form the interactive app already knows how to draw; the
  ## app collapses this down to fewer leaves for display, at render time ----
  nodes <- vector("list", K + (K - 1))
  for (pos in seq_len(K)) {
    comp <- xlab_order[pos]
    nodes[[pos]] <- list(type = "leaf", id = paste0("leaf", comp), members = comp,
                         pos_min = pos, pos_max = pos, height = 0)
  }
  max_h <- if (n_drawn > 0) max(vapply(merges, function(m) if (is.na(m$height)) 0 else m$height, 0)) else 1
  for (i in seq_len(K - 1)) {
    mrg <- merges[[i]]
    all_members <- sort(c(mrg$left, mrg$right))
    positions <- pos_of[as.character(all_members)]
    nodes[[K + i]] <- list(
      type = "internal", id = paste0("node", i),
      members = all_members,
      left_members = I(mrg$left), right_members = I(mrg$right),
      pos_min = min(positions), pos_max = max(positions),
      ## a disconnected merge has no d* height; it gets a placeholder above
      ## every drawn merge only so that "chronological = ascending height"
      ## still holds -- the app keeps it out of the height and color scales
      height = if (mrg$disconnected) ceiling(max_h) + i else mrg$height,
      ## the raw merge value (alpha-scaled Delta Pmc), as text so values like
      ## 1e-54 survive the export's fixed decimal rounding
      value = formatC(mrg$value, format = "g", digits = 4),
      disconnected = mrg$disconnected
    )
  }

  export <- list(
    ## Filter(): an unset label (NULL) is left out instead of written as {}
    meta = Filter(Negate(is.null), list(
      K = K, mergeCriterion = phm2$mergeCriterion, threshold = threshold,
      n = if (has_points) n else NULL,
      label = label,
      generatedAt = format(Sys.time(), "%Y-%m-%d %H:%M %Z")
    )),
    xlabOrder = xlab_order,
    nodes = lapply(nodes, function(nd) { nd$members <- I(nd$members); nd })
  )
  if (has_points) {
    export$points <- list(x1 = round(xy[, 1], digits), x2 = round(xy[, 2], digits))
  }
  if (has_scatter) export$z <- sparse_z
  if (has_points && has_annot) {
    export$annotation <- list(
      name = if (is.null(annotation_name)) "annotation" else annotation_name,
      levels = I(levels(annotation)),
      codes = I(as.integer(annotation))      # 1-based index into levels; NA -> null
    )
  }

  write_json(export, out_path, auto_unbox = TRUE, digits = digits, na = "null")
  cat("wrote", out_path, ",", file.size(out_path), "bytes  (K =", K,
      if (has_points) paste0(", n = ", n) else ", no scatter data",
      if (has_points && has_annot) paste0(", annotation: ", nlevels(annotation), " categories") else "", ")\n")
  invisible(export)
}
