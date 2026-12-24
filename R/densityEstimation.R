#' Global (Ensemble) Density Estimation
#'
#' @description
#' Fits `M` Gaussian mixture models, each to a (sub)sample of `X`, and pools
#' their components into one mixture density, returned as a component list
#' ready for [PHMv2()]. Each replicate is fit by [fitDensityReplicate()], the
#' same function the PHM ensemble pipeline uses (see [fitPHMEnsemble()]), so
#' the same `M`, subsample size and seeds give the same components here as
#' in [fitPHMEnsemble()] or the scripts in `inst/ensemble/`.
#'
#' @details
#' Each replicate draws `round(rho * nrow(X))` rows (or `subsampleSize`
#' rows), without replacement unless `replace = TRUE`, and selects a model
#' and number of components by BIC. If the best `G` is the largest value
#' tried, the range is widened automatically (see `GStep`/`GMax`, passed
#' through `...`). The `M` replicates are pooled with equal weights, so
#' each contributes `1/M` of the total probability.
#'
#' With `saveDir` set, each replicate's result is saved there and reused on
#' later calls with the same `prefix`, subsample size and replicate index,
#' unless `overwrite = TRUE`.
#'
#' @param X Numeric data matrix (\eqn{N \times D}).
#' @param M Number of replicates. Default 1, a single density estimate.
#' @param rho Fraction of rows used per replicate. Default `NULL`, all rows.
#' @param subsampleSize Number of rows used per replicate, as an alternative
#'   to `rho`. Default `NULL`.
#' @param replace Whether to draw each replicate's rows with replacement.
#' @param seeds Seeds for the `M` replicates. The default,
#'   `phmSeeds(1000, M)`, matches [fitPHMEnsemble()]'s default `seedBase`.
#' @param numCores Number of replicates fit in parallel (forked processes;
#'   not available on Windows).
#' @param saveDir Folder in which to save each replicate's result for reuse.
#'   `NULL` (default) saves nothing.
#' @param prefix File name prefix for saved replicates. Ignored if `saveDir`
#'   is `NULL`.
#' @param overwrite Whether to refit replicates that are already saved.
#'   Ignored if `saveDir` is `NULL`.
#' @param verbose Verbosity level for print statements. \code{TRUE}/\code{FALSE} print all or none. See [verbosityPrint()].
#' @param ... Further arguments to [fitDensityReplicate()], such as `G`,
#'   `modelNames`, `GStep`, `GMax` and `stage2Init`.
#'
#' @examples
#' set.seed(1)
#' dat <- matrix(c(rnorm(200), rnorm(200, 5), rnorm(200, -5)), ncol = 2, byrow = TRUE)
#' params <- globalDensityEstimation(dat, M = 2, rho = 0.8, G = 1:5)
#' length(params)
#'
#' @returns List of lists, one per pooled component, each with the
#' component's `prob`, `mean`, `var` and `class`.
#'
#' @export
globalDensityEstimation <- function(X,
                                    M=1,
                                    rho=NULL,
                                    subsampleSize=NULL,
                                    replace=F,
                                    seeds=phmSeeds(1000, M),
                                    numCores=1,
                                    saveDir=NULL,
                                    prefix="global",
                                    overwrite=F,
                                    verbose=F,
                                    ...) {
    ## Validate inputs
    if (!is.null(rho) && !is.null(subsampleSize)) {
        stop("Cannot specify both rho and subsampleSize parameters")
    }
    if (length(seeds) != M) {
        stop("Length of seeds must be equal to M")
    }

    ## Subsample size, expressed as rho for fitDensityReplicate()
    N <- nrow(X)
    if (!is.null(subsampleSize)) {
        rho <- subsampleSize / N
    } else if (is.null(rho)) {
        rho <- 1
    }
    subsampleSize <- round(rho * N)
    verbosityPrint("Subsample size per replicate:", subsampleSize, vValue=verbose, vLevel=1)

    ## Prepare save directory
    if (!is.null(saveDir) && !dir.exists(saveDir)) dir.create(saveDir, recursive = TRUE)

    ## Fit replicates, in parallel if requested
    apply_func <- lapply
    if (numCores > 1 && M > 1) {
        apply_func <- function(X, FUN) {
            parallelApply(X, FUN, numCores, mc.preschedule=FALSE)
        }
        verbosityPrint("Running in Parallel;", numCores, "cores", vValue=verbose, vLevel=1)
    }

    results <- apply_func(1:M, function(idx) {
        filename <- if (is.null(saveDir)) NA else
            file.path(saveDir, paste(prefix, "ssize", subsampleSize, "Repl", idx, "replicate.rds", sep="_"))

        if (!is.na(filename) && file.exists(filename) && !overwrite) {
            verbosityPrint("Loading Replicate", idx, vValue=verbose, vLevel=2)
            return(readRDS(filename))
        }

        verbosityPrint("Running Replicate", idx, "| Seed:", seeds[idx], vValue=verbose, vLevel=2)
        args <- list(X, idx = idx, seed = seeds[idx], rho = rho, replace = replace, ...)
        if (is.null(args$extendVerbose)) args$extendVerbose <- isTRUE(verbose) | verbose > 0
        if (is.null(args$label)) args$label <- prefix
        res <- do.call(fitDensityReplicate, args)
        if (!is.na(filename)) saveRDS(res, filename)
        res
    })

    failed <- vapply(results, function(r) is.null(r) || inherits(r, "try-error"), logical(1))
    if (any(failed)) {
        stop(sprintf("replicate(s) %s failed", paste(which(failed), collapse = ", ")))
    }

    verbosityPrint("Complete!", vValue=verbose, vLevel=1)

    poolDensityReplicates(results, replicateWeighting = "equal", label = prefix)
}


#' Localized (Ensemble) Density Estimation
#'
#' @description 
#' Fits `M` Gaussian mixture models, each to a (sub)sample of `X`, and pools
#' their components into one mixture density, returned as a component list
#' ready for [PHMv2()]. Unlike [globalDensityEstimation()] which fits a GMM directoy
#' to the data, this method first partitions the data into clusters and estimates each cluster-specific density
#' using a weighted EM procedure.
#'
#' @details 
#' Each replicate draws `round(rho * nrow(X))` rows (or `subsampleSize`
#' rows), without replacement unless `replace = TRUE`, and selects a model
#' and number of components by BIC. The subsample is partitioned using \code{partitionFunc}
#' and cluster assignment weights are calculated using \code{weightFunc}. 
#' 
#' We use a weighted EM procedure to perform density estimation, and aggregate the cluster-specific
#' densities into an overall mixture model. The `M` replicates are pooled with equal weights, so
#' each contributes `1/M` of the total probability.
#'
#' With `saveDir` set, each replicate's result is saved there and reused on
#' later calls with the same `prefix`, subsample size and replicate index,
#' unless `overwrite = TRUE`.
#' 
#' @inheritParams globalDensityEstimation
#' @param partitionFunc Function taking input matrix `X`` and `seed` as input and returning a vector of partition labels.
#' @param partitionFuncParams List of additional parameters to be passed to partitionFunc.
#' @param weightFunc Function that accepts input matrix `X` and cluster vector as inputs, returns an NxK weight matrix.
#' @param weightFuncParams List of additional parameters to be passed to weightFunc.
#' @param weightThreshold For weighted GMM, ignore observations with weight below this value.
#' @param preserveClusters Whether to keep the components for a partition together or to treat them separately
#' @param ... Additional parameters passed to [mclust::Mclust()], such as `G` and `modelNames`
#' 
#' @examples
#' set.seed(1)
#' partitionFunc <- function(X, K=10, seed=1) {
#'   set.seed(seed)
#'   part <- kmeans(X, K)
#'   part$cluster
#' }
#' data("double_ring", package="PHM")
#' 
#' params <- localizedDensityEstimation(double_ring,
#'                            partitionFunc=partitionFunc, 
#'                            weightFunc=naiveWeightFunc, 
#'                            M=2,
#'                            modelNames="VVV")
#' 
#' @export 
localizedDensityEstimation <- function(X,
                                       partitionFunc=NULL,
                                       partitionFuncParams=list(),
                                       weightFunc=NULL,
                                       weightFuncParams=list(),
                                       weightThreshold=5e-3,
                                       preserveClusters=F,
                                       M=1, 
                                       rho=NULL,
                                       subsampleSize=NULL,
                                       replace=F,
                                       seeds=phmSeeds(1000, M),
                                       numCores=1,
                                       saveDir=NULL,
                                       prefix="global",
                                       overwrite=F,
                                       verbose=F,
                                       ...) {
    ## Validate inputs
    if (!is.null(rho) && !is.null(subsampleSize)) {
        stop("Cannot specify both rho and subsampleSize parameters")
    }
    if (length(seeds) != M) {
        stop("Length of seeds must be equal to M")
    }
    if (!is.double(weightThreshold)) {
        stop("Must use double for weightThreshold")
    }

    ## Logic for subsample size
    N <- nrow(X)
    subsamp <- F
    if (!is.null(subsampleSize)) {
        verbosityPrint("Subsample Size Provided =", subsampleSize, vValue=verbose, vLevel=1)
        subsamp <- T
    } else if (!is.null(rho)) {
        ## rho provided, use that
        subsampleSize = ceiling(N * rho)
        verbosityPrint("Rho Provided; Subsample Size =", subsampleSize, vValue=verbose, vLevel=1)
        subsamp <- T
    } else {
        subsampleSize <- N
        verbosityPrint("Using Full Sample; N =", subsampleSize, vValue=verbose, vLevel=1)
    }

    ## Prepare save directory
    backup_replicates <- F
    if (!is.null(saveDir)) {
        backup_replicates <- T
        if (!dir.exists(saveDir)) dir.create(saveDir)
        verbosityPrint("Saving to:", saveDir, vValue=verbose, vLevel=1)
    } else {
        saveDir <- ""
    }
    ## If multicore then use mclapply (via parallelApply(), which stops if a worker fails)
    apply_func <- lapply
    if (numCores > 1 && M > 1) {
        apply_func <- function(X, FUN) {
            parallelApply(X, FUN, numCores)
        }
        verbosityPrint("Running in Parallel;", numCores, "cores", vValue=verbose, vLevel=1)
    } else {
        verbosityPrint("Running with Single Process", vValue=verbose, vLevel=1)
    }

    results <- apply_func(1:M, function(idx) {
        seed <- seeds[idx]
        set.seed(seed)

        ## Whether this replicate has already been run; check in saveDir if specified
        filename <- paste(prefix, 
            "ssize", subsampleSize,
            "Repl", idx,
            "f.RDS", sep="_"
        )
        filename <- file.path(saveDir, filename)
        need_to_run <- !backup_replicates || overwrite || !file.exists(filename)

        if (need_to_run) {
            verbosityPrint("Running Replicate", idx, vValue=verbose, vLevel=2)

            ## Subset the observations OR use entire dataset
            if (subsamp) {
                sub_idx <- sample.int(N, size = subsampleSize, replace=replace)
                sub_X <- X[sub_idx, ]
            } else {
                sub_idx <- 1:N
                sub_X <- X
            }

            ## Partition Data + Construct Weight Matrix
            verbosityPrint("Running Clustering", vValue=verbose, vLevel=3)
            partitionFuncParams[["seed"]] <- seed
            partitionFuncParams[["X"]] <- sub_X
            partition <- do.call(partitionFunc, partitionFuncParams)


            verbosityPrint("Constructing Weights", vValue=verbose, vLevel=3)
            weightFuncParams[["X"]] <- sub_X
            weightFuncParams[["partition"]] <- partition
            weights <- do.call(weightFunc, weightFuncParams)


            ## Construct Weighted Density
            label_ids <- sort(unique(partition))
            params <- lapply(label_ids, function(k) {
                ## Get subset corresponding to this cluster
                clust_idx_k <- which(partition == k)
                sub_X_k <- sub_X[clust_idx_k, , drop=F]
                w <- weights[, k, drop=F]
                prob_reweight <- length(clust_idx_k) / nrow(sub_X)

                ## Apply Weight Threshold
                valid <- which(w >= weightThreshold)
                sub_X_k_valid <- sub_X[valid, , drop=F]
                w <- w[valid]

                verbosityPrint("Density Estimation: Cluster", k, vValue=verbose, vLevel=3)
                wmcl <- weightedMclust(sub_X_k_valid, 
                                       init_data=sub_X_k,
                                       weights=w, 
                                       verbose=verbose, ...)
                pars <- constructPmcParamsMclust(wmcl, T)
                if (M == 1) {
                  pars$class <- k
                } else {
                  ## Prefix cluster label with replicate
                  pars$class <- paste(idx, k, sep="_")
                }
                if (preserveClusters) {
                    pars$prob <- pars$prob * prob_reweight
                } else {
                    pars <- decomposeParams(list(pars))
                    for (idx in 1:length(pars)) {
                        pars[[idx]]$prob <- pars[[idx]]$prob * prob_reweight
                    }
                }

                pars
            })

            ## Write output
            if (backup_replicates) saveRDS(params, filename)
        } else {
            verbosityPrint("Loading Replicate", idx, vValue=verbose, vLevel=2)
            params <- readRDS(filename)
        }

        if (!preserveClusters) params <- do.call(c, params)

        params
    })
    results <- do.call(c, results)

    ## Normalize the Probabilities
    for (idx in 1:length(results)) {
        results[[idx]]$prob <- results[[idx]]$prob / M
    }

    verbosityPrint("Complete!", vValue=verbose, vLevel=1)

    results
}

###########################################
#### Sample Functions for Localized DE ####
###########################################


#' Naive (One-hot) Cluster Weight Calculation
#'
#' @description Constructs a one-hot weight matrix based on cluster assignments.
#'
#' @details An observation is assigned weight 1 for cluster k if it is a member of cluster k, 0 otherwise.
#' 
#' @param X Data matrix
#' @param partition Partition of observations in X into clusters
#' 
#' @export 
naiveWeightFunc <- function(X, partition) {
  one_hot <- matrix(0, nrow = length(partition), ncol = max(partition))
  one_hot[cbind(seq_along(partition), partition)] <- 1
  
  colnames(one_hot) <- 1:max(partition)
  one_hot
}


#' Distance-based Cluster Weight Calculation
#'
#' @description Constructs a weighting matrix based on the smallest distance to observations in a cluster.
#'
#' @details The weight for an observation to a given cluster is based on its distance to observations in that cluster.
#' The distances are aggregated using `aggFunc` (e.g., `min` for minimum distance, `mean` for average distance).
#' These distances are then optionally scaled and transformed with a softmax of the negative values to obtain the weights.
#' This corresponds to the intuition that smaller distance to a cluster implies larger weight for that cluster.
#' 
#' @inheritParams naiveWeightFunc
#' @param removeSelfDistance Whether to count distance to self (i.e., distance to assigned cluster is 0). Sets self-distance to `Inf`.
#' @param scaling Factor by which to multiply distances. Larger values places more weight on the assigned cluster.
#' @param aggFunc Function to aggregate distances from the observation to the cluster. Default is min (minimum distance used).
#' 
#' @export 
distanceWeightFunc <- function(X, partition, removeSelfDistance=F, scaling=1, aggFunc=min) {
  X <- as.matrix(X)
  N <- nrow(X)
  unique_clusters <- sort(unique(partition))
  K <- length(unique_clusters)
  row_sq <- rowSums(X^2)
  
  ## Get observation-cluster distance
  dist_to_clust <- matrix(0, nrow = N, ncol = K)
  for (k_idx in seq_along(unique_clusters)) {
    k <- unique_clusters[k_idx]
    clust_idx <- which(partition == k)
    
    ## Identity: ||a - b||^2 = ||a||^2 + ||b||^2 - 2<a, b>
    dist_to_k <- outer(row_sq, row_sq[clust_idx], "+")
    dist_to_k <- dist_to_k - 2 * (X %*% t(X[clust_idx, , drop = FALSE]))

    ## Allow Self-Distance?
    if (removeSelfDistance) {
      for (j in seq_along(clust_idx)) {
        dist_to_k[clust_idx[j], j] <- Inf
      }
    }

    ## Negative Values?
    dist_to_k[dist_to_k < 0] <- 0
    
    ## Minimum Distance to observation in cluster
    ## Alternative: matrixStats::rowMins(D2_k))
    dist_to_clust[, k_idx] <- apply(dist_to_k, 1, aggFunc)
  }

  ## Euclidean Distance; above is squared distance
  dist_to_clust <- scaling * sqrt(dist_to_clust)
  
  ## Softmax Distance for Weight
  mindist <- apply(dist_to_clust, 1, min)
  weights <- exp(-(dist_to_clust - mindist))
  weights <- weights / rowSums(weights)
  
  colnames(weights) <- unique_clusters
  
  weights
}


#' Plot 2D Mixture Densities
#'
#' Draws contour lines for the 2D Gaussian mixture densities in a PHM
#' \code{paramsList}, one set of contours per cluster. You can also overlay the
#' observed data, colored by a partition.
#'
#' Each cluster's density is evaluated on a regular grid as
#' \eqn{\sum_k \pi_k \, \phi(x; \mu_k, \Sigma_k)}, using that cluster's
#' components. The weights are not renormalized within a cluster, so contour
#' heights are on the scale of the full mixture.
#'
#' @param paramsList A list of clusters in standard PHM form. Each element
#'   needs \code{prob} (length-\eqn{K} vector of mixture weights), \code{mean}
#'   (\eqn{2 \times K} matrix; a length-2 vector is accepted when
#'   \eqn{K = 1}) and \code{var} (\eqn{2 \times 2 \times K} array; a
#'   \eqn{2 \times 2} matrix is accepted when \eqn{K = 1}). An optional
#'   \code{class} element labels the cluster; if it is missing, the list index
#'   is used.
#' @param X Optional \eqn{n \times 2} matrix or data frame of observations to
#'   draw as points.
#' @param partition Optional vector of length \code{nrow(X)} giving each
#'   observation's group. It is converted to a factor and used to color the
#'   points. If \code{NULL}, all points get the first color.
#' @param colors Character vector of colors. Used for the points and, when
#'   \code{colorDensity = TRUE}, for the contours. Defaults to the 12-color
#'   \code{RColorBrewer} "Paired" palette. Clusters take colors in
#'   \code{paramsList} order. If any \code{partition} label matches a cluster
#'   \code{class}, points with that label get the same color as the cluster,
#'   and partition labels that match no class take the colors after the
#'   clusters'. Otherwise the partition levels take colors from the start of
#'   \code{colors}, in factor-level order.
#' @param xlim,ylim Length-2 numeric vectors giving the plot window, which is
#'   also the region where densities are evaluated. If \code{NULL}, each is
#'   taken from the range of \code{X}, padded by \code{margin}. Both are
#'   required when \code{X} is \code{NULL}.
#' @param margin Fraction of the data range added to each side when
#'   \code{xlim}/\code{ylim} are computed from \code{X}. Default \code{0.1}.
#' @param gridResolution Number of grid points per axis. The density is
#'   evaluated at \code{gridResolution^2} points per cluster, so the cost grows
#'   quadratically. Default \code{200}.
#' @param densityLevels Numeric vector of density values at which to draw
#'   contours. These are absolute density heights, so suitable values depend
#'   on the scale of the data (see Failure cases).
#' @param densityLevelWidth Line width of the contours. Default \code{0.5}.
#' @param colorDensity Logical. If \code{TRUE}, each cluster's contours get a
#'   color from \code{colors}; otherwise all contours are black.
#' @param displayDensityClasses Logical. If \code{TRUE}, each cluster's \code{class} is
#'   drawn at its center (see Details). Default \code{FALSE}.
#' @param textSize Base text size passed to \code{ggplot2::element_text()}.
#' @param legendPosition Passed to \code{ggplot2::theme(legend.position = )};
#'   default \code{"none"}.
#' @param pointArgs Named list of extra arguments passed to
#'   \code{ggplot2::geom_point()} for the observations, e.g.
#'   \code{list(size = 0.5, alpha = 0.3)}. Ignored when \code{X} is
#'   \code{NULL}. A fixed \code{color}/\code{colour} here overrides the
#'   partition coloring.
#' @param contourArgs Named list of extra arguments passed to
#'   \code{ggplot2::geom_contour()} for the densities, e.g.
#'   \code{list(linetype = "dashed", alpha = 0.7)}. Values here override the
#'   defaults: \code{linewidth} takes precedence over
#'   \code{densityLevelWidth}, and \code{color}/\code{colour} replaces black
#'   (or the per-cluster colors when \code{colorDensity = TRUE}).
#' @param densityClassArgs Named list of extra arguments passed to
#'   \code{ggplot2::geom_label()} for the density classs labels, e.g.
#'   \code{list(size = 2, fill = "grey90")}. Values here override the defaults:
#'   \code{size} replaces the size derived from \code{textSize}, and
#'   \code{label} replaces the \code{class} labels. Vectors need one entry per
#'   cluster, in \code{paramsList} order. Ignored when
#'   \code{displayDensityClasses = FALSE}.
#'
#' @return A \code{ggplot} object.
#'
#' @section Failure cases:
#' \strong{Errors}
#' \itemize{
#'   \item \code{paramsList} has duplicated \code{class} labels.
#'   \item \code{X} does not have exactly 2 columns.
#'   \item \code{partition} does not have length \code{nrow(X)}.
#'   \item \code{X} is \code{NULL} and either \code{xlim} or \code{ylim} is
#'     missing.
#'   \item \code{pointArgs}, \code{contourArgs} or \code{densityClassArgs} is not a
#'     list, has unnamed elements, or sets \code{mapping}, \code{data} or (for contours)
#'     \code{breaks}; use \code{densityLevels} for the contour breaks.
#'   \item A cluster's \code{mean} or \code{var} has the wrong shape, or a
#'     covariance matrix is not symmetric positive definite. The error then
#'     comes from \code{mvtnorm::dmvnorm()}.
#' }
#' \strong{Warnings}
#' \itemize{
#'   \item \code{partition} needs more colors than \code{colors} has (when
#'     labels match classes, this counts the clusters plus the partition
#'     labels that are not classes). A warning is issued, and printing the
#'     plot will then fail in
#'     \code{scale_color_manual()} ("Insufficient values in manual scale").
#'     Supply a longer \code{colors} vector.
#'   \item \code{colorDensity = TRUE} but there are more clusters than
#'     \code{colors}. A warning is issued, and the contours are drawn in black.
#' }
#' \strong{Silent problems}
#' \itemize{
#'   \item If no value in \code{densityLevels} is reached by a cluster's
#'     density, that cluster draws no contours. This happens with widely
#'     spread data, where peak densities are small. \code{ggplot2} may only
#'     print "Zero contours were generated". Lower \code{densityLevels} to
#'     match the scale of your data.
#'   \item If \code{X} is constant in one coordinate, the computed limits for
#'     that axis have zero width and no contours can be drawn. Set
#'     \code{xlim}/\code{ylim} explicitly.
#'   \item Limits are applied with \code{coord_cartesian()}, so points and
#'     contours outside \code{xlim}/\code{ylim} are hidden, not dropped.
#'     \code{ggplot2}'s default 5\% axis expansion still applies.
#'   \item The center of a curved cluster can fall outside of its high-density
#'     region (e.g., a full ring is labelled at the middle of the ring).
#' }
#'
#' @examples
#' paramsList <- list(
#'   list(class = "A", prob = c(0.25, 0.25),
#'        mean = cbind(c(0, 0), c(0, 0)),
#'        var = array(c(1, 0.8, 0.8, 1, 1, -0.8, -0.8, 1), dim = c(2, 2, 2))),
#'   list(class = "B", prob = 0.5, mean = c(4, 4),
#'        var = matrix(c(1, -0.8, -0.8, 1), 2))
#' )
#' plotDensity2D(paramsList, xlim = c(-4, 8), ylim = c(-4, 8),
#'               densityLevels = c(0.01, 0.05), colorDensity = TRUE)
#'
#' ## Label the clusters
#' plotDensity2D(paramsList, xlim = c(-4, 8), ylim = c(-4, 8),
#'               densityLevels = c(0.01, 0.05), colorDensity = TRUE,
#'               displayDensityClasses = TRUE, densityClassArgs = list(size = 4))
#'
#' @importFrom ggplot2 .data
#' @export 
plotDensity2D <- function(paramsList,
                          X = NULL,
                          partition = NULL,
                          colors = RColorBrewer::brewer.pal(12, "Paired"),
                          xlim = NULL,
                          ylim = NULL,
                          margin = 0.1,
                          gridResolution = 200,
                          densityLevels = c(5e-2, 1e-1),
                          densityLevelWidth = 0.5,
                          colorDensity = FALSE,
                          displayDensityClasses = FALSE,
                          textSize = 8,
                          legendPosition = "none",
                          pointArgs = list(),
                          contourArgs = list(),
                          densityClassArgs = list()) {
 
  ## ---- Extra geom arguments ----
  checkGeomArgs <- function(args, argName, reserved) {
    if (!is.list(args)) stop(argName, " must be a list")
    if (length(args) > 0 &&
        (is.null(names(args)) || any(names(args) == "")))
      stop("All elements of ", argName, " must be named")
    bad <- intersect(names(args), reserved)
    if (length(bad) > 0)
      stop(argName, " cannot set: ", paste(bad, collapse = ", "))
    invisible(NULL)
  }
  checkGeomArgs(pointArgs, "pointArgs", c("mapping", "data"))
  checkGeomArgs(contourArgs, "contourArgs", c("mapping", "data", "breaks"))
  checkGeomArgs(densityClassArgs, "densityClassArgs", c("mapping", "data"))
 
  ## ---- Component names ----
  density_classes <- vapply(seq_along(paramsList), function(i) {
    cl <- paramsList[[i]]$class
    if (is.null(cl)) as.character(i) else as.character(cl)
  }, character(1))
  if (anyDuplicated(density_classes)) stop("paramsList classes must be unique")
  
  ## ---- Observations ----
  if (!is.null(X)) {
    X <- as.matrix(X)
    if (ncol(X) != 2) stop("X must have exactly 2 columns")
    if (!is.null(partition) && length(partition) != nrow(X))
      stop("partition must have length nrow(X)")
    pts <- data.frame(X1 = X[, 1], X2 = X[, 2],
                      part = factor(if (is.null(partition)) 1 else partition))
  }
 
  ## ---- Colors: one label, one color ----
  # If any partition label matches a paramsList class, points and contours
  # share a color map: classes take colors in paramsList order, and partition
  # labels that are not classes take the colors after them. Otherwise points
  # and contours each take colors from the start of `colors`.
  densityColors <- stats::setNames(colors[seq_along(density_classes)],
                                   density_classes)
  if (!is.null(X)) {
    alignColors <- !is.null(partition) &&
      any(levels(pts$part) %in% density_classes)
    colorLabels <- if (alignColors) {
      union(density_classes, levels(pts$part))
    } else {
      levels(pts$part)
    }
    if (alignColors) {
      # Order legend entries like paramsList
      pts$part <- factor(pts$part,
                         levels = intersect(colorLabels, levels(pts$part)))
    }
    if (length(colorLabels) > length(colors)) {
      warning("More partition levels than colors provided")
      pointColors <- colors
    } else {
      pointColors <- stats::setNames(
        colors[match(levels(pts$part), colorLabels)], levels(pts$part))
    }
  }
  
  ## ---- Limits: pad by a fraction of the data range ----
  if (is.null(X) && (is.null(xlim) || is.null(ylim)))
    stop("If X is not specified then xlim and ylim must be specified")
  padRange <- function(v) {
    r <- range(v, na.rm = TRUE)
    r + c(-1, 1) * margin * diff(r)
  }
  if (is.null(xlim)) xlim <- padRange(X[, 1])
  if (is.null(ylim)) ylim <- padRange(X[, 2])
  
  ## ---- Evaluation grid ----
  grid <- as.matrix(expand.grid(
    seq(min(xlim), max(xlim), length.out = gridResolution),
    seq(min(ylim), max(ylim), length.out = gridResolution)
  ))
  
  ## ---- Mixture density per class ----
  mixtureDensity <- function(params) {
    K <- length(params$prob)
    mu <- matrix(params$mean, nrow = 2)
    Sigma <- array(params$var, dim = c(2, 2, K))
    Reduce(`+`, lapply(seq_len(K), function(k) {
      params$prob[k] * mvtnorm::dmvnorm(grid, mean = mu[, k], sigma = Sigma[, , k])
    }))
  }
  
  nG <- nrow(grid)
  dens_df <- data.frame(
    X = rep(grid[, 1], length(paramsList)),
    Y = rep(grid[, 2], length(paramsList)),
    value = unlist(lapply(paramsList, mixtureDensity), use.names = FALSE),
    name = factor(rep(density_classes, each = nG), levels = density_classes)
  )
  
  ## ---- Plot ----
  plt <- ggplot2::ggplot()
  
  if (!is.null(X)) {
    plt <- plt +
      do.call(ggplot2::geom_point, c(
        list(mapping = ggplot2::aes(x = .data$X1, y = .data$X2, color = .data$part),
             data = pts),
        pointArgs
      )) +
      ggplot2::scale_color_manual(values = pointColors)
  }

  useDensityColor <- colorDensity && length(density_classes) <= length(colors)
  if (colorDensity && !useDensityColor)
    warning("Not enough colors for density classes; drawing contours in black.")

  contourDefaults <- list(data = dens_df, breaks = densityLevels,
                          linewidth = densityLevelWidth)
  if (useDensityColor) {
    if (!is.null(X)) plt <- plt + ggnewscale::new_scale_color()
    contourMapping <- ggplot2::aes(x = .data$X, y = .data$Y, z = .data$value,
                                   group = .data$name, color = .data$name)
  } else {
    contourMapping <- ggplot2::aes(x = .data$X, y = .data$Y, z = .data$value,
                                   group = .data$name)
    # Default black, unless the user supplied their own color
    if (!any(c("color", "colour") %in% names(contourArgs)))
      contourDefaults$color <- "black"
  }
  contourDefaults[names(contourArgs)] <- contourArgs
  plt <- plt + do.call(ggplot2::geom_contour, c(
    list(mapping = contourMapping),
    contourDefaults
  ))
  if (useDensityColor)
    plt <- plt + ggplot2::scale_color_manual(values = densityColors)
 
  ## ---- Cluster labels at the covariance-weighted center ----
  if (displayDensityClasses) {
    centers <- vapply(paramsList, function(params) {
      K <- length(params$prob)
      mu <- matrix(params$mean, nrow = 2)
      Sigma <- array(params$var, dim = c(2, 2, K))
      # prob-weighted precision matrices
      precs <- lapply(seq_len(K), function(k) {
        params$prob[k] * solve(Sigma[, , k])
      })
      rhs <- Reduce(`+`, lapply(seq_len(K), function(k) precs[[k]] %*% mu[, k]))
      as.vector(solve(Reduce(`+`, precs), rhs))
    }, numeric(2))
    label_df <- data.frame(X = centers[1, ], Y = centers[2, ],
                           name = density_classes)
    labelDefaults <- list(data = label_df, size = textSize / ggplot2::.pt,
                          show.legend = FALSE)
    labelDefaults[names(densityClassArgs)] <- densityClassArgs
    plt <- plt + do.call(ggplot2::geom_label, c(
      list(mapping = ggplot2::aes(x = .data$X, y = .data$Y,
                                  label = .data$name)),
      labelDefaults
    ))
  }
  
  plt +
    ggplot2::coord_cartesian(xlim = xlim, ylim = ylim) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = legendPosition,
                   panel.grid = ggplot2::element_blank(),
                   text = ggplot2::element_text(size = textSize))
}

#' Construct \eqn{P_{\rm{mc}}} parameter list from `Mclust` output
#'
#' @description
#' Take the output of `Mclust()` and format it for consumption by `compute*Pmc` and [PHM()] functions
#'
#' @details
#' This function takes the parameters object from the output of `Mclust()` and
#' transforms it to define a GMM for use in the `compute*Pmc` and `PHM` functions. The output
#' is a list of lists, where each sublist corresponds ot the parameters of a single
#' cluster distribution (default is a single Gaussian component, K = 1).
#'
#' If `singleElement = TRUE`, then all components will be combined into a single
#' list. 
#'
#' The parameters in each sublist are
#' - `mean` should be a `DxK` matrix where each column corresponds to a component mean
#' - `var` should be a `DxDxK` array where each slice corresponds to a covariance matrix
#' - `prob` should be a `K` dimensional vector for the proportions within the parent mixture
#'
#' @param mclustObj Output of `Mclust()` function call
#' @param singleElement Boolean, whether to combine into a single list element
#'
#' @examples
#' set.seed(1)
#' dat <- matrix(c(rnorm(200), rnorm(200, 3), rnorm(200, -3)), ncol=2, byrow=TRUE)
#' library(mclust)
#' mcl <- Mclust(dat)
#' constructPmcParamsMclust(mcl)
#'
#' @returns List of lists where each sublist contains the parameters for the
#' mixture component or a single list if `singleEleemnt` is `TRUE`.
#' @export
constructPmcParamsMclust <- function(mclustObj, singleElement=F) {
  params <- mclustObj$parameters

  K <- length(params$pro)
  if (mclustObj$d == 1) {
    params$mean <- matrix(params$mean, nrow=1)
    params$variance$sigma <- array(params$variance$sigmasq, dim=c(1, 1, K))
  }

  output <- lapply(1:K, function(j) {
    list(
      prob=params$pro[j],
      mean=params$mean[, j, drop=F],
      var=params$variance$sigma[, , j, drop=F],
      class=j
    )
  })

  if (singleElement) {
    g <- function(a, b) {
      list(
        mean=cbind(a$mean, b$mean),
        prob=c(a$prob, b$prob),
        var=abind::abind(a$var, b$var, along=3),
        class=NULL
      )
    }
    output <- Reduce(g, output)
  }
  return(output)
}

##########################################################
### Old Density Estimation Functions; to be Deprecated ###
##########################################################


#' Construct \eqn{P_{\rm{mc}}} parameter list from a partition
#'
#' @description
#' Estimates the mixture model density for a partition of the data using `Mclust`
#'
#' @details
#' Performs a naive density estimation, fitting a GMM to each partition separately.
#' Only observations in a cluster are considered to fit the GMM.
#'
#' See [constructPmcParamsMclust()] for a description of the output.
#'
#' @param partition Vector of labels for observations
#' @param data Numeric matrix
#' @param ... Parameters passed to [mclust::Mclust()]
#'
#' @examples
#' set.seed(1)
#' dat <- matrix(c(rnorm(200), rnorm(200, 3), rnorm(200, -3)), ncol=2, byrow=TRUE)
#' partition <- c(rep(1, 100), rep(2, 100), rep(3, 100))
#' params <- constructPmcParamsPartition(partition, dat, G=1:5)
#'
#' @returns List of lists where each sublist contains the
#' proportion, mean, covariance matrix estimates
#' for each cluster.
#' @export
constructPmcParamsPartition <- function(partition, data, ...) {
  if (is.null(dim(data))) data <- matrix(data, ncol=1)

  label_ids <- unique(partition)
  lapply(label_ids, function(k) {
    dat <- data[which(partition == k), , drop=F]
    mcl <- mclust::Mclust(dat, verbose=F, ...)
    pars <- constructPmcParamsMclust(mcl, T)

    pars$class <- k
    pars$prob <- pars$prob * mean(partition == k)
    return(pars)
  })
}


#' Construct \eqn{P_{\rm{mc}}} parameter list from a partition with weights
#'
#' @description
#' Estimates the weighted mixture model density for a partition of the data using `Mclust`.
#'
#' @details
#' This procedure attempts to account for clustering uncertainty when estimating the cluster densities.
#' For a given observation \eqn{x_i} and cluster \eqn{C_j} we estimate its cluster-specific weight based on an observation-cluster distance \eqn{d(x_i, C_j)}.
#' By default we take the observation-cluster distance to be the smallest Euclidean distance to any member in that cluster, and compute the weight for cluster \eqn{j} as:
#' \deqn{w_{ij} = \frac{e^{-d(x_i, C_j)}}{\sum_{k=1}^K e^{-d(x_i, C_k)}}}
#' [constructPmcParamsPartition()] is a special case of this procedure with weights of 1 if an observation is in a cluster and 0 otherwise.
#' The weights are then passed to a weighted EM procedure to estimate the cluster-specific density via GMM.
#'
#' See [constructPmcParamsMclust()] for a description of the output.
#'
#' @param partition Vector of labels for observations
#' @param data Numeric matrix for data (\eqn{N \times p})
#' @param weights Optional precomputed weight matrix (\eqn{N \times K})
#' @param threshold Threshold past which to not include weights (for computational efficiency)
#' @param linkFunc Function to use to combine all distances within a cluster for weight calculation. Default is \code{min}
#' @param verbose Whether to print out debug messages. Default is \code{FALSE}
#' @param ... Parameters passed to [mclust::Mclust()]
#'
#' @examples
#' set.seed(1)
#' dat <- matrix(c(rnorm(200), rnorm(200, 3), rnorm(200, -3)), ncol=2, byrow=TRUE)
#' partition <- c(rep(1, 100), rep(2, 100), rep(3, 100))
#' params_w <- constructPmcParamsWeightedPartition(partition, dat, G=1:5)
#'
#' @returns List of lists where each sublist contains the
#' proportion, mean, covariance matrix estimates
#' for each cluster.
#' @export
constructPmcParamsWeightedPartition <- function(partition, data, weights=NULL, threshold=1e-4, linkFunc=min, verbose=F, ...) {
  if (!is.factor(partition)) partition <- as.factor(partition)
  K <- length(unique(partition))

  if (is.null(dim(data)))
    data <- matrix(data, ncol=1)
  else if (!is.matrix(data)) {
    stop("data must be a matrix")
  }

  if (nrow(data) != length(partition))
    stop("data and partition must have same number of observations")

  ## Validate weights
  if (is.null(weights)) {
    # dist_mat <- as.matrix(dist(data, "euc"))
    dist_to_clust <- sapply(unique(partition), function(k) {
      clust_idx <- which(partition == k)
      clust_mat <- data[clust_idx, ]
      sapply(1:nrow(data), function(idx) {
        clust_dist <- colSums((t(clust_mat) - data[idx, ])^2)
        linkFunc(clust_dist[which(clust_dist > 0)])
      })
    })
    mindist <- apply(dist_to_clust, 1, min)
    weights <- exp(-1 * (dist_to_clust - mindist))
    weights <- weights / rowSums(weights)
  } else if (is.matrix(weights)) {
    if (ncol(weights) != K)
      stop("weights must have 1 column per cluster")
    if (nrow(weights) != nrow(data))
      stop("weights must have 1 row per observation")
  } else {
    stop("Weights must be provided as an {Observations}x{Clusters} matrix")
  }

  label_ids <- unique(partition)
  lapply(label_ids, function(k) {
    idx <- which(label_ids == k)
    dat <- data[which(partition == k), , drop=F]
    w <- weights[, idx]

    ## Filter ignore observations with w < threshold
    valid <- which(w >= threshold)
    data_valid <- data[valid, , drop=F]
    w <- w[valid]

    if (verbose) {
      cat("Estimating Cluster", which(label_ids == k),
          "of", length(label_ids), "Nk =", nrow(dat), "\n")
      cat("\tWeights:", round(sum(w), 4), "\n")
    }

    wmcl <- weightedMclust(data_valid, weights = w, init_data = dat, ...)
    pars <- constructPmcParamsMclust(wmcl, T)
    pars$class <- k
    pars$prob <- pars$prob * nrow(dat) / nrow(data)
    return(pars)
  })
}


#' Ensemble density estimation via Mclust
#'
#' @description Note this function has been deprecated, please use [globalDensityEstimation()] instead.
#'
#' @param data Numeric matrix for data
#' @param G Number of components for each ensembled model
#' @param replicates Number of replicates over which to ensemble
#' @param subsampSize Number of observations to draw in each replicate. If NULL use entire dataset in each replicate
#' @param saveDir Where to save intermediate density estimates (for rerunning analyses). NULL is not saving
#' @param prefix Filename prefix for saving intermediate density estimates
#' @param verbose Whether to print out logging messages
#' @param numCores Number of cores over which to parallelize
#' @param seeds List of seeds to use across replicates
#' @param ... Parameters to provide to Mclust
#'
#' @examples
#' set.seed(1)
#'
#' @returns List of lists where each sublist contains the
#' proportion, mean, covariance matrix estimates
#' for each component in the ensembled model.
#'
#' @export
constructPmcParamsSubAggMclust <- function(data,
                         replicates,
                         subsampSize=NULL,
                         G=NULL,
                         saveDir=NULL,
                         prefix="subAggMclust_",
                         verbose=F, numCores=1, 
                         seeds=NULL,
                         ...) {

  if (!is.null(seeds)) stopifnot(length(seeds) == replicates)

  ## If we want to save the results, set that up
  if (!is.null(saveDir)) {
    if (!dir.exists(saveDir)) dir.create(saveDir)
  }

  ## Default 10 components
  if (is.null(G)) G <- 1:10

  ## Multicore Processing if specified
  apply_func <- lapply
  if (numCores > 1) apply_func <- function(X, FUN) {
    parallelApply(X, FUN, numCores)
  }

  ## Break down into replicates
  if (is.null(seeds)) {
    seeds <- rep(NULL, replicates)
  }
  if (is.null(subsampSize)) {
    subsamp_dat <- lapply((1:replicates), function(idx) {
      list(
        idx=idx,
        dat=data,
        seed=seeds[idx]
      )
    })
  } else {
    subsamp_idx <- lapply(1:replicates, function(idx) {
      set.seed(seeds[idx])
      sample.int(nrow(data), subsampSize, replace=F)
    })
    subsamp_dat <- lapply(1:replicates, function(idx) {
      list(
        idx=idx,
        dat=data[subsamp_idx[[idx]], ],
        seed=seeds[idx]
      )
    })
  }


  ## Run the models of interest
  gmm_res <- apply_func(subsamp_dat, function(sub_obj) {
    idx <- sub_obj$idx
    subsamp_dat <- sub_obj$dat
    seed <- sub_obj$seed
    if (!is.null(seed)) set.seed(seed)

    ## Generate filename
    filename <- paste(prefix, "N", subsampSize, "G", max(G),
                      "repl", idx, "f.RData", sep="_")
    filename <- file.path(saveDir, filename)

    ## Either this file exists or filename is empty because saveDir is NULL
    need_to_run <- !file.exists(filename) || is.null(saveDir)

    if (need_to_run) {
      mcl <- mclust::Mclust(subsamp_dat, G=G,
                            verbose=verbose, ...)
      params <- constructPmcParamsMclust(mcl)
      for (g in 1:mcl$G) {
        params[[g]]$class <- paste(params[[g]]$class, idx, sep="_")
      }

      if (!is.null(saveDir)) save(params, subsamp_dat, file=filename)
    } else {
      load(filename)
    }

    params
  })

  ## Average over all estimated densities
  gmm_res <- do.call(c, gmm_res)
  for (idx in 1:length(gmm_res)) {
    gmm_res[[idx]]$prob <- gmm_res[[idx]]$prob / replicates
  }

  gmm_res
}

## Older localized ensemble; superseded by localizedDensityEstimation().
#' @noRd
constructPmcParamsLocalizedEnsemble <- function(data,
                                                clustFunc,
                                                replicates,
                                                subsampSize=NULL,
                                                G=NULL,
                                                saveDir=NULL,
                                                prefix="localizedEnsemble_",
                                                weighted=T,
                                                verbose=F, numCores=1, 
                                                seeds=NULL,
                                                ...) {
  if (is.null(seeds)) {

    seeds = 1:replicates
  } else {
    stopifnot(length(seeds) == replicates)
  }

  ## If we want to save the results, set that up
  if (!is.null(saveDir)) {
    if (!dir.exists(saveDir)) dir.create(saveDir)
  }

  ## Default 10 components
  if (is.null(G)) G <- 1:10

  ## Multicore Processing if specified
  apply_func <- lapply
  if (numCores > 1) apply_func <- function(X, FUN) {
    parallelApply(X, FUN, numCores)
  }

  ## Whether to do weighted or naive density
  density_func <- if (weighted) {
    constructPmcParamsWeightedPartition
  } else {
    constructPmcParamsPartition
  }

  ## Break down into replicates
  if (is.null(seeds)) {
    seeds <- rep(NULL, replicates)
  }
  if (is.null(subsampSize)) {
    subsamp_dat <- lapply((1:replicates), function(idx) {
      list(
        idx=idx,
        dat=data,
        seed=seeds[idx]
      )
    })
  } else {
    subsamp_idx <- lapply(1:replicates, function(idx) {
      set.seed(seeds[idx])
      sample.int(nrow(data), subsampSize, replace=F)
    })
    subsamp_dat <- lapply(1:replicates, function(idx) {
      list(
        idx=idx,
        dat=data[subsamp_idx[[idx]], ],
        seed=seeds[idx]
      )
    })
  }

  ## From here do the thing
  ensemble <- apply_func(subsamp_dat, function(sub_obj) {
    idx <- sub_obj$idx
    subsamp_dat <- sub_obj$dat
    seed <- sub_obj$seed
    if (!is.null(seed)) set.seed(seed)

    ## Generate filename
    filename <- paste(prefix, ifelse(weighted, "_Weighted_", "_Naive_"),
                      "N", subsampSize, "G", max(G),
                      "repl", idx, "f.RData", sep="_")
    filename <- file.path(saveDir, filename)

    ## Either this file exists or filename is empty because saveDir is NULL
    need_to_run <- !file.exists(filename) || is.null(saveDir)

    if (need_to_run) {
      partition = clustFunc(subsamp_dat, seed=seed)

      params <- density_func(partition, subsamp_dat, G=G, ...)
      for (g in seq_along(params)) {
        params[[g]]$class <- paste(idx, params[[g]]$class, sep="_")
      }

      if (!is.null(saveDir)) save(params, subsamp_dat, file=filename)
    } else {
      load(filename)
    }

    params
  })

  ## Average over all estimated densities
  ensemble <- do.call(c, ensemble)
  for (idx in 1:length(ensemble)) {
    ensemble[[idx]]$prob <- ensemble[[idx]]$prob / replicates
  }

  decomposeParams(ensemble)
}



#' Ensemble weighted density estimation for partitions
#'
#' @description Note: This functions has been deprecated, use [localizedDensityEstimation()]
#'
#' @inheritParams constructPmcParamsWeightedPartition
#' @param replicates Number of replicates over which to be ensembled
#' @param subsampSize Maximum number of observations used per cluster in each replicate
#' @param saveDir Where to save intermediate density estimates (for rerunning analyses). NULL is not saving
#' @param prefix Filename prefix for saving intermediate density estimates
#' @param verbose Whether to print out logging messages
#' @param numCores Number of cores over which to parallelize
#'
#' @examples
#' set.seed(1)
#'
#' @returns List of lists where each sublist contains the
#' proportion, mean, covariance matrix estimates
#' for each cluster.
#'
#' @export
constructPmcParamsSubAggPartition <- function(data,
                            partition,
                            replicates,
                            subsampSize,
                            linkFunc=min,
                            threshold=1e-4,
                            saveDir=NULL,
                            prefix="subAggPartition_",
                            numCores=1, 
                            verbose=F,
                            ...) {
  stop("This method does not work; use constructPmcParamsLocalizedEnsemble")
  ## Prepare for use across all cores
  label_ids <- sort(unique(partition))
  K <- length(label_ids)
  clust_idx <- lapply(label_ids, function(x) {which(partition == x)})
  clust_size <- sapply(clust_idx, length)
  clust_prob <- clust_size / sum(clust_size)

 apply_func <- if(numCores == 1) lapply else function(x, f) parallelApply(x, f, numCores)

  params_raw <- lapply(1:replicates, function(repl) {
    if (verbose) cat("Replicate", repl, "\n")
    ## Prepare subsamples from each cluster
    subsamp_idx <- lapply(clust_idx, function(v) {
      if (length(v) <= subsampSize) return(v)
      sample(v, subsampSize)
    })

    subsamp_size <- sapply(subsamp_idx, length)

    subsamp_reweights_K <- (clust_size) / (subsamp_size)
    subsamp_reweights <- lapply(1:K, function(idx) rep(subsamp_reweights_K[idx], subsamp_size[idx]))
    subsamp_reweights <- do.call(c, subsamp_reweights)
    subsamp_labels <- lapply(1:K, function(idx) rep(label_ids[idx], subsamp_size[idx]))
    subsamp_labels <- do.call(c, subsamp_labels)
    subsamp_mat <- lapply(subsamp_idx, function(v) {
      data[v, ]
    })
    subsamp_mat <- do.call(rbind, subsamp_mat)
    if (verbose) cat("\tSubsampling Complete", repl, "\n")


    ## Generate filename
    filename_w <- paste(prefix, "N", subsampSize, "repl", repl, "weights.RData", sep="_")
    filename_w <- file.path(saveDir, filename_w)

    ## Either this file exists or filename is empty because saveDir is NULL
    need_to_run <- !file.exists(filename_w) || is.null(saveDir)
    if (need_to_run) {
      ## Compute Weights for subsampled matrix
      dist_to_clust <- apply_func(label_ids, function(k) {
        clust_idx <- which(subsamp_labels == k)
        clust_mat <- subsamp_mat[clust_idx, ]

        sapply(1:nrow(subsamp_mat), function(idx) {
          clust_dist <- colSums((t(clust_mat) - subsamp_mat[idx, ])^2)
          linkFunc(clust_dist[which(clust_dist > 0)])
        })
      })
      dist_to_clust <- do.call(cbind, dist_to_clust)
      mindist <- apply(dist_to_clust, 1, min)
      weights <- exp(-1 * (dist_to_clust - mindist))
      weights <- weights/rowSums(weights)
      reweights <- apply(weights, 2, function(v) v * subsamp_reweights)

      if (!is.null(saveDir)) save(weights, reweights, file=filename_w)
    } else {
      load(filename_w)
    }
    if (verbose) cat("\tWeighting Complete\n")

    ## Now we estimate the cluster-specific densities
    if (verbose) cat("\tParam Estimation Beginning\n")
    pars <- apply_func(label_ids, function(k) {
      filename_k <- paste(prefix, "N", subsampSize, "repl", repl, "cluster", k, "density.RData", sep="_")
      filename_k <- file.path(saveDir, filename_k)
      need_to_run <- !file.exists(filename_k) || is.null(saveDir)

      idx <- which(label_ids == k)
      if (need_to_run) {
        ## Cluster-specific weights and observations
        dat <- subsamp_mat[which(subsamp_labels == k), , drop=F]
        w <- weights[, idx]
        rw <- reweights[, idx]

        ## Threshold observations with too small weights
        valid <- which(w >= threshold)
        data_valid <- subsamp_mat[valid, , drop=F]
        w <- w[valid]
        rw <- rw[valid]

        wmcl <- reweightedMclust(data_valid, weights = w, reweights=rw,
                                init_data = dat, ...)
        if (!is.null(saveDir)) save(wmcl, file=filename_k)
      } else {
        load(filename_k)
      }

      if (verbose) cat("\t\tParam Estimation Cluster", k, "Complete\n")
      ## Combine the parameters
      pars_ <- constructPmcParamsMclust(wmcl, T)
      pars_$class <- k
      pars_$prob <- pars_$prob * clust_prob[idx] / replicates
      pars_
    })

    pars
  })
  if (verbose) cat("\tParam Estimation Complete\n")

  lapply(1:K, function(k) {
    pars <- lapply(params_raw, function(x) x[[k]])

    res <- Reduce(mergeParams, pars)
    res$class <- k

    res
  })
}
