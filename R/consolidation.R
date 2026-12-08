#' @noRd 
computePairwisePmcMatrixOLD <- function(paramsList, mc=T, ...) {
  stop("")
  K <- length(paramsList)
  output <- matrix(0, K, K)
  for (i in 1:K) {
    for (j in 1:K) {
      if (i <= j) next

      params_i <- paramsList[[i]]
      params_j <- paramsList[[j]]

      params_i$prob <- 0.5 * params_i$prob / sum(params_i$prob)
      params_j$prob <- 0.5 * params_j$prob / sum(params_j$prob)

      if (mc) {
        ppmc <- computeMonteCarloPmc(list(params_i, params_j), verbose=F, ...)
      } else {
        ppmc <- computePmc(list(params_i, params_j), ...)$integral
      }
      output[i, j] <- ppmc
      output[j, i] <- ppmc
    }
  }
  return(output)
}

## Files for density component consolidation

#' Pairwise \eqn{P_{\rm{mc}}} Matrix computation
#'
#' @description TODO: FILL ME IN
#'
#' @param paramsList List containing lists with each component GMM parameters. See `generateDistbnFunc` for format of components.
#' @param mcSamples Monte Carlo Samples for Pmc calculation. Default is `1e4`.
#' @param numCores Number of cores for computations.
#' @param equalProbs Whether to ignore prior weights for each component (i.e., Pmc based solely on mean/variance).
#' @param threshold Pmc threshold for Pairwise Pmc, all values below threshold are treated as 0.
#' @param verbose Verbosity level for print statements. \code{TRUE}/\code{FALSE} print all or none. See [verbosityPrint()].
#' @param thresholdTol Tolerance for the search over pairs: the search for the pair whose \eqn{P_{\rm{mc}}} is closest to `threshold` stops once it is within this distance
#'
#' @return \eqn{K \times K} matrix with Pairwise \eqn{P_{\rm{mc}}} values for each pair of clusters
#'
#' @export
computePairwisePmcMatrix <- function(paramsList,
                                     mcSamples=1e4,
                                     numCores=1, 
                                     threshold=0, 
                                     thresholdTol=1e-3, 
                                     equalProbs=T, 
                                     verbose=T) {
  K <- length(paramsList)
  mat <- expand.grid(i=1:K, j=1:K)
  mat <- mat[which(mat[, 1] > mat[, 2]), , drop=F]
  display_digits <- 1+floor(-log10(thresholdTol))

  ## Multicore functionality
  apply_func <- lapply
  if (numCores > 1) {
    apply_func <- function(x, func) parallelApply(x, func, numCores)
  }

  ## Equalize probabilities across all components
  if (equalProbs) {
    tgt_probs <- 1/K
    for (idx in 1:length(paramsList)) {
      paramsList[[idx]]$prob <- paramsList[[idx]]$prob * tgt_probs / sum(paramsList[[idx]]$prob)
    }
  }

  ## Compute distance between components
  verbosityPrint("Beginning Distance Calculation", vValue=verbose, vLevel=1)
  elapsed_dist <- system.time({
    dist_vals <- apply_func(1:nrow(mat), function(idx) {
      v <- mat[idx, ]
      i <- as.numeric(v[1])
      j <- as.numeric(v[2])

      par_i <- paramsList[[i]]
      par_j <- paramsList[[j]]

      ## Scaled Bhattacharya coefficient;  Pmc for i, j is bounded above by sqrt(w_i * (1-w_i)) * Bhatt Coeff between  (i, j)
      logdet <- function(S) 2 * sum(log(diag(chol(as.matrix(S)))))
      cov_avg <- (par_i$var[, , 1] + par_j$var[, , 1]) / 2
      d_b <- mahalanobis(as.vector(par_i$mean), as.vector(par_j$mean), cov_avg) / 8 +
        0.5 * (logdet(cov_avg) - 0.5 * (logdet(par_i$var[, , 1]) + logdet(par_j$var[, , 1])))
      w_i <- sum(par_i$prob) / (sum(par_i$prob) + sum(par_j$prob))
      bc <- exp(-d_b)
      scaled_bc <- sqrt(w_i * (1 - w_i)) * bc

      ## Mahalanobis Distance
      total_prob <- par_i$prob + par_j$prob
      cov_pool <- par_i$prob * par_i$var + par_j$prob * par_j$var
      cov_pool <- cov_pool[, , 1] / total_prob
      mah_dist <- mahalanobis(as.vector(par_i$mean), 
                              as.vector(par_j$mean), 
                              cov_pool)
      
      ## Large BC -> Smaller distance, use negative BC
      -scaled_bc
    })
    dist_vals <- do.call(c, dist_vals)
    dist_order <- order(dist_vals)
    mat$dist <- dist_vals
    mat <- mat[dist_order, ]
  })
  verbosityPrint("Distance Calculation Complete;", elapsed_dist[3], "s", vValue=verbose, vLevel=1, indentLevel=1)


  ## Search to get bounds on points where Pmc is approx threshold
  verbosityPrint("Beginning Search:", 
                 nrow(mat), "pairs",
                 vValue=verbose, vLevel=1)
  elapsed_search <- system.time({
    lo <- 0
    hi <- nrow(mat) + 1
    cutoff <- if (threshold == 0) nrow(mat) else NA

    while (is.na(cutoff) && hi - lo > 1) {
      index <- (lo + hi) %/% 2
      vals <- mat[index, ]

      par_i <- paramsList[[as.numeric(vals[1])]]
      par_j <- paramsList[[as.numeric(vals[2])]]

      total_prob <- par_i$prob + par_j$prob
      par_i$prob <- par_i$prob / total_prob
      par_j$prob <- par_j$prob / total_prob

      pmc <- computeMonteCarloPmc(list(par_i, par_j), mcSamples)
      delta <- threshold - pmc
      verbosityPrint("Index:",
                    stringr::str_pad(index, ceiling(log10(nrow(mat))), "left"),
                    "| Pmc (delta):", round(pmc, display_digits),
                    "(", round(delta, display_digits), ")",
                 vValue=verbose, vLevel=2)

      if (abs(delta) <= thresholdTol) {
        cutoff <- index
      } else if (delta > 0) {
        hi <- index
      } else {
        lo <- index
      }
    }
    if (is.na(cutoff)) cutoff <- lo
  })
  prev_index <- cutoff
  verbosityPrint("Search Complete;", elapsed_search[3], "s", vValue=verbose, vLevel=1, indentLevel=1)
  verbosityPrint("Search Index:", prev_index, "/", nrow(mat), vValue=verbose, vLevel=2)

  ## Sample for necessary components
  merge_pairs <- mat[seq_len(prev_index), , drop=F]
  used <- sort(unique(c(merge_pairs$i, merge_pairs$j)))
  mc_draws <- vector("list", K)
  verbosityPrint("Beginning Sampling:", mcSamples, "samples x", length(used), "components", vValue=verbose, vLevel=1)
  elapsed_sample <- system.time({
    mc_draws[used] <- apply_func(paramsList[used], function(pars)
      mvtnorm::rmvnorm(mcSamples, mean=pars$mean, sigma=as.matrix(pars$var[, , 1])))
  })
  verbosityPrint("Sampling Complete:", elapsed_sample[3], "s", vValue=verbose, vLevel=1, indentLevel=1)

  ## Fill in the Pmc matric
  verbosityPrint("Pmc Evaluation Beginning", vValue=verbose, vLevel=1)
  pmcMat <- matrix(0, nrow=K, ncol=K)
  elapsed_eval <- system.time({
    tmp <- apply_func(seq_len(prev_index), function(index) {
      vals <- mat[index, ]
      i <- as.numeric(vals[1])
      j <- as.numeric(vals[2])
      par_i <- paramsList[[i]]
      par_j <- paramsList[[j]]

      group_split <- rmultinom(1, mcSamples, 
                               c(par_i$prob, par_j$prob))

      samp_i <- mc_draws[[i]]
      samp_i <- samp_i[sample(1:mcSamples, group_split[1], T), ]
      samp_j <- mc_draws[[j]]
      samp_j <- samp_j[sample(1:mcSamples, group_split[2], T), ]
      samp <- rbind(samp_i, samp_j)
      post_mat <- computePosteriorProbMatrix(list(par_i, par_j), samp)

      pmc <- sum(post_mat * (1 - post_mat)) / nrow(samp)

      list(i=i, j=j, pmc=pmc)
    })

    for (idx in seq_along(tmp)) {
      pmcMat[tmp[[idx]]$i, tmp[[idx]]$j] <- tmp[[idx]]$pmc
      pmcMat[tmp[[idx]]$j, tmp[[idx]]$i] <- tmp[[idx]]$pmc
    }
  })
  verbosityPrint("Pmc Evaluation Complete:", elapsed_eval[3], "s", vValue=verbose, vLevel=1, indentLevel=1)
  elapsed_total <- elapsed_sample[3] + elapsed_eval[3] + elapsed_dist[3] + elapsed_search[3]
  verbosityPrint("Mission Complete:", elapsed_total, "s", vValue=verbose, vLevel=1)

  list(
    mat=pmcMat,
    elapsed_sample=elapsed_sample[3],
    elapsed_eval=elapsed_eval[3],
    elapsed_search=elapsed_search[3],
    elapsed_mahal=elapsed_dist[3],
    elapsed=elapsed_total
  )
}


#' Consolidate redundant components
#'
#' @description
#' Merge components whose pairwise \eqn{P_{\rm mc}} exceeds `threshold` into single Gaussian components.
#'
#' @details
#' Merging is transitive. If elements \eqn{(i, j)} and \eqn{(j, k)} of `pmcMatrix` both exceed `threshold`, components
#' \eqn{i, j, k} are merged into one, even if \eqn{(i, k)} does not exceed it. The groups are the connected
#' components of the graph with an edge wherever `pmcMatrix > threshold`.
#'
#' Each group is replaced by one Gaussian with
#' \itemize{
#'   \item `prob`: the sum of the group's weights
#'   \item `mean`: the weight-averaged mean
#'   \item `var`: the weight-averaged covariance
#'   \item `class`: the group's class labels joined with `"|"`
#' }
#' Components must be single Gaussians.
#'
#' @param paramsList List containing lists with each component GMM parameters. Each component must be a single Gaussian. See `generateDistbnFunc` for format of components.
#' @param pmcMatrix \eqn{K \times K} pairwise \eqn{P_{\rm mc}} matrix, e.g. the `mat` element from [computePairwisePmcMatrix()].
#' @param threshold \eqn{P_{\rm mc}} threshold for component consolidation. Any pairs of components with \eqn{P_{\rm mc}} > threshold will be combined. Default is 0.45.
#'
#' @return List of component parameters in the same format as `paramsList`. Merged components come first, followed by the unmerged components in their original order.
#'
#' @export
consolidateParams <- function(paramsList, pmcMatrix, threshold=0.45) {
  merge_components <- list()
  for (i in 1:nrow(pmcMatrix)) {
    for (j in i:nrow(pmcMatrix)) {
      if (i == j) next
      if (pmcMatrix[i, j] > threshold) {
        merge_components[[length(merge_components) + 1]] <- c(i, j)
      }
    }
  }

  merge_clusters <- list()
  for (posn in merge_components) {
    i <- posn[1]
    j <- posn[2]

    if (length(merge_clusters) > 0) {
      valid_clust <- sapply(merge_clusters, function(mc) {
        i %in% mc || j %in% mc
      })
      valid_idx <- which(valid_clust)
    } else {
      valid_idx <- numeric()
    }


    if (length(valid_idx) == 0) {
      merge_clusters[[length(merge_clusters) + 1]] <- posn
    } else if (length(valid_idx) == 1) {
      merge_clusters[[valid_idx]] <- c(merge_clusters[[which(valid_clust)]], posn)
      merge_clusters[[valid_idx]] <- unique(merge_clusters[[valid_idx]])
    } else {
      base_idx <- valid_idx[1]
      merge_clusters[[base_idx]] <- do.call(c, merge_clusters[valid_idx])
      for (idx in length(valid_idx):2) merge_clusters[[valid_idx[idx]]] <- NULL

      merge_clusters[[base_idx]] <- c(merge_clusters[[base_idx]], posn)
      merge_clusters[[base_idx]] <- unique(merge_clusters[[base_idx]])
    }
  }

  ## Grab parameters to be consolidated
  group_params <- lapply(merge_clusters, function(v) {
    paramsList[v]
  })

  for (idx in 1:length(paramsList)) {
    to_be_merged <- any(sapply(merge_clusters, function(x) idx %in% x))
    if (!to_be_merged) {
      group_params[[length(group_params) + 1]] <- list(paramsList[[idx]])
    }
  }

  ## Consolidate parameters
  consolidated_params <- lapply(group_params, function(v) {
    if (length(v) == 1) return(v[[1]])

    probs <- sapply(v, function(vv) vv$prob)
    means <- lapply(v, function(vv) vv$mean)
    vars <- lapply(v, function(vv) vv$var)

    ## Combine means
    mu <- lapply(1:length(probs), function(idx) {
      probs[idx] * means[[idx]] / sum(probs)
    })
    mu <- Reduce(`+`, mu)
    mu <- rowSums(mu)
    mu <- matrix(mu, ncol=1)

    ## Combine variances
    sigma <- lapply(1:length(probs), function(idx) {
      probs[idx] * vars[[idx]] / sum(probs)
    })
    sigma <- Reduce('+', sigma)

    list(
      prob=sum(probs),
      mean=mu,
      var=sigma,
      class=paste(sapply(v, function(vv) vv$class), collapse="|")
    )
  })
}