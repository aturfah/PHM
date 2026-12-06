#' PHM Algorithm (supporting alternate merging strategies)
#' 
#' @description Implements the PHM algorithm which constructs a clustering hierarchy by successively merging clusters with the largest \eqn{\Delta P_{\rm mc}} values.
#' 
#' In addition to using raw \eqn{\Delta P_{\rm mc}} values, this supports merging two subtrees \eqn{S_1, S_2} based on the following quantities.
#' \itemize{
#'  \item "average": Takes the average \eqn{\Delta P_{\rm mc}} value across the original clusters; i.e., \eqn{\Delta P_{\rm mc}/|S_1|\times|S_2|}
#'  \item "alpha": Scales \eqn{\Delta P_{\rm mc}} based on the size of the subtrees; i.e., \eqn{\Delta P_{\rm mc} / \alpha_{S_1}\alpha_{S_2}}
#' }
#' 
#' @param paramsList A list generated from [constructPmcParamsMclust()], [constructPmcParamsPartition()], [constructPmcParamsPartition()] providing the initial cluster parameter estimates. Used to compute \eqn{\Delta P_{\rm mc}}
#' @param deltaPmc A precomputed \eqn{\Delta P_{\rm mc}} matrix. Will 
#' @param scaling How to scale \eqn{\Delta P_{\rm mc}} values for the merging process. `alpha` is the default
#' @param monteCarlo Whether to use monte carlo integration to compute \eqn{\Delta P_{\rm mc}}
#' @param numCores Number of cores used for \eqn{\Delta P_{\rm mc}} computation
#' @param verbose Verbosity level for print statements. \code{TRUE}/\code{FALSE} print all or none. See [verbosityPrint()].
#' @param ... Additional parameters passed to [computeMonteCarloDeltaPmcMatrix()] or [computeDeltaPmcMatrix()]
#' 
#' @examples 
#' set.seed(1)
#' 
#' @return
#' A list with the following elements
#' \itemize{
#'  \item \code{deltaPmc}: The \eqn{\Delta P_{\rm mc}} matrix for the original parameters
#'  \item \code{paramsList}: The \code{paramsList} object used for the merging (if provided)
#'  \item \code{mergeComps}: List of components merged at successive PHM steps
#'  \item \code{mergeValues}: The (potentially scaled) \eqn{\Delta P_{\rm mc}} value for each merge
#'  \item \code{mergeDeltaPmc}: The \eqn{\Delta P_{\rm mc}} value for each merge
#'  \item \code{mergeCriterion}: Which \code{scaling} was used for this PHM run
#' }
#' 
#' @export
PHMv2 <- function(paramsList=NULL,
                  deltaPmc=NULL,
                  scaling=c("alpha", "unscaled", "average"),
                  monteCarlo=T,
                  numCores=1,
                  verbose=F,
                  ...) {

  scaling <- match.arg(scaling)

  if (is.null(paramsList) && is.null(deltaPmc)) stop("One of paramsList or deltaPmc must be specified")
  if (scaling == "alpha" && is.null(paramsList)) stop("alpha scaling requires paramsList to be specified")

  ## Verify paramsList has prob, mean, and var
  if (!is.null(paramsList)) {
    tmp <- lapply(paramsList, function(x) x$prob)
    if (any(sapply(tmp, is.null))) stop("Missing $prob in at least one element of paramsList")
    tmp <- lapply(paramsList, function(x) x$mean)
    if (any(sapply(tmp, is.null))) stop("Missing $mean in at least one element of paramsList")
    tmp <- lapply(paramsList, function(x) x$var)
    if (any(sapply(tmp, is.null))) stop("Missing $var in at least one element of paramsList")    
  }

  ## Compute deltaPmc if not provided
  if (is.null(deltaPmc)) {
    if (monteCarlo) {
      deltaPmc <- computeMonteCarloDeltaPmcMatrix(
        paramsList,
        numCores=numCores,
        ...,
        verbose=verbose
      )
    } else {
      deltaPmc <- computeDeltaPmcMatrix(paramsList, ...)
    }
  } else {
    ## If provided do some validation
    if (ncol(deltaPmc) != nrow(deltaPmc)) stop("deltaPmc must be a square matrix")

    if (!is.null(paramsList)) {
      if (length(paramsList) != ncol(deltaPmc)) stop("paramsList mismatch with deltaPmc")
    }
  }

  ## Set up merging procedure
  K <- ncol(deltaPmc)
  component_tracker <- lapply(1:K, function(x) x)
  merge_components <- list(NA)
  merge_deltaPmc <- numeric(K)
  merge_value <- numeric(K)
  alpha_vec <- NULL
  if (scaling == "alpha") alpha_vec <- sapply(paramsList, function(x) sum(x$prob))

  orig_deltaPmc <- deltaPmc

  ## Results
  verbosityPrint("Running Merging Procedure with", scaling, "deltaPmc criterion", vValue=verbose, vLevel=1)
  while (K > 1) {
    ## Matrix for merging rule
    value_matrix <- 2 * deltaPmc
    if (scaling != "unscaled") {
        if (scaling == "average") {
            ## Get the Average Component Pmc
            comp_size <- sapply(component_tracker, length)
            sz <- outer(comp_size, comp_size)
            value_matrix <- value_matrix / sz
        } else if (scaling == "alpha") {
            ## Scale by alpha_i * alpha_j
            alph <- outer(alpha_vec, alpha_vec)
            value_matrix <- value_matrix / alph
        } else {
            stop("Unsopported scaling provided")
        }
    }

    ## Ensure i < j and no self-merges
    value_matrix[lower.tri(value_matrix)] <- -Inf
    diag(value_matrix) <- -Inf

    ## Get index of maximal element
    max_val <- max(value_matrix)
    max_ind <- which(value_matrix == max_val, arr.ind=T)
    i <- max_ind[1, 1]
    j <- max_ind[1, 2]
    max_pmc <- 2 * deltaPmc[i, j]
    verbosityPrint(
      paste0("Merge Step ", ncol(orig_deltaPmc) - K + 1, ":"),
      "Merging Clusters", paste("(", i, ", ", j, ")", sep=""), 
      "with criterion", max_val,
      vValue=verbose, vLevel=2)


    ## Update Pmc Matrix
    row_i <- deltaPmc[i, ]
    row_j <- deltaPmc[j, ]

    new_row <- row_i + row_j
    new_row[i] <- 0
    new_row <- new_row[-j]

    deltaPmc <- deltaPmc[, -j, drop=F]
    deltaPmc <- deltaPmc[-j, , drop=F]
    deltaPmc[i, ] <- new_row
    deltaPmc[, i] <- new_row

    ## Track which components are part of which component
    component_tracker[[i]] <- c(
      component_tracker[[i]],
      component_tracker[[j]]
    )
    component_tracker[[j]] <- NULL  

    ## Update component probability matrix
    alpha_vec[i] <- alpha_vec[i] + alpha_vec[j]
    alpha_vec <- alpha_vec[-j]

    ## Construct output
    merge_components[[K]] <- c(i=i, j=j)
    merge_deltaPmc[K] <- max_pmc
    merge_value[K] <- max_val

    K <- K-1
  }

  verbosityPrint("Complete!", vValue=verbose, vLevel=1)
  list(
    deltaPmc=orig_deltaPmc,
    paramsList=paramsList,
    mergeComps=merge_components,
    mergeValues=merge_value,
    mergeDeltaPmc=merge_deltaPmc,
    mergeCriterion=scaling
  )
}


#' Convert an original PHM object to the new PHM format
#' 
#' @param phm Output from [PHM()] function
#' 
#' @return PHM output in the form of the [PHMv2()] function.
#' @export 
convertToPHMv2 <- function(phm) {
  ## Convert an original PHM to the new format
  res <- list()

  res$deltaPmc <- phm[[length(phm)]]$pmc_matrix
  res$paramsList <- phm[[length(phm)]]$params
  res$mergeComps <- lapply(phm, function(x) x$merge_components)
  res$mergeComps[[1]] <- NA
  res$mergeValues <- sapply(phm, function(x) x$pmc_change)[1:(length(phm)-1)]
  res$mergeValues <- c(NA, res$mergeValues)
  res$mergeDeltaPmc <- res$mergeValues
  res$mergeCriterion <- "unscaled"
  res
}

#############################
#### Recover X Functions ####
#############################

#' Recover outputs for a given cut of the PHM tree
#' @name recover...v2
#' 
#' @param phm Output from the [PHMv2()] function.
#' @param k Number of clusters at which to recover the group structure
#' @param posterior Original posterior matrix from which to combine clusters
#' @param paramsToKeep Fields from \code{phm$paramsList} to preserve
#' 
#' @export
recoverGroupsv2 <- function(phm, k) {
  K <- ncol(phm$deltaPmc)
  ct <- lapply(1:K, function(x) x)

  if (K == k) return(ct)

  for (idx in K:(k+1)) {
    res <- phm$mergeComp[[idx]]
    i <- res[1]
    j <- res[2]
    ct[[i]] <- c(
      ct[[i]],
      ct[[j]]
    )
    ct[[j]] <- NULL
  }

  ct
}

#' Recover posterior at given value of \eqn{K}
#' 
#' @rdname recover...v2
#' 
#' @export 
recoverPosteriorv2 <- function (phm, k, posterior) {
  grps <- recoverGroupsv2(phm, k)

  post <- lapply(grps, function (idx) {
    rowSums(posterior[, idx, drop=F])
  })

  do.call(cbind, post)
}

#' Recover deltaPmc matrix at given value of \eqn{K}
#' 
#' @rdname recover...v2
#' 
#' @export 
recoverDeltaPmcv2 <- function(phm, k) {
  grps <- recoverGroupsv2(phm, k)
  deltaPmc <- phm$deltaPmc

  tmp_mat <- lapply(grps, function(idx) {
    tmp <- rowSums(deltaPmc[, idx, drop=F])
    tmp[idx] <- 0
    tmp
  })
  tmp_mat <- do.call(cbind, tmp_mat)

  output <- lapply(grps, function(idx) {
    colSums(tmp_mat[idx, , drop=F])
  })

  do.call(rbind, output)
}

#' Recover deltaPmc matrix at given value of \eqn{K}
#' @rdname recover...v2
#' 
#' @export 
recoverParamsv2 <- function(phm, k, paramsToKeep=c("prob", "mean", "var", "class")) {
  grps <- recoverGroupsv2(phm, k)
  params <- phm$paramsList

  ## Clear out parameters we won't need
  params <- lapply(params, function(l) {
    for (par_name in names(l)) {
      if (!(par_name %in% paramsToKeep)) {
        l[[par_name]] <- NULL
      }
    }
    l
  })

  new_params <- lapply(grps, function(grp) {
    Reduce(mergeParams,
           lapply(grp, function(idx) params[[idx]]))
  })

  ## Once again clear out
  lapply(new_params, function(l) {
    for (par_name in names(l)) {
      if (!(par_name %in% paramsToKeep)) {
        l[[par_name]] <- NULL
      }
    }
    l
  })
}



#####################################
#### Visualize New PHM Functions ####
#####################################

constructVisData <- function(phmObj,
                             K=NULL,
                             scaleHeights="unscaled",
                             groupProbs=NULL,
                             threshold=0) {
  # alpha_vec <- unlist(do.call(c, recoverParamsv2(phmObj, K, "prob")))
  alpha_vec <- sapply(recoverParamsv2(phmObj, K, "prob"), function(x) sum(x$prob))
  if (phmObj$mergeCriterion == "alpha" && scaleHeights == "pmcdist") {
    stop("PHM with the alpha criterion only supports `log10` and `unscaled`")
  }
  if (phmObj$mergeCriterion != "alpha" && scaleHeights == "d*") {
    stop("d scaling only makes sense with alpha criterion")
  }

  ## Whether or not we track groupProbs
  gprobs_unspec <- FALSE
  if (is.null(groupProbs)) {
    gprobs_unspec <- TRUE
    groupProbs <- rep(1, K)
  }

  ## Terminate merging procedure once we get to threshold
  suppressWarnings({
    ## Code expects the Inf here
    stop_idx <- min(which(phmObj$mergeValues > threshold))
  })
  premature_stop <- stop_idx > 2 
  no_valid_merges <- K <= (stop_idx-1)

  ## For the original PHM scale the heights based 
  ## Alternate scalings shouldn't need this to occur
  if (no_valid_merges == F) {
    height <- phmObj$mergeValues[K:stop_idx]
    if (phmObj$mergeCriterion == "unscaled") {
      clust_sizes <- rep(list(1), K)
      sizes <- numeric(K)

      for (idx in K:stop_idx) {
        mc <- phmObj$mergeComps[[idx]]
        mc1 <- mc[1]
        mc2 <- mc[2]

        clust_sizes[[mc1]] <- clust_sizes[[mc1]] + clust_sizes[[mc2]]
        clust_sizes[[mc2]] <- NULL
        sizes[idx] <- clust_sizes[[mc1]]
      }
      sizes <- sizes[which(sizes != 0)]
      sizes <- rev(sizes)
      height <- height / choose(sizes, 2)
    }
  } else {
    height <- rep(1, K)
  }

  if (scaleHeights == "unscaled") {
    height <- 1 / height
  } else if (scaleHeights == "log10" && phmObj$mergeCriterion != "alpha") {
    height <- -log10(height)
  } else if (scaleHeights %in% c("pmcdist")) {
    inv_log10 <- pmcScaleFunction()
    height <- inv_log10(log10(height))
    height <- height^2
  } else if (scaleHeights == "log10") {
    ## For alpha PHM scaling we need to standardize because can be > 1
    ## Could not allow this to happen
    height <- height / max(height)
    height <- -log10(height)
  } else if (scaleHeights == "d*") {
    ## As described in the paper
    height <- log1p(1/height)
  }
  height <- height + (1:length(height)) * 1e-6 ## Slight height offset

  ## Track components merging
  orig_alpha <- alpha_vec
  output <- data.frame()
  groupProbs_new <- groupProbs
  merge_tree <- as.list(1:K)
  min_hgt = min(0, min(height))
  height_tracker <- rep(list(list(base=min_hgt, height=min_hgt)), K)
  component_id_map <- 1:K
  base_height <- min_hgt
  ## There are no merges
  if (no_valid_merges) {
    output <- do.call(rbind, lapply(component_id_map, function(id) {
      c(ID=id,
        y=0,
        yend=1 + id*1e-6,
        gprob=groupProbs_new[id])
    }))
    output <- data.frame(output)
    output$linetype <- "dashed"
  } else {
      ## Which components are merged
      merge_components <- phmObj$mergeComps[K:stop_idx]

      for (idx in 1:(K-stop_idx+1)) {
        mcs <- unname(merge_components[[idx]])
        hgt <- height[idx]
        ## Verify that height doesn't decrease
        for (posn in mcs) {
          hgt <- max(hgt, height_tracker[[posn]]$base + 1e-6)
        }

        ## Set new minimum height
        for (posn in 1:length(height_tracker)) height_tracker[[posn]]$height <- hgt

        ## Get the new rows
        new_rows <- rbind(
          c(
            ID=component_id_map[mcs[1]],
            y=height_tracker[[mcs[1]]]$base,
            yend=height_tracker[[mcs[1]]]$height,
            gprob=groupProbs_new[mcs[[1]]]
          ),
          c(
            ID=component_id_map[mcs[2]],
            y=height_tracker[[mcs[2]]]$base,
            yend=height_tracker[[mcs[2]]]$height,
            gprob=groupProbs_new[mcs[[2]]]
          )
        )

        if (nrow(output) == 0) {
          output <- data.frame(new_rows)
        } else {
          output <- rbind(output, new_rows)
        }

        ## Update groupProbs post-merge
        if (gprobs_unspec) {
          groupProbs_new <- groupProbs_new[-1] ## These are all 1 so just remove first element
        } else {
          probs1 <- alpha_vec[mcs[[1]]]
          probs2 <- alpha_vec[mcs[[2]]]

          ## Update alpha and groupProbs
          groupProbs_new[mcs[1]] <- (
            groupProbs_new[mcs[1]] * probs1 + groupProbs_new[mcs[2]] * probs2
          ) / (probs1 + probs2)
          groupProbs_new <- groupProbs_new[-mcs[2]]

          alpha_vec[mcs[[1]]] <- alpha_vec[mcs[[1]]] + alpha_vec[mcs[[2]]]
          alpha_vec <- alpha_vec[-mcs[[2]]]
        }

        ## Make note of the combined merge nodes so we have the merges stored somewhere
        merge_tree[[mcs[1]]] <- list(
          left=merge_tree[[mcs[1]]],
          right=merge_tree[[mcs[2]]],
          order=idx
        )
        merge_tree[[mcs[2]]] <- NULL

        ## Remove the component and re-map
        base_height <-  hgt
        height_tracker[[mcs[2]]] <- NULL
        height_tracker[[mcs[1]]]$base <- base_height

        component_id_map <- component_id_map[-mcs[2]]
      }
      output$linetype <- "solid"
  }

  order_x <- function(merge_res) {
    if (typeof(merge_res) == "list") {
      if (length(merge_res) == 1) {
        return(order_x(merge_res[[1]]))
      } else {
        return(c(order_x(merge_res[[1]]), order_x(merge_res[[2]])))
      }
    } else {
      return(merge_res)
    }
  }

  if (premature_stop) {
    ## Potentially many binary trees
    x_posn_list <- lapply(merge_tree, order_x)
    x_posns <- do.call(c, x_posn_list)

    max_height <- max(output$yend)
    unmerged_ids <- do.call(c, lapply(merge_tree, function(x) {
      if (typeof(x) == "list") return(NULL)
      return(x)
    }))
    unmerged_ids <- setdiff(unmerged_ids, output$ID)
    unmerged_rows <- do.call(rbind, lapply(unmerged_ids, function(id) {
        c(ID=id,
          y=0,
          yend=max_height + id*(1e-6*max_height),
          gprob=groupProbs[id])
      }))
    unmerged_rows <- data.frame(unmerged_rows)
    if (nrow(unmerged_rows) > 0) {
      unmerged_rows$linetype <- "dashed"
    }

    output <- rbind(output, unmerged_rows)

  } else {
    ## We have a single binary tree
    x_posns <- order_x(merge_tree)
  }

  map_xposns <- function(vec) {
    sapply(vec, function(x) which(x_posns == x))
  }
  output <- dplyr::mutate(output, 
                          x=ifelse(y==min_hgt, map_xposns(ID), NA))

  while(any(is.na(output))) {
    output <- output %>%
      dplyr::left_join(output, by=c("y"="yend")) %>%
      dplyr::rename(x=x.x,
                    ID=ID.x,
                    linetype=linetype.x,
                    # pmc=pmc.x,
                    # pmc_pct=pmc_pct.x,
                    # pmc_change=pmc_change.x,
                    gprob=gprob.x) %>%
      dplyr::group_by(ID, y, yend, x, gprob, linetype,
                      #pmc, pmc_change, pmc_pct
                      ) %>%
      dplyr::summarize(x=ifelse(all(is.na(x)), mean(x.y), mean(x)),
                       xend=x, .groups="keep") %>%
      dplyr::ungroup() %>%
      dplyr::arrange(-yend) %>%
      dplyr::select(-dplyr::ends_with(".y"))
  }

  ## Add horizontal components
  horiz_comps <- output %>%
    dplyr::group_by(yend, #pmc, pmc_change, pmc_pct
                    ) %>%
    dplyr::summarize(
      xend=max(x),
      x=min(x),
      gprob=mean(gprob),
      .groups="keep"
    ) %>%
    dplyr::mutate(y=yend,
      linetype="solid")
  output <- dplyr::bind_rows(
    output,
    horiz_comps
  )

  ## "Verticl components" added in have proper xend defined
  output <- dplyr::mutate(output, 
                          xend=ifelse(is.na(xend), x, xend))


  ## Labels for display
  labels <- output %>%
    dplyr::filter(is.na(ID)) %>%
    dplyr::mutate(xposn=(x+xend)/2,
           lab=ifelse(
             abs(height) < 1e-3,
             formatC(height, format = "e", digits = 2),
             round(height, 4)
           ))

  list(
    df=output,
    alpha=orig_alpha,
    labels=labels,
    height=height,
    xlab=x_posns,
    display_names=sapply(phmObj$paramsList, function(x) x$class)
  )
}

#' Plot \code{PHMv2} Dendrogram
#' 
#' @param phmObj Output from [PHMv2()]
#' @param initK Number of clusters from which to initialize the visualization
#' @param threshold Value at which to stop merging subtrees, taken from `phmObj$mergeValues`
#' @param scaleHeights How the merge criterion values should be translated into dendrogram heights. d* is default for alpha-scaled Pmc.
#' @param displayValue Whether to label each merge with its merge value
#' @param displayValueSize Text size of those labels (default 2)
#' @inheritParams plotPHMDendrogram
#' 
#' @export 
plotPHMv2Dendrogram <- function(phmObj,
                             initK=NULL,
                             scaleHeights=c("d*", "log10", "unscaled", "pmcdist"),
                             threshold=0,
                             colors=NULL,
                             displayAxis=c("box", "label", "index", "none"),
                             displayAxisSize=NULL,
                             displayValue=F,
                             displayValueSize=NULL,
                             colorAxis=NULL,
                             groupProbs=NULL,
                             groupColorMax="black",
                             groupColorMin="lightgray") {

  displayAxis <- match.arg(displayAxis)
  scaleHeights <- match.arg(scaleHeights)
  K <- ncol(phmObj$deltaPmc)
  if (!is.null(initK)) {
    if (initK > K) stop("initK cannot be greater than K")
    K <- initK
  }

  phm_dendro_data <- constructVisData(phmObj,
                                      K=K,
                                      scaleHeights=scaleHeights,
                                      groupProbs=groupProbs,
                                      threshold = threshold)


  ## Visualization params
  if (is.null(colorAxis)) {
    colorAxis <- displayAxis == "box" || !is.null(colors)
  }

  ## Default is the paired pallette; only if K < 12
  if (colorAxis && is.null(colors)) {
    if (K > 12) {
      warning("More clusters than in default pallette. Suppressing coloring.")
      colors <- rep("#000000", K)
    } else {
      colors <- RColorBrewer::brewer.pal(K, "Paired")
    }
  } else if (colorAxis && K > length(colors)) {
    warning("Not enough colors provided. Suppressing coloring.")
    colors <- rep("#000000", K)
  } else if (!colorAxis) {
    colors <- rep("#000000", K)
  }

  ## Set axis theme
  if (is.null(displayAxisSize)) {
    if (displayAxis == "box") {
      displayAxisSize <- 8
    } else {
      displayAxisSize <- 10
    }
  }
  displayAxisFmt <- ggtext::element_markdown(
    color=unname(colors[phm_dendro_data$xlab]),
    size=displayAxisSize)
  displayAxisLabels <- if (displayAxis == "box") {
    rep("\U25A0", K)
  } else if (displayAxis == "label") {
    phm_dendro_data$display_names[phm_dendro_data$xlab]
  } else if (displayAxis == "index") {
    phm_dendro_data$xlab
  } else {
    NULL
  }

  ## Merge Value display
  if (is.null(displayValueSize)) {
    displayValueSize <- 2
  }

  scale_func <- ggplot2::scale_y_continuous

  plt <- ggplot2::ggplot(phm_dendro_data$df,
                         ggplot2::aes(x=x, y=y, xend=xend, yend=yend)) +
    ggplot2::geom_segment(ggplot2::aes(color=gprob),
                          data=dplyr::filter(phm_dendro_data$df, linetype=="dashed"),
                          linetype="dashed") +
    ggplot2::geom_segment(ggplot2::aes(color=gprob),
                          data=dplyr::filter(phm_dendro_data$df, linetype=="solid"),
                          linetype="solid") +
    # ggplot2::geom_segment(ggplot2::aes(color=gprob)) +
    # xlab("Mixture Component ID") +
    ggplot2::xlab("") +
    ggplot2::ylab("") +
    ggplot2::scale_x_continuous(breaks=1:K,
                                limits=c(1, K),
                                labels=displayAxisLabels) +
    ggplot2::scale_color_gradient(low=groupColorMin, high=groupColorMax) +
    scale_func(expand=ggplot2::expansion(mult=c(0, 0.05))) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x=displayAxisFmt,
                   axis.text.y=ggplot2::element_blank(),
                   axis.ticks.y = ggplot2::element_blank(),
                   panel.grid=ggplot2::element_blank(),
                   panel.spacing=ggplot2::unit(0, "lines"),
                   panel.border=ggplot2::element_blank(),
                   legend.position="none"
    )

  if (displayValue) {
    plt <- plt + ggplot2::geom_label(data=phm_dendro_data$labels,
                            ggplot2::aes(x=xposn, y=y, label=lab, alpha=NULL),
                            # label.size=mergeLabelsBorderSize,
                            # label.padding = ggplot2::unit(mergeLabelsPadding, "lines"),
                            # label.r = ggplot2::unit(mergeLabelsR, "lines"),
                            size=displayValueSize
                            )
  }

  plt
}

#' Plot PHM Matrix (for v2)
#' 
#' @param phmObj Output from [PHMv2()]
#' @param initK Number of clusters from which to initialize the visualization
#' @param fillScale How the merge criterion values should be translated into heatmap colors. d* is default for alpha-scaled Pmc.
#' @param subsetClusters Which clusters to show on the heatmap. Allows to examine substructures of the tree.
#' @param scaleAxis Whether to draw each cluster's row and column with a width proportional to its weight, instead of equal widths
#' @inheritParams plotPHMMatrix
#' 
#' @export 
plotPHMv2Heatmap <- function(phmObj,
                          initK=NULL,
                          colors=NULL,
                          displayAxis=c("box", "label", "index", "none"),
                          displayAxisSize=NULL,
                          colorAxis=NULL,
                          gridColor="black",
                          fillLimits=NULL,
                          fillScale=c("d*", "log10", "pmcdist"),
                          legendPosition="none",
                          subsetClusters=NULL,
                          scaleAxis=F) {
  displayAxis <- match.arg(displayAxis)
  fillScale <- match.arg(fillScale)

  K <- ncol(phmObj$deltaPmc)
  if (!is.null(initK)) {
    if (initK > K) stop("initK cannot be greater than K")
    K <- initK
  }
  if (is.null(subsetClusters)) {
    subsetClusters <- 1:K
  }

  if (is.null(colorAxis)) {
    colorAxis <- displayAxis == "box" || !is.null(colors)
  }

  ## Default is the paired pallette; only if K < 12
  if (colorAxis && is.null(colors)) {
    if (K > 12) {
      warning("More clusters than in default pallette. Suppressing coloring.")
      colors <- rep("#000000", K)
    } else {
      colors <- RColorBrewer::brewer.pal(K, "Paired")
    }
  } else if (colorAxis && K > length(colors)) {
    warning("Not enough colors provided. Suppressing coloring.")
    colors <- rep("#000000", K)
  } else if (!colorAxis) {
    colors <- rep("#000000", K)
  }

  ## Set axis theme
  if (is.null(displayAxisSize)) {
    if (displayAxis == "box") {
      displayAxisSize <- 8
    } else {
      displayAxisSize <- 10
    }
  }
  ## Limit us to what we're looking at
  phm_dendro_data <- constructVisData(phmObj, K=K)
  phm_dendro_data$xlab <- intersect(phm_dendro_data$xlab, subsetClusters)
  phm_dendro_data$display_names <- phm_dendro_data$display_names[phm_dendro_data$xlab]
  phm_dendro_data$alpha <- phm_dendro_data$alpha[phm_dendro_data$xlab]

  displayAxisFmt <- ggtext::element_markdown(
    color=unname(colors[phm_dendro_data$xlab]),
    size=displayAxisSize)
  displayAxisLabels <- if (displayAxis == "box") {
    rep("\U25A0", K)
  } else if (displayAxis == "label") {
    phm_dendro_data$display_names
  } else if (displayAxis == "index") {
    phm_dendro_data$xlab
  } else {
    NULL
  }

  ## Construct the merging matrix
  merge_vals <- phmObj$mergeValues
  if (phmObj$mergeCriterion == "alpha" && fillScale != "d*") merge_vals <- merge_vals / max(merge_vals)

  label_map <- as.list(1:K)
  merge_matrix <- matrix(NA, nrow=K, ncol=K)
  for (x in K:2) {
    mc <- phmObj$mergeComps[[x]]
    grid <- expand.grid(label_map[[mc[1]]],
                        label_map[[mc[2]]])

    merge_matrix[grid[, 1], grid[, 2]] <- merge_vals[x]
    merge_matrix[grid[, 2], grid[, 1]] <- merge_vals[x]

    label_map[[mc[1]]] <- c(label_map[[mc[1]]], label_map[[mc[2]]])
    label_map[[mc[2]]] <- NULL
  }
  colnames(merge_matrix) <- paste0("V", 1:K)

  fillScaleFunc <- log10
  if (fillScale == "pmcdist") {
    inv_log10 <- pmcScaleFunction()
    fillScaleFunc <- function(x) -inv_log10(log10(x))
  } else if (fillScale == "d*") {
    ## We multiply by negative 1 here because large value => small distance
    fillScaleFunc <- function(x) -1 * log1p(1/x)
  }

  matrix_long <- merge_matrix %>%
    dplyr::as_tibble(.name_repair = "unique") %>%
    tibble::rowid_to_column(var = "Xraw") %>%
    tidyr::gather(key = "Y", value = "Z", -1) %>%
    dplyr::mutate(Yraw = as.numeric(gsub("V", "", Y)),
                  Z.old=Z,
                  Z=fillScaleFunc(Z))

  if (!scaleAxis) {
    matrix_long <- matrix_long %>%
      dplyr::mutate(Z=Z,
                    Z.mod = Z,
                    Z.mod = ifelse(Xraw == Yraw, "--", Z.mod)) %>%
      dplyr::filter(Yraw %in% subsetClusters &
                    Xraw %in% subsetClusters) %>%
      dplyr::mutate(X=factor(Xraw, levels=phm_dendro_data$xlab, ordered=T),
                    Y=factor(Yraw, levels=phm_dendro_data$xlab, ordered=T))

    plt_base <- matrix_long %>%
      ggplot2::ggplot(ggplot2::aes(X, Y, fill = Z)) +
      ggplot2::geom_tile(color = gridColor) +
      ggplot2::scale_x_discrete(labels=displayAxisLabels) +
      ggplot2::scale_y_discrete(labels=displayAxisLabels)

  } else {
    weight <- phm_dendro_data$alpha / sum(phm_dendro_data$alpha)
    cumul_posn <- c(0, cumsum(weight))
    matrix_long$X <- cumul_posn[match(matrix_long$Xraw, phm_dendro_data$xlab)]
    matrix_long$Xmax <- cumul_posn[1+match(matrix_long$Xraw, phm_dendro_data$xlab)]
    matrix_long$Xwidth <- (matrix_long$Xmax - matrix_long$X)
    matrix_long$Xcenter <- (matrix_long$Xmax + matrix_long$X) / 2
    matrix_long$Y <- cumul_posn[match(matrix_long$Yraw, phm_dendro_data$xlab)]
    matrix_long$Ymax <- cumul_posn[1+match(matrix_long$Yraw, phm_dendro_data$xlab)]
    matrix_long$Ywidth <- (matrix_long$Ymax - matrix_long$Y)
    matrix_long$Ycenter <- (matrix_long$Ymax + matrix_long$Y) / 2

    centers <- (cumul_posn[-1] + cumul_posn[-length(cumul_posn)]) / 2

    matrix_long <- matrix_long %>%
      dplyr::mutate(Z=Z, Z.mod = Z, Z.mod = ifelse(Xraw == Yraw, "--", Z.mod)) %>%
      dplyr::filter(Yraw %in% subsetClusters &
                    Xraw %in% subsetClusters)

    plt_base <- matrix_long %>%
      ggplot2::ggplot(ggplot2::aes(
        # xmin=X, xmax=Xmax, ymin=Y, ymax=Ymax, ## geom_rect
        x=Xcenter, y=Ycenter, width=Xwidth, height=Ywidth, ## geom_tile
        fill=Z)) +
      # ggplot2::geom_rect(color=gridColor) +
      ggplot2::geom_tile(color=gridColor) +
      ggplot2::scale_x_continuous(
        limits=c(0, 1),
        breaks=centers,
        labels=displayAxisLabels,
        expand = ggplot2::expansion(mult = 0)
      ) +
      ggplot2::scale_y_continuous(
        limits=c(0, 1),
        breaks=centers,
        labels=displayAxisLabels,
        expand = ggplot2::expansion(mult = 0)
      )
  }
  ## Plot based on matrix
  plot_lims <- fillLimits
  if (is.null(fillLimits)) {
    plot_lims <- c(min(matrix_long$Z.old, na.rm=T),
                  max(matrix_long$Z.old, na.rm=T))
  } else if (is.na(fillLimits[1])) {
    plot_lims[1] <- min(matrix_long$Z.old, na.rm=T)
  } else if (is.na(fillLimits[2])) {
    plot_lims[2] <- max(matrix_long$Z.old, na.rm=T)
  }

  if (fillScale == "log10") {
    plot_lims <- log10(plot_lims)
  } else if (fillScale == "pmcdist") {
    plot_lims <- -inv_log10(log10(plot_lims))
  } else {
    plot_lims = fillScaleFunc(plot_lims)
  }

  mid_point <- mean(plot_lims)

  plt_base + 
    ggplot2::scale_fill_gradient2(limits = plot_lims,
                                  low = "blue",
                                  # mid="white",
                                  midpoint = mid_point,
                                  high = "red",
                                  aesthetics = "fill",
                                  breaks=c(plot_lims[1],
                                           plot_lims[2]),
                                  labels=c("Low", "High"),
                                  name="Similarity") +
    ggplot2::theme_bw() +
    ggplot2::coord_flip() +
    ggplot2::xlab("") + ggplot2::ylab("") +
    ggplot2::theme(legend.position = legendPosition,
                   panel.grid = ggplot2::element_blank(),
                   axis.text.x = displayAxisFmt,
                   axis.text.y = displayAxisFmt)
}
