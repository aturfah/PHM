# Mixture Component Consolidation

The PHM package implements a density pruning pipeline to identify highly redundant components and consolidate them prior to the PHM merging procedure. This can be considered a heuristic pre-merging steps to avoid evaluating $\Delta P_{\rm mc}$ for components which would be merged in the earliest stages.

## Identifying Redundant Components

We quantify the overlap between mixture components in terms of their pairwise $P_{\rm mc}$; pairs of components with values at or close to 0.5 are highly overlapping whereas those with value close to 0 are completely distinct. Computing this quantity directly, however, can be computationally prohibitive for all pairs of components. Thus, we first use a heuristic search to identify pairs of components with pairwise $P_{\rm mc}$ above or close to some specified merging threshold, and only compute the $P_{\rm mc}$ value for those pairs of components. All other pairs of components are assigned a pairwise $P_{\rm mc}$ value of 0 and are omitted from the subsequent consolidation steps. 

The procedure to compute the pairwise $P_{\rm mc}$ values is implemented in `computePairwisePmcMatrix()`. An example call below is provided, where `paramsList` is a list of single-component parameters obtained from one of the density estimation functions.

```
pairwise_mat <- computePairwisePmcMatrix(paramsList,
                                        mcSamples=1e4,
                                        numCores=1, 
                                        threshold=0.45, 
                                        thresholdTol=1e-3, 
                                        equalProbs=T,
                                        verbose=T)
```

`mcSamples` controls the number of monte carlo samples used in the $P_{\rm mc}$ evaluation; since we are generally interested in values at or near 0.5, a monte carlo error of $\sqrt{1/10^4} = 0.01$ is acceptable. `threshold` is the desired $P_{\rm mc}$ threshold for the search procedure; the default threshold applied for the consolidation procedure is 0.45. `thresholdTol` controls the stopping criterion of the heuristic search; it will terminate either when the identified $P_{\rm mc}$ is within `thresholdTol` of the specified threshold or when the positions are adjacent. `equalProbs` controls whether the relative component weights should be set to 50-50 for the $P_{\rm mc}$ evaluation, focusing only on differences in component mean/covariances. For consolidation, especially for ensemble densities with `rho < 1`, this should be kept to `TRUE.

Finally, the `numCores` and `verbose` parameters control the number of processing cores and the verbosity level of the output, respectively.

More details on the function logic and heuristic search procedure can be found in the function documentation.

## Merging Redundant Components

Once the pairwise $P_{\rm mc}$ values are available, components whose overlap exceeds the threshold are merged into single Gaussian components. Merging is transitive: if components $(i, j)$ and $(j, k)$ both exceed the threshold, then $i$, $j$ and $k$ are merged into one component even if the pair $(i, k)$ does not. Each group of merged components is replaced with a single Gaussian whose weight is the sum of the group's weights, and whose mean and covariance are the weight-averaged means and covariances of its members. This procedure is implemented in `consolidateParams()`. An example call is provided below, using the `pairwise_mat` object from the previous section. 

```
params_consolidated <- consolidateParams(paramsList,
                                         pmcMatrix=pairwise_mat$mat,
                                         threshold=0.45,
                                         verbose=T)
```

`pmcMatrix` is the $K \times K$ matrix of pairwise $P_{\rm mc}$ values. If none is provided, one will be computed using the `computePairwisePmcMatrix` function in the previous section; additional arguments, such as `mcSamples` or `numCores`, can be passed through. `threshold` sets the cutoff for merging; any pair of components with $P_{\rm mc}$ strictly greater than `threshold` will be combined. If supplying a precomputed matrix, it should be computed with the same `threshold`. 

Finally, the `verbose` parameter controls the verbosity level of the output. More details on the merging procedure can be found in the function documentation.

## 2-D Example with Ensemble Density Estimation

In the following example, the true underlying distribution comes from a mixture of three Gaussians. Using 10 replicates we obtain a 50-component mixture density; after consolidation (with default parameters) we reduce this to a 5-component mixture model. The difference in KL divergence between the two densities is within the monte carlo evaluation error.

<center>
<img src="../figures/density_estimation/consolidation.png">
</center>

The code to generate this figure is provided below
```
library(PHM)
library(mclust)
library(mvtnorm)
library(ggplot2)
library(ggpubr)

## Generate Data
N <- 2000
covar <- 0.9
S_pos <- matrix(c(1, -covar, -covar, 1), nrow = 2)
S_neg <- matrix(c(1, covar, covar, 1), nrow = 2)
dat <- rbind(
  rmvnorm(N/4, sigma=S_pos),
  rmvnorm(N/4, sigma=S_neg),
  rmvnorm(N/2, 
          mean=c(4, 4),
          sigma=S_neg)
)
part <- c(rep("A", N/4), rep("B", N/4), rep("C", N/2))

## Perform density estimation + run the consolidation procedure
params <- globalDensityEstimation(
  dat, M=10, rho=0.5, numCores=2,
  G=1:5, GMax=5, verbose=T
)
params_consolidated <- consolidateParams(params, threshold=0.45, verbose=T)

## Note this is equivalent to the following:
# pmc_matrix <- computePairwisePmcMatrix(params, threshold=0.45)
# params_consolidated <- consolidateParams(params, pmc_matrix$mat, threshold=0.45, verbose=T)


## KL Divergence for estimated densities
klDivergence <- function(paramsList, mcSamples = 1e5) {
  ## MC Sampler
  n <- round(mcSamples / 4)
  x <- rbind(mvtnorm::rmvnorm(n, sigma = S_pos),
             mvtnorm::rmvnorm(n, sigma = S_neg),
             mvtnorm::rmvnorm(2 * n, mean = c(4, 4), sigma = S_neg))
  
  ## True density at the samples
  p <- 0.25 * mvtnorm::dmvnorm(x, sigma = S_pos) +
    0.25 * mvtnorm::dmvnorm(x, sigma = S_neg) +
    0.50 * mvtnorm::dmvnorm(x, mean = c(4, 4), sigma = S_neg)
  
  ## Estimated density
  q <- 0
  for (cl in paramsList) {
    K <- length(cl$prob)
    mu <- matrix(cl$mean, nrow = 2)
    Sigma <- array(cl$var, dim = c(2, 2, K))
    for (k in seq_len(K)) {
      q <- q + cl$prob[k] * mvtnorm::dmvnorm(x, mean = mu[, k], sigma = Sigma[, , k])
    }
  }
  
  mean(log(p) - log(q))
}
kl_base <- klDivergence(params, mcSamples=1e6)
kl_consolidated <- klDivergence(params_consolidated, mcSamples=1e6)


## Generate the final figure
plot_base <- plotDensity2D(params, 
                           dat, 
                           partition = part, 
                           densityLevels = c(1e-3),
                           xlim=c(-5, 8),
                           ylim=c(-5, 8)) +
  ggtitle(paste0("Original Density: ", length(params), " components"),
          paste0("KL = ", round(kl_base, 4)))

plot_consolidated <- plotDensity2D(params_consolidated, 
                                   dat, 
                                   partition = part, 
                                   densityLevels = c(1e-3),
                                   xlim=c(-5, 8),
                                   ylim=c(-5, 8)) +
  ggtitle(paste0("Consolidated Density: ", length(params_consolidated), " components"),
          paste0("KL = ", round(kl_consolidated, 4)))

ggarrange(plot_base, plot_consolidated, ncol=2)
```