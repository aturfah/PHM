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

The data consist of 2,000 observations drawn from a mixture of three Gaussian components. The initial density estimate is produced using the global density estimation scheme with $\rho=0.5$ and $M=10$, resulting in a mixture density of 50 components. Running the consolidation procedure with the default parameters, reduces the distribution to five components.

We observe that the KL Divergence of the two mixture distributions are nearly identical, both in the range of $5\times 10^{-3}$. In addition, examining the PHM algorithm output for both density estimates reveals that the ability to recover the structure in the data is not compromised by the consolidation, as seen from the heatmaps. However, running the PHM algorithm on the original density took 8.7x as long (75.9s vs. 8.7s) and used 3.7x the peak memory (2,148MB vs. 583MB) of the consolidated density. 

<center>
<img src="../figures/density_estimation/consolidation.png" width="60%"> <br />
<img src="../figures/density_estimation/consolidation_phm.png" width="60%">
</center>

The code to replicate these results is provided below.


The code to generate this figure is provided below
```
## Example for Consolidation
library(PHM)
library(mclust)
library(mvtnorm)
library(ggplot2)
library(ggpubr)
library(microbenchmark)

set.seed(20261208)

## Data Generation
N <- 2000
covar <- 0.9
dat <- rbind(
  rmvnorm(N/4, sigma=matrix(c(1, covar, covar, 1), nrow=2)),
  rmvnorm(N/4, sigma=matrix(c(1, -covar, -covar, 1), nrow=2)),
  rmvnorm(N/2, 
          mean=c(4, 4),
          sigma=matrix(c(1, -covar, -covar, 1), nrow=2))
)
part <- c(rep("A", N/4), rep("B", N/4), rep("C", N/2))


klDivergence <- function(paramsList, mcSamples = 1e5) {
  S_pos <- matrix(c(1, covar, covar, 1), nrow = 2)
  S_neg <- matrix(c(1, -covar, -covar, 1), nrow = 2)
  
  ## Fresh samples from the true density (same recipe as the simulation)
  n <- round(mcSamples / 4)
  x <- rbind(mvtnorm::rmvnorm(n, sigma = S_pos),
             mvtnorm::rmvnorm(n, sigma = S_neg),
             mvtnorm::rmvnorm(2 * n, mean = c(4, 4), sigma = S_neg))
  
  ## True density at the samples
  p <- 0.25 * mvtnorm::dmvnorm(x, sigma = S_pos) +
    0.25 * mvtnorm::dmvnorm(x, sigma = S_neg) +
    0.50 * mvtnorm::dmvnorm(x, mean = c(4, 4), sigma = S_neg)
  
  ## Estimated density: sum over every component of every cluster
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


## Density Estimation
params <- globalDensityEstimation(
  dat, M=10, rho=0.5, numCores=2,
  G=1:5, GMax=5, verbose=T
)
params_consolidated <- consolidateParams(params, 
                                         thresholdSearch=0.44,
                                         threshold=0.45, 
                                         verbose=T)
## Equivalent to
# pmc_matrix <- computePairwisePmcMatrix(params, threshold=0.44)
# params_consolidated <- consolidateParams(params, pmc_matrix$mat, threshold=0.45, verbose=T)

kl_base <- klDivergence(params, mcSamples=1e6)
kl_consolidated <- klDivergence(params_consolidated, mcSamples=1e6)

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

plt <- ggarrange(plot_base, plot_consolidated, ncol=2)
plt


## Compare PHM
phm_orig <- PHMv2(params)
phm_cons <- PHMv2(params_consolidated)

htmp_orig <- plotPHMv2Heatmap(phm_orig, displayAxis = "none", scaleAxis = T) + ggtitle("PHM: Original Density")
htmp_cons <- plotPHMv2Heatmap(phm_cons, displayAxis = "none", scaleAxis = T) + ggtitle("PHM: Consolidated Density")
htmp <- ggarrange(htmp_orig, htmp_cons, ncol=2)
htmp


## Time/Memory evaluation
n_reps <- 100
phm_args <- list()
runPHM <- function(pl) do.call(PHMv2, c(list(paramsList = pl), phm_args))

bm <- microbenchmark(
  params              = runPHM(params),
  params_consolidated = runPHM(params_consolidated),
  times = n_reps,
  unit  = "s"
)

bm_temp <- bm
bm_temp$expr <- ifelse(bm_temp$expr == "params", "Original", "Consolidated")
bm_temp$expr <- factor(bm_temp$expr, levels=rev(sort(unique(bm_temp$expr))))

ggplot(bm_temp, aes(x=expr, y=time/1000000000, group=expr)) +
  theme_bw() +
  geom_boxplot() +
  geom_jitter(width=0.3, height=0, size=0.5, alpha=0.5) +
  ylab("Time (s)") +
  xlab("Density Estimate")

peakMemory <- function(f, ...) {
  g0 <- gc(reset = TRUE)               # reset the "max used" counters
  base <- sum(g0[, 2])                 # MB in use before the call
  result <- f(...)
  peak <- sum(gc()[, 6]) - base        # column 6 = "max used" (MB)
  list(result = result, peak_mb = peak)
}

out_orig <- peakMemory(runPHM, pl = params)
out_cons <- peakMemory(runPHM, pl = params_consolidated)

out_orig$peak_mb
out_cons$peak_mb
```