## Example for Consolidation
library(PHM)
library(mclust)
library(mvtnorm)
library(ggplot2)
library(ggpubr)
library(microbenchmark)


rm(list=ls())

devtools::load_all("~/projects/dissertation/PHM")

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
ggsave("~/projects/dissertation/PHM/docs/figures/density_estimation/consolidation.png",
       plot=plt,
       width=6, height=3)
ggsave("~/projects/dissertation/PHM/docs/figures/density_estimation/consolidation.eps",
       plot=plt,
       width=6, height=3)


## Compare PHM
phm_orig <- PHMv2(params)
phm_cons <- PHMv2(params_consolidated)

htmp_orig <- plotPHMv2Heatmap(phm_orig, displayAxis = "none", scaleAxis = T) + ggtitle("PHM: Original Density")
htmp_cons <- plotPHMv2Heatmap(phm_cons, displayAxis = "none", scaleAxis = T) + ggtitle("PHM: Consolidated Density")
htmp <- ggarrange(htmp_orig, htmp_cons, ncol=2)
htmp

ggsave("~/projects/dissertation/PHM/docs/figures/density_estimation/consolidation_phm.eps",
       plot=htmp,
       width=6, height=3)
ggsave("~/projects/dissertation/PHM/docs/figures/density_estimation/consolidation_phm.png",
       plot=htmp,
       width=6, height=3)


## Time evaluation
n_reps <- 100
phm_args <- list()
runPHM <- function(pl) do.call(PHMv2, c(list(paramsList = pl), phm_args))

## Benchmark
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