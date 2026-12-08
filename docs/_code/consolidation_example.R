## Example for Consolidation
library(PHM)
library(mclust)
library(mvtnorm)
library(ggplot2)
library(ggpubr)

rm(list=ls())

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
params_consolidated <- consolidateParams(params, verbose=T)

#pmc_matrix <- computePairwisePmcMatrix(params, threshold=0.45)
#params_consolidated2 <- consolidateParams(params, pmc_matrix$mat, threshold=0.45, verbose=T)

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

ggarrange(plot_base, plot_consolidated, ncol=2)
ggsave("~/projects/dissertation/PHM/docs/figures/density_estimation/consolidation.png",
       width=6, height=3)
