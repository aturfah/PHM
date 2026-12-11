## Global / Localized Code
library(PHM)

rm(list=ls())

data("density_example", package="PHM")

## A single mixture fit to all of density_example (G = 1:25 to start, widened if needed)
globalDensityEstimation(X=density_example)

## Control the number of components and only consider spherical covariance structure
globalDensityEstimation(X=density_example, 
                        G=1:15,
                        GMax=20,
                        modelNames=c("EEE"))

## Fit multiple GMMs based on the entire dataset
globalDensityEstimation(X=density_example, 
                        M=5)

## Ensemble density estimation via subagging (no replacement)
globalDensityEstimation(X=density_example, 
                        M=5,
                        rho=0.5)
globalDensityEstimation(X=density_example, 
                        M=5,
                        subsampleSize=1500)

## Resample the entire dataset (with replacement)
globalDensityEstimation(X=density_example, 
                        M=5,
                        rho=1,
                        replace=T)



library(PHM)
library(dbscan) ## For HDBSCAN
library(ClusterR) ## For k-means

## Clustering Functions
kmeansClusterFunc <- function(X, K, num_init=1, seed=1, ...) {
  clust <- KMeans_rcpp(X, K, num_init=num_init, seed = seed)
  clust$clusters
}

hdbscanClusterFunc <- function(X, minPts=5, singletonNoise=T, ...) {
  clust <-hdbscan(X, minPts = minPts)$cluster
  
  ## Turn noise points into singleton clusters
  if (singletonNoise) {
    max_K <- max(clust)
    clust[clust == 0] <- max_K + 1 + seq_along(which(clust==0))
  }
  
  clust
}

## Use HDBSCAN to partition the entire sample with naive weighting; preserve clusters for density
localizedDensityEstimation(density_example,
                           partitionFunc=hdbscanClusterFunc, 
                           weightFunc=naiveWeightFunc,
                           preserveClusters = T,
                           verbose=3)

## Distance-based weighted density estimation based on k-means; ignore cluster labels
localizedDensityEstimation(density_example,
                           partitionFunc=kmeansClusterFunc, 
                           partitionFuncParams=list(K=7),
                           weightFunc=distanceWeightFunc, 
                           preserveClusters = F,
                           verbose=3)

## Ensemble of k-means based on 50% of the data
localizedDensityEstimation(density_example,
                           partitionFunc=kmeansClusterFunc, 
                           partitionFuncParams=list(K=7),
                           weightFunc=distanceWeightFunc, 
                           M=5,
                           rho=0.5,
                           preserveClusters = F,
                           verbose=3)
