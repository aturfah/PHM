# Simulated Example: Double Ring

This example is a simulated dataset consisting of 5,000 observations drawn from two concentric rings provided in the PHM package.
Due to the nonlinear nature of the structure, standard clustering methods such as GMMs, $k$-means, and hierarchical clustering with Ward linkage will fail to recover the underlying structure, even if $K=2$ is fixed, as can be seen in the left-most column.
When using cluster selection criteria (e.g., Silhouette score, BIC), they tend to over-cluster the data ($K=10$), as seen in the second column.

Starting from these over-clustered solutions, we can use the PHM algorithm to recover the true structure. 
The GMM (fit using `globalDensityEstimation`) can be passed directly into the `PHMv2()` function.
For the partitions we use the `localizedDensityEstimation()` function with a distance-based weighting scheme (`distanceWeightFunc()`) and a scaling factor of 2 to obtain the density estimates for the clusters.
In all cases, the distinct ring structures can be clearly read from groupings of clusters in the PHM dendrogram and heatmap.

<center>
<img class="figure" src="figures/double_ring/full_vis.png" alt="Alt Text" width="800px">
</center>

The code to generate these results are shown below.

## Preliminaries: Libraries and Helper Functions

```
library(PHM)
library(mclust)
library(ClusterR) ## Kmeans_rcpp
library(ggplot2)
library(ggpubr)

data(double_ring, package="PHM")

## Set limits for global density estimation + cluster search
GMax <- 10
G <- 1:GMax

silhouetteKmeans <- function(X, K_range=2:GMax, num_init=1, seed=1) {
  max_sil <- -Inf
  max_soln <- NULL
  
  if (length(K_range)==1) {
    return(KMeans_rcpp(X, K_range, num_init = num_init, seed = seed)$clusters)
  }
  
  for (K in K_range) {
    clust <- KMeans_rcpp(X, K, num_init = num_init, seed = seed)$clusters
    sil <- silhouette_of_clusters(X, clust)$silhouette_global_average
    
    if (sil > max_sil) {
      max_sil <- sil
      max_soln <- clust
    }
  }
  
  max_soln
}

silhouetteHclust <- function(X, K_range=2:GMax, seed=1, hcl=NULL) {
  if (is.null(hcl)) {
    dist_data <- dist(double_ring, method="euclidean")
    hcl <- hclust(dist_data, method="ward.D2")
  }
  max_sil <- -Inf
  max_soln <- NULL
  
  if (length(K_range) == 1) return(cutree(hcl, K_range))

  for (K in K_range) {
    clust <- cutree(hcl, k=K)
    sil <- silhouette_of_clusters(X, clust)$silhouette_global_average
    
    if (sil > max_sil) {
      max_sil <- sil
      max_soln <- clust
    }
  }
  
  max_soln
}

## Partitoning methods
dist_data <- dist(double_ring, method="euclidean")
hcl <- hclust(dist_data, method="ward.D2")
```

## Cluster Solutions at K=2 and chosen via criteria

```
## Solutions at K=2
mcl_2 <- Mclust(double_ring, G=2, verbose=F)
hcl_2 <- silhouetteHclust(double_ring, 2, hcl=hcl)
kcl_2 <- silhouetteKmeans(double_ring, 2)

## Solutions chosen from respective criteria

### GMM
dens_global <- globalDensityEstimation(double_ring, G=G, GMax=GMax)
dens_global <- lapply(dens_global, function(x) {
  # Change 1_1, 2_1, ... to 1, 2, ...
  x$class <- gsub("_\\d*", "", x$class)
  x
})
part_global <- apply(computePosteriorProbMatrix(dens_global, double_ring), 1, which.max)

### Hier Clust
part_local_hcl <- silhouetteHclust(double_ring, 
                                   hcl=hcl)

### K-means; seed is chosen to align with localizedDensityEstimation later
part_local_kcl <- silhouetteKmeans(double_ring, 
                                   seed=phmSeeds(1000, 1))
```

## Localized Density Estimation for $k$-means and Hierarchical Clustering

```
dens_local_hcl <- localizedDensityEstimation(
  double_ring,
  partitionFunc = silhouetteHclust,
  partitionFuncParams = list(hcl=hcl),
  weightFunc = distanceWeightFunc,
  weightFuncParams = list(scaling=2),
  preserveClusters = T,
  verbose=4
)

dens_local_kcl <- localizedDensityEstimation(
  double_ring,
  partitionFunc = silhouetteKmeans,
  weightFunc = distanceWeightFunc,
  weightFuncParams = list(scaling=2),
  preserveClusters = T,
  verbose=4
)
```

## Running the PHM Algorithm
```
phm_global <- PHMv2(dens_global,
                    verbose=T)

phm_local_hcl <- PHMv2(dens_local_hcl,
                       verbose=T)

phm_local_kcl <- PHMv2(dens_local_kcl,
                       verbose=T)
```

## Visualizations
```
plot_theme <- theme(text = element_text(size=7),
                    title = element_text(size=7))

density_levels <- c(0) # Suppress density levels; will trigger warnings
point_args <- list(alpha=0.5, size=0.3)
label_args <- list(size=2.5)


## K=2 visualizations; uses trick w/ density_levels = 0 to suppress density
plt_mcl_2 <- plotDensity2D(
  constructPmcParamsMclust(mcl_2), double_ring, mcl_2$classification, 
  densityLevels = density_levels) + 
  plot_theme +  ggtitle("GMM")
plt_hcl_2 <- plotDensity2D(
  constructPmcParamsMclust(mcl_2), double_ring, hcl_2, 
  densityLevels = density_levels) + 
  plot_theme +  ggtitle("Hier. Clust")
plt_kcl_2 <- plotDensity2D(
  constructPmcParamsMclust(mcl_2), double_ring, kcl_2, 
  densityLevels = density_levels) + 
  plot_theme + ggtitle("k-means")


## Silhouette/BIC Solutions
plt_global <- plotDensity2D(
  dens_global, 
  double_ring,
  part_global,
  colorDensity = T,
  displayDensityClasses=T,
  densityClassArgs=label_args,
  densityLevels = density_levels,
  pointArgs = point_args) +
  plot_theme

plt_local_hcl <- plotDensity2D(
  dens_local_hcl, 
  double_ring,
  part_local_hcl,
  colorDensity = T,
  displayDensityClasses=T,
  densityClassArgs=label_args,
  densityLevels = density_levels,
  pointArgs = point_args) +
  plot_theme

plt_local_kcl <- plotDensity2D(
  dens_local_kcl, 
  double_ring,
  part_local_kcl,
  colorDensity = T,
  displayDensityClasses=T,
  densityClassArgs=label_args,
  densityLevels = density_levels,
  pointArgs = point_args) +
  plot_theme


## PHM Dendrograms + Heatmaps
dend_global <- plotPHMv2Dendrogram(phm_global, displayAxis = "label") + plot_theme
dend_local_hcl <- plotPHMv2Dendrogram(phm_local_hcl, displayAxis = "label") + plot_theme
dend_local_kcl <- plotPHMv2Dendrogram(phm_local_kcl, displayAxis = "label") + plot_theme

htmp_global <- plotPHMv2Heatmap(phm_global, displayAxis = "label") + plot_theme
htmp_local_hcl <- plotPHMv2Heatmap(phm_local_hcl, displayAxis = "label") + plot_theme
htmp_local_kcl <- plotPHMv2Heatmap(phm_local_kcl, displayAxis = "label") + plot_theme


plt <- ggarrange(plt_mcl_2, plt_global, dend_global, htmp_global,
                 plt_hcl_2, plt_local_hcl, dend_local_hcl, htmp_local_hcl,
                 plt_kcl_2, plt_local_kcl, dend_local_kcl, htmp_local_kcl,
                 ncol=4, nrow=3)
plot(plt)
```