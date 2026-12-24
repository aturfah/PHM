# Simulated Example: Double Ring

This example uses the simulated `double_ring` dataset, provided in the PHM package, consisting of 5,000 observations drawn from two concentric rings.
We consider three clustering methods in this example: Gaussian Mixture Models, hierarchical clustering with the Ward linkage, and $k$-means (corresponding to the rows of the figure below).
Due to the nonlinear nature of the structure, these methods fail to recover the underlying structure, even if $K=2$ is correctly specified, as can be seen in the left-most column.
When $K$ is chosen from a range of values using a cluster selection criterion (e.g., Silhouette score, BIC), the methods over-cluster the data and select the largest value considered ($K=10$), as seen in the second column.

Starting from these over-clustered solutions, we can use the PHM algorithm to recover the true underlying structure. 
The GMM (fit using `globalDensityEstimation()`) can be passed directly into the `PHMv2()` function.
For the $k$-means and hierarchical clustering partitions we use the `localizedDensityEstimation()` function with a distance-based weighting scheme (`distanceWeightFunc()`) to obtain the density estimates for the clusters. For more details on the density estimation procedures, please see the [Density Estimation Page](density_estimation/global_localized.md).

In all cases, the PHM algorithm correctly recovers the double ring structure at $K=2$. 
The procedure first combines clusters within the respective rings, only combining the two rings in the final merge.
For example, the GMM dendrogram at $K=2$ has clusters 1, 2, 3, and 5 (the inner ring) in a separate branch from clusters 4, 6, 7, 8, 9, 10 (the outer ring).
Also note that the height of the final across-ring merge is much greater than those of the within-ring merges, suggesting the final merge captures structures at a much lower resolution than the previous ones.
These inferences can also be drawn from the heatmaps, where the rings appear as two distinct blocks with high similarity between clusters within the rings.

<center>
<img class="figure" src="figures/double_ring/full_vis.png" alt="Alt Text" width="800px">
</center>

The code to generate these results is shown below.

## Preliminaries: Libraries and Helper Functions

Here, in addition to setting up the environment and loading the relevant libraries, we set hyperparameters and define clustering functions for the downstream analysis.

- `G` and `Gmax`: The range and maximum number of clusters/components for the GMM, $k$-means and hierarchical clustering solutions
- `silhouetteKmeans()` and `silhouetteHclust()`: Functions to select $K$ for the respective clustering method based on the silhouette score. Parameterized to be passed to `localizedDensityEstimation()`.
- `hcl`: The hierarchical clustering solution is precomputed so it may be passed to `silhouetteHclust()` without being recomputed.

```
library(PHM)
library(mclust)
library(ClusterR)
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
    dist_data <- dist(X, method="euclidean")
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

## Partitioning methods
dist_data <- dist(double_ring, method="euclidean")
hcl <- hclust(dist_data, method="ward.D2")
```

## Cluster Solutions at K=2 and chosen via criteria

In addition to fitting the cluster solutions at $K=2$, the code below fits the GMM solution (with components from range `G`) based on BIC as well as produces $k$-means and hierarchical clustering partitions using the silhouette coefficient.

```
## Solutions at K=2
mcl_2 <- Mclust(double_ring, G=2, verbose=F)
hcl_2 <- silhouetteHclust(double_ring, 2, hcl=hcl)
kcl_2 <- silhouetteKmeans(double_ring, 2)

## Solutions chosen from respective criteria

### GMM
dens_global <- globalDensityEstimation(double_ring, G=G, GMax=GMax)
dens_global <- lapply(dens_global, function(x) {
  # Change 1_1, 2_1, ... to 1, 2, ... for visualization clarity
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

Here, we fit a localized density estimate based on the $k$-means and hierarchical clustering partitions.
Note that the results below use a distance scaling factor of 2 for the weighting scheme (rather than the default 1). 
The results are nearly identical without this scaling factor, the value was chosen ad-hoc to speed up the density estimation by reducing the number of out-of-cluster points used considered (increasing the distances reduces their out-of-cluster weight, causing more observations to fall below the default weight threshold of 0.005).
Without the increased scaling factor, a cluster with 719 observations will use around 3,500 total points for density estimation, while only having a total assigned weight of 710 across all those observations.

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

The estimated densities can be passed directly to the `PHMv2()` function.

```
phm_global <- PHMv2(dens_global,
                    verbose=T)

phm_local_hcl <- PHMv2(dens_local_hcl,
                       verbose=T)

phm_local_kcl <- PHMv2(dens_local_kcl,
                       verbose=T)
```

## Visualizations and Figure Generation

The code below generates the figure of results shown above.
Note that for the partition plots, the code below uses `densityLevels=0` to suppress the density contours in `plotDensity2D()`.
The provided density is effectively ignored, the function used in this way will only display the partition.
`ggplot2` will warn that no contours were generated, which is expected behavior.
Note that the density parameters are still used for the label generation (when `displayDensityClasses=T`), so for the `plt_global` and `plt_local_*` figures the correct density parameters must be provided.

```
plot_theme <- theme(text = element_text(size=7),
                    title = element_text(size=7))

density_levels <- c(0) # Suppress density levels; will trigger warnings
point_args <- list(alpha=0.5, size=0.3)
label_args <- list(size=2.5)


## K=2 visualizations; uses trick w/ density_levels = 0 to suppress density
## constructPmcParamsMclust(mcl_2) below is a placeholder as a density is required for the function.
plt_mcl_2 <- plotDensity2D(
  constructPmcParamsMclust(mcl_2), 
  double_ring, mcl_2$classification, 
  densityLevels = density_levels) + 
  plot_theme +  ggtitle("GMM")
plt_hcl_2 <- plotDensity2D(
  constructPmcParamsMclust(mcl_2),
  double_ring, hcl_2, 
  densityLevels = density_levels) + 
  plot_theme +  ggtitle("Hier. Clust")
plt_kcl_2 <- plotDensity2D(
  constructPmcParamsMclust(mcl_2), 
  double_ring, kcl_2, 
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