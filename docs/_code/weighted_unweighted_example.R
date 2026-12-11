## Example to show the different weighting schemes that can be used
library(dplyr)
library(PHM)
library(mclust)
library(ClusterR)

rm(list=ls())
data("density_example", package="PHM")

kmeansClusterFunc <- function(X, K=7, seed=phmSeeds(1000, 1), ...) {
  clust <- KMeans_rcpp(X, K, seed = seed)
  clust$clusters
}

density_naive <- localizedDensityEstimation(
  density_example, 
  partitionFunc = kmeansClusterFunc,
  weightFunc = naiveWeightFunc,
  G=1:6,
  preserveClusters = T,
  verbose=3
)

density_mindist <- localizedDensityEstimation(
  density_example, 
  partitionFunc = kmeansClusterFunc,
  weightFunc = distanceWeightFunc,
  preserveClusters = T,
  G=1:6,
  verbose=3
)

kth_smallest <- function(values, k=10) {
  if (k > length(values)) return(max(values))
  
  sort.int(values, partial=k)[k]
}
density_kdist <- localizedDensityEstimation(
  density_example, 
  partitionFunc = kmeansClusterFunc,
  weightFunc = distanceWeightFunc,
  weightFuncParams=list(aggFunc=kth_smallest),
  preserveClusters = T,
  G=1:6,
  verbose=3
)


library(ggpubr)
library(ggplot2)

density_levels <- 0.005
kmeans_partition <- kmeansClusterFunc(density_example)
kmeans_partition <- paste(1, kmeans_partition, sep="_") ## Aligns the kmeans labels with the class paramsList
points_args <- list(size=0.3, alpha=0.4)
plt_naive <- plotDensity2D(density_naive, 
                           density_example, 
                           kmeans_partition, 
                           densityLevels = density_levels,
                           densityLevelWidth=0.8,
                           colorDensity = T,
                           pointArgs=points_args)
plt_mindist <- plotDensity2D(density_mindist, 
                              density_example, 
                              kmeans_partition, 
                              densityLevels = density_levels,
                             densityLevelWidth=0.8,
                             colorDensity = T,
                             pointArgs=points_args) 
plt_kdist <- plotDensity2D(density_kdist, 
                               density_example, 
                               kmeans_partition, 
                               densityLevels = density_levels,
                           densityLevelWidth=0.8,
                           colorDensity = T,
                           pointArgs=points_args) 


plt_naive_decomp <- plotDensity2D(decomposeParams(density_naive), 
                                   density_example, 
                                   kmeans_partition, 
                                   densityLevels = density_levels,
                                   colorDensity = F,
                                  pointArgs=points_args) 
plt_mindist_decomp <- plotDensity2D(decomposeParams(density_mindist), 
                             density_example, 
                             kmeans_partition, 
                             densityLevels = density_levels,
                             colorDensity = F,
                             pointArgs=points_args)
plt_kdist_decomp <- plotDensity2D(decomposeParams(density_kdist), 
                           density_example, 
                           kmeans_partition, 
                           densityLevels = density_levels,
                           colorDensity = F,
                           pointArgs=points_args)

plot_theme <- theme(plot.title=element_text(size=6))
plt <- ggarrange(
  plt_naive + ggtitle("Cluster Density (Onehot)") + plot_theme,
  plt_mindist + ggtitle("Cluster Density (Minimum Dist.)") + plot_theme,
  plt_kdist + ggtitle("Cluster Density (10-neighbor Dist.)") + plot_theme,
  plt_naive_decomp + ggtitle("Decomposed Density (Onehot)") + plot_theme,
  plt_mindist_decomp + ggtitle("Decomposed Density (Minimum Dist.)") + plot_theme,
  plt_kdist_decomp + ggtitle("Decomposed Density (10-neighbor Dist.)") + plot_theme,
  ncol=3,
  nrow=2
)

ggsave("~/projects/dissertation/PHM/docs/figures/density_estimation/weighted_unweighted.png",
       plot=plt,
       width=6, height=3)

plot(plt)
