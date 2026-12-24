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