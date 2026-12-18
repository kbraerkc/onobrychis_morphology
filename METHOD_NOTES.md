# Method notes

## Unit of analysis

Correlation plots and pairwise AIC comparisons use individual-level measurement records. PCA and clustering use species-level mean values.

## Standardization

The final selected method is:

**Raw species means → z-score standardization → PCA and clustering.**

For each trait, species means are calculated first. Missing species means are imputed with that trait's mean across species. Traits with zero or near-zero variance are removed. The remaining trait matrix is standardized using `scale()` (centering and division by standard deviation). PCA is then run on this already standardized matrix without a second scaling step.

## Fruit variables

The fruit workflow uses eight continuous traits for PCA and clustering: circularity, AR, roundness, solidity, area, perimeter, length, and width.

Fruit spine number is retained as an additional count variable for correlation and pairwise AIC comparisons, consistent with the final fruit master script. It is not part of the eight-trait PCA/clustering matrix.

Presence/absence or categorical fruit descriptors are not treated as continuous traits in the numeric-only analysis.

## Leaflet variables

The leaflet workflow uses eight continuous traits: circularity, AR, roundness, solidity, area, perimeter, length, and width.

Categorical descriptors (leaflet shape, apex, base, indumentum) are excluded from the numeric-only workflow.

## Hierarchical clustering

Euclidean distances are calculated from the z-score standardized species-level matrix. Two linkage methods are generated:

- Ward.D2
- Average linkage (UPGMA)

## Cluster-number diagnostics

Elbow, Silhouette, and Gap Statistic are calculated from the same standardized species-level matrix. The Gap Statistic uses a fixed seed (`123`) and 50 bootstrap reference datasets.

## Missing data and limitations

Missing values are converted to `NA`. Correlation pair plots use complete cases across the variables included in that plot. Pairwise AIC models use pairwise complete observations. For PCA and clustering, missing species means are imputed trait-by-trait using the across-species mean.

The scripts should be checked against the exact workbook column names and run with the original data before publication. This repository does not claim that analyses have been executed or independently validated against the original Excel files.
