# Onobrychis Morphological Analysis

R scripts and Pyhton notebook for the analysis of Onobrychis fruit and leaflet morphology.

## Analysis workflow

The final workflow follows the selected **raw species means + z-score standardization** approach:

1. Read individual-level measurements and taxonomy from Excel.
2. Clean numeric measurement columns and convert recognized missing-value codes to `NA`.
3. Calculate species-level means for the traits specified in each script.
4. Impute missing species means using the mean of the corresponding trait.
5. Remove traits with zero or near-zero variance.
6. Apply z-score standardization.
7. Run PCA, hierarchical clustering, and cluster-number diagnostics on the standardized species-level matrix.
8. Run correlation plots and pairwise linear/log/quadratic AIC model comparisons on individual-level measurement records.

## Repository structure

```text
.
├── R/
│   └── analysis_functions.R
├── scripts/
│   ├── 01_fruit_analysis.R
│   ├── 02_leaflet_analysis.R
│   └── 03_combined_leaf_fruit_analysis.R
├── data/
│   └── README.md
├── results/
│   └── README.md
├── METHOD_NOTES.md
└── README.md
```

## Input workbooks

Place the original Excel workbooks in `data/`:

- `fruitanaliz.xlsx`
- `leafanaliz.xlsx`
- `leaf-fruit.xlsx` (optional combined analysis)

Each workbook is expected to contain:
- **Sheet 1:** individual-level measurements
- **Sheet 2:** taxonomy, including `species_name`, `subgenus`, and `section`

Column names are standardized with `janitor::clean_names()`. The scripts therefore expect names such as `species_name`, `area_mm2`, and `fruit_spine_number`.

## Trait sets

### Fruit

Eight continuous traits are used for species-level PCA and clustering:

- Circularity
- AR
- Round
- Solidity
- Area
- Perimeter
- Length
- Width

`Fruit Spine number` is additionally included in the fruit correlation and AIC model-comparison analyses, but is not included in the eight-trait PCA/clustering matrix.

Binary or categorical fruit descriptors (for example spine presence, trichome presence, crest, and vein descriptors) are not treated as continuous measurements in this numeric-only workflow.

### Leaflet

Eight continuous traits are used:

- Circularity
- AR
- Round
- Solidity
- Area (mm²)
- Perimeter (mm)
- Length (mm)
- Width (mm)

Categorical descriptors such as leaflet shape, apex, base, and indumentum are not included in this numeric-only workflow.

### Combined leaf + fruit (optional)

The combined script uses the 17 variables listed in `scripts/03_combined_leaf_fruit_analysis.R`.

## Run the analyses

Open the repository root as the R working directory, then run one script at a time:

```r
source("scripts/01_fruit_analysis.R")
source("scripts/02_leaflet_analysis.R")
source("scripts/03_combined_leaf_fruit_analysis.R")
```

The combined workflow is optional. Run it only if `data/leaf-fruit.xlsx` is available and its column names match the expected variables.

## Main outputs

For each analysis, the script creates a dedicated folder under `results/` containing:

- Correlation pair plot
- Pairwise AIC model-comparison table
- Species-level mean trait matrix
- Z-score standardized species matrix
- PCA scores, loadings, and explained-variance table
- PCA plots colored by subgenus and section (when taxonomy fields are available)
- Ward.D2 and UPGMA dendrograms colored by subgenus and section
- Elbow, Silhouette, and Gap Statistic cluster-number diagnostic figure
- Gap Statistic table

## Important reproducibility note

The input Excel workbooks are not included in this repository. Add them locally to `data/` before running the scripts. Output figures and tables are generated locally and are not committed by default.
