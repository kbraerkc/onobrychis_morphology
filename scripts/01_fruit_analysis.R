# ============================================================
# Onobrychis fruit morphology
# Correlation + AIC model comparison + PCA + clustering
# ============================================================

source(file.path("R", "analysis_functions.R"))

# Excel workbook:
#   Sheet 1 = individual fruit measurements
#   Sheet 2 = taxonomy (species_name, subgenus, section)
data_file <- file.path("data", "fruitanaliz.xlsx")

# Eight continuous fruit traits used for species-level PCA/clustering.
fruit_traits <- c(
  "circularity", "ar", "round", "solidity",
  "area", "perimeter", "length", "width"
)

# Fruit spine number is an additional count variable included in
# correlation and pairwise AIC comparisons, but not in the 8-trait
# PCA/clustering matrix used in the final master workflow.
fruit_correlation_traits <- c(fruit_traits, "fruit_spine_number")

run_morphology_analysis(
  data_file = data_file,
  numeric_variables = fruit_traits,
  correlation_variables = fruit_correlation_traits,
  output_dir = file.path("results", "fruit"),
  prefix = "Fruit"
)
