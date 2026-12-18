# ============================================================
# Onobrychis leaflet morphology
# Correlation + AIC model comparison + PCA + clustering
# ============================================================

source(file.path("R", "analysis_functions.R"))

# Excel workbook:
#   Sheet 1 = individual leaflet measurements
#   Sheet 2 = taxonomy (species_name, subgenus, section)
data_file <- file.path("data", "leafanaliz.xlsx")

# Eight continuous leaflet traits used in correlation, PCA and clustering.
leaflet_traits <- c(
  "circ", "ar", "round", "solidity",
  "area_mm2", "perim_mm", "length_mm", "width_mm"
)

# Categorical descriptors (leaflet shape, apex, base, indumentum etc.)
# are intentionally not mixed into this numeric-only workflow.
run_morphology_analysis(
  data_file = data_file,
  numeric_variables = leaflet_traits,
  correlation_variables = leaflet_traits,
  output_dir = file.path("results", "leaflet"),
  prefix = "Leaflet"
)
