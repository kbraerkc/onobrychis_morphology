# ============================================================
# Onobrychis combined leaf + fruit morphology
# Optional integrated analysis using 17 continuous/count traits
# ============================================================

source(file.path("R", "analysis_functions.R"))

# Excel workbook:
#   Sheet 1 = measurements
#   Sheet 2 = taxonomy
data_file <- file.path("data", "leaf-fruit.xlsx")

combined_traits <- c(
  "circ_leaflet", "ar_leaflet", "round_leaflet", "solidity_leaflet",
  "area_leaflet", "perim_leaflet", "length_leaflet", "width_leaflet",
  "circ_fruit", "ar_fruit", "round_fruit", "solidity_fruit",
  "area_fruit", "perim_fruit", "length_fruit", "width_fruit",
  "fruit_spine_number"
)

run_morphology_analysis(
  data_file = data_file,
  numeric_variables = combined_traits,
  correlation_variables = combined_traits,
  output_dir = file.path("results", "combined"),
  prefix = "Combined_leaf_fruit"
)
