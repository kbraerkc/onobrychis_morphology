# Shared functions for Onobrychis morphology analyses
# Method: species means -> mean imputation (where needed) -> z-score scaling
# -> PCA / hierarchical clustering / cluster-number diagnostics.

required_packages <- c(
  "readxl", "dplyr", "tidyr", "janitor", "ggplot2", "GGally",
  "ggrepel", "factoextra", "cluster", "dendextend", "gridExtra"
)

check_packages <- function(packages = required_packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop(
      "Install the following packages before running: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
}

clean_numeric_columns <- function(data, variables) {
  missing_vars <- setdiff(variables, names(data))
  if (length(missing_vars)) {
    stop(
      "These expected columns were not found after janitor::clean_names(): ",
      paste(missing_vars, collapse = ", "),
      call. = FALSE
    )
  }

  data |>
    dplyr::mutate(
      dplyr::across(
        dplyr::all_of(variables),
        \(x) {
          x <- as.character(x)
          x[x %in% c("", ".", "-", "NA", "Na", "na",
                     "not determined", "Not Determined")] <- NA
          suppressWarnings(as.numeric(x))
        }
      )
    )
}

make_species_matrix <- function(data, variables, species_col = "species_name") {
  if (!species_col %in% names(data)) {
    stop("Species column '", species_col, "' was not found.", call. = FALSE)
  }

  species_means <- data |>
    dplyr::group_by(.data[[species_col]]) |>
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(variables),
        \(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
      ),
      .groups = "drop"
    )

  names(species_means)[names(species_means) == species_col] <- "Species"

  x <- as.data.frame(species_means[, variables, drop = FALSE])
  rownames(x) <- species_means$Species

  # Remove traits that are entirely missing before imputation.
  has_data <- vapply(x, \(z) any(is.finite(z)), logical(1))
  x <- x[, has_data, drop = FALSE]

  if (!ncol(x)) {
    stop("No usable numeric traits remain after cleaning.", call. = FALSE)
  }

  # Mean-impute missing species means, trait by trait.
  x[] <- lapply(x, \(z) {
    z[!is.finite(z)] <- NA_real_
    if (all(is.na(z))) return(z)
    z[is.na(z)] <- mean(z, na.rm = TRUE)
    z
  })

  # Remove zero / near-zero variance traits.
  trait_variances <- vapply(x, stats::var, numeric(1))
  keep <- is.finite(trait_variances) & trait_variances > 1e-8
  x <- x[, keep, drop = FALSE]

  if (ncol(x) < 2) {
    stop("Fewer than two variable traits remain; PCA/clustering cannot proceed.",
         call. = FALSE)
  }
  if (nrow(x) < 3) {
    stop("At least three species are required for this workflow.",
         call. = FALSE)
  }

  list(species_means = species_means, matrix = x)
}

make_scaled_matrix <- function(x) {
  scaled <- scale(x, center = TRUE, scale = TRUE)
  if (any(!is.finite(scaled))) {
    stop("Non-finite values remain after z-score standardization.",
         call. = FALSE)
  }
  scaled
}

save_correlation_and_aic <- function(data, correlation_variables, output_dir,
                                     prefix) {
  available <- intersect(correlation_variables, names(data))
  if (length(available) < 2) {
    warning("Fewer than two correlation variables are available; skipping correlation/AIC.")
    return(invisible(NULL))
  }

  plot_data <- data |>
    dplyr::select(dplyr::all_of(available)) |>
    tidyr::drop_na()

  if (nrow(plot_data) < 3) {
    warning("Fewer than three complete observations; skipping correlation/AIC.")
    return(invisible(NULL))
  }

  pair_plot <- GGally::ggpairs(
    plot_data,
    upper = list(continuous = GGally::wrap("cor", size = 2.8, stars = TRUE)),
    lower = list(continuous = GGally::wrap("smooth", method = "lm",
                                           formula = y ~ x)),
    diag = list(continuous = GGally::wrap("densityDiag"))
  ) +
    ggplot2::theme_bw() +
    ggplot2::theme(panel.grid = ggplot2::element_blank())

  ggplot2::ggsave(
    file.path(output_dir, paste0(prefix, "_Correlation.png")),
    pair_plot, width = 14, height = 11, dpi = 600
  )

  # Compare linear, logarithmic (only if x > 0), and quadratic models.
  aic_results <- list()
  for (i in seq_len(length(available) - 1)) {
    for (j in (i + 1):length(available)) {
      pair <- stats::na.omit(data.frame(
        x = data[[available[i]]],
        y = data[[available[j]]]
      ))
      if (nrow(pair) < 4 || length(unique(pair$x)) < 2 ||
          length(unique(pair$y)) < 2) next

      fit_linear <- try(stats::lm(y ~ x, data = pair), silent = TRUE)
      fit_quad <- try(stats::lm(y ~ x + I(x^2), data = pair), silent = TRUE)

      aic_linear <- if (inherits(fit_linear, "try-error")) Inf else AIC(fit_linear)
      aic_quad <- if (inherits(fit_quad, "try-error")) Inf else AIC(fit_quad)
      aic_log <- Inf

      if (all(pair$x > 0)) {
        fit_log <- try(stats::lm(y ~ log(x), data = pair), silent = TRUE)
        if (!inherits(fit_log, "try-error")) aic_log <- AIC(fit_log)
      }

      aics <- c(Linear = aic_linear, Log = aic_log, Quadratic = aic_quad)
      best <- names(which.min(aics))

      aic_results[[length(aic_results) + 1]] <- data.frame(
        Variable_X = available[i],
        Variable_Y = available[j],
        AIC_Linear = unname(aic_linear),
        AIC_Log = if (is.finite(aic_log)) unname(aic_log) else NA_real_,
        AIC_Quadratic = unname(aic_quad),
        Best_Model = best
      )
    }
  }

  if (length(aic_results)) {
    utils::write.csv(
      dplyr::bind_rows(aic_results),
      file.path(output_dir, paste0(prefix, "_AIC_model_comparison.csv")),
      row.names = FALSE
    )
  }
}

save_pca_outputs <- function(scaled_matrix, species_means, taxonomy,
                              output_dir, prefix) {
  pca <- stats::prcomp(scaled_matrix, center = FALSE, scale. = FALSE)
  scores <- as.data.frame(pca$x)
  scores$Species <- rownames(scores)

  if (!is.null(taxonomy) && "species_name" %in% names(taxonomy)) {
    tax <- taxonomy |>
      dplyr::distinct(species_name, .keep_all = TRUE)
    scores <- scores |>
      dplyr::left_join(
        tax,
        by = c("Species" = "species_name")
      )
  }

  variance <- (pca$sdev^2) / sum(pca$sdev^2)
  utils::write.csv(
    data.frame(PC = paste0("PC", seq_along(variance)),
               Proportion = variance,
               Cumulative = cumsum(variance)),
    file.path(output_dir, paste0(prefix, "_PCA_variance.csv")),
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(Species = rownames(pca$rotation), pca$rotation,
               check.names = FALSE),
    file.path(output_dir, paste0(prefix, "_PCA_loadings.csv")),
    row.names = FALSE
  )
  utils::write.csv(
    scores,
    file.path(output_dir, paste0(prefix, "_PCA_scores_and_taxonomy.csv")),
    row.names = FALSE
  )

  if (ncol(scores) >= 3) {
    xlab <- sprintf("PC1 (%.1f%%)", variance[1] * 100)
    ylab <- sprintf("PC2 (%.1f%%)", variance[2] * 100)

    for (group_var in c("subgenus", "section")) {
      if (group_var %in% names(scores)) {
        p <- ggplot2::ggplot(
          scores,
          ggplot2::aes(x = PC1, y = PC2, colour = .data[[group_var]])
        ) +
          ggplot2::geom_point(size = 3, na.rm = TRUE) +
          ggrepel::geom_text_repel(
            ggplot2::aes(label = Species), size = 2.8,
            max.overlaps = 50, show.legend = FALSE
          ) +
          ggplot2::labs(
            title = paste("PCA of", prefix, "morphological traits by",
                          tools::toTitleCase(group_var)),
            x = xlab, y = ylab, colour = tools::toTitleCase(group_var)
          ) +
          ggplot2::theme_bw() +
          ggplot2::theme(panel.grid = ggplot2::element_blank())

        ggplot2::ggsave(
          file.path(output_dir, paste0(prefix, "_PCA_", tools::toTitleCase(group_var), ".png")),
          p, width = 10, height = 7, dpi = 600
        )
      }
    }
  }

  invisible(pca)
}

save_dendrograms <- function(scaled_matrix, taxonomy, output_dir, prefix) {
  distance <- stats::dist(scaled_matrix, method = "euclidean")
  methods <- c(Ward_D2 = "ward.D2", UPGMA = "average")

  for (method_name in names(methods)) {
    hc <- stats::hclust(distance, method = methods[[method_name]])
    dend <- as.dendrogram(hc)

    for (group_var in c("subgenus", "section")) {
      if (!is.null(taxonomy) &&
          all(c("species_name", group_var) %in% names(taxonomy))) {
        tax <- taxonomy |>
          dplyr::distinct(species_name, .keep_all = TRUE)
        group_values <- tax[[group_var]][
          match(labels(dend), tax$species_name)
        ]
        group_values <- as.character(group_values)
        group_values[is.na(group_values)] <- "Unknown"
        levels_group <- unique(group_values)
        palette <- stats::setNames(
          grDevices::hcl.colors(length(levels_group), palette = "Dark 3"),
          levels_group
        )
        dendextend::labels_colors(dend) <- unname(palette[group_values])
      }

      grDevices::png(
        file.path(output_dir, paste0(prefix, "_Dendrogram_",
                                     method_name, "_", group_var, ".png")),
        width = 3000, height = 2000, res = 300
      )
      graphics::plot(
        dend,
        main = paste(prefix, "hierarchical clustering -",
                     method_name, "-", tools::toTitleCase(group_var)),
        ylab = "Euclidean distance"
      )
      grDevices::dev.off()
    }
    utils::write.csv(
      data.frame(Species = hc$labels, Cluster_order = seq_along(hc$order),
                 Dendrogram_order = hc$labels[hc$order]),
      file.path(output_dir, paste0(prefix, "_", method_name, "_order.csv")),
      row.names = FALSE
    )
  }
}

save_cluster_diagnostics <- function(scaled_matrix, output_dir, prefix) {
  n <- nrow(scaled_matrix)
  k_max <- min(10, n - 1)
  if (k_max < 2) {
    warning("Not enough species for cluster-number diagnostics.")
    return(invisible(NULL))
  }

  set.seed(123)
  p_elbow <- factoextra::fviz_nbclust(
    scaled_matrix, stats::kmeans, method = "wss",
    k.max = k_max, nstart = 25
  ) + ggplot2::labs(title = "(A) Elbow method")

  p_silhouette <- factoextra::fviz_nbclust(
    scaled_matrix, stats::kmeans, method = "silhouette",
    k.max = k_max, nstart = 25
  ) + ggplot2::labs(title = "(B) Silhouette method")

  set.seed(123)
  gap <- cluster::clusGap(
    scaled_matrix,
    FUNcluster = function(x, k) stats::kmeans(x, centers = k, nstart = 25),
    K.max = k_max,
    B = 50
  )
  p_gap <- factoextra::fviz_gap_stat(gap) +
    ggplot2::labs(title = "(C) Gap statistic")

  combined <- gridExtra::arrangeGrob(
    p_elbow, p_silhouette, p_gap, ncol = 3
  )
  ggplot2::ggsave(
    file.path(output_dir, paste0(prefix, "_Cluster_number_diagnostics.png")),
    combined, width = 16, height = 5.5, dpi = 600
  )

  utils::write.csv(
    as.data.frame(gap$Tab),
    file.path(output_dir, paste0(prefix, "_Gap_statistic.csv"))
  )
}

run_morphology_analysis <- function(data_file, numeric_variables,
                                    correlation_variables = numeric_variables,
                                    output_dir = "results",
                                    prefix = "Morphology") {
  check_packages()
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  measurements <- readxl::read_excel(data_file, sheet = 1) |>
    janitor::clean_names()
  taxonomy <- readxl::read_excel(data_file, sheet = 2) |>
    janitor::clean_names()

  measurements <- clean_numeric_columns(
    measurements,
    unique(c(numeric_variables, correlation_variables))
  )

  # Correlation and pairwise model comparisons use individual-level records.
  save_correlation_and_aic(
    measurements, correlation_variables, output_dir, prefix
  )

  # PCA and clustering use species means, followed by z-score standardization.
  prepared <- make_species_matrix(measurements, numeric_variables)
  species_matrix <- prepared$matrix
  scaled_matrix <- make_scaled_matrix(species_matrix)

  utils::write.csv(
    data.frame(Species = rownames(species_matrix), species_matrix,
               check.names = FALSE),
    file.path(output_dir, paste0(prefix, "_species_means.csv")),
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(Species = rownames(scaled_matrix), scaled_matrix,
               check.names = FALSE),
    file.path(output_dir, paste0(prefix, "_species_means_zscore.csv")),
    row.names = FALSE
  )

  save_pca_outputs(
    scaled_matrix, prepared$species_means, taxonomy, output_dir, prefix
  )
  save_dendrograms(scaled_matrix, taxonomy, output_dir, prefix)
  save_cluster_diagnostics(scaled_matrix, output_dir, prefix)

  message("Completed workflow for: ", prefix)
  message("Outputs saved in: ", normalizePath(output_dir, winslash = "/",
                                               mustWork = FALSE))
  invisible(list(species_means = species_matrix,
                 scaled_matrix = scaled_matrix,
                 taxonomy = taxonomy))
}
