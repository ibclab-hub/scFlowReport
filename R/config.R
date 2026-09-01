load_config <- function(config_path) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("Package 'yaml' is required to parse config files.")
  }

  if (!file.exists(config_path)) {
    stop("Config file does not exist: ", config_path)
  }

  raw <- yaml::read_yaml(config_path)

  if (is.null(raw) || !is.list(raw)) {
    stop("Config file could not be parsed as a YAML object.")
  }

  defaults <- list(
    input = list(
      assay = "RNA",
      umap_reduction = "umap"
    ),
    metadata = list(
      celltypes = NULL,
      subject_col = NULL,
      cluster_col = NULL
    ),
    project = list(
      species = "human",
      seed = 1234
    ),
    analysis = list(
      run_overview = TRUE,
      run_deg = TRUE,
      run_pseudobulk = TRUE,
      run_deg_enrichment = TRUE,
      run_liana = TRUE,
      run_scenic_export = TRUE,
      run_scenic_import = FALSE,
      run_report = TRUE
    ),
    pseudobulk = list(
      min_cells_per_sample_celltype = 10,
      min_samples_per_group = 3
    ),
    enrichment = list(
      run_gprofiler = TRUE,
      run_fgsea = TRUE,
      organism = "hsapiens",
      sources = NULL,
      min_genes_for_ora = 5,
      min_ranked_genes_for_fgsea = 20,
      fgsea_collection = "H",
      fgsea_subcollection = NULL,
      fgsea_min_size = 15,
      fgsea_max_size = 500,
      fgsea_eps = 1e-10
    ),
    scenic = list(
      min_pct_cells_expressed = 0.01,
      selected_celltypes = NULL,
      n_workers = 4,
      subsample_cells = 0,
      diff_auc_threshold = 0.03,
      diff_adjusted_p_threshold = 0.05,
      enrichment_top_n_targets_per_regulon = 200,
      enrichment_importance_quantile = 0.9
    ),
    liana = list(
      method = "natmi",
      resource = "Consensus",
      min_cells = 10
    ),
    eligibility = list(
      min_cells_per_group_celltype_deg = 20
    )
  )

  config <- merge_config(defaults, raw)
  config <- apply_analysis_aliases(config, raw)
  config <- normalize_config_paths(config)

  config
}

merge_config <- function(defaults, overrides) {
  if (is.null(defaults)) {
    return(overrides)
  }

  if (is.null(overrides)) {
    return(defaults)
  }

  if (!is.list(defaults) || !is.list(overrides)) {
    return(overrides)
  }

  out <- defaults
  for (nm in names(overrides)) {
    out[[nm]] <- merge_config(defaults[[nm]], overrides[[nm]])
  }
  out
}

apply_analysis_aliases <- function(config, raw) {
  raw_analysis <- raw$analysis
  if (is.null(raw_analysis) || !is.list(raw_analysis)) {
    return(config)
  }

  if (!is.null(raw_analysis$run_scenic)) {
    run_scenic_value <- isTRUE(raw_analysis$run_scenic)
    if (is.null(raw_analysis$run_scenic_export)) {
      config$analysis$run_scenic_export <- run_scenic_value
    }
    if (is.null(raw_analysis$run_scenic_import)) {
      config$analysis$run_scenic_import <- FALSE
    }
  }

  config
}

normalize_config_paths <- function(config) {
  if (!is.null(config$project$output_dir)) {
    config$project$output_dir <- normalizePath(
      config$project$output_dir,
      winslash = "/",
      mustWork = FALSE
    )
  }

  if (!is.null(config$input$seurat_object) &&
      !is_example_seurat_keyword(config$input$seurat_object)) {
    config$input$seurat_object <- normalizePath(
      config$input$seurat_object,
      winslash = "/",
      mustWork = FALSE
    )
  }

  scenic_paths <- c("db_dir")
  if (!is.null(config$scenic) && is.list(config$scenic)) {
    for (field in scenic_paths) {
      if (!is.null(config$scenic[[field]]) && nzchar(config$scenic[[field]])) {
        config$scenic[[field]] <- normalizePath(
          config$scenic[[field]],
          winslash = "/",
          mustWork = FALSE
        )
      }
    }
  }

  if (!is.null(config$enrichment) && is.list(config$enrichment) &&
      !is.null(config$enrichment$custom_gmt_path) &&
      nzchar(config$enrichment$custom_gmt_path)) {
    config$enrichment$custom_gmt_path <- normalizePath(
      config$enrichment$custom_gmt_path,
      winslash = "/",
      mustWork = FALSE
    )
  }

  config
}

is_example_seurat_keyword <- function(x) {
  if (is.null(x) || length(x) == 0) {
    return(FALSE)
  }

  value <- trimws(as.character(x[[1]]))
  value %in% c(
    "example_pbmc_small", "pbmc_small", "example:pbmc_small",
    "example_ifnb", "ifnb", "example:ifnb"
  )
}
