validate_pipeline_inputs <- function(config, repo_root = getwd()) {
  required_top <- c("project", "input", "metadata", "comparison")
  missing_top <- required_top[!required_top %in% names(config)]
  if (length(missing_top) > 0) {
    stop("Config is missing required top-level sections: ", paste(missing_top, collapse = ", "))
  }

  required_project <- c("name", "output_dir", "species")
  required_input <- c("seurat_object", "assay")
  required_metadata <- c("celltype_col", "sample_col", "group_col")
  required_comparison <- c("name", "group1", "group2")

  check_required_fields(config$project, required_project, "project")
  check_required_fields(config$input, required_input, "input")
  check_required_fields(config$metadata, required_metadata, "metadata")
  check_required_fields(config$comparison, required_comparison, "comparison")

  if (!identical(config$input$assay, "RNA")) {
    stop("Current MVP requires input.assay to be 'RNA'.")
  }

  if (!identical(config$project$species, "human")) {
    stop("Current MVP is human-focused and currently requires project.species to be 'human'.")
  }

  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("Package 'Seurat' is required for object validation.")
  }

  seurat_obj <- load_input_seurat_object(config)

  if (!inherits(seurat_obj, "Seurat")) {
    stop("Input file was loaded, but the object is not a Seurat object.")
  }

  validate_seurat_structure(seurat_obj, config)
  validate_metadata_columns(seurat_obj, config)
  validate_requested_celltypes(seurat_obj, config)
  validate_comparison_values(seurat_obj, config)
  validate_deg_eligibility_floor(config)
  validate_pseudobulk_requirements(seurat_obj, config)

  list(
    config = config,
    seurat = seurat_obj,
    repo_root = repo_root
  )
}

load_input_seurat_object <- function(config) {
  seurat_input <- config$input$seurat_object

  if (is_example_pbmc_small_keyword(seurat_input)) {
    return(load_example_pbmc_small_object())
  }

  if (is_example_ifnb_keyword(seurat_input)) {
    return(load_example_ifnb_object())
  }

  if (!file.exists(seurat_input)) {
    stop("Seurat object file does not exist: ", seurat_input)
  }

  readRDS(seurat_input)
}

load_example_pbmc_small_object <- function() {
  if (!"package:Seurat" %in% search()) {
    suppressPackageStartupMessages(require(Seurat))
  }

  data("pbmc_small", package = "Seurat")
  obj <- pbmc_small

  meta <- obj[[]]
  meta$scfr_celltype <- as.character(meta$letter.idents)
  meta$scfr_group <- as.character(meta$groups)

  sample_levels <- paste0("sample_", rep(1:6, length.out = nrow(meta)))
  meta$scfr_sample <- sample_levels

  obj[["scfr_celltype"]] <- meta$scfr_celltype
  obj[["scfr_group"]] <- meta$scfr_group
  obj[["scfr_sample"]] <- meta$scfr_sample

  obj
}

load_example_ifnb_object <- function() {
  if (!requireNamespace("ifnb.SeuratData", quietly = TRUE)) {
    stop("Package 'ifnb.SeuratData' is required to load the built-in ifnb example.")
  }

  data("ifnb", package = "ifnb.SeuratData", envir = environment())
  if (!exists("ifnb", inherits = FALSE)) {
    stop("Failed to load example dataset 'ifnb' from ifnb.SeuratData.")
  }

  get("ifnb", inherits = FALSE)
}

initialize_results_scaffold <- function(config, seurat_obj) {
  output_dir <- config$project$output_dir
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  subdirs <- c(
    "logs",
    "metadata",
    "tables",
    "figures",
    "report",
    "intermediate"
  )
  for (subdir in subdirs) {
    dir.create(file.path(output_dir, subdir), recursive = TRUE, showWarnings = FALSE)
  }

  metadata_summary <- summarize_input_object(seurat_obj, config)
  writeLines(metadata_summary, con = file.path(output_dir, "metadata", "input_summary.txt"))

  if (requireNamespace("yaml", quietly = TRUE)) {
    yaml::write_yaml(config, file.path(output_dir, "metadata", "config.resolved.yaml"))
  }

  writeLines(
    c(
      paste0("pipeline_started=", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
      paste0("comparison_name=", config$comparison$name),
      paste0("group1=", as.character(config$comparison$group1)),
      paste0("group2=", as.character(config$comparison$group2))
    ),
    con = file.path(output_dir, "logs", "run_info.txt")
  )

  utils::capture.output(sessionInfo(), file = file.path(output_dir, "logs", "sessionInfo.txt"))
}

check_required_fields <- function(section, fields, section_name) {
  missing <- fields[vapply(fields, function(field) {
    is.null(section[[field]]) || identical(section[[field]], "")
  }, logical(1))]

  if (length(missing) > 0) {
    stop(
      "Config section '", section_name,
      "' is missing required fields: ",
      paste(missing, collapse = ", ")
    )
  }
}

validate_seurat_structure <- function(seurat_obj, config) {
  assays <- unique(c(Seurat::Assays(seurat_obj), names(seurat_obj@assays)))
  if (!config$input$assay %in% assays) {
    stop(
      "Requested assay '", config$input$assay,
      "' was not found. Available assays: ",
      paste(assays, collapse = ", ")
    )
  }

  reductions <- names(seurat_obj@reductions)
  if (!is.null(config$input$umap_reduction) &&
      nzchar(config$input$umap_reduction) &&
      !config$input$umap_reduction %in% reductions) {
    warning(
      "UMAP reduction '", config$input$umap_reduction,
      "' was not found. Overview UMAP plots may be skipped."
    )
  }
}

validate_metadata_columns <- function(seurat_obj, config) {
  meta <- seurat_obj[[]]
  requested <- unique(stats::na.omit(c(
    config$metadata$celltype_col,
    config$metadata$sample_col,
    config$metadata$group_col,
    config$metadata$subject_col,
    config$metadata$cluster_col
  )))

  missing_cols <- requested[!requested %in% colnames(meta)]
  if (length(missing_cols) > 0) {
    stop("Required metadata columns are missing from the Seurat object: ", paste(missing_cols, collapse = ", "))
  }

  for (field in c("celltype_col", "sample_col", "group_col")) {
    col_name <- config$metadata[[field]]
    values <- meta[[col_name]]
    non_missing <- !is.na(values) & trimws(as.character(values)) != ""
    if (!all(non_missing)) {
      stop("Metadata column '", col_name, "' contains missing or empty values.")
    }
  }
}

validate_requested_celltypes <- function(seurat_obj, config) {
  requested <- normalize_requested_celltypes(config$metadata$celltypes)
  if (is.null(requested)) {
    return(invisible(NULL))
  }

  meta <- seurat_obj[[]]
  celltype_col <- config$metadata$celltype_col
  available <- unique(as.character(meta[[celltype_col]]))
  missing_celltypes <- requested[!requested %in% available]

  if (length(missing_celltypes) > 0) {
    stop(
      "Requested cell types were not found in metadata column '", celltype_col, "': ",
      paste(missing_celltypes, collapse = ", ")
    )
  }
}

validate_comparison_values <- function(seurat_obj, config) {
  meta <- seurat_obj[[]]
  group_col <- config$metadata$group_col
  available <- unique(as.character(meta[[group_col]]))

  wanted <- c(as.character(config$comparison$group1), as.character(config$comparison$group2))
  missing_groups <- wanted[!wanted %in% available]

  if (length(missing_groups) > 0) {
    stop(
      "Comparison group values were not found in metadata column '", group_col, "': ",
      paste(missing_groups, collapse = ", ")
    )
  }

  if (identical(as.character(config$comparison$group1), as.character(config$comparison$group2))) {
    stop("comparison.group1 and comparison.group2 must be different.")
  }
}

validate_pseudobulk_requirements <- function(seurat_obj, config) {
  if (isFALSE(config$analysis$run_pseudobulk)) {
    return(invisible(NULL))
  }

  meta <- seurat_obj[[]]
  group_col <- config$metadata$group_col
  sample_col <- config$metadata$sample_col

  group1 <- as.character(config$comparison$group1)
  group2 <- as.character(config$comparison$group2)
  keep <- as.character(meta[[group_col]]) %in% c(group1, group2)
  subset_meta <- meta[keep, , drop = FALSE]

  sample_counts <- tapply(
    X = as.character(subset_meta[[sample_col]]),
    INDEX = as.character(subset_meta[[group_col]]),
    FUN = function(x) length(unique(x))
  )

  missing_groups <- setdiff(c(group1, group2), names(sample_counts))
  if (length(missing_groups) > 0) {
    warning("Pseudobulk may be unavailable because these groups have no samples after filtering: ",
            paste(missing_groups, collapse = ", "))
    return(invisible(NULL))
  }

  min_samples <- config$pseudobulk$min_samples_per_group %||% 3
  too_small <- names(sample_counts)[sample_counts < min_samples]
  if (length(too_small) > 0) {
    warning(
      "Pseudobulk may skip some or all analyses because these groups have fewer than ",
      min_samples,
      " unique samples: ",
      paste(paste0(too_small, "=", sample_counts[too_small]), collapse = ", ")
    )
  }
}

validate_deg_eligibility_floor <- function(config) {
  min_cells <- config$eligibility$min_cells_per_group_celltype_deg %||% 20
  if (!is.numeric(min_cells) || length(min_cells) != 1 || is.na(min_cells) || min_cells < 1) {
    stop("eligibility.min_cells_per_group_celltype_deg must be a positive number.")
  }
}

summarize_input_object <- function(seurat_obj, config) {
  meta <- seurat_obj[[]]
  group_col <- config$metadata$group_col
  celltype_col <- config$metadata$celltype_col
  sample_col <- config$metadata$sample_col

  requested_celltypes <- normalize_requested_celltypes(config$metadata$celltypes)

  c(
    paste0(
      "input_source: ",
      if (is_example_seurat_keyword(config$input$seurat_object)) {
        as.character(config$input$seurat_object)
      } else {
        config$input$seurat_object
      }
    ),
    paste0("project_name: ", config$project$name),
    paste0("species: ", config$project$species),
    paste0("assay: ", config$input$assay),
    paste0("cells: ", ncol(seurat_obj)),
    paste0("features: ", nrow(seurat_obj)),
    paste0("celltype_col: ", celltype_col),
    paste0(
      "requested_celltypes: ",
      if (is.null(requested_celltypes)) "ALL" else paste(requested_celltypes, collapse = ",")
    ),
    paste0("group_col: ", group_col),
    paste0("sample_col: ", sample_col),
    paste0("n_celltypes: ", length(unique(meta[[celltype_col]]))),
    paste0("n_groups: ", length(unique(meta[[group_col]]))),
    paste0("n_samples: ", length(unique(meta[[sample_col]]))),
    paste0("comparison_name: ", config$comparison$name),
    paste0("group1: ", as.character(config$comparison$group1)),
    paste0("group2: ", as.character(config$comparison$group2))
  )
}

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

normalize_requested_celltypes <- function(x) {
  if (is.null(x)) {
    return(NULL)
  }

  if (length(x) == 1 && is.na(x)) {
    return(NULL)
  }

  values <- trimws(as.character(unlist(x, use.names = FALSE)))
  values <- values[!is.na(values) & values != ""]

  if (length(values) == 0) {
    return(NULL)
  }

  unique(values)
}

is_example_pbmc_small_keyword <- function(x) {
  if (is.null(x) || length(x) == 0) {
    return(FALSE)
  }

  value <- trimws(as.character(x[[1]]))
  value %in% c("example_pbmc_small", "pbmc_small", "example:pbmc_small")
}

is_example_ifnb_keyword <- function(x) {
  if (is.null(x) || length(x) == 0) {
    return(FALSE)
  }

  value <- trimws(as.character(x[[1]]))
  value %in% c("example_ifnb", "ifnb", "example:ifnb")
}
