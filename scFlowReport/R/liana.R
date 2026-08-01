run_liana_per_group <- function(seurat_obj, config) {
  if (isFALSE(config$analysis$run_liana)) {
    return(invisible(NULL))
  }

  if (!requireNamespace("liana", quietly = TRUE)) {
    stop("Package 'liana' is required for LIANA analysis.")
  }

  if (!requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    stop("Package 'SingleCellExperiment' is required for LIANA analysis.")
  }

  if (!requireNamespace("scater", quietly = TRUE)) {
    stop("Package 'scater' is required for LIANA analysis.")
  }

  output_dir <- config$project$output_dir
  liana_dir <- file.path(output_dir, "tables", "liana")
  metadata_dir <- file.path(output_dir, "metadata")
  dir.create(liana_dir, recursive = TRUE, showWarnings = FALSE)

  group1 <- as.character(config$comparison$group1)
  group2 <- as.character(config$comparison$group2)

  res_g1 <- run_liana_for_single_group(seurat_obj, config, group_value = group1)
  res_g2 <- run_liana_for_single_group(seurat_obj, config, group_value = group2)

  save_liana_group_outputs(res_g1, file.path(liana_dir, paste0("liana_", sanitize_celltype_name(group1))))
  save_liana_group_outputs(res_g2, file.path(liana_dir, paste0("liana_", sanitize_celltype_name(group2))))

  summary_df <- do.call(rbind, Filter(Negate(is.null), list(
    summarize_liana_run(res_g1, group1),
    summarize_liana_run(res_g2, group2)
  )))

  if (!is.null(summary_df) && nrow(summary_df) > 0) {
    write_table(summary_df, file.path(metadata_dir, "liana_run_summary.tsv"))
  }

  invisible(list(group1 = res_g1, group2 = res_g2, summary = summary_df))
}

run_liana_for_single_group <- function(seurat_obj, config, group_value) {
  group_col <- config$metadata$group_col
  celltype_col <- config$metadata$celltype_col
  assay_name <- config$input$assay
  requested_celltypes <- normalize_requested_celltypes(config$metadata$celltypes)

  seurat_obj <- ensure_liana_normalized_assay(seurat_obj, assay_name = assay_name)
  meta <- seurat_obj[[]]
  keep <- as.character(meta[[group_col]]) == group_value
  if (!is.null(requested_celltypes)) {
    keep <- keep & as.character(meta[[celltype_col]]) %in% requested_celltypes
  }

  subset_obj <- subset(seurat_obj, cells = colnames(seurat_obj)[keep])
  if (ncol(subset_obj) == 0) {
    warning("No cells available for LIANA group: ", group_value)
    return(list(group = group_value, aggregate = NULL))
  }

  Seurat::DefaultAssay(subset_obj) <- assay_name
  verify_liana_normalized_assay(subset_obj, assay_name = assay_name)
  subset_sce <- build_liana_sce(subset_obj, assay_name = assay_name)

  raw_res <- liana::liana_wrap(
    sce = subset_sce,
    idents_col = celltype_col,
    min_cells = config$liana$min_cells,
    verbose = FALSE
  )

  raw_tbl <- as.data.frame(raw_res, stringsAsFactors = FALSE)
  aggregated_res <- liana::liana_aggregate(raw_res)
  aggregate_tbl <- flatten_liana_result(aggregated_res)

  list(group = group_value, raw = raw_tbl, aggregate = aggregate_tbl)
}

ensure_liana_normalized_assay <- function(seurat_obj, assay_name) {
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("Package 'Seurat' is required for LIANA preprocessing.")
  }

  Seurat::DefaultAssay(seurat_obj) <- assay_name

  if (liana_has_normalized_data(seurat_obj, assay_name = assay_name)) {
    return(seurat_obj)
  }

  message("[scFlowReport] LIANA preprocessing: normalized data not found for assay '", assay_name, "'. Running NormalizeData().")
  normalized_obj <- Seurat::NormalizeData(
    object = seurat_obj,
    assay = assay_name,
    normalization.method = "LogNormalize",
    verbose = FALSE
  )

  Seurat::DefaultAssay(normalized_obj) <- assay_name
  normalized_obj
}

liana_has_normalized_data <- function(seurat_obj, assay_name) {
  data_try <- tryCatch(
    Seurat::GetAssayData(seurat_obj, assay = assay_name, slot = "data"),
    error = function(e) NULL
  )

  if (is.null(data_try) || nrow(data_try) == 0 || ncol(data_try) == 0) {
    return(FALSE)
  }

  .values_look_log_normalized(data_try)
}

verify_liana_normalized_assay <- function(seurat_obj, assay_name) {
  if (liana_has_normalized_data(seurat_obj, assay_name = assay_name)) {
    return(invisible(TRUE))
  }

  stop(
    "LIANA preprocessing failed to create normalized data for assay '",
    assay_name,
    "'."
  )
}

build_liana_sce <- function(seurat_obj, assay_name) {
  sce <- Seurat::as.SingleCellExperiment(seurat_obj, assay = assay_name)

  if (!"counts" %in% SummarizedExperiment::assayNames(sce)) {
    stop("LIANA preprocessing failed: SCE object does not contain a 'counts' assay.")
  }

  needs_lognorm <- !"logcounts" %in% SummarizedExperiment::assayNames(sce) ||
    !.values_look_log_normalized(SingleCellExperiment::logcounts(sce))

  if (needs_lognorm) {
    sce <- scater::logNormCounts(sce)
  }

  sce
}

.values_look_log_normalized <- function(mat) {
  sample_vals <- tryCatch({
    if (methods::is(mat, "sparseMatrix")) {
      mat@x
    } else {
      as.numeric(mat)
    }
  }, error = function(e) numeric(0))

  sample_vals <- sample_vals[is.finite(sample_vals)]
  if (length(sample_vals) == 0) {
    return(FALSE)
  }

  sample_vals <- sample_vals[seq_len(min(100, length(sample_vals)))]
  any(round(sample_vals) != sample_vals)
}

flatten_liana_result <- function(x) {
  if (is.null(x)) {
    return(NULL)
  }
  if (inherits(x, "data.frame")) {
    return(x)
  }
  if (is.list(x)) {
    pieces <- lapply(names(x), function(nm) {
      item <- x[[nm]]
      if (inherits(item, "data.frame")) {
        item$liana_method <- nm
        item
      } else {
        NULL
      }
    })
    pieces <- Filter(Negate(is.null), pieces)
    if (length(pieces) == 0) {
      return(NULL)
    }
    if (requireNamespace("dplyr", quietly = TRUE)) {
      return(as.data.frame(dplyr::bind_rows(pieces)))
    }
    return(do.call(rbind, pieces))
  }
  stop("Unsupported LIANA result type: ", paste(class(x), collapse = ", "))
}

standardize_liana_table <- function(raw_tbl, group_value, method_name) {
  if (is.null(raw_tbl) || nrow(raw_tbl) == 0) {
    return(NULL)
  }

  source_col <- detect_first_existing(raw_tbl, c("source", "source_cell", "source.label"))
  target_col <- detect_first_existing(raw_tbl, c("target", "target_cell", "target.label"))
  ligand_col <- detect_first_existing(raw_tbl, c("ligand_complex", "ligand"))
  receptor_col <- detect_first_existing(raw_tbl, c("receptor_complex", "receptor"))
  interaction_col <- detect_optional_column(raw_tbl, c("interaction", "lr"))
  magnitude_col <- detect_optional_column(raw_tbl, c("magnitude_rank", "lr_means", "expr_prod", "scaled_weight"))
  specificity_col <- detect_optional_column(raw_tbl, c("specificity_rank", "cellphone_pvals", "edge_specificity"))
  aggregate_col <- detect_optional_column(raw_tbl, c("rank", "consensus_rank", "aggregate_rank"))
  method_col <- detect_optional_column(raw_tbl, c("liana_method"))

  data.frame(
    condition = group_value,
    source_cell = as.character(raw_tbl[[source_col]]),
    target_cell = as.character(raw_tbl[[target_col]]),
    ligand = as.character(raw_tbl[[ligand_col]]),
    receptor = as.character(raw_tbl[[receptor_col]]),
    interaction = if (!is.null(interaction_col)) as.character(raw_tbl[[interaction_col]]) else paste0(raw_tbl[[ligand_col]], "_", raw_tbl[[receptor_col]]),
    aggregate_rank = if (!is.null(aggregate_col)) raw_tbl[[aggregate_col]] else NA_real_,
    specificity_score = if (!is.null(specificity_col)) raw_tbl[[specificity_col]] else NA_real_,
    magnitude_score = if (!is.null(magnitude_col)) raw_tbl[[magnitude_col]] else NA_real_,
    method = if (!is.null(method_col)) as.character(raw_tbl[[method_col]]) else method_name,
    stringsAsFactors = FALSE
  )
}

save_liana_group_outputs <- function(res, prefix) {
  if (!is.null(res$raw) && nrow(res$raw) > 0) {
    write_table(res$raw, paste0(prefix, "_raw.tsv"))
  }
  if (is.null(res$aggregate) || nrow(res$aggregate) == 0) {
    return(invisible(NULL))
  }
  write_table(res$aggregate, paste0(prefix, "_aggregate.tsv"))
}

summarize_liana_run <- function(res, group_value) {
  if (is.null(res$aggregate) || nrow(res$aggregate) == 0) {
    return(data.frame(
      group = group_value,
      n_interactions = 0,
      n_source_cells = 0,
      n_target_cells = 0,
      stringsAsFactors = FALSE
    ))
  }

  data.frame(
    group = group_value,
    n_interactions = nrow(res$aggregate),
    n_source_cells = length(unique(res$aggregate$source)),
    n_target_cells = length(unique(res$aggregate$target)),
    stringsAsFactors = FALSE
  )
}

detect_optional_column <- function(df, candidates) {
  found <- candidates[candidates %in% colnames(df)]
  if (length(found) == 0) {
    return(NULL)
  }
  found[[1]]
}
