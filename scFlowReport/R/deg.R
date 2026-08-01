run_deg_findmarkers <- function(seurat_obj, config) {
  if (isFALSE(config$analysis$run_deg)) {
    return(invisible(NULL))
  }

  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("Package 'Seurat' is required for DEG analysis.")
  }

  output_dir <- config$project$output_dir
  tables_dir <- file.path(output_dir, "tables")
  metadata_dir <- file.path(output_dir, "metadata")
  eligibility_path <- file.path(tables_dir, "celltype_eligibility.tsv")

  if (!file.exists(eligibility_path)) {
    stop("Eligibility table not found: ", eligibility_path)
  }

  eligibility <- utils::read.table(
    eligibility_path,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    quote = ""
  )

  deg_dir <- file.path(tables_dir, "deg")
  dir.create(deg_dir, recursive = TRUE, showWarnings = FALSE)

  results <- lapply(seq_len(nrow(eligibility)), function(i) {
    run_deg_for_celltype(
      seurat_obj = seurat_obj,
      config = config,
      eligibility_row = eligibility[i, , drop = FALSE]
    )
  })

  result_rows <- do.call(rbind, lapply(results, `[[`, "result"))
  skip_rows <- do.call(rbind, lapply(results, `[[`, "skip"))

  full_results <- do.call(rbind, Filter(Negate(is.null), lapply(results, `[[`, "deg_table")))

  filtered_results <- NULL
  if (!is.null(full_results) && nrow(full_results) > 0) {
    filtered_results <- filter_deg_table(full_results, config)
  }

  write_table(result_rows, file.path(metadata_dir, "deg_run_summary.tsv"))
  write_table(skip_rows, file.path(metadata_dir, "deg_skipped_celltypes.tsv"))

  if (!is.null(full_results) && nrow(full_results) > 0) {
    write_table(full_results, file.path(deg_dir, "deg_full.tsv"))
  }

  if (!is.null(filtered_results) && nrow(filtered_results) > 0) {
    write_table(filtered_results, file.path(deg_dir, "deg_filtered.tsv"))
  }

  invisible(
    list(
      summary = result_rows,
      skipped = skip_rows,
      full = full_results,
      filtered = filtered_results
    )
  )
}

run_deg_for_celltype <- function(seurat_obj, config, eligibility_row) {
  group_col <- config$metadata$group_col
  celltype_col <- config$metadata$celltype_col
  group1 <- as.character(config$comparison$group1)
  group2 <- as.character(config$comparison$group2)
  cell_type <- eligibility_row$cell_type[[1]]
  requested_celltypes <- normalize_requested_celltypes(config$metadata$celltypes)

  if (!is.null(requested_celltypes) && !cell_type %in% requested_celltypes) {
    return(list(
      result = data.frame(
        cell_type = cell_type,
        status = "skipped",
        reason = "not selected in metadata.celltypes",
        n_markers = 0,
        stringsAsFactors = FALSE
      ),
      skip = data.frame(
        cell_type = cell_type,
        module = "deg_findmarkers",
        reason = "not selected in metadata.celltypes",
        stringsAsFactors = FALSE
      ),
      deg_table = NULL
    ))
  }

  if (!isTRUE(eligibility_row$deg_eligible[[1]])) {
    return(list(
      result = data.frame(
        cell_type = cell_type,
        status = "skipped",
        reason = eligibility_row$deg_reason[[1]],
        n_markers = 0,
        stringsAsFactors = FALSE
      ),
      skip = data.frame(
        cell_type = cell_type,
        module = "deg_findmarkers",
        reason = eligibility_row$deg_reason[[1]],
        stringsAsFactors = FALSE
      ),
      deg_table = NULL
    ))
  }

  meta <- seurat_obj[[]]
  keep <- as.character(meta[[celltype_col]]) == cell_type &
    as.character(meta[[group_col]]) %in% c(group1, group2)

  subset_obj <- subset(seurat_obj, cells = colnames(seurat_obj)[keep])
  subset_obj[[group_col]] <- as.character(subset_obj[[group_col]][, 1])
  Seurat::Idents(subset_obj) <- subset_obj[[group_col]][, 1]

  markers <- Seurat::FindMarkers(
    object = subset_obj,
    ident.1 = group1,
    ident.2 = group2,
    assay = config$input$assay,
    min.pct = config$deg$min_pct,
    logfc.threshold = 0
  )

  markers$gene <- rownames(markers)
  markers$analysis <- "deg_findmarkers"
  markers$comparison <- config$comparison$name
  markers$cell_type <- cell_type
  markers$group1 <- group1
  markers$group2 <- group2
  markers$method <- "Seurat::FindMarkers"

  standardized <- standardize_deg_columns(markers, config)

  list(
    result = data.frame(
      cell_type = cell_type,
      status = "completed",
      reason = "completed",
      n_markers = nrow(standardized),
      stringsAsFactors = FALSE
    ),
    skip = data.frame(
      cell_type = cell_type,
      module = "deg_findmarkers",
      reason = "not_skipped",
      stringsAsFactors = FALSE
    ),
    deg_table = standardized
  )
}

standardize_deg_columns <- function(markers, config) {
  logfc_col <- detect_first_existing(markers, c("avg_log2FC", "avg_logFC"))
  padj_col <- detect_first_existing(markers, c("p_val_adj"))
  pval_col <- detect_first_existing(markers, c("p_val"))
  pct1_col <- detect_first_existing(markers, c("pct.1"))
  pct2_col <- detect_first_existing(markers, c("pct.2"))

  out <- data.frame(
    analysis = markers$analysis,
    comparison = markers$comparison,
    cell_type = markers$cell_type,
    group1 = markers$group1,
    group2 = markers$group2,
    gene = markers$gene,
    log2FC = markers[[logfc_col]],
    p_value = markers[[pval_col]],
    adjusted_p_value = markers[[padj_col]],
    pct_group1 = markers[[pct1_col]],
    pct_group2 = markers[[pct2_col]],
    direction = ifelse(markers[[logfc_col]] >= 0, "up_in_group1", "up_in_group2"),
    method = markers$method,
    stringsAsFactors = FALSE
  )

  out
}

filter_deg_table <- function(deg_table, config) {
  keep <- abs(deg_table$log2FC) >= config$deg$log2fc_threshold &
    deg_table$adjusted_p_value <= config$deg$adjusted_p_threshold

  deg_table[keep, , drop = FALSE]
}

detect_first_existing <- function(df, candidates) {
  found <- candidates[candidates %in% colnames(df)]
  if (length(found) == 0) {
    stop("Could not find any of the expected columns: ", paste(candidates, collapse = ", "))
  }
  found[[1]]
}
