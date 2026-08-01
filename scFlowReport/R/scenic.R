export_scenic_inputs <- function(seurat_obj, config) {
  if (isFALSE(config$analysis$run_scenic_export)) {
    return(invisible(NULL))
  }

  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("Package 'Seurat' is required for SCENIC export.")
  }

  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("Package 'Matrix' is required for SCENIC export.")
  }

  output_dir <- config$project$output_dir
  metadata_dir <- file.path(output_dir, "metadata")
  scenic_table_dir <- file.path(output_dir, "tables", "scenic")
  dir.create(scenic_table_dir, recursive = TRUE, showWarnings = FALSE)

  scenic_root_dir <- file.path(output_dir, "scenic")
  scenic_input_dir <- file.path(scenic_root_dir, "SCENIC_input")
  scenic_output_dir <- file.path(scenic_root_dir, "SCENIC_output")
  scenic_log_dir <- file.path(scenic_root_dir, "logs")
  dir.create(scenic_input_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(scenic_output_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(scenic_log_dir, recursive = TRUE, showWarnings = FALSE)

  meta <- seurat_obj[[]]
  celltype_col <- config$metadata$celltype_col
  assay_name <- config$input$assay
  requested_celltypes <- normalize_requested_celltypes(config$metadata$celltypes)
  scenic_selected <- normalize_requested_celltypes(config$scenic$selected_celltypes)

  selected_celltypes <- requested_celltypes
  if (is.null(selected_celltypes)) {
    selected_celltypes <- sort(unique(as.character(meta[[celltype_col]])))
  }
  if (!is.null(scenic_selected)) {
    selected_celltypes <- intersect(selected_celltypes, scenic_selected)
  }

  min_fraction <- config$scenic$min_pct_cells_expressed %||% 0.01
  manifests <- lapply(selected_celltypes, function(cell_type) {
    export_scenic_for_celltype(
      seurat_obj = seurat_obj,
      config = config,
      cell_type = cell_type,
      scenic_input_dir = scenic_input_dir,
      assay_name = assay_name,
      celltype_col = celltype_col,
      min_fraction = min_fraction
    )
  })

  manifest_df <- do.call(rbind, manifests)
  write_table(manifest_df, file.path(scenic_table_dir, "scenic_export_manifest.tsv"))

  writeLines(
    c(
      paste0("scenic_root_dir: ", scenic_root_dir),
      paste0("scenic_input_dir: ", scenic_input_dir),
      paste0("scenic_output_dir: ", scenic_output_dir),
      paste0("n_celltypes_exported: ", nrow(manifest_df)),
      paste0("min_pct_cells_expressed: ", min_fraction)
    ),
    con = file.path(metadata_dir, "scenic_export_summary.txt")
  )

  invisible(
    list(
      scenic_root_dir = scenic_root_dir,
      scenic_input_dir = scenic_input_dir,
      scenic_output_dir = scenic_output_dir,
      manifest = manifest_df
    )
  )
}

export_scenic_for_celltype <- function(seurat_obj, config, cell_type, scenic_input_dir, assay_name, celltype_col, min_fraction) {
  meta <- seurat_obj[[]]
  keep <- as.character(meta[[celltype_col]]) == cell_type
  cells_keep <- colnames(seurat_obj)[keep]

  subset_obj <- subset(seurat_obj, cells = cells_keep)
  expr <- get_assay_counts(subset_obj, assay_name = assay_name)

  min_cells <- max(1, ceiling(ncol(expr) * min_fraction))
  keep_genes <- Matrix::rowSums(expr > 0) >= min_cells
  expr <- expr[keep_genes, , drop = FALSE]

  safe_cell_type <- sanitize_celltype_name(cell_type)
  out_file <- file.path(scenic_input_dir, paste0(safe_cell_type, "_exprMat.csv"))

  # Export as cells x genes to match the user's existing pySCENIC workflow.
  write_sparse_matrix_csv(Matrix::t(expr), out_file)

  data.frame(
    cell_type = cell_type,
    scenic_cell_type = safe_cell_type,
    n_cells = ncol(expr),
    n_genes = nrow(expr),
    min_cells_threshold = min_cells,
    min_fraction = min_fraction,
    output_file = out_file,
    stringsAsFactors = FALSE
  )
}

get_assay_counts <- function(seurat_obj, assay_name) {
  if (utils::packageVersion("SeuratObject") >= "5.0.0") {
    return(Seurat::GetAssayData(seurat_obj, assay = assay_name, layer = "counts"))
  }

  Seurat::GetAssayData(seurat_obj, assay = assay_name, slot = "counts")
}

sanitize_celltype_name <- function(x) {
  out <- gsub("/", "_", x)
  out <- gsub("[[:space:]]+", "_", out)
  out <- gsub("[^A-Za-z0-9_.-]", "_", out)
  out
}

write_sparse_matrix_csv <- function(expr, out_file) {
  con <- file(out_file, open = "wt")
  on.exit(close(con), add = TRUE)

  header <- c("", colnames(expr))
  writeLines(paste(csv_escape(header), collapse = ","), con = con)

  row_names <- rownames(expr)
  n_rows <- nrow(expr)

  for (i in seq_len(n_rows)) {
    values <- as.vector(expr[i, ])
    row_out <- c(row_names[[i]], format(values, scientific = FALSE, trim = TRUE))
    writeLines(paste(csv_escape(row_out), collapse = ","), con = con)
  }
}

csv_escape <- function(values) {
  values <- as.character(values)
  values[is.na(values)] <- ""
  needs_quote <- grepl('[",\n]', values)
  values <- gsub('"', '""', values, fixed = TRUE)
  values[needs_quote] <- paste0('"', values[needs_quote], '"')
  values
}
