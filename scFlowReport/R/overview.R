generate_overview_outputs <- function(seurat_obj, config) {
  if (isFALSE(config$analysis$run_overview)) {
    return(invisible(NULL))
  }

  output_dir <- config$project$output_dir
  tables_dir <- file.path(output_dir, "tables")
  metadata_dir <- file.path(output_dir, "metadata")
  figure_dir <- file.path(output_dir, "figures", "overviewUMAP")
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  meta <- seurat_obj[[]]
  group_col <- config$metadata$group_col
  sample_col <- config$metadata$sample_col
  celltype_col <- config$metadata$celltype_col
  group1 <- as.character(config$comparison$group1)
  group2 <- as.character(config$comparison$group2)
  requested_celltypes <- normalize_requested_celltypes(config$metadata$celltypes)

  comparison_meta <- meta[as.character(meta[[group_col]]) %in% c(group1, group2), , drop = FALSE]
  if (!is.null(requested_celltypes)) {
    comparison_meta <- comparison_meta[
      as.character(comparison_meta[[celltype_col]]) %in% requested_celltypes,
      ,
      drop = FALSE
    ]
  }

  project_summary <- build_project_summary(seurat_obj, comparison_meta, config)
  write_table(project_summary, file.path(metadata_dir, "project_summary.tsv"))

  counts_by_group <- count_by_single_column(comparison_meta, group_col, "group")
  write_table(counts_by_group, file.path(tables_dir, "cell_counts_by_group.tsv"))

  counts_by_celltype <- count_by_single_column(comparison_meta, celltype_col, "cell_type")
  write_table(counts_by_celltype, file.path(tables_dir, "cell_counts_by_celltype.tsv"))

  counts_by_sample_group_celltype <- count_by_sample_group_celltype(
    comparison_meta = comparison_meta,
    sample_col = sample_col,
    group_col = group_col,
    celltype_col = celltype_col
  )
  write_table(
    counts_by_sample_group_celltype,
    file.path(tables_dir, "cell_counts_by_sample_group_celltype.tsv")
  )

  eligibility <- build_celltype_eligibility(
    comparison_meta = comparison_meta,
    config = config
  )
  write_table(eligibility, file.path(tables_dir, "celltype_eligibility.tsv"))

  umap_files <- generate_overview_umap_plots(
    seurat_obj = seurat_obj,
    comparison_meta = comparison_meta,
    config = config,
    output_dir = figure_dir
  )

  invisible(
    list(
      project_summary = project_summary,
      counts_by_group = counts_by_group,
      counts_by_celltype = counts_by_celltype,
      counts_by_sample_group_celltype = counts_by_sample_group_celltype,
      eligibility = eligibility,
      umap_files = umap_files
    )
  )
}

build_project_summary <- function(seurat_obj, comparison_meta, config) {
  requested_celltypes <- normalize_requested_celltypes(config$metadata$celltypes)
  data.frame(
    project_name = config$project$name,
    species = config$project$species,
    assay = config$input$assay,
    seurat_cells_total = ncol(seurat_obj),
    seurat_features_total = nrow(seurat_obj),
    comparison_name = config$comparison$name,
    comparison_cells_total = nrow(comparison_meta),
    celltype_scope = if (is.null(requested_celltypes)) "ALL" else paste(requested_celltypes, collapse = ","),
    n_groups_in_comparison = length(unique(as.character(comparison_meta[[config$metadata$group_col]]))),
    n_celltypes_in_comparison = length(unique(as.character(comparison_meta[[config$metadata$celltype_col]]))),
    n_samples_in_comparison = length(unique(as.character(comparison_meta[[config$metadata$sample_col]]))),
    stringsAsFactors = FALSE
  )
}

count_by_single_column <- function(meta, col_name, output_name) {
  values <- as.character(meta[[col_name]])
  counts <- as.data.frame(table(values), stringsAsFactors = FALSE)
  colnames(counts) <- c(output_name, "n_cells")
  counts[order(counts$n_cells, decreasing = TRUE), , drop = FALSE]
}

count_by_sample_group_celltype <- function(comparison_meta, sample_col, group_col, celltype_col) {
  out <- as.data.frame(
    table(
      sample = as.character(comparison_meta[[sample_col]]),
      group = as.character(comparison_meta[[group_col]]),
      cell_type = as.character(comparison_meta[[celltype_col]])
    ),
    stringsAsFactors = FALSE
  )

  colnames(out)[4] <- "n_cells"
  out <- out[out$n_cells > 0, , drop = FALSE]
  out[order(out$cell_type, out$group, out$sample), , drop = FALSE]
}

build_celltype_eligibility <- function(comparison_meta, config) {
  group_col <- config$metadata$group_col
  sample_col <- config$metadata$sample_col
  celltype_col <- config$metadata$celltype_col
  group1 <- as.character(config$comparison$group1)
  group2 <- as.character(config$comparison$group2)

  min_deg_cells <- config$eligibility$min_cells_per_group_celltype_deg %||% 20
  min_pb_samples <- config$pseudobulk$min_samples_per_group %||% 3
  min_pb_cells <- config$pseudobulk$min_cells_per_sample_celltype %||% 10

  celltypes <- sort(unique(as.character(comparison_meta[[celltype_col]])))

  rows <- lapply(celltypes, function(celltype) {
    sub <- comparison_meta[as.character(comparison_meta[[celltype_col]]) == celltype, , drop = FALSE]

    n_cells_group1 <- sum(as.character(sub[[group_col]]) == group1)
    n_cells_group2 <- sum(as.character(sub[[group_col]]) == group2)

    sub_g1 <- sub[as.character(sub[[group_col]]) == group1, , drop = FALSE]
    sub_g2 <- sub[as.character(sub[[group_col]]) == group2, , drop = FALSE]

    sample_counts_g1 <- table(as.character(sub_g1[[sample_col]]))
    sample_counts_g2 <- table(as.character(sub_g2[[sample_col]]))

    n_samples_group1 <- sum(sample_counts_g1 >= min_pb_cells)
    n_samples_group2 <- sum(sample_counts_g2 >= min_pb_cells)

    deg_eligible <- n_cells_group1 >= min_deg_cells && n_cells_group2 >= min_deg_cells
    pseudobulk_eligible <- n_samples_group1 >= min_pb_samples && n_samples_group2 >= min_pb_samples

    deg_reason <- if (deg_eligible) {
      "eligible"
    } else {
      paste(
        c(
          if (n_cells_group1 < min_deg_cells) {
            paste0(group1, ": ", n_cells_group1, " cells < ", min_deg_cells)
          },
          if (n_cells_group2 < min_deg_cells) {
            paste0(group2, ": ", n_cells_group2, " cells < ", min_deg_cells)
          }
        ),
        collapse = "; "
      )
    }

    pseudobulk_reason <- if (pseudobulk_eligible) {
      "eligible"
    } else {
      paste(
        c(
          if (n_samples_group1 < min_pb_samples) {
            paste0(
              group1, ": ", n_samples_group1,
              " samples with >= ", min_pb_cells, " cells < ", min_pb_samples
            )
          },
          if (n_samples_group2 < min_pb_samples) {
            paste0(
              group2, ": ", n_samples_group2,
              " samples with >= ", min_pb_cells, " cells < ", min_pb_samples
            )
          }
        ),
        collapse = "; "
      )
    }

    data.frame(
      cell_type = celltype,
      n_cells_group1 = n_cells_group1,
      n_cells_group2 = n_cells_group2,
      n_samples_group1 = n_samples_group1,
      n_samples_group2 = n_samples_group2,
      deg_eligible = deg_eligible,
      pseudobulk_eligible = pseudobulk_eligible,
      deg_reason = deg_reason,
      pseudobulk_reason = pseudobulk_reason,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  out[order(out$cell_type), , drop = FALSE]
}

generate_overview_umap_plots <- function(seurat_obj, comparison_meta, config, output_dir) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    warning("Package 'ggplot2' not available. Skipping overview UMAP plots.")
    return(character(0))
  }

  reduction_name <- config$input$umap_reduction %||% "umap"
  reductions <- names(seurat_obj@reductions)
  if (!reduction_name %in% reductions) {
    return(character(0))
  }

  embed <- as.data.frame(Seurat::Embeddings(seurat_obj, reduction = reduction_name))
  if (nrow(embed) == 0 || ncol(embed) < 2) {
    return(character(0))
  }

  embed$cell_id <- rownames(embed)
  comparison_cells <- rownames(comparison_meta)
  plot_df <- embed[embed$cell_id %in% comparison_cells, , drop = FALSE]
  if (nrow(plot_df) == 0) {
    return(character(0))
  }

  plot_df <- merge(
    plot_df,
    cbind(cell_id = rownames(comparison_meta), comparison_meta, stringsAsFactors = FALSE),
    by = "cell_id",
    all.x = TRUE,
    sort = FALSE
  )

  dim1 <- colnames(embed)[1]
  dim2 <- colnames(embed)[2]

  files <- character(0)
  celltype_file <- file.path(output_dir, "umap_by_celltype.png")
  group_file <- file.path(output_dir, "umap_by_group.png")

  plot_overview_umap(
    plot_df = plot_df,
    x_col = dim1,
    y_col = dim2,
    color_col = config$metadata$celltype_col,
    title = "UMAP colored by cell type",
    output_path = celltype_file
  )
  files <- c(files, celltype_file)

  plot_overview_umap(
    plot_df = plot_df,
    x_col = dim1,
    y_col = dim2,
    color_col = config$metadata$group_col,
    title = "UMAP colored by group",
    output_path = group_file
  )
  files <- c(files, group_file)

  files
}

plot_overview_umap <- function(plot_df, x_col, y_col, color_col, title, output_path) {
  values <- as.character(plot_df[[color_col]])
  plot_df[[color_col]] <- factor(values, levels = sort(unique(values)))

  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = .data[[x_col]], y = .data[[y_col]], color = .data[[color_col]])
  ) +
    ggplot2::geom_point(size = 0.35, alpha = 0.8) +
    ggplot2::labs(
      title = title,
      x = x_col,
      y = y_col,
      color = nice_overview_label(color_col)
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank()
    )

  n_levels <- length(unique(as.character(plot_df[[color_col]])))
  width <- if (n_levels > 12) 9.5 else 8.2
  ggplot2::ggsave(output_path, plot = p, width = width, height = 6.6, dpi = 300)
}

nice_overview_label <- function(x) {
  gsub("_", " ", as.character(x))
}

sanitize_tsv_strings <- function(df) {
  if (is.null(df) || !is.data.frame(df) || ncol(df) == 0) {
    return(df)
  }

  for (col_name in colnames(df)) {
    values <- df[[col_name]]
    if (is.factor(values)) {
      values <- as.character(values)
    }

    if (is.character(values)) {
      # Prevent embedded tabs/newlines from corrupting downstream TSV parsing.
      values <- gsub("[\r\n\t]+", " ", values, perl = TRUE)
      values <- trimws(values)
      df[[col_name]] <- values
    }
  }

  df
}

write_table <- function(df, path) {
  df <- sanitize_tsv_strings(df)
  utils::write.table(
    df,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}
