generate_deg_plots <- function(seurat_obj, config) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    warning("Package 'ggplot2' not available. Skipping DEG plots.")
    return(invisible(NULL))
  }

  output_dir <- config$project$output_dir

  findmarkers_result <- generate_findmarkers_plots(seurat_obj, config, output_dir)
  pseudobulk_result <- generate_pseudobulk_plots(seurat_obj, config, output_dir)

  invisible(
    list(
      findmarkers = findmarkers_result,
      pseudobulk = pseudobulk_result
    )
  )
}

generate_findmarkers_plots <- function(seurat_obj, config, output_dir) {
  deg_dir <- file.path(output_dir, "tables", "deg")
  figure_dir <- file.path(output_dir, "figures", "deg_findMarkers")
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  full_path <- file.path(deg_dir, "deg_full.tsv")
  filtered_path <- file.path(deg_dir, "deg_filtered.tsv")

  if (!file.exists(full_path)) {
    warning("FindMarkers DEG full table not found. Skipping FindMarkers plots: ", full_path)
    return(NULL)
  }

  deg_full <- read_tsv_table(full_path)
  deg_filtered <- if (file.exists(filtered_path)) read_tsv_table(filtered_path) else NULL

  count_plot_data <- build_deg_count_plot_data(deg_filtered)
  if (!is.null(count_plot_data) && nrow(count_plot_data) > 0) {
    plot_deg_count_bar(
      count_plot_data = count_plot_data,
      output_path = file.path(figure_dir, "deg_count_barplot.png"),
      title = "FindMarkers filtered DEG counts by cell type"
    )
  }

  volcano_files <- generate_celltype_volcano_series(
    deg_full = deg_full,
    output_dir = figure_dir,
    prefix = "findmarkers_volcano"
  )

  heatmap_files <- generate_celltype_deg_heatmap_series(
    seurat_obj = seurat_obj,
    config = config,
    deg_filtered = deg_filtered,
    output_dir = figure_dir,
    prefix = "findmarkers_heatmap",
    title_prefix = "FindMarkers DEG heatmap",
    mode = "sample"
  )

  heatmap_files_group_avg <- generate_celltype_deg_heatmap_series_group_avg(
    seurat_obj = seurat_obj,
    config = config,
    deg_filtered = deg_filtered,
    output_dir = figure_dir,
    prefix = "findmarkers_heatmap",
    title_prefix = "FindMarkers DEG heatmap"
  )

  list(
    count_plot_data = count_plot_data,
    volcano_files = volcano_files,
    heatmap_files = heatmap_files,
    heatmap_files_group_avg = heatmap_files_group_avg
  )
}

generate_pseudobulk_plots <- function(seurat_obj, config, output_dir) {
  pb_dir <- file.path(output_dir, "tables", "pseudobulk")
  figure_dir <- file.path(output_dir, "figures", "deg_pseudobulk")
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  full_path <- file.path(pb_dir, "pseudobulk_full.tsv")
  filtered_path <- file.path(pb_dir, "pseudobulk_filtered.tsv")

  if (!file.exists(full_path)) {
    warning("Pseudobulk full table not found. Skipping pseudobulk plots: ", full_path)
    return(NULL)
  }

  pb_full <- read_tsv_table(full_path)
  pb_filtered <- if (file.exists(filtered_path)) read_tsv_table(filtered_path) else NULL

  count_plot_data <- build_deg_count_plot_data(pb_filtered)
  if (!is.null(count_plot_data) && nrow(count_plot_data) > 0) {
    plot_deg_count_bar(
      count_plot_data = count_plot_data,
      output_path = file.path(figure_dir, "pseudobulk_count_barplot.png"),
      title = "Pseudobulk filtered DEG counts by cell type"
    )
  }

  volcano_files <- generate_celltype_volcano_series(
    deg_full = pb_full,
    output_dir = figure_dir,
    prefix = "pseudobulk_volcano"
  )

  heatmap_files <- generate_celltype_deg_heatmap_series(
    seurat_obj = seurat_obj,
    config = config,
    deg_filtered = pb_filtered,
    output_dir = figure_dir,
    prefix = "pseudobulk_heatmap",
    title_prefix = "Pseudobulk DEG heatmap",
    mode = "sample"
  )

  heatmap_files_group_avg <- generate_celltype_deg_heatmap_series_group_avg(
    seurat_obj = seurat_obj,
    config = config,
    deg_filtered = pb_filtered,
    output_dir = figure_dir,
    prefix = "pseudobulk_heatmap",
    title_prefix = "Pseudobulk DEG heatmap"
  )

  list(
    count_plot_data = count_plot_data,
    volcano_files = volcano_files,
    heatmap_files = heatmap_files,
    heatmap_files_group_avg = heatmap_files_group_avg
  )
}

read_tsv_table <- function(path) {
  utils::read.table(
    path,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    quote = ""
  )
}

build_deg_count_plot_data <- function(result_filtered) {
  if (is.null(result_filtered) || nrow(result_filtered) == 0) {
    return(NULL)
  }

  counts <- as.data.frame(
    table(
      cell_type = result_filtered$cell_type,
      direction = result_filtered$direction
    ),
    stringsAsFactors = FALSE
  )
  colnames(counts)[3] <- "n_genes"
  counts <- counts[counts$n_genes > 0, , drop = FALSE]

  counts$cell_type <- factor(
    counts$cell_type,
    levels = names(sort(tapply(counts$n_genes, counts$cell_type, sum), decreasing = TRUE))
  )

  counts
}

plot_deg_count_bar <- function(count_plot_data, output_path, title) {
  p <- ggplot2::ggplot(
    count_plot_data,
    ggplot2::aes(x = cell_type, y = n_genes, fill = direction)
  ) +
    ggplot2::geom_col(position = "stack") +
    ggplot2::scale_fill_manual(
      values = c(
        up_in_group1 = "#b91c1c",
        up_in_group2 = "#1d4ed8"
      )
    ) +
    ggplot2::labs(
      title = title,
      x = "Cell type",
      y = "Number of filtered DEGs",
      fill = "Direction"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      plot.title = ggplot2::element_text(face = "bold")
    )

  ggplot2::ggsave(output_path, plot = p, width = 9, height = 5, dpi = 300)
}

generate_celltype_volcano_series <- function(deg_full, output_dir, prefix) {
  if (is.null(deg_full) || nrow(deg_full) == 0) {
    return(character(0))
  }

  cell_types <- sort(unique(as.character(deg_full$cell_type)))
  written <- character(0)

  for (cell_type in cell_types) {
    sub <- deg_full[deg_full$cell_type == cell_type, , drop = FALSE]
    if (nrow(sub) == 0) {
      next
    }

    out_file <- file.path(
      output_dir,
      paste0(prefix, "_", sanitize_celltype_name(cell_type), ".png")
    )

    plot_volcano(
      volcano_df = sub,
      cell_type = cell_type,
      output_path = out_file
    )
    written <- c(written, out_file)
  }

  written
}

plot_volcano <- function(volcano_df, cell_type, output_path) {
  volcano_df$neg_log10_adj_p <- -log10(pmax(volcano_df$adjusted_p_value, 1e-300))
  volcano_df$significance <- ifelse(
    volcano_df$adjusted_p_value <= 0.05 & abs(volcano_df$log2FC) >= 0.25,
    volcano_df$direction,
    "not_significant"
  )

  p <- ggplot2::ggplot(
    volcano_df,
    ggplot2::aes(x = log2FC, y = neg_log10_adj_p, color = significance)
  ) +
    ggplot2::geom_point(alpha = 0.6, size = 1.1) +
    ggplot2::geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", color = "grey50") +
    ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
    ggplot2::scale_color_manual(
      values = c(
        up_in_group1 = "#b91c1c",
        up_in_group2 = "#1d4ed8",
        not_significant = "grey70"
      )
    ) +
    ggplot2::labs(
      title = paste0("Volcano plot: ", cell_type),
      x = "log2 fold-change",
      y = "-log10 adjusted p-value",
      color = "Status"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold")
    )

  ggplot2::ggsave(output_path, plot = p, width = 6.5, height = 5.5, dpi = 300)
}

generate_celltype_deg_heatmap_series <- function(seurat_obj, config, deg_filtered, output_dir, prefix, title_prefix, mode = "group") {
  if (is.null(deg_filtered) || nrow(deg_filtered) == 0) {
    return(character(0))
  }

  cell_types <- sort(unique(as.character(deg_filtered$cell_type)))
  written <- character(0)

  for (cell_type in cell_types) {
    sub <- deg_filtered[deg_filtered$cell_type == cell_type, , drop = FALSE]
    genes <- select_heatmap_genes(sub, top_n = get_deg_heatmap_top_n(config))
    if (length(genes) == 0) {
      next
    }

    heatmap_df <- build_deg_heatmap_data(
      seurat_obj = seurat_obj,
      config = config,
      cell_type = cell_type,
      genes = genes,
      mode = mode
    )
    if (is.null(heatmap_df) || nrow(heatmap_df) == 0) {
      next
    }

    out_file <- file.path(
      output_dir,
      paste0(prefix, "_", sanitize_celltype_name(cell_type), "_sample.png")
    )

    plot_deg_heatmap(
      heatmap_df = heatmap_df,
      title = paste0(title_prefix, " (per-sample z-score): ", cell_type),
      output_path = out_file
    )
    written <- c(written, out_file)
  }

  written
}

select_heatmap_genes <- function(deg_filtered_celltype, top_n) {
  if (is.null(deg_filtered_celltype) || nrow(deg_filtered_celltype) == 0) {
    return(character(0))
  }

  up <- deg_filtered_celltype[deg_filtered_celltype$direction == "up_in_group1", , drop = FALSE]
  down <- deg_filtered_celltype[deg_filtered_celltype$direction == "up_in_group2", , drop = FALSE]

  if (nrow(up) > 0) {
    up <- up[order(up$adjusted_p_value, -abs(up$log2FC)), , drop = FALSE]
  }
  if (nrow(down) > 0) {
    down <- down[order(down$adjusted_p_value, -abs(down$log2FC)), , drop = FALSE]
  }

  genes <- unique(c(head(up$gene, top_n), head(down$gene, top_n)))
  genes[!is.na(genes) & nzchar(genes)]
}

build_deg_heatmap_data <- function(seurat_obj, config, cell_type, genes, mode = "group") {
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    warning("Package 'Seurat' not available. Skipping DEG heatmap.")
    return(NULL)
  }

  meta <- seurat_obj[[]]
  celltype_col <- config$metadata$celltype_col
  group_col <- config$metadata$group_col
  sample_col <- config$metadata$sample_col
  assay_name <- config$input$assay
  group1 <- as.character(config$comparison$group1)
  group2 <- as.character(config$comparison$group2)

  keep <- as.character(meta[[celltype_col]]) == cell_type &
    as.character(meta[[group_col]]) %in% c(group1, group2)
  cells_keep <- colnames(seurat_obj)[keep]

  if (length(cells_keep) == 0) {
    return(NULL)
  }

  subset_obj <- subset(seurat_obj, cells = cells_keep)
  expr <- get_heatmap_assay_data(subset_obj, assay_name = assay_name)
  present_genes <- intersect(genes, rownames(expr))
  if (length(present_genes) == 0) {
    return(NULL)
  }

  expr <- expr[present_genes, , drop = FALSE]
  subset_meta <- subset_obj[[]]
  group_ids <- as.character(subset_meta[[group_col]])

  if (identical(mode, "sample")) {
    sample_ids <- as.character(subset_meta[[sample_col]])
    sample_group_df <- unique(data.frame(
      sample_id = sample_ids,
      group = group_ids,
      stringsAsFactors = FALSE
    ))
    sample_group_df <- sample_group_df[order(sample_group_df$group, sample_group_df$sample_id), , drop = FALSE]
    ordered_samples <- sample_group_df$sample_id

    if (length(ordered_samples) == 0) {
      return(NULL)
    }

    mean_columns <- lapply(ordered_samples, function(sample_id) {
      sample_cells <- rownames(subset_meta)[sample_ids == sample_id]
      if (length(sample_cells) == 0) {
        return(rep(NA_real_, length(present_genes)))
      }
      as.numeric(Matrix::rowMeans(expr[, sample_cells, drop = FALSE]))
    })

    mean_mat <- do.call(cbind, mean_columns)
    if (is.null(dim(mean_mat))) {
      mean_mat <- matrix(mean_mat, ncol = 1)
    }

    rownames(mean_mat) <- present_genes
    colnames(mean_mat) <- ordered_samples
    column_df <- sample_group_df
    colnames(column_df) <- c("column_id", "group")
  } else {
    target_groups <- c(group1, group2)
    mean_columns <- lapply(target_groups, function(group_value) {
      group_cells <- rownames(subset_meta)[group_ids == group_value]
      if (length(group_cells) == 0) {
        return(rep(NA_real_, length(present_genes)))
      }
      as.numeric(Matrix::rowMeans(expr[, group_cells, drop = FALSE]))
    })

    mean_mat <- do.call(cbind, mean_columns)
    if (is.null(dim(mean_mat))) {
      mean_mat <- matrix(mean_mat, ncol = length(target_groups))
    }

    rownames(mean_mat) <- present_genes
    colnames(mean_mat) <- target_groups
    column_df <- data.frame(
      column_id = target_groups,
      group = target_groups,
      stringsAsFactors = FALSE
    )
  }

  # NOTE: scale() standardizes each gene's row across however many sample
  # columns are present here. When the comparison has only 2 total samples
  # (e.g. one sample per group, as in the built-in `ifnb` example), the
  # z-score for every gene is forced to exactly +-1/sqrt(2) (or 0 if the two
  # values are equal) regardless of the actual magnitude of the difference --
  # a mathematical property of standardizing 2 points, not a real signal.
  # With >= 3 total samples this degeneracy goes away and magnitudes become
  # informative again. See docs/input_contract.md's `ifnb` notes.
  z_mat <- t(scale(t(mean_mat)))
  z_mat[is.na(z_mat)] <- 0

  gene_order <- rev(present_genes)
  df <- as.data.frame(as.table(z_mat), stringsAsFactors = FALSE)
  colnames(df) <- c("gene", "column_id", "z_score")
  df <- merge(df, column_df, by = "column_id", all.x = TRUE, sort = FALSE)
  df$gene <- factor(df$gene, levels = gene_order)
  df$group <- factor(df$group, levels = c(group1, group2))
  df$column_id <- factor(column_df$column_id[match(df$column_id, column_df$column_id)], levels = column_df$column_id)
  df
}

build_deg_heatmap_data_group_zscore_avg <- function(seurat_obj, config, cell_type, genes) {
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    warning("Package 'Seurat' not available. Skipping group-average DEG heatmap.")
    return(NULL)
  }

  meta <- seurat_obj[[]]
  celltype_col <- config$metadata$celltype_col
  group_col <- config$metadata$group_col
  sample_col <- config$metadata$sample_col
  assay_name <- config$input$assay
  group1 <- as.character(config$comparison$group1)
  group2 <- as.character(config$comparison$group2)

  keep <- as.character(meta[[celltype_col]]) == cell_type &
    as.character(meta[[group_col]]) %in% c(group1, group2)
  cells_keep <- colnames(seurat_obj)[keep]

  if (length(cells_keep) == 0) {
    return(NULL)
  }

  subset_obj <- subset(seurat_obj, cells = cells_keep)
  expr <- get_heatmap_assay_data(subset_obj, assay_name = assay_name)
  present_genes <- intersect(genes, rownames(expr))
  if (length(present_genes) == 0) {
    return(NULL)
  }

  expr <- expr[present_genes, , drop = FALSE]
  subset_meta <- subset_obj[[]]
  group_ids <- as.character(subset_meta[[group_col]])
  sample_ids <- as.character(subset_meta[[sample_col]])

  sample_group_df <- unique(data.frame(
    sample_id = sample_ids,
    group = group_ids,
    stringsAsFactors = FALSE
  ))
  sample_group_df <- sample_group_df[order(sample_group_df$group, sample_group_df$sample_id), , drop = FALSE]
  ordered_samples <- sample_group_df$sample_id

  if (length(ordered_samples) == 0) {
    return(NULL)
  }

  # Step 1: per-sample mean expression (same as mode = "sample")
  mean_columns <- lapply(ordered_samples, function(sample_id) {
    sample_cells <- rownames(subset_meta)[sample_ids == sample_id]
    if (length(sample_cells) == 0) {
      return(rep(NA_real_, length(present_genes)))
    }
    as.numeric(Matrix::rowMeans(expr[, sample_cells, drop = FALSE]))
  })

  mean_mat <- do.call(cbind, mean_columns)
  if (is.null(dim(mean_mat))) {
    mean_mat <- matrix(mean_mat, ncol = 1)
  }
  rownames(mean_mat) <- present_genes
  colnames(mean_mat) <- ordered_samples

  # Step 2: per-gene z-score across samples (real per-sample variation preserved).
  # Same caveat as build_deg_heatmap_data(): with only 2 total samples in the
  # comparison this collapses to exactly +-1/sqrt(2) per gene regardless of
  # actual effect size (see docs/input_contract.md's `ifnb` notes). Averaging
  # these per-group in Step 3 does not undo the collapse when a group has
  # only 1 sample -- the group average is then just that single z-value.
  z_mat_sample <- t(scale(t(mean_mat)))
  z_mat_sample[is.na(z_mat_sample)] <- 0

  # Step 3: average the per-sample z-scores within each group (compressed to 2 columns,
  # but values still reflect the underlying sample-level spread, unlike averaging raw
  # expression before taking a z-score)
  group1_samples <- sample_group_df$sample_id[sample_group_df$group == group1]
  group2_samples <- sample_group_df$sample_id[sample_group_df$group == group2]

  group_z <- cbind(
    if (length(group1_samples) > 0) {
      rowMeans(z_mat_sample[, group1_samples, drop = FALSE], na.rm = TRUE)
    } else {
      rep(NA_real_, length(present_genes))
    },
    if (length(group2_samples) > 0) {
      rowMeans(z_mat_sample[, group2_samples, drop = FALSE], na.rm = TRUE)
    } else {
      rep(NA_real_, length(present_genes))
    }
  )
  rownames(group_z) <- present_genes
  colnames(group_z) <- c(group1, group2)
  group_z[is.na(group_z)] <- 0

  column_df <- data.frame(
    column_id = c(group1, group2),
    group = c(group1, group2),
    stringsAsFactors = FALSE
  )

  gene_order <- rev(present_genes)
  df <- as.data.frame(as.table(group_z), stringsAsFactors = FALSE)
  colnames(df) <- c("gene", "column_id", "z_score")
  df <- merge(df, column_df, by = "column_id", all.x = TRUE, sort = FALSE)
  df$gene <- factor(df$gene, levels = gene_order)
  df$group <- factor(df$group, levels = c(group1, group2))
  df$column_id <- factor(column_df$column_id[match(df$column_id, column_df$column_id)], levels = column_df$column_id)
  df
}

generate_celltype_deg_heatmap_series_group_avg <- function(seurat_obj, config, deg_filtered, output_dir, prefix, title_prefix) {
  if (is.null(deg_filtered) || nrow(deg_filtered) == 0) {
    return(character(0))
  }

  cell_types <- sort(unique(as.character(deg_filtered$cell_type)))
  written <- character(0)

  for (cell_type in cell_types) {
    sub <- deg_filtered[deg_filtered$cell_type == cell_type, , drop = FALSE]
    genes <- select_heatmap_genes(sub, top_n = get_deg_heatmap_top_n(config))
    if (length(genes) == 0) {
      next
    }

    heatmap_df <- build_deg_heatmap_data_group_zscore_avg(
      seurat_obj = seurat_obj,
      config = config,
      cell_type = cell_type,
      genes = genes
    )
    if (is.null(heatmap_df) || nrow(heatmap_df) == 0) {
      next
    }

    out_file <- file.path(
      output_dir,
      paste0(prefix, "_", sanitize_celltype_name(cell_type), ".png")
    )

    plot_deg_heatmap(
      heatmap_df = heatmap_df,
      title = paste0(title_prefix, " (group avg of per-sample z-score): ", cell_type),
      output_path = out_file
    )
    written <- c(written, out_file)
  }

  written
}

get_heatmap_assay_data <- function(seurat_obj, assay_name) {
  assay_obj <- seurat_obj[[assay_name]]

  if (utils::packageVersion("SeuratObject") >= "5.0.0") {
    layer_names <- tryCatch(SeuratObject::Layers(assay_obj), error = function(e) character(0))
    if ("data" %in% layer_names) {
      return(Seurat::GetAssayData(seurat_obj, assay = assay_name, layer = "data"))
    }
    return(Seurat::GetAssayData(seurat_obj, assay = assay_name, layer = "counts"))
  }

  if ("data" %in% slotNames(assay_obj)) {
    data_try <- tryCatch(
      Seurat::GetAssayData(seurat_obj, assay = assay_name, slot = "data"),
      error = function(e) NULL
    )
    if (!is.null(data_try)) {
      return(data_try)
    }
  }

  Seurat::GetAssayData(seurat_obj, assay = assay_name, slot = "counts")
}

plot_deg_heatmap <- function(heatmap_df, title, output_path) {
  p <- ggplot2::ggplot(
    heatmap_df,
    ggplot2::aes(x = column_id, y = gene, fill = z_score)
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.2) +
    ggplot2::scale_fill_gradient2(
      low = "#1d4ed8",
      mid = "white",
      high = "#b91c1c",
      midpoint = 0
    ) +
    ggplot2::labs(
      title = title,
      x = "Sample / group",
      y = "Gene",
      fill = "Row z-score"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, face = "bold"),
      panel.grid = ggplot2::element_blank()
    ) +
    ggplot2::facet_grid(. ~ group, scales = "free_x", space = "free_x")

  n_genes <- length(unique(as.character(heatmap_df$gene)))
  n_columns <- length(unique(as.character(heatmap_df$column_id)))
  plot_height <- max(4.5, min(12, 0.28 * n_genes + 1.8))
  plot_width <- max(4.8, min(14, 0.35 * n_columns + 2.8))
  ggplot2::ggsave(output_path, plot = p, width = plot_width, height = plot_height, dpi = 300)
}

get_deg_heatmap_top_n <- function(config) {
  top_n <- config$deg$heatmap_top_n
  if (is.null(top_n) || !is.numeric(top_n) || top_n < 1) {
    return(10L)
  }
  as.integer(top_n[[1]])
}
